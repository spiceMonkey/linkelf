"""COM configuration sheets: the official .xlsx (sheet COM_Settings) -> the parameter cell.

A .mat config holds a variable ``parameter``: the sheet as a raw cell array
(text as char, numbers as double, empty cells as NaN). :func:`read_com_sheet` builds that cell
from the workbook (transitional or Strict OOXML, see :mod:`linkelf.io.xlsx`) or from a .mat that
already holds it. Then:

- overrides ``NAME=VALUE`` replace the value cell to the right of an existing parameter;
- additions put a parameter the sheet lacks into two new columns at the right, in rows above the
  first ``.START`` row (plain parameters end at the first .START); the name must be new
  (duplicates are an error, case-insensitively);
- a value cell holding an Excel error (#REF!, ...) is an error unless overridden, since it holds no
  value to read (found in the official CR selectable template 26_01_29, Lists!F34 '=#REF!').

Command line: ``python -m linkelf.io.com_config in.xlsx|in.mat out.mat [NAME=VALUE ...] [+NAME=VALUE ...]``
(the HEADLESS settings are applied by default).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

from linkelf.io.xlsx import ExcelError, read_sheet

__all__ = ["HEADLESS", "parse_value", "read_com_sheet", "apply_overrides", "add_parameters",
           "convert", "ConfigError"]

SHEET = "COM_Settings"
#: settings for unattended runs (no figures, no CSV report, results under ./results/)
HEADLESS = {"DISPLAY_WINDOW": 0, "CSV_REPORT": 0, "SAVE_FIGURES": 0, "RESULT_DIR": "./results/",
            "SAVE_CONFIG2MAT": 0}


class ConfigError(ValueError):
    """A config sheet problem (Excel error cell, unknown or duplicated parameter name)."""


def parse_value(v: str) -> float | str:
    """Command-line value: a number becomes float, anything else stays text.

    Text is evaluated when the sheet is read, if the parameter is numeric
    (:func:`linkelf.io.com_params.eval_numeric_text`).
    """
    try:
        return float(v)
    except ValueError:
        return v


def _norm(v):
    if isinstance(v, np.ndarray):
        v = v.item() if v.size == 1 else (str(v.squeeze()) if v.dtype.kind == "U" else np.nan)
    if isinstance(v, ExcelError) or v is None:
        return np.nan
    if isinstance(v, str):
        return v
    if isinstance(v, float) and np.isnan(v):
        return np.nan
    return float(v)


def read_com_sheet(src: str | Path) -> tuple[np.ndarray, dict[tuple[int, int], str]]:
    """The raw parameter cell (object ndarray) and the Excel error cells {(row, col): '#REF!'} (0-based)."""
    src = Path(src)
    if src.suffix.lower() == ".mat":
        raw = sio.loadmat(src, squeeze_me=False)["parameter"]
        cell = np.empty(raw.shape, dtype=object)
        for idx in np.ndindex(raw.shape):
            cell[idx] = _norm(raw[idx])
        return cell, {}
    rows = read_sheet(src, SHEET)
    ncols = max((len(r) for r in rows), default=0)
    cell = np.empty((len(rows), ncols), dtype=object)
    errors = {}
    for r, row in enumerate(rows):
        for c in range(ncols):
            v = row[c] if c < len(row) else None
            if isinstance(v, ExcelError):
                errors[(r, c)] = str(v)
            cell[r, c] = _norm(v)
    return cell, errors


def _names(cell: np.ndarray) -> set[str]:
    return {v.strip().lower() for v in cell.ravel() if isinstance(v, str)}


def apply_overrides(cell: np.ndarray, overrides: dict) -> dict[str, int]:
    """Replace the value right of each named parameter; returns {name: occurrences replaced}."""
    applied: dict[str, int] = {}
    for r in range(cell.shape[0]):
        for c in range(cell.shape[1] - 1):
            key = cell[r, c].strip() if isinstance(cell[r, c], str) else None
            if key in overrides:
                cell[r, c + 1] = overrides[key]
                applied[key] = applied.get(key, 0) + 1
    missing = [k for k in overrides if k not in applied]
    dup = [k for k, n in applied.items() if n > 1]
    if missing or dup:
        raise ConfigError(f"override problem: missing={missing} duplicated={dup}")
    return applied


def add_parameters(cell: np.ndarray, adds: dict) -> np.ndarray:
    """Append parameters the sheet does not have (see module docstring)."""
    if not adds:
        return cell
    clash = [k for k in adds if k.strip().lower() in _names(cell)]
    if clash:
        raise ConfigError(f"already in the sheet (override instead): {clash}")
    starts = [r for r in range(cell.shape[0]) if isinstance(cell[r, 0], str) and cell[r, 0].strip() == ".START"]
    limit = starts[0] if starts else max(cell.shape[0], len(adds))
    if len(adds) > limit:
        raise ConfigError(f"only {limit} rows above the first .START")
    nrows = max(cell.shape[0], len(adds))
    out = np.empty((nrows, cell.shape[1] + 2), dtype=object)
    out[:] = np.nan
    out[: cell.shape[0], : cell.shape[1]] = cell
    for r, (k, v) in enumerate(adds.items()):
        out[r, -2], out[r, -1] = k, v
    return out


def convert(src: str | Path, dst: str | Path, overrides: dict | None = None, adds: dict | None = None,
            headless: bool = True) -> dict:
    """Workbook (or raw-cell .mat) -> ``dst`` .mat holding ``parameter``; returns a summary."""
    cell, errors = read_com_sheet(src)
    ov, add = (dict(HEADLESS) if headless else {}), dict(adds or {})
    ov.update(overrides or {})
    present = {v.strip() for v in cell.ravel() if isinstance(v, str)}
    for k in list(HEADLESS) if headless else []:  # older sheets lack some headless keys: add them
        if k not in present and ov.get(k) == HEADLESS[k]:
            add[k] = ov.pop(k)
    cell = add_parameters(cell, add)
    applied = apply_overrides(cell, ov)
    bad = []
    for (r, c), e in errors.items():
        name = cell[r, c - 1].strip() if c > 0 and isinstance(cell[r, c - 1], str) else None
        if name not in applied:
            bad.append(f"{name or '?'} (row {r + 1}, col {c + 1}): {e}")
    if bad:
        raise ConfigError("Excel error values in the config (override them with NAME=VALUE): " + "; ".join(bad))
    sio.savemat(dst, {"parameter": cell})
    return dict(shape=cell.shape, overrides=applied, added=list(add))


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) < 2:
        print(__doc__)
        return 2
    ov, add = {}, {}
    for kv in argv[2:]:
        k, v = kv.split("=", 1)
        (add if k.startswith("+") else ov)[k.lstrip("+")] = parse_value(v)
    try:
        info = convert(argv[0], argv[1], ov, add)
    except ConfigError as e:
        print(e, file=sys.stderr)
        return 1
    print(f"{Path(argv[1]).name}: {info['shape']}, overrides {info['overrides']}, added {info['added']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
