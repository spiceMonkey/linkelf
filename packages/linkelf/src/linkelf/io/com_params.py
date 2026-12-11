"""COM config parameters: the settings sheet as :class:`~linkelf.core.parameters.Parameters`, plus the command line.

A COM config sheet (the cell array ``parameter``: names with the value in the cell to their right, see
:mod:`linkelf.io.com_config`) gives the link and equalizer parameters and the controls of a run.
:func:`read_parameters` reads them into the statistical engine's parameters, and :func:`derive_parameters` adds what follows from them.

Building blocks, usable on their own:

- :func:`sheet_value` / :func:`find_sheet_value`: look a name up in the sheet (case-insensitive).
- :func:`eval_numeric_text`: the numeric expressions sheets hold, e.g. ``'[-20:1:0]'``,
  ``'[0.3 0.2*ones(1,5)]'``, ``'[12 31; 1.8 1.8]'``.
- :func:`read_package_block`: one ``.START`` / ``.END`` package block.
- :func:`expand_parameter_sizes`: scalar parameters expanded to the vector lengths the engine indexes.
- :func:`parse_com_arguments`: the COM command line (keyword, config file, FEXT/NEXT counts, files).
- :func:`csv_join`: names joined into one comma-separated string.
- :func:`sheet_entries`: the parameters read from a sheet, with their cells (for standard profiles,
  :mod:`linkelf.profiles.standard`).
"""

from __future__ import annotations

import datetime
import math
import os
import re
from contextvars import ContextVar
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
import scipy.io as sio

from linkelf.core.parameters import Parameters
from linkelf.io.com_config import ConfigError, read_com_sheet

__all__ = ["MissingParameterError", "REQUIRED", "eval_numeric_text", "sheet_value", "find_sheet_value",
           "read_package_block", "parameters_from_sheet", "read_parameters", "load_parameter_sheet",
           "expand_parameter_sizes", "derive_parameters", "ComArguments", "parse_com_arguments", "csv_join", "SheetEntry",
           "sheet_entries", "cell_a1"]


class MissingParameterError(ConfigError):
    """A mandatory parameter is not in the sheet."""

    def __init__(self, name: str):
        super().__init__(f"The data for mandatory parameter {name} is missing or incorrect")
        self.name = name


class _Required:
    def __repr__(self):
        return "REQUIRED"


#: default meaning "the parameter is mandatory"
REQUIRED = _Required()


# ------------------------------------------------------------------ numeric text (a config sheet's matrix syntax)

_TOKEN = re.compile(r"(?P<ws>\s*)(?:(?P<num>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|(?P<name>[A-Za-z_]\w*)"
                    r"|(?P<op>\.\*|\./|\.\^|\.'|[-+*/^()\[\];,:']))")
_CONSTANTS = {"pi": math.pi, "inf": math.inf, "nan": math.nan, "eps": float(np.finfo(float).eps),
              "true": 1.0, "false": 0.0}


def _range(start: float, step: float, stop: float) -> np.ndarray:
    """``start:step:stop`` with both end points exact: the first half counts up from ``start``,
    the second half down from the last point, which is ``stop`` itself when the range reaches it."""
    if not all(map(math.isfinite, (start, step, stop))) or step == 0 or (stop - start) * step < 0:
        return np.zeros(0)
    n = math.floor((stop - start) / step + 0.5)
    tol = 2 * np.finfo(float).eps * max(abs(start), abs(stop))
    if (start + n * step - stop) * math.copysign(1.0, step) > tol:
        n -= 1
    last = start + n * step
    if abs(last - stop) <= tol:
        last = stop
    k = np.arange(n + 1, dtype=float)
    return np.where(k <= n / 2, start + k * step, last - (n - k) * step)


def _row(x) -> np.ndarray:
    a = np.asarray(x, dtype=float)
    return a.reshape(1, -1) if a.ndim < 2 else a


class _Parser:
    def __init__(self, text: str):
        self.toks = []  # (kind, text, space_before)
        pos, text = 0, text.strip()
        while pos < len(text):
            m = _TOKEN.match(text, pos)
            if not m:
                raise ValueError(f"cannot evaluate {text!r}")
            kind = next(k for k in ("num", "name", "op") if m.group(k) is not None)
            self.toks.append((kind, m.group(kind), bool(m.group("ws"))))
            pos = m.end()
        self.i, self.in_matrix, self.text = 0, False, text

    def peek(self, k=0):
        j = self.i + k
        return self.toks[j] if j < len(self.toks) else (None, None, True)

    def take(self, expected=None):
        tok = self.peek()
        if tok[0] is None or (expected is not None and tok[1] != expected):
            raise ValueError(f"cannot evaluate {self.text!r}")
        self.i += 1
        return tok

    def parse(self):
        if not self.toks:
            raise ValueError("empty expression")
        v = self.range_expr()
        if self.i != len(self.toks):
            raise ValueError(f"cannot evaluate {self.text!r}")
        return v

    def range_expr(self):
        a = self.additive()
        if self.peek()[1] != ":":
            return a
        self.take()
        b = self.additive()
        if self.peek()[1] == ":":
            self.take()
            c = self.additive()
            return _range(*(float(np.ravel(v)[0]) for v in (a, b, c)))
        return _range(float(np.ravel(a)[0]), 1.0, float(np.ravel(b)[0]))

    def _element_break(self):
        """Inside [...], ``1 -2`` is two elements and ``1 - 2`` one."""
        _, op, space = self.peek()
        return self.in_matrix and op in ("+", "-") and space and not self.peek(1)[2]

    def additive(self):
        v = self.multiplicative()
        while self.peek()[1] in ("+", "-") and not self._element_break():
            op = self.take()[1]
            r = self.multiplicative()
            v = v + r if op == "+" else v - r
        return v

    def multiplicative(self):
        v = self.unary()
        while self.peek()[1] in ("*", "/", ".*", "./"):
            op = self.take()[1]
            r = self.unary()
            if op == "*" and np.ndim(v) == 2 and np.ndim(r) == 2 and min(np.size(v), np.size(r)) > 1:
                v = v @ r
            else:
                v = v * r if op in ("*", ".*") else v / r
        return v

    def unary(self):
        if self.peek()[1] in ("+", "-"):
            op = self.take()[1]
            v = self.unary()
            return -v if op == "-" else v
        return self.power()

    def power(self):
        v = self.postfix()
        while self.peek()[1] in ("^", ".^"):
            self.take()
            if self.peek()[1] in ("+", "-"):
                sign = -1.0 if self.take()[1] == "-" else 1.0
                v = v ** (sign * self.postfix())
            else:
                v = v ** self.postfix()
        return v

    def postfix(self):
        v = self.primary()
        while self.peek()[1] in ("'", ".'") and not self.peek()[2]:
            self.take()
            v = _row(v).T
        return v

    def primary(self):
        kind, text, _ = self.take()
        if kind == "num":
            return float(text)
        if kind == "name":
            key = text.lower()
            if key in ("ones", "zeros") and self.peek()[1] == "(":
                self.take()
                dims = self._arguments()
                rows, cols = (dims[0], dims[0]) if len(dims) == 1 else dims[:2]
                a = (np.ones if key == "ones" else np.zeros)((int(rows), int(cols)))
                return a.reshape(-1) if a.shape[0] == 1 else a
            if key in _CONSTANTS:
                return _CONSTANTS[key]
            raise ValueError(f"cannot evaluate {self.text!r}: unknown name {text!r}")
        if text == "(":
            outer, self.in_matrix = self.in_matrix, False
            v = self.range_expr()
            self.in_matrix = outer
            self.take(")")
            return v
        if text == "[":
            return self._matrix()
        raise ValueError(f"cannot evaluate {self.text!r}")

    def _arguments(self):
        outer, self.in_matrix = self.in_matrix, False
        args = [float(np.ravel(self.range_expr())[0])]
        while self.peek()[1] == ",":
            self.take()
            args.append(float(np.ravel(self.range_expr())[0]))
        self.in_matrix = outer
        self.take(")")
        return args

    def _matrix(self):
        outer, self.in_matrix = self.in_matrix, True
        rows, row = [], []
        while True:
            op = self.peek()[1]
            if op == "]":
                self.take()
                break
            if op == ";":
                self.take()
                rows.append(row)
                row = []
            elif op == ",":
                self.take()
            elif op is None:
                raise ValueError(f"cannot evaluate {self.text!r}: missing ]")
            else:
                row.append(_row(self.range_expr()))
        rows.append(row)
        self.in_matrix = outer
        blocks = [np.hstack(r) for r in rows if r and any(b.size for b in r)]
        if not blocks:
            return np.zeros((0, 0))
        a = np.vstack(blocks)
        return a.reshape(-1) if a.shape[0] == 1 else a


def eval_numeric_text(text: str):
    """Evaluate the numeric expression a settings cell holds.

    Supports numbers, ``[...]`` matrices (elements separated by spaces or commas, rows by ``;``;
    ``[1 -2]`` is two elements and ``[1 - 2]`` one), ranges ``a:b`` and ``a:step:b``,
    ``+ - * / ^`` and their element-wise forms, parentheses, transposes, ``ones(...)``,
    ``zeros(...)`` and the constants ``pi``, ``inf``, ``nan``, ``eps``, ``true``, ``false``.

    Parameters
    ----------
    text : str
        The cell text.

    Returns
    -------
    float or numpy.ndarray
        A scalar as float, a single row as a 1-D array, anything else as a 2-D array; ``[]`` is a
        (0, 0) array.

    Raises
    ------
    ValueError
        Text that is not such an expression.

    Notes
    -----
    A range has both end points exact (built from both ends); ``[-0.34:0.02:0]`` ends at exactly 0.

    Examples
    --------
    >>> eval_numeric_text('[ -0.34:.02:0]')[[0, -1]].tolist()
    [-0.34, 0.0]
    >>> eval_numeric_text('[0.3 0.2*ones(1,2) -1]').tolist()
    [0.3, 0.2, 0.2, -1.0]
    >>> eval_numeric_text('[12 31;  1.8 1.8]').shape
    (2, 2)
    >>> eval_numeric_text('1e-3')
    0.001
    """
    v = _Parser(text).parse()
    return float(v) if np.ndim(v) == 0 else v


# ------------------------------------------------------------------ sheet lookup

#: while :func:`sheet_entries` runs: every name looked up, and whether the sheet had it (per context)
_LOOKUPS: ContextVar[list | None] = ContextVar("linkelf_com_sheet_lookups", default=None)


def _cells(sheet) -> np.ndarray:
    a = np.asarray(sheet, dtype=object)
    return a.reshape(1, -1) if a.ndim == 1 else a


def _locate(sheet: np.ndarray, name: str) -> list[tuple[int, int]]:
    key = name.lower()
    return [(r, c) for c in range(sheet.shape[1]) for r in range(sheet.shape[0])
            if isinstance(sheet[r, c], str) and sheet[r, c].lower() == key]


def find_sheet_value(sheet, name: str, evaluate: bool = False) -> tuple[Any, bool]:
    """The value right of ``name`` in the sheet, and whether the name was found.

    Parameters
    ----------
    sheet : array_like
        2-D object array of cells (str, float, NaN for empty), as :func:`load_parameter_sheet` gives.
    name : str
        Parameter name, matched case-insensitively against whole cells.
    evaluate : bool, default False
        Evaluate a text value with :func:`eval_numeric_text`.

    Returns
    -------
    value : object
        The cell value, or ``None`` when not found.
    found : bool

    Raises
    ------
    ConfigError
        The name occurs more than once, or sits in the last column (no value cell).

    Examples
    --------
    >>> sheet = np.array([["f_b", 53.125], ["c(-1)", "[-0.2:0.1:0]"]], dtype=object)
    >>> v, found = find_sheet_value(sheet, "C(-1)", evaluate=True)
    >>> v.tolist(), found
    ([-0.2, -0.1, 0.0], True)
    >>> find_sheet_value(sheet, "c(-2)")
    (None, False)
    """
    sheet = _cells(sheet)
    hits = _locate(sheet, name)
    lookups = _LOOKUPS.get()
    if lookups is not None:
        lookups.append((name, bool(hits)))
    if not hits:
        return None, False
    if len(hits) > 1:
        raise ConfigError(f'{len(hits)} occurrences of "{name}" found. Please recheck spreadsheet')
    r, c = hits[0]
    if c + 1 >= sheet.shape[1]:
        raise ConfigError(f'parameter "{name}" has no value cell (last column)')
    v = sheet[r, c + 1]
    return (eval_numeric_text(v) if evaluate and isinstance(v, str) else v), True


def sheet_value(sheet, name: str, default=REQUIRED, evaluate: bool = False):
    """The value right of ``name`` in the sheet, or ``default`` when the name is absent.

    Parameters
    ----------
    sheet : array_like
        2-D object array of cells (see :func:`find_sheet_value`).
    name : str
        Parameter name, matched case-insensitively.
    default : object, default REQUIRED
        Value for an absent name; :data:`REQUIRED` makes the name mandatory. A default is returned
        as given (a text default is evaluated too when ``evaluate`` is set).
    evaluate : bool, default False
        Evaluate a text value with :func:`eval_numeric_text`.

    Returns
    -------
    object
        str, float (NaN for an empty cell), or an array for evaluated text.

    Raises
    ------
    MissingParameterError
        A mandatory name is absent.
    ConfigError
        The name occurs more than once.

    Examples
    --------
    >>> sheet = np.array([["f_b", 53.125, "R_0", 50.0]], dtype=object)
    >>> sheet_value(sheet, "F_B"), sheet_value(sheet, "A_v", 0.5)
    (53.125, 0.5)
    >>> sheet_value(sheet, "L")
    Traceback (most recent call last):
    ...
    linkelf.io.com_params.MissingParameterError: The data for mandatory parameter L is missing or incorrect
    """
    v, found = find_sheet_value(sheet, name)
    if not found:
        if default is REQUIRED:
            raise MissingParameterError(name)
        v = default
    return eval_numeric_text(v) if evaluate and isinstance(v, str) else v


# ------------------------------------------------------------------ helpers for COM's records

def _empty() -> np.ndarray:
    return np.zeros((0, 0))


def _is_empty(x) -> bool:
    return len(x) == 0 if isinstance(x, (str, list)) else np.size(x) == 0


def _is_nan(x) -> bool:
    return isinstance(x, float) and math.isnan(x)


def _true(x) -> bool:
    """Truth of a condition: non-empty and every element nonzero."""
    a = np.asarray(x)
    return bool(a.size) and a.dtype != object and bool(np.all(a != 0))


def _matrix(x) -> np.ndarray:
    """A value as a 2-D matrix: scalar 1x1, a 1-D row 1xN."""
    a = np.asarray(x, dtype=float)
    return a.reshape(1, 1) if a.ndim == 0 else (a.reshape(1, -1) if a.ndim == 1 else a)


def _length(x) -> int:
    return 0 if np.size(x) == 0 else max(_matrix(x).shape)


def _number_text(x: float) -> str:
    """A number as text: an integer in full, otherwise ``max(floor(log10 |x|) + 5, 5)`` significant digits, at most 16."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == int(x):
        return str(int(x))
    digits = min(max(math.floor(math.log10(abs(x))) + 5, 5), 16)
    return f"%.{digits}g" % x


def _cases(sheet, name: str, default):
    """A test-case matrix entry, one case per row (the sheet writes cases as columns)."""
    return _matrix(sheet_value(sheet, name, default, evaluate=True)).T


def _pad_two_element_cases(rec: dict, n_cases: int, n_elements: int, n_zc_rows: int) -> None:
    """A 2-segment package description padded to 4 segments (zero lengths, 100 ohm)."""
    zero2 = np.zeros((n_cases, 2))
    for side in ("fext", "next", "tx", "rx"):
        rec[f"z_p_{side}_casesx"] = np.hstack([rec[f"z_p_{side}_cases"], zero2])
    for side in ("fext", "next", "tx", "rx"):
        rec[f"z_p_{side}_cases"] = rec[f"z_p_{side}_casesx"]
    if n_zc_rows != 2:
        raise ConfigError("package_Z_c of a 2-segment package must give TX and RX values (2 rows)")
    rec["pkg_Z_c"] = np.vstack([rec["pkg_Z_c"].T, np.full((2, 2), 100.0)]).T


def _pad_package(par: Parameters, n_cases: int, n_elements: int, n_zc_rows: int) -> None:
    """:func:`_pad_two_element_cases` on the package's fields."""
    p = par.package
    rec = {"z_p_tx_cases": p.lengths_tx_mm, "z_p_next_cases": p.lengths_next_mm, "z_p_fext_cases": p.lengths_fext_mm,
           "z_p_rx_cases": p.lengths_rx_mm, "pkg_Z_c": p.z_c_ohm}
    _pad_two_element_cases(rec, n_cases, n_elements, n_zc_rows)
    p.lengths_tx_mm, p.lengths_next_mm, p.lengths_fext_mm, p.lengths_rx_mm = (rec[f"z_p_{s}_cases"] for s in ("tx", "next", "fext", "rx"))
    p.padded_tx_mm, p.padded_next_mm, p.padded_fext_mm, p.padded_rx_mm = (rec[f"z_p_{s}_casesx"] for s in ("tx", "next", "fext", "rx"))
    p.z_c_ohm = rec["pkg_Z_c"]


def _flex(n_elements: int) -> int:
    if n_elements not in (1, 2, 4):
        raise ConfigError("config file syntax error: package cases need 1, 2 or 4 elements")
    return n_elements


def read_package_block(block) -> dict:
    """The package parameters of one ``.START`` ... ``.END`` block.

    Parameters
    ----------
    block : array_like
        2-D object array: the sheet rows between ``.START`` and ``.END``.

    Returns
    -------
    dict
        Package fields: ``C_pkg_board`` (F), ``R_diepad`` (ohm), ``a_thru``, ``a_fext``,
        ``a_next`` (V), ``z_p_tx_cases``, ``z_p_next_cases``, ``z_p_fext_cases``, ``z_p_rx_cases``
        (one case per row, segment lengths in mm), ``flex`` (segments per case),
        ``pkg_gamma0_a1_a2``, ``pkg_tau`` (ns/mm), ``pkg_Z_c`` (ohm, TX row and RX row). A
        2-segment package is padded to 4 segments (zero lengths, 100 ohm), with the
        padded copies also kept as ``z_p_*_casesx``.

    Raises
    ------
    ConfigError
        Inconsistent case sizes.

    Examples
    --------
    >>> block = np.array([["C_p", "[0.4e-4 0.4e-4]"], ["R_d", "[50 50]"], ["A_v", 0.4], ["A_fe", 0.4],
    ...                   ["A_ne", 0.6], ["z_p (TX)", "[12 31; 1.8 1.8]"], ["z_p (NEXT)", "[12 31; 1.8 1.8]"],
    ...                   ["z_p (FEXT)", "[12 31; 1.8 1.8]"], ["z_p (RX)", "[12 31; 1.8 1.8]"],
    ...                   ["package_Z_c", "[87.5 87.5; 92.5 92.5]"]], dtype=object)
    >>> pkg = read_package_block(block)
    >>> pkg["flex"], pkg["z_p_tx_cases"].tolist()
    (2, [[12.0, 1.8, 0.0, 0.0], [31.0, 1.8, 0.0, 0.0]])
    """
    v = lambda name, default=REQUIRED: sheet_value(block, name, default, evaluate=True)  # noqa: E731
    rec = {"C_pkg_board": v("C_p") * 1e-9, "R_diepad": v("R_d"), "a_thru": v("A_v"), "a_fext": v("A_fe"),
           "a_next": v("A_ne"), "z_p_tx_cases": _cases(block, "z_p (TX)", REQUIRED)}
    n_cases, n_el = rec["z_p_tx_cases"].shape
    rec["flex"] = _flex(n_el)
    for side, label in (("next", "NEXT"), ("fext", "FEXT"), ("rx", "RX")):
        rec[f"z_p_{side}_cases"] = _cases(block, f"z_p ({label})", REQUIRED)
        if rec[f"z_p_{side}_cases"].shape != (n_cases, n_el):
            raise ConfigError("All TX, NEXT, FEXT, Rx cases must agree")
    rec["pkg_gamma0_a1_a2"] = v("package_tl_gamma0_a1_a2", np.array([0.0, 1.734e-3, 1.455e-4]))
    rec["pkg_tau"] = v("package_tl_tau", 6.141e-3)
    rec["pkg_Z_c"] = _cases(block, "package_Z_c", 78.2)
    n_zc, n_el_zc = rec["pkg_Z_c"].shape
    if n_el_zc != n_el:
        raise ConfigError("tx rx pairs must have the same number of element entries as TX, NEXT, FEXT, Rx")
    if n_el_zc == 2:
        _pad_two_element_cases(rec, n_cases, n_el, n_zc)
    return rec


# ------------------------------------------------------------------ the sheet

def _convert_mat(x):
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            out = np.empty(x.shape, dtype=object)
            for idx in np.ndindex(x.shape):
                out[idx] = _convert_mat(x[idx])
            return out
        if x.dtype.kind == "U":
            return str(x.squeeze()) if x.size else ""
        if x.size == 0:
            return _empty()  # an empty matrix, [] (a spreadsheet reader gives NaN for an empty cell instead)
        a = np.squeeze(x).astype(float)
        return float(a) if a.ndim == 0 else a
    return x


def load_parameter_sheet(path: str | Path) -> np.ndarray:
    """The settings cell of a COM config file: .mat (variable ``parameter``), .xlsx (sheet
    ``COM_Settings``) or .csv.

    Parameters
    ----------
    path : str or Path

    Returns
    -------
    numpy.ndarray
        2-D object array: str for text, float for numbers, NaN for empty cells.
    """
    path = Path(path)
    ext = path.suffix.lower()
    if ext == ".mat":
        return _convert_mat(sio.loadmat(path, squeeze_me=False)["parameter"])
    if ext == ".csv":
        import csv

        text = path.read_text(encoding="utf-8-sig", errors="replace")
        rows = [[_csv_cell(v) for v in r] for r in csv.reader(text.splitlines())]
        n = max((len(r) for r in rows), default=0)
        cell = np.full((len(rows), n), math.nan, dtype=object)
        for i, r in enumerate(rows):
            cell[i, : len(r)] = r
        return cell
    cell, _ = read_com_sheet(path)
    return cell


def _csv_cell(v: str):
    v = v.strip()
    if v == "":
        return math.nan
    try:
        return float(v)
    except ValueError:
        return v


def _today() -> str:
    d = datetime.date.today()
    return f"{d.day:02d}-{d.strftime('%b')}-{d.year}"


def read_parameters(path: str | Path, command: dict | None = None) -> Parameters:
    """The parameters of a COM config file.

    Parameters
    ----------
    path : str or Path
        Config file: .mat holding the cell ``parameter``, the official .xlsx, or .csv.
    command : dict, optional
        As for :func:`parameters_from_sheet`.

    Returns
    -------
    Parameters

    Notes
    -----
    With ``SAVE_CONFIG2MAT`` or ``CONFIG2MAT_ONLY`` set, the whole sheet is saved next to ``path``
    as ``<name>.mat`` (not when ``path`` is that file), package blocks included, so the .mat gives
    the same run.
    """
    path = Path(path)
    sheet = load_parameter_sheet(path)
    par = parameters_from_sheet(sheet, command)
    target = path.with_suffix(".mat")
    if (_true(par.display.save_config_to_mat) or _true(par.display.config_to_mat_only or 0)) and target.resolve() != path.resolve():
        sio.savemat(target, {"parameter": sheet})
    return par


def _block_rows(sheet: np.ndarray, label: str) -> list[int]:
    return [r for r in range(sheet.shape[0]) if isinstance(sheet[r, 0], str) and sheet[r, 0] == label]


def parameters_from_sheet(sheet, command: dict | None = None) -> Parameters:
    """The parameters of a settings cell.

    Parameters
    ----------
    sheet : array_like
        2-D object array of cells (see :func:`load_parameter_sheet`).
    command : dict, optional
        The command line's controls, ``TESTING``, ``TDMODE``, ``GET_FD`` and ``CONFIG2MAT_ONLY``; not modified. ``TDMODE`` and
        ``GET_FD`` give defaults for the sheet entries of the same meaning.

    Returns
    -------
    Parameters
        In the units its fields state (frequencies in Hz, capacitances in F, package lengths in mm), with the package blocks by
        name (see :func:`read_package_block`) when the sheet has ``.START`` blocks. What :func:`derive_parameters` adds is not there yet.

    Raises
    ------
    MissingParameterError
        A mandatory parameter is missing.
    ConfigError
        Inconsistent or invalid settings.

    Notes
    -----
    ``M`` (samples per UI) and ``R_0`` are mandatory. ``RESULT_DIR`` uses the platform's path
    separator, and ``{date}`` in it becomes today's date (dd-Mmm-yyyy).
    """
    sheet = _cells(sheet)
    command = dict(command or {})
    par = Parameters()
    par.display.testing = command.get("TESTING")
    par.display.config_to_mat_only = command.get("CONFIG2MAT_ONLY")
    par.file.td_input = command.get("TDMODE")
    par.file.get_fd = command.get("GET_FD")
    par.display.save_keyword_file = sheet_value(sheet, "SAVE_KEYWORD_FILE", 0)

    # package blocks: rows from the first .START down are not plain parameters
    starts, ends = _block_rows(sheet, ".START"), _block_rows(sheet, ".END")
    if starts:
        if len(starts) != len(ends):
            raise ConfigError("Number of .START and .END must be the same")
        par.package.blocks = {sheet[s, 1]: read_package_block(sheet[s + 1: e]) for s, e in zip(starts, ends)}
        sheet = sheet[: starts[0]]

    def v(name, default=REQUIRED, evaluate=True):
        return sheet_value(sheet, name, default, evaluate)

    def flag(name, default=REQUIRED):
        return sheet_value(sheet, name, default, False)

    names = flag("PKG_NAME", "")
    names = "" if _is_nan(names) else names
    if _is_empty(names):
        par.package.names = []
    else:
        if not isinstance(names, str):
            raise ConfigError("PKG_NAME must be text")
        par.package.names = names.split()
        if par.package.blocks is None:
            raise ConfigError("PKG_NAME can only be used if .START blocks for package parameters are used")
        for n in par.package.names:
            if n not in par.package.blocks:
                raise ConfigError(f'Package Block "{n}" not found')

    par.display.c = np.array([0.4e-12, 0.4e-12])
    par.display.alen = np.array([20.0, 30.0, 550.0])
    par.display.az = np.array([100.0, 120.0, 100.0])
    par.file.kappa1 = v("kappa1", 1)
    par.file.kappa2 = v("kappa2", 1)
    par.tx.dynamic_ffe = flag("Dynamic TXFFE", 1)
    par.dfe.floating_development = flag("FloatingDFE_Development", 1)

    # frequencies (sheet in GHz)
    par.signal.f_baud_hz = flag("f_b") * 1e9
    par.file.f_2_hz = v("f_2", par.signal.f_baud_hz / 1e9) * 1e9
    par.file.f_2_ild_hz = v("f_2_ILD", par.file.f_2_hz / 1e9) * 1e9
    par.file.f_min_hz = flag("f_min") * 1e9
    par.file.f_1_hz = v("f_1", par.file.f_min_hz / 1e9) * 1e9
    par.file.delta_f_hz = flag("Delta_f") * 1e9
    par.tx.c0_min = flag("c(0)")

    # Tx FFE: c(-1), c(-2), ... and c(1), c(2), ... as far as the sheet goes
    if _true(par.tx.dynamic_ffe):
        for sign, prefix in (("-", "cm"), ("", "cp")):
            k = 1
            while True:
                value, found = find_sheet_value(sheet, f"c({sign}{k})", evaluate=True)
                if not found:
                    break
                par.tx.ffe_steps[f"{prefix}{k}"] = value
                k += 1
    else:
        for name, field in (("c(-4)", "cm4"), ("c(-3)", "cm3"), ("c(-2)", "cm2"), ("c(-1)", "cm1"),
                            ("c(1)", "cp1"), ("c(2)", "cp2"), ("c(3)", "cp3")):
            par.tx.ffe_steps[field] = v(name, 0)

    # DFE and Rx FFE
    par.dfe.n_taps = flag("N_b")
    par.dfe.n_v = v("N_v", par.dfe.n_taps)
    par.report.d_p = v("D_p", 4)
    par.report.n_p = v("N_p", 400)
    par.dfe.n_bx = v("N_bx", par.dfe.n_taps)
    par.dfe.n_bg = v("N_bg", 0)
    par.dfe.n_bf = v("N_bf", 6)
    par.dfe.n_bmax = v("N_f", par.dfe.n_taps)  # COM reads N_bmax from N_f
    par.dfe.n_f = v("N_f", par.dfe.n_taps)
    if _true(np.asarray(par.dfe.n_bg) == 0):
        par.dfe.n_bmax = par.dfe.n_taps
    par.dfe.bmaxg = v("bmaxg", 0.2)
    par.dfe.b_float_rss_max = v("B_float_RSS_MAX", 0)
    par.dfe.n_tail_start = v("N_tail_start", 0)
    par.dfe.step = v("N_b_step", 0)
    par.ffe.pre_len = v("ffe_pre_tap_len", 0)
    par.ffe.cmx = par.ffe.pre_len
    par.ffe.post_len = v("ffe_post_tap_len", 0)
    par.ffe.cpx = par.ffe.post_len
    par.ffe.step_size = v("ffe_tap_step_size", 0)
    par.ffe.stepz = par.ffe.step_size
    for field, name, default in (("main_cursor_min", "ffe_main_cursor_min", 1), ("pre_tap1_max", "ffe_pre_tap1_max", 0.7),
                                 ("post_tap1_max", "ffe_post_tap1_max", 0.7), ("tapn_max", "ffe_tapn_max", 0.7),
                                 ("backoff", "ffe_backoff", 0)):
        setattr(par.ffe, field, v(name, default))
    par.ffe.use = _true(np.asarray(par.ffe.cmx) != 0) or _true(np.asarray(par.ffe.cpx) != 0)
    par.ffe.noise_ui = v("num_ui_RXFF_noise", 2048)
    par.file.f_lim_hz = v("flim", 1000e9)
    if _true(np.asarray(par.file.f_lim_hz) < 1000):
        par.file.f_lim_hz = par.file.f_lim_hz * 1e9  # given in GHz

    # CTLE
    par.ctle.g_dc2_db = v("g_DC_HP", _empty())
    par.ctle.f_hp_hz = 1e9 * v("f_HP_PZ", _empty())
    par.ctle.f_hp_z_hz = 1e9 * v("f_HP_Z", _empty())
    par.ctle.f_hp_p_hz = 1e9 * v("f_HP_P", _empty())
    par.search.min_veo_v = v("EH_min", 0)
    par.search.max_veo_v = v("EH_max", math.inf)
    par.search.min_veo_test_mv = v("EH_min_test", 0)
    par.search.min_veo_test_mv = v("Min_VEO_Test", par.search.min_veo_test_mv)
    par.ctle.kind = flag("CTLE_type", "CL93")
    if not _is_empty(par.ctle.g_dc2_db):
        par.ctle.kind = "CL120d"
    if not _is_empty(par.ctle.f_hp_z_hz):
        par.ctle.kind = "CL120e"
    par.ctle.g_dc_db = v("g_DC")
    par.ctle.f_p1_hz = 1e9 * v("f_p1", par.signal.f_baud_hz / 4)
    par.ctle.f_p2_hz = 1e9 * v("f_p2", par.signal.f_baud_hz)
    par.ctle.f_z_hz = 1e9 * v("f_z", par.signal.f_baud_hz / 4)
    if par.ctle.kind == "CL120e":  # the zero as TD_CTLE expects it for the 120e equation
        par.ctle.f_z_hz = par.ctle.f_z_hz / 10.0 ** (np.asarray(par.ctle.g_dc_db, dtype=float) / 20)
    par.ctle.gdc_min = v("GDC_MIN", 0)
    par.ffe.cursor_gain = v("crusor_gain", 0)  # (sic) COM's keyword

    # signal levels, error ratios, noise
    par.tx.a_v = v("A_v", 0.5)
    par.tx.a_fe = v("A_fe", 0.5)
    par.tx.a_ne = v("A_ne", 0.5)
    par.tx.a_ft = v("A_ft", par.tx.a_fe)
    par.tx.a_nt = v("A_nt", par.tx.a_ne)
    par.signal.n_levels = flag("L")
    par.signal.der_target = flag("DER_0")
    par.signal.der_cdr = v("DER_CDR", 1e-2)
    par.rx.n_qb = v("N_qb", 0)
    par.rx.p_qc = v("P_qc", 2 * par.signal.der_target)
    par.rx.clip_method = flag("Clip Method", "Slow")
    par.signal.der_peak = v("P_peak", par.signal.der_target)
    par.report.pass_threshold_db = flag("COM Pass threshold", 0)
    par.noise.add_rx_noise = v("add_rx_noise", par.report.pass_threshold_db)
    par.report.erl_pass_threshold_db = flag("ERL Pass threshold", 0)
    par.report.vec_pass_threshold_db = flag("VEC Pass threshold", 0)
    par.noise.sigma_rj_ui = flag("sigma_RJ")
    par.noise.a_dd_ui = flag("A_DD")
    par.noise.eta_0_v2_per_ghz = flag("eta_0")
    par.report.trunc = v("trunc", 128)
    par.report.trunc = v("N_tc", par.report.trunc)
    par.noise.q_budget_adj = v("Q_budget_adj", 0)
    par.tx.snr_tx_db = v("SNR_TX")
    par.tx.snr_tx_on_signal = flag("S_tn_w_AM", 0)
    par.signal.rlm = flag("R_LM")
    par.signal.samples_per_ui = v("M")
    par.rx.sample_adjust = v("sample_adjustment", np.array([0.0, 0.0]))
    par.rx.ts_anchor = v("ts_anchor", 0)

    # DFE tap limits: bmax(1:N_b), b_max(2..N_b) for the others; bmin likewise
    n_b = int(math.floor(float(par.dfe.n_taps))) if np.size(par.dfe.n_taps) == 1 else 0
    par.dfe.bmax = _fill(n_b, flag("b_max(1)"))
    if _is_empty(par.dfe.bmax):
        par.dfe.bmin = par.dfe.bmax
    else:
        par.dfe.bmin = _fill(n_b, v("b_min(1)", -par.dfe.bmax[0]))
    if _true(np.asarray(par.dfe.n_taps) >= 2):
        par.dfe.bmax[1:] = _tail(n_b, v("b_max(2..N_b)", 0.2))
        par.dfe.bmin[1:] = _tail(n_b, v("b_min(2..N_b)", -par.dfe.bmax[1:]))
    par.dfe.bmax, par.dfe.bmin = _scalar_if_one(par.dfe.bmax), _scalar_if_one(par.dfe.bmin)

    par.ctle.g_qual = v("G_Qual", _empty())
    par.ctle.g2_qual = v("G2_Qual", _empty())
    if not _is_empty(par.ctle.g_qual) or not _is_empty(par.ctle.g2_qual):
        gq = _matrix(par.ctle.g_qual) if np.size(par.ctle.g_qual) else _empty()
        if gq.shape[0] != _length(par.ctle.g2_qual):
            raise ConfigError("gqual and g2qual size mismatch")
        if gq.shape[1] != 2:
            raise ConfigError("gqual must be Nx2 matrix")

    # package and board (Table 93A-1 units: nF and nH in the sheet)
    par.package.c_ball_f = v("C_p", 0) * 1e-9
    par.package.c_die_f = v("C_d", 0) * 1e-9
    par.package.l_comp_h = v("L_s", 0) * 1e-9
    par.package.c_bump_f = v("C_b", 0) * 1e-9
    par.file.z0_ohm = v("R_0")
    par.package.c_via_f = v("C_v", 0) * 1e-9
    par.package.r_die_ohm = v("R_d", np.array([50.0, 50.0]))
    par.file.z_t_ohm = v("Z_t", par.file.z0_ohm)
    par.report.tr_tdr_ns = v("TR_TDR", 8e-3)
    default_zp = "[ 8  24 30 45 ; 1  1   1 1;  1 1  1  1 ; 0.5 0.5  0.5  0.5   ]"
    par.package.lengths_tx_mm = _cases(sheet, "z_p (TX)", default_zp)
    n_cases, n_el = par.package.lengths_tx_mm.shape
    par.package.n_segments = _flex(n_el)
    par.board.c_near_f = v("C_0", 0) * 1e-9
    par.board.c_far_f = v("C_1", 0) * 1e-9
    for side, label in (("next", "NEXT"), ("fext", "FEXT"), ("rx", "RX")):
        cases = _cases(sheet, f"z_p ({label})", default_zp)
        setattr(par.package, f"lengths_{side}_mm", cases)
        if cases.shape != (n_cases, n_el):
            raise ConfigError("All TX, NEXT, FEXT, Rx cases must agree")
    par.package.gamma_coeffs = v("package_tl_gamma0_a1_a2", np.array([0.0, 1.734e-3, 1.455e-4]))
    par.package.tau_ns_per_mm = v("package_tl_tau", 6.141e-3)
    par.package.z_c_ohm = _cases(sheet, "package_Z_c", "[92 92 ; 70 70; 80 80; 100 100]")
    n_zc, n_el_zc = par.package.z_c_ohm.shape
    if n_el_zc != n_el:
        raise ConfigError("tx rx pairs must have the same number of element entries as TX, NEXT, FEXT, Rx")
    if n_el_zc == 2:
        if n_cases == 0:
            raise ConfigError("no package test cases")
        _pad_package(par, n_cases, n_el, n_zc)
    par.package.tx_ffe_preset = v("PKG_Tx_FFE_preset", 0)
    par.board.gamma_coeffs = v("board_tl_gamma0_a1_a2", np.array([0.0, 4.114e-4, 2.547e-4]))
    par.board.tau_ns_per_mm = v("board_tl_tau", 6.191e-3)
    par.board.z_c_ohm = v("board_Z_c", 109.8)
    for side, label, default in (("tx", "TX", 151), ("next", "NEXT", 72), ("fext", "FEXT", 72), ("rx", "RX", 151)):
        setattr(par.board, f"length_{side}_mm", v(f"z_bp ({label})", default))

    # less common and deprecated parameters
    par.file.port_order = v("Port Order", np.array([1.0, 3.0, 2.0, 4.0]))
    par.report.delta_il = flag("delta_IL", 1)
    par.file.f_v, par.file.f_f, par.file.f_n, par.rx.f_r = (v(name, 4) for name in ("f_v", "f_f", "f_n", "f_r"))
    par.rx.bt_cutoff = v("TDR_f_BT_3db", 0.4730)
    par.rx.bt_order = flag("BTorder", 4)
    par.rx.rc_start_hz = flag("RC_Start", par.signal.f_baud_hz / 2)
    par.rx.rc_end_hz = flag("RC_end", par.signal.f_baud_hz * par.rx.f_r)
    par.report.beta_x = flag("beta_x", 0)
    par.report.rho_x = flag("rho_x", 0.618)
    par.report.tfx_ns = v("fixture delay time", -1)
    par.report.grr_limit = flag("Grr_limit", 1)
    par.report.grr = flag("Grr", par.report.grr_limit)
    par.report.gx = flag("Gx", 0)
    if not isinstance(par.report.gx, str) and np.size(par.report.gx) == 1 and par.report.gx == 1:
        par.report.grr = 2
    par.search.non_zero_local = v("Non-zero Local Search Method", 0)
    par.search.min_radius = v("Overwrite Minimum Radius", _empty())
    par.search.local = v("Local Search", 0)
    par.report.tukey_window = v("Tukey_Window", 0)
    par.response.zero_pad_window_fb = v("zero_pad_tukey_window_in_fb", 0)
    par.noise.crest_factor = v("Noise_Crest_Factor", 0)
    par.noise.ac_cm_rms_v = v("AC_CM_RMS", 0)
    par.noise.ac_cm_max_hz = v("ACCM_MAX_Freq", par.signal.f_baud_hz)
    par.report.t_o_mui = v("T_O", 0)  # mUI
    par.report.t_o_mui = v("T_h", par.report.t_o_mui)
    par.report.samples_for_c2m = v("samples_for_C2M", 100)
    par.report.histogram_window = flag("Histogram_Window_Weight", "rectangle")
    par.report.sigma_r = v("sigma_r", 0.020)
    par.report.qr = v("Qr", par.report.sigma_r)
    par.report.ql = v("QL", par.report.t_o_mui / par.report.qr / 1000)
    par.report.skew_ps = v("skew_ps", 0)
    par.package.imbalance_z = v("imb_Z_fctr", 1)
    par.package.imbalance_c = v("imb_C_fctr", 1)
    par.noise.awgn_mv = par.noise.ac_cm_rms_v
    par.report.flip = v("flip", 0)
    par.noise.f_hp_hz = v("f_hp", 0)
    par.noise.q = v("Q", 0)
    par.ffe.floating = False
    par.dfe.floating = _true(np.asarray(par.dfe.n_bg) > 0)
    if par.ffe.use:
        par.dfe.floating = False
        par.ffe.floating = _true(np.asarray(par.dfe.n_bg) > 0)
    par.file.tx_p_skew_ps, par.file.tx_n_skew_ps = v("Txpskew", 0), v("Txnskew", 0)
    par.file.rx_p_skew_ps, par.file.rx_n_skew_ps = v("Rxpskew", 0), v("Rxnskew", 0)
    par.report.t_dev = flag("T_dev", 1)

    _read_controls(sheet, par, command)

    preset = v("preset_txffe", _empty())
    if not _is_empty(preset):
        rows = _matrix(preset)
        if _length(preset) > rows.shape[0]:
            raise ConfigError("preset_txffe: one preset per row")
        par.tx.presets = [{"txffe": rows[k].copy()} for k in range(_length(preset))]

    if par.package.names:
        _select_packages(par)
    return par


class SheetEntry(NamedTuple):
    """One parameter read from a COM settings sheet: its name, value and the value's cell."""

    key: str      #: the name as spelled in the sheet; ``"<block>/<name>"`` inside a package block
    name: str     #: the name cell's text
    value: Any    #: the value cell (str, float, NaN for empty)
    row: int      #: 0-based row of the value cell
    col: int      #: 0-based column of the value cell
    block: str    #: the package block (``.START`` name), or "" for a plain parameter

    @property
    def cell(self) -> str:
        """The value cell in A1 notation (the sheet's own cell for .xlsx; the same position of the
        ``parameter`` cell array for .mat)."""
        return cell_a1(self.row, self.col)


def cell_a1(row: int, col: int) -> str:
    """0-based (row, col) in A1 notation.

    Examples
    --------
    >>> cell_a1(0, 1), cell_a1(9, 26), cell_a1(2, 701)
    ('B1', 'AA10', 'ZZ3')
    """
    letters, c = "", int(col) + 1
    while c:
        c, rem = divmod(c - 1, 26)
        letters = chr(65 + rem) + letters
    return f"{letters}{int(row) + 1}"


def sheet_entries(sheet, command: dict | None = None) -> tuple[list[SheetEntry], list[str]]:
    """The parameters read from a settings cell, with their cells, and the names looked for that the
    sheet does not have.

    Runs :func:`parameters_from_sheet` and records every name it looks up (case-insensitively):
    those found become :class:`SheetEntry` values (plain parameters above the first ``.START`` and
    each package block's rows); the names looked up but absent are the parameters the reader would
    take from the sheet if they were there (its defaults apply now).

    Parameters
    ----------
    sheet : array_like
        2-D object array of cells (see :func:`load_parameter_sheet`).
    command : dict, optional
        As for :func:`parameters_from_sheet` (the command line's controls).

    Returns
    -------
    entries : list of SheetEntry
        In the order they are read, package blocks last.
    absent : list of str
        Names looked up and not found.

    Notes
    -----
    The lookups are recorded per context (:class:`contextvars.ContextVar`), so concurrent reads do
    not interfere; recording them changes no value. Used by
    :func:`linkelf.profiles.standard.standard_profile` to give every parameter of a standard profile
    its sheet cell.
    """
    sheet = _cells(sheet)
    token = _LOOKUPS.set([])
    try:
        parameters_from_sheet(sheet, command)
        lookups = list(_LOOKUPS.get())
    finally:
        _LOOKUPS.reset(token)
    starts, ends = _block_rows(sheet, ".START"), _block_rows(sheet, ".END")
    top = sheet[: starts[0]] if starts else sheet
    entries: list[SheetEntry] = []
    seen: set[str] = set()
    absent: list[str] = []
    found_names: set[str] = set()
    for name, found in lookups:
        key = name.lower()
        if found:
            found_names.add(key)
        if key in seen:
            continue
        hits = _locate(top, name)
        if len(hits) == 1:
            seen.add(key)
            r, c = hits[0]
            entries.append(SheetEntry(str(top[r, c]), str(top[r, c]), sheet[r, c + 1], r, c + 1, ""))
    for name, found in lookups:
        key = name.lower()
        if not found and key not in found_names and key not in {a.lower() for a in absent}:
            absent.append(name)
    for s, e in zip(starts, ends):
        label = str(sheet[s, 1])
        for r in range(s + 1, e):
            n = sheet[r, 0]
            if isinstance(n, str) and n.lower() in found_names and sheet.shape[1] > 1:
                entries.append(SheetEntry(f"{label}/{n}", n, sheet[r, 1], r, 1, label))
    return entries, absent


def _put(par: Parameters, path: str, value) -> None:
    """Set a field by its ``"group.field"``: the tables of the reader name fields this way."""
    group, field = path.split(".")
    setattr(getattr(par, group), field, value)


def _fill(n: int, value) -> np.ndarray:
    """``x(1:n) = value`` for a new row vector x."""
    if n <= 0:
        return _empty()
    value = np.asarray(value, dtype=float)
    if value.size not in (1, n):
        raise ConfigError(f"b_max(1)/b_min(1): {value.size} values for {n} DFE taps")
    return np.broadcast_to(value.reshape(-1) if value.size > 1 else value.reshape(()), (n,)).astype(float)


def _tail(n: int, value) -> np.ndarray:
    value = np.asarray(value, dtype=float).reshape(-1)
    if value.size not in (1, n - 1):
        raise ConfigError(f"DFE tap limits 2..N_b: {value.size} values for {n - 1} taps")
    return value


def _scalar_if_one(a):
    return float(a[0]) if np.size(a) == 1 else a


def _read_controls(sheet: np.ndarray, par: Parameters, command: dict) -> None:
    """The controls of a run, and the few other values that depend on them."""

    def flag(name, default=REQUIRED):
        return sheet_value(sheet, name, default, False)

    for field, name, default in (
            ("display.timestamp", "TIMESTAMP", 0), ("display.write_csv_transposed", "WRITE_CSV_TRANSPOSED", 0),
            ("search.do_not_compute_margin", "DO_NOT_COMPUTE_COM", 0)):
        _put(par, field, flag(name, default))
    par.search.do_not_compute_margin = flag("NO_COM", par.search.do_not_compute_margin)
    par.board.include = flag("Include PCB")
    for field, name, default in (
            ("display.exit_if_deployed", "exit if deployed", 0), ("ctle.include", "INCLUDE_CTLE", 1),
            ("search.exe_mode", "EXE_MODE", 1), ("rx.include_filter", "INCLUDE_TX_RX_FILTER", 1),
            ("noise.force_bin", "Force PDF bin size", 0), ("noise.bin_v", "PDF bin size", 1e-5),
            ("display.debug", "DIAGNOSTICS", False), ("display.display_window", "DISPLAY_WINDOW", True),
            ("display.csv_report", "CSV_REPORT", True), ("display.save_td", "SAVE_TD", False),
            ("display.save_figures", "SAVE_FIGURES", False), ("display.save_figure_to_csv", "SAVE_FIGURE_to_CSV", False)):
        _put(par, field, flag(name, default))
    par.file.get_fd = flag("Display frequency domain", command.get("GET_FD", True))
    par.package.include = flag("INC_PACKAGE", True)
    par.report.ew = flag("EW", False)
    par.package.ideal_tx = flag("IDEAL_TX_TERM", False)
    par.package.ideal_rx = flag("IDEAL_RX_TERM", False)
    par.file.td_input = flag("TDMODE", command.get("TDMODE", False))
    par.display.ft_coop = flag("FT_COOP", False)
    result_dir = flag("RESULT_DIR")
    if not isinstance(result_dir, str):
        raise ConfigError("RESULT_DIR must be text")
    par.display.result_dir = result_dir.replace("\\", os.sep).replace("{date}", _today())
    for field, name, default in (
            ("display.bread_crumbs", "BREAD_CRUMBS", False), ("display.bread_crumbs_fields", "BREAD_CRUMBS_FIELDS", ""),
            ("display.contribution_curves", "COM_CONTRIBUTION", 0), ("response.enforce_causality", "Enforce Causality", 0),
            ("response.ec_rel_tol", "Enforce Causality REL_TOL", 1e-2), ("response.ec_diff_tol", "Enforce Causality DIFF_TOL", 1e-3),
            ("response.ec_pulse_tol", "Enforce Causality pulse start tolerance", 0.01)):
        _put(par, field, flag(name, default))
    par.package.case_select = sheet_value(sheet, "z_p select", 1, True)
    for field, name, default in (
            ("calibration.rx", "RX_CALIBRATION", False), ("calibration.psd", "PSDRXCAL", False),
            ("calibration.rit_ref", "RIT_REF_PTR", "clause_179"), ("calibration.sigma_step_v", "Sigma BBN step", 5e-3),
            ("calibration.bbn_q", "BBN Q factor", 5), ("calibration.force_bbn_q", "Force BBN Q factor", False)):
        _put(par, field, flag(name, default))
    par.tx.t_r_ns = sheet_value(sheet, "T_r", 8e-3, True)
    par.report.rl_norm_test = flag("ERL_FOM", 1)
    par.tx.t_r_meas_point = flag("T_r_meas_point", 0)
    par.tx.t_r_filter_type = flag("T_r_filter_type", 0)
    par.tx.force_t_r = flag("FORCE_TR", False)
    if _true(par.tx.force_t_r):
        par.tx.t_r_meas_point, par.tx.t_r_filter_type = 0, 1
    for field, name, default in (("report.tdr", "TDR", False), ("report.tdr_duration", "TDR_duration", 5), ("report.tdr_n", "N", 0),
                                 ("package.worst_case_port_z", "WC_PORTZ", False)):
        _put(par, field, flag(name, default))
    par.report.t_k_s = flag("T_k", 0.6) * 1e-9
    par.report.erl_only = flag("ERL_ONLY", 0)
    par.report.erl = flag("ERL", False)
    par.report.ptdr = 1 if _true(par.report.erl) else 0
    par.report.modal_erl = flag("Report_Modal_ERL", "0")
    par.report.show_board = flag("SHOW_BRD", 0)
    if _true(par.package.worst_case_port_z):
        par.report.tdr = 1
    for field, name, default in (
            ("report.tdr_with_tx_package", "TDR_W_TXPKG", 0), ("rx.bessel_thomson", "Bessel_Thomson", False),
            ("report.tdr_butterworth", "TDR_Butterworth", True), ("rx.butterworth", "Butterworth", 1),
            ("rx.raised_cosine", "Raised_Cosine", 0), ("board.inc_reflect", "inc_reflect_board", 0),
            ("report.auto_tfx", "AUTO_TFX", 0), ("noise.limit_jitter_to_dfe_span", "LIMIT_JITTER_CONTRIB_TO_DFE_SPAN", False),
            ("response.truncation_threshold", "Impulse response truncation threshold", 1e-3),
            ("response.interp_mag", "S-parameter magnitude extrapolation policy", "linear_trend_to_DC"),
            ("response.interp_phase", "S-parameter phase extrapolation policy", "extrap_cubic_to_dc_linear_to_inf"),
            ("response.zero_pad", "ZERO_PAD", 0), ("report.pmd_type", "PMD_type", "C2C")):
        _put(par, field, flag(name, default))
    par.report.phy = flag("PHY", par.report.pmd_type)
    if isinstance(par.report.phy, str) and par.report.phy.lower() == "c2m":
        par.report.ew = True
    else:
        par.report.t_o_mui = 0  # C2C samples at the reference point
    if _true(np.asarray(par.search.min_veo_v) != 0) and isinstance(par.report.phy, str) and par.report.phy.lower() == "c2c":
        par.report.phy = "C2Mcom"
    par.report.tdecq = flag("TDECQ", 0)
    tdecq = par.report.tdecq
    if not ((isinstance(tdecq, str) and tdecq.lower() in ("none", "vma"))
            or (not isinstance(tdecq, str) and np.size(tdecq) == 1 and tdecq == 0)):
        raise ConfigError(f"{tdecq if isinstance(tdecq, str) else _number_text(tdecq)} unrecognized TDECQ keyword")
    runtag = flag("RUNTAG", "")
    par.file.runtag = "" if _is_nan(runtag) or _is_empty(runtag) else (
        runtag if isinstance(runtag, str) else _number_text(runtag))
    par.rx.cdr = flag("CDR", "MM")
    par.search.speed_up = sheet_value(sheet, "Optimize_loop_speed_up", 0, True)
    for field, name, default in (
            ("report.simple_ep_model", "Use simple error propagation model", False),
            ("report.nburst", "Max burst length calculated", 0), ("report.error_propagation_margin", "Error propagation COM margin", 0),
            ("noise.use_eta0_psd", "USE_ETA0_PSD", 0), ("display.save_config_to_mat", "SAVE_CONFIG2MAT", 0),
            ("display.plot_cm", "PLOT_CM", 0), ("report.cm_mask", "CM_MASK_REPORT", 0)):
        _put(par, field, flag(name, default))
    par.response.extrap_from = sheet_value(sheet, "fraction_of_F_range_start_extrap_from", 0.75, True)
    par.report.compute_riln = flag("COMPUTE_RILN", 0)
    par.report.compute_tdiln = flag("COMPUTE_TDILN", par.report.compute_riln)
    par.display.save_keyword_file = flag("SAVE_KEYWORD_FILE", 0)
    par.tx.snr_with_c0 = flag("SNR_TXwC0", 0)
    par.rx.mlsd = flag("MLSD", 0)
    par.rx.mlse = flag("MLSE", par.rx.mlsd)
    if _true(np.asarray(par.rx.mlse) != 0):
        if _true(np.asarray(par.report.t_o_mui) != 0):
            raise ConfigError("MLSE is not supported with VEC (T_O > 0)")
        par.display.contribution_curves = 0  # not available with MLSE
    par.ffe.float_ctl = flag("RXFFE FLOAT CTL", "FOM")
    par.ffe.tap_constraint = flag("RXFFE TAP CONSTRAINT", "Unity Cursor")
    if _true(par.rx.mlse) and _true(np.asarray(par.dfe.n_taps) == 0):
        raise ConfigError("At least DFE 1 must be set to use MLSE")
    for field, name, default in (
            ("display.time_axis", "TIME_AXIS", "UI"), ("noise.crosstalk", "Do_XT_Noise", 1), ("ffe.snr", "FFE_SNR", 1),
            ("noise.colored", "Do_Colored_Noise", 1), ("noise.white", "Do_White_Noise", 0),
            ("ffe.opt_method", "FFE_OPT_METHOD", "MMSE"), ("search.ts_mode", "TS_SRCH_MODE", "full-sweep")):
        _put(par, field, flag(name, default))
    if _true(par.file.td_input):  # time-domain input: no frequency-domain steps
        par.file.get_fd, par.report.erl_only, par.report.erl, par.report.ptdr, par.report.tdr = False, 0, 0, 0, 0
        par.calibration.rx, par.calibration.psd = 0, 0
    if _true(par.calibration.rx) and par.ffe.opt_method == "MMSE" and par.ffe.use:
        par.calibration.psd, par.calibration.rx = 1, 0
    par.report.acbw = flag("ACBW", 0)
    if _true(par.calibration.psd):
        if _true(par.calibration.rx):
            raise ConfigError("RX Calibration must be turned off when PSDRXCAL is enabled")
        if par.ffe.opt_method != "MMSE":
            raise ConfigError('FFE Method must be "MMSE" when PSDRXCAL is enabled')
        if not par.ffe.use:
            raise ConfigError("RxFFE must be enabled when PSDRXCAL is enabled")
    par.report.sndr_ref = flag("SNDR_REF", 0)


def _select_packages(par: Parameters) -> None:
    """PKG_NAME: take the package values from the named blocks (first: Tx side, second: Rx side)."""
    p = par.package
    names = p.names
    if len(names) == 1:
        names = p.names = [names[0], names[0]]
    tx, rx = p.blocks[names[0]], p.blocks[names[1]]
    for name, field in (("C_pkg_board", "c_ball_f"), ("R_diepad", "r_die_ohm")):  # [Tx value, Rx value]
        t, r = np.ravel(tx[name], order="F"), np.ravel(rx[name], order="F")
        if r.size < 2:
            raise ConfigError(f"package {names[1]}: {name} needs TX and RX values")
        setattr(p, field, np.array([t[0], r[1]]))
    t, r = _matrix(tx["pkg_Z_c"])[0], _matrix(rx["pkg_Z_c"])[1]
    if t.size != r.size:
        raise ConfigError("package_Z_c sizes of the TX and RX packages differ")
    p.z_c_ohm = np.vstack([t, r])
    p.lengths_tx_mm, p.lengths_fext_mm, p.gamma_coeffs, p.tau_ns_per_mm = (tx[k] for k in ("z_p_tx_cases", "z_p_fext_cases",
                                                                                          "pkg_gamma0_a1_a2", "pkg_tau"))
    par.tx.a_v, par.tx.a_fe = tx["a_thru"], tx["a_fext"]
    par.tx.a_ne = rx["a_next"]
    p.lengths_rx_mm, p.lengths_next_mm = rx["z_p_rx_cases"], rx["z_p_next_cases"]


# ------------------------------------------------------------------ parameter sizes

def expand_parameter_sizes(par: Parameters) -> None:
    """Expand scalar entries, in place, to the vector lengths the engine's later steps index.

    Parameters
    ----------
    par : Parameters
        Each scalar among these is repeated: Tx/Rx pairs (length 2: ball, die pad, inductance, bump, via and board capacitances,
        the fixture delay, the package and board impedances and the die resistances), one per package case (the AC common-mode
        noise), one per CTLE DC gain (the CTLE's zero and poles and the second stage's), one per second CTLE gain (its corner), and
        one per selected package length (the amplitudes and the Tx SNR; two with ``worst_case_port_z``).

    Examples
    --------
    >>> par = Parameters()
    >>> par.package.c_ball_f, par.package.c_die_f, par.package.l_comp_h, par.package.c_bump_f, par.package.c_via_f = 1e-13, 0.0, 0.0, 0.0, 0.0
    >>> par.report.tfx_ns, par.board.c_near_f, par.board.c_far_f, par.package.z_c_ohm, par.board.z_c_ohm = 0.0, 0.0, 0.0, 90.0, 100.0
    >>> par.package.r_die_ohm, par.tx.a_v, par.tx.a_fe, par.tx.a_ne, par.tx.snr_tx_db = 50.0, 0.4, 0.4, 0.6, 33.0
    >>> par.ctle.f_p1_hz, par.ctle.f_p2_hz, par.ctle.f_z_hz, par.ctle.f_hp_z_hz, par.ctle.f_hp_p_hz, par.ctle.f_hp_hz = 1e10, 2e10, 1e10, 0.0, 0.0, 1e9
    >>> par.noise.ac_cm_rms_v, par.package.lengths_tx_mm, par.ctle.g_dc_db, par.ctle.g_dc2_db = 0.0, np.zeros((3, 4)), np.arange(-3.0, 1.0), np.arange(-2.0, 1.0)
    >>> par.package.case_select, par.package.worst_case_port_z = np.array([1, 2]), 0
    >>> expand_parameter_sizes(par)
    >>> par.package.r_die_ohm.tolist(), np.shape(par.ctle.f_z_hz), np.shape(par.noise.ac_cm_rms_v), par.tx.a_v.tolist()
    ([50.0, 50.0], (4,), (3,), [0.4, 0.4])
    """
    z = np.asarray(par.package.lengths_tx_mm)
    n_cases = z.shape[0] if z.ndim >= 2 else 1
    n_select = int(np.max(np.asarray(par.package.case_select)))
    pairs = ("package.c_ball_f", "package.c_die_f", "package.l_comp_h", "package.c_bump_f", "report.tfx_ns", "package.c_via_f",
             "board.c_near_f", "board.c_far_f", "package.z_c_ohm", "board.z_c_ohm", "package.r_die_ohm")
    groups = [(2, pairs), (n_cases, ("noise.ac_cm_rms_v",)),
              (np.size(par.ctle.g_dc_db), ("ctle.f_p1_hz", "ctle.f_p2_hz", "ctle.f_z_hz", "ctle.f_hp_z_hz", "ctle.f_hp_p_hz")),
              (np.size(par.ctle.g_dc2_db), ("ctle.f_hp_hz",)),
              (2 if _true(par.package.worst_case_port_z) else n_select, ("tx.a_v", "tx.a_fe", "tx.a_ne", "tx.snr_tx_db"))]
    for n, names in groups:
        for path in names:
            group, field = path.split(".")
            value = getattr(getattr(par, group), field)
            if np.size(value) == 1:
                setattr(getattr(par, group), field, float(np.ravel(value)[0]) * np.ones(n))


def derive_parameters(par: Parameters) -> Parameters:
    """Fill in what follows from the sheet's values, before the channels are read.

    The unit interval, the sample step, the RMS symbol value of the PAM levels at a unit peak, the receiver filter cut-offs (fractions of
    the baud rate), which entries of R_d are the dies, an unset port order cleared, and the scalars the later steps index expanded
    (:func:`expand_parameter_sizes`).

    Examples
    --------
    >>> par = Parameters()
    >>> par.signal.f_baud_hz, par.signal.samples_per_ui, par.signal.n_levels, par.rx.f_r = 53.125e9, 32, 4, 0.75
    >>> par.file.port_order = np.array([np.nan])
    >>> p = derive_parameters(par)
    >>> round(p.signal.ui_s * 1e12, 3), round(p.signal.sigma_x, 6), p.file.port_order.size
    (18.824, 0.745356, 0)
    """
    signal, rx = par.signal, par.rx
    signal.ui_s = 1 / signal.f_baud_hz
    signal.sample_dt_s = signal.ui_s / signal.samples_per_ui
    signal.sigma_x = float(np.sqrt((signal.n_levels ** 2 - 1) / (3 * (signal.n_levels - 1) ** 2)))
    rx.bt_cutoff = 0.473037 * rx.f_r  # 3 dB point of the 4th-order Bessel-Thomson filter
    rx.bw_cutoff = rx.f_r
    par.package.tx_die_row, par.package.rx_die_row = 1, 2
    order = np.asarray(np.zeros(0) if par.file.port_order is None else par.file.port_order, dtype=float)
    if order.size == 0 or bool(np.any(np.isnan(order))) or (order.size == 1 and order.ravel()[0] == 0):
        par.file.port_order = np.zeros(0)
    if par.package.case_select is not None:
        expand_parameter_sizes(par)
    return par


# ------------------------------------------------------------------ command line

class ComArguments(NamedTuple):
    """The COM command line, parsed."""

    keyword: str  #: "Legacy" (default), "TD" or "Config2Mat"
    config_file: Any  #: the config file name (whatever was given)
    n_fext: Any  #: number of FEXT files (0 when left out before a file name; None when nothing follows)
    n_next: Any  #: number of NEXT files (likewise)
    files: list  #: the remaining arguments: channel files (THRU, FEXT..., NEXT...)
    td_mode: bool  #: time-domain input (pulse-response CSV files)
    get_fd: bool  #: frequency-domain steps run
    config_to_mat_only: bool  #: only convert the config to .mat


_KEYWORDS = {"legacy": "Legacy", "td": "TD", "config2mat": "Config2Mat"}


def _is_count(x) -> bool:
    """A FEXT/NEXT count: a number, or text that reads as a number."""
    if not isinstance(x, str):
        return True
    try:
        eval_numeric_text(x)
    except ValueError:
        return False
    return True


def parse_com_arguments(*args) -> ComArguments:
    """The COM command line: ``[keyword,] config_file, [n_fext, n_next,] file1, file2, ...``.

    Parameters
    ----------
    *args
        The arguments of the command line. The optional keyword (case-insensitive) is ``Legacy``,
        ``TD`` (time-domain input) or ``Config2Mat``. ``n_fext`` and ``n_next`` may be left out
        when both are 0 (the next argument is then a file name).

    Returns
    -------
    ComArguments

    Notes
    -----
    The keyword is matched case-insensitively and the matched keyword is the one used, so ``td``
    means ``TD``.

    Examples
    --------
    >>> a = parse_com_arguments("TD", "config.mat", 1, 0, "thru.csv", "fext.csv")
    >>> a.keyword, a.config_file, a.n_fext, a.n_next, a.files, a.td_mode, a.get_fd
    ('TD', 'config.mat', 1, 0, ['thru.csv', 'fext.csv'], True, False)
    >>> parse_com_arguments("config.mat", "thru.s4p")[2:5]
    (0, 0, ['thru.s4p'])
    """
    args = list(args)
    if args and not isinstance(args[0], str):
        raise ValueError("First input must be a string")
    keyword = "Legacy"
    if args and args[0].lower() in _KEYWORDS:
        keyword = _KEYWORDS[args.pop(0).lower()]
    config_file, n_fext, n_next = None, None, None
    if args and keyword in ("Legacy", "TD"):
        config_file = args.pop(0)
        if args and not _is_count(args[0]):
            n_fext, n_next = 0, 0
        else:
            n_fext = args.pop(0) if args else None
            n_next = args.pop(0) if args else None
    elif args:
        config_file = args.pop(0)
    td = keyword == "TD"
    return ComArguments(keyword, config_file, n_fext, n_next, args, td, not td, keyword == "Config2Mat")


# ------------------------------------------------------------------ text

def csv_join(items) -> str:
    """Items joined with commas, each without trailing white space.

    Parameters
    ----------
    items : iterable of str

    Returns
    -------
    str

    Examples
    --------
    >>> csv_join(["COM ", "FOM", "dB"])
    'COM,FOM,dB'
    """
    return ",".join(str(s).rstrip(" \t\n\v\f\r") for s in items)
