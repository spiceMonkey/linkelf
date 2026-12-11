"""Minimal, dependency-free reader for .xlsx worksheets (transitional and Strict OOXML).

Reads cell values as stored by Excel (for formulas: the cached result, not a recomputed one).
Handles shared strings, inline strings, numbers,
booleans and error cells (``#REF!`` etc., returned as :class:`ExcelError`). Strict OOXML
(``purl.oclc.org`` namespaces, used by some IEEE 802.3ck COM sheets) is read the same way,
which openpyxl cannot do. Standard library only (zipfile + xml.etree).
"""

from __future__ import annotations

import re
import zipfile
from pathlib import Path, PurePosixPath
from xml.etree import ElementTree as ET

__all__ = ["ExcelError", "sheet_names", "read_sheet"]


class ExcelError(str):
    """An Excel error value stored in a cell, e.g. ``#REF!`` (kept distinct from text)."""


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _children(el: ET.Element, name: str) -> list[ET.Element]:
    return [c for c in el if _local(c.tag) == name]


def _find(el: ET.Element, name: str) -> ET.Element | None:
    return next((c for c in el.iter() if _local(c.tag) == name), None)


def _attr(el: ET.Element, name: str) -> str | None:
    """Attribute by local name (relationship ids carry a namespace that differs between flavours)."""
    for k, v in el.attrib.items():
        if _local(k) == name:
            return v
    return None


def _text(el: ET.Element) -> str:
    """Concatenated text of all <t> descendants (rich-text runs included, phonetic runs excluded)."""
    parts = []
    for node in el.iter():
        name = _local(node.tag)
        if name == "rPh":  # phonetic hints are not part of the value
            continue
        if name == "t" and node.text:
            parts.append(node.text)
    return "".join(parts)


def _workbook_sheets(z: zipfile.ZipFile) -> dict[str, str]:
    """Sheet name -> zip path of its worksheet part."""
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    target = {_attr(r, "Id"): _attr(r, "Target") for r in rels if _local(r.tag) == "Relationship"}
    out = {}
    sheets = _find(wb, "sheets")
    for sh in (_children(sheets, "sheet") if sheets is not None else []):
        t = target[_attr(sh, "id")]
        path = t.lstrip("/") if t.startswith("/") else str(PurePosixPath("xl") / t)
        out[_attr(sh, "name")] = path
    return out


def sheet_names(path: str | Path) -> list[str]:
    with zipfile.ZipFile(path) as z:
        return list(_workbook_sheets(z))


_REF = re.compile(r"([A-Z]+)(\d+)")


def _col_index(letters: str) -> int:
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def _number(s: str) -> float | int:
    v = float(s)
    return v


def read_sheet(path: str | Path, name: str) -> list[list]:
    """Rows of the worksheet ``name`` from A1 to the last used cell, as lists of values.

    Values: ``str`` (text), ``float`` (number), ``bool``, :class:`ExcelError`, ``None`` (empty).
    """
    with zipfile.ZipFile(path) as z:
        parts = _workbook_sheets(z)
        if name not in parts:
            raise KeyError(f"worksheet {name!r} not found in {Path(path).name}: {list(parts)}")
        shared: list[str] = []
        if "xl/sharedStrings.xml" in z.namelist():
            sst = ET.fromstring(z.read("xl/sharedStrings.xml"))
            shared = [_text(si) for si in sst if _local(si.tag) == "si"]
        ws = ET.fromstring(z.read(parts[name]))
    cells: dict[tuple[int, int], object] = {}
    data = _find(ws, "sheetData")
    for row in (_children(data, "row") if data is not None else []):
        r_attr = row.get("r")
        for k, c in enumerate(_children(row, "c")):
            ref = c.get("r")
            if ref:
                m = _REF.fullmatch(ref)
                r, col = int(m.group(2)) - 1, _col_index(m.group(1))
            else:  # refs are optional: position follows the row and previous cell
                r, col = int(r_attr) - 1, k
            t = c.get("t", "n")
            v_el = next((x for x in c if _local(x.tag) == "v"), None)
            v = v_el.text if v_el is not None else None
            if t == "s":
                val = shared[int(v)] if v is not None else None
            elif t == "inlineStr":
                is_el = next((x for x in c if _local(x.tag) == "is"), None)
                val = _text(is_el) if is_el is not None else ""
            elif t == "str":
                val = v if v is not None else ""
            elif t == "b":
                val = None if v is None else v.strip() in ("1", "true")
            elif t == "e":
                val = ExcelError(v or "#N/A")
            elif t == "d":  # ISO date string (not used by COM sheets)
                val = v
            else:
                val = None if v is None or v == "" else _number(v)
            if val is not None:
                cells[(r, col)] = val
    if not cells:
        return []
    nrows = max(r for r, _ in cells) + 1
    ncols = max(c for _, c in cells) + 1
    grid = [[None] * ncols for _ in range(nrows)]
    for (r, c), val in cells.items():
        grid[r][c] = val
    return grid
