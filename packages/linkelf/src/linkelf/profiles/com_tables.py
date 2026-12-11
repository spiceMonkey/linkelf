"""The COM parameter tables of the electrical PMD clauses, each config sheet against its table, and a profile from a table.

The tables are data (``profiles/data/com_tables.json``), one entry per clause, read with :func:`com_tables`:

=============================== ============================================ ===================== ======================= =========
name                            tables                                       document              catalog                 status
=============================== ============================================ ===================== ======================= =========
``802.3ck-2022-162``            162-20, 162-21 (and 93A-3, 162.11.7)         IEEE Std 802.3ck-2022 802.3ck-CR              published
``802.3ck-2022-163``            163-11 (and 93A-3, 163.10.1)                 IEEE Std 802.3ck-2022 802.3ck-KR              published
``P802.3dj-D3.3-178``           178-14, 178-15                               IEEE P802.3dj D3.3    802.3dj-200G-KR         draft
``P802.3dj-D3.3-178-RxTol``     178-14, 178-15 with 178.9.3.4's exceptions   IEEE P802.3dj D3.3    802.3dj-200G-KR-RxTol   draft
``P802.3dj-D3.3-179``           179-22, 179-23, 179-24                       IEEE P802.3dj D3.3    802.3dj-200G-CR         draft
``802.3ck-2022-120F``           120F-8 (and 93A-3, 120F.4.1; the draft's     IEEE Std 802.3ck-2022 802.3ck-C2C             published
                                Case 2 of DER_0)
``P802.3dj-D3.3-176C``          176C-9, 176C-10                              IEEE P802.3dj D3.3    802.3dj-200G-C2C        draft
``P802.3dj-D3.3-176D``          176D-6, 176D-7 (the direction a choice)      IEEE P802.3dj D3.3    802.3dj-200G-C2M        draft
``P802.3dj-D3.3-176D-RxTol``    176D-6, 176D-7 with 176D.8.12.2's exceptions IEEE P802.3dj D3.3    802.3dj-200G-C2M-RxTol  draft
=============================== ============================================ ===================== ======================= =========

A **row** (:class:`TableRow`) is one value as the text prints it: its table and row, its symbol, its value in the text's unit (a
number, ``"0.75 * f_b"``, a range ``{"min", "max", "step"}`` or ``"yes"``) and what it sets (:class:`Target`): an *item*, the name
of a COM config sheet's entry, and the field of :class:`~linkelf.core.parameters.Parameters` that holds it, with a position where
the entry holds more than one number (a side, a stage, a segment, an index, a test, the signal paths, the taps). A row that sets no
field says why (:attr:`TableRow.why`). Package classes (Clauses 178 and 179) and host classes (Clause 179) keep the text's
columns: a class row applies to the side whose package is of that class.

A table may hold a **choice** (:attr:`ComTable.choices`): rows that apply only to one option of it, with the rule that picks one.
Annex 120F of 802.3ck-2022 prints one target detector error ratio; P802.3dj D3.3 changes its table to two, Case 1 (802.3ck's) and
Case 2, the second for a C2C within the draft's PHYs (its footnote a, by 174A.13). The table holds both, as the choice ``der_case``:
every function that reads the table's values takes ``choices`` (``{"der_case": "Case 2"}``) and refuses a table whose choice is not
given; :func:`infer_choice` applies the rule to an interface and its PHY, and refuses where they do not settle it. A row may carry its
own document where it is another's change to the table (the draft's Case 2).

Annex 176D's tables model the chip-to-module host channel: the host's device package and partial host channel of Table
176D-6 sit on the host's side, the module has its device termination alone, and Table 176D-7 gives T_r per direction. The direction
is their choice (``direction``: ``"host to module"`` or ``"module to host"``), given by the caller and never inferred. It names the
end that transmits, so it places every component (the choice's ``sides``): host to module, the host's device package
(its lines, line parameters, impedances and C_p) on the transmitter's side and the module's device termination alone on the
receiver's; module to host, the reverse. The package rows are by component (the sheets' ``PKG_HiR_CLASSB`` is the host's package,
``PKG_Module`` or ``PKG_RiTOL_RX`` the module's), so the direction sets each side's package class; it also sets T_r (Table 176D-7)
and the paths the partial host channel's length is on (the host's: the victim and far-end transmitters host to module, the victim
receiver and the near-end aggressor module to host). The device termination (C_d, L_s, C_b, R_d) is every component's, the same on
both sides. Their COM has no pass threshold (176D.7.2's NOTE: COM is no specification for hosts and modules): 3 dB is the target
of the interference tolerance calibration (Table 176D-12).

Three things are built on them:

- :func:`compare_sheet`: each item a config sheet holds or the table gives, equal, different, only in the sheet, only in the table,
  or not applicable (an exception of the clause), with both values in the field's unit and, where they differ, which governs:
  the table (the standard over the reference implementation). For a draft the sheets are of an earlier draft
  (D2.3 against the tables of D3.3): a difference is recorded as one, not called a sheet error.
- :func:`table_profile`: a catalog profile whose values come from the table, the sheet supplying only what the table leaves out
  (named in its ``sheet_supplies`` parameter). Where the table and the sheet agree the sheet's own cell is kept, so a profile from
  the table differs from the sheet's exactly where the comparison says. It is an explicit option
  (:func:`~linkelf.profiles.catalog.catalog_profile` with ``values="table"``); the default stays the sheet.
- :func:`com_verdict`: the clause's pass threshold (:class:`Threshold`) read against a run's COM, one value per test (package
  case): a pass when every one is at least the threshold, the comparison a COM run prints per package case.

Refusals: a sheet holding what the table forbids (a transmitter equalizer tap the table has not, a receiver FFE or a quantizer
where the reference receiver has none) cannot become a profile from the table; a row that sets no field and says no why does not
load; a catalog profile with no table (802.3ck's C2M) has none to give; a table with a choice not given has no values.
"""

from __future__ import annotations

import dataclasses
import json
import math
import re
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Iterable, NamedTuple, Sequence

import numpy as np

from linkelf.core.parameters import Parameters, get_field, parameter_fields
from linkelf.io import com_params as CP
from linkelf.profiles.base import Parameter, Profile, ProfileConflict
from linkelf.profiles.standard import _cell_value, _numbers, modulation_name

__all__ = ["Target", "TableRow", "Threshold", "ComTable", "ItemComparison", "SheetComparison", "ComVerdict", "STATUSES",
           "com_tables", "com_table", "table_for_catalog", "convert_unit", "table_values", "sheet_values", "compare_sheet",
           "table_profile", "com_verdict", "infer_choice"]

#: what :func:`compare_sheet` says of an item
STATUSES = ("equal", "different", "only_sheet", "only_table", "not_applicable")

_COMMAND = {"TESTING": 0, "TDMODE": 0, "GET_FD": 1, "CONFIG2MAT_ONLY": 0}
_PATHS = ("tx", "fext", "rx", "next")
_SIDE_OF_PATH = {"tx": "tx", "fext": "tx", "rx": "rx", "next": "rx"}
_ZP_SHEET = {"tx": "z_p (TX)", "next": "z_p (NEXT)", "fext": "z_p (FEXT)", "rx": "z_p (RX)"}
_ZP_FIELD = {"tx": "package.lengths_tx_mm", "next": "package.lengths_next_mm", "fext": "package.lengths_fext_mm", "rx": "package.lengths_rx_mm"}
_ZBP_SHEET = {"tx": "z_bp (TX)", "next": "z_bp (NEXT)", "fext": "z_bp (FEXT)", "rx": "z_bp (RX)"}
_ZBP_FIELD = {"tx": "board.length_tx_mm", "next": "board.length_next_mm", "fext": "board.length_fext_mm", "rx": "board.length_rx_mm"}
#: items held per side, a Tx value and an Rx value (in a package block where the sheet names one)
_SIDE_ITEMS = ("C_d", "L_s", "C_b", "C_p", "R_d", "package_Z_c", "package_tl_gamma0_a1_a2", "package_tl_tau")
#: items held by a package block of the side's package where a sheet names blocks (PKG_NAME)
_BLOCK_ITEMS = ("C_p", "R_d", "package_Z_c", "package_tl_gamma0_a1_a2", "package_tl_tau", "A_v", "A_fe", "A_ne")
_SWEPT_ITEMS = re.compile(r"^(c\(-?[1-9]\d*\)|g_DC|g_DC_HP)$")
#: the sheet's unit of an item where it is not the field's (Table 93A-1's units: GHz, nF, nH)
_SHEET_UNIT = {"f_b": "GHz", "f_min": "GHz", "Delta_f": "GHz", "f_z": "GHz", "f_p1": "GHz", "f_p2": "GHz", "f_HP_PZ": "GHz",
               "C_d": "nF", "C_b": "nF", "C_p": "nF", "C_0": "nF", "C_1": "nF", "L_s": "nH"}

#: units that name the same scale: a text's unit and a field's or a sheet's
_SAME = {"": "", "UI": "UI", "dB": "dB", "V": "V", "mm": "mm", "ohm": "ohm", "ns": "ns", "V^2/GHz": "V^2/GHz", "1/mm": "",
         "ns^1/2/mm": "", "ns/mm": "ns/mm", "GBd": "GHz", "GHz": "GHz", "Hz": "Hz", "nF": "nF", "F": "F", "nH": "nH", "H": "H",
         "ps": "ps", "bit": "", "samples": ""}
#: a count the text gives in UI (a DFE's length, a tap position) and a field holds as a number
_COUNTS = {("UI", ""), ("", "UI")}
_SCALE = {"Hz": 1.0, "GHz": 1e9, "F": 1.0, "nF": 1e-9, "H": 1.0, "nH": 1e-9, "ns": 1.0, "ps": 1e-3}
_FAMILY = {"Hz": "Hz", "GHz": "Hz", "F": "F", "nF": "F", "H": "H", "nH": "H", "ns": "s", "ps": "s"}


def convert_unit(value, unit_from: str, unit_to: str):
    """``value`` in ``unit_from`` given in ``unit_to``: a frequency, a capacitance, an inductance or a time between scales, any other
    unit to itself (a coefficient of the transmission line's loss, a count, a ratio, a voltage, a length, an impedance).

    Raises
    ------
    ValueError
        Units of different quantities, or a unit not known here.

    Examples
    --------
    >>> convert_unit(53.125, "GBd", "Hz"), f'{convert_unit(1.2e-4, "nF", "F"):.4g}', convert_unit(7.5, "ps", "ns")
    (53125000000.0, '1.2e-13', 0.0075)
    >>> convert_unit(0.413, "V", "V"), convert_unit(9.909e-4, "ns^1/2/mm", "")
    (0.413, 0.0009909)
    >>> convert_unit(1.0, "nF", "Hz")
    Traceback (most recent call last):
    ValueError: no conversion from nF to Hz
    """
    a, b = _SAME.get(unit_from), _SAME.get(unit_to)
    if a is None or b is None:
        raise ValueError(f"no conversion from {unit_from} to {unit_to}")
    if a == b or (a, b) in _COUNTS or {a, b} == {"", "ns/mm"}:
        return value
    if a in _SCALE and b in _SCALE and _FAMILY[a] == _FAMILY[b]:
        return value * (_SCALE[a] / _SCALE[b])
    raise ValueError(f"no conversion from {unit_from} to {unit_to}")


def _field_unit(path: str) -> str:
    base = ".".join(path.split(".")[:2])
    for f in parameter_fields():
        if f.path == base:
            return f.unit
    raise ValueError(f"no field {path} of Parameters")


@dataclass(frozen=True)
class Target:
    """What a row sets: a sheet entry (``item``), the :class:`~linkelf.core.parameters.Parameters` field that holds it, and where.

    Attributes
    ----------
    item : str
        A sheet's entry: its name (``"f_b"``, ``"C_d"``), or ``"z_p"`` for the package cases (``z_p (TX)``, ``(NEXT)``,
        ``(FEXT)``, ``(RX)`` and ``z_p select``) and ``"z_bp"`` for the board lengths.
    field : str
        The field, ``"group.field"`` (``"tx.ffe_steps.cm1"`` for one Tx tap). Empty for ``z_p`` and ``z_bp`` (one field per
        path).
    side : {"", "tx", "rx"}
        The side a per-side item's value is for; empty for both.
    stage, segment, index : int
        1-based positions: a die stage (C_d, L_s), a package line segment (package_Z_c, z_p), a coefficient of
        ``[gamma_0, a_1, a_2]``; 0 where the item holds one number per side.
    taps : tuple
        ``(first, last)`` of a per-tap limit (DFE ``b_max(n)``), ``last`` may be ``"N_b"``.
    test : int, "all" or None
        A package case of ``z_p`` (Test 1 is 1).
    paths : tuple of str
        The signal paths of ``z_p`` or ``z_bp``: ``"tx"``, ``"fext"``, ``"rx"``, ``"next"``.
    convert : str
        How the text's value becomes the field's: ``""`` (its unit), ``"fraction_of_f_b"`` (``k * f_b`` gives ``k``),
        ``"post_cursor_taps"`` (a tap count or index less ``d_w + 1``), ``"negated"`` (a lower limit checked as minus an upper),
        ``"yes_no"``, ``"present"`` (anything but zero is 1).
    """

    item: str
    field: str = ""
    side: str = ""
    stage: int = 0
    segment: int = 0
    index: int = 0
    taps: tuple = ()
    test: object = None
    paths: tuple = ()
    convert: str = ""


@dataclass(frozen=True, eq=False)
class TableRow:
    """One value of a table as the text prints it.

    Attributes
    ----------
    table : str
        The table (``"163-11"``), or the subclause that gives the value in its text (``"163.10.1"``).
    row : str
        The row, paraphrased.
    symbol : str
    value : object
        In the text's unit: a number, an expression of ``f_b`` (``"0.75 * f_b"``, ``"f_b / 2.5"``), a range
        ``{"min", "max", "step"}`` or ``"yes"``.
    unit : str
        The text's unit (``"GBd"``, ``"nF"``, ``"ps"``; ``""`` for none).
    targets : tuple of Target
    cls : str
        The package class of the row (``"A"``, ``"B"``), empty when it is every class's.
    why : str
        Why the row sets no field of its own; empty when it does.
    document : str
        The table's, or the row's own where it is another document's change to the table.
    choice : tuple
        ``(name, option)``: the row applies only where the table's choice ``name`` is ``option`` (:attr:`ComTable.choices`);
        empty for a row that always applies.
    """

    table: str
    row: str
    symbol: str
    value: object
    unit: str
    targets: tuple[Target, ...] = ()
    cls: str = ""
    why: str = ""
    document: str = ""
    host: str = ""                    #: the host class of a row of Table 179-23: it applies to the side of that host class
    choice: tuple = ()

    @property
    def source(self) -> str:
        """``"<document> Table <table>: <row>"`` (``"<document> <subclause>: ..."`` for a value of the text)."""
        where = f"Table {self.table}" if "-" in self.table else self.table
        return f"{self.document} {where}: {self.row}"

    def text_value(self, f_b_gbd: float):
        """The value in the text's unit, an expression evaluated with ``f_b`` in GBd and a range listed.

        Examples
        --------
        >>> TableRow("162-20", "x", "f_z", "f_b / 2.5", "GHz").text_value(53.125)
        21.25
        >>> TableRow("162-20", "x", "c(-1)", {"min": -0.06, "max": 0, "step": 0.02}, "").text_value(53.125).tolist()
        [-0.06, -0.04, -0.02, 0.0]
        """
        return _text_value(self.value, f_b_gbd)


def _text_value(value, f_b_gbd: float):
    if isinstance(value, dict):
        lo, hi, step = float(value["min"]), float(value["max"]), float(value["step"])
        n = int(round((hi - lo) / step)) + 1
        return np.round(lo + step * np.arange(n), 12)
    if isinstance(value, str):
        text = value.strip()
        if text in ("yes", "no"):
            return text
        m = re.fullmatch(r"(?:([0-9.]+)\s*\*\s*)?f_b(?:\s*/\s*([0-9.]+))?", text)
        if m is None:
            raise ValueError(f"cannot read the value {value!r}")
        k = float(m.group(1)) if m.group(1) else 1.0
        d = float(m.group(2)) if m.group(2) else 1.0
        return k * f_b_gbd / d
    return float(value)


class Threshold(NamedTuple):
    """A clause's pass threshold: COM at least ``value_db`` (``relation`` ``">="``) for every test, or the target a calibration
    aims at (``relation`` ``"target"``: no verdict)."""

    value_db: float
    relation: str
    applies_to: str
    source: str


@dataclass(frozen=True)
class ComTable:
    """One clause's COM parameter table, as :func:`com_table` gives it.

    Attributes
    ----------
    name, title, document, clause, subclause, status : str
    catalog : tuple of str
        The catalog profiles (:mod:`linkelf.profiles.catalog`) the table is for.
    tables : tuple of str
    tests : tuple of str
        The package cases COM is computed for (Test 1 and Test 2); empty where the clause has host classes instead.
    threshold : Threshold
    rows : tuple of TableRow
    classes : mapping of str to str
        A sheet's package block name to its package class (``"none"``: no package, the transmitter left out).
    hosts : mapping of str to dict
        Clause 179's host classes: ``{"class", "z_p1_mm", "z_ph_mm"}`` each.
    next_path : mapping of str to dict
        For ``"z_p"`` and ``"z_bp"``: where the near-end aggressor's value comes from where no row sets it (``"from"``:
        ``"smallest"``, ``"rx"`` or ``"same"``), and its ``source``, or the ``reading`` of a text that does not settle it.
    forbids : tuple of (str, str)
        Sheet entries the table excludes, with why: a sheet holding one other than zero or empty has no profile from the table.
    exceptions : tuple of (str, str)
        Items the clause takes from elsewhere (a measurement), with why; ``"side:tx"`` is every item of the transmitter's side.
    sides : tuple of str
        The sides whose package the table describes.
    choices : mapping of str to dict
        A choice between rows (``"der_case"`` of Annex 120F): its ``options``, the ``source`` that states it and the ``rule`` that
        picks one (:func:`infer_choice`). A choice that places the components (Annex 176D's ``direction``) also holds ``sides``:
        each option's package class of each side (``{"tx": "host", "rx": "module"}``). Empty for a table with none.
    """

    name: str
    title: str
    document: str
    clause: str
    subclause: str
    status: str
    catalog: tuple[str, ...]
    tables: tuple[str, ...]
    tests: tuple[str, ...]
    threshold: Threshold
    rows: tuple[TableRow, ...]
    classes: dict = field(default_factory=dict)
    hosts: dict = field(default_factory=dict)
    next_path: dict = field(default_factory=dict)
    forbids: tuple[tuple[str, str], ...] = ()
    exceptions: tuple[tuple[str, str], ...] = ()
    sides: tuple[str, ...] = ("tx", "rx")
    choices: dict = field(default_factory=dict)

    @property
    def items(self) -> tuple[str, ...]:
        """Every item a row sets, in the rows' order."""
        return tuple(dict.fromkeys(t.item for r in self.rows for t in r.targets))

    def exception(self, item: str) -> str:
        """Why the clause takes ``item`` from elsewhere, or ``""``."""
        for name, why in self.exceptions:
            if name == item:
                return why
        return ""

    def row(self, symbol: str, cls: str = "") -> TableRow:
        """The first row of ``symbol`` (of package class ``cls`` where given)."""
        for r in self.rows:
            if r.symbol == symbol and (not cls or r.cls == cls):
                return r
        raise KeyError(f"{self.name}: no row {symbol!r}")


def _target(t: dict, row: str) -> Target:
    if "item" not in t:
        raise ValueError(f"a target of row {row!r} names no item")
    item = t["item"]
    if not t.get("field") and item not in ("z_p", "z_bp"):
        raise ValueError(f"row {row!r} sets {item} with no field: a row sets a field or says why it does not")
    taps = tuple(t.get("taps", ()))
    test = t.get("test")
    return Target(item, t.get("field", ""), t.get("side", ""), int(t.get("stage", 0)), int(t.get("segment", 0)), int(t.get("index", 0)),
                  taps, test, tuple(t.get("paths", ())), t.get("as", ""))


def _rows(entry: dict, document: str) -> tuple[TableRow, ...]:
    out = []
    for r in entry.get("rows", ()):
        sets = r.get("sets", ())
        if not sets and not r.get("why"):
            raise ValueError(f"{entry['name']}: row {r.get('row')!r} sets no field and says no why")
        targets = tuple(_target(t, r.get("row", "")) for t in sets)
        choice = tuple(r.get("choice", ()))
        if choice and (len(choice) != 2 or choice[0] not in entry.get("choices", {})
                       or choice[1] not in entry["choices"][choice[0]].get("options", ())):
            raise ValueError(f"{entry['name']}: row {r.get('row')!r} names the choice {choice}, which the table does not offer")
        out.append(TableRow(r["table"], r["row"], r.get("symbol", ""), r["value"], r.get("unit", ""), targets, r.get("class", ""),
                            r.get("why", ""), r.get("document", document), choice=choice))
    return tuple(out)


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "com_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


_THRESHOLD_SYMBOL = "COM_min"


def _build(raw: dict, entries: dict) -> ComTable:
    th = raw["threshold"]
    rows = _rows(raw, raw["document"])
    if raw.get("base"):
        rows = tuple(r for r in entries[raw["base"]].rows if r.symbol != _THRESHOLD_SYMBOL) + rows
    hosts = raw.get("hosts", {})
    for h, v in ((h, v) for h, v in hosts.items() if h != "source"):            # Table 179-23: a row per value and host class
        doc = raw["document"]
        rows += (TableRow("179-23", f"host class {h}: device package model class", "class", v["class"], "", (), "",
                          "no field of its own: it selects the package class rows of the side whose host class it is", doc, h),
                 TableRow("179-23", f"host class {h}: package transmission line 1 length", "z_p^(1)", v["z_p1_mm"], "mm",
                          (Target("z_p", test="all", paths=_PATHS, segment=1),), "", "", doc, h),
                 TableRow("179-23", f"host class {h}: partial host PCB transmission line length", "z_p^(h)", v["z_ph_mm"], "mm",
                          (Target("z_bp", paths=_PATHS),), "", "", doc, h))
    what = "the target COM of the calibration" if th["relation"] == "target" else "the pass threshold"
    rows += (TableRow(raw["subclause"], f"{what} ({th['applies_to']})", _THRESHOLD_SYMBOL, float(th["value"]), th.get("unit", "dB"),
                      (Target("COM Pass threshold", "report.pass_threshold_db"),), document=raw["document"]),)
    hosts = {k: v for k, v in raw.get("hosts", {}).items() if k != "source"}
    known = set(raw.get("classes", {}).values())
    for name, c in raw.get("choices", {}).items():          # a choice that places the components names a class of each side
        for option, sides in ((o, s) for o, s in c.get("sides", {}).items() if o != "source"):
            if option not in c.get("options", ()) or set(sides) != {"tx", "rx"} or not set(sides.values()) <= known:
                raise ValueError(f"{raw['name']}: the choice {name}'s sides for {option!r} ({sides}) are not one of its options with a "
                                 f"package class of the table (known: {sorted(known)}) for each of tx and rx")
    return ComTable(raw["name"], raw["title"], raw["document"], raw["clause"], raw["subclause"], raw["status"], tuple(raw["catalog"]),
                    tuple(raw["tables"]), tuple(raw.get("tests", ())),
                    Threshold(float(th["value"]), th["relation"], th["applies_to"], th["source"]), rows, dict(raw.get("classes", {})),
                    hosts, dict(raw.get("next_path", {})), tuple((f["item"], f["why"]) for f in raw.get("forbids", ())),
                    tuple((e["item"], e["why"]) for e in raw.get("exceptions", ())), tuple(raw.get("sides", ("tx", "rx"))),
                    {k: dict(v) for k, v in raw.get("choices", {}).items()})


def com_tables(data: dict | None = None) -> dict[str, ComTable]:
    """Every clause's COM parameter table, by name.

    Parameters
    ----------
    data : dict, optional
        The tables' data in the form of ``profiles/data/com_tables.json`` (default: that file).

    Raises
    ------
    ValueError
        A row that sets no field and says no why, or a target that names no item.

    Examples
    --------
    >>> t = com_tables()
    >>> sorted(t)[:5]
    ['802.3ck-2022-120F', '802.3ck-2022-162', '802.3ck-2022-163', 'P802.3dj-D3.3-176C', 'P802.3dj-D3.3-176D']
    >>> sorted(t)[5:]
    ['P802.3dj-D3.3-176D-RxTol', 'P802.3dj-D3.3-178', 'P802.3dj-D3.3-178-RxTol', 'P802.3dj-D3.3-179']
    >>> t["802.3ck-2022-163"].threshold.value_db, t["P802.3dj-D3.3-179"].status, t["802.3ck-2022-120F"].choices["der_case"]["options"]
    (3.0, 'draft', ['Case 1', 'Case 2'])
    """
    out: dict[str, ComTable] = {}
    for raw in (data or _data())["tables"]:
        out[raw["name"]] = _build(raw, out)
    return out


def com_table(name: str) -> ComTable:
    """The table ``name`` (KeyError listing the names when unknown)."""
    t = com_tables()
    if name not in t:
        raise KeyError(f"no COM parameter table {name!r}; there are {sorted(t)}")
    return t[name]


def table_for_catalog(catalog_name: str) -> ComTable:
    """The table of a catalog profile.

    Raises
    ------
    ValueError
        The catalog profile has no table here (802.3-2022 Annex 93A and 802.3ck's C2M profile: not entered).

    Examples
    --------
    >>> table_for_catalog("802.3ck-KR").name, table_for_catalog("802.3dj-200G-C2C").name, table_for_catalog("802.3dj-200G-C2M").name
    ('802.3ck-2022-163', 'P802.3dj-D3.3-176C', 'P802.3dj-D3.3-176D')
    >>> table_for_catalog("802.3-2022-93A")
    Traceback (most recent call last):
    ValueError: no COM parameter table for the catalog profile '802.3-2022-93A': the tables entered are those of Clauses 162, 163, 178 (and its receiver tolerance) and 179, and of Annexes 120F, 176C and 176D (and its receiver tolerance)
    """
    for t in com_tables().values():
        if catalog_name in t.catalog:
            return t
    raise ValueError(f"no COM parameter table for the catalog profile {catalog_name!r}: the tables entered are those of Clauses 162, 163, "
                     "178 (and its receiver tolerance) and 179, and of Annexes 120F, 176C and 176D (and its receiver tolerance)")


def _check_choices(table: ComTable, choices: dict | None) -> dict:
    """The choices given, each one the table offers; every choice of the table given."""
    choices = dict(choices or {})
    for name, option in choices.items():
        if name not in table.choices:
            raise ValueError(f"{table.name}: no choice {name!r}; the table offers {sorted(table.choices) or 'none'}")
        if option not in table.choices[name]["options"]:
            raise ValueError(f"{table.name}: {name} is one of {table.choices[name]['options']}, not {option!r}")
    missing = [n for n in table.choices if n not in choices]
    if missing:
        n = missing[0]
        c = table.choices[n]
        raise ValueError(f"{table.name}: choose {n}, one of {c['options']} (choices={{{n!r}: ...}}; infer_choice gives it from the "
                         f"interface and its PHY where they settle it): {c['source']}")
    return choices


def _applies(row: TableRow, choices: dict) -> bool:
    return not row.choice or choices.get(row.choice[0]) == row.choice[1]


def _choice_classes(table: ComTable, choices: dict) -> dict:
    """The package class each side takes by the table's choices (``{"tx": ..., "rx": ...}``; Annex 176D's direction: the host on
    the transmitter's side host to module, on the receiver's module to host), or ``{}`` where no choice places the components."""
    out: dict = {}
    for name, c in table.choices.items():
        sides = c.get("sides", {})
        if name in choices and choices[name] in sides:
            out.update(sides[choices[name]])
    return out


def infer_choice(table: ComTable | str, name: str, *, interface: str, phy_clause: str | None = None,
                 with_200g_c2m: bool | None = None) -> str:
    """The option of a table's choice its rule picks for an interface and the PHY it sits in.

    Annex 120F's ``der_case`` (P802.3dj D3.3's change to the table, footnote a): Case 2 for a 200GAUI-2, 400GAUI-4, 800GAUI-8 or
    1.6TAUI-16 C2C within a PHY of Clause 178 or 179, or within a PHY of Clauses 180 to 183 or 185 with a 200 Gb/s per lane C2M
    (Annex 176D); Case 1 otherwise, and always for 100GAUI-1.

    Parameters
    ----------
    table : ComTable or str
    name : str
        The choice (``"der_case"``).
    interface : str
        One of the rule's interfaces (``"400GAUI-4 C2C"``).
    phy_clause : str, optional
        The clause of the PHY the interface sits in (``"179"``, ``"163"``).
    with_200g_c2m : bool, optional
        For a PHY of Clauses 180 to 183 or 185: whether it has a 200 Gb/s per lane C2M of Annex 176D.

    Raises
    ------
    ValueError
        A choice the table does not offer, an interface the rule does not know, or a context that does not settle it (no PHY for an
        interface Case 2 may apply to; no ``with_200g_c2m`` for an optical PHY of the draft); a choice the caller gives, never
        inferred (Annex 176D's ``direction``).

    Examples
    --------
    >>> infer_choice("802.3ck-2022-120F", "der_case", interface="100GAUI-1 C2C")
    'Case 1'
    >>> infer_choice("802.3ck-2022-120F", "der_case", interface="400GAUI-4 C2C", phy_clause="179")
    'Case 2'
    >>> infer_choice("802.3ck-2022-120F", "der_case", interface="400GAUI-4 C2C", phy_clause="181", with_200g_c2m=False)
    'Case 1'
    >>> infer_choice("802.3ck-2022-120F", "der_case", interface="800GAUI-8 C2C")
    Traceback (most recent call last):
    ValueError: 802.3ck-2022-120F: der_case for 800GAUI-8 C2C depends on the PHY it sits in: give phy_clause
    """
    table = com_table(table) if isinstance(table, str) else table
    if name not in table.choices:
        raise ValueError(f"{table.name}: no choice {name!r}; the table offers {sorted(table.choices) or 'none'}")
    rule = table.choices[name]["rule"]
    if rule.get("kind") == "given":                    # Annex 176D's direction: not a matter of the interface
        raise ValueError(f"{table.name}: {name} is not inferred from the interface; give it, one of {table.choices[name]['options']}: "
                         f"{rule['text']}")
    if interface not in rule["known_interfaces"]:
        raise ValueError(f"{table.name}: {name}'s rule knows the interfaces {rule['known_interfaces']}, not {interface!r}")
    if interface not in rule["interfaces"]:
        return rule["otherwise"]
    if phy_clause is None:
        raise ValueError(f"{table.name}: {name} for {interface} depends on the PHY it sits in: give phy_clause")
    clause = str(phy_clause)
    if clause in rule["phy_clauses"]:
        return rule["case"]
    if clause in rule["phy_clauses_with_200g_c2m"]:
        if with_200g_c2m is None:
            raise ValueError(f"{table.name}: {name} for {interface} in a PHY of Clause {clause} depends on whether the PHY has a 200 Gb/s per "
                             "lane C2M (Annex 176D): give with_200g_c2m")
        return rule["case"] if with_200g_c2m else rule["otherwise"]
    return rule["otherwise"]


# ------------------------------------------------------------------ the table's values

class _Slot(NamedTuple):
    value: object
    rows: tuple[TableRow, ...]


def _row_field_value(row: TableRow, t: Target, table: ComTable, f_b_gbd: float):
    """A row's value as its target's field holds it."""
    v = row.text_value(f_b_gbd)
    if t.convert == "fraction_of_f_b":
        text = str(row.value)
        m = re.fullmatch(r"\s*([0-9.]+)\s*\*\s*f_b\s*", text)
        if m is None:
            raise ValueError(f"{row.source}: {text!r} is not a multiple of f_b")
        return float(m.group(1))
    if t.convert == "yes_no":
        return 1.0 if v == "yes" else 0.0
    if t.convert == "present":
        return 1.0 if float(v) != 0 else 0.0
    if t.convert == "post_cursor_taps":
        d_w = float(table.row("d_w").value)
        return float(v) - d_w - 1
    if t.convert == "negated":
        return -float(v)
    if t.item in ("z_p", "z_bp"):
        return convert_unit(float(v), row.unit, "mm")
    return convert_unit(v, row.unit, _field_unit(t.field))


def table_values(table: ComTable, *, classes: dict | None = None, hosts: dict | None = None,
                 choices: dict | None = None) -> dict[str, _Slot]:
    """The table's value of each item, in the field's unit, with the rows that give it.

    Parameters
    ----------
    table : ComTable
    classes : dict, optional
        ``{"tx": class, "rx": class}``: the package class of each side (Clauses 178 and 179). None: the class each side takes by a
        choice that places the components (Annex 176D's direction), else the rows of no class only.
    hosts : dict, optional
        ``{"tx": host, "rx": host}``: the host class of each side (Clause 179).
    choices : dict, optional
        ``{name: option}`` for each choice the table offers (:attr:`ComTable.choices`; Annex 120F's ``der_case``).

    Returns
    -------
    dict
        Item to (value, rows). A scalar is a float, a swept setting an array of its values, a per-tap limit an array from n = 2,
        a per-side item ``{"tx": ..., "rx": ...}`` (NaN where the table gives no number), ``z_p`` a list of tests, each
        ``{path: segment lengths}``, and ``z_bp`` ``{path: length}``.

    Raises
    ------
    ValueError
        Two rows that give one position different values; a choice of the table not given, or one it does not offer; a class of a
        side the table describes other than the one the choice puts there (the host on the receiver's side host to module).

    Examples
    --------
    >>> v = table_values(com_table("802.3ck-2022-163"))
    >>> v["f_b"].value, f'{v["C_d"].value["tx"]:.4g}', v["b_max(2..N_b)"].value.tolist()
    (53125000000.0, '1.2e-13', [0.3, 0.2, 0.2, 0.2, 0.2, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1])
    >>> [t["next"].tolist() for t in v["z_p"].value]
    [[12.0, 1.8], [12.0, 1.8]]
    >>> table_values(com_table("802.3ck-2022-120F"), choices={"der_case": "Case 2"})["DER_0"].value
    6.7e-06
    >>> m2h = table_values(com_table("P802.3dj-D3.3-176D"), choices={"direction": "module to host"})
    >>> m2h["z_p"].value[0]["tx"].tolist(), m2h["z_p"].value[0]["rx"].tolist(), m2h["T_r"].value
    ([0.0, 0.0, 0.0, 0.0], [45.0, 2.0, 1.3, 1.5], 0.007)
    """
    chosen = _check_choices(table, choices)
    placed = _choice_classes(table, chosen)
    if classes is None:
        classes = placed
    for side in table.sides:
        if side in placed and classes.get(side, "") != placed[side]:
            raise ValueError(f"{table.name}: the {side} side's package class is {placed[side]!r} by the choices {chosen}, not "
                             f"{classes.get(side, '')!r}")
    classes = {s: (classes or {}).get(s, "") for s in ("tx", "rx")}
    hosts = hosts or {}
    f_b = float(table.row("f_b").value)
    raw: dict[str, list] = {}
    for r in table.rows:
        if not _applies(r, chosen):
            continue
        for t in r.targets:
            raw.setdefault(t.item, []).append((r, t))
    out: dict[str, _Slot] = {}
    n_b = int(float(table.row("N_b").value))
    for item, pairs in raw.items():
        if item == "z_p":
            out[item] = _zp_values(table, pairs, classes, hosts, f_b)
            continue
        if item == "z_bp":
            out[item] = _zbp_values(table, pairs, hosts, f_b)
            continue
        used, value = [], None
        if item in _SIDE_ITEMS:
            value = {}
            for side in ("tx", "rx"):
                cells: dict[int, float] = {}
                for r, t in pairs:
                    if t.side and t.side != side or r.cls and r.cls != classes[side]:
                        continue
                    pos = t.stage or t.segment or t.index or 0
                    v = float(_row_field_value(r, t, table, f_b))
                    if pos in cells and not _close(cells[pos], v):
                        raise ValueError(f"{table.name}: {item} position {pos} given {cells[pos]} and {v}")
                    cells[pos] = v
                    used.append(r)
                if not cells:
                    value[side] = None
                elif set(cells) == {0}:
                    value[side] = cells[0]
                else:
                    a = np.full(max(cells), np.nan)
                    for pos, v in cells.items():
                        a[pos - 1] = v
                    value[side] = a
            if value["tx"] is None and value["rx"] is None:
                continue
        elif item in ("b_max(2..N_b)", "b_min(2..N_b)"):
            value = np.full(max(n_b - 1, 0), np.nan)
            for r, t in pairs:
                first, last = t.taps
                last = n_b if last == "N_b" else int(last)
                value[int(first) - 2: last - 1] = float(_row_field_value(r, t, table, f_b))
                used.append(r)
        elif item == "board_tl_gamma0_a1_a2":
            value = np.full(3, np.nan)
            for r, t in pairs:
                value[t.index - 1] = float(_row_field_value(r, t, table, f_b))
                used.append(r)
        else:
            for r, t in pairs:
                if r.cls and r.cls not in classes.values():
                    continue
                v = _row_field_value(r, t, table, f_b)
                if t.convert == "negated":
                    used.append(r)
                    continue                                    # checked against the upper limit: see check_negated
                if value is not None and not _same(value, v):
                    raise ValueError(f"{table.name}: {item} given {value} and {v}")
                value = v
                used.append(r)
            if value is None:
                continue
        out[item] = _Slot(value, tuple(dict.fromkeys(used)))
    _check_negated(table, out, f_b)
    return out


def _check_negated(table: ComTable, out: dict, f_b: float) -> None:
    """A lower limit given as the negative of an upper limit: the table must say so, or the LinkElf field cannot hold it."""
    for r in table.rows:
        for t in r.targets:
            if t.convert == "negated" and t.item in out:
                if not _close(float(_row_field_value(r, t, table, f_b)), float(out[t.item].value)):
                    raise ValueError(f"{r.source}: the lower limit is not the negative of the upper limit; the receiver FFE's limits are "
                                     "symmetric here")


def _side_of(path: str, table: ComTable) -> str:
    return _SIDE_OF_PATH[path]


def _zp_values(table, pairs, classes, hosts, f_b) -> _Slot:
    """The package cases: one per test (or the one host combination), each path's segment lengths."""
    n_tests = len(table.tests) or 1
    tests = [{p: {} for p in _PATHS} for _ in range(n_tests)]
    used = []
    for r, t in pairs:
        for path in t.paths:
            side = _side_of(path, table)
            if r.cls and r.cls != classes[side] or r.host and r.host != hosts.get(side):
                continue
            which = range(n_tests) if t.test in (None, "all") else [int(t.test) - 1]
            for k in which:
                tests[k][path][t.segment] = float(_row_field_value(r, t, table, f_b))
            used.append(r)
    rule = table.next_path.get("z_p", {})
    for k in range(n_tests):
        if not tests[k]["next"] or 1 not in tests[k]["next"]:
            if rule.get("from") == "smallest":
                smallest = min(v[1] for test in tests for p, v in test.items() if 1 in v)
                tests[k]["next"] = {**tests[k]["rx"], **tests[k]["next"], 1: smallest}
            elif rule.get("from") == "rx":
                tests[k]["next"] = {**tests[k]["rx"], **tests[k]["next"]}
    value = []
    for test in tests:
        case = {}
        for path, segs in test.items():
            if not segs:
                continue
            a = np.full(max(segs), np.nan)
            for s, v in segs.items():
                a[s - 1] = v
            case[path] = a
        value.append(case)
    return _Slot(value, tuple(dict.fromkeys(used)))


def _zbp_values(table, pairs, hosts, f_b) -> _Slot:
    """The board lengths per path; a host class's row applies to its side's paths (a near-end aggressor's by ``next_path``)."""
    value, used = {}, []
    next_side = {"rx": "rx", "same": "rx"}.get(table.next_path.get("z_bp", {}).get("from", "rx"), "rx")
    for r, t in pairs:
        for path in t.paths:
            side = next_side if path == "next" else _SIDE_OF_PATH[path]
            if r.host and r.host != hosts.get(side):
                continue
            value[path] = float(_row_field_value(r, t, table, f_b))
            used.append(r)
    return _Slot(value, tuple(dict.fromkeys(used)))


# ------------------------------------------------------------------ the sheet's values

def _unique(x):
    """A value the reader repeats per case or per gain, as one number where every copy is the same."""
    a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
    if a.size and np.all(a == a[0]):
        return float(a[0])
    return a


def _rows2(x) -> np.ndarray:
    a = np.asarray(x, dtype=float)
    return a.reshape(1, -1) if a.ndim == 1 else a


def sheet_values(par: Parameters) -> dict:
    """A sheet's value of each item the tables set, in the field's unit, as the sheet's reader gives it (package blocks resolved
    by ``PKG_NAME``, the package cases those ``z_p select`` names).

    Parameters
    ----------
    par : Parameters
        From :func:`linkelf.io.com_params.parameters_from_sheet`, before or after :func:`~linkelf.io.com_params.derive_parameters`.

    Returns
    -------
    dict
        As :func:`table_values` gives the table's, without the rows.
    """
    pk, out = par.package, {}
    scalar = {"f_b": "signal.f_baud_hz", "f_min": "file.f_min_hz", "Delta_f": "file.delta_f_hz", "f_r": "rx.f_r", "c(0)": "tx.c0_min",
              "f_z": "ctle.f_z_hz", "f_p1": "ctle.f_p1_hz", "f_p2": "ctle.f_p2_hz", "f_HP_PZ": "ctle.f_hp_hz", "A_v": "tx.a_v",
              "A_fe": "tx.a_fe", "A_ne": "tx.a_ne", "L": "signal.n_levels", "R_LM": "signal.rlm", "SNR_TX": "tx.snr_tx_db",
              "M": "signal.samples_per_ui", "N_b": "dfe.n_taps", "N_bg": "dfe.n_bg", "N_bf": "dfe.n_bf", "N_f": "dfe.n_f",
              "bmaxg": "dfe.bmaxg", "B_float_RSS_MAX": "dfe.b_float_rss_max", "N_tail_start": "dfe.n_tail_start",
              "sigma_RJ": "noise.sigma_rj_ui", "A_DD": "noise.a_dd_ui", "eta_0": "noise.eta_0_v2_per_ghz", "DER_0": "signal.der_target",
              "T_r": "tx.t_r_ns", "R_0": "file.z0_ohm", "N_qb": "rx.n_qb", "P_qc": "rx.p_qc", "MLSE": "rx.mlse",
              "ffe_pre_tap_len": "ffe.pre_len", "ffe_post_tap_len": "ffe.post_len", "ffe_pre_tap1_max": "ffe.pre_tap1_max",
              "ffe_post_tap1_max": "ffe.post_tap1_max", "ffe_tapn_max": "ffe.tapn_max", "Include PCB": "board.include",
              "board_tl_tau": "board.tau_ns_per_mm", "board_Z_c": "board.z_c_ohm", "C_0": "board.c_near_f", "C_1": "board.c_far_f",
              "COM Pass threshold": "report.pass_threshold_db"}
    for item, path in scalar.items():
        v = get_field(par, path)
        if v is None or isinstance(v, str):
            continue
        out[item] = _unique(v) if np.size(v) else None
    if par.ctle.kind == "CL120e" and np.size(par.ctle.f_z_hz):    # the reader scales the CL120e zero by the gain: the sheet's cell back
        g = np.atleast_1d(np.asarray(par.ctle.g_dc_db, dtype=float)).ravel()
        out["f_z"] = _unique(np.asarray(par.ctle.f_z_hz, dtype=float).ravel()[: g.size] * 10.0 ** (g / 20))
    for key, steps in par.tx.ffe_steps.items():
        k = int(key[2:])
        out[f"c({'-' if key.startswith('cm') else ''}{k})"] = np.atleast_1d(np.asarray(steps, dtype=float)).ravel()
    out["g_DC"] = np.atleast_1d(np.asarray(par.ctle.g_dc_db, dtype=float)).ravel()
    out["g_DC_HP"] = np.atleast_1d(np.asarray(par.ctle.g_dc2_db, dtype=float)).ravel()
    bmax, bmin = np.atleast_1d(np.asarray(par.dfe.bmax, dtype=float)), np.atleast_1d(np.asarray(par.dfe.bmin, dtype=float))
    if bmax.size:
        out["b_max(1)"], out["b_max(2..N_b)"] = float(bmax[0]), bmax[1:]
    if bmin.size:
        out["b_min(1)"], out["b_min(2..N_b)"] = float(bmin[0]), bmin[1:]
    out["board_tl_gamma0_a1_a2"] = np.atleast_1d(np.asarray(par.board.gamma_coeffs, dtype=float)).ravel()
    names = list(pk.names or [])
    for item, getter in (("C_d", lambda k: _rows2(pk.c_die_f)[k] if np.ndim(pk.c_die_f) == 2 else np.ravel(pk.c_die_f)[k]),
                         ("L_s", lambda k: _rows2(pk.l_comp_h)[k] if np.ndim(pk.l_comp_h) == 2 else np.ravel(pk.l_comp_h)[k]),
                         ("C_b", lambda k: np.ravel(pk.c_bump_f)[k]), ("C_p", lambda k: np.ravel(pk.c_ball_f)[k]),
                         ("R_d", lambda k: np.ravel(pk.r_die_ohm)[k]), ("package_Z_c", lambda k: _rows2(pk.z_c_ohm)[k]),
                         ("package_tl_gamma0_a1_a2", lambda k: np.ravel(pk.blocks[names[k]]["pkg_gamma0_a1_a2"] if names else pk.gamma_coeffs)),
                         ("package_tl_tau", lambda k: float(np.ravel(pk.blocks[names[k]]["pkg_tau"] if names else pk.tau_ns_per_mm)[0]))):
        side = {}
        for k, s in enumerate(("tx", "rx")):
            v = getter(k)
            side[s] = float(v) if np.ndim(v) == 0 or np.size(v) == 1 else np.asarray(v, dtype=float)
        out[item] = side
    select = [int(c) for c in np.atleast_1d(np.asarray(pk.case_select, dtype=float)).ravel()]
    cases = []
    for c in select:
        cases.append({p: np.asarray(_rows2(get_field(par, _ZP_FIELD[p]))[c - 1], dtype=float) for p in _PATHS})
    out["z_p"] = cases
    out["z_bp"] = {p: float(np.ravel(get_field(par, _ZBP_FIELD[p]))[0]) for p in _PATHS}
    return out


# ------------------------------------------------------------------ the comparison

def _close(a, b) -> bool:
    if a is None or b is None:
        return a is None and b is None
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return False
    scale = max(float(np.nanmax(np.abs(a))) if a.size and not np.all(np.isnan(a)) else 0.0, 1e-300)
    return bool(np.allclose(a, b, rtol=1e-9, atol=1e-12 * scale, equal_nan=True))


def _same(a, b) -> bool:
    return _close(np.sort(np.atleast_1d(np.asarray(a, dtype=float))), np.sort(np.atleast_1d(np.asarray(b, dtype=float))))


def _given(table_v: np.ndarray, sheet_v) -> bool:
    """A per-position table value against the sheet's: the positions the table gives, NaN elsewhere."""
    if sheet_v is None:
        return False
    t = np.atleast_1d(np.asarray(table_v, dtype=float))
    s = np.atleast_1d(np.asarray(sheet_v, dtype=float))
    keep = ~np.isnan(t)
    if not keep.any():
        return True
    if s.size < t.size:
        return False
    return _close(t[keep], s[: t.size][keep])


class ItemComparison(NamedTuple):
    """One item of :class:`SheetComparison`.

    Attributes
    ----------
    item : str
        The sheet's entry (``"z_p"``: the package cases; ``"z_bp"``: the board lengths).
    field : str
        The :class:`~linkelf.core.parameters.Parameters` field.
    status : str
        One of :data:`STATUSES`.
    table : object
        The table's value in the field's unit (None when the table gives none).
    sheet : object
        The sheet's value in the field's unit (None when the sheet holds none).
    governs : str
        ``"table"`` where they differ, else ``""``.
    sources : tuple of str
        The rows that give the table's value.
    cells : tuple of str
        The sheet's cells, ``"<name>!<cell>"``.
    note : str
        A reading, an exception, the order of the tests, a draft.
    """

    item: str
    field: str
    status: str
    table: object
    sheet: object
    governs: str
    sources: tuple[str, ...]
    cells: tuple[str, ...]
    note: str = ""


@dataclass(frozen=True)
class SheetComparison:
    """A config sheet against its clause's table (:func:`compare_sheet`).

    Attributes
    ----------
    table : ComTable
    sheet : str
        How the sheet is named.
    classes, hosts : dict
        The package class and host class of each side the table's values are read for: as the sheet's package blocks and lengths
        say, except that on a side the table describes a choice that places the components (Annex 176D's direction) gives it.
    items : tuple of ItemComparison
        Each item the table sets, then each the sheet alone holds.
    draft_note : str
        For a draft: the sheet's draft against the table's.
    choices : dict
        The table's choices as compared (:func:`table_values`).
    """

    table: ComTable
    sheet: str
    classes: dict
    hosts: dict
    items: tuple[ItemComparison, ...]
    draft_note: str = ""
    choices: dict = field(default_factory=dict)

    def by_status(self, status: str) -> tuple[ItemComparison, ...]:
        """The items of one status."""
        return tuple(i for i in self.items if i.status == status)

    def item(self, name: str) -> ItemComparison:
        for i in self.items:
            if i.item == name:
                return i
        raise KeyError(name)

    def summary(self) -> dict[str, int]:
        """How many items of each status."""
        return {s: len(self.by_status(s)) for s in STATUSES}


def _load(config, label: str | None) -> tuple[np.ndarray, str]:
    """A sheet's cells and how it is named: from a file, or a cell array as it is (``label`` or ``"cells"``)."""
    if isinstance(config, np.ndarray):
        return config, label or "cells"
    path = Path(config)
    return CP.load_parameter_sheet(path), label or path.name


def _entries(sheet) -> dict:
    entries, _ = CP.sheet_entries(sheet, dict(_COMMAND))
    return {e.key: e for e in entries}


def _sheet_names(item: str) -> tuple[str, ...]:
    if item == "z_p":
        return (*_ZP_SHEET.values(), "z_p select")
    if item == "z_bp":
        return tuple(_ZBP_SHEET.values())
    return (item,)


def _cells(item: str, entries: dict, where: str) -> tuple[str, ...]:
    names = {n.lower() for n in _sheet_names(item)}
    return tuple(f"{where}!{e.cell}" + (f" ({k})" if e.block else "") for k, e in entries.items() if e.name.lower() in names)


def _sheet_classes(table: ComTable, par: Parameters) -> dict:
    names = list(par.package.names or [])
    if not names or not table.classes:
        return {"tx": "", "rx": ""}
    out = {}
    for side, name in zip(("tx", "rx"), (names[0], names[-1])):
        if name not in table.classes:
            raise ValueError(f"{table.name}: the sheet's package block {name!r} is no package class of the table "
                             f"(known: {sorted(table.classes)})")
        out[side] = table.classes[name]
    return out


def _sheet_hosts(table: ComTable, par: Parameters, classes: dict, hosts: dict | None) -> dict:
    """Each side's host class: given, or the one whose package class and z_p^(1) the sheet's selected case holds."""
    if not table.hosts:
        return {}
    if hosts:
        for side, h in hosts.items():
            if h not in table.hosts:
                raise ValueError(f"{table.name}: no host class {h!r} (known: {sorted(table.hosts)})")
        return dict(hosts)
    out = {}
    first = int(np.ravel(np.asarray(par.package.case_select, dtype=float))[0]) - 1
    for side, path in (("tx", "tx"), ("rx", "rx")):
        z1 = float(_rows2(get_field(par, _ZP_FIELD[path]))[first][0])
        match = [h for h, v in table.hosts.items() if v["class"] == classes[side] and _close(v["z_p1_mm"], z1)]
        if len(match) != 1:
            raise ValueError(f"{table.name}: the sheet's {side} side (package class {classes[side]}, z_p^(1) = {z1:g} mm) is no single "
                             "host class; give hosts=")
        out[side] = match[0]
    return out


def _zp_compare(table_cases: list, sheet_cases: list, sides: tuple) -> tuple[bool, str]:
    """The tests against the sheet's selected cases, as sets: (equal, note)."""
    paths = [p for p in _PATHS if _SIDE_OF_PATH[p] in sides]
    if len(table_cases) != len(sheet_cases):
        return False, f"the table has {len(table_cases)} package cases, the sheet runs {len(sheet_cases)}"

    def match(t, s):
        return all(p not in t or _given(t[p], s[p]) for p in paths)

    if all(match(t, s) for t, s in zip(table_cases, sheet_cases)):
        return True, ""
    import itertools
    for perm in itertools.permutations(range(len(sheet_cases))):
        if all(match(t, sheet_cases[j]) for t, j in zip(table_cases, perm)):
            return True, f"the same package cases in another order: test k is the sheet's selected case {[j + 1 for j in perm]}"
    return False, ""


def _compare_item(item: str, tv, sv, sides: tuple) -> tuple[str, str]:
    """(status, note) of an item both hold."""
    if item == "z_p":
        ok, note = _zp_compare(tv, sv, sides)
        return ("equal" if ok else "different"), note
    if item == "z_bp":
        paths = [p for p in _PATHS if _SIDE_OF_PATH[p] in sides]
        ok = all(p not in tv or _close(tv[p], sv.get(p)) for p in paths)
        return ("equal" if ok else "different"), ""
    if isinstance(tv, dict):
        ok = all(tv.get(s) is None or _given(tv[s], sv[s]) for s in sides)
        return ("equal" if ok else "different"), ""
    if _SWEPT_ITEMS.match(item):
        return ("equal" if _same(tv, sv) else "different"), ""
    if isinstance(tv, np.ndarray) and item.startswith(("b_max", "b_min", "board_tl_gamma")):
        return ("equal" if _given(tv, sv) else "different"), ""
    return ("equal" if _close(tv, sv) else "different"), ""


def _to_jsonable(v):
    if isinstance(v, np.ndarray):
        return [None if isinstance(x, float) and math.isnan(x) else x for x in v.tolist()]
    if isinstance(v, dict):
        return {k: _to_jsonable(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_to_jsonable(x) for x in v]
    if isinstance(v, float) and math.isnan(v):
        return None
    if isinstance(v, np.generic):
        return v.item()
    return v


def _field_of(item: str, slot: _Slot | None) -> str:
    if item == "z_p":
        return ", ".join(_ZP_FIELD.values()) + ", package.case_select"
    if item == "z_bp":
        return ", ".join(_ZBP_FIELD.values())
    for r in (slot.rows if slot else ()):
        for t in r.targets:
            if t.item == item and t.field:
                return t.field
    return ""


def compare_sheet(table: ComTable | str, config, *, label: str | None = None, hosts: dict | None = None,
                  choices: dict | None = None) -> SheetComparison:
    """A COM config sheet against its clause's table, item by item.

    Parameters
    ----------
    table : ComTable or str
        The table, or its name.
    config : str, Path or numpy.ndarray
        The sheet (.xlsx, or a .mat or .csv holding the same cell), as the catalog names it or a recorded case's, or its cells
        (:func:`linkelf.io.com_params.load_parameter_sheet`; a profile's: :func:`linkelf.system.reference.sheet_cells`).
    label : str, optional
        How the sheet is named in the cells (default: its file name, or ``"cells"``).
    hosts : dict, optional
        ``{"tx": host, "rx": host}`` (Clause 179). Default: the host class whose package class and z_p^(1) each side holds.
    choices : dict, optional
        As :func:`table_values`: required where the table offers a choice (Annex 120F's ``der_case``). Annex 176D's direction puts
        each component on its side: the table's values of a side are its component's, against the sheet's own package blocks for
        that side (a sheet whose blocks are placed for the other direction differs in them).

    Returns
    -------
    SheetComparison
        An item the table gives and the sheet holds is ``"equal"`` or ``"different"`` (the table governs); one the
        sheet does not hold is ``"only_table"`` (the reader's value is shown); one the clause takes from a measurement
        (178.9.3.4) is ``"not_applicable"``; each entry of the sheet that sets no item of the table is ``"only_sheet"``.

    Raises
    ------
    ValueError
        The sheet's package blocks are no class of the table, or a side is no single host class and no ``hosts`` is given; a choice of
        the table not given.
    """
    table = com_table(table) if isinstance(table, str) else table
    placed = _choice_classes(table, _check_choices(table, choices))
    sheet, where = _load(config, label)
    entries = _entries(sheet)
    par = CP.parameters_from_sheet(sheet, dict(_COMMAND))
    classes = _sheet_classes(table, par)
    classes.update({s: placed[s] for s in table.sides if s in placed})    # the direction's, against the sheet's blocks as they are
    hosts = _sheet_hosts(table, par, classes, hosts)
    tvals = table_values(table, classes=classes, hosts=hosts, choices=choices)
    svals = sheet_values(par)
    held = {e.name.lower() for e in entries.values()}
    sides = table.sides
    items = []
    for item, slot in tvals.items():
        names = _sheet_names(item)
        field_ = _field_of(item, slot)
        sources = tuple(r.source for r in slot.rows)
        cells = _cells(item, entries, where)
        why = table.exception(item)
        if why:
            items.append(ItemComparison(item, field_, "not_applicable", _to_jsonable(slot.value), _to_jsonable(svals.get(item)), "",
                                        sources, cells, why))
            continue
        sv = svals.get(item)
        present = any(n.lower() in held for n in names)
        if not present and item not in ("z_p",):
            items.append(ItemComparison(item, field_, "only_table", _to_jsonable(slot.value), _to_jsonable(sv), "table", sources, cells,
                                        "the sheet holds no entry: its reader's own value is shown"))
            continue
        status, note = _compare_item(item, slot.value, sv, sides)
        reading = table.next_path.get(item, {}).get("reading", "") if item in ("z_p", "z_bp") else ""
        if reading:
            note = f"{note}; {reading}".strip("; ")
        if status == "different" and table.status == "draft":
            note = (note + "; " if note else "") + "a draft: the sheet's earlier draft against this draft's table, not called a sheet error"
        changed_by = [r for r in slot.rows if r.document != table.document]
        if changed_by:
            r0 = changed_by[0]
            what = f", {r0.choice[0]} {r0.choice[1]}" if r0.choice else ""
            note = (note + "; " if note else "") + f"the table's value here is {r0.document}'s change to the table{what}"
        items.append(ItemComparison(item, field_, status, _to_jsonable(slot.value), _to_jsonable(sv),
                                    "table" if status == "different" else "", sources, cells, note))
    covered = {n.lower() for item in tvals for n in _sheet_names(item)} | {"pkg_name"}
    forbidden = {name.lower(): why for name, why in table.forbids}
    for key, e in entries.items():
        if e.name.lower() in covered:
            continue
        note, governs = _only_sheet_note(e.name), ""
        a = _numbers(e.value)
        if e.name.lower() in forbidden and a is not None and a.size and np.any(a != 0):
            note, governs = f"the table has no place for it: {forbidden[e.name.lower()]}", "table"
        items.append(ItemComparison(key, "", "only_sheet", None, _to_jsonable(e.value) if not isinstance(e.value, float) or
                                    not math.isnan(e.value) else None, governs, (), (f"{where}!{e.cell}",), note))
    draft = ""
    if table.status == "draft":
        draft = (f"{table.document} is an unapproved draft; the recorded sheets are for an earlier draft (D2.3, or as the sheet says), "
                 "so a difference is a difference between drafts and the table governs only in a profile from the table")
    return SheetComparison(table, where, classes, hosts, tuple(items), draft, dict(choices or {}))


def _only_sheet_note(name: str) -> str:
    low = name.lower()
    if low in ("erl pass threshold", "n_bx", "tr_tdr", "n", "beta_x", "rho_x", "fixture delay time", "tdr", "erl", "erl_only",
               "tdr_w_txpkg", "tdr_butterworth", "tukey_window", "report_modal_erl", "z_t"):
        return "ERL and TDR (93A.5): the clause's ERL table, not entered here"
    if low in ("f_v", "f_f", "f_n", "a_ft", "a_nt", "f_1", "f_2", "f_2_ild", "flim"):
        return "integrated crosstalk noise and the fitted insertion loss: other subclauses' values, not entered here"
    return ""


# ------------------------------------------------------------------ a profile from the table

def _range_text(values: np.ndarray) -> str:
    """A swept setting's values as a sheet writes them: ``"[lo:step:hi]"`` when evenly stepped."""
    v = np.asarray(values, dtype=float)
    if v.size == 1:
        return repr(float(v[0]))
    steps = np.diff(v)
    if np.allclose(steps, steps[0], rtol=1e-9, atol=1e-12):
        step = round(float(steps[0]), 12)
        return f"[{float(v[0])!r}:{step!r}:{float(v[-1])!r}]"
    return _cell_value(v)


def _sheet_unit(item: str, field_: str) -> str:
    return _SHEET_UNIT.get(item, _field_unit(field_) if field_ else "mm")


def _num(v, item: str, field_: str):
    return convert_unit(v, _field_unit(field_) if field_ else "mm", _sheet_unit(item, field_))


def _side_cells(item: str, tv: dict, field_: str, held_tx, held_rx):
    """A per-side item's cell as a plain sheet entry writes it: one column per side (a stage or a segment per row)."""
    sides = []
    for side, held in (("tx", held_tx), ("rx", held_rx)):
        v = tv.get(side)
        if v is None:
            v = held
        a = np.atleast_1d(np.asarray(v, dtype=float))
        h = np.atleast_1d(np.asarray(held, dtype=float))
        if np.isnan(a).any():
            a = np.where(np.isnan(a), h[: a.size] if h.size >= a.size else np.nan, a)
        sides.append(np.asarray(_num(a, item, field_), dtype=float))
    return sides


def _matrix_text(rows: Sequence[Sequence[float]]) -> str:
    return "[" + "; ".join(" ".join(repr(float(x)) for x in row) for row in rows) + "]"


class _Writer:
    """Sheet cells of a profile from the table: a plain entry, or a package block's entry for the side's block."""

    def __init__(self, profile: Profile, par: Parameters, table: ComTable, source_of):
        self.params = dict(profile.parameters)
        self.limits = dict(profile.limits)
        self.par = par
        self.table = table
        self.names = list(par.package.names or [])
        self.source_of = source_of
        self.written: list[str] = []

    def key(self, name: str, side: str = "") -> str:
        """The profile key of a sheet entry: in the side's package block where the sheet names one."""
        if self.names and name in _BLOCK_ITEMS + tuple(_ZP_SHEET.values()):
            block = self.names[0] if side in ("tx", "") else self.names[-1]
            return f"{block}/{name}"
        for k in self.params:
            if k.lower() == name.lower():
                return k
        return name

    def put(self, key: str, value, item: str, source: str | None = None) -> None:
        self.params[key] = Parameter(key, value, "", self.source_of(item) if source is None else source)
        self.written.append(key)


def _write_item(w: _Writer, item: str, slot: _Slot, sv, classes: dict) -> None:
    """Write one item's table value into the profile's sheet cells.

    A per-side item goes to each side's cell: in a package block, the side's block (the first ``PKG_NAME`` names for the
    transmitter, the second for the receiver), its Tx entry or its Rx entry of a pair (``C_p``, ``R_d``) or its row of
    ``package_Z_c``. Every number of a cell written is in the sheet's unit (Table 93A-1's: ``C_p`` in nF), the entries the table
    does not give too, which keep the sheet's own numbers as its cell writes them (the reader's value converted where the cell
    holds none): a block that serves both sides, by the sheet or by a builder that names it for both, reads the table's value, or
    the sheet's, on each.
    """
    field_ = _field_of(item, slot)
    tv = slot.value
    if item == "z_p":
        _write_zp(w, tv, sv)
        return
    if item == "z_bp":
        for path, v in tv.items():
            w.put(w.key(_ZBP_SHEET[path]), float(v), item)
        return
    if item in _SIDE_ITEMS:
        if w.names and item in _BLOCK_ITEMS:
            blocks = {"tx": w.names[0], "rx": w.names[-1]}
            for side, block in blocks.items():
                if tv.get(side) is None:
                    continue
                rec = w.par.package.blocks[block]
                held = {"C_p": rec["C_pkg_board"], "R_d": rec["R_diepad"], "package_Z_c": rec["pkg_Z_c"],
                        "package_tl_gamma0_a1_a2": rec["pkg_gamma0_a1_a2"], "package_tl_tau": rec["pkg_tau"]}[item]
                k = 0 if side == "tx" else 1
                if item == "package_Z_c":
                    z = np.array(_rows2(held), dtype=float)
                    a = np.asarray(tv[side], dtype=float)
                    for i, v in enumerate(a):
                        if not math.isnan(v):
                            z[k, i] = v
                    if blocks["tx"] == blocks["rx"]:
                        other = np.asarray(tv["rx" if side == "tx" else "tx"] if tv.get("rx" if side == "tx" else "tx") is not None else [], dtype=float)
                        for i, v in enumerate(other):
                            if not math.isnan(v):
                                z[1 - k, i] = v
                    w.put(f"{block}/package_Z_c", _matrix_text(z.T), item)
                elif item == "package_tl_gamma0_a1_a2":
                    a = np.where(np.isnan(np.asarray(tv[side], dtype=float)), np.ravel(held)[:3], tv[side])
                    w.put(f"{block}/package_tl_gamma0_a1_a2", _cell_value(a), item)
                elif item == "package_tl_tau":
                    w.put(f"{block}/package_tl_tau", float(tv[side]), item)
                else:                       # the entries held as the cell writes them (nF for C_p), not as the reader holds them (F)
                    cell = w.params.get(f"{block}/{item}")
                    raw = _numbers(cell.value) if cell is not None else None
                    if raw is not None and np.size(raw) and not np.isnan(raw).any():
                        pair = np.resize(np.asarray(raw, dtype=float).ravel(), 2)
                    else:
                        pair = np.resize(np.asarray(_num(np.ravel(np.asarray(held, dtype=float)), item, field_), dtype=float), 2)
                    pair[k] = float(_num(tv[side], item, field_))
                    if blocks["tx"] == blocks["rx"] and tv.get("rx" if side == "tx" else "tx") is not None:
                        pair[1 - k] = float(_num(tv["rx" if side == "tx" else "tx"], item, field_))
                    w.put(f"{block}/{item}", _cell_value(pair), item)
            return
        held = sv
        tx, rx = _side_cells(item, tv, field_, held["tx"], held["rx"])
        if item in ("C_d", "L_s") and tx.size > 1:
            w.put(w.key(item), _matrix_text([tx, rx]), item)
        elif item == "package_Z_c":
            w.put(w.key(item), _matrix_text(np.vstack([tx, rx]).T), item)
        elif item == "package_tl_gamma0_a1_a2":
            w.put(w.key(item), _cell_value(tx), item)
        elif item == "package_tl_tau":
            w.put(w.key(item), float(tx[0]), item)
        else:
            w.put(w.key(item), _cell_value(np.array([tx[0], rx[0]])), item)
        return
    if w.names and item in _BLOCK_ITEMS:                                    # A_v, A_fe, A_ne in the package blocks
        for block in dict.fromkeys(w.names):
            w.put(f"{block}/{item}", float(_num(tv, item, field_)), item)
        return
    if _SWEPT_ITEMS.match(item):
        a = np.asarray(tv, dtype=float)
        key = w.key(item)
        w.put(key, _range_text(a), item)
        if a.size > 1:
            w.limits[key] = (float(np.min(a)), float(np.max(a)))   # a standard profile's limits are its swept ranges
        else:
            w.limits.pop(key, None)
        return
    if item in ("b_max(2..N_b)", "b_min(2..N_b)", "board_tl_gamma0_a1_a2"):
        a = np.asarray(tv, dtype=float)
        if np.isnan(a).any():
            raise ProfileConflict(f"{w.table.name}: {item} is not given at every position")
        w.put(w.key(item), _cell_value(a), item)
        return
    if item == "MLSE" or item == "Include PCB":
        w.put(w.key(item), float(tv), item)
        return
    if item in ("C_0", "C_1"):
        w.put(w.key(item), _cell_value(np.atleast_1d(_num(tv, item, field_))), item)
        return
    w.put(w.key(item), float(_num(tv, item, field_)), item)


def _write_zp(w: _Writer, tests: list, sheet_cases: list) -> None:
    """The package cases: each path's z_p with one column per test (as many segments as the sheet's entry, or the table's where it
    gives more), and z_p select naming them all."""
    n = len(tests)
    select = [int(c) for c in np.atleast_1d(np.asarray(w.par.package.case_select, dtype=float)).ravel()]
    if w.names:                         # every path of every block the sheet names, so that a block's cases agree
        writes = []
        for block in dict.fromkeys(w.names):
            rec = w.par.package.blocks[block]
            for path in _PATHS:
                rows = _rows2(rec[f"z_p_{path}_cases"])
                held = [rows[select[min(k, len(select) - 1)] - 1] for k in range(n)]
                mine = block == (w.names[0] if _SIDE_OF_PATH[path] == "tx" else w.names[-1])
                writes.append((f"{block}/{_ZP_SHEET[path]}", path, held, mine))
    else:
        writes = [(w.key(_ZP_SHEET[path]), path, [sheet_cases[min(k, len(sheet_cases) - 1)][path] for k in range(n)], True)
                  for path in _PATHS]
    for key, path, held_cols, mine in writes:
        held_entry = w.params.get(key)
        raw = _numbers(held_entry.value) if held_entry is not None else None
        n_seg = int(np.atleast_2d(raw).shape[0]) if raw is not None and np.size(raw) else 4
        cols = []
        for k, test in enumerate(tests):
            full = np.array(held_cols[k], dtype=float, copy=True)
            a = np.asarray(test.get(path, full), dtype=float) if mine else full
            full[: a.size] = np.where(np.isnan(a), full[: a.size], a)
            given = int(np.max(np.nonzero(~np.isnan(a))[0])) + 1 if np.any(~np.isnan(a)) else 0
            cols.append(full[: max(n_seg, given)])
        width = max(c.size for c in cols)
        cols = [np.pad(c, (0, width - c.size)) for c in cols]
        w.put(key, _matrix_text(np.array(cols).T), "z_p")
    w.put(w.key("z_p select"), _cell_value(np.arange(1.0, n + 1)), "z_p")


def _placed_blocks(table: ComTable, par: Parameters, chosen: dict) -> tuple[str, str] | None:
    """The package blocks (transmitter's, receiver's) that put each component on the side the table's choice puts it (Annex
    176D's direction), where the sheet's ``PKG_NAME`` does not: on each side the table describes, the sheet's block of that side
    when its class is the one wanted, else the other side's block, else the first block of that class the sheet holds. None where
    the sheet's blocks are placed already (or it names none, or no choice places the components).

    Raises
    ------
    ProfileConflict
        The sheet holds no package block of a class a side needs.
    """
    want = _choice_classes(table, chosen)
    names = list(par.package.names or [])
    if not want or not names:
        return None
    given = [names[0], names[-1]]
    placed = list(given)
    for k, side in enumerate(("tx", "rx")):
        if side not in table.sides or side not in want or table.classes.get(placed[k]) == want[side]:
            continue
        pick = next((b for b in (given[1 - k], *par.package.blocks) if table.classes.get(b) == want[side]), None)
        if pick is None:
            raise ProfileConflict(f"{table.name}: {dict(chosen)} puts the {want[side]} package on the {side} side; the sheet holds no "
                                  f"package block of that class (its blocks: {list(par.package.blocks)})")
        placed[k] = pick
    return None if placed == given else (placed[0], placed[1])


def _with_package_names(sheet: np.ndarray, names: tuple[str, str]) -> np.ndarray:
    """The sheet's cells with ``PKG_NAME`` naming ``names`` (transmitter's, receiver's)."""
    cells = np.array(sheet, dtype=object, copy=True)
    for e in _entries(cells).values():
        if e.name.lower() == "pkg_name" and not e.block:
            cells[e.row, e.col] = f"{names[0]} {names[1]}"
            return cells
    raise ValueError("the sheet names no package blocks (PKG_NAME)")


def table_profile(catalog_name: str, config, *, label: str | None = None, hosts: dict | None = None, procedures=(),
                  command: dict | None = None, items: Iterable[str] | None = None, choices: dict | None = None) -> Profile:
    """A catalog profile whose values come from its clause's table, the sheet supplying only what the table leaves out.

    Parameters
    ----------
    catalog_name : str
        A catalog name with a table (:func:`table_for_catalog`).
    config : str or Path
        The sheet that supplies what the table leaves out (a template the catalog names, or a recorded case's).
    label, procedures, command
        As for :func:`~linkelf.profiles.catalog.catalog_profile`.
    hosts : dict, optional
        As for :func:`compare_sheet`.
    items : iterable of str, optional
        The items taken from the table (names of :meth:`ComTable.items`); the sheet supplies the others too. Default: all, the
        profile from the table. A part of them shows what each difference does to a run.
    choices : dict, optional
        As :func:`table_values`: required where the table offers a choice (Annex 120F's ``der_case``; :func:`infer_choice`).

    Returns
    -------
    Profile
        The sheet's profile with every item the comparison calls ``"different"`` or ``"only_table"`` written from the table, its
        source the table's rows; an item ``"equal"`` keeps the sheet's cell with the table's rows as its source. Two parameters
        say what was done: ``com_table`` (the table's name) and ``sheet_supplies`` (the items and entries the sheet supplies:
        what the table leaves out, what the clause takes from a measurement, and any item left out of ``items``); a table with a
        choice adds ``com_table_choices`` (the options taken, with the source of the choice).

        Annex 176D's direction places the components (Table 176D-6; :func:`table_values`): where the sheet's ``PKG_NAME`` puts a
        component on the other side, the profile names the sheet's blocks the other way round (module to host on a host-to-module
        sheet: ``PKG_Module`` for the transmitter, ``PKG_HiR_CLASSB`` for the receiver), and every package value is written to the
        block of the side the direction puts it on: the host's lines, line parameters, impedances and C_p to the host's side, the
        module's C_p and no lines to the module's, whichever end transmits. Each cell is written in the sheet's unit on every
        side (``C_p`` in nF, the entries the table does not give as the sheet holds them), so a block a builder later names for
        both sides reads its own value on each.

    Raises
    ------
    ProfileConflict
        The sheet holds what the table forbids (a transmitter equalizer tap the table has not, a receiver FFE or a quantizer the
        reference receiver has not), other than zero or empty; the sheet holds no package block of a class the direction needs on
        a side.
    ValueError
        The catalog profile has no table, ``items`` names one the table does not set, or a choice of the table is not given.
    """
    from linkelf.profiles.catalog import catalog_profile     # the catalog's option values="table" calls this

    table = table_for_catalog(catalog_name)
    options = _check_choices(table, choices)
    path = Path(config)
    sheet = CP.load_parameter_sheet(path)
    placed = _placed_blocks(table, CP.parameters_from_sheet(sheet, dict(_COMMAND)), options)
    if placed is None:
        cmp = compare_sheet(table, config, label=label, hosts=hosts, choices=choices)
    else:                                   # the blocks named for the direction first: the comparison is of the sheet so placed
        sheet = _with_package_names(sheet, placed)
        cmp = compare_sheet(table, sheet, label=label or path.name, hosts=hosts, choices=choices)
    entries = _entries(sheet)
    for item, why in table.forbids:
        for e in entries.values():
            if e.name.lower() == item.lower():
                a = _numbers(e.value)
                if a is not None and a.size and np.any(a != 0):
                    raise ProfileConflict(f"{table.name}: the sheet holds {e.name} = {e.value!r}; {why}")
    base = catalog_profile(catalog_name, config, procedures=procedures, label=label, command=command)
    par = CP.parameters_from_sheet(sheet, dict(_COMMAND))
    classes = cmp.classes
    tvals = table_values(table, classes=classes, hosts=cmp.hosts, choices=choices)
    svals = sheet_values(par)
    by_item = {i.item: i for i in cmp.items}

    def source_of(item):
        slot = tvals[item]
        return "; ".join(dict.fromkeys(r.source for r in slot.rows))

    chosen = set(tvals) if items is None else set(items)
    if chosen - set(tvals):
        raise ValueError(f"{table.name}: no item {sorted(chosen - set(tvals))} in the table (it sets {list(tvals)})")
    w = _Writer(base, par, table, source_of)
    if placed is not None:
        why = "; ".join(f"{c['sides']['source']} ({n}: {options[n]})" for n, c in table.choices.items() if c.get("sides") and n in options)
        w.put(w.key("PKG_NAME"), f"{placed[0]} {placed[1]}", "PKG_NAME", source=why)
    for item, slot in tvals.items():
        c = by_item[item]
        if item not in chosen:
            continue
        if c.status in ("different", "only_table"):
            _write_item(w, item, slot, svals.get(item), classes)
        elif c.status == "equal":
            for k, p in list(w.params.items()):
                block, _, name = k.rpartition("/")
                if block and block not in w.names:
                    continue                                        # a package block the sheet does not use
                if name.lower() in {n.lower() for n in _sheet_names(item)}:
                    w.params[k] = Parameter(p.name, p.value, p.unit, f"{source_of(item)} (equal to {p.source})")
    if "L" in chosen and by_item.get("L") is not None and by_item["L"].status in ("different", "only_table"):
        level = float(tvals["L"].value)                          # the modulation a profile names follows the table's L
        w.params["modulation"] = Parameter("modulation", modulation_name(level), "", f"{source_of('L')} (L = {level:g})")
    supplied = (tuple(i.item for i in cmp.items if i.status in ("only_sheet", "not_applicable"))
                + tuple(i for i in tvals if i not in chosen and by_item[i].status != "not_applicable"))
    w.params["com_table"] = Parameter("com_table", table.name, "", f"{table.document} {table.subclause}, Tables {', '.join(table.tables)}")
    w.params["sheet_supplies"] = Parameter("sheet_supplies", supplied, "", f"{cmp.sheet}: what {table.name} leaves out, or was not asked for")
    if table.choices:
        w.params["com_table_choices"] = Parameter("com_table_choices", dict(choices), "",
                                                  "; ".join(table.choices[n]["source"] for n in sorted(table.choices)))
    return dataclasses.replace(base, parameters=w.params, limits=w.limits,
                               replaced=base.replaced + tuple(f"from {table.name}: {k}" for k in w.written))


# ------------------------------------------------------------------ the verdict

class ComVerdict(NamedTuple):
    """A COM run read against a clause's threshold (:func:`com_verdict`).

    Attributes
    ----------
    verdict : str
        ``"pass"`` when every test's COM is at least the threshold, else ``"fail"``; ``"target"`` for a calibration's target.
    com_db : tuple of float
        Each test's (package case's) COM.
    passed : tuple of bool
        Each test's comparison, as a COM run prints it per package case.
    threshold_db : float
    margin_db : float
        The least COM less the threshold.
    source : str
    """

    verdict: str
    com_db: tuple[float, ...]
    passed: tuple[bool, ...]
    threshold_db: float
    margin_db: float
    source: str


def com_verdict(table: ComTable | str, com_db: float | Iterable[float]) -> ComVerdict:
    """A run's COM against its clause's pass threshold: a pass when every test's COM is at least the threshold.

    Parameters
    ----------
    table : ComTable or str
    com_db : float or iterable of float
        Each test's COM (a run's ``margin_db``, one per package case).

    Returns
    -------
    ComVerdict

    Examples
    --------
    >>> com_verdict("802.3ck-2022-163", [3.0, 4.2]).verdict, com_verdict("802.3ck-2022-163", [2.99, 4.2]).verdict
    ('pass', 'fail')
    >>> com_verdict("P802.3dj-D3.3-178-RxTol", 3.02).verdict
    'target'
    """
    table = com_table(table) if isinstance(table, str) else table
    values = tuple(float(x) for x in np.atleast_1d(np.real(np.asarray(com_db, dtype=complex))).ravel())
    if not values:
        raise ValueError("no COM to judge")
    th = table.threshold
    passed = tuple(v >= th.value_db for v in values)
    if th.relation == "target":
        verdict = "target"
    elif th.relation == ">=":
        verdict = "pass" if all(passed) else "fail"
    else:
        raise ValueError(f"{table.name}: unknown relation {th.relation!r}")
    return ComVerdict(verdict, values, passed, th.value_db, min(values) - th.value_db, th.source)
