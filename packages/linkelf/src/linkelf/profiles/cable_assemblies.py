"""Cable assembly types and MDIs of the twinaxial copper PMD clauses, and the crosstalk paths a cable assembly's COM takes by them, as
data.

A cable assembly's channel operating margin is computed per lane from its signal path and a number of near-end (NEXT) and far-end
(FEXT) crosstalk paths that depends on its type: the MDI connector at the victim's end sets the NEXT count, the connectors at the
victim's end and at the other end set the FEXT count. One profile per clause (``profiles/data/cable_assemblies.json``), named as the
clause's electrical limits profile (:mod:`linkelf.profiles.electrical_limits`):

=========================== ====================================================== ============= ==========================================
name                        PMDs                                                   document      tables
=========================== ====================================================== ============= ==========================================
``802.3ck-2022-162-CR``     100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4               802.3ck-2022  162-22 (paths), 162C-1, 162D-1 to 162D-4
``P802.3dj-D3.3-179-CR``    200GBASE-CR1, 400GBASE-CR2, 800GBASE-CR4, 1.6TBASE-CR8 P802.3dj D3.3 179-25 (paths), 179C-1, 179D-1 to 179D-5
=========================== ====================================================== ============= ==========================================

**What the text says.** IEEE Std 802.3ck-2022 162.11.7.2 computes the near-end and far-end crosstalk paths of a cable assembly's
COM (Equations (162-26) and (162-27)) with k from 1 to n, n the number of Table 162-22 for the cable assembly type; the near-end
paths include the PMD transmitter's own (162.11.7.1.2), the others are those of the other PMD transmitters connected to the same
cable assembly. Table 162-22 gives the NEXT count by the MDI connector at the victim's end and the FEXT count by that connector and
the one at the other end. The types (Annex 162D, informative) are combinations of the plugs at each end, one plug at one end and one
or more (a breakout) at the other, with the number of PMDs they support (Tables 162D-2 to 162D-4); other combinations are possible
(162D.1.1). Each PMD's MDI connectors are those of 162.12 (Annex 162C, Table 162C-1 with the number of PMDs each supports), each
connector's lanes those of 162C.2. P802.3dj D3.3 179.11.4.2.2 gives the same for Clause 179 with Table 179-25 (Annexes 179C and
179D, Tables 179C-1 and 179D-1 to 179D-5); the draft's subclause is 179.11.4.2.2 (its COM is 179.11.4).

**The data.** Every table is held cell by cell as printed (:func:`printed_table`), with its page and the file and PDF page it
was read from; the loader parses it and checks the tables against each other (a type's connectors are MDIs of its PMD, its two ends
carry the same lanes, its supportable PMDs are its lanes over the PMD's, and each plug's share is one of Table 162C-1's or 179C-1's
numbers). One printed cell is read, not taken: Table 162D-3's fourth row names its other end ``112``, read as SFP-DD112 (the
table's ``readings`` say why).

- :func:`connectors`: each connector, its lanes and the PMDs it supports;
- :func:`mdi_connectors`: a PMD's MDI connectors (162.12, 179.12);
- :func:`cable_assembly_types`: the listed types of each PMD; :func:`cable_assembly_type` resolves a type from its two ends, a
  listed one or another combination of the PMD's connectors the text allows (refused otherwise: a connector the PMD does not
  specify, a type of another PMD's table, plugs at both ends, ends of unequal lanes);
- :func:`crosstalk_paths`: the NEXT and FEXT counts of Table 162-22 or 179-25 for a victim's connector and the other end's.

**The far end of a breakout.** The FEXT column names the other end's connector, not how many plugs it has: the count is read once
by that connector, and it counts the transmitters of every plug at the other end that shares the cable with the victim, less the
victim's own signal (Table 162-22's QSFP112 victim with SFP112 at the other end: 3, the four plugs' four transmitters less one). Every
cell of both tables equals the lanes of the larger of the two connectors less one (and NEXT the victim connector's lanes), which
:func:`crosstalk_origin` gives plug by plug from the connectors' lanes (LinkElf's reading of where the paths come from; the counts
are the tables').

Not covered, outside LinkElf's present scope (each profile's ``not_covered``): the connectors' mechanical drawings, the PMD-to-connector
signal assignments and contact mappings, the PICS, and for Clause 179 Annex 179A (informative, the host channel). P802.3dj D3.3 is an
unapproved draft: its profile has status ``"draft"``.

:mod:`linkelf.system.cable_assemblies` checks a channel set against a type.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import Mapping

from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["TABLE_ROLES", "DASH", "CableAssembliesEntry", "PrintedTable", "Connector", "CableAssemblyType", "CrosstalkPaths",
           "PlugShare", "cable_assemblies_catalog", "cable_assemblies_profile", "printed_table", "printed_tables", "connectors",
           "mdi_connectors", "pmd_lanes", "cable_assembly_types", "cable_assembly_type", "crosstalk_paths", "crosstalk_origin",
           "not_covered"]

#: the roles of a clause's tables
TABLE_ROLES = ("crosstalk_paths", "pmds_per_connector", "receptacles_plugs", "cable_types")
#: the dash a table prints for a connector that does not support a PMD
DASH = "—"


@dataclass(frozen=True)
class CableAssembliesEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    interfaces: tuple[str, ...]
    status: str                     #: "published" or "draft"


@dataclass(frozen=True)
class PrintedTable:
    """A table of the text as printed (:func:`printed_table`): ``key`` (``"162-22"``), ``name`` (``"Table 162-22"``), ``title``,
    ``subclause``, ``page`` (the printed page, or pages), ``file`` and ``file_page`` (the PDF and its page it was read from),
    ``role`` (:data:`TABLE_ROLES`), ``pmd`` (a cable type table's PMD), ``columns``, ``rows`` (every cell a string as printed),
    ``readings`` (how a cell that cannot be taken as printed is read: row and column counted from 1, ``printed``, ``read``, ``why``)
    and ``groups`` (a crosstalk table's connectors per row)."""

    key: str
    name: str
    title: str
    subclause: str
    page: object
    file: str
    file_page: object
    role: str
    pmd: str
    columns: tuple
    rows: tuple
    readings: tuple = ()
    groups: tuple = ()

    @property
    def source(self) -> str:
        return f"{self.subclause}, {self.name} (page {self.page})"

    def cell(self, row: int, column: int) -> str:
        """The cell as it is read: row and column counted from 1, a reading in place of the printed text where the table has one."""
        for r in self.readings:
            if r["row"] == row and r["column"] == column:
                return r["read"]
        return self.rows[row - 1][column - 1]


@dataclass(frozen=True)
class Connector:
    """An MDI connector type: ``name``, ``lanes`` (the lanes it supports), ``subclause`` (where the text specifies it), ``pmds`` (each
    PMD it supports and the numbers of that PMD it supports: Table 162C-1 or 179C-1) and ``source``."""

    name: str
    lanes: int
    subclause: str
    pmds: Mapping
    source: str


@dataclass(frozen=True)
class CableAssemblyType:
    """A cable assembly type of one PMD (:func:`cable_assembly_types`, :func:`cable_assembly_type`).

    Attributes
    ----------
    profile, pmd : str
    one_end : str
        The connector at the end with one plug.
    one_end_plugs : int
    other_end : str
        The connector at the other end.
    other_end_plugs : int
        More than one: a breakout.
    supportable_pmds : int
    table : str
        ``"Table 162D-2"`` and so on; empty for a combination the table does not list (162D.1.1, 179D.1.1: other combinations are
        possible).
    row : int
        The table's row, counted from 1; 0 for a combination it does not list.
    source : str
    """

    profile: str
    pmd: str
    one_end: str
    one_end_plugs: int
    other_end: str
    other_end_plugs: int
    supportable_pmds: int
    table: str
    row: int
    source: str

    @property
    def listed(self) -> bool:
        """A type of the PMD's table."""
        return self.row > 0

    @property
    def breakout(self) -> bool:
        """More than one plug at the other end."""
        return self.other_end_plugs > 1

    @property
    def label(self) -> str:
        far = self.other_end if self.other_end_plugs == 1 else f"{self.other_end_plugs} x {self.other_end}"
        return f"{self.pmd}: {self.one_end} to {far}"

    def end_opposite(self, connector: str) -> tuple[str, int]:
        """``(connector, plugs)`` of the end opposite the end of ``connector``."""
        if connector == self.one_end:
            return self.other_end, self.other_end_plugs
        if connector == self.other_end:
            return self.one_end, self.one_end_plugs
        raise ValueError(f"{self.label} has no {connector!r} end: its ends are {self.one_end} and {self.other_end}")


@dataclass(frozen=True)
class CrosstalkPaths:
    """The crosstalk paths of a cable assembly's COM for a victim (:func:`crosstalk_paths`): ``victim`` (the connector at the
    victim's end) and ``other`` (at the other end), ``next`` and ``fext`` (the table's counts), the table's ``row`` and ``column``
    labels, ``table`` (its name) and ``source``."""

    profile: str
    victim: str
    other: str
    next: int
    fext: int
    row: str
    column: str
    table: str
    source: str


@dataclass(frozen=True)
class PlugShare:
    """Where some crosstalk paths come from (:func:`crosstalk_origin`): ``where`` (``"the victim's own plug"``, ``"each other plug at
    the other end"``, ...), ``plugs``, ``per_plug`` (the paths from each) and ``total`` (``plugs * per_plug``)."""

    where: str
    plugs: int
    per_plug: int

    @property
    def total(self) -> int:
        return self.plugs * self.per_plug


# ------------------------------------------------------------------ the data

def _freeze(v):
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "cable_assemblies.json").read_text(encoding="utf-8")
    return json.loads(text)


def cable_assemblies_catalog() -> dict[str, CableAssembliesEntry]:
    """Every cable assemblies profile, by name.

    Examples
    --------
    >>> c = cable_assemblies_catalog()
    >>> sorted(c), c["P802.3dj-D3.3-179-CR"].status, c["802.3ck-2022-162-CR"].interfaces
    (['802.3ck-2022-162-CR', 'P802.3dj-D3.3-179-CR'], 'draft', ('100GBASE-CR1', '200GBASE-CR2', '400GBASE-CR4'))
    """
    return {p["name"]: CableAssembliesEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["interfaces"]), p["status"])
            for p in _data()["profiles"]}


def cable_assemblies_profile(name: str) -> Profile:
    """The profile ``name``: a standard profile whose parameters carry the clause's values and tables with their sources.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.
    ProfileConflict
        The profile's tables disagree with each other (the loader's checks: the module's notes).

    Examples
    --------
    >>> p = cable_assemblies_profile("802.3ck-2022-162-CR")
    >>> p.value("pmd_lanes")["200GBASE-CR2"], p.value("connector_lanes")["QSFP-DD800"], sorted(p.value("tables"))[:2]
    (2, 8, ['162-22', '162C-1'])
    """
    entries = {p["name"]: p for p in _data()["profiles"]}
    if name not in entries:
        raise KeyError(f"no cable assemblies profile {name!r}; the catalog has {sorted(entries)}")
    return _built(name)


@lru_cache(maxsize=None)
def _built(name: str) -> Profile:
    e = next(p for p in _data()["profiles"] if p["name"] == name)
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    where = f"{e['document']} Clause {e['clause']}"
    params["tables"] = Parameter("tables", _freeze(e["tables"]), "", f"{where}: the tables as printed, each with its page")
    params["not_covered"] = Parameter("not_covered", _freeze(e.get("not_covered", [])), "", where)
    for k in ("document", "clause", "status"):
        params[k] = Parameter(k, e[k], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    p = Profile(name, "standard", params)
    _check(p)
    return p


def _profile(profile) -> Profile:
    p = cable_assemblies_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "tables" not in p.parameters or "connector_lanes" not in p.parameters:
        raise ProfileConflict("give a cable assemblies profile (linkelf.profiles.cable_assemblies) or its name")
    return p


def _document(p: Profile) -> str:
    return str(p.value("document"))


def printed_tables(profile) -> dict[str, PrintedTable]:
    """Every table of a profile, by key (``"162-22"``), as printed.

    Examples
    --------
    >>> sorted(printed_tables("P802.3dj-D3.3-179-CR"))
    ['179-25', '179C-1', '179D-1', '179D-2', '179D-3', '179D-4', '179D-5']
    """
    p = _profile(profile)
    out = {}
    for key, t in p.value("tables").items():
        out[key] = PrintedTable(key, f"Table {key}", t["title"], t["subclause"], t["page"], t["file"], t["file_page"], t["role"],
                                t.get("pmd", ""), tuple(t["columns"]), tuple(tuple(r) for r in t["rows"]),
                                tuple(dict(r) for r in t.get("readings", ())), tuple(tuple(g) for g in t.get("groups", ())))
    return out


def printed_table(profile, key: str) -> PrintedTable:
    """One table of a profile, as printed: ``key`` as ``"162-22"`` or ``"Table 162-22"``.

    Raises
    ------
    KeyError
        A table the profile does not hold.

    Examples
    --------
    >>> t = printed_table("802.3ck-2022-162-CR", "Table 162-22")
    >>> t.page, t.file_page, len(t.rows), len(t.columns), t.rows[2]
    (181, 41, 4, 6, ('QSFP112', '4', '3', '3', '3', '7'))
    >>> printed_table("802.3ck-2022-162-CR", "162D-3").cell(4, 3)
    'SFP-DD112'
    """
    tables = printed_tables(profile)
    k = key.removeprefix("Table ").strip()
    if k not in tables:
        raise KeyError(f"no table {key!r} in {_profile(profile).name}; it holds {sorted(tables)}")
    return tables[k]


def _of_role(tables, role):
    return [t for t in tables.values() if t.role == role]


def _counts(cell: str) -> tuple:
    """A cell of Table 162C-1 or 179C-1: the numbers of PMDs it lists, none for a dash."""
    s = cell.strip()
    if s == DASH:
        return ()
    return tuple(int(x) for x in s.split(","))


def pmd_lanes(profile, pmd: str) -> int:
    """The lanes of a PMD (162.2, 179.3).

    Examples
    --------
    >>> pmd_lanes("P802.3dj-D3.3-179-CR", "1.6TBASE-CR8")
    8
    """
    p = _profile(profile)
    lanes = p.value("pmd_lanes")
    if pmd not in lanes:
        raise ValueError(f"{p.name} has no PMD {pmd!r}; its PMDs are {list(lanes)}")
    return int(lanes[pmd])


def connectors(profile) -> dict[str, Connector]:
    """Every MDI connector type of a clause, by name, in Table 162C-1's or 179C-1's order.

    Examples
    --------
    >>> c = connectors("802.3ck-2022-162-CR")
    >>> list(c), c["QSFP112"].lanes, c["QSFP112"].pmds["200GBASE-CR2"], c["SFP112"].pmds
    (['SFP112', 'SFP-DD112', 'DSFP', 'QSFP112', 'QSFP-DD800', 'OSFP'], 4, (1, 2), {'100GBASE-CR1': (1,)})
    """
    p = _profile(profile)
    (t,) = _of_role(printed_tables(p), "pmds_per_connector")
    lanes = p.value("connector_lanes")
    pmds = t.columns[1:-1]
    out = {}
    for i, row in enumerate(t.rows, start=1):
        name = t.cell(i, 1)
        out[name] = Connector(name, int(lanes[name]), t.cell(i, len(t.columns)),
                              {pmd: _counts(t.cell(i, j)) for j, pmd in enumerate(pmds, start=2) if _counts(t.cell(i, j))},
                              f"{_document(p)} {t.source}; lanes: {p.parameters['connector_lanes'].source}")
    return out


def mdi_connectors(profile, pmd: str) -> tuple[str, ...]:
    """A PMD's MDI connectors, as 162.12 or 179.12 names them.

    Examples
    --------
    >>> mdi_connectors("802.3ck-2022-162-CR", "400GBASE-CR4")
    ('QSFP112', 'QSFP-DD800', 'OSFP')
    """
    p = _profile(profile)
    mdi = p.value("mdi_connectors")
    if pmd not in mdi:
        raise ValueError(f"{p.name} has no PMD {pmd!r}; its PMDs are {list(mdi)}")
    return tuple(mdi[pmd])


def _types_of(p: Profile) -> list[CableAssemblyType]:
    out = []
    for t in _of_role(printed_tables(p), "cable_types"):
        for i in range(1, len(t.rows) + 1):
            out.append(CableAssemblyType(p.name, t.pmd, t.cell(i, 1), int(t.cell(i, 2)), t.cell(i, 3), int(t.cell(i, 4)), int(t.cell(i, 5)),
                                         t.name, i, f"{_document(p)} {t.source}, row {i}"))
    return out


def cable_assembly_types(profile, pmd: str | None = None) -> tuple[CableAssemblyType, ...]:
    """The cable assembly types the clause's tables list, of one PMD or of every one, in the tables' order.

    Examples
    --------
    >>> [x.label for x in cable_assembly_types("802.3ck-2022-162-CR", "400GBASE-CR4")][:3]
    ['400GBASE-CR4: QSFP112 to QSFP112', '400GBASE-CR4: QSFP-DD800 to 2 x QSFP112', '400GBASE-CR4: OSFP to 2 x QSFP112']
    >>> len(cable_assembly_types("802.3ck-2022-162-CR")), len(cable_assembly_types("P802.3dj-D3.3-179-CR"))
    (30, 17)
    """
    p = _profile(profile)
    if pmd is not None:
        pmd_lanes(p, pmd)
    return tuple(x for x in _types_of(p) if pmd is None or x.pmd == pmd)


def _end(end, what: str) -> tuple[str, int]:
    if isinstance(end, str):
        return end, 1
    try:
        name, plugs = end
    except (TypeError, ValueError):
        raise ValueError(f"{what} is a connector name or (connector, plugs), not {end!r}") from None
    if not isinstance(plugs, (int,)) or isinstance(plugs, bool) or plugs < 1:
        raise ValueError(f"{what}: the number of plugs is a whole number of at least 1, not {plugs!r}")
    return str(name), int(plugs)


def _validate_type(p: Profile, pmd: str, one: tuple, other: tuple) -> int:
    """The supportable PMDs of a combination of the PMD's connectors, or a refusal (the module's notes)."""
    conns = connectors(p)
    lanes = pmd_lanes(p, pmd)
    for name, _ in (one, other):
        if name not in conns:
            raise ValueError(f"{p.name}: no connector {name!r}; the clause's are {list(conns)}")
        if name not in mdi_connectors(p, pmd):
            raise ValueError(f"{name} is not an MDI connector of {pmd} ({p.parameters['mdi_connectors'].source}): its connectors are "
                             f"{list(mdi_connectors(p, pmd))}")
    if one[1] > 1 and other[1] > 1:
        raise ValueError(f"{p.name}: a cable assembly type has one plug at one end (every row of the clause's tables); "
                         f"{one[1]} x {one[0]} to {other[1]} x {other[0]} has several at both ends")
    total = [conns[n].lanes * k for n, k in (one, other)]
    if total[0] != total[1]:
        raise ValueError(f"{pmd}: {one[1]} x {one[0]} carries {total[0]} lanes and {other[1]} x {other[0]} {total[1]}: the two ends of a "
                         f"cable assembly type carry the same lanes (every type of the clause's tables does, and the crosstalk table "
                         f"counts each connector full)")
    for name, _ in (one, other):
        share = conns[name].lanes / lanes
        if share != int(share) or int(share) not in conns[name].pmds.get(pmd, ()):
            raise ValueError(f"{name} supports {list(conns[name].pmds.get(pmd, ()))} of {pmd} ({conns[name].source}), not {share:g}")
    return total[0] // lanes                     # whole: each plug's share is (its lanes over the PMD's are a whole number)


def cable_assembly_type(profile, pmd: str, one_end, other_end) -> CableAssemblyType:
    """A cable assembly type of ``pmd`` from its two ends, in either order: the type of the PMD's table, or another combination the
    text allows (162D.1.1, 179D.1.1).

    Parameters
    ----------
    profile : Profile or str
        A cable assemblies profile.
    pmd : str
        ``"100GBASE-CR1"`` and so on.
    one_end, other_end : str or (str, int)
        Each end's connector, and its number of plugs (default 1).

    Returns
    -------
    CableAssemblyType
        The table's type (its ends as the table orders them) when the PMD's table lists the combination; else, when each end's
        connector is an MDI of the PMD, one end has one plug, both carry the same lanes and each plug's share of the PMD is one of
        Table 162C-1's (179C-1's) numbers, the combination with ``row`` 0 and no table.

    Raises
    ------
    ValueError
        An unknown PMD or connector; a connector that is not an MDI of the PMD (a type of another PMD's table); plugs at both ends;
        ends that carry different lanes; a share the connector does not support.

    Examples
    --------
    >>> t = cable_assembly_type("802.3ck-2022-162-CR", "100GBASE-CR1", ("SFP112", 4), "QSFP112")
    >>> t.label, t.table, t.row, t.supportable_pmds, t.breakout
    ('100GBASE-CR1: QSFP112 to 4 x SFP112', 'Table 162D-2', 4, 4, True)
    >>> u = cable_assembly_type("802.3ck-2022-162-CR", "100GBASE-CR1", "QSFP-DD800", "OSFP")     # not in Table 162D-2
    >>> u.listed, u.supportable_pmds
    (False, 8)
    """
    p = _profile(profile)
    pmd_lanes(p, pmd)
    one, other = _end(one_end, "one_end"), _end(other_end, "other_end")
    for t in cable_assembly_types(p, pmd):
        ends = ((t.one_end, t.one_end_plugs), (t.other_end, t.other_end_plugs))
        if ends in ((one, other), (other, one)):
            return t
    if one[1] > 1 and other[1] == 1:
        one, other = other, one
    supportable = _validate_type(p, pmd, one, other)
    src = (f"{p.parameters['other_combinations'].source}; not listed: its connectors are MDIs of {pmd} "
           f"({p.parameters['mdi_connectors'].source}) and its ends carry the same lanes")
    return CableAssemblyType(p.name, pmd, one[0], one[1], other[0], other[1], supportable, "", 0, src)


def _group(t: PrintedTable, connector: str) -> int:
    for i, g in enumerate(t.groups):
        if connector in g:
            return i
    raise ValueError(f"{t.name} has no row for {connector!r}: its rows are {[' or '.join(g) for g in t.groups]}")


def crosstalk_paths(profile, victim: str, other: str) -> CrosstalkPaths:
    """The NEXT and FEXT counts of Table 162-22 or 179-25: NEXT by the connector at the victim's end, FEXT by it and the connector at
    the other end, read once whatever the number of plugs there (the module's notes).

    Examples
    --------
    >>> x = crosstalk_paths("802.3ck-2022-162-CR", "QSFP112", "SFP112")
    >>> x.next, x.fext, x.row, x.column
    (4, 3, 'QSFP112', 'FEXT (other end): SFP112')
    >>> y = crosstalk_paths("802.3ck-2022-162-CR", "SFP112", "QSFP112")
    >>> y.next, y.fext
    (1, 3)
    """
    p = _profile(profile)
    (t,) = _of_role(printed_tables(p), "crosstalk_paths")
    i, j = _group(t, victim), _group(t, other)
    return CrosstalkPaths(p.name, victim, other, int(t.cell(i + 1, 2)), int(t.cell(i + 1, 3 + j)), t.cell(i + 1, 1), t.columns[2 + j],
                          t.name, f"{_document(p)} {t.source}; {p.parameters['crosstalk_rule'].source}")


def crosstalk_origin(profile, cable_type: CableAssemblyType, victim: str) -> tuple[tuple, tuple]:
    """Where the crosstalk paths of a victim at the ``victim`` end of ``cable_type`` come from, plug by plug: ``(next, fext)``, each a
    tuple of :class:`PlugShare`, from the connectors' lanes (162C.2, 179C.2).

    NEXT: the transmitters of the victim's own plug, its own included (162.11.7.1.2, 179.11.4.2.2). FEXT: those of every plug at the
    other end sharing the cable with the victim, less the victim's own signal: for a victim at the end with one plug, its own lane's
    plug at the other end gives that plug's lanes less one and each other plug there its lanes; for a victim at a plug of a breakout,
    the one plug at the other end gives its lanes less one. For every type of the clause's tables the shares add up to the table's
    counts (:func:`crosstalk_paths`); :func:`~linkelf.system.cable_assemblies.check_crosstalk_paths` refuses a type where they do not.

    Raises
    ------
    ValueError
        A type of another clause, or a connector that is not one of the type's ends.

    Examples
    --------
    >>> t = cable_assembly_type("802.3ck-2022-162-CR", "100GBASE-CR1", "QSFP112", ("SFP112", 4))
    >>> nxt, fxt = crosstalk_origin("802.3ck-2022-162-CR", t, "QSFP112")
    >>> [(s.where, s.plugs, s.per_plug) for s in fxt]
    [("the victim's own plug's lane partners at the other end", 1, 0), ('each other plug at the other end', 3, 1)]
    """
    p = _profile(profile)
    conns = connectors(p)
    if cable_type.profile != p.name:
        raise ValueError(f"{cable_type.label} is a type of {cable_type.profile}, not of {p.name}")
    far, far_plugs = cable_type.end_opposite(victim)
    lanes_v, lanes_o = conns[victim].lanes, conns[far].lanes
    nxt = (PlugShare("the victim's own plug (its own transmitter included)", 1, lanes_v),)
    if far_plugs > 1:
        fxt = (PlugShare("the victim's own plug's lane partners at the other end", 1, lanes_o - 1),
               PlugShare("each other plug at the other end", far_plugs - 1, lanes_o))
    else:
        fxt = (PlugShare("the plug at the other end, less the victim's own signal", 1, lanes_o - 1),)
    return nxt, fxt


def not_covered(profile) -> tuple[dict, ...]:
    """What of the annexes is outside LinkElf's present scope (not covered), each with its subclause and why.

    Examples
    --------
    >>> [x["subclause"] for x in not_covered("802.3ck-2022-162-CR")]
    ['162C.2', '162C.1, 162C.2', '162C.3']
    """
    return tuple(dict(x) for x in _profile(profile).value("not_covered"))


# ------------------------------------------------------------------ the loader's checks

def _check(p: Profile) -> None:
    """The tables against each other (the module's notes); a ProfileConflict names what disagrees."""
    tables = printed_tables(p)
    for t in tables.values():
        if t.role not in TABLE_ROLES:
            raise ProfileConflict(f"{p.name}: {t.name} has no role {t.role!r}")
        if any(len(r) != len(t.columns) for r in t.rows):
            raise ProfileConflict(f"{p.name}: {t.name} has a row of another width than its {len(t.columns)} columns")
        for r in t.readings:
            if t.rows[r["row"] - 1][r["column"] - 1] != r["printed"]:
                raise ProfileConflict(f"{p.name}: {t.name} row {r['row']} column {r['column']} is not printed {r['printed']!r}")
    lanes = p.value("connector_lanes")
    if any(not isinstance(v, int) or isinstance(v, bool) or v < 1 for v in [*lanes.values(), *p.value("pmd_lanes").values()]):
        raise ProfileConflict(f"{p.name}: a connector's and a PMD's lanes are a whole number of at least 1")
    pmds = tuple(p.value("interfaces"))
    if tuple(p.value("pmd_lanes")) != pmds or tuple(p.value("mdi_connectors")) != pmds:
        raise ProfileConflict(f"{p.name}: the PMDs' lanes and MDI connectors name the profile's interfaces {pmds}")
    (per,) = _of_role(tables, "pmds_per_connector")
    (rec,) = _of_role(tables, "receptacles_plugs")
    (xt,) = _of_role(tables, "crosstalk_paths")
    names = [per.cell(i, 1) for i in range(1, len(per.rows) + 1)]
    if per.columns[1:-1] != pmds:
        raise ProfileConflict(f"{p.name}: {per.name}'s columns are not the PMDs {pmds}")
    if set(names) != set(lanes) or [rec.cell(i, 1) for i in range(1, len(rec.rows) + 1)] != names:
        raise ProfileConflict(f"{p.name}: {per.name}, {rec.name} and the connectors' lanes name different connectors")
    if sorted(c for g in xt.groups for c in g) != sorted(names) or len(xt.groups) != len(xt.rows):
        raise ProfileConflict(f"{p.name}: {xt.name}'s rows do not hold each connector once")
    for i, g in enumerate(xt.groups, start=1):
        if xt.cell(i, 1) != " or ".join(g) or xt.columns[1 + i] != f"FEXT (other end): {' or '.join(g)}":
            raise ProfileConflict(f"{p.name}: {xt.name}'s row and column {i} are not {' or '.join(g)}")
    conns = connectors(p)
    for pmd in pmds:
        held = [c for c in names if pmd in conns[c].pmds]
        if list(mdi_connectors(p, pmd)) != held:
            raise ProfileConflict(f"{p.name}: {pmd}'s MDI connectors {list(mdi_connectors(p, pmd))} are not those {per.name} lists, {held}")
    by_pmd = {t.pmd for t in _of_role(tables, "cable_types")}
    if by_pmd != set(pmds):
        raise ProfileConflict(f"{p.name}: the cable type tables are of {sorted(by_pmd)}, not of every PMD {pmds}")
    for t in _types_of(p):
        try:
            n = _validate_type(p, t.pmd, (t.one_end, t.one_end_plugs), (t.other_end, t.other_end_plugs))
        except ValueError as e:
            raise ProfileConflict(f"{p.name}: {t.table} row {t.row}: {e}") from None
        if n != t.supportable_pmds or t.one_end_plugs != 1:
            raise ProfileConflict(f"{p.name}: {t.table} row {t.row} supports {t.supportable_pmds} PMDs; its lanes give {n}")
