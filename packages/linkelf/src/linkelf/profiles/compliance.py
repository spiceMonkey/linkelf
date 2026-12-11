"""The requirement lists of the PMDs in LinkElf's present scope: for each PMD clause, every requirement a compliant PMD meets, which builder
judges it and where its limit lives, as data.

One list per PMD (``profiles/data/compliance.json``), named as the catalog names the electrical PMDs
(:mod:`linkelf.profiles.catalog`) and as the TDECQ profiles name the optical ones (:mod:`linkelf.profiles.tdecq`); the transmitter
characterization profile of Annex 120D's C2C interface is listed too, for the transmitter rows LinkElf covers:

=========================== =========== ======================================================= =================
name                        clause      interfaces                                              status
=========================== =========== ======================================================= =================
``802.3-2022-120D-C2C``     120D        200GAUI-4 and 400GAUI-8 C2C (its transmitter rows)      published
``802.3ck-CR``              162         100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4                published
``802.3ck-KR``              163         100GBASE-KR1, 200GBASE-KR2, 400GBASE-KR4                published
``802.3dj-200G-KR``         178         200GBASE-KR1 to 1.6TBASE-KR8 (package classes A, B)     draft
``802.3dj-200G-CR``         179         200GBASE-CR1 to 1.6TBASE-CR8 (host classes HL, HN, HH)  draft
``802.3ck-C2C``             120F        100GAUI-1, 200GAUI-2, 400GAUI-4 C2C (and the draft's    published
                                        800GAUI-8 and 1.6TAUI-16 C2C)
``802.3dj-200G-C2C``        176C        200GAUI-1 to 1.6TAUI-8 C2C (classes A, B)               draft
``802.3dj-200G-C2M``        176D        200GAUI-1 to 1.6TAUI-8 C2M (the host, the module)       draft
``802.3ck-C2M-host``        120G        100GAUI-1, 200GAUI-2, 400GAUI-4 C2M: the host           published
``802.3ck-C2M-module``      120G        100GAUI-1, 200GAUI-2, 400GAUI-4 C2M: the module (output published
                                        modes short, long)
the 20 TDECQ profiles       121 to 183  one column of each transmit table                       published or draft
=========================== =========== ======================================================= =================

A list is reachable from any of its PMD's profile names (:func:`pmd_for`): the catalog name, the transmitter characterization,
electrical limits, COM table, interference and jitter tolerance profiles of an electrical clause, and the TDECQ, cabling and
stressed receiver profiles of an optical one; a class's own profile (``P802.3dj-D3.3-179-CR-HL``) names its class too.

Each row (:class:`Requirement`) carries:

- ``key`` (``"tx.tdecq"``, ``"rx.itol.test1"``, ...), ``title``, ``part`` (transmitter, receiver or channel; the cable assembly is
  the channel of Clauses 162 and 179);
- ``subclause`` (the one the limit's source cites), ``method`` (the measurement's), ``table`` (resolved through the PMD's tables);
- ``builder`` (the function that judges it), ``results`` (the result types the report takes for it), ``item`` (what of the result it
  reads), ``match`` (how :mod:`linkelf.system.compliance` matches a result's checks to it), ``unit``, ``limit`` (where the builder's
  profile states the limit; :func:`requirement_limit` reads it);
- ``requirement``: ``"required"`` or ``"informative"`` (a recommendation, an optional test, an illustrative budget);
- ``standing`` (:data:`STANDINGS`): ``"built"``, ``"to build"`` (nothing judges it yet), ``"text needed"`` (``why`` names
  the text it waits for) or ``"not covered"`` (outside LinkElf's present scope; ``why`` gives the reason); ``draft`` for a PMD of P802.3dj, an
  unapproved draft;
- ``profiles``: the row's own builder profiles by kind, where the text judges it on another clause's (802.3ck-2022 Annex
  162A recommends the CR channel meet Clause 163's channel ERL, 162A.6, and a COM of 3 dB with Table 163-11's parameters, 162A.7):
  :func:`requirement_limit` reads the limit there, and the report gives the results of that profile to that row alone.

The cable assembly lists of Clauses 162 and 179: ``ch.definitions`` is built on
:func:`~linkelf.system.cable_assemblies.check_crosstalk_paths` (the limit kind ``"crosstalk_paths"``, read from
:mod:`linkelf.profiles.cable_assemblies`: Table 162-22 or 179-25 by the cable assembly type), and Clause 162 holds Annex 162A's
recommendations as informative rows: the host's loss (Equation (162A-3)) and the channel's at 26.56 GHz (Table 162A-1), on the
electrical limits profile's further paths, and the channel's ERL and COM on Clause 163's profiles. Annex 179A, Clause 179's
counterpart, is not covered.

Rows of a clause that do not apply to one of its PMDs are left out with their reason (:attr:`ComplianceEntry.not_applicable`). Limits
are not repeated here: they are read from the builder's profile data, so the list and the builder cannot disagree.

The chip-to-chip annexes' lists: their transmit voltage rows are to build, their
common-mode rows not covered. Annex 120F's receiver signaling rate depends on the interface (P802.3dj D3.3's
change to Table 120F-4): its limit is stated per interface.

The chip-to-module annex's list: P802.3dj D3.3 Annex 176D specifies a host and
a module apart, each at its own test points with its own tables, so its PMD has the two as classes (``"host"``, ``"module"``). A row
may hold for some classes only (its ``classes``: the host's interference tolerance test, the module's two; the host's DC common-mode
voltages), and a table role may name a table per class (Table 176D-2 for the host's output, 176D-3 for the module's); a list asked for
with no class holds every row and names each class's table. The channel between the two is not specified (176D.7): its reference
insertion loss budget is informative, and the list has no COM row (176D.7.2's NOTE).

The chip-to-module lists of Annex 120G: the host and the module apart, the
module's output modes as its classes (a module supports both, 120G.3.2.1: it complies when both classes' reports pass); the output
eye height and VEC rows (the limit kind ``"eye"``, read from :mod:`linkelf.profiles.c2m`), the stressed input's calibration as an
informative row beside its test (the limit kind ``"c2m_value"``) and the common-mode rows not covered. The
stressed input test itself is built (:func:`~linkelf.system.stressed_input.run_stressed_input`; the limit kind
``"c2m_value"`` with the name ``"stressed_input_test"``: 120G.1.1's BER at every case and rate), and the rows that waited
for 802.3-2022 Annex 120E and 86A.5.3.2 (:mod:`linkelf.system.port_checks`; the limit kind ``"c2m_value"`` with the names
``"output_transition_time"``, ``"termination_mismatch"`` and ``"voltage_tolerance"``): the output transition time by 120E.3.1.5, the
termination mismatch of the output and input by 86A.5.3.2 (declared), and the input voltage tolerance (no procedure stated: read by
802.3ck-2022 162.9.5.2).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from typing import Mapping

__all__ = ["STANDINGS", "IN_SCOPE", "REQUIREMENT_KINDS", "PARTS", "FAMILIES", "PROFILE_KINDS", "ComplianceEntry", "Requirement",
           "ComplianceList", "RequirementLimit", "compliance_catalog", "compliance_list", "pmd_for", "requirement_limit",
           "builder_profile"]

#: a row's standing
STANDINGS = ("built", "to build", "text needed", "not covered")
#: the standings of rows in LinkElf's present scope: a required one decides a PMD's verdict
IN_SCOPE = ("built", "to build")
#: whether a row is a requirement of the clause or informative
REQUIREMENT_KINDS = ("required", "informative")
#: which part of the link a row is a requirement of
PARTS = ("transmitter", "receiver", "channel")
#: the two families of PMDs
FAMILIES = ("electrical", "optical")
#: the kinds of builder profiles a PMD names
PROFILE_KINDS = ("catalog", "tx_characterization", "electrical_limits", "com_table", "rx_interference", "rx_jitter_amplitude", "tdecq",
                 "optical_cabling", "stressed_rx", "c2m", "cable_assemblies")


def _freeze(v):
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "compliance.json").read_text(encoding="utf-8")
    return json.loads(text)


@dataclass(frozen=True)
class ComplianceEntry:
    """One PMD of the catalog.

    Attributes
    ----------
    name, title, clause : str
    family : str
        ``"electrical"`` or ``"optical"``.
    document : str
    status : str
        ``"published"`` or ``"draft"``.
    interfaces : tuple of str
    profiles : mapping of str to str or mapping
        Each builder profile's name by kind (:data:`PROFILE_KINDS`); a mapping by class where it depends on one.
    classes : tuple of str
        The PMD's classes (package classes of Clause 178, host classes of Clause 179); empty for none.
    class_kind : str
    tables : mapping of str to str or mapping
        The clause's tables by role, as the PMD reads them; a mapping by class where each class reads its own (Annex 176D's host
        and module tables).
    not_applicable : mapping of str to str
        Rows of the clause left out of this PMD's list, with the reason.
    override : mapping
        Per row: fields of the clause's row this PMD changes (``requirement``, ``note``).
    notes : tuple of str
    """

    name: str
    title: str
    clause: str
    family: str
    document: str
    status: str
    interfaces: tuple
    profiles: Mapping
    classes: tuple = ()
    class_kind: str = ""
    tables: Mapping = field(default_factory=dict)
    not_applicable: Mapping = field(default_factory=dict)
    override: Mapping = field(default_factory=dict)
    notes: tuple = ()

    @property
    def draft(self) -> bool:
        return self.status == "draft"

    def profile(self, kind: str, cls: str | None = None) -> str | None:
        """The name of the PMD's profile of ``kind`` (for ``cls`` where it depends on a class; None where it has none, or the class is
        not given)."""
        p = self.profiles.get(kind)
        if isinstance(p, Mapping):
            return None if cls is None else p.get(cls)
        return p


@dataclass(frozen=True)
class Requirement:
    """One row of a PMD's requirement list (the module's notes)."""

    key: str
    title: str
    part: str
    subclause: str
    method: str
    table: str
    builder: str | None
    results: tuple
    item: str
    match: Mapping
    unit: str
    limit: Mapping | None
    requirement: str
    standing: str
    why: str
    draft: bool
    note: str = ""
    profiles: Mapping = field(default_factory=dict)    #: the row's own builder profiles by kind, where it reads another clause's

    @property
    def informative(self) -> bool:
        return self.requirement == "informative"

    @property
    def in_scope(self) -> bool:
        """In LinkElf's present scope: built, or to build."""
        return self.standing in IN_SCOPE


@dataclass(frozen=True)
class ComplianceList:
    """A PMD's requirement list: its :class:`ComplianceEntry`, the class it is for (None: not given), and its rows in the clause's
    order."""

    entry: ComplianceEntry
    cls: str | None
    rows: tuple

    @property
    def name(self) -> str:
        return self.entry.name

    @property
    def keys(self) -> tuple:
        return tuple(r.key for r in self.rows)

    def row(self, key: str) -> Requirement:
        """The row ``key`` (KeyError listing the keys)."""
        for r in self.rows:
            if r.key == key:
                return r
        raise KeyError(f"{self.name} has no row {key!r}; its rows are {list(self.keys)}")

    def profile(self, kind: str) -> str | None:
        """The PMD's profile of ``kind`` for the list's class (:meth:`ComplianceEntry.profile`)."""
        return self.entry.profile(kind, self.cls)

    def counts(self) -> dict:
        """The number of rows by standing, and of informative rows."""
        out = {s: sum(1 for r in self.rows if r.standing == s) for s in STANDINGS}
        out["informative"] = sum(1 for r in self.rows if r.informative)
        out["rows"] = len(self.rows)
        return out


def _validate(d: dict) -> None:
    reqs, clauses = d["requirements"], d["clauses"]
    for k, r in reqs.items():
        if r["part"] not in PARTS:
            raise ValueError(f"requirement {k}: part {r['part']!r} is not one of {PARTS}")
        if r.get("requirement", "required") not in REQUIREMENT_KINDS:
            raise ValueError(f"requirement {k}: {r.get('requirement')!r} is not one of {REQUIREMENT_KINDS}")
    for c, cl in clauses.items():
        if cl["family"] not in FAMILIES:
            raise ValueError(f"clause {c}: family {cl['family']!r}")
        seen = set()
        for row in cl["rows"]:
            k = row["key"]
            if k not in reqs:
                raise ValueError(f"clause {c}: no requirement {k!r}")
            if k in seen:
                raise ValueError(f"clause {c}: row {k} twice")
            seen.add(k)
            standing = row.get("standing", "built")
            if standing not in STANDINGS:
                raise ValueError(f"clause {c}, row {k}: standing {standing!r} is not one of {STANDINGS}")
            if standing == "built" and not reqs[k]["builder"]:
                raise ValueError(f"clause {c}, row {k}: built, but the requirement names no builder")
            if standing != "built" and not row.get("why"):
                raise ValueError(f"clause {c}, row {k}: {standing} says why")
            if row.get("table") and row["table"] not in cl["tables"]:
                raise ValueError(f"clause {c}, row {k}: no table role {row['table']!r}")
            if "classes" in row and (not isinstance(row["classes"], list) or not row["classes"]):
                raise ValueError(f"clause {c}, row {k}: classes is a list of the classes the row holds for")
            refs = row.get("match", {}).get("references")
            if isinstance(refs, dict) and not all(isinstance(v, list) and v for v in refs.values()):
                raise ValueError(f"clause {c}, row {k}: references by class is a list of boards per class")
            stray = [kind for kind in row.get("profiles", {}) if kind not in PROFILE_KINDS]
            if stray:
                raise ValueError(f"clause {c}, row {k}: its own profiles name unknown kinds {stray}")
    names = set()
    for e in d["pmds"]:
        if e["name"] in names:
            raise ValueError(f"PMD {e['name']} twice")
        names.add(e["name"])
        if e["clause"] not in clauses:
            raise ValueError(f"PMD {e['name']}: no clause {e['clause']!r}")
        keys = {r["key"] for r in clauses[e["clause"]]["rows"]}
        for k in list(e.get("not_applicable", {})) + list(e.get("override", {})):
            if k not in keys:
                raise ValueError(f"PMD {e['name']}: {k!r} is not a row of clause {e['clause']}")
        for r in clauses[e["clause"]]["rows"]:
            stray = [x for x in r.get("classes", ()) if x not in e.get("classes", ())]
            if stray:
                raise ValueError(f"PMD {e['name']}: row {r['key']} holds for classes {stray} it does not have")
            refs = r.get("match", {}).get("references")
            if isinstance(refs, dict) and set(refs) != set(e.get("classes", ())):
                raise ValueError(f"PMD {e['name']}: row {r['key']} names references for the classes {sorted(refs)}, not its classes "
                                 f"{e.get('classes', [])}")
        for role, tab in e.get("tables", {}).items():
            if isinstance(tab, dict) and set(tab) != set(e.get("classes", ())):
                raise ValueError(f"PMD {e['name']}: table {role!r} names the classes {sorted(tab)}, not its classes "
                                 f"{e.get('classes', [])}")
        for kind in e["profiles"]:
            if kind not in PROFILE_KINDS:
                raise ValueError(f"PMD {e['name']}: unknown profile kind {kind!r}")


@lru_cache(maxsize=1)
def _catalog() -> tuple[dict, dict]:
    d = _data()
    _validate(d)
    out, aliases = {}, {}
    for e in d["pmds"]:
        cl = d["clauses"][e["clause"]]
        entry = ComplianceEntry(e["name"], e["title"], e["clause"], cl["family"], cl["document"], cl["status"], tuple(e["interfaces"]),
                                _freeze(e["profiles"]), tuple(e.get("classes", ())), e.get("class_kind", ""),
                                {**cl["tables"], **e.get("tables", {})}, dict(e.get("not_applicable", {})), _freeze(e.get("override", {})),
                                tuple(e.get("notes", ())))
        out[entry.name] = entry
        names = [(entry.name, None)]
        for kind, p in entry.profiles.items():
            names += [(n, c) for c, n in p.items()] if isinstance(p, Mapping) else [(p, None)]
        for n, c in names:
            if aliases.get(n, (entry.name, c)) != (entry.name, c):
                raise ValueError(f"the profile name {n!r} names two PMDs: {aliases[n][0]} and {entry.name}")
            aliases[n] = (entry.name, c)
    return out, aliases


def compliance_catalog() -> dict[str, ComplianceEntry]:
    """Every PMD with a requirement list, by name.

    Examples
    --------
    >>> c = compliance_catalog()
    >>> len(c), c["802.3ck-CR"].clause, c["P802.3dj-D3.3-180-DR1"].status, c["802.3dj-200G-CR"].classes, c["802.3ck-C2C"].clause
    (30, '162', 'draft', ('HL', 'HN', 'HH'), '120F')
    >>> c["802.3dj-200G-C2M"].classes
    ('host', 'module')
    """
    return dict(_catalog()[0])


def pmd_for(name: str) -> tuple[str, str | None]:
    """``(pmd, cls)``: the PMD a profile name belongs to, and the class it names (None for none).

    Examples
    --------
    >>> pmd_for("802.3ck-2022-163-KR"), pmd_for("P802.3dj-D3.3-179-CR-HN"), pmd_for("P802.3dj-D3.3-180-DR1")
    (('802.3ck-KR', None), ('802.3dj-200G-CR', 'HN'), ('P802.3dj-D3.3-180-DR1', None))
    """
    aliases = _catalog()[1]
    if name not in aliases:
        raise KeyError(f"no PMD has a profile named {name!r}; the PMDs are {sorted(_catalog()[0])}")
    return aliases[name]


def compliance_list(name: str, *, cls: str | None = None) -> ComplianceList:
    """The requirement list of a PMD, by its name or any of its profiles' names (:func:`pmd_for`).

    Parameters
    ----------
    name : str
    cls : str, optional
        The class (Clause 178: ``"A"`` or ``"B"``; Clause 179: ``"HL"``, ``"HN"`` or ``"HH"``; Annex 176D: ``"host"`` or ``"module"``);
        a class's own profile name gives it. Given, the list holds the rows of that class (a row's ``classes``) and its tables.

    Raises
    ------
    KeyError
        No PMD of that name.
    ValueError
        A class the PMD does not have, or two classes named.

    Examples
    --------
    >>> lst = compliance_list("802.3ck-2022-162-CR")
    >>> lst.name, lst.row("tx.vf.min").table, lst.row("rx.itol.test1").part, lst.row("tx.fixture").standing
    ('802.3ck-CR', 'Table 162-11', 'receiver', 'built')
    >>> lst.row("rx.itol.test1").subclause, lst.row("ch.com").requirement
    ('162.9.5.3', 'required')
    >>> compliance_list("802.3-2022-140-100GBASE-DR").row("rx.sensitivity").requirement
    'informative'
    >>> m = compliance_list("P802.3dj-D3.3-176D-C2M-module")
    >>> m.cls, m.row("tx.vf.min").table, "rx.itol.testH" in m.keys, "rx.itol.host" in m.keys
    ('module', 'Table 176D-3', True, False)
    """
    pmd, named = pmd_for(name)
    if cls is not None and named is not None and cls != named:
        raise ValueError(f"{name} is class {named}'s profile, not class {cls}'s")
    cls = cls if cls is not None else named
    d = _data()
    entry = _catalog()[0][pmd]
    if cls is not None and cls not in entry.classes:
        raise ValueError(f"{pmd} has no class {cls!r}; its classes are {list(entry.classes) or 'none'}")
    reqs, cl = d["requirements"], d["clauses"][entry.clause]
    rows = []
    for row in cl["rows"]:
        k = row["key"]
        if k in entry.not_applicable:
            continue
        if cls is not None and row.get("classes") and cls not in row["classes"]:
            continue                                   # a row of another class (Annex 176D: the host's or the module's alone)
        r = {**reqs[k], **row, **dict(entry.override.get(k, {}))}
        rows.append(Requirement(
            key=k, title=r["title"], part=r["part"], subclause=r["subclause"], method=r.get("method", ""),
            table=_table(entry, row.get("table", ""), cls),
            builder=r["builder"] if r.get("standing", "built") == "built" else None, results=tuple(r["results"]), item=r["item"],
            match=_freeze(_match(entry, r["match"], cls)), unit=r["unit"], limit=_freeze(r["limit"]) if r["limit"] else None,
            requirement=r.get("requirement", "required"), standing=r.get("standing", "built"), why=r.get("why", ""), draft=entry.draft,
            note=r.get("note", ""), profiles=_freeze(r.get("profiles", {}))))
    return ComplianceList(entry, cls, tuple(rows))


def _match(entry: ComplianceEntry, match: Mapping, cls: str | None) -> dict:
    """A row's match for the PMD: a ``references`` list given per class (Annex 176D's compliance boards: the host's row reports the
    HCB's reference, the module's the MCB's, 176D.6.2) resolved to the class's; with no class given, every class's in turn."""
    out = dict(match)
    refs = out.get("references")
    if isinstance(refs, Mapping):
        if cls is not None:
            out["references"] = list(refs[cls])
        else:
            out["references"] = list(dict.fromkeys(b for c in entry.classes for b in refs[c]))
    return out


def _table(entry: ComplianceEntry, role: str, cls: str | None) -> str:
    """The table a role names for the PMD: one for every class, or the class's own; with no class given, each class's."""
    if not role:
        return ""
    tab = entry.tables.get(role, "")
    if not isinstance(tab, Mapping):
        return tab
    if cls is not None:
        return tab.get(cls, "")
    return "; ".join(f"{v} ({c})" for c, v in tab.items())


# ------------------------------------------------------------------ limits, read from the builders' profiles

@dataclass(frozen=True)
class RequirementLimit:
    """A row's limit as its builder's profile states it: ``text`` (the bound in words), ``value`` (a number where the row has one;
    None for a table, a mask or an error criterion), ``unit`` and ``source`` (the profile's source)."""

    text: str
    value: float | None
    unit: str
    source: str


def _rows_of(rows, quantity, bound, setting=None, *, match_setting=False):
    out = []
    for r in rows:
        r = dict(r)
        if r["quantity"] != quantity or (bound is not None and r["bound"] != bound):
            continue
        if match_setting and r.get("setting") != setting:
            continue
        out.append(r)
    return out


def _from_rows(found, unit, what) -> RequirementLimit:
    if not found:
        raise LookupError(f"the profile has no row for {what}")
    parts = []
    for r in found:
        v = r["value"]
        s = f"{r['bound']} {v}" if not isinstance(v, (list, tuple)) else f"{r['bound']} {list(v)}"
        if r.get("plus"):
            s += f" + {r['plus']}"
        if r.get("when"):
            q, lo, hi = r["when"]
            s += f" when {q} in ({'-inf' if lo is None else lo}, {'inf' if hi is None else hi}]"
        parts.append(s)
    value = float(found[0]["value"]) if len(found) == 1 and isinstance(found[0]["value"], (int, float)) else None
    return RequirementLimit("; ".join(parts), value, found[0].get("unit", unit), "; ".join(dict.fromkeys(r["source"] for r in found)))


def _parameter_limit(p, name: str) -> RequirementLimit:
    prm = p.parameters[name]
    v = prm.value
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return RequirementLimit(f"{name} = {v:g} {prm.unit}".strip(), float(v), prm.unit, prm.source)
    text = f"{name}: {dict(v).get('form', 'a table')}" if isinstance(v, Mapping) else (f"{name}: a table" if isinstance(v, tuple) else name)
    return RequirementLimit(text, None, prm.unit, prm.source)


#: the kind of builder profile a row's limit is read from, by the limit's kind: the profile the row's test runs on
_LIMIT_PROFILE_KINDS = {
    "tx_limits": "tx_characterization", "tx_receiver_limits": "tx_characterization", "tx_value": "tx_characterization",
    "rate": "electrical_limits", "erl": "electrical_limits", "insertion_loss": "electrical_limits", "com_threshold": "com_table",
    "itol": "rx_interference", "jtol": "rx_jitter_amplitude", "amplitude": "rx_jitter_amplitude", "tdecq_limits": "tdecq",
    "tdecq_transmitter_limits": "tdecq", "tdecq_value": "tdecq", "stressed_rx_value": "stressed_rx", "cabling": "optical_cabling",
    "budget": "optical_cabling", "fixture": "electrical_limits", "tx_voltage": "tx_characterization",
    "tx_common_mode": "tx_characterization", "eye": "c2m", "c2m_value": "c2m", "crosstalk_paths": "cable_assemblies"}


def builder_profile(lst: ComplianceList, key: str) -> tuple[str, str | None] | None:
    """``(kind, name)``: the kind and the name of the builder profile row ``key``'s test runs on, the profile its limit is read from
    (a row judged on another clause's profile names its own); None for a row with no limit. ``name`` is None where the PMD
    has no profile of that kind, or one per class and the list is for none.

    Examples
    --------
    >>> builder_profile(compliance_list("P802.3dj-D3.3-180-DR1"), "tx.tdecq")
    ('tdecq', 'P802.3dj-D3.3-180-DR1')
    >>> builder_profile(compliance_list("802.3ck-CR"), "ch.channel.com")
    ('com_table', '802.3ck-2022-163')
    """
    row = lst.row(key)
    if row.limit is None:
        return None
    need = _LIMIT_PROFILE_KINDS[row.limit["kind"]]
    return need, row.profiles.get(need) or lst.profile(need)


def requirement_limit(lst: ComplianceList, key: str) -> RequirementLimit | None:
    """The limit of row ``key`` as the builder's profile states it; None for a row with no limit (text needed, not covered, or a row
    the list holds no limit for).

    Raises
    ------
    LookupError
        The builder's profile has no such limit (the list and the profile disagree), or the limit depends on a class the list is not
        for.

    Examples
    --------
    >>> lst = compliance_list("P802.3dj-D3.3-180-DR1")
    >>> lim = requirement_limit(lst, "tx.tdecq")
    >>> lim.value, lim.unit, lim.source
    (3.4, 'dB', 'IEEE P802.3dj D3.3 180.7.1, Table 180-7')
    >>> requirement_limit(compliance_list("802.3ck-CR"), "ch.com").text
    'COM >= 3.0 dB'
    """
    row = lst.row(key)
    spec = row.limit
    if spec is None or row.standing in ("text needed", "not covered"):
        return None
    kind = spec["kind"]
    need, name = builder_profile(lst, key)                 # a row judged on another clause's profile names its own
    if name is None:
        if isinstance(lst.entry.profiles.get(need), Mapping):
            raise LookupError(f"{lst.name}, {key}: the limit depends on the class ({lst.entry.class_kind}): give cls")
        return None
    if kind == "crosstalk_paths":
        from linkelf.profiles.cable_assemblies import cable_assemblies_profile, printed_tables

        p = cable_assemblies_profile(name)
        (t,) = [x for x in printed_tables(p).values() if x.role == "crosstalk_paths"]
        return RequirementLimit(f"the NEXT and FEXT paths of {t.name} by the cable assembly type, at least", None, "",
                                f"{p.value('document')} {t.source}; {p.parameters['crosstalk_rule'].source}")
    if kind == "eye":
        from linkelf.profiles.c2m import c2m_profile, eye_limits

        lim = eye_limits(name).get(spec["test_point"])
        if lim is None:
            raise LookupError(f"{name} states no eye limit at {spec['test_point']}")
        if spec["quantity"] == "eye_height_v":
            return RequirementLimit(f"eye height at least {lim.eye_height_min_v * 1e3:g} mV at {lim.test_point}", lim.eye_height_min_v, "V",
                                    lim.source)
        return RequirementLimit(f"VEC at most {lim.vec_max_db:g} dB at {lim.test_point}", lim.vec_max_db, "dB", lim.source)
    if kind == "c2m_value":
        from linkelf.profiles.c2m import stressed_input_spec

        if spec.get("name") in ("output_transition_time", "termination_mismatch", "voltage_tolerance"):
            from linkelf.profiles.c2m import MODES, c2m_profile, output_transition_time, termination_mismatch_spec, voltage_tolerance_spec

            cp = c2m_profile(name)
            if spec["name"] == "termination_mismatch":
                t = termination_mismatch_spec(name)
                return RequirementLimit(f"at most {t.max_pct:g} % (Equation (86A-10))", t.max_pct, "%", t.source)
            by_mode = cp.value("side") == "host"
            if spec["name"] == "output_transition_time":
                lims = [output_transition_time(name, m) for m in (MODES if by_mode else (None,))]
                what = (", ".join(f"{x.min_s * 1e12:g} ps with {x.mode} mode requested" for x in lims) if by_mode
                        else f"{lims[0].min_s * 1e12:g} ps")
                return RequirementLimit(f"at least {what} (20 % to 80 %, 120E.3.1.5 through {lims[0].observation_bw_hz / 1e9:g} GHz)",
                                        None if by_mode else lims[0].min_s, "s", lims[0].source)
            vts = [voltage_tolerance_spec(name, m) for m in (MODES if by_mode else (None,))]
            what = (", ".join(f"{x.pp_v * 1e3:g} mV in {x.mode} mode" for x in vts) if by_mode else f"{vts[0].pp_v * 1e3:g} mV")
            return RequirementLimit(f"BER less than {vts[0].ber_max:g} with a signal of {what} peak to peak at {vts[0].test_point}, proven at "
                                    f"{vts[0].confidence:g}", None if by_mode else vts[0].pp_v, "V", vts[0].limit_source)
        if spec.get("name") == "stressed_input_test":
            from linkelf.profiles.c2m import c2m_profile
            from linkelf.profiles.jtol import standard_jtol_mask

            cp = c2m_profile(name)
            tt = cp.value("stressed_input_test")
            cases = standard_jtol_mask(stressed_input_spec(name).jtol_cases).labels
            return RequirementLimit(f"BER less than {cp.value('ber_max'):g} at every case ({', '.join(cases)}) and rate, proven at "
                                    f"{tt['confidence']:g}", float(cp.value("ber_max")), "", cp.parameters["stressed_input_test"].source)
        s = stressed_input_spec(name)
        return RequirementLimit(f"the test signal: eye height {s.eye_height_target_v * 1e3:g} mV, VEC from {s.vec_min_db:g} dB to "
                                f"{s.vec_max_db:g} dB at {s.calibrated_at}", None, "", s.source)
    if kind in ("tx_voltage", "tx_common_mode"):
        from linkelf.profiles.tx_characterization import tx_characterization_profile

        p = tx_characterization_profile(name)
        if "tx_voltage" not in p.parameters or p.value("tx_voltage") is None:
            raise LookupError(f"{name} states no transmit voltages (tx_voltage)")
        v = p.value("tx_voltage")
        s = v["sources"]
        if kind == "tx_voltage":
            how = (f"at P = {v['probability']:g}" if v["method"] == "probability" else "peak to peak")
            off = ("no disabled maximum" if v["disabled_max_v"] is None else f"disabled at most {v['disabled_max_v']:g} V")
            text = (f"enabled at most {v['enabled_max_v']:g} V at every transmit equalizer setting, {off} "
                    f"({how}, on {v['pattern_reading'] or v['pattern']})")
            return RequirementLimit(text, float(v["enabled_max_v"]), "V", f"{s['enabled']}; {s['disabled']}")
        cm = v["common_mode"]
        rx = spec.get("group") == "rx_dc"               # the receiver's own DC common-mode voltage (Annex 176D's host input)
        lo, hi = (cm.get("rx_dc_min_v"), cm.get("rx_dc_max_v")) if rx else (cm["dc_min_v"], cm["dc_max_v"])
        if lo is None and hi is None:
            raise LookupError(f"{name} states no {'receiver ' if rx else ''}DC common-mode voltage")
        text = f"between {lo:g} V and {hi:g} V (declared)" if lo is not None else f"at most {hi:g} V (declared)"
        return RequirementLimit(text, None if lo is not None else float(hi), "V", s["rx_dc_common_mode" if rx else "dc_common_mode"])
    if kind in ("tx_limits", "tx_receiver_limits", "tx_value"):
        from linkelf.profiles.tx_characterization import tx_characterization_profile

        p = tx_characterization_profile(name)
        if kind == "tx_value":
            return RequirementLimit(spec["name"], None, "", p.parameters[spec["name"]].source)
        rows = p.value("limits" if kind == "tx_limits" else "receiver_limits")
        found = _rows_of(rows, spec["quantity"], spec["bound"], spec.get("setting"), match_setting=True)
        return _from_rows(found, row.unit, f"{spec['quantity']} {spec['bound']} at {spec.get('setting') or 'any setting'} in {name}")
    if kind in ("rate", "erl", "insertion_loss", "fixture"):
        from linkelf.profiles import electrical_limits as L

        if kind == "fixture":
            s = L.fixture_spec(name)
            d = s.deviation
            if s.mated:                                  # mated test fixtures (Annexes 162B and 179B): curves, FOM_ILD, both ends
                loss = "; ".join(f"insertion loss {x.bound}: the clause's curve from {x.segments[0].f_lo_ghz:g} to "
                                 f"{x.segments[-1].f_hi_ghz:g} GHz" for x in s.loss)
                dev = "FOM_ILD" if d.reading == "fom_ild" else "|ILD|"
                refs = [s.reference(b) for b in row.match.get("references", ())]
                erl = f"ERL at least {s.erl.limit_db:g} dB at {' and at '.join(s.erl.test_points)}"
                if s.further_erl:                        # 179B.4.2.1: the ERL twice, each with its T_fx
                    erl += f" with T_fx {s.erl.settings.t_fx_s * 1e9:g} ns" + "".join(
                        f", and at least {x.limit_db:g} dB with T_fx {x.settings.t_fx_s * 1e9:g} ns" for x in s.further_erl)
                text = (f"{loss}; {dev} at most {d.max_db:g} dB from {d.f_min_hz / 1e9:g} to {d.f_max_hz / 1e9:g} GHz; {erl}"
                        + "".join(f"; reported, not judged: the difference from {x.what}, Equation {x.equation}" for x in refs))
                return RequirementLimit(text, None, "", s.source)
            loss = " and ".join(f"{x.bound} {float(x.value_db):g} dB" for x in s.loss)
            f = s.loss[0].f_hz / 1e9
            text = (f"insertion loss {loss} at {f:g} GHz; |ILD| at most {d.max_db:g} dB from {d.f_min_hz / 1e9:g} to {d.f_max_hz / 1e9:g} GHz"
                    f"{'' if d.reading else ' (its reading open)'}; ERL at least {s.erl.limit_db:g} dB at {s.test_point}")
            return RequirementLimit(text, None, "", s.source)
        if kind == "rate":
            ranges = L.signaling_rate_ranges(name, spec["side"])
            source = "; ".join(dict.fromkeys(x.source for x in ranges))
            if len({x.tolerance_ppm for x in ranges}) == 1:
                r = ranges[0]
                return RequirementLimit(f"{r.nominal_hz / 1e9:g} GBd +- {r.tolerance_ppm:g} ppm", float(r.tolerance_ppm), "ppm", source)
            by = {}
            for x in ranges:                                     # a range per interface (Annex 120F's receiver, by the draft)
                by.setdefault((x.nominal_hz, x.tolerance_ppm), []).append(x.interface)
            text = "; ".join(f"{f / 1e9:g} GBd +- {t:g} ppm ({', '.join(i)})" for (f, t), i in by.items())
            return RequirementLimit(text, None, "ppm", source)
        if kind == "erl":
            devices = [x for x in spec["device"] if x in L.erl_devices(name)]
            if not devices:
                raise LookupError(f"{name} has no ERL of {spec['device']}")
            limit_db, points, source = L.erl_limit(name, devices[0])
            return RequirementLimit(f"min {limit_db:g} dB at {', '.join(points)}", float(limit_db), "dB", source)
        lim = next((x for d in L.insertion_loss_devices(name) for x in L.insertion_loss_limits(name, device=d) if x.name == spec["name"]),
                   None)
        if lim is None:
            raise LookupError(f"{name} has no insertion-loss limit {spec['name']!r}")
        v = lim.value_db
        value = float(v) if isinstance(v, (int, float)) else None
        text = f"{lim.bound} {dict(v) if isinstance(v, Mapping) else v} dB" if lim.kind != "curve" else f"{lim.bound}: the clause's curve"
        return RequirementLimit(text, value, "dB", lim.source)
    if kind == "com_threshold":
        from linkelf.profiles.com_tables import com_table

        th = com_table(name).threshold
        return RequirementLimit(f"COM {th.relation} {th.value_db} dB", float(th.value_db), "dB", th.source)
    if kind == "itol":
        from linkelf.profiles.rx_interference import rx_interference_profile, tolerance_cases

        p = rx_interference_profile(name)
        cases = [c for c in tolerance_cases(p) if c.test == spec["test"] and (lst.cls is None or c.cls in (None, lst.cls))]
        if not cases:
            raise LookupError(f"{name} has no {spec['test']}")
        crit = dict(p.value("error_criterion"))
        text = f"{spec['test']}: the error criterion met ({crit['kind']})"
        return RequirementLimit(text, None, "", f"{cases[0].source or p.parameters['tests'].source}; {p.parameters['error_criterion'].source}")
    if kind in ("jtol", "amplitude"):
        from linkelf.profiles.rx_jitter_amplitude import jitter_cases, rx_jitter_amplitude_profile

        p = rx_jitter_amplitude_profile(name)
        if kind == "jtol":
            cases = jitter_cases(p)
            return RequirementLimit(f"every case: {', '.join(c.label for c in cases)}", None, "", p.parameters["jtol_cases"].source)
        k = p.value("amplitude_kind")
        if k is None:
            raise LookupError(f"{name} has no amplitude tolerance")
        if k == "peak_to_peak":
            return RequirementLimit(f"{p.value('amplitude_mv'):g} mV peak to peak", float(p.value("amplitude_mv")) * 1e-3, "V",
                                    p.parameters["amplitude_mv"].source)
        return RequirementLimit(f"v_f of {p.value('amplitude_vf_v'):g} V tolerated", float(p.value("amplitude_vf_v")), "V",
                                p.parameters["amplitude_vf_v"].source)
    if kind in ("tdecq_limits", "tdecq_transmitter_limits", "tdecq_value"):
        from linkelf.profiles.tdecq import tdecq_profile

        p = tdecq_profile(name)
        if kind == "tdecq_value":
            return _parameter_limit(p, spec["name"])
        rows = p.value("limits" if kind == "tdecq_limits" else "transmitter_limits")
        return _from_rows(_rows_of(rows, spec["quantity"], spec["bound"]), row.unit, f"{spec['quantity']} {spec['bound']} in {name}")
    if kind == "stressed_rx_value":
        from linkelf.profiles.stressed_rx import stressed_rx_profile

        return _parameter_limit(stressed_rx_profile(name), spec["name"])
    from linkelf.profiles.optical_cabling import cabling_columns, illustrative_budget

    if kind == "cabling":
        cols = cabling_columns(name)
        return RequirementLimit(f"one of the columns {', '.join(c.label for c in cols)}", None, "", cols[0].source)
    b = illustrative_budget(name)[0]
    return RequirementLimit("illustrative (informative)", None, "dB", b.source)
