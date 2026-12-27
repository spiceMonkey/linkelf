"""A PMD's compliance report: the results of the builders that judge its requirements, gathered row by row into one verdict, with
the rows LinkElf cannot yet judge listed apart.

:func:`compliance_report` takes a PMD (a name of :mod:`linkelf.profiles.compliance`, or any of its profiles' names) and the results
of the builders run for it, matches each result to the rows of the PMD's requirement list, and gives per row the measured value,
the limit, the margin (positive inside the limit), the source and a status:

=============== =======================================================================================================
status          meaning
=============== =======================================================================================================
``pass``        the builder judged the row passing, proven
``fail``        the builder judged it failing, proven
``not proven``  a short run, a search that did not converge, a run away from the clause's conditions, a quantity not measured
                on a closed eye
``not run``     no result for the row, or one that did not measure all of it
``informative`` a recommendation, an optional test or an illustrative budget: shown, never counted
``text needed`` the row waits for a clause whose text LinkElf does not cover yet (its reason names it)
``not covered`` the row is outside LinkElf's present scope: LinkElf does not judge it (its reason says why)
=============== =======================================================================================================

The builder's own outcome is kept beside the status (``outcome``: ``pass``, ``fail``, ``not proven``, ``not run`` or ``reported``,
the last for an informative builder that gives no verdict), so a row not covered or informative still shows what a result found.

**The verdict** (:class:`Verdict`), over the required rows in LinkElf's present scope (standing ``built`` or ``to build``):

- ``"fail"`` when any of them fails, proven;
- ``"pass"`` only when every one passes, proven: a pass *within LinkElf's coverage*, which names the rows that wait for text and those
  not covered;
- otherwise ``"incomplete"`` when one is not run, or ``"not proven"``, naming the rows that keep it from a verdict;
- informative rows, rows that wait for text and rows not covered never change it, either way.

The same rules give a verdict per part (transmitter, receiver, channel).

**Matching.** Each result type has its rows: a TDECQ run's checks by quantity and bound, a transmitter characterization's checks by
quantity, bound and equalizer setting, the equalizer checks by group, an ERL check by device, a signaling rate by side, an interference
tolerance run by its test, a search for the lowest OMA by its test; RIN check by quantity and bound, a declared
reflectance by side (transmitter or receiver), and a test fixture check whole (its insertion loss, its insertion loss deviation by each
reading judged, its ERL; for Clause 162's mated test fixtures, for 162, the differences from the reference
insertion losses of the fixtures the row's ``match`` names, reported items that judge nothing; for Annex 179B's, for
179B, the ERL at each end with each T_fx, every one judged); the transmit
voltages whole (each setting's check and the disabled transmitter's, the run's verdict with its settings reading) and the declared
common-mode voltages by group (the DC voltage, and the AC values, not covered); cable
assembly's crosstalk path check whole (:mod:`linkelf.system.cable_assemblies`: its NEXT and FEXT counts against the table's; a short
count is not proven, never a fail), and a
row that names a profile of another clause as its own takes the results of that profile, and only that row does (802.3ck-2022 Annex
162A's channel ERL by Clause 163's channel ERL, and its COM by Table 163-11). The report copies each value
from the result and recomputes nothing: a row with several checks shows the one with the least margin (a fail first). Two rules read the result itself:

- a result whose provenance says it *makes no compliance claim* (its overrides or warnings: another pattern than the clause's, an
  edited link, a conformance signal that does not conform) gives its rows ``not proven`` in place of a pass or a fail;
- a stressed receiver run away from the table's OMA, and a receiver sensitivity run away from its limit, are ``not proven``: the run
  does not answer the clause's question. A search for the lowest OMA answers it (its ``verdict``, against the limit);
- a transmitter characterization's quantity not measured on a closed eye (its ``not_measured`` with ``closed_eye``: the jitter of a
  capture whose transitions do not cross) leaves its row ``not proven``, never a pass, and the row's note says where the
  clause measures it (the output jitter at one setting that compensates the channel, 162.9.4.7 and 179.9.4.7).

It refuses (ValueError) a result of another PMD or profile, of another class than the report's, a check no row of the PMD's list takes
(name the rows a result is evidence for with :class:`Evidence` to take part of it, as a transmitter characterization at another preset
for its SNDR row), and two results for one row; and (TypeError) a result type it does not know.

**Provenance.** Each result keeps its own (:class:`EvidenceRecord`): its profiles, the engine, its overrides and warnings, the
release of the reference implementation whose registered switches a run had on (such a run is labelled as the
reference implementation's form, not the text's), the code's version and the commit. Results carry no commit of their own: the
report records the commit of the code it was made with (``commit=``, default the checkout's HEAD), and an :class:`Evidence` can give
a result's own.

**The JSON schema** (:meth:`ComplianceReport.to_json`; :meth:`ComplianceReport.from_json` reads it back to an equal report): an
object with ``schema`` (``"linkelf.compliance_report"``), ``version`` (1), ``pmd`` (name, title, clause, family, document, status,
interfaces, class, class_kind, notes), ``made`` (commit, date, linkelf_version), ``verdict`` and ``parts`` (each: verdict, scope,
deciding, failed, not_run, not_proven, waiting_for_text, not_covered, informative, text), ``rows`` (each row's requirement
fields: key, title, part, subclause, method, table, requirement, standing, why, builder, item, unit, note; and what the report
found: status, outcome, measured, limit, limit_text, margin, source, proven, items, evidence, notes; each item: label, quantity, bound, limit, measured, margin, passed, proven, source, verdict, note) and ``evidence`` (each
result's record). Numbers are JSON numbers, a missing one null, an infinite one the string ``"inf"`` or ``"-inf"``.

:meth:`ComplianceReport.to_html` gives a self-contained page.

The chip-to-module results of Annex 120G: an eye opening run by test point and quantity (eye height, VEC; its mode is the
module list's class), and a stressed input calibration whole, on its informative row (reported: the calibration of a test signal, not
a requirement of the receiver); an output transition time run whole (its mode the module list's class), a declared
termination mismatch by device (transmitter or receiver; nothing declared is not run), and an input voltage tolerance run whole (a
signal whose level was not met is not run).
"""

from __future__ import annotations

import dataclasses
import datetime
import html
import json
import math
import subprocess
from dataclasses import dataclass, field, fields
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Iterable, Mapping

from linkelf.profiles.com_tables import ComVerdict, com_table, com_verdict
from linkelf.profiles.compliance import IN_SCOPE, PARTS, ComplianceList, builder_profile, compliance_list, pmd_for, requirement_limit
from linkelf.profiles.electrical_limits import DEVIATION_READINGS
from linkelf.system.port_checks import TerminationMismatchCheck, TransitionTimeRun, VoltageToleranceRun
from linkelf.system.cable_assemblies import CrosstalkPathCheck
from linkelf.system.stressed_input import StressedInputCalibration, StressedInputRun
from linkelf.system.electrical_checks import ErlCheck, FixtureCheck, InsertionLossCheck, RateCheck
from linkelf.system.eye_opening import EyeOpeningRun
from linkelf.system.functional_test import FunctionalTestRun
from linkelf.system.optical_channel import CablingCheck, LinkBudget
from linkelf.system.optical_tx import ReflectanceCheck, RinCheckRun, TransmitterChecksRun
from linkelf.system.run import SystemResult
from linkelf.system.rx_amplitude_tolerance import AmplitudeSearch, AmplitudeToleranceRun
from linkelf.system.rx_interference import InterferenceToleranceRun
from linkelf.system.rx_jitter_tolerance import JitterToleranceRun
from linkelf.system.rx_sensitivity import OmaSearch, SensitivityRun
from linkelf.system.stressed_rx import StressedRxRun
from linkelf.system.tdecq import TdecqRun
from linkelf.system.tx_characterization import QUANTITIES as TX_QUANTITIES
from linkelf.system.tx_characterization import RxDifferenceErl, TxCharacterizationRun, receiver_limits
from linkelf.system.tx_equalizer import TxEqualizerRun
from linkelf.system.tx_voltage import COMMON_MODE_GROUPS, CommonModeCheck, TxVoltageRun
from linkelf.system.tx_voltage import DISABLED as TX_DISABLED
from linkelf.warn import LinkElfWarning

__all__ = ["STATUSES", "OUTCOMES", "VERDICTS", "SCHEMA", "SCHEMA_VERSION", "NO_CLAIM", "CLOSED_EYE", "Evidence", "MarginRun", "margin_run", "ReportItem",
           "ReportRow", "EvidenceRecord", "Verdict", "ComplianceReport", "compliance_report", "result_types", "SUBJECT_KEYS",
           "ComplianceInputWarning", "ComplianceTest", "compliance_tests", "check_compliance"]

#: a row's status in the report
STATUSES = ("pass", "fail", "not proven", "not run", "informative", "text needed", "not covered")
#: what a builder's result found for a row
OUTCOMES = ("pass", "fail", "not proven", "not run", "reported")
#: a PMD's verdict
VERDICTS = ("pass", "fail", "incomplete", "not proven")
SCHEMA = "linkelf.compliance_report"
SCHEMA_VERSION = 1
#: the words by which a builder says a result makes no compliance claim
NO_CLAIM = "no compliance claim"
#: the note of an item a builder could not measure on the device's own waveform (a transmitter characterization's closed eye):
#: the row is not proven, never a pass
CLOSED_EYE = "not measured: closed eye"


def _num(x):
    """A float, or None for a missing or NaN value (infinite values are kept)."""
    if x is None:
        return None
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def _flag(x):
    return None if x is None else bool(x)


# ------------------------------------------------------------------ inputs

@dataclass(frozen=True)
class Evidence:
    """A builder's result as the report takes it: ``result``; ``rows``, the keys of the rows it is evidence for (None: every row
    it matches; a key it does not match is refused); ``label``; ``commit`` (the code it was made with, when not the report's)."""

    result: object
    rows: tuple | None = None
    label: str = ""
    commit: str | None = None


@dataclass(frozen=True)
class MarginRun:
    """A run of a clause's sheet judged against the clause's threshold, where the clause's requirement is COM: ``result``
    (:func:`~linkelf.system.run.run_system`'s :class:`~linkelf.system.run.SystemResult`), ``verdict``
    (:func:`~linkelf.profiles.com_tables.com_verdict` of its ``margin_db``, which the clause's row reports as COM) and ``table`` (the
    clause's table's name). :func:`margin_run` makes one."""

    result: SystemResult
    verdict: ComVerdict
    table: str


def margin_run(result: SystemResult, table: str) -> MarginRun:
    """A sheet's run and its verdict against ``table``'s threshold (:func:`~linkelf.profiles.com_tables.com_verdict` of
    ``result.values["margin_db"]``, one per package case, the figure the clause calls COM).

    Examples
    --------
    >>> r = margin_run(SystemResult(values={"margin_db": [3.4, 4.1]}), "802.3ck-2022-163")
    >>> r.verdict.verdict, round(r.verdict.margin_db, 6)
    ('pass', 0.4)
    """
    return MarginRun(result, com_verdict(table, result.values["margin_db"]), str(table))


# ------------------------------------------------------------------ the report's parts

@dataclass(frozen=True)
class ReportItem:
    """One check of a builder's result, copied: ``label`` (a corner, an end, a case, a state), ``quantity``, ``bound``, ``limit``,
    ``measured``, ``margin`` (positive inside), ``passed`` and ``proven`` (None where the builder judges nothing of it: a reported
    figure), ``source``, ``verdict`` (a builder's word for it, where it gives one) and ``note``."""

    label: str = ""
    quantity: str = ""
    bound: str = ""
    limit: float | None = None
    measured: float | None = None
    margin: float | None = None
    passed: bool | None = None
    proven: bool | None = None
    source: str = ""
    verdict: str = ""
    note: str = ""


@dataclass(frozen=True)
class ReportRow:
    """A row of the report: the requirement (as :class:`~linkelf.profiles.compliance.Requirement`) and what the report found.

    ``status`` (:data:`STATUSES`), ``outcome`` (:data:`OUTCOMES`, the builder's), ``measured``, ``limit``, ``margin`` and ``source``
    (of the check that binds: a fail first, else the least margin; for a row no result reached, the limit and source of the builder's
    profile), ``limit_text`` (the profile's limit in words), ``proven``, ``items`` (every check copied), ``evidence`` (the index of the
    result in :attr:`ComplianceReport.evidence`, or None) and ``notes``.
    """

    key: str
    title: str
    part: str
    subclause: str
    method: str
    table: str
    requirement: str
    standing: str
    why: str
    builder: str
    item: str
    unit: str
    note: str
    status: str
    outcome: str
    measured: float | None = None
    limit: float | None = None
    limit_text: str = ""
    margin: float | None = None
    source: str = ""
    proven: bool | None = None
    items: tuple = ()
    evidence: int | None = None
    notes: tuple = ()

    @property
    def in_scope(self) -> bool:
        return self.standing in IN_SCOPE

    @property
    def counted(self) -> bool:
        """Whether the row decides the verdict: required and in LinkElf's present scope."""
        return self.in_scope and self.requirement == "required"


@dataclass(frozen=True)
class EvidenceRecord:
    """One result's provenance: ``index``, ``type`` (its class), ``builder``, ``label``, ``kind`` and ``profile`` (the builder profile it
    names), ``cls``, ``engine`` (``"statistical"``, ``"time_domain"``, or ``"none"`` for a check on given data), ``profiles``,
    ``reference_form`` (True: a run in the reference implementation's form, not the text's), ``overrides``,
    ``warnings``, ``no_claim`` (the result says it makes no compliance claim), ``commit``, ``linkelf_version``, ``verdict`` (the
    builder's word for the whole result, where it gives one) and ``rows`` (the keys it was evidence for)."""

    index: int
    type: str
    builder: str
    label: str
    kind: str
    profile: str
    cls: str | None
    engine: str
    profiles: tuple = ()
    _quirks: tuple = ()
    _quirks_reference: str = ""
    reference_form: bool = False
    overrides: tuple = ()
    warnings: tuple = ()
    no_claim: bool = False
    commit: str = ""
    linkelf_version: str = ""
    verdict: str = ""
    rows: tuple = ()


@dataclass(frozen=True)
class Verdict:
    """A PMD's (or a part's) verdict by the rules of the module's notes: ``verdict`` (:data:`VERDICTS`), ``scope`` (whether
    LinkElf covers it), ``deciding`` (the rows that decide it: the failed ones for a fail, the ones not run or not proven otherwise,
    none for a
    pass), ``failed``, ``not_run``, ``not_proven``, ``waiting_for_text``, ``not_covered``, ``informative`` (row keys) and
    ``text``."""

    verdict: str
    scope: str
    deciding: tuple
    failed: tuple
    not_run: tuple
    not_proven: tuple
    waiting_for_text: tuple
    not_covered: tuple
    informative: tuple
    text: str


def _verdict(rows) -> Verdict:
    counted = [r for r in rows if r.counted]
    failed = tuple(r.key for r in counted if r.status == "fail")
    not_run = tuple(r.key for r in counted if r.status == "not run")
    not_proven = tuple(r.key for r in counted if r.status == "not proven")
    waiting = tuple(r.key for r in rows if r.standing == "text needed")
    uncovered = tuple(r.key for r in rows if r.standing == "not covered")
    informative = tuple(r.key for r in rows if r.in_scope and r.requirement == "informative")
    if failed:
        verdict, deciding = "fail", failed
    elif not not_run and not not_proven:
        verdict, deciding = "pass", ()
    elif not_run:
        verdict, deciding = "incomplete", not_run + not_proven
    else:
        verdict, deciding = "not proven", not_proven
    scope = "within LinkElf's coverage"
    text = {"fail": f"fail: {', '.join(failed)} proven failing",
            "pass": f"pass within LinkElf's coverage ({len(counted)} required rows)",
            "incomplete": f"incomplete: {', '.join(not_run)} not run" + (f"; {', '.join(not_proven)} not proven" if not_proven else ""),
            "not proven": f"not proven: {', '.join(not_proven)}"}[verdict]
    if waiting:
        text += f"; waiting for text: {', '.join(waiting)}"
    if uncovered:
        text += f"; not covered: {', '.join(uncovered)}"
    return Verdict(verdict, scope, deciding, failed, not_run, not_proven, waiting, uncovered, informative, text)


# ------------------------------------------------------------------ what an adapter finds

@dataclass
class _Found:
    """What an adapter reads of one result: the profile it names (``kind``, ``profile``), its class, its provenance, the builder's
    word for it, and per row key the items and the outcome."""

    kind: str
    profile: str
    builder: str
    cls: str | None = None
    engine: str = "none"
    profiles: tuple = ()
    _quirks: tuple = ()
    _quirks_reference: str = ""
    overrides: tuple = ()
    warnings: tuple = ()
    linkelf_version: str = ""
    verdict: str = ""
    rows: dict = field(default_factory=dict)          # key -> (outcome, items, notes, headline)
    unmatched: list = field(default_factory=list)


def _prov(found: _Found, prov) -> _Found:
    if prov is None:
        return found
    found.engine = prov.engine
    found.profiles = tuple(prov.profiles)
    found._quirks = tuple(prov._quirks)
    found._quirks_reference = prov._quirks_reference
    found.overrides = tuple(prov.overrides)
    found.warnings = tuple(prov.warnings)
    found.linkelf_version = prov.linkelf_version
    return found


def _check_item(c, label: str = "") -> ReportItem:
    """A builder's check (a :class:`~linkelf.engines.timedomain.objective.Check`) copied as an item."""
    note = ""
    if "(not measured:" in (c.source or ""):
        note = "not measured"
    return ReportItem(label, c.quantity, c.bound, _num(c.limit), _num(c.measured), _num(c.margin), _flag(c.passed), _flag(c.proven),
                      c.source, "", note)


def _outcome(items) -> str:
    """A row's outcome from its checks as the builder judged them: a proven fail fails; an item not measured leaves it not run; a
    check not proven, or an item not measured on a closed eye (:data:`CLOSED_EYE`), leaves it not proven; else a pass. Reported
    items (passed None) judge nothing."""
    judged = [i for i in items if i.passed is not None or i.note in ("not measured", CLOSED_EYE)]
    if any(i.passed is False and i.proven is not False and i.note != "not measured" for i in judged):
        return "fail"
    if not judged or any(i.note == "not measured" for i in judged):
        return "not run"
    if any(i.proven is False or i.note == CLOSED_EYE for i in judged):
        return "not proven"
    return "pass"


def _headline(items, outcome: str):
    """The item a row shows: a proven fail with the least margin, else the least margin, else the first."""
    pool = [i for i in items if i.passed is False and i.proven is not False] if outcome == "fail" else []
    pool = pool or [i for i in items if i.margin is not None] or list(items)
    if not pool:
        return None
    with_margin = [i for i in pool if i.margin is not None]
    return min(with_margin, key=lambda i: i.margin) if with_margin else pool[0]


def _norm(s) -> str:
    return " ".join(str(s).lower().split()) if s is not None else ""


def _rows_taking(lst: ComplianceList, typename: str):
    return [r for r in lst.rows if typename in r.results]


def _key_by_check(lst: ComplianceList, typename: str, quantity: str, bound: str, setting=None, *, by_setting: bool = False):
    for r in _rows_taking(lst, typename):
        m = r.match
        if m.get("quantity") != quantity or ("bound" in m and m["bound"] != bound):
            continue
        if by_setting and _norm(m.get("setting")) != _norm(setting):
            continue
        return r.key
    return None


def _add(found: _Found, key: str, item: ReportItem):
    found.rows.setdefault(key, {"items": [], "notes": [], "outcome": None, "headline": None})["items"].append(item)


def _set(found: _Found, key: str, outcome: str | None = None, *, items=(), notes=(), headline: ReportItem | None = None):
    r = found.rows.setdefault(key, {"items": [], "notes": [], "outcome": None, "headline": None})
    r["items"] += list(items)
    r["notes"] += list(notes)
    if outcome is not None:
        r["outcome"] = outcome
    if headline is not None:
        r["headline"] = headline


def _first_profile(prov) -> str:
    if prov is None or not prov.profiles:
        raise ValueError("the result's provenance names no profile: the report cannot tell which PMD it is for")
    return prov.profiles[0]


def _cls_of(name: str) -> str | None:
    try:
        return pmd_for(name)[1]
    except KeyError:
        return None


def _class_label(x) -> str | None:
    if x is None:
        return None
    s = str(x).strip()
    return s[len("class "):].strip() if s.lower().startswith("class ") else s


# ------------------------------------------------------------------ the adapters, one per result type

def _tdecq(r: TdecqRun, lst):
    f = _prov(_Found("tdecq", _first_profile(r.provenance), "linkelf.system.tdecq.run_tdecq"), r.provenance)
    rep = r.values["tdecq"]
    f.verdict = rep.verdict
    for c in rep.checks:
        key = _key_by_check(lst, "TdecqRun", c.quantity, c.bound)
        if key is None:
            f.unmatched.append(f"{c.quantity} {c.bound}")
            continue
        _add(f, key, _check_item(c))
    return f


def _transmitter_checks(r: TransmitterChecksRun, lst):
    f = _prov(_Found("tdecq", _first_profile(r.provenance), "linkelf.system.optical_tx.run_transmitter_checks"), r.provenance)
    f.verdict = r.verdict
    for c in r.checks:
        key = _key_by_check(lst, "TransmitterChecksRun", c.quantity, c.bound)
        if key is None:
            f.unmatched.append(f"{c.quantity} {c.bound}")
            continue
        _add(f, key, _check_item(c))
    return f


def _functional(r: FunctionalTestRun, lst):
    f = _prov(_Found("tdecq", _first_profile(r.provenance), "linkelf.system.functional_test.run_functional_test"), r.provenance)
    v = r.values
    f.verdict = v["verdict"]
    items = [_check_item(c, label=f"{corner} corner") for corner, cs in v["checks"].items() for c in cs]
    _set(f, "tx.functional", v["verdict"], items=items,
         notes=[f"{corner} corner: {verdict}" for corner, verdict in v["verdicts"].items()])
    return f


def _tx_check_item(c, label: str = "") -> ReportItem:
    lim = c.limit
    return ReportItem(label or (lim.setting or ""), lim.quantity, lim.bound, _num(lim.value), _num(c.measured), _num(c.margin),
                      _flag(c.passed), True, lim.source)


def _tx_characterization(r: TxCharacterizationRun, lst):
    name = _first_profile(r.provenance)
    f = _prov(_Found("tx_characterization", name, "linkelf.system.tx_characterization.run_tx_characterization"), r.provenance)
    ch = r.values["characterization"]
    fx = r.values.get("fixture")
    f.cls = _cls_of(name) or (_class_label(fx.get("package_class")) if fx else None)
    setting = r.values.get("setting", ch.setting)
    for c in ch.checks:
        key = _key_by_check(lst, "TxCharacterizationRun", c.limit.quantity, c.limit.bound, c.limit.setting, by_setting=True)
        if key is None:
            f.unmatched.append(f"{c.limit.quantity} {c.limit.bound}" + (f" at {c.limit.setting}" if c.limit.setting else ""))
            continue
        _add(f, key, _tx_check_item(c))
    for m in ch.not_measured:
        if m.get("quantity") not in TX_QUANTITIES:
            continue                                   # a row of the profile no run measures (its list holds it as text needed)
        key = None
        for rq in _rows_taking(lst, "TxCharacterizationRun"):
            mm = rq.match
            if mm.get("quantity") == m["quantity"] and mm.get("bound") == m.get("bound") and \
                    (not mm.get("setting") or _norm(mm["setting"]) == _norm(setting)):
                key = rq.key
                break
        if key is None:
            f.unmatched.append(f"{m['quantity']} {m.get('bound')} (not measured)")
            continue
        closed = bool(m.get("closed_eye"))
        _add(f, key, ReportItem("", m["quantity"], m.get("bound", ""), _num(m.get("value")), None, None, None, False if closed else None,
                                m.get("source", ""), "", CLOSED_EYE if closed else "not measured"))
        _set(f, key, notes=[m.get("why", "")])
    return f


def _tx_equalizer(r: TxEqualizerRun, lst):
    name = _first_profile(r.provenance)
    f = _prov(_Found("tx_characterization", name, "linkelf.system.tx_equalizer.run_tx_equalizer_checks"), r.provenance)
    f.cls = _cls_of(name)
    chk = r.values["checks"]
    v, rules = chk.verdict, chk.rules
    f.verdict = "pass" if v.passed else ("fail" if v.passed is False else "not run")
    ic_names = {c.name for c in rules.initial_conditions}
    range_names = {c.name for c in rules.ranges}
    groups = {"tx.eq.initial": ([ReportItem(c.name, "coefficients", "within", _num(c.tolerance), None, _num(c.margin), _flag(c.passed),
                                            None if c.passed is None else True, "", "", "" if c.passed is not None
                                            else "the reference of the normalized coefficients: reported, not judged")
                                 for c in v.initial_conditions], [m for m in v.missing if m in ic_names]),
              "tx.eq.step": ([ReportItem(c.label or f"{c.direction} c({c.tap})", f"c({c.tap}) change", "range", None, _num(c.change),
                                         _num(c.margin), _flag(c.passed), True, "", "", f"bounds {tuple(c.bounds)}; allowance {c.allowance:g}")
                              for c in v.steps], []),
              "tx.eq.range": ([ReportItem(c.label or c.condition.name, f"c({c.condition.target})", c.condition.bound, _num(c.condition.value),
                                          _num(c.measured), _num(c.margin), _flag(c.passed), True, "", "", f"allowance {c.allowance:g}")
                               for c in v.ranges], [m for m in v.missing if m in range_names])}
    if rules.sum_max is not None:
        groups["tx.eq.sum"] = ([ReportItem(c.label, "sum |c(i)|", "max", _num(c.limit), _num(c.total), _num(c.margin), _flag(c.passed), True,
                                           "", "", f"allowance {c.allowance:g}") for c in v.sums], [])
    for key, (items, missing) in groups.items():
        outcome = _outcome(items)
        notes = []
        if missing and outcome != "fail":
            outcome = "not run"
            notes.append(f"not measured: {', '.join(missing)}")
        _set(f, key, outcome, items=items, notes=notes)
    return f


def _rate(r: RateCheck, lst):
    f = _Found("electrical_limits", r.range.profile, "linkelf.system.electrical_checks.check_signaling_rate")
    f.cls = _cls_of(r.range.profile)
    key = {"transmitter": "tx.rate", "receiver": "rx.rate"}[r.range.side]
    item = ReportItem(r.range.side, "deviation_ppm", "range", _num(r.range.tolerance_ppm), _num(r.deviation_ppm), _num(r.margin_ppm),
                      bool(r.passed), True, r.range.source, "", r.range.condition)
    f.verdict = "pass" if r.passed else "fail"
    notes = [x for x in (r.range.condition, f"the range of {r.range.interface}" if r.range.interface else "") if x]
    _set(f, key, f.verdict, items=[item], notes=notes)
    return f


def _own_rows(lst: ComplianceList, typename: str, kind: str, profile: str):
    """The rows taking ``typename`` that a result of ``profile`` is for: those that name it as their own profile of ``kind`` (a row the
    text judges on another clause's profile), else those that name none."""
    rows = _rows_taking(lst, typename)
    own = [x for x in rows if x.profiles.get(kind) == profile]
    return own or [x for x in rows if kind not in x.profiles]


def _erl(r: ErlCheck, lst):
    f = _Found("electrical_limits", r.spec.profile, "linkelf.system.electrical_checks.run_erl_check")
    f.cls = _cls_of(r.spec.profile)
    device = r.spec.device
    key = next((x.key for x in _own_rows(lst, "ErlCheck", "electrical_limits", r.spec.profile) if device in x.match.get("device", ())),
               None)
    items = [ReportItem(e.test_point, "erl_db", "min", _num(e.limit_db), _num(e.erl_db), _num(e.margin_db), bool(e.passed), True,
                        r.spec.sources.get("limit", "")) for e in r.ends]
    f.verdict = "pass" if r.passed else "fail"
    if key is None:
        f.unmatched.append(f"ERL of the {device}")
        return f
    notes = []
    if r.exempt:
        notes.append(f"the limit is waived: COM {r.waiver_margin_db} dB is above the clause's threshold ({r.spec.sources.get('exemption', '')})")
    _set(f, key, f.verdict, items=items, notes=notes)
    return f


def _insertion_loss(r: InsertionLossCheck, lst):
    f = _Found("electrical_limits", r.profile, "linkelf.system.electrical_checks.run_insertion_loss_check")
    f.cls = _cls_of(r.profile)
    for row in r.rows:
        key = next((x.key for x in _rows_taking(lst, "InsertionLossCheck") if x.match.get("name") == row.limit.name), None)
        if key is None:
            f.unmatched.append(f"insertion loss {row.limit.name}")
            continue
        item = ReportItem(f"at {row.f_hz / 1e9:g} GHz", "insertion_loss_db", row.limit.bound, _num(row.limit_db), _num(row.value_db),
                          _num(row.margin_db), bool(row.passed), True, row.limit.source, "",
                          "" if row.normative else "a recommendation of the clause")
        _set(f, key, "pass" if row.passed else "fail", items=[item])
    passed = r.passed
    f.verdict = "" if passed is None else ("pass" if passed else "fail")
    return f


def _com(r: MarginRun, lst):
    f = _prov(_Found("com_table", r.table, "linkelf.system.run.run_system"), r.result.provenance)
    v = r.verdict
    if v.verdict not in ("pass", "fail"):
        raise ValueError(f"a COM verdict of {v.verdict!r} is a calibration's target, not a channel's pass or fail")
    th = com_table(r.table).threshold
    if v.source != th.source or v.threshold_db != th.value_db:
        raise ValueError(f"the COM verdict was made against another threshold ({v.source!r}) than table {r.table}'s")
    items = [ReportItem(f"test {i + 1}", "margin_db", "min", _num(v.threshold_db), _num(c), None, bool(p), True, v.source)
             for i, (c, p) in enumerate(zip(v.com_db, v.passed))]
    least = min(items, key=lambda i: i.measured)
    headline = ReportItem(least.label, "margin_db", "min", _num(v.threshold_db), least.measured, _num(v.margin_db), v.verdict == "pass", True,
                          v.source)
    f.verdict = v.verdict
    key = next((x.key for x in _own_rows(lst, "MarginRun", "com_table", r.table)), "ch.com")   # Annex 162A.7's COM by Table 163-11
    _set(f, key, v.verdict, items=items, headline=headline)
    return f


def _itol(r: InterferenceToleranceRun, lst):
    f = _prov(_Found("rx_interference", _first_profile(r.provenance), "linkelf.system.rx_interference.run_interference_tolerance"),
              r.provenance)
    cal = r.values.get("calibration")
    if cal is None:
        raise ValueError("the interference tolerance run holds no calibration in its values (a run made by an earlier version of LinkElf): the report "
                         "cannot tell its test")
    case = cal.case
    f.cls = case.cls
    cprov = cal.result.provenance if cal.result is not None else None
    if cprov is not None:
        f._quirks, f._quirks_reference = tuple(cprov._quirks), cprov._quirks_reference
    key = next((x.key for x in _rows_taking(lst, "InterferenceToleranceRun") if x.match.get("test") == case.test), None)
    f.verdict = r.values["verdict"]
    if key is None:
        f.unmatched.append(f"interference tolerance {case.test}")
        return f
    items, notes = [_check_item(c) for c in r.values["checks"]], [f"test: {case.label}"]
    items_, notes_ = _ber_judged(r.values.get("criterion") or {})
    _set(f, key, r.values["verdict"], items=items + items_, notes=notes + notes_)
    return f


def _ber_judged(crit, label: str = ""):
    """Where a PRBS31Q run is judged by its clause's bit error ratio (IEEE Std 802.3ck-2022 163.9.3.5 j), 120F.3.2.4 i)):
    the FEC symbol error ratio of the same decisions as a reported item (it judges nothing), the builder's note and its estimate."""
    if crit.get("judged_by") != "bit_error_ratio":
        return [], []
    items, notes = [], []
    fec = crit.get("fec_symbols")
    if fec is not None:
        items.append(ReportItem(label, "fec_symbol_error_ratio", "max", _num(fec.limit), _num(fec.ratio), None, None, None, "", "",
                                "informative: the run is PRBS31Q, judged by the bit error ratio"))
    if crit.get("note"):
        notes.append(f"{label + ': ' if label else ''}{crit['note']}")
    est = crit.get("estimate")
    if est and est.get("ber") is not None:
        notes.append(f"{label + ': ' if label else ''}{est['label']}: {est['ber']:.3g}")
    return items, notes


def _jtol(r: JitterToleranceRun, lst):
    f = _prov(_Found("rx_jitter_amplitude", _first_profile(r.provenance), "linkelf.system.rx_jitter_tolerance.run_jitter_tolerance"),
              r.provenance)
    v = r.values
    cals = list(v["calibrations"].values())
    classes = {c.channel.case.cls for c in cals}
    f.cls = next(iter(classes)) if len(classes) == 1 else None
    quirks = sorted({q for c in cals if c.result is not None for q in c.result.provenance._quirks})
    if quirks:
        f._quirks = tuple(quirks)
        f._quirks_reference = next((c.result.provenance._quirks_reference for c in cals if c.result is not None and c.result.provenance._quirks_reference), "")
    items = [ReportItem(f"Case {k}", "case", "", None, None, None, None if c.verdict == "not proven" else c.verdict == "pass",
                        c.verdict != "not proven", c.case.source, c.verdict,
                        f"{c.case.f_hz / 1e3:g} kHz, {c.case.amplitude_pp_ui:g} UI peak to peak") for k, c in v["cases"].items()]
    outcome, notes = v["verdict"], []
    for k, c in v["cases"].items():                    # a PRBS31Q case judged by the bit error ratio: its note and estimate
        notes += _ber_judged(c.criterion or {}, f"Case {k}")[1]
    missing = [k for k in v["cases_required"] if k not in v["cases_run"]]
    if missing:
        notes.append(f"cases not run: {', '.join(missing)}")
        if outcome != "fail":
            outcome = "not run"
    f.verdict = v["verdict"]
    _set(f, "rx.jtol", outcome, items=items, notes=notes)
    return f


def _amplitude(r: AmplitudeToleranceRun, lst):
    f = _prov(_Found("rx_jitter_amplitude", _first_profile(r.provenance), "linkelf.system.rx_amplitude_tolerance.run_amplitude_tolerance"),
              r.provenance)
    setup = r.values.get("setup")
    if setup is not None:
        f.cls = setup.channel.case.cls if setup.channel.case is not None else None
        if setup.result is not None:
            f._quirks, f._quirks_reference = tuple(setup.result.provenance._quirks), setup.result.provenance._quirks_reference
    f.verdict = r.values["verdict"]
    notes = ["only a fail is provable (Annex 174A)"] if r.values.get("only_fail_provable") else []
    _set(f, "rx.amplitude", r.values["verdict"], items=[_check_item(c) for c in r.values["checks"]], notes=notes)
    return f


def _amplitude_search(r: AmplitudeSearch, lst):
    runs = list(r.runs.values())
    if not runs:
        raise ValueError("the amplitude tolerance search holds no run: the report cannot tell its profile")
    first = runs[0]
    f = _prov(_Found("rx_jitter_amplitude", _first_profile(first.provenance), "linkelf.system.rx_amplitude_tolerance.search_amplitude_tolerance"),
              first.provenance)
    setup = first.values.get("setup")
    if setup is not None and setup.channel.case is not None:
        f.cls = setup.channel.case.cls
    items = [ReportItem(f"v_f {vf:g} V", "v_f", "", None, _num(vf), None, None, None, "", run.values["verdict"]) for vf, run in r.runs.items()]
    headline = ReportItem("the highest v_f not proven failing", "v_f", "min", _num(r.requirement_v), _num(r.highest_not_failing_v), None,
                          None, None, "", r.verdict)
    f.verdict = r.verdict
    _set(f, "rx.amplitude", r.verdict, items=items, headline=headline,
         notes=[f"lowest v_f proven failing: {r.lowest_fail_v}", "only a fail is provable (Annex 174A)"])
    return f


def _rx_derl(r: RxDifferenceErl, lst):
    if not r.checks:
        raise ValueError("the receiver difference ERL holds no check: its profile states no receiver limit")
    candidates = lst.entry.profiles.get("tx_characterization")
    names = list(candidates.values()) if isinstance(candidates, Mapping) else [candidates] if candidates else []
    name = next((n for n in names if r.checks[0].limit in receiver_limits(n)), None)
    if name is None:
        raise ValueError(f"the receiver difference ERL was judged against a limit no profile of {lst.name} states ({r.checks[0].limit.source})")
    f = _Found("tx_characterization", name, "linkelf.system.tx_characterization.rx_difference_erl")
    f.cls = _class_label(r.package_class) if r.package_class and r.package_class.lower().startswith("class") else _cls_of(name)
    items = [_tx_check_item(c, label="TP5v") for c in r.checks]
    f.verdict = "pass" if r.passed else "fail"
    _set(f, "rx.derl", _outcome(items), items=items)
    return f


def _lane_items(v, family: str):
    if family == "ber":
        return [_check_item(c, label=f"lane{i}") for i, c in enumerate(v.get("ber_check", ()))]
    items = []
    for i, up in enumerate(v.get("bler_upper", ())):
        items.append(ReportItem(f"lane{i}", "bler_upper", "max", _num(v.get("bler_limit")), _num(up), None, None, None, "",
                                v.get("verdicts", {}).get(f"lane{i}", ""), "the upper bound of the block error ratio by 174A.9.6"))
        est = (v.get("estimate") or [None] * (i + 1))[i]
        if est is not None:
            items.append(ReportItem(f"lane{i}", "bler_estimate", "", _num(v.get("bler_limit")), _num(est.bler), None, None, None, "", "",
                                    f"an estimate, never a verdict: {est.label}"))
    return items


def _srs(r: StressedRxRun, lst):
    from linkelf.profiles.stressed_rx import stressed_rx_profile

    name = _first_profile(r.provenance)
    f = _prov(_Found("stressed_rx", name, "linkelf.system.stressed_rx.run_stressed_receiver"), r.provenance)
    v = r.values
    f.verdict = v["verdict"]
    table_oma = float(stressed_rx_profile(name).value("srs_oma_max_dbm"))
    outcome, notes = v["verdict"], []
    if float(v["oma_dbm"]) != table_oma and outcome in ("pass", "fail"):
        outcome = "not proven"
        notes.append(f"run at {v['oma_dbm']:g} dBm, not the table's {table_oma:g} dBm: the run does not answer the clause's question")
    items = _lane_items(v, v["family"]) + [ReportItem("the OMA at the receiver", "oma_dbm", "", _num(table_oma), _num(v["oma_dbm"]), None,
                                                      None, None, "", "")]
    _set(f, "rx.srs", outcome, items=items, notes=notes)
    if any(x.key == "rx.srs_conditions" for x in lst.rows):
        conditions = [_check_item(c) for c in v.get("inputs", ())]
        _set(f, "rx.srs_conditions", _outcome(conditions), items=conditions)
    return f


def _sensitivity(r: SensitivityRun, lst):
    f = _prov(_Found("stressed_rx", _first_profile(r.provenance), "linkelf.system.rx_sensitivity.run_receiver_sensitivity"), r.provenance)
    v = r.values
    f.verdict = v["verdict"]
    outcome, notes = v["verdict"], []
    if not v.get("at_limit") and outcome in ("pass", "fail"):
        outcome = "not proven"
        notes.append(f"run at {v['oma_dbm']:g} dBm, not at the limit ({v['limit_dbm']:g} dBm): the run does not answer the clause's question")
    items = _lane_items(v, v["family"]) + [ReportItem("the OMA at the receiver", "oma_dbm", "", _num(v["limit_dbm"]), _num(v["oma_dbm"]),
                                                      None, None, None, "", "")]
    _set(f, "rx.sensitivity", outcome, items=items, notes=notes)
    return f


def _oma_search(r: OmaSearch, lst):
    builder = ("linkelf.system.rx_sensitivity.search_receiver_sensitivity" if r.test == "receiver sensitivity"
               else "linkelf.system.rx_sensitivity.search_stressed_sensitivity")
    f = _Found("stressed_rx", r.profile, builder, overrides=tuple(r.overrides), warnings=tuple(r.warnings), engine="time_domain")
    key = next((x.key for x in _rows_taking(lst, "OmaSearch") if x.match.get("test") == r.test), None)
    f.verdict = r.verdict
    if key is None:
        f.unmatched.append(r.test)
        return f
    found = r.lowest_pass_dbm if r.family == "ber" else r.lowest_not_failing_dbm
    what = "the lowest OMA proven passing" if r.family == "ber" else "the lowest OMA not proven failing (not a pass)"
    headline = ReportItem(what, "oma_dbm", "max", _num(r.limit_dbm), _num(found), None, None, None, "", r.verdict)
    items = [ReportItem(f"{p['oma_dbm']:g} dBm", "oma_dbm", "", None, _num(p["oma_dbm"]), None, None, None, "", p["verdict"])
             for p in r.points]
    notes = [f"the run at the limit: {r.at_limit}" if r.at_limit is not None else "the limit is outside the bracket",
             f"highest OMA proven failing: {r.highest_fail_dbm:g} dBm"]
    if r.estimate_crossing_dbm is not None:
        notes.append(f"estimate (never a verdict): {r.estimate_crossing_dbm:g} dBm; {r.estimate_note}")
    _set(f, key, r.verdict, items=items, notes=notes, headline=headline)
    return f


def _cabling(r: CablingCheck, lst):
    f = _Found("optical_cabling", r.profile, "linkelf.system.optical_channel.run_cabling_check")
    f.verdict = r.verdict
    _set(f, "ch.cabling", r.verdict, items=[_check_item(c) for c in r.checks],
         notes=[f"column {r.column.label}"] + list(r.defaulted) + list(r.notes))
    return f


def _budget(r: LinkBudget, lst):
    f = _Found("optical_cabling", r.profile, "linkelf.system.optical_channel.run_link_budget")
    headline = ReportItem("received OMA against the receiver's", "received_oma_dbm", "min", _num(r.receiver_oma_dbm), _num(r.received_oma_dbm),
                          _num(r.margin_db), None, None, r.sources.get("budget", ""), "", "informative")
    items = [headline, ReportItem("transmitter", "oma_dbm", "", None, _num(r.oma_dbm), None, None, None, r.sources.get("oma", "")),
             ReportItem("channel", "channel_insertion_loss_db", "", None, _num(r.channel_insertion_loss_db), None, None, None,
                        r.sources.get("channel", ""))]
    _set(f, "ch.budget", "reported", items=items, notes=list(r.notes), headline=headline)
    return f


def _rin(r: RinCheckRun, lst):
    f = _prov(_Found("tdecq", _first_profile(r.provenance), "linkelf.system.optical_tx.run_rin_check"), r.provenance)
    f.verdict = r.verdict
    v = r.values
    how = (f"RIN by {v['method']} at {v['orl_db']:g} dB of return loss, on {v['pattern']}, over a noise bandwidth of "
           f"{v['noise_bandwidth_hz'] / 1e9:.4g} GHz")
    for c in r.checks:
        key = _key_by_check(lst, "RinCheckRun", c.quantity, c.bound)
        if key is None:
            f.unmatched.append(f"{c.quantity} {c.bound}")
            continue
        _add(f, key, _check_item(c))
        _set(f, key, notes=[how])
    return f


def _reflectance(r: ReflectanceCheck, lst):
    kind, builder = {"transmitter": ("tdecq", "linkelf.system.optical_tx.check_transmitter_reflectance"),
                     "receiver": ("stressed_rx", "linkelf.system.stressed_rx.check_receiver_reflectance")}[r.side]
    f = _Found(kind, r.profile, builder)
    f.verdict = r.verdict
    key = next((x.key for x in _rows_taking(lst, "ReflectanceCheck") if x.match.get("side") == r.side), None)
    if key is None:
        f.unmatched.append(f"the {r.side}'s reflectance")
        return f
    items = [_check_item(c, label="declared" if c.quantity == "reflectance_db" else "the TDECQ run's condition") for c in r.checks]
    notes = list(r.notes)
    if r.side == "transmitter" and not any(c.quantity == "tdecq_orl_db" for c in r.checks):
        notes.append("the TDECQ run's return loss was not read here (give tdecq= to read it)")
    _set(f, key, r.verdict, items=items, notes=notes, headline=items[0])     # the row shows the declared value; a condition is an item
    return f


def _loss_label(row) -> str:
    if row.limit.kind == "curve":                       # Clause 162's mated fixtures: a curve over a band, its tightest point
        return f"the {row.limit.bound} curve, tightest at {row.f_hz / 1e9:g} GHz"
    return f"at {row.f_hz / 1e9:g} GHz"


def _reference_item(d) -> ReportItem:
    """A fixture's difference from its reference insertion loss (802.3ck-2022 Annex 162B): a reported figure, never judged."""
    ref = d.reference
    big, at = d.largest
    note = (f"measured {d.measured_at_db:.4f} dB against the reference's {d.reference_at_db:.4f} dB at {d.at_hz / 1e9:g} GHz"
            + (f" (stated {ref.stated_at_db:g} dB)" if ref.stated_at_db is not None else "")
            + f"; the largest difference {big:+.4f} dB, at {at / 1e9:g} GHz; reported, never judged"
            + (f"; derived: {d.derived}" if d.derived else ""))
    return ReportItem(f"{ref.what}, Equation {ref.equation}, at {d.at_hz / 1e9:g} GHz", "il_reference_difference_db", "reference", None,
                      _num(d.difference_at_db), None, None, None, ref.sources.get("curve", ""), "reported", note)


def _fixture(r: FixtureCheck, lst):
    f = _Found("electrical_limits", r.profile, "linkelf.system.electrical_checks.run_fixture_check")
    f.verdict = r.verdict
    f.cls = _cls_of(r.profile)                                 # Annex 176D: the host's or the module's boards
    if f.cls is not None and lst.cls is None and f.cls in lst.entry.classes:
        lst = compliance_list(lst.name, cls=f.cls)             # the class's own row: its match names the class's board
    row_req = next((x for x in _rows_taking(lst, "FixtureCheck") if x.key == "tx.fixture"), None)
    if row_req is None:
        f.unmatched.append("the transmitter test fixture")
        return f
    items = [ReportItem(_loss_label(row), "insertion_loss_db", row.limit.bound, _num(row.limit_db), _num(row.value_db),
                        _num(row.margin_db), bool(row.passed), True, row.limit.source) for row in r.loss]
    d = r.deviation
    band = f"{d.limit.f_min_hz / 1e9:g} to {d.limit.f_max_hz / 1e9:g} GHz"
    for rd in ((d.reading,) if d.reading else DEVIATION_READINGS):
        what = (f"|ILD| at {d.f_hz / 1e9:g} GHz, the largest over {band}" if rd == "per_frequency" else f"FOM_ILD over {band}")
        note = "" if d.proven else "the readings disagree: not proven until the reading is chosen"
        items.append(ReportItem(what, "ild_db" if rd == "per_frequency" else "fom_ild_db", "max", _num(d.limit.max_db),
                                _num(d.max_abs_db if rd == "per_frequency" else d.fom_ild_db), _num(d.margin_db(rd)),
                                bool(d.passed_by[rd]), bool(d.proven), d.limit.sources["limit"], "", note))
    if not r.further_erl:
        items += [ReportItem(e.test_point, "erl_db", "min", _num(e.limit_db), _num(e.erl_db), _num(e.margin_db), bool(e.passed), True,
                             r.spec.erl.sources.get("limit", "")) for e in r.erl.ends]
    else:                                                      # 179B.4.2.1: the ERL twice, each end labelled with its T_fx
        items += [ReportItem(f"{e.test_point}, T_fx {e.t_fx_s * 1e9:g} ns", "erl_db", "min", _num(e.limit_db), _num(e.erl_db),
                             _num(e.margin_db), bool(e.passed), True, x.spec.sources.get("limit", ""))
                  for x in (r.erl, *r.further_erl) for e in x.ends]
    boards = tuple(row_req.match.get("references", ()))        # the fixtures whose reference this row reports (Annexes 162B, 179B)
    items += [_reference_item(x) for x in r.references if x.board in boards]
    notes = []
    if d.reading is None:
        notes.append(f"the deviation's bound judged by what both readings agree on ({d.limit.sources['reading']})")
    elif r.reading_given and d.limit.reading is None:
        notes.append(f"the deviation's bound read as {d.reading}, the caller's reading (the text leaves it open)")
    elif d.limit.reading is not None:
        notes.append(f"the deviation's bound read as {d.reading}: {d.limit.sources['reading']}")
    if r.spec.erl.sources.get("ends"):
        notes.append(f"the ERL judged at {' and at '.join(r.spec.erl.test_points)}: {r.spec.erl.sources['ends']}")
    notes += [f"not judged: {x['what']} ({x['subclause']}): {x['why']}" + (f" [{x['standing']}]" if x.get("standing") else "")
              for x in r.spec.not_judged]
    notes += [f"a recommendation, not judged: {x['what']} ({x['subclause']})" for x in r.spec.recommendations]
    notes += [f"reported in the check, not this row's fixture: {x.reference.what}, {x.difference_at_db:+.4f} dB from Equation "
              f"{x.reference.equation} at {x.at_hz / 1e9:g} GHz" for x in r.references if x.board not in boards]
    _set(f, "tx.fixture", r.verdict, items=items, notes=notes)
    return f


def _crosstalk(r: CrosstalkPathCheck, lst):
    f = _Found("cable_assemblies", r.profile, "linkelf.system.cable_assemblies.check_crosstalk_paths")
    f.verdict = r.verdict
    t = r.cable_type
    # a count met passes; a short count is not proven, never a fail: judged nothing, as a case not proven is
    items = [ReportItem(f"{c.kind.upper()} at the {r.victim} end, {r.other} at the other end", f"{c.kind}_paths", "min", float(c.called_for),
                        float(c.given), float(c.margin), True if c.passed else None, bool(c.passed), c.source, c.verdict, c.note)
             for c in r.counts]
    where = f"{t.table} row {t.row}" if t.listed else "not listed: another combination of the PMD's MDI connectors"
    notes = [f"the cable assembly type {t.label} ({where}), the victim at its {r.victim} end; the channel set from {r.channels.source}"]
    notes += list(r.notes)
    _set(f, "ch.definitions", r.verdict, items=items, notes=notes, headline=min(items, key=lambda i: i.margin))
    return f


def _tx_voltage(r: TxVoltageRun, lst):
    name = _first_profile(r.provenance)
    f = _prov(_Found("tx_characterization", name, "linkelf.system.tx_voltage.run_tx_voltage_check"), r.provenance)
    f.cls = _cls_of(name)
    v = r.values
    f.verdict = v["verdict"]
    key = next((x.key for x in _rows_taking(lst, "TxVoltageRun")), None)
    if key is None:
        f.unmatched.append("the transmit voltages")
        return f
    spec = v["spec"]
    items = [_tx_voltage_item(m) for m in v["enabled"].values()]
    if v["disabled"] is not None:
        items.append(_tx_voltage_item(v["disabled"]))
    elif spec.disabled_max_v is not None:
        items.append(ReportItem("disabled", TX_DISABLED, "max", _num(spec.disabled_max_v), None, None, None, None, spec.sources["disabled"],
                                "", "not measured"))
    s = v["settings"]
    notes = [f"settings measured: {', '.join(s['measured'])}; the settings reading "
             + ("open: a pass needs both the presets and every state declared" if s["reading"] is None else f"{s['reading']!r}")
             + ("; the states declared every state the equalizer reaches" if s["complete"] else "")]
    notes += [n for n in v["notes"] if n not in notes]
    _set(f, key, v["verdict"], items=items, notes=notes)
    return f


def _tx_voltage_item(m) -> ReportItem:
    c = m.check
    how = (f"at P = {m.distribution.probability:g}, from the distribution" if m.distribution is not None
           else ("the record's own" if m.method == "peak_to_peak" else "a record alone"))
    return ReportItem(m.label, c.quantity, c.bound, _num(c.limit), _num(c.measured), _num(c.margin), bool(c.passed), bool(c.proven), c.source,
                      "", f"{how}, on {m.pattern}" + ("" if c.proven else ": not proven"))


def _common_mode(r: CommonModeCheck, lst):
    f = _Found("tx_characterization", r.profile, "linkelf.system.tx_voltage.check_tx_common_mode")
    f.cls = _cls_of(r.profile)
    f.verdict = r.verdict
    for group in COMMON_MODE_GROUPS:
        cs = r.group_checks(group)
        if not cs:
            continue
        key = next((x.key for x in _rows_taking(lst, "CommonModeCheck") if x.match.get("group") == group), None)
        if key is None:
            f.unmatched.append(f"the {group} common-mode voltages")
            continue
        _set(f, key, r.group_verdict(group), items=[_check_item(c, label="declared") for c in cs], notes=list(r.notes))
    return f


def _eye_opening(r: EyeOpeningRun, lst):
    f = _prov(_Found("c2m", _first_profile(r.provenance), "linkelf.system.eye_opening.run_eye_opening"), r.provenance)
    v = r.values
    f.cls = v.get("mode")
    f.verdict = v["verdict"]
    for tp, cs in v["checks"].items():
        eye = v["eyes"][tp]
        for c in cs:
            key = next((x.key for x in _rows_taking(lst, "EyeOpeningRun")
                        if x.match.get("test_point") == tp and x.match.get("quantity") == c.quantity), None)
            if key is None:
                f.unmatched.append(f"{c.quantity} at {tp}")
                continue
            note = f"g_DC {eye.g_dc_db:g} dB, g_DC2 {eye.g_dc2_db:g} dB" + ("" if eye.meets_minimum else f"; {eye.rule}")
            _add(f, key, dataclasses.replace(_check_item(c, label=tp), note=note))
            _set(f, key, notes=[n for n in v["notes"] if n])
    return f


def _stressed_calibration(r: StressedInputCalibration, lst):
    f = _prov(_Found("c2m", _first_profile(r.provenance), "linkelf.system.stressed_input.calibrate_stressed_input"), r.provenance)
    v = r.values
    f.verdict = "calibrated" if v["calibrated"] else "not calibrated"
    key = next((x.key for x in _rows_taking(lst, "StressedInputCalibration")), None)
    if key is None:
        f.unmatched.append("the stressed input calibration")
        return f
    label = v["mode"] or v["loss_case"] or ""
    items = [_check_item(c, label=label) for c in v["checks"]]
    notes = [f"{label}: " + ("calibrated" if v["calibrated"] else "not calibrated") +
             f" (random jitter {v['rj_ui']:g} UI, generator amplitude {v['amplitude_v'] * 1e3:.1f} mV peak, {v['equalization']['label']})"]
    _set(f, key, "reported", items=items, notes=notes + list(v["notes"]))
    return f


def _stressed_input(r: StressedInputRun, lst):
    """The stressed input test: one item per run (key, case, rate), the BER against 120G.1.1 with whether its interval
    proves it; a run not made (its calibration not met) an item with no measurement. The row's outcome is the test's verdict, or
    ``"not run"`` where no required run was made and none failed."""
    f = _prov(_Found("c2m", _first_profile(r.provenance), "linkelf.system.stressed_input.run_stressed_input"), r.provenance)
    v = r.values
    f.verdict = v["verdict"]
    key = next((x.key for x in _rows_taking(lst, "StressedInputRun")), None)
    if key is None:
        f.unmatched.append("the stressed input test")
        return f
    items, notes = [], []
    for run in v["runs"].values():
        if run.verdict == "not run":
            items.append(ReportItem(run.label, "ber", "max", _num(v["ber_max"]), None, None, None, None, run.case.source, "not run",
                                    run.why))
            continue
        chk = run.checks[0]
        note = f"{run.bit_errors} errors in {run.bits} bits; upper bound {run.ber_interval[1]:.3g} at {v['confidence']:g}"
        if run.estimate is not None and run.estimate.get("ber") is not None:
            note += f"; {run.estimate['label']}: {run.estimate['ber']:.3g}"
        items.append(ReportItem(run.label, "ber", "max", _num(chk.limit), _num(chk.measured), _num(chk.margin), None
                                if run.verdict == "not proven" else run.verdict == "pass", run.verdict != "not proven", chk.source,
                                run.verdict, note))
    outcome = v["verdict"]
    made = [u for u in v["runs"].values() if u.verdict != "not run"]
    if outcome != "fail" and not made:
        outcome = "not run"
    for k, s in v["calibrated"].items():
        if not s["met"]:
            notes.append(f"{k}: calibration not met, not run ({'; '.join(s['reasons'])})")
    missing = [k for k in v["keys_required"] if k not in v["keys_run"]]
    if missing:
        notes.append(f"not calibrated: {', '.join(missing)}")
    _set(f, key, outcome, items=items, notes=notes + list(v["notes"]))
    return f


def _transition_time(r: TransitionTimeRun, lst):
    """The output transition time: the run's check, its mode the module list's class (a host's is the mode it requests,
    which sets its minimum: no class of the host's list)."""
    f = _prov(_Found("c2m", _first_profile(r.provenance), "linkelf.system.port_checks.run_transition_time"), r.provenance)
    v = r.values
    f.cls = v.get("mode")
    f.verdict = v["verdict"]
    key = next((x.key for x in _rows_taking(lst, "TransitionTimeRun")), None)
    if key is None:
        f.unmatched.append("the output transition time")
        return f
    _set(f, key, v["verdict"], items=[_check_item(c, label=f"{v['mode']} mode") for c in v["checks"]], notes=list(v["notes"]))
    return f


def _termination_mismatch(r: TerminationMismatchCheck, lst):
    f = _Found("c2m", r.profile, "linkelf.system.port_checks.check_termination_mismatch")
    f.verdict = r.verdict
    key = next((x.key for x in _rows_taking(lst, "TerminationMismatchCheck") if x.match.get("device") == r.device), None)
    if key is None:
        f.unmatched.append(f"the {r.device}'s termination mismatch")
        return f
    _set(f, key, r.verdict, items=[_check_item(c, label=f"declared, at {r.test_point}") for c in r.checks], notes=list(r.notes))
    return f


def _voltage_tolerance(r: VoltageToleranceRun, lst):
    """The input voltage tolerance: the level set and the BER as items; a run not made (its level not met) ``"not run"``,
    never a pass. A host's mode is the mode it requests (no class of the host's list)."""
    f = _prov(_Found("c2m", _first_profile(r.provenance), "linkelf.system.port_checks.run_voltage_tolerance"), r.provenance)
    v = r.values
    f.cls = v.get("mode")
    f.verdict = v["verdict"]
    key = next((x.key for x in _rows_taking(lst, "VoltageToleranceRun")), None)
    if key is None:
        f.unmatched.append("the input voltage tolerance")
        return f
    items = [_check_item(c, label=f"{v['mode']} mode" if v.get("mode") else "") for c in v["checks"]]
    notes = list(v["notes"])
    if v["verdict"] == "not run":
        notes.insert(0, v["why"])
    elif "bits" in v:
        notes.insert(0, f"{v['bit_errors']} errors in {v['bits']} bits; upper bound {v['ber_interval'][1]:.3g}")
    _set(f, key, v["verdict"], items=items, notes=notes, headline=items[-1])     # the BER where run; else the level not met
    return f


#: the adapter of each result type the report knows, by type
_ADAPTERS = {TdecqRun: _tdecq, TransmitterChecksRun: _transmitter_checks, FunctionalTestRun: _functional,
             TxCharacterizationRun: _tx_characterization, TxEqualizerRun: _tx_equalizer, RateCheck: _rate, ErlCheck: _erl,
             InsertionLossCheck: _insertion_loss, MarginRun: _com, InterferenceToleranceRun: _itol, JitterToleranceRun: _jtol,
             AmplitudeToleranceRun: _amplitude, AmplitudeSearch: _amplitude_search, RxDifferenceErl: _rx_derl, StressedRxRun: _srs,
             SensitivityRun: _sensitivity, OmaSearch: _oma_search, CablingCheck: _cabling, LinkBudget: _budget, RinCheckRun: _rin,
             ReflectanceCheck: _reflectance, FixtureCheck: _fixture, TxVoltageRun: _tx_voltage, CommonModeCheck: _common_mode,
             EyeOpeningRun: _eye_opening, StressedInputCalibration: _stressed_calibration, StressedInputRun: _stressed_input,
             TransitionTimeRun: _transition_time, TerminationMismatchCheck: _termination_mismatch, VoltageToleranceRun: _voltage_tolerance,
             CrosstalkPathCheck: _crosstalk}


def result_types() -> tuple[str, ...]:
    """The names of the result types :func:`compliance_report` takes.

    Examples
    --------
    >>> "TdecqRun" in result_types(), "MarginRun" in result_types()
    (True, True)
    """
    return tuple(t.__name__ for t in _ADAPTERS)


def _adapter(result):
    for t, fn in _ADAPTERS.items():
        if type(result) is t:
            return fn
    raise TypeError(f"the report knows no result of type {type(result).__name__}: it takes {', '.join(result_types())}")


def _head_commit() -> str:
    try:
        out = subprocess.run(["git", "rev-parse", "--short=8", "HEAD"], cwd=Path(__file__).resolve().parent, capture_output=True,
                             text=True, timeout=10)
        return out.stdout.strip() if out.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError):
        return ""


def _linkelf_version() -> str:
    try:
        return version("linkelf")
    except PackageNotFoundError:  # pragma: no cover
        return ""


# ------------------------------------------------------------------ the report

def compliance_report(profile, results: Iterable = (), *, cls: str | None = None, commit: str | None = None,
                      date: str | None = None) -> "ComplianceReport":
    """A PMD's compliance report from the results of the builders run for it (the module's notes).

    Parameters
    ----------
    profile : str or ComplianceList
        The PMD: a name of :func:`~linkelf.profiles.compliance.compliance_catalog`, any of its profiles' names, or its list.
    results : iterable
        Builder results (:func:`result_types`), or :class:`Evidence` holding one.
    cls : str, optional
        The PMD's class (Clause 178: ``"A"`` or ``"B"``; Clause 179: ``"HL"``, ``"HN"`` or ``"HH"``; Annex 176D: ``"host"`` or
        ``"module"``); default the class the results name. A PMD given by name takes the rows of its class (Annex 176D's differ by
        class); a list given keeps its own.
    commit : str, optional
        The commit of the code the results were made with; default the checkout's HEAD (empty outside a git checkout).
    date : str, optional
        Default today's (ISO 8601).

    Returns
    -------
    ComplianceReport

    Raises
    ------
    TypeError
        A result type the report does not know.
    ValueError
        A result of another PMD or profile, or of another class; a check no row of the list takes; an :class:`Evidence` naming a
        row its result does not reach; two results for one row.

    Examples
    --------
    >>> from linkelf.system.electrical_checks import check_signaling_rate
    >>> rep = compliance_report("802.3ck-CR", [check_signaling_rate("802.3ck-2022-162-CR", "transmitter", 53.125e9, offset_ppm=20)])
    >>> rep.row("tx.rate").status, rep.row("tx.rate").margin, rep.row("tx.vf.min").status, rep.verdict.verdict
    ('pass', 30.0, 'not run', 'incomplete')
    >>> rep.row("tx.fixture").status, rep.row("tx.common_mode").status
    ('not run', 'not covered')
    """
    given = isinstance(profile, ComplianceList)
    lst = profile if given else compliance_list(profile, cls=cls)
    if cls is not None and lst.cls is not None and lst.cls != cls:
        raise ValueError(f"the list is class {lst.cls}'s, not class {cls}'s")
    cls = lst.cls if cls is None else cls
    commit = _head_commit() if commit is None else str(commit)
    found = []
    for x in results:
        ev = x if isinstance(x, Evidence) else Evidence(x)
        f = _adapter(ev.result)(ev.result, lst)
        want = lst.profile(f.kind) if not isinstance(lst.entry.profiles.get(f.kind), Mapping) else None
        named = lst.entry.profiles.get(f.kind)
        own = {x.key for x in lst.rows if x.profiles.get(f.kind) == f.profile}   # rows judged on another clause's profile
        if own:
            stray = [k for k in f.rows if k not in own]
            if stray:
                raise ValueError(f"the {type(ev.result).__name__} of {f.profile!r} is evidence for {sorted(own)} of {lst.name}'s list only, "
                                 f"not for {stray}")
        elif named is None:
            raise ValueError(f"{lst.name} takes no {type(ev.result).__name__}: it names no {f.kind} profile")
        elif isinstance(named, Mapping):
            if f.profile not in named.values():
                raise ValueError(f"the {type(ev.result).__name__} is of {f.profile!r}, not of a profile of {lst.name} ({sorted(named.values())})")
        elif f.profile != want:
            raise ValueError(f"the {type(ev.result).__name__} is of {f.profile!r}, not of {lst.name}'s {f.kind} profile {want!r}")
        if f.cls is not None and f.cls not in lst.entry.classes:
            f.cls = None                               # a class word the PMD does not have (a design's own label): not a class
        if f.cls is not None:
            if cls is not None and f.cls != cls:
                raise ValueError(f"the {type(ev.result).__name__} is of class {f.cls}, the report of class {cls}")
            cls = f.cls
        if ev.rows is not None:
            asked = tuple(ev.rows)
            missing = [k for k in asked if k not in f.rows]
            if missing:
                raise ValueError(f"the {type(ev.result).__name__} gives no evidence for {missing}: it reaches {sorted(f.rows)}")
            f.rows = {k: f.rows[k] for k in asked}
        else:
            if f.unmatched:
                raise ValueError(f"the {type(ev.result).__name__} holds checks no row of {lst.name}'s list takes: {f.unmatched} (name the rows "
                                 "it is evidence for with Evidence(rows=...))")
            stray = [k for k in f.rows if k not in lst.keys]
            if stray:
                raise ValueError(f"the {type(ev.result).__name__} gives {stray}, which {lst.name}'s list does not hold")
        found.append((ev, f))
    if cls is not None and lst.cls != cls:
        # the class's rows and profiles (a list given keeps its rows; Annex 176D's rows differ by class)
        lst = dataclasses.replace(lst, cls=cls) if given else compliance_list(lst.name, cls=cls)
    taken, evidence = {}, []
    for i, (ev, f) in enumerate(found):
        for k in f.rows:
            if k in taken:
                raise ValueError(f"two results for {k}: results {taken[k]} and {i} (give one, or name each one's rows with Evidence)")
            taken[k] = i
        no_claim = any(NO_CLAIM in s for s in f.overrides + f.warnings)
        evidence.append(EvidenceRecord(i, type(ev.result).__name__, f.builder, ev.label, f.kind, f.profile, f.cls, f.engine, f.profiles,
                                       f._quirks, f._quirks_reference, bool(f._quirks), f.overrides, f.warnings, no_claim,
                                       ev.commit if ev.commit is not None else commit, f.linkelf_version, f.verdict, tuple(f.rows)))
    rows = []
    for req in lst.rows:
        try:
            lim = requirement_limit(lst, req.key)
        except LookupError as e:
            lim, lim_note = None, str(e)
        else:
            lim_note = ""
        base = dict(key=req.key, title=req.title, part=req.part, subclause=req.subclause, method=req.method, table=req.table,
                    requirement=req.requirement, standing=req.standing, why=req.why, builder=req.builder or "", item=req.item,
                    unit=req.unit, note=req.note,
                    limit_text=lim.text if lim is not None else lim_note)
        i = taken.get(req.key)
        if i is None:
            outcome, items, notes, head, src = "not run", (), (), None, lim.source if lim is not None else ""
            measured, limit, margin, proven = None, (lim.value if lim is not None else None), None, None
        else:
            ev, f = found[i]
            got = f.rows[req.key]
            items = tuple(got["items"])
            outcome = got["outcome"] or _outcome(items)
            notes = [n for n in got["notes"] if n]
            if evidence[i].no_claim and outcome in ("pass", "fail"):
                notes.append(f"the result makes no compliance claim ({'; '.join(s for s in f.overrides + f.warnings if NO_CLAIM in s)}): "
                             f"its {outcome} is not proven")
                outcome = "not proven"
            if evidence[i].reference_form:
                notes.append(f"a COM run in the reference implementation's form (its registered switches on, release "
                             f"{evidence[i]._quirks_reference or 'given'}), not the text's")
            head = got["headline"] or _headline(items, got["outcome"] or _outcome(items))
            measured = head.measured if head is not None else None
            limit = head.limit if head is not None else None
            margin = head.margin if head is not None else None
            src = (head.source if head is not None and head.source else (lim.source if lim is not None else ""))
            proven = None if outcome in ("not run", "reported") else outcome != "not proven"
            notes = tuple(notes)
        if req.standing in ("text needed", "not covered"):
            status = req.standing
        elif req.requirement == "informative":
            status = "informative"
        else:
            status = "not proven" if outcome == "reported" else outcome
        rows.append(ReportRow(**base, status=status, outcome=outcome, measured=measured, limit=limit, margin=margin, source=src,
                              proven=proven, items=items, evidence=i, notes=tuple(notes)))
    rows = tuple(rows)
    parts = {p: _verdict([r for r in rows if r.part == p]) for p in PARTS if any(r.part == p for r in rows)}
    e = lst.entry
    pmd = {"name": e.name, "title": e.title, "clause": e.clause, "family": e.family, "document": e.document, "status": e.status,
           "interfaces": tuple(e.interfaces), "class": cls, "class_kind": e.class_kind, "notes": tuple(e.notes)}
    made = {"commit": commit, "date": date or datetime.date.today().isoformat(), "linkelf_version": _linkelf_version()}
    return ComplianceReport(pmd, made, _verdict(rows), parts, rows, tuple(evidence))


@dataclass(frozen=True)
class ComplianceReport:
    """What :func:`compliance_report` gives: ``pmd`` (its name, title, clause, family, document, status, interfaces, class, class_kind
    and notes), ``made`` (commit, date, linkelf_version), ``verdict`` (:class:`Verdict`), ``parts`` (a :class:`Verdict` per part),
    ``rows`` (:class:`ReportRow`, in the list's order) and ``evidence`` (:class:`EvidenceRecord`, in the order given)."""

    pmd: Mapping
    made: Mapping
    verdict: Verdict
    parts: Mapping
    rows: tuple
    evidence: tuple

    @property
    def name(self) -> str:
        return str(self.pmd["name"])

    @property
    def draft(self) -> bool:
        return self.pmd["status"] == "draft"

    def row(self, key: str) -> ReportRow:
        for r in self.rows:
            if r.key == key:
                return r
        raise KeyError(f"no row {key!r}")

    def counts(self) -> dict:
        """The number of rows by status."""
        return {s: sum(1 for r in self.rows if r.status == s) for s in STATUSES}

    # ---------------------------------------------------------------- JSON

    def to_dict(self) -> dict:
        """The report as JSON-ready data (the module's schema)."""
        def enc(x):
            if isinstance(x, float):
                return x if math.isfinite(x) else ("inf" if x > 0 else "-inf")
            if isinstance(x, (tuple, list)):
                return [enc(y) for y in x]
            if isinstance(x, Mapping):
                return {k: enc(v) for k, v in x.items()}
            if hasattr(x, "__dataclass_fields__"):
                return {f.name: enc(getattr(x, f.name)) for f in fields(x)}
            return x

        return {"schema": SCHEMA, "version": SCHEMA_VERSION, "pmd": enc(dict(self.pmd)), "made": enc(dict(self.made)),
                "verdict": enc(self.verdict), "parts": enc(dict(self.parts)), "rows": enc(self.rows), "evidence": enc(self.evidence)}

    def to_json(self, *, indent: int | None = 1) -> str:
        return json.dumps(self.to_dict(), indent=indent, ensure_ascii=False, allow_nan=False)

    @classmethod
    def from_dict(cls, d: Mapping) -> "ComplianceReport":
        """A report from :meth:`to_dict`'s data (refuses another schema or version)."""
        if d.get("schema") != SCHEMA or d.get("version") != SCHEMA_VERSION:
            raise ValueError(f"not a {SCHEMA} of version {SCHEMA_VERSION}: {d.get('schema')!r}, {d.get('version')!r}")

        def num(x):
            return float(x) if x in ("inf", "-inf") else (None if x is None else float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else x)

        def tup(x):
            return tuple(tup(y) for y in x) if isinstance(x, list) else x

        def make(t, data):
            kw = {}
            for f in fields(t):
                v = data[f.name]
                if t is ReportRow and f.name == "items":
                    v = tuple(make(ReportItem, i) for i in v)
                elif f.name in ("limit", "measured", "margin"):
                    v = num(v)
                else:
                    v = tup(v)
                kw[f.name] = v
            return t(**kw)

        pmd = {k: tup(v) for k, v in d["pmd"].items()}
        return cls(pmd, dict(d["made"]), make(Verdict, d["verdict"]), {k: make(Verdict, v) for k, v in d["parts"].items()},
                   tuple(make(ReportRow, r) for r in d["rows"]), tuple(make(EvidenceRecord, e) for e in d["evidence"]))

    @classmethod
    def from_json(cls, text: str) -> "ComplianceReport":
        return cls.from_dict(json.loads(text))

    # ---------------------------------------------------------------- HTML

    def to_html(self) -> str:
        """A self-contained page: the verdict, the verdict per part, every row by part with its value, limit, margin, source and
        status, the rows that wait for text or are not covered, and each result's provenance, its warnings bold and in the page's
        warning colour."""
        return _html(self)

    def write(self, directory) -> tuple[Path, Path]:
        """Write ``<pmd>.json`` and ``<pmd>.html`` into ``directory``; return their paths."""
        d = Path(directory)
        d.mkdir(parents=True, exist_ok=True)
        stem = self.name + (f"-{self.pmd['class']}" if self.pmd.get("class") else "")
        j, h = d / f"{stem}.json", d / f"{stem}.html"
        j.write_text(self.to_json(), encoding="utf-8", newline="\n")                # the same bytes on every platform
        h.write_text(self.to_html(), encoding="utf-8", newline="\n")
        return j, h


# ------------------------------------------------------------------ the page

_CSS = """
:root{--bg:#fbfbf8;--fg:#1d1f21;--muted:#5f6368;--line:#d9d9d4;--card:#ffffff;--pass:#1e7b3a;--fail:#b3261e;--warn:#9a6700;--idle:#5f6368;
--chip:#eef0ec}
@media (prefers-color-scheme: dark){:root:not([data-theme="light"]){--bg:#16181a;--fg:#e8e8e3;--muted:#a0a39f;--line:#33363a;--card:#1e2124;
--pass:#6cc58a;--fail:#f28b82;--warn:#e0b04c;--idle:#a0a39f;--chip:#2a2d31}}
:root[data-theme="dark"]{--bg:#16181a;--fg:#e8e8e3;--muted:#a0a39f;--line:#33363a;--card:#1e2124;--pass:#6cc58a;--fail:#f28b82;--warn:#e0b04c;
--idle:#a0a39f;--chip:#2a2d31}
body{background:var(--bg);color:var(--fg);font:14px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;margin:0;padding:16px}
main{max-width:1200px;margin:0 auto}h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 8px}p{margin:6px 0}
.muted{color:var(--muted)}.card{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:12px 14px;margin:12px 0}
.verdict{font-size:18px;font-weight:600}.s-pass{color:var(--pass)}.s-fail{color:var(--fail)}.s-incomplete,.s-not-proven,.s-not-run{color:var(--warn)}
.s-informative,.s-text-needed,.s-not-covered{color:var(--idle)}
.wrap{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:13px}th,td{border-bottom:1px solid var(--line);padding:5px 6px;
text-align:left;vertical-align:top}th{color:var(--muted);font-weight:600}td.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.chip{display:inline-block;background:var(--chip);border-radius:10px;padding:0 8px;font-size:12px}details{margin:4px 0}small{color:var(--muted)}
.warning{color:var(--warn);font-weight:700}
"""


def _fmt(x, unit: str = "") -> str:
    if x is None:
        return ""
    if isinstance(x, float):
        if not math.isfinite(x):
            return "inf" if x > 0 else "-inf"
        s = f"{x:.4g}" if abs(x) < 1e-3 or abs(x) >= 1e5 else f"{x:.4f}".rstrip("0").rstrip(".")
        return f"{s} {unit}".strip()
    return html.escape(str(x))


def _cls_name(status: str) -> str:
    return "s-" + status.replace(" ", "-")


def _html(rep: ComplianceReport) -> str:
    e, v = rep.pmd, rep.verdict
    esc = html.escape
    out = ["<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width, initial-scale=1'>",
           f"<title>{esc(e['name'])} compliance</title><style>{_CSS}</style></head><body><main>",
           f"<h1>{esc(e['name'])}: {esc(e['title'])}</h1>",
           f"<p class='muted'>{esc(e['document'])}, Clause {esc(e['clause'])} ({esc(e['family'])})"
           + (f", class {esc(str(e['class']))}" if e.get("class") else "")
           + (" &middot; <strong>draft</strong>: P802.3dj D3.3 is an unapproved draft, every value from it is draft" if e["status"] == "draft" else "")
           + f" &middot; made {esc(str(rep.made.get('date', '')))}, commit {esc(str(rep.made.get('commit') or 'unknown'))}, linkelf "
           f"{esc(str(rep.made.get('linkelf_version', '')))}</p>"]
    for n in e.get("notes", ()):
        out.append(f"<p class='muted'>{esc(n)}</p>")
    out.append(f"<div class='card'><div class='verdict {_cls_name(v.verdict)}'>{esc(v.verdict.upper())} <span class='muted'>"
               f"({esc(v.scope)})</span></div><p>{esc(v.text)}</p>")
    out.append("<div class='wrap'><table><tr><th>part</th><th>verdict</th><th>deciding rows</th></tr>")
    for part, pv in rep.parts.items():
        out.append(f"<tr><td>{esc(part)}</td><td class='{_cls_name(pv.verdict)}'>{esc(pv.verdict)}</td><td>{esc(', '.join(pv.deciding))}</td></tr>")
    out.append("</table></div>")
    counts = rep.counts()
    out.append("<p>" + " ".join(f"<span class='chip {_cls_name(s)}'>{esc(s)}: {n}</span>" for s, n in counts.items() if n) + "</p></div>")
    for part in PARTS:
        rows = [r for r in rep.rows if r.part == part]
        if not rows:
            continue
        out.append(f"<h2>{esc(part.capitalize())}</h2><div class='wrap'><table><tr><th>row</th><th>requirement</th><th>subclause, table</th>"
                   "<th>status</th><th>measured</th><th>limit</th><th>margin</th><th>source</th><th>evidence</th></tr>")
        for r in rows:
            where = ", ".join(x for x in (r.subclause, r.table) if x) + (f" <small>({esc(r.method)})</small>" if r.method else "")
            detail = []
            if r.why:
                detail.append(esc(r.why))
            if r.note:
                detail.append(esc(r.note))
            detail += [esc(n) for n in r.notes]
            if r.items:
                cells = "".join(f"<tr><td>{esc(i.label)}</td><td>{esc(i.quantity)}</td><td>{esc(i.bound)}</td><td class='num'>{_fmt(i.measured)}</td>"
                                f"<td class='num'>{_fmt(i.limit)}</td><td class='num'>{_fmt(i.margin)}</td><td>"
                                f"{'' if i.passed is None else ('pass' if i.passed else 'fail')}{'' if i.proven is not False else ' (not proven)'}"
                                f"{(' ' + esc(i.verdict)) if i.verdict else ''}{(' ' + esc(i.note)) if i.note else ''}</td></tr>" for i in r.items)
                detail.append(f"<details><summary>{len(r.items)} checks</summary><table><tr><th>label</th><th>quantity</th><th>bound</th>"
                              f"<th>measured</th><th>limit</th><th>margin</th><th>result</th></tr>{cells}</table></details>")
            out.append(f"<tr><td><strong>{esc(r.key)}</strong></td>"
                       f"<td>{esc(r.title)}{' <small>(informative)</small>' if r.requirement == 'informative' else ''}"
                       f"{''.join('<br><small>' + d + '</small>' for d in detail)}</td><td>{where}</td>"
                       f"<td class='{_cls_name(r.status)}'>{esc(r.status)}"
                       f"{('<br><small>found: ' + esc(r.outcome) + '</small>') if r.evidence is not None and r.outcome != r.status else ''}</td>"
                       f"<td class='num'>{_fmt(r.measured, r.unit)}</td><td class='num'>{_fmt(r.limit, r.unit)}"
                       f"{('<br><small>' + esc(r.limit_text) + '</small>') if r.limit_text else ''}</td><td class='num'>{_fmt(r.margin, r.unit)}</td>"
                       f"<td><small>{esc(r.source)}</small></td><td>{'' if r.evidence is None else '#' + str(r.evidence)}</td></tr>")
        out.append("</table></div>")
    out.append("<h2>Results</h2><div class='wrap'><table><tr><th>#</th><th>result</th><th>profile</th><th>engine</th><th>rows</th><th>provenance</th></tr>")
    for x in rep.evidence:
        prov = [f"commit {esc(x.commit or 'unknown')}", f"linkelf {esc(x.linkelf_version)}" if x.linkelf_version else ""]
        if x.reference_form:
            prov.append(f"<strong>COM in the reference implementation's form</strong> ({len(x._quirks)} registered switches, release "
                        f"{esc(x._quirks_reference)}), not the text's")
        if x.no_claim:
            prov.append("<strong>makes no compliance claim</strong>")
        prov += [f"override: {esc(o)}" for o in x.overrides] + [f"<strong class='warning'>warning: {esc(w)}</strong>" for w in x.warnings[:12]]
        out.append(f"<tr><td>{x.index}</td><td>{esc(x.type)}{(' ' + esc(x.label)) if x.label else ''}<br><small>{esc(x.builder)}</small>"
                   f"{('<br>verdict: ' + esc(x.verdict)) if x.verdict else ''}</td><td>{esc(x.profile)}{(' class ' + esc(x.cls)) if x.cls else ''}</td>"
                   f"<td>{esc(x.engine)}</td><td>{esc(', '.join(x.rows))}</td><td><small>{'<br>'.join(p for p in prov if p)}</small></td></tr>")
    out.append("</table></div><p class='muted'>Made by linkelf.system.compliance. Values are the builders' own, copied; a margin is positive "
               "inside its limit. Rows that wait for text or are not covered are listed and never counted.</p></main></body></html>")
    return "".join(out)


# ------------------------------------------------------------------ the compliance call

#: what a :func:`check_compliance` subject may hold, by key: what is under test, the test setups a receiver test runs against, and
#: declared values. A test reads only its own keys; a key it needs and the subject lacks leaves the test not run, and says so.
SUBJECT_KEYS = {
    "transmitter": "the transmitter under test, a Link (its characterization, equalizer, voltages, TDECQ, eye opening, transition time, "
                   "transmitter and RIN checks)",
    "transmitter_states": "the transmitter's equalizer states (TxEqualizerState), for the equalizer checks",
    "receiver": "the receiver under test, a Link (or what the receiver test's method takes for one)",
    "channel": "the channel or cable assembly, a two-port network or S-parameters (insertion loss; the channel's ERL)",
    "transmitter_reflection": "the transmitter's reflection at its test point (ERL)",
    "receiver_reflection": "the receiver's reflection at its test point (ERL; the receiver's difference ERL with the fixture)",
    "fixture": "the test fixture's S-parameters (the fixture check; the receiver's difference ERL)",
    "transmitter_rate": "the transmitter's signaling rate: a baud in Hz, or check_signaling_rate's keywords (baud_hz, offset_ppm)",
    "receiver_rate": "the receiver's signaling rate, as transmitter_rate",
    "sheet": "the clause's sheet as a configured link, or a mapping of them by the sheet table's name (a margin row)",
    "crosstalk_channels": "the cable assembly's channels by path (the crosstalk path check)",
    "common_mode": "the declared common-mode voltages, check_tx_common_mode's keywords",
    "transmitter_termination": "the output's declared termination, check_termination_mismatch's keywords",
    "receiver_termination": "the input's declared termination, as transmitter_termination",
    "transmitter_reflectance_db": "the transmitter's declared optical reflectance, dB",
    "receiver_reflectance_db": "the receiver's declared optical reflectance, dB",
    "optical_channel": "the optical channel, an OpticalChannel (cabling, link budget)",
    "optical_receiver": "the functional test's optical receiver, a Link",
    "optical_receiver_sensitivity_dbm": "that receiver's sensitivity, dBm OMA",
    "interference_calibrations": "the interference tolerance tests' noise calibrations (NoiseCalibration) by test name",
    "jitter_calibration": "the jitter tolerance test's calibration (JitterCalibration, or a mapping of them by case)",
    "amplitude_setup": "the amplitude tolerance test's setup (AmplitudeSetup)",
    "stressed_signal": "the stressed receiver test's signal (StressedSignal)",
    "sensitivity_signal": "the receiver sensitivity test's signal (SensitivitySignal)",
    "stressed_input_calibrations": "the stressed input test's calibrations (StressedInputCalibration) by case",
    "stressed_input_calibration": "a stressed input calibration the voltage tolerance test sends (optional)",
}


class ComplianceInputWarning(LinkElfWarning):
    """A test a PMD's list names was not run: the subject lacks an input it reads (:func:`check_compliance`)."""


@dataclass(frozen=True)
class ComplianceTest:
    """One test a PMD's list names, as :func:`check_compliance` runs it: ``method`` (the test method's name, as the list names it),
    ``builder`` (its qualified name), ``result`` (the result type the list takes), ``kind`` and ``profile`` (the builder profile it runs
    on), ``argument`` (what it is run for where the rows differ: a side, a device, a test, a test point; None for one run of the whole),
    ``rows`` (the keys of the rows it is evidence for), ``needs`` (the subject's keys it reads) and ``missing`` (those the subject
    lacks: the test is not run)."""

    method: str
    builder: str
    result: str
    kind: str
    profile: str | None
    argument: object
    rows: tuple
    needs: tuple
    missing: tuple = ()


def _engine_kw(engine) -> dict:
    return {} if engine is None else {"engine": engine}


def _rate_kw(value) -> dict:
    return dict(value) if isinstance(value, Mapping) else {"baud_hz": float(value)}


def _sheet_of(subject, table: str):
    s = subject["sheet"]
    return s[table] if isinstance(s, Mapping) else s


def _run_margin(t, subject, engine, opts):
    from linkelf.engines.base import GridSearch
    from linkelf.engines.statistical.engine import StatisticalEngine
    from linkelf.system.run import run_system

    kw = {"optimizer": GridSearch(), **opts}
    eng = kw.pop("engine", None) or StatisticalEngine()          # a margin row runs in the statistical engine
    return margin_run(run_system(_sheet_of(subject, t.profile), eng, **kw), t.profile)


def _call(builder: str):
    """The test method a list names, by its qualified name."""
    import importlib

    mod, name = builder.rsplit(".", 1)
    return getattr(importlib.import_module(mod), name)


def _device_input(t, s):
    return s["channel"] if t.argument in ("channel", "cable_assembly") else s[f"{t.argument}_reflection"]


#: the test methods by the result type a row names: (the field of the row's ``match`` that gives its argument; the subject's keys the
#: test reads, given its argument; how the method is called). The mapping is by test type, never by profile or clause.
_TESTS = {
    "TxCharacterizationRun": (None, lambda a: ("transmitter",),
                              lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "TxEqualizerRun": (None, lambda a: ("transmitter", "transmitter_states"),
                       lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, s["transmitter_states"], **_engine_kw(e), **o)),
    "TxVoltageRun": (None, lambda a: ("transmitter",),
                     lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "CommonModeCheck": (None, lambda a: ("common_mode",),
                        lambda t, s, e, o: _call(t.builder)(t.profile, **dict(s["common_mode"]), **o)),
    "RxDifferenceErl": (None, lambda a: ("fixture", "receiver_reflection"),
                        lambda t, s, e, o: _call(t.builder)(t.profile, s["fixture"], s["receiver_reflection"], **o)),
    "RateCheck": ("side", lambda a: (f"{a}_rate",),
                  lambda t, s, e, o: _call(t.builder)(t.profile, t.argument, **_rate_kw(s[f"{t.argument}_rate"]), **o)),
    "ErlCheck": ("device", lambda a: ("channel",) if a in ("channel", "cable_assembly") else (f"{a}_reflection",),
                 lambda t, s, e, o: _call(t.builder)(_device_input(t, s), t.profile, t.argument, **o)),
    "FixtureCheck": (None, lambda a: ("fixture",), lambda t, s, e, o: _call(t.builder)(s["fixture"], t.profile, **o)),
    "InsertionLossCheck": (None, lambda a: ("channel",), lambda t, s, e, o: _call(t.builder)(s["channel"], t.profile, **o)),
    "CrosstalkPathCheck": (None, lambda a: ("crosstalk_channels",),
                           lambda t, s, e, o: _call(t.builder)(s["crosstalk_channels"], t.profile, **o)),
    "MarginRun": (None, lambda a: ("sheet",), lambda t, s, e, o: _run_margin(t, s, e, o)),
    "InterferenceToleranceRun": ("test", lambda a: ("receiver", "interference_calibrations"),
                                 lambda t, s, e, o: _call(t.builder)(s["interference_calibrations"][t.argument], receiver=s["receiver"],
                                                                     **_engine_kw(e), **o)),
    "JitterToleranceRun": (None, lambda a: ("receiver", "jitter_calibration"),
                           lambda t, s, e, o: _call(t.builder)(s["jitter_calibration"], receiver=s["receiver"], **_engine_kw(e), **o)),
    "AmplitudeToleranceRun": (None, lambda a: ("receiver", "amplitude_setup"),
                              lambda t, s, e, o: _call(t.builder)(s["amplitude_setup"], receiver=s["receiver"], **_engine_kw(e), **o)),
    "TdecqRun": (None, lambda a: ("transmitter",), lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "TransmitterChecksRun": (None, lambda a: ("transmitter",),
                             lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "RinCheckRun": (None, lambda a: ("transmitter",), lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "FunctionalTestRun": (None, lambda a: ("transmitter", "optical_receiver", "optical_receiver_sensitivity_dbm"),
                          lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, s["optical_receiver"],
                                                              orx_sensitivity_dbm=s["optical_receiver_sensitivity_dbm"], **_engine_kw(e), **o)),
    "ReflectanceCheck": ("side", lambda a: (f"{a}_reflectance_db",),
                         lambda t, s, e, o: _call(t.builder)(t.profile, s[f"{t.argument}_reflectance_db"], **o)),
    "StressedRxRun": (None, lambda a: ("stressed_signal", "receiver"),
                      lambda t, s, e, o: _call(t.builder)(s["stressed_signal"], s["receiver"], **_engine_kw(e), **o)),
    "SensitivityRun": (None, lambda a: ("sensitivity_signal", "receiver"),
                       lambda t, s, e, o: _call(t.builder)(s["sensitivity_signal"], s["receiver"], **_engine_kw(e), **o)),
    "CablingCheck": (None, lambda a: ("optical_channel",), lambda t, s, e, o: _call(t.builder)(t.profile, s["optical_channel"], **o)),
    "LinkBudget": (None, lambda a: ("optical_channel",), lambda t, s, e, o: _call(t.builder)(t.profile, s["optical_channel"], **o)),
    "EyeOpeningRun": ("test_point", lambda a: ("transmitter",),
                      lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, test_point=t.argument, **_engine_kw(e), **o)),
    "TransitionTimeRun": (None, lambda a: ("transmitter",),
                          lambda t, s, e, o: _call(t.builder)(s["transmitter"], t.profile, **_engine_kw(e), **o)),
    "TerminationMismatchCheck": ("device", lambda a: (f"{a}_termination",),
                                 lambda t, s, e, o: _call(t.builder)(t.profile, t.argument, **dict(s[f"{t.argument}_termination"]), **o)),
    "VoltageToleranceRun": (None, lambda a: ("receiver",),
                            lambda t, s, e, o: _call(t.builder)(t.profile, s["receiver"], signal=s.get("stressed_input_calibration"),
                                                                **_engine_kw(e), **o)),
    "StressedInputCalibration": (None, lambda a: (), lambda t, s, e, o: _call(t.builder)(t.profile, **_engine_kw(e), **o)),
    "StressedInputRun": (None, lambda a: ("receiver", "stressed_input_calibrations"),
                         lambda t, s, e, o: _call(t.builder)(t.profile, s["stressed_input_calibrations"], s["receiver"], **_engine_kw(e),
                                                             **o)),
}


def _argument(rule, req, profile):
    """A row's argument by its test type's rule, from the row's ``match``; an ERL row's device the first its profile judges."""
    if rule is None:
        return None
    value = req.match.get(rule)
    if isinstance(value, (list, tuple)):
        if req.results[0] == "ErlCheck" and profile is not None:
            from linkelf.profiles.electrical_limits import erl_devices

            have = erl_devices(profile)
            return next((d for d in value if d in have), value[0])
        return value[0]
    return value


def compliance_tests(profile, subject: Mapping | None = None, *, cls: str | None = None) -> tuple:
    """The tests a PMD's list names, one :class:`ComplianceTest` per run :func:`check_compliance` would make on ``subject``.

    Every row in scope (built or to build) that names a test method and a result type the package has a method for gives a test;
    rows of one method, builder profile and argument share a run. Rows that wait for text, are not covered, or name no method give
    none: their status stays as :func:`compliance_report` gives it.

    Examples
    --------
    >>> tests = compliance_tests("802.3ck-KR", {"channel": object()})
    >>> [(t.method, t.argument, t.rows, t.missing) for t in tests if t.result == "RateCheck"]
    [('check_signaling_rate', 'transmitter', ('tx.rate',), ('transmitter_rate',)), ('check_signaling_rate', 'receiver', ('rx.rate',), ('receiver_rate',))]
    >>> next(t for t in tests if t.result == "MarginRun").rows
    ('ch.com',)
    """
    lst = profile if isinstance(profile, ComplianceList) else compliance_list(profile, cls=cls)
    subject = {} if subject is None else subject
    order, groups = [], {}
    for req in lst.rows:
        if req.standing not in IN_SCOPE or not req.builder or not req.results:
            continue
        result = next((r for r in req.results if r in _TESTS), None)
        if result is None:
            continue
        bp = builder_profile(lst, req.key)
        kind, name = bp if bp is not None else ("", None)
        rule, needs, _ = _TESTS[result]
        arg = _argument(rule, req, name)
        key = (req.builder, name, arg)
        if key not in groups:
            groups[key] = dict(method=req.builder.rsplit(".", 1)[1], builder=req.builder, result=result, kind=kind, profile=name,
                               argument=arg, rows=[], needs=tuple(needs(arg)))
            order.append(key)
        groups[key]["rows"].append(req.key)
    out = []
    for k in order:
        g = groups[k]
        missing = tuple(n for n in g["needs"] if subject.get(n) is None)
        if g["result"] == "InterferenceToleranceRun" and "interference_calibrations" not in missing \
                and g["argument"] not in subject["interference_calibrations"]:
            missing += (f"interference_calibrations[{g['argument']!r}]",)
        out.append(ComplianceTest(**{**g, "rows": tuple(g["rows"])}, missing=missing))
    return tuple(out)


def _run_tests(plan, subject: Mapping, engine=None, options: Mapping | None = None, refused: list | None = None) -> list:
    """The result of each :class:`ComplianceTest` of ``plan`` on ``subject``, in order. A test that refuses its input raises, or, where
    ``refused`` is a list, is left out and noted there as ``(test, the refusal's text)``."""
    options = {} if options is None else options
    results = []
    for t in plan:
        try:
            results.append(_TESTS[t.result][2](t, subject, engine, dict(options.get(t.method, {}))))
        except Exception as e:                              # noqa: BLE001  said with the test's name where the caller goes on past it
            if refused is None:
                raise
            refused.append((t, f"{type(e).__name__}: {e}"))
    return results


def check_compliance(profile, subject: Mapping, *, tests=None, engine=None, cls: str | None = None, options: Mapping | None = None,
                     commit: str | None = None, date: str | None = None) -> ComplianceReport:
    """Run the tests a PMD's list names on ``subject`` and give its compliance report.

    It reads the PMD's list (:func:`~linkelf.profiles.compliance.compliance_list`), runs each test the list names that the package has
    a test method for (:func:`compliance_tests`), through that method, on the builder profile the row's limit is read from
    (:func:`~linkelf.profiles.compliance.builder_profile`), and gives :func:`compliance_report` of the results: the report
    :func:`compliance_report` gives on the same results, to the bit. The test methods stay public, named by what they measure; this
    call holds no code per profile or per clause: a row reaches its method by its result type. A row whose clause requires COM keeps
    its row and its threshold, labelled as the clause labels it; its measured value is the statistical engine's ``margin_db`` on the
    clause's sheet (:func:`margin_run`).

    Parameters
    ----------
    profile : str or ComplianceList
        The PMD: a name of :func:`~linkelf.profiles.compliance.compliance_catalog`, any of its profiles' names, or its list.
    subject : mapping
        What is under test and the test setups, by the keys of :data:`SUBJECT_KEYS`: ``{"transmitter": tx_link, "channel":
        network, ...}``. A test reads only its own keys (:attr:`ComplianceTest.needs`); one whose input is missing is not run, its
        rows stay ``not run``, and a :class:`ComplianceInputWarning` names what it lacks. Nothing is guessed.
    tests : iterable of str, optional
        A subset, by the list's own names: a test method's name (``"run_tdecq"``) or a row's key (``"ch.il.il_26p56_max"``). Default
        every test.
    engine : Engine, optional
        Passed to every test method that takes one (the time-domain tests); default each method's own. A margin row runs in the
        statistical engine.
    cls : str, optional
        The PMD's class, as :func:`compliance_report` takes it.
    options : mapping, optional
        More keywords for a test method, by its name: ``{"run_tdecq": {"periods": 4}}``. A margin row's run takes its ``optimizer``
        here, under ``"run_system"`` (default :class:`~linkelf.engines.base.GridSearch` over every setting the sheet permits).
    commit, date : str, optional
        As :func:`compliance_report`.

    Returns
    -------
    ComplianceReport

    Raises
    ------
    ValueError
        A name in ``tests`` that is neither a test method nor a row the list's tests reach; anything :func:`compliance_report` refuses.

    Warns
    -----
    ComplianceInputWarning
        A test not run for an input the subject lacks.

    Examples
    --------
    >>> import warnings
    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter("ignore", ComplianceInputWarning)
    ...     rep = check_compliance("802.3ck-CR", {"transmitter_rate": {"baud_hz": 53.125e9, "offset_ppm": 20}}, tests=["tx.rate"])
    >>> rep.row("tx.rate").status, rep.row("tx.rate").margin, rep.row("rx.rate").status
    ('pass', 30.0, 'not run')
    """
    import warnings

    lst = profile if isinstance(profile, ComplianceList) else compliance_list(profile, cls=cls)
    plan = compliance_tests(lst, subject)
    if tests is not None:
        names = [str(x) for x in ([tests] if isinstance(tests, str) else tests)]
        known = {t.method for t in plan} | {k for t in plan for k in t.rows}
        unknown = [n for n in names if n not in known]
        if unknown:
            raise ValueError(f"{lst.name}'s list names no test or row {unknown}: its tests are {sorted({t.method for t in plan})}")
        plan = tuple(t for t in plan if t.method in names or any(k in names for k in t.rows))
    for t in plan:
        if t.missing:
            warnings.warn(ComplianceInputWarning(f"{t.method} for {', '.join(t.rows)} not run: the subject has no "
                                                 f"{', '.join(t.missing)}"), stacklevel=2)
    results = _run_tests([t for t in plan if not t.missing], subject, engine, options)
    return compliance_report(profile, results, cls=cls, commit=commit, date=date)
