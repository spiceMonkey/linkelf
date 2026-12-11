"""Receiver jitter tolerance and amplitude tolerance profiles: what each electrical PMD clause's two tests take beyond the jitter
tolerance cases (:mod:`linkelf.profiles.jtol`) and the interference tolerance test (:mod:`linkelf.profiles.rx_interference`),
as data.

One profile per clause (``profiles/data/rx_jitter_amplitude.json``), named as its interference tolerance profile:

========================== ========================================= ===================== ===================== ================ =========
name                       interfaces                                jitter tolerance      calibration           amplitude        status
========================== ========================================= ===================== ===================== ================ =========
``802.3ck-2022-162-CR``    100GBASE-CR1, 200GBASE-CR2, 400GBASE-CR4  162.9.5.4, Test 2     COM >= 3 dB per case  1200 mV pk-pk    published
``802.3ck-2022-163-KR``    100GBASE-KR1, 200GBASE-KR2, 400GBASE-KR4  163.9.3.6, Test 2     COM >= 3 dB, Case F   none             published
``P802.3dj-D3.3-178-KR``   200GBASE-KR1 to 1.6TBASE-KR8              178.9.3.5, Test H     noise at Case G       v_f 0.5 V        draft
``P802.3dj-D3.3-179-CR``   200GBASE-CR1 to 1.6TBASE-CR8              179.9.5.4, Test H     noise at Case G       v_f 0.5 V        draft
``802.3ck-2022-120F-C2C``  100GAUI-1 to 400GAUI-4 C2C (and           120F.3.2.5, Test 2    COM >= 3 dB, Case F   none             published
                           800GAUI-8, 1.6TAUI-16 C2C by the draft)
``P802.3dj-D3.3-176C-C2C`` 200GAUI-1 to 1.6TAUI-8 C2C                176C.6.4.6, Test H    noise at Case G       v_f 0.5 V        draft
``P802.3dj-D3.3-176D-C2M`` -host: 200GAUI-1 to 1.6TAUI-8 C2M,        176D.8.13, host test; noise at Case G       v_f 0.5 V        draft
                           the host's input; -module: the module's   Test H
========================== ========================================= ===================== ===================== ================ =========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- ``interference_profile``: the clause's interference tolerance profile, whose test channels, COM table and exceptions,
  transmitter numbers and error criterion both tests reuse;
- jitter tolerance: ``jtol_subclause``, ``jtol_cases`` (a name of :func:`~linkelf.profiles.jtol.jtol_catalog`; the cases are
  :func:`jitter_cases`), ``jtol_test`` (the interference tolerance test whose channel is used), ``jtol_noise`` (whether the
  broadband noise is added), ``jtol_calibration`` (``"com_each_case"``: the COM with no noise at least ``jtol_com_min_db`` with
  each case's jitter-stressed transmitter; ``"com_at_case"``: the same once, at ``jtol_calibration_case``; ``"noise_at_case"``:
  the noise calibrated once at ``jtol_calibration_case`` and kept for every case), ``jtol_test_point`` (where the jitter's
  amplitude is set), ``jtol_precoding``, ``jtol_pattern`` (the clause's test pattern, or the patterns it allows joined by "or")
  and ``jtol_run_pattern`` (what a run sends: PRBS31Q, as the interference tolerance profiles' ``pattern`` and ``run_pattern``);
- amplitude tolerance: ``amplitude_subclause``, ``amplitude_kind`` (``"peak_to_peak"``: a transmitter at the clause's
  peak-to-peak voltage, ``amplitude_mv``; ``"steady_state"``: the largest steady-state voltage tolerated, at least
  ``amplitude_vf_v``; None: the clause has no such test), ``amplitude_measurement``, ``amplitude_channel`` (the minimum-loss
  cable assembly of an electrical limits profile, :mod:`linkelf.profiles.electrical_limits`, or a test of the interference
  tolerance test), ``amplitude_noise``, ``amplitude_pk_pk_max_v`` and ``amplitude_vf_max_v`` (the pattern generator's limits),
  ``amplitude_training``, ``amplitude_precoding``, ``amplitude_search`` (whether the clause defines the tolerance as the
  largest level tolerated), ``amplitude_pattern`` and ``amplitude_run_pattern`` (as the jitter tolerance's; None where the clause
  has no such test);
- LinkElf's run rules: ``min_periods`` (a jitter case's verdict counts whole periods of its jitter) and ``max_offset_ui``;
  ``document``, ``clause``, ``interfaces``, ``status``, ``standard``.

P802.3dj D3.3 is an unapproved draft: its profiles have status ``"draft"``. :mod:`linkelf.system.rx_jitter_tolerance` and
:mod:`linkelf.system.rx_amplitude_tolerance` run a profile.

Annex 176D's amplitude tolerance (176D.8.14) names no test channel: the input signal is applied at TP4a (the host) or TP1 (the
module) through the compliance boards; read as the host test's channel and Test L, the mated boards, with no noise.

**The patterns**. Each test follows its clause's interference tolerance procedure and so its pattern: Clause 162's
scrambled idle encoded by FEC (162.9.5.4.2 by 162.9.5.3, Table 162-16; IEEE Std 802.3-2022 119.2.4.9), with no alternative, so a
run's PRBS31Q makes no compliance claim. 162.9.5.2 names no pattern for the amplitude tolerance; its FEC symbol error ratio is counted
on an FEC-encoded signal and no alternative is permitted, so it is read as Table 162-16's (LinkElf's reading).
Clauses 163 and 120F allow PRBS31Q with bit error ratio testing (163.9.3.5 j), 120F.3.2.4 i)); the draft's jitter tolerance tests
send scrambled idle or PRBS31Q (178, 176C) or PRBS31Q (179, 176D), and its amplitude tolerance tests measure the BLER by 174A.9
(PRBS31 or PRBS31Q in the PMA) or 174A.11 (scrambled idle in the PCS). The builders' rule is
:func:`~linkelf.system.rx_interference.pattern_overrides`.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
import json
from typing import NamedTuple

from linkelf.profiles.base import Parameter, Profile, ProfileConflict
from linkelf.profiles.jtol import JtolCases, standard_jtol_mask

__all__ = ["JTOL_CALIBRATIONS", "AMPLITUDE_KINDS", "TEST_POINTS", "RxJitterAmplitudeEntry", "JitterCase", "rx_jitter_amplitude_catalog",
           "rx_jitter_amplitude_profile", "jitter_cases", "jitter_case", "amplitude_volts"]

#: how a clause calibrates its jitter tolerance test channel
JTOL_CALIBRATIONS = ("com_each_case", "com_at_case", "noise_at_case")
#: what a clause's amplitude tolerance sets (None: the clause has no such test)
AMPLITUDE_KINDS = ("peak_to_peak", "steady_state")
#: where a clause sets the jitter's amplitude
TEST_POINTS = ("tx_test_reference", "tp0v")


@dataclass(frozen=True)
class RxJitterAmplitudeEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    interfaces: tuple[str, ...]
    status: str                            #: "published" or "draft"


class JitterCase(NamedTuple):
    """One jitter tolerance case: ``label`` (``"A"`` ...), ``f_hz``, ``amplitude_pp_ui`` (peak to peak, UI) and ``source`` (the
    table)."""

    label: str
    f_hz: float
    amplitude_pp_ui: float
    source: str

    @property
    def peak_ui(self) -> float:
        """Half the peak-to-peak amplitude: a sinusoid's peak."""
        return 0.5 * self.amplitude_pp_ui


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "rx_jitter_amplitude.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def rx_jitter_amplitude_catalog() -> dict[str, RxJitterAmplitudeEntry]:
    """Every receiver jitter and amplitude tolerance profile, by name.

    Examples
    --------
    >>> c = rx_jitter_amplitude_catalog()
    >>> sorted(c)[:3], c["P802.3dj-D3.3-179-CR"].status, c["P802.3dj-D3.3-176C-C2C"].clause
    (['802.3ck-2022-120F-C2C', '802.3ck-2022-162-CR', '802.3ck-2022-163-KR'], 'draft', '176C')
    """
    return {p["name"]: RxJitterAmplitudeEntry(p["name"], p["title"], p["document"], p["clause"], tuple(p["interfaces"]), p["status"])
            for p in _data()["profiles"]}


def rx_jitter_amplitude_profile(name: str) -> Profile:
    """The profile ``name``: a standard profile whose parameters carry the clause's values and their sources.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.
    ProfileConflict
        A profile whose data is not consistent (an unknown calibration, kind or test point; a calibration at a case without
        its case, or a case that is not one of the table's; a test without its pattern and run pattern, or a pattern for a test
        the clause does not have).

    Examples
    --------
    >>> p = rx_jitter_amplitude_profile("802.3ck-2022-163-KR")
    >>> p.value("jtol_calibration"), p.value("jtol_calibration_case"), p.value("amplitude_kind")
    ('com_at_case', 'F', None)
    >>> rx_jitter_amplitude_profile("P802.3dj-D3.3-178-KR").value("amplitude_vf_v")
    0.5
    >>> p = rx_jitter_amplitude_profile("802.3ck-2022-162-CR")
    >>> p.value("jtol_pattern"), p.value("jtol_run_pattern")
    ('scrambled idle encoded by FEC', 'PRBS31Q')
    """
    entries = {p["name"]: p for p in _data()["profiles"]}
    if name not in entries:
        raise KeyError(f"no receiver jitter and amplitude tolerance profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    where = f"{e['document']} Clause {e['clause']}"
    params["document"] = Parameter("document", e["document"], "", where)
    params["clause"] = Parameter("clause", e["clause"], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    params["status"] = Parameter("status", e["status"], "", where)
    params["standard"] = Parameter("standard", where + (" (unapproved draft)" if e["status"] == "draft" else ""), "", where)
    p = Profile(name, "standard", params)
    _check(p)
    return p


def _check(p: Profile) -> None:
    cal = p.value("jtol_calibration")
    if cal not in JTOL_CALIBRATIONS:
        raise ProfileConflict(f"{p.name}: jtol_calibration is one of {JTOL_CALIBRATIONS}, not {cal!r}")
    case = p.value("jtol_calibration_case")
    if (cal == "com_each_case") != (case is None):
        raise ProfileConflict(f"{p.name}: a calibration at one case names it (jtol_calibration_case), one per case names none")
    if case is not None and case not in standard_jtol_mask(str(p.value("jtol_cases"))).labels:
        raise ProfileConflict(f"{p.name}: the calibration case {case!r} is not one of the table's")
    if p.value("jtol_test_point") not in TEST_POINTS:
        raise ProfileConflict(f"{p.name}: jtol_test_point is one of {TEST_POINTS}, not {p.value('jtol_test_point')!r}")
    if cal in ("com_each_case", "com_at_case") and p.value("jtol_com_min_db") is None:
        raise ProfileConflict(f"{p.name}: a COM calibration needs jtol_com_min_db")
    kind = p.value("amplitude_kind")
    if kind is not None and kind not in AMPLITUDE_KINDS:
        raise ProfileConflict(f"{p.name}: amplitude_kind is one of {AMPLITUDE_KINDS} or None, not {kind!r}")
    for test, held in (("jtol", True), ("amplitude", kind is not None)):
        got = [p.value(f"{test}_{k}") if f"{test}_{k}" in p.parameters else None for k in ("pattern", "run_pattern")]
        if held and not all(isinstance(x, str) and x for x in got):
            raise ProfileConflict(f"{p.name}: the {test} tolerance test names its pattern and the pattern a run sends "
                                  f"({test}_pattern, {test}_run_pattern)")
        if not held and any(x is not None for x in got):
            raise ProfileConflict(f"{p.name}: a clause with no {test} tolerance test names no pattern for it")


def _profile(profile) -> Profile:
    p = rx_jitter_amplitude_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "jtol_cases" not in p.parameters or "amplitude_kind" not in p.parameters:
        raise ProfileConflict("give a receiver jitter and amplitude tolerance profile (linkelf.profiles.rx_jitter_amplitude) or its name")
    return p


def jitter_cases(profile) -> tuple[JitterCase, ...]:
    """A clause's jitter tolerance cases, lowest frequency first (the table of its ``jtol_cases``).

    Examples
    --------
    >>> [(c.label, c.f_hz, c.amplitude_pp_ui) for c in jitter_cases("P802.3dj-D3.3-179-CR")][:2]
    [('A', 40000.0, 5.0), ('B', 133300.0, 1.5)]
    >>> len(jitter_cases("802.3ck-2022-163-KR")), jitter_cases("802.3ck-2022-163-KR")[-1].label
    (6, 'F')
    """
    p = _profile(profile)
    m = standard_jtol_mask(str(p.value("jtol_cases")))
    if not isinstance(m, JtolCases):
        raise ProfileConflict(f"{p.name}: {p.value('jtol_cases')} is a mask of ranges, not of cases")
    return tuple(JitterCase(lab, f, a, m.source) for lab, f, a in zip(m.labels, m.f_hz, m.case_ui))


def jitter_case(profile, label) -> JitterCase:
    """The case ``label`` of a clause's table (a :class:`JitterCase` given is checked against it).

    Raises
    ------
    ProfileConflict
        A label the table does not have, or a case whose frequency or amplitude is not the table's: the clauses state a
        requirement at their cases only, and nothing between them.

    Examples
    --------
    >>> jitter_case("802.3ck-2022-162-CR", "C")
    JitterCase(label='C', f_hz=1333000.0, amplitude_pp_ui=0.15, source='IEEE Std 802.3ck-2022 162.9.5.4, Table 162-17')
    """
    p = _profile(profile)
    cases = {c.label: c for c in jitter_cases(p)}
    if isinstance(label, JitterCase):
        known = cases.get(label.label)
        if known is None or (known.f_hz, known.amplitude_pp_ui) != (label.f_hz, label.amplitude_pp_ui):
            raise ProfileConflict(f"{p.name}: {label} is not a case of the table ({sorted(cases)}): the clause states its requirement at "
                                  "the cases only")
        return known
    if label not in cases:
        raise ProfileConflict(f"{p.name}: no jitter tolerance case {label!r}; the table has {sorted(cases)} (the clause states nothing "
                              "between its cases)")
    return cases[label]


def amplitude_volts(profile) -> float:
    """The amplitude a clause's amplitude tolerance test is about, in V: the peak-to-peak voltage (from ``amplitude_mv``) or the
    steady-state voltage v_f (``amplitude_vf_v``).

    Raises
    ------
    ProfileConflict
        A clause with no amplitude tolerance test.

    Examples
    --------
    >>> amplitude_volts("802.3ck-2022-162-CR"), amplitude_volts("P802.3dj-D3.3-179-CR")
    (1.2, 0.5)
    """
    p = _profile(profile)
    kind = p.value("amplitude_kind")
    if kind is None:
        raise ProfileConflict(f"{p.name}: the clause has no amplitude tolerance test ({p.parameters['amplitude_kind'].source})")
    if kind == "peak_to_peak":
        return float(p.value("amplitude_mv")) / 1000.0
    return float(p.value("amplitude_vf_v"))
