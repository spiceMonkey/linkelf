"""The transmit equalizer's checks as a system measurement: a transmitter's states, each run by the time-domain engine and its
normalized coefficients read through the linear fit, judged by a profile's presets, initial conditions, step sizes and
coefficient ranges.

A test set does not read a transmitter's registers. It captures the waveform in each state, fits the linear fit pulse
(85.8.3.3.5) and computes the normalized coefficients against the pulse at preset 1 (802.3ck-2022 162.9.4.1.1, P802.3dj D3.3
179.9.4.2.1). So does :func:`run_tx_equalizer_checks`: each state is the transmitter in that state (a Link, or the settings that
put ``tx`` there, typically its FFE's taps after a request), captured at the test point through the test system's response
(:func:`~linkelf.system.tx_characterization.observation_link`), fitted
(:func:`~linkelf.system.tx_characterization.fit_captures`) and its coefficients computed
(:func:`~linkelf.core.analysis.tx_characterization.tx_equalizer_coefficients`); the checks
(:func:`~linkelf.core.analysis.tx_equalizer.judge_states`) read those coefficients, never the block's taps. A transmitter whose
taps do not do what they say (a table that is not its taps, an output that rescales them) is judged by what it does.

r(k) is the fit of the first state whose request is preset 1, or ``reference``: the preset-1 link of
:func:`~linkelf.system.tx_characterization.preset1_link` (``"preset 1"``), captures, a fit or r(k) itself.

What is not modelled: the training function's request protocol (the coefficient update state diagram of Clause 136 or Annex
178B: ic_req, coef_sel, coef_req and the status replies). The measurement needs only the states: each state carries the request
that led to it and the device's status as the caller gives them (:class:`TxEqualizerState`), and a range condition's limit
state is the one the caller labels with it.

``measurement_allowance`` (LinkElf's option, not the clauses'; default 0, the text as written) widens the step-size,
coefficient-range and sum checks by a measurement allowance, never the initial conditions
(:func:`~linkelf.core.analysis.tx_equalizer.judge_states`).
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis import tx_equalizer as E
from linkelf.engines.base import Result
from linkelf.profiles.base import ProfileConflict
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system import tx_characterization as T

__all__ = ["TxEqualizerState", "TxEqualizerChecks", "TxEqualizerRun", "equalizer_rules", "judge_equalizer_captures",
           "run_tx_equalizer_checks"]


@dataclass(frozen=True)
class TxEqualizerState:
    """One state of the transmitter under test.

    ``request``: what put it there, an initial condition's name (``"preset 2"``, ``"OUT_OF_SYNC"``, ``"INITIALIZE"``),
    ``"increment"``, ``"decrement"`` or ``"hold"``; ``state``: the transmitter in it, a Link or a mapping of settings for
    :meth:`Link.with_settings <linkelf.blocks.link.Link.with_settings>` (``{"tx.ffe_taps": (...)}``); ``tap``: coef_sel of an
    increment or decrement; ``status``: the device's reply, ``"updated"`` or ``"at_limit"``; ``condition``: the range condition
    (e.g. ``"c(1)"``) whose limit state this is; ``label``.
    """

    request: str
    state: object
    tap: int | None = None
    status: str = "updated"
    condition: str | None = None
    label: str = ""


@dataclass(frozen=True)
class TxEqualizerChecks:
    """What :func:`judge_equalizer_captures` finds: ``verdict`` (the
    :class:`~linkelf.core.analysis.tx_equalizer.EqualizerVerdict`), ``states`` (the measured
    :class:`~linkelf.core.analysis.tx_equalizer.CoefficientState` of each), ``coefficients`` (each state's
    :class:`~linkelf.core.analysis.tx_characterization.TxCoefficients`), ``fits``, ``reference_fit`` and ``rules``."""

    verdict: E.EqualizerVerdict
    states: tuple
    coefficients: tuple
    fits: tuple
    reference_fit: X.PeriodicLinearFit
    rules: E.EqualizerRules

    @property
    def passed(self) -> bool | None:
        return self.verdict.passed


@dataclass(frozen=True)
class TxEqualizerRun(Result):
    """What :func:`run_tx_equalizer_checks` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``checks`` (the
    :class:`TxEqualizerChecks`), ``captures`` (per state), ``reference_captures`` (when r(k) was run apart), ``block_taps`` (the
    taps each state's transmitter block holds, for comparison only: None where there is no single PamTransmitter) and
    ``periods``; ``links``: each state's configured link by its label, and ``"preset 1"`` when run apart."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


def equalizer_rules(profile) -> E.EqualizerRules:
    """A profile's numbers for the checks: its taps, its initial conditions (``initial_conditions``, then ``presets``; preset 1
    with no tolerance, the reference of the normalized coefficients: Table 162-12 and Table 179-8, footnote a), the step bounds
    and range conditions (``tx_equalizer``).

    Raises
    ------
    ProfileConflict
        A profile with no equalizer checks (Annex 120D).

    Examples
    --------
    >>> r = equalizer_rules("802.3ck-2022-162-CR")
    >>> [(c.name, c.tolerance) for c in r.initial_conditions][:3], r.step_min, r.step_max, r.sum_max
    ([('OUT_OF_SYNC', None), ('preset 1', None), ('preset 2', 0.0125)], 0.005, 0.025, None)
    >>> [(c.name, c.bound, c.value) for c in r.ranges][:2]
    [('c(1)', 'max', -0.2), ('c(0)', 'max', 0.5)]
    >>> equalizer_rules("P802.3dj-D3.3-179-CR-HN").sum_max
    1
    """
    p = T._profile(profile)
    eq = p.value("tx_equalizer")
    if eq is None:
        raise ProfileConflict(f"{p.name}: no transmit equalizer checks ({p.parameters['tx_equalizer'].source})")
    rows = []
    ic = p.value("initial_conditions") or {"values": {}, "tolerance": None}
    for name, vals in ic["values"].items():
        rows.append(E.InitialCondition(name, tuple(float(v) for v in vals), ic["tolerance"]))
    pr = p.value("presets") or {"values": {}, "tolerance": None}
    for name, vals in pr["values"].items():
        tol = None if " ".join(name.lower().split()) == "preset 1" else pr["tolerance"]
        rows.append(E.InitialCondition(name, tuple(float(v) for v in vals), tol))
    ranges = tuple(E.RangeCondition(int(r["target"]), r["bound"], float(r["value"]), tuple(int(t) for t in r["zero"]),
                                    tuple(int(t) for t in r["at_minimum"]), tuple(int(t) for t in r["at_maximum"]))
                   for r in eq["ranges"])
    return E.EqualizerRules(tuple(int(t) for t in p.value("tx_taps")), tuple(rows), float(eq["step_min"]), float(eq["step_max"]),
                            float(eq["others_max"]), ranges, eq["sum_abs_max"])


def _is_preset1(request) -> bool:
    return " ".join(str(request).lower().split()) == "preset 1"


def _reference_fit(reference, p, like: X.PeriodicLinearFit | None) -> X.PeriodicLinearFit:
    if isinstance(reference, X.PeriodicLinearFit):
        return reference
    if isinstance(reference, T.TxCapture) or (isinstance(reference, (list, tuple)) and reference
                                              and isinstance(reference[0], T.TxCapture)):
        return T.fit_captures(reference, p)
    r = np.asarray(reference, dtype=float).ravel()
    if like is None or r.size != like.pulse.size:
        raise ValueError(f"r(k) has {r.size} samples, the fits' pulses {None if like is None else like.pulse.size}")
    return like._replace(pulse=r, offset=np.zeros_like(like.offset), error=np.zeros(0))


def judge_equalizer_captures(states, captures, profile, *, reference=None, reference_tolerance=None,
                             measurement_allowance=0.0) -> TxEqualizerChecks:
    """The checks on captures of each state (measured waveforms, or a run's captures).

    Parameters
    ----------
    states : sequence of TxEqualizerState
        Their requests, taps, statuses and conditions (``state`` is not read here).
    captures : sequence
        For each state, its TxCapture or captures (the profile's ``fit_pattern``).
    profile : Profile or str
    reference : TxCapture, sequence of TxCapture, PeriodicLinearFit or array_like, optional
        r(k); None: the fit of the first state whose request is preset 1.
    reference_tolerance : float, optional
        A tolerance for the initial conditions with none (preset 1, OUT_OF_SYNC): LinkElf's option
        (:func:`~linkelf.core.analysis.tx_equalizer.initial_condition_check`).
    measurement_allowance : float, default 0
        A measurement allowance on the step-size, coefficient-range and sum checks, never on the initial conditions: LinkElf's
        option, not the clauses' (0: the text as written;
        :func:`~linkelf.core.analysis.tx_equalizer.judge_states`). Each check reports its margin as measured and the allowance.

    Returns
    -------
    TxEqualizerChecks

    Raises
    ------
    ValueError, ProfileConflict
        No states, or not one capture per state; no preset-1 state and no reference; a profile with no checks; a negative or
        non-finite allowance.
    """
    p = T._profile(profile)
    rules = equalizer_rules(p)
    seq = list(states)
    caps = list(captures)
    if not seq or len(caps) != len(seq):
        raise ValueError(f"give one capture (or captures) per state: {len(seq)} states, {len(caps)} captures")
    fits = tuple(T.fit_captures(c, p) for c in caps)
    if reference is None:
        first = next((i for i, s in enumerate(seq) if _is_preset1(s.request)), None)
        if first is None:
            raise ValueError("no state is preset 1: give r(k) (reference=), or a preset-1 state")
        r_fit = fits[first]
    else:
        r_fit = _reference_fit(reference, p, fits[0])
    measured, coefs = [], []
    for s, f in zip(seq, fits):
        if f.pulse.size != r_fit.pulse.size or f.samples_per_ui != r_fit.samples_per_ui:
            raise ValueError("a state's fit and the preset-1 fit differ in M or N_p")
        c = X.tx_equalizer_coefficients(f.pulse, r_fit.pulse, f.samples_per_ui, taps=rules.taps)
        coefs.append(c)
        measured.append(E.CoefficientState(c.coefficients, s.request, s.tap, s.status, s.condition, s.label))
    verdict = E.judge_states(measured, rules, reference_tolerance=reference_tolerance, measurement_allowance=measurement_allowance)
    return TxEqualizerChecks(verdict, tuple(measured), tuple(coefs), fits, r_fit, rules)


def _block_taps(link: Link):
    found = [link.blocks[n] for n in link.through if isinstance(link.blocks[n], PamTransmitter)]
    if len(found) != 1:
        return None
    b = found[0]
    return tuple(float(x) for x in np.asarray(b.ffe.taps if b.ffe is not None else b.ffe_taps, dtype=float).ravel())


def run_tx_equalizer_checks(tx: Link, profile, states, *, tx_profiles=(), engine=None, reference=None, periods=None, captures=None,
                            settle_periods=None, seed=0, reference_tolerance=None, measurement_allowance=0.0) -> TxEqualizerRun:
    """A transmitter's equalizer judged state by state through the time-domain engine (162.9.4.1.3 to 162.9.4.1.5, 179.9.4.2.3 to
    179.9.4.2.5).

    Parameters
    ----------
    tx : Link
        The transmitter, its last block the test point (as :func:`~linkelf.system.tx_characterization.run_tx_characterization`).
    profile : Profile or str
        A transmitter characterization profile with equalizer checks (Clauses 162, 163, 178, 179).
    states : sequence of TxEqualizerState
        In the order the requests were made; a step is judged against the state before it.
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the transmitter's levels).
    engine : TimeDomainEngine, optional
    reference : {"preset 1"}, TxCapture, PeriodicLinearFit, array_like or None
        r(k): None, the first preset-1 state (or, with none, the preset-1 link); ``"preset 1"``, the preset-1 link
        (:func:`~linkelf.system.tx_characterization.preset1_link`) run apart; otherwise as :func:`judge_equalizer_captures`.
    periods, captures, settle_periods : int, optional
        Repetitions kept per capture, runs per state, repetitions run first; default the profile's choices.
    seed : int, default 0
    reference_tolerance : float, optional
    measurement_allowance : float, default 0
        As :func:`judge_equalizer_captures` (LinkElf's option, not the clauses'; 0: the text as written).

    Returns
    -------
    TxEqualizerRun

    Raises
    ------
    ValueError, LinkError, ProfileConflict
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = T._profile(profile)
    equalizer_rules(p)                                          # refuses a profile with no checks before any run
    E._allowance(measurement_allowance)                         # and a negative or non-finite allowance
    engine = TimeDomainEngine() if engine is None else engine
    periods = int(p.value("capture_periods") if periods is None else periods)
    n_caps = int(p.value("captures") if captures is None else captures)
    settle = int(p.value("settle_periods") if settle_periods is None else settle_periods)
    if periods < 1 or n_caps < 1 or settle < 1:
        raise ValueError("periods, captures and settle_periods are at least 1")
    seq = list(states)
    if not seq:
        raise ValueError("give at least one state")
    baud = float(p.value("baud_gbd")) * 1e9
    fit_pattern = str(p.value("fit_pattern")).upper()
    links, caps, taps, warnings, prov = {}, [], [], [], None
    for n, s in enumerate(seq):
        if not isinstance(s, TxEqualizerState):
            raise ValueError(f"state {n} is a TxEqualizerState, not {type(s).__name__}")
        link = T.at_setting(tx, s.state, f"state {n}")
        conf = configure(T.observation_link(link, p), *tx_profiles)
        key = s.label or f"state {n}: {s.request}"
        if key in links:
            raise ValueError(f"two states are labelled {key!r}: give each its own label")
        links[key] = conf
        c, w, pv = T._captures_of(engine, conf, fit_pattern, p, periods, settle, n_caps, seed, baud)
        caps.append(c)
        taps.append(_block_taps(link))
        warnings += w
        prov = prov or pv
    ref_caps = None
    ref = reference
    if isinstance(reference, str) or (reference is None and not any(_is_preset1(s.request) for s in seq)):
        if isinstance(reference, str) and not _is_preset1(reference):
            raise ValueError(f"reference is 'preset 1', captures, a fit or r(k); not {reference!r}")
        rconf = configure(T.observation_link(T.preset1_link(tx, p), p), *tx_profiles)
        links["preset 1"] = rconf
        ref_caps, w, _ = T._captures_of(engine, rconf, fit_pattern, p, periods, settle, n_caps, seed, baud)
        warnings += w
        ref = ref_caps
    checks = judge_equalizer_captures(seq, caps, p, reference=ref, reference_tolerance=reference_tolerance,
                                      measurement_allowance=measurement_allowance)
    values = {"checks": checks, "captures": tuple(caps), "reference_captures": ref_caps, "block_taps": tuple(taps),
              "periods": periods}
    methods = (("measurement", "tx_equalizer_checks"), ("cru_corner_mhz", str(p.value("cru_corner_mhz"))))
    prov = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings),
                               overrides=prov.overrides + tuple(p.replaced), methods=prov.methods + methods)
    return TxEqualizerRun(values=values, budget={}, provenance=prov, links=links)
