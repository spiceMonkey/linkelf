"""Receiver sensitivity and the search for a receiver's lowest OMA as system measurements (IEEE Std 802.3-2022 121.8.9, 124.8.9,
140.7.12, 151.8.12; P802.3dj D3.3 180.9.14 to 183.9.14; and the stressed receiver sensitivity of 121.8.10 and its followers as a
lowest OMA).

A builder of the system catalog, beside :mod:`linkelf.system.stressed_rx`, from a stressed receiver profile
(:mod:`linkelf.profiles.stressed_rx`), which holds each clause's receive table:

**The conformance signal** (:func:`sensitivity_signal`, :func:`calibrate_sensitivity_signal`). The clauses test receiver
sensitivity with a transmitter followed by an attenuator, the limit set by the eye closure of that signal (140.7.12.2, 151.8.12,
180.9.14): SECQ of the transmitter for the equation form of 121.8.9, 124.8.9 and 140.7.12.1, TECQ for the two-piece form of the
other tables; both are TDECQ's measurement without the test fiber (:func:`~linkelf.system.tdecq.run_tdecq` with no corner), which
this builder reads once and calls TECQ. The drafts define the signal further, in the subclause itself: the Low-stressed Receiver
Sensitivity (LRS) conformance test signal, which meets the transmit table except for Table 180-18 (TECQ 1.4 to 1.8 dB, the extinction
ratio 4.5 to 5.5 dB, the transition time 4.5 to 6.5 ps, overshoot and undershoot at most 10 %, an ORL tolerance of 15.5 dB, the
aggressor lanes at most -15 dBm); LinkElf reads the LRS signal as the signal of x.9.14 (``sensitivity_signal`` ``"lrs"``), so its
TECQ is measured with the 15.5 dB return loss and checked against the table. The signal is a transmitter's link, or the stressed
source of Figure 121-8 with its sinusoidal jitter and interferer off (:func:`~linkelf.system.stressed_rx.source_link`; the Gaussian
noise as its settings give it, the transmitter's own). :func:`calibrate_sensitivity_signal` sets that source in this order: the
extinction ratio (the LRS range's middle, or the transmit table's minimum), the transition time by the low-pass filter (the LRS
range's middle; none for the 2022 clauses), the extinction ratio again, then the Gaussian noise so that TECQ is a target (the LRS
range's middle, 1.6 dB; for the 2022 clauses the knee of the limit, 1.4 dB): LinkElf's order and targets, the text giving
ranges only.

**The run at an OMA** (:func:`run_receiver_sensitivity`): the signal, an attenuator (``rs_voa``) that puts its OMA_outer at the
receiver at the OMA asked (by default the limit at the signal's eye closure: the compliance question), and the receiver under test,
judged as :func:`~linkelf.system.stressed_rx.run_stressed_receiver` judges it: the 2022 clauses by the BER of their x.1.1
(2.4e-4), the drafts by Annex 174A with either 174A.9.5 or 174A.9.6 and never 174A.9.7, precoding as the receiver requests. A short
run proves a fail and never a pass. A run of the drafts that is not failing is "not proven", with the
:class:`~linkelf.engines.timedomain.objective.Bler` objective's figure (the upper bound of the BLER by 174A.9.6) and the error ratio
of its histogram extrapolated as the NOTE of 180.9.14 and 180.9.15 suggests, labelled an estimate (:func:`~linkelf.system.stressed_rx.bler_figures`). The receiver sensitivity test has no aggressor lanes (the drafts hold them under
-15 dBm; the 2022 clauses name none).

**The search for the lowest OMA** (:func:`search_receiver_sensitivity` on the signal of x.9.14, :func:`search_stressed_sensitivity`
on the calibrated stressed signal): bisection on the attenuator (:func:`~linkelf.core.analysis.sensitivity.search_lowest_level`),
the clause's limit evaluated first when it is inside the bracket. The measured (stressed) receiver sensitivity is the lowest OMA at
which the receiver meets its error ratio (121.8.10, 180.9.14, 180.9.15):

- the 2022 clauses: the lowest OMA proven under the BER target, the highest proven over it, and the levels between that a run of
  ``max_symbols`` could not settle, each end to ``resolution_db``. A level not proven is run again, twice as long, up to
  ``max_symbols``;
- the drafts: the lowest OMA not proven failing, the highest proven failing, each with the ``Bler`` upper bound the
  search compares and the estimate where the histogram allows one; and where the estimates cross the BLER limit, interpolated in
  log10 between the two levels around it, labelled an estimate too. Never a pass. A level not proven is run longer only while its
  measured BLER and its histogram both read failing (a longer run can then prove the fail).

The search refuses a bracket that does not hold a change of verdict, and says what it spent: runs, symbols and seconds.
"""

from __future__ import annotations

import dataclasses
import math
import time
from dataclasses import dataclass, field
from typing import Callable, Mapping, Sequence

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.optical import OpticalAttenuator
from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.optical import signal_checks as S
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.analysis.sensitivity import LevelSearch, search_lowest_level
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import TECQ, Check
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import design_profile
from linkelf.profiles.error_ratio import error_ratio_arguments
from linkelf.profiles.stressed_rx import sensitivity_limit, stressed_rx_profile
from linkelf.profiles.tdecq import tdecq_profile
from linkelf.system.config import ConfiguredLink
from linkelf.system.stressed_rx import (_PATTERNS, StressedSignal, StressSettings, _capture, _drive_for_extinction, _join, _run_lanes,
                                        _solve, run_stressed_receiver, source_link, with_precoding)
from linkelf.system.tdecq import TdecqRun, run_tdecq

__all__ = ["SensitivitySignal", "SensitivityRun", "OmaSearch", "sensitivity_signal", "calibrate_sensitivity_signal",
           "sensitivity_receiver_link", "run_receiver_sensitivity", "search_receiver_sensitivity", "search_stressed_sensitivity"]

#: the attenuator of the receiver sensitivity test
VOA = "rs_voa"


def _profile(profile) -> Profile:
    p = stressed_rx_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "rx_sensitivity_oma_max" not in p.parameters:
        raise ProfileConflict("give a stressed receiver profile (linkelf.profiles.stressed_rx.stressed_rx_profile) or its name")
    return p


def _check(quantity, bound, limit, measured, margin, source, proven=True) -> Check:
    return Check(quantity, bound, float(limit), float(measured), float(margin), bool(margin >= 0), source, proven)


# ------------------------------------------------------------------------------------------------------------- the signal


@dataclass(frozen=True)
class SensitivitySignal:
    """The conformance signal of a receiver sensitivity test, measured (:func:`sensitivity_signal`).

    Attributes
    ----------
    profile : str
        The stressed receiver profile.
    link : Link
        The transmitter, its through path ending in the optical field.
    timebase : TimeBase
    tecq : TdecqRun
        :func:`~linkelf.system.tdecq.run_tdecq` without the test fiber: the signal's TECQ (SECQ of the transmitter for the equation
        form), its OMA_outer and its extinction ratio.
    quantities : mapping of str to float
        ``tecq_db``, ``oma_outer_dbm``, ``average_power_dbm``, ``extinction_ratio_db``, ``transition_time_ps``, and with a hit
        ratio ``overshoot_pct`` and ``undershoot_pct``.
    limit_dbm : float
        The receiver sensitivity limit at ``tecq_db`` (:func:`~linkelf.profiles.stressed_rx.sensitivity_limit`); NaN where the
        table does not define it.
    checks : tuple of Check
        The signal against the clause's conditions: TECQ within the range the limit is defined for; for the drafts' LRS signal,
        Table 180-18.
    verdict : str
        ``"conforms"`` when every check passed, else ``"does not conform"``.
    settings : StressSettings or None
        The stressed source's settings, when the signal is that source.
    steps, overrides, warnings : tuple
    """

    profile: str
    link: Link
    timebase: TimeBase
    tecq: TdecqRun
    quantities: Mapping[str, float]
    limit_dbm: float
    checks: tuple
    verdict: str
    settings: StressSettings | None = None
    steps: tuple = ()
    overrides: tuple = ()
    warnings: tuple = ()

    @property
    def tecq_db(self) -> float:
        return float(self.quantities["tecq_db"])


def _lrs(p: Profile):
    return p.value("lrs_exceptions") if p.value("sensitivity_signal") == "lrs" else None


def _signal_profile(p: Profile) -> Profile:
    """The TDECQ profile the signal's TECQ is measured by: the column's, with the LRS signal's ORL tolerance of Table 180-18 as
    the channel's return loss (the return loss TDECQ's channel takes is the ORL tolerance, 180.9.6.2)."""
    tp = tdecq_profile(str(p.value("tdecq_profile")))
    lrs = _lrs(p)
    if lrs is not None and float(lrs["orl_tolerance_max_db"]) != float(tp.value("channel_orl_db")):
        tp = tp.apply(design_profile("lrs_signal", values={"channel_orl_db": float(lrs["orl_tolerance_max_db"])},
                                     source=p.parameters["lrs_exceptions"].source))
    return tp


def _transmitter(source, tb: TimeBase) -> tuple[Link, StressSettings | None]:
    if isinstance(source, StressSettings):
        return source_link(source, tb, sj=False, si=False), source
    if isinstance(source, Link):
        last = source.blocks[source.through[-1]]
        if getattr(last, "output_domain", None) != "field":
            raise LinkError(f"the transmitter's last block {source.through[-1]!r} gives no optical field")
        return source, None
    raise TypeError("the signal's source is a transmitter's Link or the stressed source's StressSettings")


def sensitivity_signal(profile, source, *, samples_per_ui: int | None = None, engine=None, seed: int = 0,
                       stimulus: Stimulus | None = None, periods: int | None = None, settle_periods: int | None = None,
                       steps: Sequence = (), warnings: Sequence = ()) -> SensitivitySignal:
    """The conformance signal of a receiver sensitivity test, measured against its profile (module notes).

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile.
    source : Link or StressSettings
        The transmitter's link (its through path ending in the field), or the stressed source's settings, taken with its sinusoidal
        jitter and interferer off.
    samples_per_ui : int, optional
        Default the profile's (32); a Link's own timebase otherwise.
    engine : TimeDomainEngine, optional
    seed : int, default 0
    stimulus : Stimulus, optional
        The pattern TECQ is measured on; default the TDECQ profile's (SSPRQ), another recorded as an override.
    periods, settle_periods : int, optional
        As :func:`~linkelf.system.tdecq.run_tdecq`'s.
    steps, warnings : sequence
        What a calibration did, kept with the signal.

    Returns
    -------
    SensitivitySignal

    Raises
    ------
    ProfileConflict
        A profile that is not a stressed receiver profile.
    LinkError
        A transmitter that gives no field.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    tp = _signal_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    if isinstance(source, Link) and samples_per_ui is None:
        tb = next(b.timebase for b in source.blocks.values() if getattr(b, "timebase", None) is not None)
    else:
        tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=int(p.value("samples_per_ui") if samples_per_ui is None else samples_per_ui))
    link, settings = _transmitter(source, tb)
    overrides = []
    if tp.replaced:
        overrides.append(f"TECQ measured with the LRS signal's return loss, {p.value('lrs_exceptions')['orl_tolerance_max_db']:g} dB, "
                         f"in place of the TDECQ channel's ({p.parameters['lrs_exceptions'].source})")
    if stimulus is not None and stimulus.pattern.upper() != str(tp.value("tdecq_pattern")).upper():
        overrides.append(f"TECQ pattern {stimulus.pattern} in place of {tp.value('tdecq_pattern')}: no compliance claim")
    run = run_tdecq(link, tp, corners=(), tecq=True, stimulus=stimulus, seed=seed, engine=engine,
                    periods=int(tp.value("capture_periods") if periods is None else periods),
                    settle_periods=int(tp.value("settle_periods") if settle_periods is None else settle_periods))
    rep = run.values["tdecq"]
    cap = run.values["captures"][TECQ]
    q = {"tecq_db": float(rep.results[TECQ].tdecq_db), "oma_outer_dbm": float(rep.quantities["oma_outer_dbm"]),
         "average_power_dbm": float(rep.quantities["average_power_dbm"]),
         "extinction_ratio_db": float(rep.quantities["extinction_ratio_db"]),
         "transition_time_ps": float(S.transition_time(cap).time_ui * tb.ui_s * 1e12)}
    for k in ("overshoot_pct", "undershoot_pct"):
        if k in rep.quantities:
            q[k] = float(rep.quantities[k])
    form = p.value("rx_sensitivity_oma_max")
    top = float(form["ecq_max_db"])
    src = p.parameters["rx_sensitivity_oma_max"].source
    x = q["tecq_db"]
    chk = [_check("tecq_db", "max", top, x, top - x, f"{src}: the eye closure the limit is defined for")]
    lrs = _lrs(p)
    if lrs is not None:
        s_lrs = p.parameters["lrs_exceptions"].source
        for name, lo, hi in (("tecq_db", "tecq_min_db", "tecq_max_db"), ("extinction_ratio_db", "extinction_ratio_min_db",
                                                                          "extinction_ratio_max_db"),
                             ("transition_time_ps", "transition_time_min_ps", "transition_time_max_ps")):
            chk.append(_check(name, "min", lrs[lo], q[name], q[name] - float(lrs[lo]), s_lrs))
            chk.append(_check(name, "max", lrs[hi], q[name], float(lrs[hi]) - q[name], s_lrs))
        for name in ("overshoot_pct", "undershoot_pct"):
            lim = float(lrs["overshoot_undershoot_max_pct"])
            if name in q and np.isfinite(q[name]):
                chk.append(_check(name, "max", lim, q[name], lim - q[name], s_lrs))
            else:
                warnings = list(warnings) + [f"{name} not measured (the TDECQ profile has no hit ratio): Table 180-18's bound not checked"]
    limit = sensitivity_limit(p, x) if 0.0 <= x <= top else float("nan")
    verdict = "conforms" if all(c.passed for c in chk) else "does not conform"
    return SensitivitySignal(p.name, link, tb, run, q, float(limit), tuple(chk), verdict, settings, tuple(steps),
                             tuple(overrides) + tuple(p.replaced), tuple(warnings))


def calibrate_sensitivity_signal(profile, *, tecq_db: float | None = None, extinction_ratio_db: float | None = None,
                                 transition_time_ps: float | None = None, oma_headroom_db: float = 1.0, lane: int = 0,
                                 samples_per_ui: int | None = None, engine=None, seed: int = 0, periods: int | None = None,
                                 settle_periods: int | None = None, tecq_tolerance_db: float = 0.05,
                                 max_evals: int = 12) -> SensitivitySignal:
    """A receiver sensitivity conformance signal made from the stressed source with its sinusoidal jitter and interferer off
    (module notes): the extinction ratio, the transition time and TECQ set to targets, in that order.

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile.
    tecq_db : float, optional
        TECQ's target; default the LRS range's middle (1.6 dB, drafts), or the knee of the limit (2022 clauses).
    extinction_ratio_db : float, optional
        Default the LRS range's middle (5.0 dB), or the transmit table's minimum (``srs_er_min_db``).
    transition_time_ps : float, optional
        Default the LRS range's middle (5.5 ps); for the 2022 clauses no filter (the source's own edge).
    oma_headroom_db : float, default 1
        The source's OMA_outer above the receive table's maximum OMA, the room the attenuator works in.
    lane, samples_per_ui, engine, seed, periods, settle_periods, max_evals
        As :func:`~linkelf.system.stressed_rx.calibrate_stressed_signal`'s.
    tecq_tolerance_db : float, default 0.05
        TECQ within this of its target.

    Returns
    -------
    SensitivitySignal
        Its ``steps`` say what each step set and measured.

    Raises
    ------
    ValueError
        A TECQ target outside the range the limit is defined for (or, for an LRS signal, outside Table 180-18's), a lane the profile
        does not have.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    tp = _signal_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=int(p.value("samples_per_ui") if samples_per_ui is None else samples_per_ui))
    lrs = _lrs(p)
    form = p.value("rx_sensitivity_oma_max")
    tecq_t = float(tecq_db if tecq_db is not None else (0.5 * (lrs["tecq_min_db"] + lrs["tecq_max_db"]) if lrs else form["knee_db"]))
    lo, hi = (float(lrs["tecq_min_db"]), float(lrs["tecq_max_db"])) if lrs else (0.0, float(form["ecq_max_db"]))
    if not lo <= tecq_t <= hi:
        raise ValueError(f"{p.name}: a TECQ target of {tecq_t:g} dB is outside {lo:g} to {hi:g} dB "
                         f"({p.parameters['lrs_exceptions' if lrs else 'rx_sensitivity_oma_max'].source})")
    er_t = float(extinction_ratio_db if extinction_ratio_db is not None else
                 (0.5 * (lrs["extinction_ratio_min_db"] + lrs["extinction_ratio_max_db"]) if lrs else p.value("srs_er_min_db")))
    tt_t = transition_time_ps if transition_time_ps is not None else (
        0.5 * (lrs["transition_time_min_ps"] + lrs["transition_time_max_ps"]) if lrs else None)
    lanes = tp.value("lane_wavelengths_nm")
    if not 0 <= int(lane) < len(lanes):
        raise ValueError(f"lane {lane}: the profile has lanes 0 to {len(lanes) - 1}")
    lam = 0.5 * (float(lanes[int(lane)][0]) + float(lanes[int(lane)][1]))
    periods = int(tp.value("capture_periods") if periods is None else periods)
    settle = int(tp.value("settle_periods") if settle_periods is None else settle_periods)
    pattern = Stimulus(str(tp.value("tdecq_pattern")))
    kw = dict(engine=engine, seed=seed, pattern=pattern, periods=periods, settle=settle)
    ratio = 10 ** (er_t / 10)
    drive = (ratio - 1) / (ratio + 1)
    power = float(p.value("receive_oma_max_dbm")) + float(oma_headroom_db) - 10 * np.log10(drive)
    st = StressSettings(drive, None, 0.0, 0.0, float(p.value("si_frequency_default_hz")), 0.0, float(p.value("sj_default_hz")),
                        float(power), lam, float(p.value("noise_band_baud")) * baud)
    steps, warnings = [], []

    def clean(s):
        return _capture(source_link(s, tb, sj=False, si=False, noise=False), tp, **kw)

    def er_of(c):
        p3, p0 = T.outer_levels(c)
        return float(10 * np.log10(p3 / p0))

    def set_er(s, label):
        er = er_of(clean(s))
        for _ in range(4):
            if abs(er - er_t) <= float(p.value("er_tolerance_db")) / 2:
                break
            s = dataclasses.replace(s, drive_v=_drive_for_extinction(s.drive_v, er, er_t))
            er = er_of(clean(s))
        steps.append({"step": label, "set": {"drive_v": s.drive_v}, "measured": {"extinction_ratio_db": er}})
        return s

    st = set_er(st, "extinction ratio")
    if tt_t is not None:
        ui_ps = 1e12 / baud

        def tt_of(bw):
            return S.transition_time(clean(dataclasses.replace(st, lpf_bw_hz=bw))).time_ui * ui_ps

        tt0 = S.transition_time(clean(st)).time_ui * ui_ps
        if tt0 > float(tt_t):
            raise ValueError(f"{p.name}: with no filter the source's transition time is {tt0:.2f} ps, above the target {float(tt_t):g} ps")
        bw, neg, n = _solve(lambda b: -tt_of(b), 0.25 * baud, 0.5 * baud, -float(tt_t), float(p.value("transition_tolerance_ps")) / 2,
                            max_evals=max_evals, limit=8.0 * baud, log=True)
        st = dataclasses.replace(st, lpf_bw_hz=float(bw))
        steps.append({"step": "low-pass filter", "set": {"lpf_bw_hz": bw}, "measured": {"transition_time_ps": -neg,
                                                                                        "without_filter_ps": tt0}, "evaluations": n})
        st = set_er(st, "extinction ratio again, with the filter")

    def tecq_of(sigma):
        s = dataclasses.replace(st, noise_rms_v=float(sigma))
        r = run_tdecq(source_link(s, tb, sj=False, si=False), tp, corners=(), tecq=True, periods=periods, settle_periods=settle,
                      seed=seed, engine=engine)
        return float(r.values["tdecq"].results[TECQ].tdecq_db)

    t0 = tecq_of(0.0)
    if t0 >= tecq_t - tecq_tolerance_db:
        sigma, got, n = 0.0, t0, 1
        if t0 > tecq_t + tecq_tolerance_db:
            warnings.append(f"TECQ without noise is {t0:.3f} dB, above the target {tecq_t:g} dB: no noise is added")
    else:
        room = (1.0 - st.drive_v) / 5.0 - 1e-6
        sigma, got, n = _solve(tecq_of, 0.0, min(0.01 * st.drive_v, room), tecq_t, tecq_tolerance_db, max_evals=max_evals, limit=room)
    st = dataclasses.replace(st, noise_rms_v=float(sigma))
    steps.append({"step": "noise for TECQ", "set": {"noise_rms_v": sigma}, "measured": {"tecq_db": got, "without_noise": t0},
                  "evaluations": n + 1})
    return sensitivity_signal(p, st, samples_per_ui=tb.samples_per_ui, engine=engine, seed=seed, periods=periods,
                              settle_periods=settle, steps=steps, warnings=warnings)


# ------------------------------------------------------------------------------------------------------------- the run


@dataclass(frozen=True)
class SensitivityRun(Result):
    """What :func:`run_receiver_sensitivity` gives: a :class:`~linkelf.engines.base.Result` with the link it ran.

    ``values``: ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"``) at ``oma_dbm``, ``family``, ``limit_dbm`` and ``tecq_db``
    (the signal's), ``at_limit`` (the OMA is the limit: the verdict answers the compliance question), ``voa_db``, ``precoding``,
    ``pattern``, ``symbols``, ``decided`` and ``sent``, ``held`` and ``needed``; the BER family's ``ber`` and ``ber_check``; the BLER
    family's ``error_ratio``, ``pmd``, ``bler_upper``, ``bler_limit``, ``estimate`` and ``estimate_note``, all per
    lane (one lane).

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


def _receiver(rx, oma_dbm: float, voa_db: float) -> Link:
    """The receiver under test at an OMA: a Link as it is, or a callable's link for ``(oma_dbm, voa_db)`` (a receiver whose gain
    control the user models by the level it receives)."""
    out = rx(oma_dbm, voa_db) if callable(rx) and not isinstance(rx, Link) else rx
    if not isinstance(out, Link):
        raise TypeError("the receiver under test is a Link, or a callable (oma_dbm, voa_db) giving one")
    return out


def sensitivity_receiver_link(signal: SensitivitySignal, rx: Link, *, voa_db: float, precoding: bool | None = None) -> Link:
    """The link of a receiver sensitivity test: the signal's transmitter, an attenuator (``rs_voa``) and the receiver under test.

    Raises
    ------
    LinkError
        A receiver that does not start on the field or does not end in a decision; names taken twice.
    ValueError
        A negative attenuation.
    """
    first, end = rx.blocks[rx.through[0]], rx.blocks[rx.through[-1]]
    if getattr(first, "input_domain", None) != "field":
        raise LinkError(f"the receiver's first block {rx.through[0]!r} does not take the optical field: start it with a photodetector")
    if "symbols" not in getattr(end, "observables", ()):
        raise LinkError(f"the receiver's last block {rx.through[-1]!r} makes no decision: end it with a decision block")
    if not float(voa_db) >= 0:
        raise ValueError(f"the attenuator attenuates: voa_db is 0 or more, not {voa_db!r}")
    link = _join(signal.link, [OpticalAttenuator(VOA, float(voa_db))], rx)
    return link if precoding is None else with_precoding(link, precoding)


def _stimulus(p: Profile, stimulus: Stimulus | None, key: str, overrides: list) -> Stimulus:
    name = str(p.value(key))
    if stimulus is None:
        if name not in _PATTERNS:
            raise ProfileConflict(f"{p.name}: the test pattern is {name!r} ({p.parameters[key].source}), which this builder does not "
                                  "generate: give a stimulus (the run then makes no compliance claim)")
        return _PATTERNS[name]
    if (stimulus.pattern.upper(), stimulus.convention) != (name.upper(), "802.3"):
        overrides.append(f"pattern {stimulus.pattern} in place of the profile's {name}: no compliance claim")
    return stimulus


def _allocation(p: Profile, pmd: str | None):
    if str(p.value("family")) != "bler":
        return None, None
    pmds = list(p.value("error_ratio_pmds"))
    pmd = pmds[0] if pmd is None else pmd
    if pmd not in pmds:
        raise ProfileConflict(f"{p.name}: no PMD {pmd!r}; it has {pmds}")
    return error_ratio_arguments(str(p.value("error_ratio_profile")), pmd), pmd


def run_receiver_sensitivity(signal: SensitivitySignal, rx, *, oma_dbm: float | None = None, pmd: str | None = None,
                             precoding: bool | None = None, n_symbols: int = 100_000, stimulus: Stimulus | None = None,
                             tx_profiles=(), engine=None, seed: int = 0, mode: str | None = None,
                             skip_ui: int | None = None) -> SensitivityRun:
    """The receiver sensitivity test of a receiver at one OMA, through the time-domain engine (module notes).

    Parameters
    ----------
    signal : SensitivitySignal
        The conformance signal (:func:`sensitivity_signal`, :func:`calibrate_sensitivity_signal`).
    rx : Link or callable
        The receiver under test: its through path from a block that takes the field to one that decides; or ``rx(oma_dbm, voa_db)``
        giving it for the level it receives.
    oma_dbm : float, optional
        OMA_outer at the receiver; default the limit at the signal's eye closure (the compliance question).
    pmd : str, optional
        The PMD under test, for the BLER family's p; default the profile's first.
    precoding : bool, optional
        Both ends precoded (the drafts, when the receiver requests it); None: the links as they are.
    n_symbols : int, default 100,000
    stimulus : Stimulus, optional
        Default the profile's ``sensitivity_test_pattern``; for Clauses 182 and 183 (PRBS31 through the Inner FEC), give one (no
        compliance claim then).
    tx_profiles, engine, seed, mode, skip_ui
        As :func:`~linkelf.system.stressed_rx.run_stressed_receiver`'s.

    Returns
    -------
    SensitivityRun

    Raises
    ------
    ProfileConflict
        Precoding asked of a clause that has none; a PMD not in the profile; a pattern this builder does not generate and no stimulus.
    ValueError
        An OMA above the signal's own; no OMA given for a signal whose eye closure is outside the limit's range.
    LinkError
        As :func:`sensitivity_receiver_link`.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(signal.profile)
    engine = TimeDomainEngine() if engine is None else engine
    if precoding and p.value("precoding") == "none":
        raise ProfileConflict(f"{p.name}: its receiver tests have no precoding ({p.parameters['precoding'].source})")
    if oma_dbm is None and not np.isfinite(signal.limit_dbm):
        raise ValueError(f"the signal's TECQ, {signal.tecq_db:.3f} dB, is outside the range the limit is defined for: give oma_dbm")
    oma = float(signal.limit_dbm if oma_dbm is None else oma_dbm)
    voa = float(signal.quantities["oma_outer_dbm"]) - oma
    if voa < 0:
        raise ValueError(f"the signal's OMA is {signal.quantities['oma_outer_dbm']:.2f} dBm: it cannot give {oma:g} dBm")
    overrides, warnings = list(signal.overrides), list(signal.warnings)
    if signal.verdict != "conforms":
        warnings.append("the conformance signal does not meet its conditions (its checks): no compliance claim")
    stim = _stimulus(p, stimulus, "sensitivity_test_pattern", overrides)
    er_args, pmd = _allocation(p, pmd)
    link = sensitivity_receiver_link(signal, _receiver(rx, oma, voa), voa_db=voa, precoding=precoding)
    out, links, prov, run_warnings = _run_lanes(p, [link], er_args=er_args, stimulus=stim, n_symbols=n_symbols, tx_profiles=tx_profiles,
                                                engine=engine, seed=seed, mode=mode, skip_ui=skip_ui)
    at_limit = bool(np.isfinite(signal.limit_dbm) and abs(oma - signal.limit_dbm) < 1e-9)
    out = {"family": str(p.value("family")), "oma_dbm": oma, "limit_dbm": float(signal.limit_dbm), "tecq_db": signal.tecq_db,
           "at_limit": at_limit, "voa_db": voa, "precoding": precoding, "pattern": stim.pattern, "symbols": int(n_symbols), **out}
    if pmd is not None:
        out["pmd"] = pmd
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles),
                                     warnings=tuple(warnings + run_warnings), overrides=prov.overrides + tuple(overrides),
                                     methods=prov.methods + (("receiver_sensitivity", str(p.parameters["sensitivity_signal"].source)),))
    return SensitivityRun(values=out, budget={}, provenance=provenance, links=links)


# ------------------------------------------------------------------------------------------------------------- the search


@dataclass(frozen=True)
class OmaSearch:
    """What a search for a receiver's lowest OMA found (:func:`search_receiver_sensitivity`, :func:`search_stressed_sensitivity`).

    Attributes
    ----------
    profile, family, test : str
        ``test``: ``"receiver sensitivity"`` or ``"stressed receiver sensitivity"``.
    goal : str
        ``"pass"`` (the BER family) or ``"not_failing"`` (the BLER family).
    resolution_db : float
    lowest_pass_dbm : float or None
        The lowest OMA proven passing (the BER family): the measured sensitivity, to the resolution.
    highest_fail_dbm : float
        The highest OMA proven failing.
    lowest_not_failing_dbm : float
        The lowest OMA not proven failing; for the BLER family the search's answer, which is not a pass.
    interval_dbm : tuple
        Where the verdict changes.
    limit_dbm : float
        The clause's limit (the receiver sensitivity at the signal's eye closure; the stressed receiver sensitivity of the table).
    at_limit : str or None
        The verdict of the run at the limit (the compliance question), None when the limit is outside the bracket.
    verdict : str
        Against the limit: the run at the limit's verdict; when the limit is outside the bracket, ``"pass"`` for a proven pass at or
        under it, ``"fail"`` for a proven fail at or over it; for the BLER family never ``"pass"``.
    points : tuple of dict
        Per evaluation, in order: ``oma_dbm``, ``verdict``, ``runs``, ``symbols``, and the figures (``ber``, ``bits``,
        ``bit_errors``; or ``bler_upper``, ``bler_lower``, ``bler``, ``estimate`` with its label).
    estimate_crossing_dbm : float or None
        BLER family: where the estimates cross the BLER limit, interpolated: an estimate, never a verdict.
    estimate_note : str
    monotone : bool
        The verdicts by OMA fall into fails, then levels not proven, then passes.
    settled : bool
    spent : mapping
        ``evaluations``, ``runs``, ``symbols``, ``seconds``.
    search : LevelSearch
        The core search's result (levels in dBm).
    overrides, warnings : tuple
    """

    profile: str
    family: str
    test: str
    goal: str
    resolution_db: float
    lowest_pass_dbm: float | None
    highest_fail_dbm: float
    lowest_not_failing_dbm: float
    interval_dbm: tuple
    limit_dbm: float
    at_limit: str | None
    verdict: str
    points: tuple
    estimate_crossing_dbm: float | None
    estimate_note: str
    monotone: bool
    settled: bool
    spent: Mapping[str, float]
    search: LevelSearch
    overrides: tuple = ()
    warnings: tuple = ()


def _estimate_info(est) -> dict | None:
    if est is None:
        return None
    h = est.histogram
    return {"label": est.label, "bler": float(est.bler), "bler_under_limit": bool(est.bler_under_limit),
            "under_mask": bool(est.under_mask), "fit_k": list(h.fit_k), "fit_counts": list(h.fit_counts), "slope": float(h.slope),
            "intercept": float(h.intercept), "slope_not_increasing": h.slope_not_increasing}


def _classify(values) -> str:
    """A run's verdict as the search takes it. The BER family: the run's. The BLER family: a fail when the run proves one (both
    methods); a pass only when the run proves one, by the :class:`~linkelf.engines.timedomain.objective.Bler` objective's figure,
    the upper bound of the BLER, under the limit (174A.9.6) or the mask proven met (174A.9.5); else not proven. An estimate never
    enters."""
    if values["family"] != "bler":
        return values["verdict"]
    if values["verdict"] == "fail":
        return "fail"
    rep = values["error_ratio"][0]
    if values["bler_upper"][0] < values["bler_limit"] or rep.verdicts["mask"] == "pass":
        return "pass"
    return "not proven"


def _looks_failing(values) -> bool:
    """A BLER run not yet proven failing whose measured BLER and histogram both read failing: a longer run can prove the fail."""
    lane = values["error_ratio"][0].lanes[0]
    return lane.bler >= values["bler_limit"] and not all(b.passed for b in lane.mask)


def _search(p: Profile, test: str, run_at: Callable, low_dbm, high_dbm, *, limit_dbm, resolution_db, n_symbols, max_symbols,
            max_evaluations, overrides, warnings) -> OmaSearch:
    family = str(p.value("family"))
    goal = "pass" if family == "ber" else "not_failing"
    n0 = int(n_symbols)
    top = n0 if max_symbols is None else int(max_symbols)
    if top < n0:
        raise ValueError(f"max_symbols ({top}) is at least n_symbols ({n0})")
    runs_seen = []

    def evaluate(oma):
        n, runs, symbols, t0 = n0, 0, 0, time.perf_counter()
        while True:
            r = run_at(oma, n)
            runs += 1
            symbols += n
            v = r.values
            verdict = _classify(v)
            if verdict != "not proven" or n >= top or (family == "bler" and not _looks_failing(v)):
                break
            n = min(2 * n, top)
        info = {"oma_dbm": float(oma), "verdict": verdict, "runs": runs, "symbols": symbols, "n_symbols": n,
                "seconds": time.perf_counter() - t0, "voa_db": float(v["voa_db"])}
        if family == "ber":
            c = v["ber_check"][0]
            info.update(ber=float(v["ber"][0]), bits=int(v["held"][0]), bit_errors=int(round(c.measured * v["held"][0])),
                        proven=bool(c.proven), bits_needed=int(v["needed"][0]))
        else:
            rep = v["error_ratio"][0]
            lane = rep.lanes[0]
            info.update(bler_upper=float(v["bler_upper"][0]), bler_lower=float(lane.bler_bounds[0]), bler=float(lane.bler),
                        bler_limit=float(v["bler_limit"]), mask=rep.verdicts["mask"], per_lane=rep.verdicts["per_lane"],
                        test_blocks=int(rep.blocks), counts=lane.counts.tolist(), estimate=_estimate_info(v["estimate"][0]),
                        estimate_note=str(v["estimate_note"][0]))
        runs_seen.append(r)
        return verdict, info

    seeds = (limit_dbm,) if np.isfinite(limit_dbm) and float(low_dbm) < limit_dbm < float(high_dbm) else ()
    res = search_lowest_level(evaluate, low_dbm, high_dbm, resolution=resolution_db, goal=goal, seed_levels=seeds,
                              max_evaluations=max_evaluations)
    points = tuple(dict(pt.info) for pt in res.points)
    at_limit = next((pt.verdict for pt in res.points if seeds and pt.level == seeds[0]), None)
    if at_limit is not None:
        verdict = at_limit
    elif goal == "pass" and res.lowest_pass is not None and res.lowest_pass <= limit_dbm:
        verdict = "pass"
    elif res.highest_fail >= limit_dbm:
        verdict = "fail"
    else:
        verdict = "not proven"
    crossing, note = None, "no estimate: the BER family is judged by its target"
    if family == "bler":
        crossing, note = _estimate_crossing(points)
    for r in runs_seen:
        warnings = list(warnings) + [w for w in r.provenance.warnings if w not in warnings]
    spent = {"evaluations": res.evaluations, "runs": int(res.spent.get("runs", 0)), "symbols": int(res.spent.get("symbols", 0)),
             "seconds": float(res.seconds)}
    return OmaSearch(p.name, family, test, goal, float(resolution_db), res.lowest_pass, res.highest_fail, res.lowest_not_failing,
                     tuple(res.interval), float(limit_dbm), at_limit, verdict, points, crossing, note, res.monotone, res.settled,
                     spent, res, tuple(overrides), tuple(warnings))


def _estimate_crossing(points) -> tuple[float | None, str]:
    """Where the estimated BLER crosses the limit, interpolated in log10 BLER against OMA between the evaluated levels around it."""
    est = sorted((pt["oma_dbm"], pt["estimate"]["bler"], pt["bler_limit"]) for pt in points if pt.get("estimate"))
    label = E.ESTIMATE_LABEL
    if len(est) < 2:
        return None, f"no crossing: {len(est)} level(s) with an estimate ({label})"
    for (x0, b0, lim), (x1, b1, _) in zip(est, est[1:]):
        if b0 >= lim > b1 and b0 > 0 and b1 > 0:
            y0, y1, yl = math.log10(b0), math.log10(b1), math.log10(lim)
            return float(x0 + (yl - y0) * (x1 - x0) / (y1 - y0)), f"{label}; interpolated between {x0:.3f} and {x1:.3f} dBm"
    return None, f"no crossing between the levels with an estimate ({label})"


def _bracket(low_dbm, high_dbm, limit_dbm, resolution_db):
    lo = float(limit_dbm) - 3.0 if low_dbm is None else float(low_dbm)
    hi = float(limit_dbm) + 3.0 if high_dbm is None else float(high_dbm)
    if not (np.isfinite(lo) and np.isfinite(hi)):
        raise ValueError("give low_dbm and high_dbm: the signal has no limit to centre a bracket on")
    return lo, hi


def search_receiver_sensitivity(signal: SensitivitySignal, rx, *, low_dbm: float | None = None, high_dbm: float | None = None,
                                resolution_db: float = 0.1, n_symbols: int = 100_000, max_symbols: int | None = None,
                                pmd: str | None = None, precoding: bool | None = None, stimulus: Stimulus | None = None,
                                tx_profiles=(), engine=None, seed: int = 0, mode: str | None = None, skip_ui: int | None = None,
                                max_evaluations: int = 30) -> OmaSearch:
    """The measured receiver sensitivity: the lowest OMA at which the receiver meets its error ratio, on the conformance signal
    of x.9.14 (module notes; 140.7.12.2, 151.8.12, 180.9.14).

    Parameters
    ----------
    signal : SensitivitySignal
    rx : Link or callable
        As :func:`run_receiver_sensitivity`'s.
    low_dbm, high_dbm : float, optional
        The bracket of OMAs; default 3 dB either side of the limit.
    resolution_db : float, default 0.1
    n_symbols : int, default 100,000
        Each level's first run.
    max_symbols : int, optional
        A level not proven runs again twice as long, up to this; default 16 times ``n_symbols`` for the BER family and
        ``n_symbols`` (no longer runs) for the BLER family.
    pmd, precoding, stimulus, tx_profiles, engine, seed, mode, skip_ui
        As :func:`run_receiver_sensitivity`'s; every level runs with the same seed.
    max_evaluations : int, default 30

    Returns
    -------
    OmaSearch

    Raises
    ------
    ValueError
        A bracket that holds no change of verdict (each end's verdict said); ``max_symbols`` below ``n_symbols``; as
        :func:`run_receiver_sensitivity`.
    """
    p = _profile(signal.profile)
    lo, hi = _bracket(low_dbm, high_dbm, signal.limit_dbm, resolution_db)
    if max_symbols is None:
        max_symbols = 16 * int(n_symbols) if p.value("family") == "ber" else int(n_symbols)

    def run_at(oma, n):
        return run_receiver_sensitivity(signal, rx, oma_dbm=oma, pmd=pmd, precoding=precoding, n_symbols=n, stimulus=stimulus,
                                        tx_profiles=tx_profiles, engine=engine, seed=seed, mode=mode, skip_ui=skip_ui)

    return _search(p, "receiver sensitivity", run_at, lo, hi, limit_dbm=float(signal.limit_dbm), resolution_db=resolution_db,
                   n_symbols=n_symbols, max_symbols=max_symbols, max_evaluations=max_evaluations, overrides=signal.overrides,
                   warnings=signal.warnings)


def search_stressed_sensitivity(signal: StressedSignal, rx, *, low_dbm: float | None = None, high_dbm: float | None = None,
                                resolution_db: float = 0.1, n_symbols: int = 100_000, max_symbols: int | None = None,
                                pmd: str | None = None, sj_hz: float | None = None, precoding: bool | None = None,
                                aggressors: Sequence = (), stimulus: Stimulus | None = None, tx_profiles=(), engine=None,
                                seed: int = 0, mode: str | None = None, skip_ui: int | None = None,
                                max_evaluations: int = 30) -> OmaSearch:
    """The measured stressed receiver sensitivity: the lowest OMA at which the receiver meets its error ratio with the calibrated
    stressed signal (IEEE Std 802.3-2022 121.8.10 and its followers; P802.3dj D3.3 180.9.15 to 183.9.15), by
    :func:`~linkelf.system.stressed_rx.run_stressed_receiver` at each OMA (module notes).

    Parameters
    ----------
    signal : StressedSignal
        The calibrated conformance signal (:func:`~linkelf.system.stressed_rx.calibrate_stressed_signal`).
    rx : Link or callable
        One lane's receiver, or ``rx(oma_dbm, voa_db)`` giving it.
    low_dbm, high_dbm : float, optional
        Default 3 dB either side of the table's stressed receiver sensitivity.
    resolution_db, n_symbols, max_symbols, max_evaluations
        As :func:`search_receiver_sensitivity`'s.
    pmd, sj_hz, precoding, aggressors, stimulus, tx_profiles, engine, seed, mode, skip_ui
        As :func:`~linkelf.system.stressed_rx.run_stressed_receiver`'s; every level runs with the same seed.

    Returns
    -------
    OmaSearch
        Its limit is the table's stressed receiver sensitivity.

    Raises
    ------
    ValueError
        As :func:`search_receiver_sensitivity`.
    """
    p = stressed_rx_profile(signal.profile)
    limit = float(p.value("srs_oma_max_dbm"))
    lo, hi = _bracket(low_dbm, high_dbm, limit, resolution_db)
    if max_symbols is None:
        max_symbols = 16 * int(n_symbols) if p.value("family") == "ber" else int(n_symbols)
    src_oma = float(signal.quantities["oma_outer_dbm"])

    def run_at(oma, n):
        return run_stressed_receiver(signal, _receiver(rx, oma, src_oma - oma), oma_dbm=oma, pmd=pmd, sj_hz=sj_hz, precoding=precoding,
                                     aggressors=aggressors, n_symbols=n, stimulus=stimulus, tx_profiles=tx_profiles, engine=engine,
                                     seed=seed, mode=mode, skip_ui=skip_ui)

    return _search(p, "stressed receiver sensitivity", run_at, lo, hi, limit_dbm=limit, resolution_db=resolution_db,
                   n_symbols=n_symbols, max_symbols=max_symbols, max_evaluations=max_evaluations, overrides=signal.overrides,
                   warnings=signal.warnings)
