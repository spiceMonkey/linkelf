"""Analyses of a configured link beyond its run: the walk's bit error ratio, a time-domain run's error bursts, an optical link's
receiver sensitivity and power margin, and a link's own jitter transfer and tolerance through its clock recovery.

Each takes any link that has what it needs and says what is missing otherwise. Where the link was configured with a design profile
(one that carries a builder, :func:`~linkelf.system.build.build_link`), the profile's own target, search and receiver are used: the
settings its search finds, how its receiver follows a change of the received power, and the received power from its launch and
losses.

- :func:`walk_ber`: the bit error ratio of a two-level link at its sampling instant, from a walk
  (:func:`~linkelf.engines.statistical.walk.walk`), with the transmitter's jitter read as the pulses move (:func:`moved_jitter`);
- :func:`error_bursts`: the bursts of a time-domain run's errors;
- :func:`optical_sensitivity`: the receiver's sensitivity (the received optical modulation amplitude, OMA, and average power at which
  the bit error ratio is the target) and the power margin (the extra optical loss before the photodiode that takes the link there).
  Named apart from the stressed receiver sensitivity of an optical PMD's test (:mod:`~linkelf.system.rx_sensitivity`), which judges
  a receiver under a clause's stressed signal: this one is the link's own, at its own target;
- :func:`link_jitter_transfer` and :func:`link_jitter_tolerance`: the link's clock recovery as each engine takes it, a sinusoid on
  the transmitter. Named apart from a clause's jitter tolerance test (:func:`~linkelf.system.rx_jitter_tolerance.run_jitter_tolerance`,
  its stressed signal and its mask) and from a loop's transfer function
  (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`): the mask, where none is given, is the profile's ``jtol_mask``.
"""

from __future__ import annotations

import dataclasses
import math
import warnings
from typing import Mapping, NamedTuple

import numpy as np
from scipy.special import ndtr, ndtri

from linkelf.blocks.link import Link
from linkelf.blocks.receiver import ClockRecovery, DecisionFeedback, Sampler
from linkelf.blocks.transmitter import JitterDoubleCountWarning
from linkelf.core.operators import distributions as P
from linkelf.core.types import Stimulus
from linkelf.system.config import ConfiguredLink, at_settings

__all__ = ["walk_ber", "moved_jitter", "error_bursts", "optical_sensitivity", "JitterTransfer", "link_jitter_transfer",
           "link_jitter_tolerance"]

#: the received power's search: the Q factor within this fraction of the target's, at most this many steps after the first
_Q_RTOL, _POWER_WALKS = 1e-3, 10
#: the loop's settings that are design values of its block, not knobs: its detector's gain and its start
_LOOP_FIELDS = ("pd_gain", "phase0_ui")
#: a time-domain run's symbols before the count by default (the loop's settling)
_SETTLE_UI = 20_000


# ------------------------------------------------------------------ what the analyses read of a link

class _Clock(NamedTuple):
    """The blocks a clock recovery's analysis reads: the transmitter (the through path's first), the sampler the loop steers, the
    loop, and the decision it observes."""

    tx: str
    sampler: str
    cdr: str
    dfe: str


def _clock(link: Link) -> _Clock:
    """The link's transmitter, sampler, clock recovery and decision (:class:`_Clock`).

    Raises
    ------
    ValueError
        A link with no clock recovery routed to a sampler, or with more than one.
    """
    loops = [n for n, b in link.blocks.items() if isinstance(b, ClockRecovery)]
    if len(loops) != 1:
        raise ValueError(f"a clock recovery's analysis takes a link with one clock recovery routed to its sampler; this one has "
                         f"{len(loops) or 'none'}")
    cdr = loops[0]
    route = next((r for r in link.routes if r.source == cdr and isinstance(link.blocks.get(r.target), Sampler)), None)
    if route is None:
        raise ValueError(f"{cdr}: the clock recovery is routed to no sampler")
    dfe = link.blocks[cdr].observe or next((n for n in link.through if isinstance(link.blocks[n], DecisionFeedback)), "")
    return _Clock(link.through[0], route.target, cdr, dfe)


def _profile_number(profile, name: str):
    """A profile's number ``name``, or None where the profile does not hold it."""
    if profile is None or name not in profile.parameters:
        return None
    return float(np.atleast_1d(np.asarray(profile.value(name), dtype=float))[0])


def _target(conf: ConfiguredLink, target) -> float:
    """The bit error ratio the analysis aims at: ``target``, else the profile's ``DER_0``.

    Raises
    ------
    ValueError
        Neither.
    """
    if target is not None:
        return float(target)
    t = _profile_number(conf.profile, "DER_0")
    if t is None:
        raise ValueError("give target=: the link's profile holds no target bit error ratio (DER_0)")
    return t


def _at(conf: ConfiguredLink, settings: Mapping[str, object]) -> ConfiguredLink:
    """The configured link at ``settings``: knobs by :func:`~linkelf.system.config.at_settings`, and a clock recovery's detector gain
    and start, which its block holds as design values (:data:`_LOOP_FIELDS`), on a copy of the block."""
    loops = {n for n, b in conf.link.blocks.items() if isinstance(b, ClockRecovery)}

    def is_loop(k):
        block, _, field = k.partition(".")
        return block in loops and field in _LOOP_FIELDS

    out = at_settings(conf, {k: v for k, v in settings.items() if not is_loop(k)})
    loop = [(k.partition(".")[0], k.partition(".")[2], v) for k, v in settings.items() if is_loop(k)]
    if loop:
        blocks = dict(out.link.blocks)
        for name in {n for n, _, _ in loop}:
            blocks[name] = dataclasses.replace(blocks[name], **{f: float(v) for n, f, v in loop if n == name})
        out = dataclasses.replace(out, link=dataclasses.replace(out.link, blocks=blocks, aggressors=list(out.link.aggressors),
                                                                routes=list(out.link.routes)))
    return out


def _design(conf: ConfiguredLink):
    from linkelf.system._designs import builder_of

    return builder_of(conf.profile)


def _settings(conf: ConfiguredLink, settings) -> dict:
    """The settings an analysis runs at: those given; else the ones the design profile's search finds; else none (the link as its
    blocks hold it)."""
    if settings is not None:
        return dict(settings)
    design = _design(conf)
    if design is not None and design.settings is not None:
        return dict(design.settings(conf, conf.profile))
    return {}


# ------------------------------------------------------------------ the walk's bit error ratio

def moved_jitter(result) -> dict | None:
    """What the moved pulses take of a walk's jitter, as keywords of
    :func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`, with ``sampling_dd_ui``, the dual-Dirac the slope still takes
    (the sampler's own and what its clock recovery leaves, the walk's dual-Dirac less the transmitter's and the clocks' tones'); None
    where there is nothing to move: no transmitter's jitter moves its pulses (:func:`~linkelf.engines.statistical.walk.moves_pulses`),
    no clock holds a duty-cycle distortion or a bounded jitter, and none a periodic tone. The transmitter's random jitter stays in the
    Gaussian term, through the slope: a Gaussian's tail is taken in closed form there.

    **A clock's tone**: what the loop leaves of each periodic tone on a clock (the budget's
    ``timing.clock_tones``, a sinusoid of that peak at the sampling instants) moves the sampling instant against every symbol's pulse,
    as the time domain samples it, by the sinusoid's arcsine law (:func:`~linkelf.core.noise.jitter.timing_distribution`, the tones
    independent, with the sampler's bounded jitter), in place of a dual-Dirac at its peak through the slope at the unmoved instant.
    A slow tone moves every cursor alike against the sampler (at 124 MHz, a symbol ten UIs away moves 0.3 rad of the tone apart, which
    is left out). On the reference link at its jitter tolerance (a residual of 0.2 to 0.4 UI) the slope's first order misses the main
    cursor's fall over the offset and reads the tolerance up to 27 % high."""
    from linkelf.core.analysis.jitter_to_voltage import BOUNDED_POINTS, clock_offsets
    from linkelf.core.noise.jitter import PeriodicJitter, timing_distribution

    t = result.budget.get("timing")
    if t is None:
        return None
    tx_dd = float(t.tx_dd_ui) if t.tx_moves else 0.0
    offsets = clock_offsets(tx_dd, t.tx_bounded) if t.tx_moves else None
    alternating = float(t.tx_alternating_ui) if t.tx_moves else 0.0
    shifts = clock_offsets(0.0, t.sampler_bounded)
    tones = tuple((abs(float(b)), float(f)) for b, f in (t.get("clock_tones") or ()) if b)
    if tones:
        sine = timing_distribution(PeriodicJitter(tones), n_bins=BOUNDED_POINTS)
        shifts = sine if shifts is None else _combined(shifts, sine, BOUNDED_POINTS)
    if offsets is None and not alternating and shifts is None and not t.sampler_alternating_ui:
        return None
    dd = float(result.jitter_ui[1]) if result.jitter_ui is not None else 0.0
    return {"offsets_ui": offsets, "alternating_ui": alternating, "shifts_ui": shifts,
            "alternating_shift_ui": float(t.sampler_alternating_ui), "sampling_dd_ui": max(dd - tx_dd - sum(b for b, _ in tones), 0.0),
            "tx_rj_ui": float(t.get("tx_rj_ui", 0.0)) if t.tx_moves else 0.0}


def _combined(a, b, points) -> tuple:
    """The sum of two independent offsets' distributions ``(values, probabilities)``, binned onto ``points`` equal bins over its range,
    each at its mean (the variance kept to the bins' widths)."""
    x = (np.asarray(a[0], dtype=float)[:, None] + np.asarray(b[0], dtype=float)[None, :]).ravel()
    p = (np.asarray(a[1], dtype=float)[:, None] * np.asarray(b[1], dtype=float)[None, :]).ravel()
    edges = np.linspace(x.min(), x.max(), int(points) + 1)
    k = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, int(points) - 1)
    w = np.bincount(k, weights=p, minlength=int(points))
    m = np.bincount(k, weights=p * x, minlength=int(points))
    keep = w > 0
    return m[keep] / w[keep], w[keep] / w[keep].sum()


def walk_ber(result, *, levels_v=None) -> float:
    """The bit error ratio of an NRZ link at its sampling instant, from a walk (:class:`~linkelf.engines.statistical.walk.WalkResult`).

    The walk's interference at the decision (the residual ISI after the DFE, the crosstalk, the dual-Dirac jitter) is its binned PDF;
    its Gaussian terms (the receiver's and the transmitter's noise, the random jitter, any baseline wander) are taken in closed form,
    sigma_G, so that a tail far beyond the binned Gaussian's span is counted. Each level errs past the threshold half-way between the
    two: BER = (sum_x q(x) [Q((A_s + x) / sigma_G) + Q((A_s - x) / sigma_G)]) / 2, with q the binned PDF and Q the Gaussian tail; one
    bit per error.

    **The transmitter's jitter as the pulses move**. Where the walk's transmitter moves each symbol's pulse by its offset
    (:func:`~linkelf.engines.statistical.walk.moves_pulses`; the reference link's does) and holds a dual-Dirac, or a clock holds a
    duty-cycle distortion or a bounded uncorrelated jitter, the interference is read with each pulse moved
    (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_pdf`, :func:`moved_jitter`): the transmitter's dual-Dirac, its
    duty-cycle distortion's two eyes and its bounded jitter on every symbol's own pulse, the sampler's duty-cycle distortion and
    bounded jitter on the sampling instant, and the decision's own pulse read where they put it. The dual-Dirac the slope still
    takes is the rest of the walk's (the sampler's own and what a clock recovery leaves, its hunting and tones). The random jitter
    goes through the slopes where the pulses are moved to: the transmitter's own on the other cursors at Gauss-Hermite points with
    their offsets, the decision's own and the sampling instant's in closed form at the moved slope, with the rest of sigma_G. With
    symmetric levels the bottom level errs as the top one does, so the error ratio is the top level's, sum_x q(x) Q((A_s + v + x) /
    sigma_v) over the own deviations v, q the other cursors' moved PDF with the crosstalk. Against Annex 93A's first-order term the
    moved pulses read the curvature of the pulse: on the reference link's synthetic channel with no crosstalk a dual-Dirac of 0.05 UI
    adds 5.71 mV^2 of variance where the slope's term adds 4.60 (the time domain 5.59) and lowers the top level by 0.145 mV of 40
    (the time domain 0.139); at 0.15 UI the slope's error ratio is 0.56 of the time domain's, the moved pulses' within its interval;
    with the transmitter's jitter dominant (a dual-Dirac of 0.21 to 0.31 UI) the moved pulses lie inside the time domain's 99 %
    interval at 1e-3, 1e-4 and 1e-5 on both links and the slope's term is orders of magnitude low. The walk's own margin figures keep
    the annex's term.

    Parameters
    ----------
    result : WalkResult
    levels_v : array_like, optional
        The two levels at the decision. Default: -A_s and A_s. Given, the annex's terms are read (the moved pulses' are for the
        levels the walk holds).

    Returns
    -------
    float

    Raises
    ------
    ValueError
        A walk of other than two levels, or one whose PDF was changed after the budget (an ADC's quantization or clipping), which
        this closed form does not hold.
    """
    b = result.budget
    if "isi_and_xtalk_pdf" not in b or "p_DD" not in b:
        raise ValueError("the walk's budget holds no interference PDF")
    if b.get("pdf_before_quantization") is not None and b["pdf_before_quantization"] is not result.pdf:
        raise ValueError("an ADC changed the walk's PDF after its budget: read its error ratios from its PDF")
    lv = np.array([-result.A_s, result.A_s]) if levels_v is None else np.asarray(levels_v, dtype=float)
    if lv.size != 2:
        raise ValueError(f"walk_ber is for two levels, not {lv.size}")
    moved = moved_jitter(result) if levels_v is None else None
    if moved is not None:
        return _moved_ber(result, moved)
    q = P.pdf_convolve(b.isi_and_xtalk_pdf, b.p_DD)
    y = np.asarray(q.y, dtype=float)
    y = y / y.sum()
    x = q.x_v
    sigma = float(np.real(b.sigma_G))
    threshold = 0.5 * (lv[0] + lv[1])
    up, down = threshold - lv[0], lv[1] - threshold                   # each level's distance to the threshold
    if sigma > 0:
        low = ndtr(-(up - x) / sigma)                                   # the lower level crosses up: x + g > up
        high = ndtr(-(down + x) / sigma)                                # the upper level crosses down: x + g < -down
    else:
        low, high = (x >= up).astype(float), (x < -down).astype(float)
    return float(0.5 * (np.dot(y, low) + np.dot(y, high)))


def _moved_ber(result, moved: dict) -> float:
    """:func:`walk_ber` with the pulses moved (its notes): the top level's error ratio over the moved interference, the crosstalk, the
    slope's dual-Dirac and the Gaussian terms."""
    from linkelf.core.analysis.jitter_to_voltage import moved_pulse_eyes

    b, t = result.budget, result.budget.timing
    sbr = np.asarray(result.fom.sbr, dtype=float)
    bin_v = float(result.pdf.bin_v)
    kw = {k: v for k, v in moved.items() if k not in ("sampling_dd_ui", "tx_rj_ui")}
    # the random jitter through the slopes where the pulses are moved to, in place of the slope at the unmoved instant: the
    # transmitter's own on the other cursors with their offsets (its points), the rest of it and the decision's own in closed form
    rj = float(result.jitter_ui[0]) if result.jitter_ui is not None else 0.0
    rj_tx = min(float(moved["tx_rj_ui"]), rj)
    rj_rest = math.sqrt(max(rj ** 2 - rj_tx ** 2, 0.0))
    eyes = moved_pulse_eyes(sbr, int(result.cursor), int(t.samples_per_ui), 2, bin_v, cancelled_v=t.cancelled_v, interp=t.interp,
                            drop_small_cursors=t.drop_small_cursors, random_ui=rj_tx, **kw)
    dd = P.pdf_peak_distortion(moved["sampling_dd_ui"] * np.asarray(result.fom.h_J, dtype=float), 2, bin_v,
                               drop_small_cursors=t.drop_small_cursors)
    rest = dd if "cci_pdf" not in b else P.pdf_convolve(b.cci_pdf, dd)
    base = max(float(np.real(b.sigma_G)) ** 2 - float(np.real(b.get("sigma_rjit", 0.0))) ** 2, 0.0)
    a = float(result.A_s)
    ber = 0.0
    for e in eyes:
        q = P.pdf_convolve(e.others, rest)
        y = np.asarray(q.y, dtype=float)
        y = y / y.sum()
        for v, w, s in zip(e.own_v, e.own_p, e.own_slope_v_per_ui):
            sigma = math.sqrt(base + rj ** 2 * s ** 2 + rj_rest ** 2 * e.slope2_v2_per_ui2)
            tail = ndtr(-(a + v + q.x_v) / sigma) if sigma > 0 else (q.x_v < -(a + v)).astype(float)
            ber += e.weight * w * float(np.dot(y, tail))
    return float(ber)


# ------------------------------------------------------------------ a time-domain run's error bursts

def error_bursts(r, span_ui: int) -> dict:
    """The bursts of a time-domain run's errors: the decisions counted against the symbols sent, as the run counts
    them, and a burst the errors no more than ``span_ui`` UIs apart (a DFE of that many taps carries a wrong decision that far).

    Parameters
    ----------
    r : Result
        A time-domain run with its ``decisions``, ``symbols``, ``delay_ui`` and ``counted_from_ui``.
    span_ui : int
        At least 1.

    Returns
    -------
    dict
        ``errors`` (as the run counts them), ``bursts`` (how many), ``errors_per_burst`` (``{errors in a burst: bursts}``),
        ``mean_errors_per_burst``, ``mean_length_ui`` (from a burst's first error to its last, plus one) and ``longest_ui``.

    Examples
    --------
    >>> from types import SimpleNamespace
    >>> sent = np.zeros(40, dtype=int)
    >>> dec = sent.copy()
    >>> dec[[10, 12, 30]] = 1
    >>> r = SimpleNamespace(values={"decisions": (0, dec), "symbols": sent, "delay_ui": 0, "counted_from_ui": 0})
    >>> b = error_bursts(r, 2)
    >>> b["errors"], b["bursts"], b["errors_per_burst"], b["longest_ui"]
    (3, 2, {1: 1, 2: 1}, 3)
    """
    v = r.values
    d0, dec = v["decisions"]
    dec = np.asarray(dec)
    sent = np.asarray(v["symbols"])
    delay, first = int(v["delay_ui"]), int(v.get("counted_from_ui", 0))
    last = min(sent.size, int(d0) + dec.size - delay)
    k = np.arange(max(first, int(d0) - delay), last)
    wrong = np.flatnonzero(dec[k + delay - int(d0)] != sent[k])
    if wrong.size == 0:
        return {"errors": 0, "bursts": 0, "errors_per_burst": {}, "mean_errors_per_burst": math.nan, "mean_length_ui": math.nan,
                "longest_ui": 0}
    cut = np.flatnonzero(np.diff(wrong) > int(span_ui))
    starts, ends = np.r_[0, cut + 1], np.r_[cut, wrong.size - 1]
    per = ends - starts + 1
    length = wrong[ends] - wrong[starts] + 1
    values, counts = np.unique(per, return_counts=True)
    return {"errors": int(wrong.size), "bursts": int(starts.size), "errors_per_burst": {int(a): int(b) for a, b in zip(values, counts)},
            "mean_errors_per_burst": float(np.mean(per)), "mean_length_ui": float(np.mean(length)), "longest_ui": int(np.max(length))}



# ------------------------------------------------------------------ the receiver's sensitivity and the power margin

def _q(ber: float) -> float:
    """The Q factor of a bit error ratio, -ndtri(ber); inf at 0."""
    return math.inf if ber <= 0 else float(-ndtri(min(float(ber), 0.5)))


def _power_secant(ber_at, der_target: float, ber0: float) -> dict:
    """The received power's change x (dB, optical: 10 log10 of the power's ratio) at which a link's bit error ratio is the target
    ``der_target``: a secant on the Q factor, -ndtri(ber), against the received power on a linear scale, 10^(x / 10) (Q is linear in
    it while a receiver's own noise dominates), from x = 0, where the ratio is ``ber0``, to :data:`_Q_RTOL` of the target's Q, with at
    most :data:`_POWER_WALKS` steps after the first. ``ber_at(x)`` gives the bit error ratio at a change x; the first trial is
    10 log10(Q_target / Q_0), exact where Q is proportional to the power; a ratio of 0 (Q infinite) steps 3 dB down, a step that
    reaches no new Q 3 dB up. :func:`optical_sensitivity` takes it, whichever way a link's received power is moved.

    Returns ``{"x_db": x, "q": Q there, "trials": ((x, ber), ...) from (0, ber0), "converged": Q within the tolerance}``.

    Examples
    --------
    A Q proportional to the received power, twice the target's at x = 0: the target half the power away, 10 log10(1/2) dB, in
    one step.

    >>> from scipy.special import ndtr
    >>> q_t = _q(1e-12)
    >>> s = _power_secant(lambda x: float(ndtr(-2 * q_t * 10 ** (x / 10))), 1e-12, float(ndtr(-2 * q_t)))
    >>> round(s["x_db"], 4), len(s["trials"]), s["converged"]
    (-3.0103, 2, True)
    """
    q_t = _q(der_target)
    trials = [(0.0, float(ber0))]

    def q_at(x):
        b = float(ber_at(x))
        trials.append((float(x), b))
        return _q(b)

    x0, q0 = 0.0, _q(ber0)
    if not math.isfinite(q0) or q0 <= 0:
        x1 = -3.0 if not math.isfinite(q0) else 3.0
    else:
        x1 = float(np.clip(10 * np.log10(q_t / q0), -15.0, 15.0))
    q1 = q_at(x1)
    for _ in range(_POWER_WALKS):
        if math.isfinite(q1) and abs(q1 - q_t) <= _Q_RTOL * q_t:
            break
        if not math.isfinite(q1) or not math.isfinite(q0) or q1 == q0:
            x0, q0, x1 = x1, q1, x1 - 3.0 if not math.isfinite(q1) else x1 + 3.0
        else:
            u0, u1 = 10.0 ** (x0 / 10.0), 10.0 ** (x1 / 10.0)
            u2 = u1 + (q_t - q1) * (u1 - u0) / (q1 - q0)
            x0, q0 = x1, q1
            x1 = float(10 * np.log10(u2)) if u2 > 0 else x1 - 3.0
        q1 = q_at(x1)
    return {"x_db": float(x1), "q": float(q1), "trials": tuple(trials), "converged": bool(abs(q1 - q_t) <= _Q_RTOL * q_t)}


def _light_source(link: Link) -> str:
    """The block that makes the link's light and holds its power (``power_dbm``): a laser, an EML."""
    found = [n for n, b in link.blocks.items() if b.output_domain == "field" and hasattr(b, "power_dbm")]
    if len(found) != 1:
        raise ValueError(f"the received power's search takes a link with one source of light that holds its power (power_dbm); this "
                         f"one has {len(found) or 'none'}")
    return found[0]


def _ber_at_power(at: ConfiguredLink, engine, x_db: float) -> float:
    """The bit error ratio with the light's power moved by ``x_db`` and the slicer's levels and thresholds with it, as a photocurrent
    scales: the link at its settings otherwise (any link with one source of light and a slicer that holds its levels)."""
    from linkelf.system.run import _run_link

    k = 10.0 ** (x_db / 10.0)
    src = _light_source(at.link)
    blocks = dict(at.link.blocks)
    blocks[src] = dataclasses.replace(blocks[src], power_dbm=float(blocks[src].power_dbm) + float(x_db))
    for n, b in at.link.blocks.items():
        if isinstance(b, DecisionFeedback):
            change = {"levels_v": tuple(float(v) * k for v in np.ravel(b.levels_v))}
            if getattr(b, "thresholds_v", None) is not None:
                change["thresholds_v"] = tuple(float(v) * k for v in np.ravel(b.thresholds_v))
            blocks[n] = b.with_settings(**change)
    moved = dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                             routes=list(at.link.routes)))
    return float(_run_link(moved, engine).values["ber"])


def optical_sensitivity(conf: ConfiguredLink, engine=None, *, settings: Mapping[str, object] | None = None,
                        target: float | None = None):
    """An optical link's receiver sensitivity and power margin at its target bit error ratio, in the statistical engine.

    The link is run (:func:`~linkelf.system.run.run_system`: a design profile's link by its profile's own receiver search unless
    ``settings`` are given), then its received power is moved until the bit error ratio is the target: a secant on the Q factor,
    -ndtri(BER), against the received power on a linear scale, from the run's own ratio, to 1e-3 of the target's Q. Q is
    proportional to the received power where the receiver's own noise sets it, so the first step is often the last; where noise that
    scales with the signal holds Q up (an ADC's quantization, the link's distortion) the first steps reach no positive power, and the
    trials step 3 dB down until they pass the target.

    **How the power moves.** A design profile says how its receiver follows: the 100G PAM4 pluggable takes the loss in its fiber's
    attenuation and solves its receiver again at each trial, as a module's host receiver holds its ADC's swing to the signal it gets;
    the optical NRZ reference link moves its laser's power with its slicer's levels. Any other link moves the power of its one source
    of light (a block with ``power_dbm``), and its slicer's levels and thresholds with the photocurrent, at the settings it holds or
    is given. Either is one real scalar on the optical field, so a fiber's dispersion and a laser's relative noise stay as they are,
    and a photodiode's shot noise follows the light.

    Parameters
    ----------
    conf : ConfiguredLink
        An optical link: one with a source of light, a photodiode and a slicer.
    engine : Engine, optional
        The statistical engine (the default); the search is its own.
    settings : mapping, optional
        ``"block.knob"`` settings to run at, such as another run's ``settings``. None: a design profile's search finds them, and
        any other link runs at the settings it holds.
    target : float, optional
        The bit error ratio of the sensitivity. Default the profile's ``DER_0``.

    Returns
    -------
    SystemResult
        The run's (its ``values``, ``settings``, ``link``, ``verdict``, ``target`` and ``search``), with ``values["sensitivity"]``:
        ``power_margin_db`` (the extra optical loss before the photodiode that takes the link to the target, positive where the
        link has room), ``trials`` (the received power's change, dB, and the bit error ratio there, from the run's own) and
        ``converged``; and where the received power is known (a design profile gives it, from its launch and losses, as
        ``values["power"]``) ``rx_oma_at_target_dbm`` (the receiver's sensitivity, the received optical modulation amplitude, outer,
        at the target) and ``rx_power_at_target_dbm`` (the average received power there).

    Raises
    ------
    ValueError
        An engine other than the statistical one, no target, or a link with no single source of light.
    """
    from linkelf.engines.statistical.engine import StatisticalEngine
    from linkelf.system.run import NoSearch, run_system

    engine = StatisticalEngine() if engine is None else engine
    if engine.name != "statistical":
        raise ValueError(f"optical_sensitivity searches in the statistical engine, not {engine.name!r}")
    goal = _target(conf, target)
    design = _design(conf)
    r = run_system(conf, engine, optimizer=None if settings is None else NoSearch(dict(settings)))
    at = r.link
    ber0 = float(r.values["ber"])
    if design is not None and design.ber_at_power is not None:
        ber_at = lambda x: design.ber_at_power(conf, dict(r.settings), conf.profile, engine, x)      # noqa: E731
    else:
        _light_source(at.link)
        ber_at = lambda x: _ber_at_power(at, engine, x)                                # noqa: E731
    s = _power_secant(ber_at, goal, ber0)
    x = s["x_db"]                                   # the received power's change at the target: minus the extra loss
    sens = {"power_margin_db": -x, "trials": s["trials"], "converged": s["converged"]}
    power = r.values.get("power")
    if power is not None:
        sens = {"rx_power_at_target_dbm": float(power["rx_avg_dbm"]) + x, "rx_oma_at_target_dbm": float(power["rx_oma_dbm"]) + x, **sens}
    return dataclasses.replace(r, values={**dict(r.values), "sensitivity": sens})



# ------------------------------------------------------------------ the clock recovery's jitter transfer and tolerance

class JitterTransfer(NamedTuple):
    """A link's jitter transfer in one engine (:func:`link_jitter_transfer`).

    Attributes
    ----------
    engine : str
        ``"statistical"`` or ``"time_domain"``.
    f_hz : numpy.ndarray
    h : numpy.ndarray
        H(f), complex: the sampling instants' response to a sinusoidal jitter on the transmitter, over it (the walk: its loop's
        closed-loop transfer at its linearized gain; the time domain: the mean over its seeds).
    h_se : numpy.ndarray
        The standard error of |H| over the time domain's seeds (zeros for the walk).
    phase_se_rad : numpy.ndarray
        The standard error of H's phase over the seeds (zeros for the walk).
    bandwidth_hz : float
        The -3 dB frequency, the highest crossing of 1 / sqrt(2): the walk's on the loop's transfer
        (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer_bandwidth`), the time domain's interpolated in log-log between the two
        frequencies about it (NaN where |H| does not cross it).
    peaking_db : float
        20 log10 of the largest |H|: the walk's over the loop's transfer (:func:`~linkelf.core.analysis.clock_path.loop_peaking`), the
        time domain's over its frequencies.
    amplitude_ui : float
        The sinusoid's peak, UI (0 for the walk's linearized gain).
    gain : float
        The walk's detector gain the loop runs at (its operating point's), per UI; NaN for the time domain.
    kp, ki : float
        The walk's loop gains on the true phase error (the design's times the gain over ``pd_gain``); the design's for the time
        domain.
    update_ui, latency_ui, decision_delay_ui : int
    """

    engine: str
    f_hz: np.ndarray
    h: np.ndarray
    h_se: np.ndarray
    phase_se_rad: np.ndarray
    bandwidth_hz: float
    peaking_db: float
    amplitude_ui: float
    gain: float
    kp: float
    ki: float
    update_ui: int
    latency_ui: int
    decision_delay_ui: int


#: the angle the seeds' sinusoids start at, apart from one seed to the next (the golden angle)
_GOLDEN = math.pi * (3.0 - math.sqrt(5.0))

def _operating(at: ConfiguredLink, der_target: float):
    """The bang-bang loop's operating point as the statistical engine takes the link: the walk's (each crosstalk path where its delay
    puts it), or the pattern path's on a link that is not linear."""
    from linkelf.engines.statistical.patterns import by_patterns, pattern_walk
    from linkelf.engines.statistical.walk import walk

    if by_patterns(at.link):
        return pattern_walk(at, der_target=der_target).clock.operating
    return walk(at, der_target=der_target, crosstalk_phase="stated").clock


def _statistical_ber(at: ConfiguredLink, der_target: float) -> float:
    """The bit error ratio as the statistical engine takes the link: :func:`walk_ber` of the walk, or the pattern path's on a link
    that is not linear."""
    from linkelf.engines.statistical.patterns import by_patterns, pattern_walk
    from linkelf.engines.statistical.walk import walk

    if by_patterns(at.link):
        return float(pattern_walk(at, der_target=der_target).ber)
    return walk_ber(walk(at, der_target=der_target, crosstalk_phase="stated"))


def _with_tone(at: ConfiguredLink, peak_ui: float, f_hz: float, phase_rad: float = 0.0, *, tx: str) -> ConfiguredLink:
    """The configured link with a sinusoid of ``peak_ui`` at ``f_hz`` on its transmitter ``tx``, beside its own jitter: the jitter
    tolerance and transfer's applied stress, so no :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` beside its
    dual-Dirac."""
    from linkelf.core.noise.jitter import PeriodicJitter

    blocks = dict(at.link.blocks)
    name, tx = tx, blocks[tx]
    with warnings.catch_warnings():                 # the test's applied stress beside the transmitter's A_DD, not its own jitter twice
        warnings.simplefilter("ignore", JitterDoubleCountWarning)
        blocks[name] = dataclasses.replace(tx, jitter_extra=tuple(tx.jitter_extra) + (PeriodicJitter(((float(peak_ui), float(f_hz),
                                                                                                        float(phase_rad)),)),))
    return dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                            routes=list(at.link.routes)))


def _loop_delays(at: ConfiguredLink, names: _Clock) -> tuple:
    """The clock recovery's update interval, route latency and decisions' delay (from the wiring where it declares none)."""
    from linkelf.blocks.receiver import wired_decision_delay

    cdr = at.link.blocks[names.cdr]
    delay = cdr.decision_delay_ui if cdr.decision_delay_ui is not None else wired_decision_delay(at.link, names.sampler,
                                                                                                 cdr.observe or names.dfe)
    return int(cdr.update_ui), int(cdr.latency_ui), int(delay)


def _crossing(f, mag) -> float:
    """The highest frequency where |H| falls through 1 / sqrt(2), interpolated in log-log between the two points about it."""
    lv = 1 / math.sqrt(2)
    idx = np.flatnonzero((mag[:-1] > lv) & (mag[1:] <= lv))
    if not idx.size:
        return math.nan
    i = int(idx[-1])
    x0, x1, y0, y1 = np.log(f[i]), np.log(f[i + 1]), np.log(mag[i]), np.log(mag[i + 1])
    return float(np.exp(x0 + (np.log(lv) - y0) * (x1 - x0) / (y1 - y0)))


def link_jitter_transfer(conf: ConfiguredLink, engine, *, settings: Mapping[str, object] | None = None, f_hz=None,
                         amplitude_ui: float = 0.01, n_symbols: int = 400_000, periods: float = 16.0, settle_ui: int = _SETTLE_UI,
                         seeds=(1, 2, 3, 4), stimulus: Stimulus | None = None, target: float | None = None) -> JitterTransfer:
    """A link's jitter transfer through its clock recovery, the closed loop as each engine takes it.

    **The walk's** (the statistical engine, the default): the loop's transfer at the walk's linearized gain, the bang-bang detector's
    gain at its operating point (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`, with the jitter the link holds at its
    edges), H(f) of the sampled loop (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`) at the loop's gains times that gain over
    ``pd_gain``, its update interval, its route latency and its decisions' delay from the wiring; its -3 dB frequency and its peaking.
    A bang-bang loop's gain falls as the jitter it sees grows, so this is the transfer of a sinusoid small against the jitter at the
    detector's edges; a larger one is tracked at its own describing gain (:func:`~linkelf.core.analysis.clock_path.bb_describing_gain`),
    which a walk with the sinusoid on its transmitter takes.

    **A link that is not linear** (an optical link's photodiode, a modulator's curve): the statistical engine takes it by its symbol
    patterns, as it dispatches (:func:`~linkelf.engines.statistical.patterns.by_patterns`), so the operating point is the pattern
    path's (:attr:`~linkelf.engines.statistical.patterns.PatternClock.operating`); the time domain's runs need a ``settle_ui`` past
    its loop's training (``train_ui``).

    **What it reads of the link**: its transmitter (the through path's first block), its one clock recovery
    (:class:`~linkelf.blocks.receiver.ClockRecovery`), the sampler that loop steers and the decision it observes. The settings, when
    not given, are those a design profile's search finds (the NRZ reference links' search and their loop's lock), or the link's own.

    **The time domain's**: a sinusoid of peak ``amplitude_ui`` on the transmitter (its jittered hold moves the symbols under the
    transmitter's own ``jitter_mode``: each symbol's whole pulse, the standard's model, or each transition, a driver's edges), the
    loop closed, and at each frequency the sinusoid's complex amplitude in the sampling instants'
    offsets (a least-squares fit of a sine and a cosine with a constant and a ramp, the clock's offset's residue, each UI read against
    the symbol it decides) over the input's, the mean over the seeds (each seed's sinusoid starting at another phase). Each frequency
    counts at least ``periods`` periods and ``n_symbols`` UI after ``settle_ui``.

    Parameters
    ----------
    conf : ConfiguredLink
    engine : Engine
        :class:`~linkelf.engines.statistical.engine.StatisticalEngine` or :class:`~linkelf.engines.timedomain.TimeDomainEngine`.
    settings : mapping, optional
        ``"block.knob"`` settings to run at, a loop's ``pd_gain`` and ``phase0_ui`` among them (its block's design values), such as a
        run's :attr:`~linkelf.system.run.SystemResult.settings`. None: a design profile's search finds them; any other link runs as
        its blocks hold it.
    f_hz : array_like, optional
        Default: 11 frequencies from a tenth of the profile's loop bandwidth (``cdr_bandwidth_hz``) to ten times it.
    amplitude_ui : float, default 0.01
        The time domain's sinusoid, its peak in UI.
    n_symbols : int, default 400,000
    periods : float, default 16
    settle_ui : int, default 20,000
    seeds : sequence of int, default (1, 2, 3, 4)
    stimulus : Stimulus, optional
        The time domain's pattern. Default independent symbols (``Stimulus("random")``), the walk's assumption.
    target : float, optional
        The detector error ratio the walk reads its operating point at. Default the profile's ``DER_0``.

    Returns
    -------
    JitterTransfer

    Raises
    ------
    ValueError
        An engine that is neither of the two, a link with no clock recovery routed to a sampler, no target, no frequencies and no
        loop bandwidth in the profile, or a sinusoid larger than the transmitter's reach (its ``max_offset_ui``).

    Notes
    -----
    Where the walk's linearized gain holds, on the NRZ reference link's two channels (its synthetic backplane and a Touchstone
    channel, 25.78125 Gb/s, a bang-bang loop of 10 MHz): for a sinusoid of 0.02 UI peak (the largest measured, above the
    interpolator's step), and for every amplitude measured (0.005 to 0.02 UI) under the clock's 100 ppm, the time domain's transfer lies
    within 0.43 dB of the walk's below the bandwidth,
    its -3 dB frequency within 5.1 % and its peaking within 0.18 dB. Below that, with no drift, a sinusoid smaller than the
    interpolator's step (1/64 UI) is followed by the loop's dither between two codes, which lowers the loop's small-signal gain where
    the loop's own noise is small against the step: on the Touchstone channel (0.30 of a step) the time domain's -3 dB frequency is
    8.6 MHz at 0.005 UI and 9.3 MHz at 0.01 UI against the walk's 10.57 MHz, and with no step it is the walk's again (within 0.19 dB);
    on the synthetic channel (0.42 of a step) it is within 5.1 % at every amplitude. A drift turns the codes, and the dependence goes.
    The walk does not model the step's dither of a small sinusoid, and says nothing of it.
    """
    from linkelf.core.analysis.clock_path import LoopDesign, loop_peaking
    from linkelf.core.signal.dsp.cdr import jitter_transfer, jitter_transfer_bandwidth

    if engine.name not in ("statistical", "time_domain"):
        raise ValueError(f"link_jitter_transfer runs the statistical or the time-domain engine, not {engine.name!r}")
    names = _clock(conf.link)
    der_target = _target(conf, target)
    bw = _profile_number(conf.profile, "cdr_bandwidth_hz")
    if f_hz is None and bw is None:
        raise ValueError("give f_hz: the link's profile holds no loop bandwidth (cdr_bandwidth_hz) to take its frequencies from")
    at = _at(conf, _settings(conf, settings))
    f_b = 1.0 / at.link.blocks[names.tx].timebase.ui_s
    f = np.geomspace(bw / 10, bw * 10, 11) if f_hz is None else np.atleast_1d(np.asarray(f_hz, dtype=float))
    U, L, c = _loop_delays(at, names)
    cdr = at.link.blocks[names.cdr]
    if engine.name == "statistical":
        op = _operating(at, der_target)
        h = jitter_transfer(f, f_b, op.kp, op.ki, U, L, c)
        design = LoopDesign(op.kp, op.ki, U, L, c)
        zero = np.zeros(f.size)
        return JitterTransfer("statistical", f, h, zero, zero, float(jitter_transfer_bandwidth(f_b, op.kp, op.ki, U, L, c)),
                              float(loop_peaking(design, f_b)[0]), 0.0, float(op.gain), float(op.kp), float(op.ki), U, L, c)
    tx = at.link.blocks[names.tx]
    if float(amplitude_ui) >= float(tx.max_offset_ui):
        raise ValueError(f"a sinusoid of {amplitude_ui:g} UI is beyond the transmitter's reach of {tx.max_offset_ui:g} UI")
    stim = Stimulus("random") if stimulus is None else stimulus
    hs, ses, phs = [], [], []
    for fi in f:
        n = int(max(int(n_symbols), math.ceil(float(periods) * f_b / fi)))
        per = [_measured_h(engine, _with_tone(at, amplitude_ui, fi, s * _GOLDEN, tx=names.tx), stim, fi, amplitude_ui, s * _GOLDEN, n,
                           int(settle_ui), int(s), names) for s in seeds]
        per = np.asarray(per)
        hs.append(complex(np.mean(per)))
        k = max(len(per), 1)
        ses.append(float(np.std(np.abs(per), ddof=1) / math.sqrt(k)) if k > 1 else math.nan)
        phs.append(float(np.std(np.angle(per / np.mean(per)), ddof=1) / math.sqrt(k)) if k > 1 else math.nan)
    h = np.asarray(hs)
    mag = np.abs(h)
    return JitterTransfer("time_domain", f, h, np.asarray(ses), np.asarray(phs), _crossing(f, mag), float(20 * np.log10(np.max(mag))),
                          float(amplitude_ui), math.nan, float(cdr.kp), float(cdr.ki), U, L, c)


def _measured_h(engine, at, stimulus, f_hz, peak_ui, phase_rad, n, settle, seed, names: _Clock) -> complex:
    """One seed's H at ``f_hz``: the sinusoid's complex amplitude in the sampling instants' offsets over the input's."""
    from linkelf.blocks.base import Probe

    r = engine.run(at, stimulus, n + settle, mode="closed_loop", seed=seed, skip_ui=settle, record=(Probe(names.sampler, "timing"),))
    first, timing = r.values["observed"][names.sampler]["timing"]
    start = max(settle, int(first))
    x = np.asarray(timing, dtype=float)[start - int(first):]
    k = np.arange(start, start + x.size) - int(r.values["delay_ui"])         # the symbol each UI decides, which the sinusoid moved
    w = 2 * np.pi * float(f_hz) * float(at.link.blocks[names.tx].timebase.ui_s)
    c = np.linalg.lstsq(np.c_[np.sin(w * k), np.cos(w * k), np.ones(k.size), k - k.mean()], x, rcond=None)[0]
    out = complex(c[1], -c[0])                                               # Re{X exp(j w k)}: X = c_cos - j c_sin
    return out / (float(peak_ui) * np.exp(1j * (float(phase_rad) - np.pi / 2)))


def _reach(at: ConfiguredLink, reach_ui: float, names: _Clock) -> ConfiguredLink:
    """The configured link with its transmitter's jittered hold and its sampler's reach raised to ``reach_ui``, the hold's delay moved
    by whole UIs (so the sampler's phase moves by them and each crosstalk path's phase stays)."""
    blocks = dict(at.link.blocks)
    tx, smp = blocks[names.tx], blocks[names.sampler]
    m = int(tx.timebase.samples_per_ui)
    whole = max(int(math.ceil(float(reach_ui) - float(tx.max_offset_ui))), 0)
    if not whole:
        return at
    new = dataclasses.replace(tx, max_offset_ui=float(tx.max_offset_ui) + whole)
    shift = int(new.delay_samples) - int(tx.delay_samples)
    if shift % m:
        raise ValueError(f"the transmitter's hold moves by {shift} samples, not whole UIs")
    blocks[names.tx] = new
    blocks[names.sampler] = dataclasses.replace(smp, phase_samples=float(smp.phase_samples) + shift,
                                            max_offset_ui=max(float(smp.max_offset_ui), float(new.max_offset_ui) + 0.25))
    return dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                            routes=list(at.link.routes)))


def link_jitter_tolerance(conf: ConfiguredLink, engine, *, settings: Mapping[str, object] | None = None, f_hz=None,
                          target: float | None = None, mask=None, min_amplitude: float = 0.02, max_amplitude: float | None = None,
                          rtol: float = 0.05, reach_ui: float = 2.5, dfe_feedback: str = "decisions", stimulus: Stimulus | None = None,
                          seed: int = 1, periods: float = 8.0, min_symbols: int = 200_000, skip_ui: int = _SETTLE_UI,
                          max_batches: int = 8, confidence: float = 0.95):
    """A link's jitter tolerance through its clock recovery in one engine: the largest sinusoidal jitter on the transmitter, at each
    frequency, at which the bit error ratio stays at the target, against a mask (the profile's ``jtol_mask`` unless one is given).

    It reads the link as :func:`link_jitter_transfer` does: its transmitter, its one clock recovery, the sampler that loop steers and
    the decision it observes, at the settings given or a design profile's search's.

    The transmitter's jittered hold and the sampler's reach are raised to ``reach_ui`` for the sweep (the hold's delay moved by whole
    UIs, so the sampler's phase follows and each crosstalk path's phase stays).

    **The walk's** (the statistical engine, the default): at each frequency the amplitude at which :func:`walk_ber` of the link with
    the sinusoid on its transmitter is the target, bracketed from the mask's amplitude (or the frequency before's tolerance) by
    doubling and halving, then bisected geometrically to ``rtol``. The walk takes the sinusoid as it takes a clock's tone: tracked at
    its own describing gain, what the loop leaves of it, A |1 - H(f)|, on the dual-Dirac bound
    (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`). Deterministic: a trial's ``(amplitude, ber, verdict)``. On a link
    that is not linear (an optical link) each trial's bit error ratio is the pattern path's, which takes the sinusoid as it takes a
    clock's tone with a loop, as :func:`link_jitter_transfer` says; the time domain's ``skip_ui`` must pass its
    loop's training. A trial whose sinusoid leaves the bang-bang loop with no lock (its detector's curve, dithered by what the loop
    leaves of the sinusoid, has no falling zero: the statistical engine refuses such a link, its loop slipping, which only a time-domain
    run shows) fails: its bit error ratio is taken as 1/2 (on the optical NRZ reference link at 1e-12, four times the mask's corner,
    from 0.8 UI peak to peak, where 0.7 UI reads 1.3e-3).

    **The time domain's**: :func:`~linkelf.core.analysis.jtol.jtol_sweep` on closed-loop runs, the sinusoid on the transmitter moving
    its symbols under the transmitter's own ``jitter_mode`` (each symbol's whole pulse, the standard's model and
    :func:`~linkelf.engines.timedomain.jtol.sj_runner`'s ``"pulse"`` mode; or each transition, a driver's edges), the curve's
    ``jitter_mode`` that mode, from another phase at each batch, and the loop started at its lock as the sinusoid leaves the signal at the first UI (as
    :func:`~linkelf.system.rx_jitter_tolerance.jitter_tolerance_link` starts a clause's loops; ``sj_runner`` starts it where it is
    given, from which a slow sinusoid's peak can make it slip); each amplitude a trial of batches of at least ``periods`` periods and
    ``min_symbols`` UI, decided by a Clopper-Pearson interval at ``confidence``. Choose a target a run can count: where a trial cannot
    decide in ``max_batches`` batches the point estimate does.

    Parameters
    ----------
    conf, engine, settings
        As :func:`link_jitter_transfer`.
    f_hz : array_like, optional
        Default: the mask's corner times 1/8, 1/4, 1/2, 1, 2, 4 and 8.
    target : float, optional
        The bit error ratio. Default the profile's ``DER_0``, which the walk reads its detector at in either case.
    mask : JtolMask, optional
        Default the profile's ``jtol_mask`` (:func:`~linkelf.profiles.jtol.mask_parameter`; the NRZ reference links' profiles hold an
        illustrative one, :func:`~linkelf.profiles.jtol.illustrative_jtol_mask`).
    min_amplitude, max_amplitude : float
        The search's range, peak to peak UI; ``max_amplitude`` default 2 (``reach_ui`` - 0.25).
    rtol : float, default 0.05
        The bisection stops when the failing amplitude over the passing one is at most 1 + rtol.
    reach_ui : float, default 2.5
    dfe_feedback : {"decisions", "known"}, default "decisions"
        The time domain's DFE fed its own decisions (the receiver as it runs) or the symbols sent (data-aided, as the walk takes the
        decisions).
    stimulus : Stimulus, optional
        The time domain's pattern. Default independent symbols.
    seed, periods, min_symbols, skip_ui, max_batches, confidence
        The time domain's runs (:func:`~linkelf.engines.timedomain.jtol.sj_runner`, :func:`~linkelf.core.analysis.jtol.ser_trial`).

    Returns
    -------
    JtolCurve
        :class:`~linkelf.core.analysis.jtol.JtolCurve`, its margins against the mask.

    Raises
    ------
    ValueError
        An engine that is neither of the two, a ``dfe_feedback`` that is neither, a link with no clock recovery routed to a sampler,
        no target, or no mask.
    """
    from linkelf.core.analysis.jtol import JtolCurve, jtol_sweep

    if engine.name not in ("statistical", "time_domain"):
        raise ValueError(f"link_jitter_tolerance runs the statistical or the time-domain engine, not {engine.name!r}")
    if dfe_feedback not in ("decisions", "known"):
        raise ValueError(f'dfe_feedback is "decisions" or "known", not {dfe_feedback!r}')
    names = _clock(conf.link)
    der_target = _profile_number(conf.profile, "DER_0")
    der_target = _target(conf, target) if der_target is None else der_target
    target = der_target if target is None else float(target)
    if mask is None:
        if conf.profile is None or "jtol_mask" not in conf.profile.parameters:
            raise ValueError("give mask=: the link's profile holds no jitter tolerance mask (jtol_mask)")
        mask = conf.profile.value("jtol_mask")
    corner = float(mask.f_hz[-1])
    f = corner * np.array([1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8]) if f_hz is None else np.atleast_1d(np.asarray(f_hz, dtype=float))
    top = 2.0 * (float(reach_ui) - 0.25) if max_amplitude is None else float(max_amplitude)
    at = _reach(_at(conf, _settings(conf, settings)), float(reach_ui), names)
    if engine.name == "time_domain":
        if dfe_feedback == "known":
            at = _known(at, names.dfe)
        run = _sj_run(at, Stimulus("random") if stimulus is None else stimulus, engine, periods=float(periods),
                      min_symbols=int(min_symbols), skip_ui=int(skip_ui), seed=int(seed), names=names)
        return jtol_sweep(run, f, target=target, min_amplitude=float(min_amplitude), max_amplitude=top, mask=mask, rtol=float(rtol),
                          max_batches=int(max_batches), confidence=float(confidence))
    def ber(fi, a):
        try:
            return _statistical_ber(_with_tone(at, 0.5 * a, fi, tx=names.tx), der_target)
        except ValueError as e:                  # the loop with no lock at this sinusoid: it slips, the trial fails
            if "lock point" not in str(e):
                raise
            return 0.5

    points, start = [], None
    for fi in f:
        a0 = float(mask.amplitude_ui(fi)) if start is None else start
        points.append(_walk_point(lambda a: ber(fi, a), float(fi), target, float(np.clip(a0, min_amplitude, top)), float(min_amplitude),
                                  top, float(rtol)))
        start = points[-1].tolerance if points[-1].tolerance > 0 else float(min_amplitude)
    tol = np.array([q.tolerance for q in points])
    m = np.asarray(mask.amplitude_ui(f), dtype=float)
    with np.errstate(divide="ignore"):
        margin = 20 * np.log10(tol / m)
    return JtolCurve(f, tol, tuple(points), m, margin, bool(np.all(tol >= m)), "statistical")


def _known(at: ConfiguredLink, dfe: str) -> ConfiguredLink:
    """The configured link with its DFE fed the symbols sent (data-aided: the decisions taken as right, as the walk takes them)."""
    blocks = dict(at.link.blocks)
    blocks[dfe] = dataclasses.replace(blocks[dfe], feedback="known")
    return dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                            routes=list(at.link.routes)))


def _sj_run(at: ConfiguredLink, stimulus: Stimulus, engine, *, periods: float, min_symbols: int, skip_ui: int, seed: int,
            names: _Clock):
    """A ``run(f_hz, amplitude_pp_ui, batch)`` for :func:`~linkelf.core.analysis.jtol.jtol_point` on the link: the sinusoid
    on the transmitter (its jittered hold moving its symbols under its own ``jitter_mode``, each symbol's whole pulse or each
    transition, which the run's ``jitter_mode`` names), starting at the angle ``batch`` times the golden angle, its peak half the
    amplitude; the loop started at its lock as the sinusoid leaves the signal at the first UI (its ``phase0_ui`` moved by the
    sinusoid's value there, as :func:`~linkelf.system.rx_jitter_tolerance.jitter_tolerance_link` starts a clause's loops: a loop left a
    sinusoid's peak from its lock can slip a whole UI on its way in); the closed-loop run counts at least ``periods`` periods and
    ``min_symbols`` UI after ``skip_ui``, seed ``seed`` plus the batch."""
    f_b = 1.0 / at.link.blocks[names.tx].timebase.ui_s
    reach = float(at.link.blocks[names.tx].max_offset_ui)

    def run(f_hz, amplitude_pp_ui, batch):
        peak = 0.5 * float(amplitude_pp_ui)
        if peak > reach:
            raise ValueError(f"a sinusoid of {peak:g} UI peak is beyond the transmitter's reach of {reach:g} UI")
        phase = float(batch) * _GOLDEN
        lk = _with_tone(at, peak, float(f_hz), phase, tx=names.tx)
        blocks = dict(lk.link.blocks)
        blocks[names.cdr] = dataclasses.replace(blocks[names.cdr], phase0_ui=float(blocks[names.cdr].phase0_ui) + peak * math.sin(phase))
        lk = dataclasses.replace(lk, link=dataclasses.replace(lk.link, blocks=blocks, aggressors=list(lk.link.aggressors),
                                                              routes=list(lk.link.routes)))
        n = int(max(float(periods) * f_b / float(f_hz), float(min_symbols))) + int(skip_ui)
        r = engine.run(lk, stimulus, n, mode="closed_loop", seed=int(seed) + int(batch), skip_ui=int(skip_ui))
        run.last = r
        return r.values["errors"]

    run.last = None
    run.jitter_mode = str(at.link.blocks[names.tx].jitter_mode)
    return run


def _walk_point(ber, f_hz, target, start, lo_cap, hi_cap, rtol):
    """The walk's tolerance at one frequency: bracketing by doubling or halving from ``start``, then geometric bisection to ``rtol``
    (:func:`~linkelf.core.analysis.jtol.jtol_point`'s search, each trial a walk's bit error ratio against the target)."""
    from linkelf.core.analysis.jtol import JtolPoint

    trials = []

    def trial(a):
        b = float(ber(a))
        verdict = "pass" if b <= target else "fail"
        trials.append((float(a), b, verdict))
        return verdict == "pass"

    a = start
    lo = hi = None
    if trial(a):
        lo = a
        while hi is None:
            if lo >= hi_cap:
                return JtolPoint(f_hz, lo, math.nan, True, False, tuple(trials), "statistical")
            a = min(lo * 2.0, hi_cap)
            if trial(a):
                lo = a
            else:
                hi = a
    else:
        hi = a
        while lo is None:
            if hi <= lo_cap:
                return JtolPoint(f_hz, 0.0, hi, False, True, tuple(trials), "statistical")
            a = max(hi / 2.0, lo_cap)
            if trial(a):
                lo = a
            else:
                hi = a
    while hi / lo > 1 + rtol:
        a = math.sqrt(lo * hi)
        if trial(a):
            lo = a
        else:
            hi = a
    return JtolPoint(f_hz, lo, hi, False, False, tuple(trials), "statistical")