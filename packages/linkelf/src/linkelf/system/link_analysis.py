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

from linkelf.blocks.link import Link
from linkelf.blocks.clock import ClockRecovery
from linkelf.blocks.clock.base import _require_live
from linkelf.blocks.receiver import DecisionFeedback, MlseDetector, Sampler
from linkelf.blocks.transmitter import JitterDoubleCountWarning
from linkelf.core.operators import distributions as P
from linkelf.core.types import Stimulus
from linkelf.profiles.base import Profile
from linkelf.profiles.stressed_rx import jitter_method
from linkelf.system.config import ConfiguredLink, at_settings

__all__ = ["walk_ber", "moved_jitter", "error_bursts", "optical_sensitivity", "JitterTransfer", "link_jitter_transfer",
           "link_jitter_tolerance"]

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

    **A clock path's phases**: a clock recovery's clock path of more than two phases puts
    each UI's sampling instant at one of its offsets (the budget's ``timing.clock_phases_ui``, centred), as many UIs at each: the
    sampler's shifts take them, with its bounded jitter's distribution about each, as the walk's own figure does. Two phases are
    the sampler's duty-cycle distortion already.

    **A clock's tone**: what the loop leaves of each periodic tone on a clock (the budget's
    ``timing.clock_tones``, a sinusoid of that peak at the sampling instants) moves the sampling instant against every symbol's pulse,
    as the time domain samples it, by the sinusoid's arcsine law (:func:`~linkelf.core.noise.jitter.timing_distribution`, the tones
    independent, with the sampler's bounded jitter), in place of a dual-Dirac at its peak through the slope at the unmoved instant.
    A slow tone moves every cursor alike against the sampler (at 124 MHz, a symbol ten UIs away moves 0.3 rad of the tone apart, which
    is left out). On the reference link at its jitter tolerance (a residual of 0.2 to 0.4 UI) the slope's first order misses the main
    cursor's fall over the offset and reads the tolerance up to 27 % high."""
    from linkelf.engines.statistical import _error_ratio as ER      # here, so that a time-domain run loads no statistical engine

    return ER.moved_jitter(result)


def walk_ber(result, *, levels_v=None) -> float:
    """The bit error ratio of a link at its sampling instant, from a walk (:class:`~linkelf.engines.statistical.walk.WalkResult`): the
    walk's own ``ber``, for a number of equally spaced levels that is a power of two (NRZ, PAM4, PAM8).

    The walk's interference at the decision (the residual ISI after the DFE, the crosstalk, the dual-Dirac jitter) is its binned PDF;
    its Gaussian terms (the receiver's and the transmitter's noise, the random jitter, any baseline wander) are taken in closed form,
    sigma_G, so that a tail far beyond the binned Gaussian's span is counted. Each level errs past the thresholds half-way to its
    neighbours: SER = (L - 1) / L sum_x q(x) [Q((A_s + x) / sigma_G) + Q((A_s - x) / sigma_G)], with L the number of levels, A_s half
    the spacing of two of them, q the binned PDF and Q the Gaussian tail; BER = SER / log2(L), one bit per error to a neighbouring
    level of Gray-coded levels. On a link that precodes it is the detector's, not the decoded one.

    **The transmitter's jitter as the pulses move** (two levels; on more, a pulse-mode transmitter's jitter is taken to first order,
    through the slope). Where the walk's transmitter moves each symbol's pulse by its offset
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

    **Each clock's jitter through its own kernel**: where the walk took its jitter so (an edge-mode transmitter, a
    sampler ahead of an Rx FFE; the budget's ``kernels``), the random offsets' error is Gaussian given the symbols, of a variance that
    depends on them (an edge moves only where the symbols step), so the error ratio holds the decided symbol and the neighbours that
    matter most, each pattern's interference exact over the bounded offsets and its random error of its own variance
    (:func:`~linkelf.engines.statistical._jitter_kernels.kernel_error_ratio`); the white offsets of the edges nearest the instant are
    read exactly over their range, since an edge's step bends there, and so is each Rx FFE tap's white sampling offset, since the
    decided symbol's sample falls off the pulse's peak whichever way it moves. Read apart from the decided symbol, with one Gaussian of the
    average variance, an edge-mode link's ratio is low wherever the jitter matters (a transition into the decided symbol both lowers
    the eye and moves with its edge): about half the time domain's count with a dual-Dirac alone, and orders of magnitude low with
    the random jitter dominant, where the error ratio given the symbols lies inside the time domain's 99 % interval from 1e-3 to
    1e-5. A tone the walk took (a clock's sinusoid,
    or what a clock recovery leaves of one) is read there by its arcsine law, as the moved pulses read a clock's tones:
    the largest at 16 to 128 phases over its period, as many as its swing over the noise needs
    (:func:`~linkelf.engines.statistical._jitter_kernels.tone_phases`), each phase's offsets moved per edge and per Rx FFE tap where
    the tone puts them, the error ratio their mean, the other tones at their peaks; the walk's own PDF and margin keep each tone at its
    peak, to first order through the slope (the annexes' form, not a bound: pessimistic against the phase, optimistic against the exact
    moves). On a one-pole link at 1e-3 a tone of 0.25 UI read at its peak gives half the time domain's count, the arcsine law lies
    inside its 99 % interval. Where a tone dominates, judge a BER
    target by this error ratio, not by the margin.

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
        A number of levels that is not a power of two (the bits an error costs are then the mapping's; the walk's ``ser`` holds), a
        walk of more than two levels read at a level table or set thresholds (its own ``ser`` and ``ber`` hold), ``levels_v`` on a walk
        of more than two levels, or a PDF changed after the budget (an ADC's quantization or clipping; the same).
    """
    b = result.budget
    if "isi_and_xtalk_pdf" not in b or "p_DD" not in b:
        raise ValueError("the walk's budget holds no interference PDF")
    from linkelf.engines.statistical import _error_ratio as ER

    if ER.pdf_changed(result):
        raise ValueError("an ADC changed the walk's PDF after its budget: read the walk's own ser and ber, summed from its PDF")
    n_levels = result.fom.get("n_levels") if result.fom is not None else None
    n_levels = 2 if n_levels is None else int(n_levels)
    if levels_v is not None:
        lv = np.asarray(levels_v, dtype=float)
        if lv.size != 2 or n_levels != 2:
            raise ValueError(f"given levels are for a walk of two levels, not {lv.size} on a walk of {n_levels}")
        threshold = 0.5 * (lv[0] + lv[1])
        return ER.gaussian_ser(b, threshold - lv[0], lv[1] - threshold)
    if n_levels & (n_levels - 1):
        raise ValueError(f"the bits a symbol error costs with {n_levels} levels are the mapping's, over more than one symbol: read the "
                         "walk's symbol error ratio, its ser")
    if n_levels > 2 and result.margins is not None:
        raise ValueError("the walk was read at its own levels and thresholds: read its ser and ber")
    return ER.error_ratios(result)[1]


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

def _light_source(link: Link) -> str:
    """The block that makes the link's light and holds its power (``power_dbm``): a laser, an EML."""
    found = [n for n, b in link.blocks.items() if b.output_domain == "field" and hasattr(b, "power_dbm")]
    if len(found) != 1:
        raise ValueError(f"the received power's search takes a link with one source of light that holds its power (power_dbm); this "
                         f"one has {len(found) or 'none'}")
    return found[0]


def _at_power(at: ConfiguredLink, x_db: float) -> ConfiguredLink:
    """The link with the light's power moved by ``x_db`` and the slicer's levels and thresholds with it, as a photocurrent scales, or a
    sequence detector's levels: the link at its settings otherwise (any link with one source of light and a block that decides at the
    levels it holds)."""
    k = 10.0 ** (x_db / 10.0)
    src = _light_source(at.link)
    blocks = dict(at.link.blocks)
    blocks[src] = dataclasses.replace(blocks[src], power_dbm=float(blocks[src].power_dbm) + float(x_db))
    for n, b in at.link.blocks.items():
        if isinstance(b, (DecisionFeedback, MlseDetector)):
            change = {"levels_v": tuple(float(v) * k for v in np.ravel(b.levels_v))}
            if getattr(b, "thresholds_v", None) is not None:
                change["thresholds_v"] = tuple(float(v) * k for v in np.ravel(b.thresholds_v))
            blocks[n] = b.with_settings(**change)
    return dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                            routes=list(at.link.routes)))


def _settle_ui(link: Link) -> int:
    """The UIs a time-domain run of ``link`` leaves out of its count by default: 1,000, or the settling it can know
    (a training schedule, a clock recovery's lock, a slow corner's five time constants), so a run of that many UIs more counts the
    symbols asked for."""
    from linkelf.engines.timedomain.engine import _SKIP_FLOOR_UI, _settling_ui

    loops = {"loops": [{"source": s} for s in dict.fromkeys(r.source for r in link.routes)]}
    return max(_SKIP_FLOOR_UI, int(_settling_ui(link, loops)[0]))


def _mode(link: Link) -> str:
    return "closed_loop" if link.routes else "open_loop"


def _count_at_power(at: ConfiguredLink, engine, x_db: float, n_symbols: int, target: float, seed: int = 1,
                    settle_ui: int | None = None):
    """The time domain's count with the light's power moved by ``x_db`` (:func:`_at_power`), about ``n_symbols`` counted: after
    ``settle_ui`` where it is given, else after the engine's own default skip, the run that much longer (:func:`_settle_ui`); closed
    loop where the link wires one."""
    from linkelf.system._designs._counted import counted

    moved = _at_power(at, x_db)
    skip = None if settle_ui is None else int(settle_ui)
    extra = _settle_ui(moved.link) if skip is None else skip
    r = engine.run(moved, Stimulus("random"), int(n_symbols) + extra, mode=_mode(moved.link), seed=int(seed), skip_ui=skip)
    return counted(r, target)


def _start_db(values: Mapping, ratio: float) -> float:
    """The received power's first trial, dB, for a search towards ``ratio`` from a run's own count (``values["errors"]``): where it
    holds errors, the change that takes its Q to the ratio's were Q proportional to the received power; with none, 3 dB less
    power; at a ratio of a half or more, 3 dB more."""
    from linkelf.system._designs._counted import _q

    e = values.get("errors")
    k, n = (int(getattr(e, "bit_errors", 0)), int(getattr(e, "n_bits", 0))) if e is not None else (0, 0)
    if k <= 0 or n <= 0:
        return -3.0
    q0 = _q(k / n)
    return 3.0 if q0 <= 0 else float(np.clip(10 * np.log10(_q(ratio) / q0), -15.0, 15.0))


def optical_sensitivity(conf: ConfiguredLink, engine=None, *, settings: Mapping[str, object] | None = None,
                        target: float | None = None):
    """An optical link's receiver sensitivity and power margin at its target bit error ratio, counted in the time-domain engine.

    An optical link's curves are not linear (a photodiode's square law, a modulator's transmission), so it runs in the time domain
    and the statistical engine refuses it. The link is run first (:func:`~linkelf.system.run.run_system`): a design
    profile's link by its profile's own receiver search unless ``settings`` are given; any other link at the settings it holds or is
    given, on random symbols, long enough for 100 errors at the target (or at 1e-6 where the target is deeper) after the engine's own
    settling skip, closed loop where it wires one. Then its received power is moved until the counted bit error ratio is the target:
    each trial a count long enough for 100 errors at the target, a secant on the Q factor, -ndtri(BER), against the received power on
    a linear scale, stopped at the first trial whose 99 % interval holds the target
    (:func:`~linkelf.system._designs._counted.power_search`). The change is read on the line through that trial and its
    neighbour, with an approximate interval: it combines the trial's count and its neighbour's (an end of the neighbour's interval
    within one standard deviation of the trial's ratio left out), stops each side at the next trial beyond the change whose count
    lies wholly on that side of the target, and held the true change in 97.45 % of synthetic repeats against the
    nominal 99 %.

    **A target too deep to count** (below 1e-6, the optical NRZ reference link's 1e-12): the received power at which the count reads
    1e-3, 3e-4 and 1e-4, each found as above, and the straight line of Q against the received power on a linear scale through those
    three points, extended to the target's Q: an extrapolation, labelled so (``method``), with the interval its points' counts give
    it (the fit's covariance; it held the true change in 99.6 % of synthetic repeats). That interval leaves out the line itself. Q is
    linear in the received power where the receiver's own noise sets it; where a noise that grows with the light (a laser's relative
    intensity noise, a photodiode's shot noise) or the link's distortion holds Q back, Q bends below the line at high power and the
    extrapolation reads optimistic, by more the further it reaches (on the optical NRZ reference link a count where its line reads 1e-6 found the line 0.05 dB optimistic there, and a
    line through that count and the three points reads its 1e-12 margin 0.07 dB lower). A design's run that made its extrapolation at the same target
    gives it as it is; at another deep target its counted points are read again; a countable target is searched as above.

    **How the power moves.** A design profile says how its receiver follows: the pluggables take the loss in their fiber's
    attenuation and solve their receiver again at each trial, as a module's host receiver holds its ADC's swing to the signal it gets;
    the optical NRZ reference link moves its laser's power with its slicer's levels. Any other link moves the power of its one source
    of light (a block with ``power_dbm``), and its slicer's levels and thresholds, or its sequence detector's levels, with the
    photocurrent, at the settings it holds or is given, each trial counted after the engine's own settling skip. Either is one real scalar on the optical field, so a fiber's
    dispersion and a laser's relative noise stay as they are, and a photodiode's shot noise follows the light.

    Parameters
    ----------
    conf : ConfiguredLink
        An optical link: one with a source of light, a photodiode and a slicer.
    engine : Engine, optional
        The time-domain engine (the default).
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
        link has room), ``power_margin_interval_db`` (a counted target's approximate interval from its trials' counts; an
        extrapolation's from its points' counts, the line's own model not in it), ``method`` (``"counted"`` or the
        extrapolation's), ``target``, ``trials`` (the received power's change, dB, the errors, the bits, the ratio and its
        interval), ``converged``, and for an extrapolation ``extrapolation`` (the line, its points and the target it was read at);
        and where the received power is known (a design profile gives it, from its launch and losses, as ``values["power"]``)
        ``rx_oma_at_target_dbm`` (the receiver's sensitivity, the received optical modulation amplitude, outer, at the target) and
        ``rx_power_at_target_dbm`` (the average received power there).

    Raises
    ------
    NotImplementedError
        The statistical engine on a link whose curves are not all linear: the message names the curved blocks and
        the time-domain engine.
    ValueError
        An engine other than the time-domain one, no target, a link with no single source of light, or settings given without
        what the design's run reads (the optical NRZ reference link's DFE levels, ``dfe.levels_v``).
    """
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.system._designs import _counted as C
    from linkelf.system.run import NoSearch, run_system

    engine = TimeDomainEngine() if engine is None else engine
    if engine.name == "statistical":
        from linkelf.engines.statistical.engine import _refuse_curved_link

        _refuse_curved_link(conf.link)
    if engine.name != "time_domain":
        raise ValueError(f"optical_sensitivity counts in the time-domain engine, not {engine.name!r}")
    goal = _target(conf, target)
    countable = max(goal, C.COUNT_FLOOR)
    design = _design(conf)
    optimizer = None if settings is None else NoSearch(dict(settings))
    tx = conf.link.blocks.get(conf.link.through[0]) if conf.link.through else None
    bits = max(int(round(math.log2(int(getattr(tx, "n_levels", 2) or 2)))), 1)
    if design is not None and design.run is not None:
        r = run_system(conf, engine, optimizer=optimizer)
    else:                                   # a link of blocks: a count of its own at the settings it holds or is given
        _light_source(conf.link)
        r = run_system(conf, engine, optimizer=optimizer, stimulus=Stimulus("random"),
                       n_symbols=C.symbols_for(countable, bits) + _settle_ui(conf.link), seed=1, mode=_mode(conf.link))
    at = r.link
    if design is not None and design.count_at_power is not None:
        count_at = lambda x, n: design.count_at_power(conf, dict(r.settings), conf.profile, engine, x, n, 1)   # noqa: E731
    else:
        _light_source(at.link)
        count_at = lambda x, n: _count_at_power(at, engine, x, n, countable)   # noqa: E731
    stressed = (r.search or {}).get("stressed") if isinstance(r.search, Mapping) else None
    first = C.STRESS_POINTS[0] if goal < C.COUNT_FLOOR else goal
    start = -float(stressed["loss_db"]) if stressed else _start_db(r.values, first)
    e = r.values.get("extrapolation")
    if goal < C.COUNT_FLOOR:                # an extrapolation: the run's own at this target, its points read again, or made here
        if e is None or e.get("target") != goal:
            e = (C.reread(e, goal) if e is not None and len(e.get("points") or ()) >= 2
                 else C.extrapolated(count_at, goal, bits, start_db=start))
        x = e["x_db"]
        lo, hi = e.get("x_interval_db", (math.nan, math.nan))
        sens = {"power_margin_db": -x, "power_margin_interval_db": (-hi, -lo), "method": e["method"], "extrapolation": e,
                "trials": e["searches"], "converged": e["converged"], "target": goal}
    else:
        s = C.power_search(lambda x_db: count_at(x_db, C.symbols_for(goal, bits)), goal, start_db=start)
        x = s["x_db"]
        lo, hi = s["x_interval_db"]
        sens = {"power_margin_db": -x, "power_margin_interval_db": (-hi, -lo), "method": "counted", "trials": s["trials"],
                "converged": s["converged"], "seconds": s["seconds"], "target": goal}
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
    puts it). A link whose curves are not all linear is refused."""
    from linkelf.engines.statistical.engine import _refuse_curved_link
    from linkelf.engines.statistical.walk import walk

    _refuse_curved_link(at.link)
    return walk(at, der_target=der_target, crosstalk_phase="stated").clock


def _statistical_ber(at: ConfiguredLink, der_target: float) -> float:
    """The bit error ratio as the statistical engine takes the link: :func:`walk_ber` of the walk. A link whose curves are not all
    linear is refused."""
    from linkelf.engines.statistical.engine import _refuse_curved_link
    from linkelf.engines.statistical.walk import walk

    _refuse_curved_link(at.link)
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
    return int(cdr.loop_design().update_ui), int(cdr.latency_ui), int(delay)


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

    **A link that is not linear** (an optical link's photodiode, a modulator's curve): the statistical engine refuses it, naming its
    curved blocks, and the time domain's runs give its transfer; they need a ``settle_ui`` past its loop's training
    (``train_ui``).

    **What it reads of the link**: its transmitter (the through path's first block), its one clock recovery
    (:class:`~linkelf.blocks.clock.base.ClockRecovery`), the sampler that loop steers and the decision it observes. The settings, when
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
    NotImplementedError
        The statistical engine on a link whose curves are not all linear: the message names the curved blocks and
        the time-domain engine, which runs it.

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
    if engine.name == "statistical":
        from linkelf.engines.statistical.engine import _refuse_curved_link

        _refuse_curved_link(conf.link)                          # a curved link: the time domain's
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
                          float(amplitude_ui), math.nan, float(cdr.loop_design().kp), float(cdr.loop_design().ki), U, L, c)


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


def following_sampler(link: Link, reach_ui: float) -> Link:
    """The link with every sampler that wraps its offset into one UI following it instead, ``reach_ui`` and a quarter UI either way.

    A wrapped offset keeps each sample in its own UI, as a phase rotator's decisions are counted by a checker that finds its place
    again at once. A clock that follows a sinusoid of more than half a UI of peak leaves that UI and comes back, so its wrapped
    samples are paired with the wrong symbols and a receiver that tracks the sinusoid reads errors it does not make: about 1 UI peak
    to peak is the most a wrapped sampler can show. A link whose samplers do not wrap is returned as it is."""
    wrapped = {n: b for n, b in link.blocks.items() if isinstance(b, Sampler) and b.offset_wrap}
    if not wrapped:
        return link
    blocks = {**link.blocks, **{n: dataclasses.replace(b, offset_wrap=False, max_offset_ui=max(float(b.max_offset_ui),
                                                                                               float(reach_ui) + 0.25))
                                for n, b in wrapped.items()}}
    return dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=list(link.routes))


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
    UIs, so the sampler's phase follows and each crosstalk path's phase stays). In the time domain a sampler that wraps its offset into
    one UI follows the clock for the sweep instead, as far as ``reach_ui`` (:func:`following_sampler`): wrapped, it could show no
    tolerance above about 1 UI peak to peak.

    **The walk's** (the statistical engine, the default): at each frequency the amplitude at which :func:`walk_ber` of the link with
    the sinusoid on its transmitter is the target, bracketed from the mask's amplitude (or the frequency before's tolerance) by
    doubling and halving, then bisected geometrically to ``rtol``. The walk takes the sinusoid as it takes a clock's tone: tracked at
    its own describing gain, what the loop leaves of it, A |1 - H(f)|, on the dual-Dirac bound
    (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`). Deterministic: a trial's ``(amplitude, ber, verdict)``. A link
    that is not linear (an optical link) is refused by the statistical engine, naming its curved blocks: its tolerance
    is the time domain's, whose ``skip_ui`` must pass its loop's training. A trial whose sinusoid leaves the bang-bang loop with no
    lock (its detector's curve, dithered by what the loop leaves of the sinusoid, has no falling zero: the statistical engine refuses
    such a link, its loop slipping, which only a time-domain run shows) fails: its bit error ratio is taken as 1/2.

    **The time domain's**: :func:`~linkelf.core.analysis.jtol.jtol_sweep` on closed-loop runs, the sinusoid on the transmitter moving
    its symbols under the transmitter's own ``jitter_mode`` (each symbol's whole pulse, the standard's model and
    :func:`~linkelf.engines.timedomain.jtol.sj_runner`'s ``"pulse"`` mode; or each transition, a driver's edges), the curve's
    ``jitter_mode`` that mode, from another phase at each batch, and the loop started at its lock as the sinusoid leaves the signal at the first UI (as
    :func:`~linkelf.system.rx_jitter_tolerance.jitter_tolerance_link` starts a clause's loops; ``sj_runner`` starts it where it is
    given, from which a slow sinusoid's peak can make it slip); each amplitude a trial of batches of at least ``periods`` periods and
    ``min_symbols`` UI, decided by a Clopper-Pearson interval at ``confidence``. Choose a target a run can count: where a trial cannot
    decide in ``max_batches`` batches the point estimate does. A bang-bang loop under a large sinusoid beyond its bandwidth has a false lock: its edge curve averaged over the sinusoid gains a second stable zero once the peak passes about 0.707 UIpp, so a loop started 0.27 to 0.40 UI off its lock can stay there with many errors. Started at its lock, as here, the figures hold.

    Parameters
    ----------
    conf, engine, settings
        As :func:`link_jitter_transfer`.
    f_hz : array_like, optional
        Default: the mask's corner times 1/8, 1/4, 1/2, 1, 2, 4 and 8.
    target : float, optional
        The bit error ratio. Default the profile's ``DER_0``, which the walk reads its detector at in either case.
    mask : JtolMask, Profile or str, optional
        A mask, or a stressed receiver profile (or its name) whose test's mask it is
        (:func:`~linkelf.profiles.stressed_rx.jitter_method`). Default the profile's ``jtol_mask`` (:func:`~linkelf.profiles.jtol.mask_parameter`; the NRZ reference links' profiles hold an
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
    NotImplementedError
        The statistical engine on a link whose curves are not all linear: the message names the curved blocks and
        the time-domain engine, which runs it.
    LinkError
        A link whose clock recovery is not live (a locked or stated loop has no slew limit or slip, which a jitter
        tolerance exists to find).
    """
    from linkelf.core.analysis.jtol import JtolCurve, jtol_sweep

    _require_live(conf.link, "a jitter tolerance")
    if engine.name not in ("statistical", "time_domain"):
        raise ValueError(f"link_jitter_tolerance runs the statistical or the time-domain engine, not {engine.name!r}")
    if engine.name == "statistical":
        from linkelf.engines.statistical.engine import _refuse_curved_link

        _refuse_curved_link(conf.link)                          # a curved link: the time domain's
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
    elif isinstance(mask, (str, Profile)):
        mask = jitter_method(mask).mask
    corner = float(mask.f_hz[-1])
    f = corner * np.array([1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8]) if f_hz is None else np.atleast_1d(np.asarray(f_hz, dtype=float))
    top = 2.0 * (float(reach_ui) - 0.25) if max_amplitude is None else float(max_amplitude)
    at = _reach(_at(conf, _settings(conf, settings)), float(reach_ui), names)
    if engine.name == "time_domain":
        at = dataclasses.replace(at, link=following_sampler(at.link, float(at.link.blocks[names.tx].max_offset_ui)))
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
    ``min_symbols`` UI after ``skip_ui``, seed ``seed`` plus the batch. Where the receiver's errors propagate the run gives the count
    with its dispersion and events, and ``run.floor`` the link's own for few of them, measured once without the sinusoid;
    else the count alone, errors independent."""
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    floor = PropagationFloor(at, stimulus, engine=engine, mode="closed_loop", seed=int(seed), skip_ui=int(skip_ui))
    clustered = floor.needed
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
        count, spread = r.values["errors"], r.values.get("error_clustering")
        if clustered and spread is not None:
            return int(count.symbol_errors), int(count.n_symbols), float(spread.dispersion), int(spread.events)
        return count

    run.last = None
    run.floor = floor if clustered else None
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