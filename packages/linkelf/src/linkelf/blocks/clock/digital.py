"""The digital phase-interpolator clock recovery, :class:`DigitalCdr` (the details; the clock path).

Stonick's DPLL-based CDR (ISSCC 2011 tutorial T5): a phase detector (bang-bang or Mueller-Muller, core functions of
:mod:`linkelf.core.signal.dsp.cdr`), a digital proportional-plus-integral loop filter and a phase interpolator
(:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`). Its analysis at the lock is
:mod:`linkelf.core.analysis.clock_path`. It is a :class:`~linkelf.blocks.clock.base.ClockRecovery`, read by every engine through that
contract.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

from linkelf.blocks.base import Knob, ProcessResult
from linkelf.blocks.clock.base import ClockRecovery, JitterTerm, PhaseDetector
from linkelf.core.signal.dsp.cdr import bb_transition_density, cdr_chunk, cdr_new, cdr_timing
from linkelf.core.types import Chunk, SettingUpdate, TimeBase

__all__ = ["DigitalCdr", "vote_gain_factor"]

#: the phase a step's lag may reach before a bang-bang detector reads the other way and the loop slips, UI: the unstable point
#: half a UI from the lock (:meth:`DigitalCdr.slew_bound_ui_per_ui`)
_SLIP_LAG_UI = 0.5


def _floor_sig(x: float, digits: int = 4) -> float:
    """``x`` > 0 rounded down to ``digits`` significant digits, so a largest value quoted in a message is itself inside (3.815 printed for 3.8147 was refused)."""
    e = math.floor(math.log10(x)) - digits + 1
    v = math.floor(x / 10.0 ** e) * 10.0 ** e
    while v > x:                                       # the float's own rounding
        v = math.nextafter(v, 0.0)
    return float(f"{v:.{digits}g}") if float(f"{v:.{digits}g}") <= x else v


def vote_gain_factor(n_outputs: int, density: float) -> float:
    """The small-signal gain of a majority vote over ``n_outputs`` detector outputs, against their sum's.

    Each output is 0 with probability 1 - p (no transition it uses) and +-1 otherwise, +1 with probability (1 + x) / 2 for a small
    bias x; the sum's mean is n p x, the vote's (the sign of the sum, a tie voting 0) is found by enumerating the outcomes, and the
    factor is the ratio of their slopes at x = 0. Exact for that model: the outputs independent, the transitions' density p.

    Examples
    --------
    >>> from fractions import Fraction
    >>> Fraction(vote_gain_factor(4, 0.5)).limit_denominator(1000)           # random NRZ: Stojanovic's thesis, Eq. 2.11
    Fraction(35, 64)
    >>> Fraction(vote_gain_factor(4, 0.75)).limit_denominator(1000), Fraction(vote_gain_factor(4, 1.0)).limit_denominator(1000)
    (Fraction(233, 512), Fraction(3, 8))
    """
    n, p = int(n_outputs), float(density)
    if n < 1 or not 0 < p <= 1:
        raise ValueError("a vote over at least one output, at a transition density in (0, 1]")
    slope = 0.0
    for k in range(n + 1):                                   # k outputs carry a transition
        pk = math.comb(n, k) * p ** k * (1 - p) ** (n - k)
        for j in range(k + 1):                               # j of them +1: d/dx of P(j) at x = 0 is C(k, j) (2j - k) / 2^k
            vote = np.sign(2 * j - k)
            if vote:
                slope += pk * vote * math.comb(k, j) * (2 * j - k) / 2.0 ** k
    return slope / (n * p)


@dataclass
class DigitalCdr(ClockRecovery):
    """The digital phase-interpolator clock recovery: Stonick's DPLL-based CDR (ISSCC 2011 tutorial T5), a
    :class:`~linkelf.blocks.clock.base.ClockRecovery`. A detector (``detector="bb"``, bang-bang on the sampler's edge samples, or
    ``"mm"``, Mueller-Muller on the slicer's input), a digital proportional-plus-integral filter and a phase interpolator: a loop block
    of its own (:mod:`linkelf.core.signal.dsp.cdr`), off the through path. "A digital bang-bang CDR" is ``DigitalCdr(detector="bb")``.

    It observes the decision block (``observe``, default the last block of the through path):
    its output (the slicer input) and its ``"symbols"``, plus the sampler's edge samples for a
    bang-bang detector; every ``update_ui`` UI it updates the loop and sends the sampler its phase,
    applied ``latency_ui`` UI after the update. The engine wires it in closed-loop mode from a route
    ``link.add_route(cdr, sampler, "timing", latency_ui)`` to a ``Sampler(timing_input=True)``; the
    route's latency is the CDR's (at least 1 UI, the link contract's positive latency). With no timing route the time domain does not
    run it, in either mode, and says so; a walk takes it as wired.

    Process view: input a ``"samples"`` chunk (the observed slicer input) with ``settings``
    ``SettingUpdate("symbols", decisions, apply_at_symbol=start)`` and, for ``detector="bb"``,
    ``SettingUpdate("edges", values, apply_at_symbol=first_ui)``, and with ``train_ui`` the transmitted symbols as
    ``SettingUpdate("known", symbols, apply_at_symbol=first_symbol)``, each continuing the last; output a ``"timing"`` chunk: the
    phases (UI) of the UIs the loop has now decided, from the first not handed out before. Observable
    ``"updates"``: rows ``(ui, error_ui, phase_ui, integral_ui)`` of the updates done. A decision of -1 is a UI with no decision
    yet, which gives no detector output.

    Observing a sequence detector (an :class:`MlseDetector`), whose decisions come ``depth`` UI after their inputs:
    the engine hands the loop each decision with its own input at the UI the decision is made, and as the slicer input the target's
    error, the input less the target's post-cursors times the decisions before it
    (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`), so the Mueller-Muller detector locks where a DFE with the target's
    taps does and a bang-bang detector pairs each decision with its own edge sample. The first ``depth`` UIs carry no decision. The
    loop's decisions then reach it ``depth`` plus the cursors of the Rx FFEs before it UI after their samples, which the engines take
    from the wiring (``decision_delay_ui``, below). The delay is in the loop, so any route latency runs; a faster loop shows it as a
    higher peaking.

    ``decision_delay_ui``: how many UI the decisions the loop reads reach it after their samples. None, the default: every engine
    takes it from the wiring, as the sum of the cursors of the Rx FFEs (:class:`SymbolFFE`, a bypassed one delays
    nothing) on the through path between the sampler and the observed block, plus the observed block's ``depth`` when it is a
    sequence detector; the time-domain engine, its S-curve measurement and the statistical walk alike. A value given must be that one: every engine refuses another, naming the value needed. A bang-bang detector pairs
    each decision with the edge sample of that many UI before; the linear model of the loop
    (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`) and the statistical engine take it as a delay in the loop; a
    Mueller-Muller detector in the time domain reads each decision with its own slicer input, so nothing it computes depends on it.
    Run by itself, outside an engine's closed loop, the block has no wiring and takes None as 0.

    ``n_levels`` is the levels of the decisions it reads, its lane's transmitter's: :func:`~linkelf.system.config.configure` refuses
    a link whose clock recovery and through path disagree.

    ``pd_gain`` is a design value for scaling the gains, not a detector setting: it turns the mean detector
    output into a phase error, so that ``kp`` and ``ki`` mean what :func:`~linkelf.core.signal.dsp.cdr.loop_gains`
    designed. The tool :func:`linkelf.engines.timedomain.s_curve.measure_s_curve` supplies it, with the
    lock point, from the link with the loop open, above the blocks; the
    block holds no selection logic. A gain can still be given directly. The loop then runs at ``kp`` and ``ki`` times the
    detector's own gain over ``pd_gain`` (the slope of its S-curve at the lock), so a ``pd_gain`` that is not that gain moves the
    loop's bandwidth off its design, in every engine alike: the statistical engine takes the detector's gain from the pulse or the
    patterns at the lock and the loop at those gains, as the time domain runs it.

    ``start_ui``: a mode schedule for start-up: before this symbol index the loop sees no
    detector output, so it holds ``phase0_ui``. The updates keep their schedule.

    ``freeze_ui``: a mode schedule as for the other loops: Live until that symbol index, then Fixed at
    the phase reached, not the ideal one. The updates keep their schedule and change nothing, and the integral
    holds too, so a frozen loop no longer tracks a frequency offset. The statistical walk reads a tracking loop at its lock, so it
    leaves a freeze out and says so (:meth:`lock_model_omits`): at 100 ppm frozen at 5,000 UI the time
    domain slipped where the walk's figure did not move.

    Acquisition: the loop starts at ``phase0_ui`` with no integral, so under a frequency offset of the sampler's clock a
    second-order loop pulls in with a phase transient while its integral builds. A transient past half a UI slips a cycle: the
    detector's curve repeats each UI, so past that point it pulls toward the next symbol and its integral turns the other way, and a
    loop that does not catch the next lock point runs off, its offset then held at the sampler's reach (``max_offset_ui``, whose
    clipped UIs the engine warns of). Whether a pull-in holds depends on the noise as well as on the loop and the offset: on the noisy
    bang-bang validation link at 100 ppm some seeds slip within the first few thousand UI, and an interpolator's table error adds to
    the transient, so its quadrature table slips at more seeds than an ideal interpolator. A run that measures the locked loop skips the pull-in and checks that
    it held (its symbol errors, the clipped UIs).

    Decision-directed, the loop reads the slicer's decisions, which a phase far from the lock point makes wrong: on the CDR validation's
    PAM4 link the eye is closed 0.385 UI from the lock, where a Mueller-Muller loop started late takes about 2.3 times the time the
    loop driven by its detector's mean takes (1,521 against 657 UI); started early it
    runs off, its offset held at the sampler's reach, and so does a bang-bang loop started late.

    ``train_ui``: a training schedule. Until this symbol index the detector reads the transmitted symbols in place of the
    decisions, as a receiver reads a link's training pattern, and from it the decisions; the updates keep their schedule, and the
    decisions the run counts are the slicer's throughout. None, the default: no training, decision-directed from the start. The
    symbol of the observed UI k is symbol k - ``known_delay_ui``; None, the default: the engine sets it to the delay of the decisions
    the loop reads, as the wiring gives it (``decision_delay_ui`` above: the cursors of the Rx FFEs between the sampler and the
    observed block, a bypassed one delaying nothing, and on a sequence detector its ``depth`` as well), as a data-aided DFE's feedback
    is aligned. A value may be given,
    below 0 too: where the sampler's ``phase_samples`` is past
    the link's own delay, its UIs decide later symbols (the run's ``delay_ui`` is below 0), and the loop reads the symbol of a UI only
    once the sampler has taken that UI, so it has been sent; a symbol that has not been given is refused. A run whose count pairs the
    decisions with other symbols than the schedule read warns, naming the value to give. On a sequence detector the engine takes the
    target's error with the transmitted symbols too while the loop trains. Refused: a transmitter that precodes (the slicer then decides
    other symbols than those sent). From 0.385 UI on the validation link a trained loop locks in its model's time, where the
    decision-directed one does not.

    The Mueller-Muller detector reads the slicer input, and a decision-directed DFE fed wrong decisions while the eye is closed changes
    it: give the DFE the same schedule (:class:`DecisionFeedback`'s ``train_ui``) and the loop reads, while it trains, the slicer input
    of correct decisions, the curve the model takes (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` with ``"known"``). A
    bang-bang detector reads the edge samples and the levels alone, so a DFE's schedule changes nothing for it.

    The statistical engine reads the loop at its lock: the walk takes its lock point and its jitter transfer, steady state, and none reads its start (``phase0_ui``, ``start_ui``, ``train_ui``). A training schedule changes
    only how a time-domain run reaches the lock, and how long its first UIs take. A Mueller-Muller loop is taken as the time domain
    runs it: its lock is the falling zero of its detector's S-curve on what it reads, the slicer's input after the Rx
    FFE and the DFE's first tap (the walk: the pulse through the Rx FFE's taps, read between its samples as the sampler reads a
    waveform), every decision is read at that instant itself, between grid samples too, and the
    loop runs at the detector's gain there over ``pd_gain``.

    The phase interpolator: ``pi_steps_per_ui`` rounds the applied phase to its step (an integer or not), or
    ``interpolator``, a :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`, applies the phase of the code
    the loop's phase rounds to, from its code-to-phase table: one lookup per update, the table indexed modulo its turn. Not both:
    the interpolator holds its own resolution. The statistical engine counts what an ``interpolator`` adds at the sampling
    instants (its table's tones under a frequency offset and its rounding, :func:`~linkelf.core.analysis.clock_path.interpolator_jitter`).
    ``pi_steps_per_ui`` alone is an ideal interpolator of that step: the statistical engine counts its rounding for a Mueller-Muller
    loop as for ``PhaseInterpolator(steps_per_ui=pi_steps_per_ui)`` (the step squared over 12 or over 6, no tones), and
    a bang-bang loop holds it in its hunting, the loop's orbit with no drift, and under a drift in the loop's orbit under the drift,
    which the walk runs with the interpolator looked up inside (:func:`~linkelf.core.analysis.clock_path.bb_orbit`).
    A bang-bang loop's S-curve in the statistical engine is on the loop's own decisions, their error ratio at each offset.

    No linear view: its linearized model is :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`, a transfer
    on timing, not on the signal.

    **The digital model's details**, each off by default, so the loop is today's to the bit:

    - ``vote``: decimation by majority vote. Each update's error is the sign of the sum of its detector outputs' signs, a tie voting
      0, over ``pd_gain``, in place of their mean over ``pd_gain``. Its small-signal gain against the sum's depends on the share of
      UIs with an output: 35/64 of the sum's over 4 outputs of random NRZ (Stojanovic's thesis, Eq. 2.11), so ``pd_gain`` is then the
      vote's gain at the lock (:meth:`vote_gain` gives the factor), and every engine's model of the loop runs at it. The statistical
      walk takes the vote through :meth:`loop_design` (its ``vote``): the loop's gain at the vote's slope,
      its update's law (:func:`~linkelf.core.signal.dsp.cdr.vote_mean`) on the detector's curve, so a tone's describing gain and
      the hunting see its saturation, and its own noise from the vote's output variance at the lock
      (:func:`~linkelf.core.signal.dsp.cdr.vote_variance`); its slew bound, an upper estimate, is at the saturated rate,
      1 - (1 - p_t)^U of the update's outputs (:meth:`slew_bound_ui_per_ui`). A bang-bang detector's only: a Mueller-Muller
      detector's outputs are voltages, whose vote's gain is not derived here, and a vote on one is refused. With an edge comparator's offset
      (``edge_offset_v``) the walk refuses a vote: the offset makes NRZ's outputs alternate between a rising transition's mean +mu
      and a falling one's -mu, so the vote's gain, law and variance are not those of identically distributed outputs, which the walk
      reads (at U = 16 and 0.08 V the time domain's |H| at the walk's bandwidth read 1.18 times the walk's, a narrower loop than the
      one run): run it in the time domain, which holds it; :meth:`lock_model_omits` names it.
    - ``freq_bits`` and ``freq_lsb_ppm``: the integral (frequency) register's word length, signed, and the weight of its least
      significant bit as a frequency. Its value is held within +-(2^(bits - 1) - 1) LSB (symmetric: the extra negative code of two's
      complement is not used), so the largest frequency offset it holds is that range, :meth:`frequency_range_ppm`; beyond it the
      integral saturates and the proportional path holds the rest, a lag of (nu U - max) / kp. Each update's increment ``ki e`` is
      truncated toward zero to whole LSBs (the bits below dropped), so an increment below one LSB is lost: the integral stops where
      ki e falls below one LSB, leaving an error below LSB / ki, and a frequency offset nu (UI per UI) whose increment at the
      first-order lag, ki nu U / kp, is below one LSB is not tracked at all, and leaves that lag, nu U / kp UI. ``freq_lsb_ppm``
      alone: no saturation. On a bang-bang detector an update's error is at most 1 / ``pd_gain`` (the mean of U signs, or a vote's
      sign), so an integral whose largest step ki / ``pd_gain`` is below one LSB never moves, in any engine: a second-order design
      that runs as a first-order loop, refused where it is built, naming both (its defect), with the
      largest LSB that steps, rounded down. A largest step at or above one LSB moves the integral only on the updates whose
      transitions are enough to carry an LSB: with the detector saturated its mean step is sum_n Bin(U, p_t)(n) trunc(r n / U) LSB
      per update for the mean, r = ki / (``pd_gain`` LSB), which at U = 16 is 1.5e-5 LSB at r = 1.03 (8.3 million updates to a
      range of 127 LSB) and 0.011 at r = 1.27. The slew bound, an upper estimate,
      counts the range only as far as a step takes the register with no slip, and the walk's warning names a register a step
      does not take to its range by that estimate (:meth:`slew_bound_ui_per_ui`, :meth:`lock_model_omits`).
    - ``phase_frac_bits``: the phase register's fraction bits below the interpolator's code. The phase is held on a grid of the
      interpolator's step over 2^bits: its top bits drive the interpolator (the code the phase rounds to) and the bits below are its
      dither, the share of updates on the next code. Needs an interpolator's resolution.
    - ``edge_offset_v``: an offset of the bang-bang detector's edge comparator, V: it reads sign(edge - ``edge_offset_v``). On an
      edge of slope S at its crossing a rising transition reads late by ``edge_offset_v`` / S and a falling one early by as much, so
      with as many of each the lock stays and the detector's curve gains a dead zone of half-width ``edge_offset_v`` / S; under a
      Gaussian jitter sigma its gain at the lock falls by exp(-(``edge_offset_v`` / S)^2 / (2 sigma^2)). PAM4's transitions cross
      at their own slopes, so its curve is a mixture of each transition's shift ``edge_offset_v`` / S_i: the walk reads each
      transition's own (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`'s ``edge_offset_v``), not
      one closed form. On NRZ a rising transition's mean output is +mu and a falling one's -mu at the lock, and they alternate, so
      that part of the output is at high frequency and the loop leaves it: the walk takes the detector's own noise as
      p_t (1 - mu^2) (within 3 % of the time domain's tracked phase at 0.02 and 0.08 V on the clock-recovery bench's ideal
      link, against 0.60 with p_t).
    - ``pi_bits`` with ``pi_ui_per_turn``: the interpolator's resolution as a number of bits N, 2^N codes per turn of its clock and
      a step of ``pi_ui_per_turn`` / 2^N (a 7-bit interpolator on a clock of 4 UI per turn: 128 codes, 32 steps per UI). Beside
      ``pi_steps_per_ui`` it must give the same step (refused otherwise, both named); with ``interpolator`` the interpolator holds
      its own (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`'s ``bits``).

    **Latency**. Stonick's tutorial counts a loop's latency N from the middle of the update's
    detector outputs; the average over an update of U UI delays by (U + 1) / 2 of them, so the tutorial's N corresponds to
    ``latency_ui`` of about N - 2.5 at an update of 4 UI: at the tutorial's N = 20, 30 and 40 UI, peaking of 0.17, 3.17 and 8.15 dB
    published (0.168, 3.174 and 8.146 dB in its model), and 0.179, 3.178 and 8.141 dB in this loop's model at ``latency_ui`` =
    17.5, 27.5 and 37.5 (interpolated between the whole numbers,
    ``latency_count``).

    **A false lock beyond the bandwidth**. Past the loop's bandwidth at a large sinusoidal jitter, a loop
    started 0.27 to 0.40 UI off its lock can stay there, on a second zero of its averaged curve. The jitter tolerance builders start
    every loop at its lock, so their figures hold.

    **What it reports**: :meth:`~linkelf.blocks.clock.base.ClockRecovery.lock_report`, whether a live run
    locked, when, and its slips, which the time-domain engine gives in ``values["loops"][name]["lock"]``.

    **Its reference clock**: ``reference_clock``, a :class:`~linkelf.blocks.clock.base.ReferenceClock`, the
    clock its interpolator takes, with its random jitter, dual-Dirac and phase noise (a profile, a PLL's output or a timing
    spectrum, its spurs as tones). It moves the data and the edge samples alike, inside the loop, so the loop follows its slow part
    and leaves the rest through 1 - H(f): in a run its offsets are added to the phases the loop hands out, drawn from a generator
    spawned from the block's own (its clock path's realization unmoved, the same realization in every mode); the walk takes them as it takes the clock path's (:meth:`clock_terms`). None, the default:
    no jitter of its own, every run as before.

    **Its modes**: ``mode``, ``"live"`` (the default, every run as before), ``"locked"`` or
    ``"stated"``; a profile names it as any parameter.

    - ``"live"``: a time-domain run closes the loop on its own decisions, UI by UI.
    - ``"locked"``: the loop's linear model at its lock moves the sampler. Before the run the time domain reads the detector's gain K
      and lock point: with ``lock_from="measure"`` (the default) from its S-curve on the link with the loop open
      (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` over a UI and every 0.01 UI about the lock, the run's stimulus
      and seed), the gain the curve's slope at the lock, a straight line within 0.02 UI of it (a line over a wider window is a
      secant, low on a curve as narrow as the window); with
      ``lock_from="given"`` from the block, ``pd_gain`` as the gain and ``phase0_ui`` as the lock point (a design that measured them
      already). The run then steps the loop's own update (:func:`~linkelf.core.signal.dsp.cdr.cdr_loop`: the interval's mean over
      ``pd_gain``, the integral, the latency, the decision delay, the interpolator's rounding or table and the registers' word lengths,
      the same arithmetic as the live loop) with the detector replaced by its linear model at the lock: each UI's output is
      K (lock + theta - tau_edge), theta the data's own timing at that edge (the transmitter's jitter, drawn as the transmitter draws
      it from a copy of its generator; in ``"edge"`` mode the transition's own offset, in ``"pulse"`` mode the mean of its two
      symbols'), tau_edge the edge sample's instant (the loop's applied phase, its clock path, its reference clock and the sampler's
      own jitter, drawn as the sampler draws it), plus the detector's own noise about its slope, white per update, of the variance the
      statistical engine's operating point gives (Bussgang, with the held phase's aliases, :func:`~linkelf.core.analysis.clock_path.bb_operating_point` at the given gain and lock with ``aliases=True``). So the data's
      timing is followed through H(f), every clock inside the loop is left through 1 - H(f), each from its own realization (a white
      jitter, a spectrum and a tone alike), and the interpolator's rounding acts as the loop holds it. The loop starts at its lock
      with no integral: there is no acquisition. **A linear loop**: no slew limit, no slip, no second zero of the curve; a run warns
      (:class:`~linkelf.blocks.clock.base.LockedClockWarning`) where a tone's slope passes
      :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of the loop's slew bound at its transition density, where a tone's
      describing gain at its residual is off K by more than :data:`~linkelf.blocks.clock.base.LOCKED_GAIN_SHARE`, where the
      interpolator's step times K passes the curve's plateau (the transition density: the linear pull at one code from the lock
      overstated, so the rounding's dither reads low), and where a frequency offset or a spread spectrum is on a clock (no drift is studied in the locked mode yet), naming the
      live mode. Refused (:class:`~linkelf.blocks.link.LinkError`, naming the block): a curve with no falling zero, a loop that is
      not stable at K (it hunts: its linear model does not hold), a loop whose phase at the lock spreads more than an eighth of a UI
      RMS (it slips), a measured curve sharper than its measurement (no spread to read), a Mueller-Muller detector (its own noise from the transmitter's
      jitter is a recorded gap) and a majority vote (its law is not linear). The jitter tolerance and stressed-input builders
      refuse a loop that is not live.
    - ``"stated"`` (the bypass): the same stepping at the loop's design (K = ``pd_gain``, the lock at ``phase0_ui``), with no
      detector noise, no rounding and no registers: the clock's jitter is only what is stated, the reference clock's and the clock
      path's (through 1 - H(f)), the sampler's own (through 1 - H(f)) and the data's timing (through H(f)).

    The time domain reports the locked mode's figures in ``values["loops"][name]["locked"]``: the lock, the gain, the stability,
    each jitter term with its size and the share the loop tracks, and the detector's own noise. The statistical engine reads the loop
    at its lock in every mode.
    """

    name: str
    timebase: TimeBase
    kp: float
    ki: float = 0.0
    detector: str = "mm"
    update_ui: int = 16
    latency_ui: int = 1
    pd_gain: float = 1.0
    n_levels: int = 4
    phase0_ui: float = 0.0
    pi_steps_per_ui: float | None = None
    transitions: str = "symmetric"
    decision_delay_ui: int | None = None
    observe: str | None = None
    start_ui: int = 0
    freeze_ui: int | None = None
    noise: tuple = ()
    interpolator: object = None
    train_ui: int | None = None
    known_delay_ui: int | None = None
    vote: bool = False
    freq_bits: int | None = None
    freq_lsb_ppm: float | None = None
    phase_frac_bits: int | None = None
    edge_offset_v: float = 0.0
    pi_bits: int | None = None
    pi_ui_per_turn: float | None = None
    clock_path: object = None
    reference_clock: object = None
    mode: str = "live"
    lock_from: str = "measure"
    KNOBS = (Knob("kp", "value"), Knob("ki", "value"), Knob("update_ui", "value", "UI"),
             Knob("latency_ui", "value", "UI"))

    def __post_init__(self):
        self._refuse_noise()
        from linkelf.blocks.clock.base import CLOCK_MODES, LOCK_FROM, ReferenceClock

        if self.mode not in CLOCK_MODES:
            raise ValueError(f"{self.name}: mode is one of {CLOCK_MODES}, not {self.mode!r}")
        if self.lock_from not in LOCK_FROM:
            raise ValueError(f"{self.name}: lock_from is one of {LOCK_FROM}, not {self.lock_from!r}")
        if self.reference_clock is not None and not isinstance(self.reference_clock, ReferenceClock):
            raise TypeError(f"{self.name}: reference_clock is a ReferenceClock, not {type(self.reference_clock).__name__}")
        if self.train_ui is not None and not (isinstance(self.train_ui, (int, np.integer)) and self.train_ui >= 0):
            raise ValueError(f"{self.name}: train_ui is a symbol index, 0 or more, not {self.train_ui!r} (None: no training)")
        if self.known_delay_ui is not None and not isinstance(self.known_delay_ui, (int, np.integer)):
            raise ValueError(f"{self.name}: known_delay_ui is a whole number of UI, not {self.known_delay_ui!r}")
        if self.detector not in ("bb", "mm"):
            raise ValueError(f"{self.name}: detector is 'bb' (bang-bang) or 'mm' (Mueller-Muller), not {self.detector!r}")
        if self.interpolator is not None:
            from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator

            if not isinstance(self.interpolator, PhaseInterpolator):
                raise TypeError(f"{self.name}: interpolator is a PhaseInterpolator, not {type(self.interpolator).__name__}")
            if self.pi_steps_per_ui:
                raise ValueError(f"{self.name}: give the resolution once: the interpolator holds its own, so pi_steps_per_ui is not "
                                 "given with it")
            if self.pi_bits is not None:
                raise ValueError(f"{self.name}: give the resolution once: the interpolator holds its own (its bits), so pi_bits is "
                                 "not given with it")
        if self.pi_bits is not None:
            b = self.pi_bits
            if isinstance(b, bool) or not isinstance(b, (int, np.integer)) or int(b) < 1:
                raise ValueError(f"{self.name}: pi_bits is a whole number of 1 or more, not {b!r}")
            if self.pi_ui_per_turn is None or not float(self.pi_ui_per_turn) > 0:
                raise ValueError(f"{self.name}: pi_bits={int(b)} gives 2^{int(b)} codes per turn of the interpolator's clock: give "
                                 "pi_ui_per_turn, the UI of a turn, as well")
            step = self._pi_step()
            if self.pi_steps_per_ui and abs(1.0 / float(self.pi_steps_per_ui) - step) > 1e-12 * step:
                raise ValueError(f"{self.name}: pi_bits={int(b)} over pi_ui_per_turn={float(self.pi_ui_per_turn):g} is a step of "
                                 f"{step:.10g} UI, and pi_steps_per_ui={float(self.pi_steps_per_ui):g} is "
                                 f"{1.0 / float(self.pi_steps_per_ui):.10g} UI: give the resolution once, or two that agree")
        elif self.pi_ui_per_turn is not None:
            raise ValueError(f"{self.name}: pi_ui_per_turn is the turn pi_bits counts its codes over; give pi_bits with it")
        for k in ("freq_bits", "phase_frac_bits"):
            v = getattr(self, k)
            if v is not None and (isinstance(v, bool) or not isinstance(v, (int, np.integer)) or int(v) < (2 if k == "freq_bits"
                                                                                                          else 0)):
                raise ValueError(f"{self.name}: {k} is a whole number of {'2' if k == 'freq_bits' else '0'} or more, not {v!r}")
        if self.freq_bits is not None and self.freq_lsb_ppm is None:
            raise ValueError(f"{self.name}: freq_bits is the frequency register's word length; give its LSB's weight, freq_lsb_ppm, "
                             "as well")
        if self.freq_lsb_ppm is not None and not (math.isfinite(float(self.freq_lsb_ppm)) and float(self.freq_lsb_ppm) > 0):
            raise ValueError(f"{self.name}: freq_lsb_ppm is positive and finite, not {self.freq_lsb_ppm!r}")
        if self.detector == "bb" and self.ki and self.freq_lsb_ppm is not None and self.pd_gain:
            lsb = float(self.freq_lsb_ppm) * 1e-6 * int(self.update_ui)          # UI per update
            step = abs(float(self.ki)) / abs(float(self.pd_gain))              # the integral's largest step: |error| <= 1 / pd_gain
            if np.trunc(step / lsb) < 1:
                raise ValueError(f"{self.name}: its integral's largest step, ki / pd_gain = {step:.4g} UI per update (an update's error "
                                 f"is at most 1 / pd_gain), is below the frequency register's LSB, freq_lsb_ppm={float(self.freq_lsb_ppm):g} "
                                 f"ppm = {lsb:.4g} UI per update, so the integral never moves and the loop runs as a first-order one"
                                 f": give an LSB of at most {_floor_sig(step / (1e-6 * int(self.update_ui)))!r} "
                                 "ppm, or ki=0")
        if self.phase_frac_bits is not None and not self._step():
            raise ValueError(f"{self.name}: phase_frac_bits counts the phase register's bits below the interpolator's code: give the "
                             "interpolator's resolution (pi_steps_per_ui, pi_bits or an interpolator)")
        if self.vote and self.detector != "bb":
            raise ValueError(f"{self.name}: a majority vote decimates a sign detector's outputs (bang-bang); a Mueller-Muller "
                             "detector's are voltages, whose vote's gain depends on their distribution and is not derived here"
                             ": average them (vote=False)")
        if self.edge_offset_v and self.detector != "bb":
            raise ValueError(f"{self.name}: an edge comparator's offset is a bang-bang detector's; a Mueller-Muller detector reads no "
                             "edge")
        if self.clock_path is not None:
            from linkelf.core.noise.clock_distribution import ClockPath

            if not isinstance(self.clock_path, ClockPath):
                raise TypeError(f"{self.name}: clock_path is a ClockPath, not {type(self.clock_path).__name__}")
            if self.clock_path.edge_skew_ui and self.detector != "bb":
                raise ValueError(f"{self.name}: an edge sampler's skew moves the edge samples a bang-bang detector reads; a "
                                 "Mueller-Muller detector reads none")

    # ------------------------------------------------------------------ the digital details
    def _pi_step(self) -> float:
        return float(self.pi_ui_per_turn) / 2.0 ** int(self.pi_bits)

    def _step(self) -> float:
        """The interpolator's step, UI (0: continuous)."""
        if self.interpolator is not None:
            return float(self.interpolator.step_ui)
        if self.pi_bits is not None:
            return self._pi_step()
        return 1.0 / float(self.pi_steps_per_ui) if self.pi_steps_per_ui else 0.0

    def _registers(self) -> dict:
        """The core loop's keywords for the details: what is off is not passed, so the loop is today's to the bit."""
        out = {}
        if self.vote:
            out["vote"] = True
        if self.freq_lsb_ppm is not None:
            lsb = float(self.freq_lsb_ppm) * 1e-6 * int(self.update_ui)
            out["freq_lsb_ui"] = lsb
            if self.freq_bits is not None:
                out["freq_max_ui"] = (2.0 ** (int(self.freq_bits) - 1) - 1) * lsb
        if self.phase_frac_bits is not None:
            out["phase_lsb_ui"] = self._step() / 2.0 ** int(self.phase_frac_bits)
        if self.edge_offset_v:
            out["edge_offset_v"] = float(self.edge_offset_v)
        if self.pi_bits is not None and not self.pi_steps_per_ui:
            out["pi_step_ui"] = self._pi_step()
        return out

    def vote_gain(self, density=None) -> float:
        """The vote's small-signal gain over its update's outputs against their mean's: ``update_ui`` times
        :func:`vote_gain_factor` at the transition ``density`` (default: the detector's on equiprobable symbols); 1 with no vote."""
        if not self.vote:
            return 1.0
        p = bb_transition_density(self.n_levels, self.transitions) if density is None else float(density)
        return int(self.update_ui) * vote_gain_factor(int(self.update_ui), p)

    # ------------------------------------------------------------------ the contract
    @property
    def phase_detector(self) -> PhaseDetector:
        return PhaseDetector(self.detector, self.transitions, float(self.edge_offset_v))

    def design_gain(self) -> float:
        return float(self.pd_gain)

    def loop_design(self, gain=None):
        """The loop at a detector of gain ``gain`` (None: ``pd_gain``, the design): a
        :class:`~linkelf.core.analysis.clock_path.LoopDesign` with ``kp`` and ``ki`` times ``gain`` / ``pd_gain``, its decisions'
        delay as bound (0 where None: run by itself, with no wiring). With a vote ``gain`` is its update's: the curve's slope times
        the vote's gain over the mean's (:func:`~linkelf.core.analysis.clock_path.update_gain`), as the walk passes it."""
        from linkelf.core.analysis.clock_path import LoopDesign

        d = LoopDesign(float(self.kp), float(self.ki), int(self.update_ui), int(self.latency_ui), int(self.decision_delay_ui or 0),
                       self.pi_steps_per_ui if self.pi_bits is None else 1.0 / self._pi_step(), str(self.name), self.interpolator,
                       bool(self.vote))
        return d if gain is None else d.scaled(float(gain) / float(self.pd_gain))

    def _integral_step_ui(self, transition_density=None) -> float:
        """Its integral's mean step per update with its bang-bang detector saturated (every transition of an update reading one
        way), UI per update: how fast its integral path builds under a drift past what its proportional path holds.
        0 with no integral path; NaN for a linear detector, which does not saturate.

        The update's error is s / ``pd_gain`` for s its saturated output: n / U for the mean of U outputs, n of them with a
        transition (n ~ Binomial(U, p_t)), and 1 for a vote with n >= 1. With full precision the step is ki E[s] / ``pd_gain``. With
        a frequency register (``freq_lsb_ppm``) each increment is truncated toward zero to whole LSBs, so the step is
        LSB E[trunc(r s)] with r = ki / (``pd_gain`` LSB): for the mean sum_n Bin(U, p_t)(n) trunc(r n / U) LSB, which counts only
        the updates with at least U / r transitions. At U = 16 and p_t = 1/2 that is 1.5e-5 LSB at r = 1.03 and 0.011 at r = 1.27,
        against r p_t = 0.52 and 0.64 with no truncation. ``transition_density``: p_t, None for the detector's on equiprobable
        symbols."""
        if not self.phase_detector.sign:
            return math.nan
        if not self.ki:
            return 0.0
        pt = bb_transition_density(self.n_levels, self.transitions) if transition_density is None else float(transition_density)
        n_upd, ki, pd = int(self.update_ui), abs(float(self.ki)), abs(float(self.pd_gain))
        if self.freq_lsb_ppm is None:
            sat = 1.0 - (1.0 - pt) ** n_upd if self.vote else pt
            return ki * sat / pd
        lsb = float(self.freq_lsb_ppm) * 1e-6 * n_upd
        r = ki / (pd * lsb)
        if self.vote:
            return lsb * math.trunc(r) * (1.0 - (1.0 - pt) ** n_upd)
        n = np.arange(n_upd + 1)
        prob = np.array([math.comb(n_upd, k) for k in range(n_upd + 1)], dtype=float) * pt ** n * (1.0 - pt) ** (n_upd - n)
        return lsb * float(np.sum(prob * np.trunc(r * n / n_upd)))

    def slew_bound_ui_per_ui(self, gain=None, transition_density=None) -> float:
        """An upper estimate of the largest frequency offset its loop takes from a step at its lock with no slip, a steady drift in
        UI per UI: its lock-in range in PLL terms, for an ideal saturated detector with the eye open to the unstable point half a
        UI from the lock.

        A sign detector saturates when every transition of an update reads one side: the update's mean output is then s, p_t for
        the mean of its U outputs and 1 - (1 - p_t)^U for a vote (the sign of their sum is +-1 unless no UI of the update has a
        transition), and the proportional path moves the phase by P = kp s / ``pd_gain`` per update. With no integral path
        (ki = 0) the estimate is P / U. With one, a drift of nu UI per UI past P / U leaves an excess D = nu U - P per update
        that the integral takes up at its mean saturated step a per update (:meth:`_integral_step_ui`), so the phase lags by
        D^2 / (2 a) meanwhile; past half a UI from the lock the detector reads the other way and the loop slips. The estimate is
        (P + min(range, sqrt(2 a / 2))) / U, with range the frequency register's (``freq_bits``; none with no word length); with
        full precision it is the clock-recovery bench's own pull-in form (``slip_free_ppm_second_order``: 1,667 ppm on its design). A
        register counts only as far as a step takes it: a truncated register steps on the updates whose transitions are enough to
        carry an LSB, which at U = 16 and ki / (``pd_gain`` LSB) = 1.03 is one update in 65,536.

        **An upper estimate.** Near its lock the detector is not saturated: its output is a noisy mean that follows the phase
        through its linear region, whose width the eye's crossing jitter sets, so the proportional path gives less than P where
        the phase lags a little, and a drift near the estimate walks the phase across the saturated region to the unstable
        point; PAM4's decisions fail before half a UI. Closed-loop time-domain runs on an ideal link (100,000 UI, two or three
        seeds) slipped from 0.85 of it (PAM4 at 0.03 UI of edge RMS jitter, U = 16, and with
        ki = 0 at 0.9 of P / U), from 0.9 (NRZ at 0.08 UI), and with the proportional path saturated, from 0.85 of the reach
        term alone (U = 8 at r = 1.27, U = 32 at r = 1.98) and 0.5 of it for a register that steps rarely (U = 32 at r = 1.27);
        the module record's part ``round4`` held 0.7 of it with no slip in every case it ran and slipped at 0.8 on PAM4 at
        0.05 UI. It informs (:class:`~linkelf.blocks.clock.base.LockModel`'s ``slew_ui_per_ui``); what decides a warning, the
        walk's notes on a drift and a tone, takes :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` (0.7) of it. A drift that
        comes slowly (its change per update within a) is taken up as it comes, the register then holding its whole range past
        the proportional path, :meth:`frequency_range_ppm` (not run here); the walk's warning names a register a step does not
        take to its range (:meth:`lock_model_omits`). With no integral path a tone whose slope's peak passes P / U slips as well;
        with one, a tone's slope is no steady drift and the estimate says nothing of it.
        ``transition_density``: p_t, None for the detector's on equiprobable symbols. ``gain``: not read (a sign detector's
        saturated output does not depend on it). inf for a linear detector, which does not saturate."""
        if not self.phase_detector.sign:
            return math.inf
        pt = bb_transition_density(self.n_levels, self.transitions) if transition_density is None else float(transition_density)
        sat = 1.0 - (1.0 - pt) ** int(self.update_ui) if self.vote else pt
        out = abs(float(self.kp)) * sat / abs(float(self.pd_gain))      # as the integral's step reads it
        if self.ki:
            out += min(self._registers().get("freq_max_ui", math.inf), self._step_reach(pt))
        return out / int(self.update_ui)

    def _step_reach(self, pt) -> float:
        """What its integral takes up from a step before the phase lags half a UI, UI per update: sqrt(2 a / 2)."""
        return math.sqrt(2.0 * self._integral_step_ui(pt) * _SLIP_LAG_UI)

    def frequency_range_ppm(self) -> float:
        """The largest frequency offset the integral register holds, ppm: (2^(bits - 1) - 1) LSB; inf with no word length."""
        if self.freq_bits is None:
            return math.inf
        return (2.0 ** (int(self.freq_bits) - 1) - 1) * float(self.freq_lsb_ppm)

    def lock_model_omits(self) -> tuple:
        """The settings its model at the lock leaves out: the frequency
        register's range and dead zone (``freq_bits``, ``freq_lsb_ppm``; with a bang-bang detector, a range a step does not take it
        to without a slip, said with its mean step and its time to the range against the loop's settling),
        the phase register's fraction bits (``phase_frac_bits``), a freeze (``freeze_ui``) and a vote with an edge
        comparator's offset (``vote`` with ``edge_offset_v``, which the walk refuses); () with none set. A vote alone is not
        named: its gain, law and noise are in the model."""
        out = []
        if self.freq_lsb_ppm is not None:
            rng = "" if self.freq_bits is None else f", a range of {self.frequency_range_ppm():g} ppm past which it saturates"
            out.append(f"freq_lsb_ppm={float(self.freq_lsb_ppm):g}" + ("" if self.freq_bits is None else f" and freq_bits={int(self.freq_bits)}")
                       + f" (the frequency register: an increment below its LSB is lost, a dead zone{rng}){self._slow_register()}")
        if self.phase_frac_bits is not None:
            out.append(f"phase_frac_bits={int(self.phase_frac_bits)} (the phase register held on a grid of the interpolator's step over "
                       f"2^{int(self.phase_frac_bits)})")
        if self.freeze_ui is not None:
            out.append(f"freeze_ui={int(self.freeze_ui)} (the loop held from that UI: a model at the lock tracks throughout, so a "
                       "drift it stops following, and its slips, are not in it)")
        if self.vote and self.edge_offset_v:
            out.append(f"vote with edge_offset_v={float(self.edge_offset_v):g} V (the vote's gain, law and variance on outputs that "
                       "alternate between the two directions' means, not derived: the statistical walk refuses it)")
        return tuple(out)

    def _slow_register(self) -> str:
        """What its frequency register's slowness is, said where a step does not take it to its range with no slip:
        its mean step with the detector saturated, its time to the range and the loop's settling;
        "" otherwise, or with no range, no integral path or a linear detector. A step's reach is
        :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of its upper estimate, as the walk's notes take it (read at the whole estimate, a register between the two was not said, and the text gave the
        estimate as what a step takes it to)."""
        if self.freq_bits is None or not self.ki or not self.phase_detector.sign:
            return ""
        from linkelf.core.analysis.clock_path import SLEW_SAFE_SHARE

        top, reach = self._registers()["freq_max_ui"], self._step_reach(None)
        safe = SLEW_SAFE_SHARE * reach
        if safe >= top:
            return ""
        n_upd, a = int(self.update_ui), self._integral_step_ui()
        lsb = float(self.freq_lsb_ppm) * 1e-6 * n_upd
        r = abs(float(self.ki)) / (abs(float(self.pd_gain)) * lsb)
        settle, _ = self.settling_ui()
        return (f"; a step takes that register to about {safe / n_upd / 1e-6:.4g} ppm of its {self.frequency_range_ppm():g} "
                f"with no slip ({SLEW_SAFE_SHARE:g} of the upper estimate {reach / n_upd / 1e-6:.4g} ppm, as the walk's notes "
                f"take it: slew_bound_ui_per_ui): with its detector "
                f"saturated its integral steps {a / lsb:.3g} LSB per update on average (ki / (pd_gain LSB) = {r:.4g}, each "
                f"increment truncated to whole LSBs), {top / a * n_upd:.4g} UI to its range (the loop settles in {settle} UI), "
                f"and a step of its range lags the phase {top * top / (2.0 * a):.3g} UI meanwhile, past half a UI: its "
                "slew bound counts what a step reaches, and the range holds a drift only once reached, one that comes slowly or "
                "after slips")

    def _path(self):
        """Its clock path, None where it has none or an empty one."""
        cp = self.clock_path
        return None if cp is None or cp.empty else cp

    def edge_timing(self) -> bool:
        """True where its clock path skews the edge samples: the timing it hands out has two rows, the data samples' and the edges'."""
        return self._path() is not None and bool(self._path().edge_skew_ui)

    def clock_terms(self, f_baud_hz) -> tuple:
        """Its clock path's terms, each of its own kind: the per-phase offsets less their mean (``"per-phase"``),
        the edge sampler's skew (``"static"``, edges only: the data samples move by minus it at a bang-bang lock), the path's random
        jitter (``"random"``), its timing sources (``"spectrum"``, each its RMS per UI: a table that runs past f_baud / 2 folded into
        0 to f_baud / 2, as reading the clock once per UI aliases it and as its stream holds it, so the RMS is the whole table's; the
        band rule, :func:`~linkelf.core.noise.jitter.fold_to_band`) and its tones (``"tone"``); then its reference
        clock's (:meth:`~linkelf.blocks.clock.base.ReferenceClock.terms`: ``"random"``, ``"two-point"``, ``"spectrum"``, ``"tone"``);
        () with neither. All act inside the loop."""
        from linkelf.core.noise.jitter import fold_to_band, past_band
        from linkelf.core.noise.phase_noise import spectrum_variance

        cp = self._path()
        ref = tuple(self.reference_clock.terms(f_baud_hz)) if self.reference_clock is not None else ()
        if cp is None:
            return ref
        out = []
        c = cp.centred_offsets_ui
        if any(c):
            out.append(JitterTerm("per-phase", float(max(abs(v) for v in c)), "clock_path.offsets_ui", values_ui=c))
        if cp.edge_skew_ui:
            out.append(JitterTerm("static", float(cp.edge_skew_ui), "clock_path.edge_skew_ui", data=False))
        if cp.rj_ui:
            out.append(JitterTerm("random", float(cp.rj_ui), "clock_path.rj_ui"))
        top = float(f_baud_hz) / 2
        for src in cp.sources:
            sp = src.spectrum
            if sp is not None and past_band(np.asarray(sp.f_hz)[-1], top):      # the band rule: folded, as its stream is
                f, s = fold_to_band(sp.f_hz, sp.psd, top)
                src = dataclasses.replace(src, spectrum=dataclasses.replace(sp, f_hz=f, psd=s))
                sp = src.spectrum
            rms = math.sqrt(spectrum_variance(sp.f_hz, sp.psd, 0.0, top)) if sp is not None else math.nan
            out.append(JitterTerm("spectrum", rms, f"clock_path.sources ({src.source_id})", spectrum=src))
        for t in cp.tones:
            out.append(JitterTerm("tone", float(t[0]), "clock_path.tones", f_hz=float(t[1])))
        return tuple(out) + ref

    # ------------------------------------------------------------------ live
    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if self.mode != "live":
            raise RuntimeError(f"{self.name}: mode={self.mode!r} runs on the loop's model at its lock, which the time domain builds "
                               "from the link (ClockRecovery.locked_state); init_state is the live loop's")
        path = self._path_stream(timebase, rng)
        ref = self._ref_stream(timebase, rng)
        cdr = self._cdr()
        if self.train_ui is None and self._path() is None and self.reference_clock is None:
            return cdr
        st = {"cdr": cdr}
        if self.train_ui is not None:
            st.update(known=np.zeros(0, np.int64), known_start=0)
        if self._path() is not None or self.reference_clock is not None:
            st.update(path=path, ref=ref, path_next=0)
        return st

    def _cdr(self, *, phase0_ui=None, rounding=True):
        """The core loop's state (:func:`~linkelf.core.signal.dsp.cdr.cdr_new`) at this block's settings; ``phase0_ui`` in place of
        its own, and with ``rounding=False`` a continuous interpolator and full-precision registers (the stated mode)."""
        return cdr_new(self.detector, kp=self.kp, ki=self.ki, update_ui=self.update_ui, latency_ui=self.latency_ui,
                       pd_gain=self.pd_gain, n_levels=self.n_levels, phase0_ui=self.phase0_ui if phase0_ui is None else phase0_ui,
                       pi_steps_per_ui=self.pi_steps_per_ui if rounding else None, transitions=self.transitions,
                       decision_delay_ui=int(self.decision_delay_ui or 0), freeze_ui=self.freeze_ui,
                       interpolator=self.interpolator if rounding else None, **(self._registers() if rounding else {}))

    @staticmethod
    def _own_generators(rng):
        """The generators of its reference clock's stream and of the locked mode's detector noise: two children spawned from the
        block's own (``numpy.random.Generator.spawn``, which leaves its stream where it is), so its clock path's draws, the
        reference clock's and the detector noise's are apart: adding one moves no other's realization, and the reference clock's is
        the same in every mode."""
        return rng.spawn(2)

    def _ref_stream(self, timebase, rng):
        """Its reference clock's stream (None with none), from the first of :meth:`_own_generators`."""
        if self.reference_clock is None:
            return None
        return self.reference_clock.stream(1.0 / timebase.ui_s, self._own_generators(rng)[0])

    def _path_stream(self, timebase, rng):
        """Its clock path's offsets as one stream at one value per UI from UI 0 (None with no path): the per-phase offsets as a
        pattern on the absolute index, and the random jitter, the timing sources and the tones drawn from the block's own generator."""
        from linkelf.core.noise.streams import jitter_new, pattern_noise_new

        cp = self._path()
        if cp is None:
            return None
        streams = (pattern_noise_new(cp.offsets_ui),) if any(cp.offsets_ui) else ()
        if cp.rj_ui or cp.sources or cp.tones:
            streams += tuple(jitter_new(1.0 / timebase.ui_s, rng, rj_rms_ui=float(cp.rj_ui), sources=cp.sources, pj=cp.tones))
        return streams or None

    def _offsets(self, st, first, n):
        """The clock path's and the reference clock's offsets of UIs ``first`` .. ``first + n - 1``, read in order."""
        from linkelf.core.noise.streams import noise_read

        if first != st["path_next"]:
            raise RuntimeError(f"{self.name}: its timing comes for UI {first}, its clock path is at UI {st['path_next']}")
        add = np.zeros(n)
        for key in ("path", "ref"):
            if st.get(key) is not None and n:
                st[key], x = noise_read(st[key], n)
                add = add + x
        st["path_next"] = first + n
        return add

    def _with_path(self, st, first, phases):
        """The phases handed out with the clock path's and the reference clock's offsets added (row 0, the data samples) and, with
        an edge skew, a second row for the edge samples."""
        if phases.size:
            phases = phases + self._offsets(st, first, phases.size)
        skew = self._path().edge_skew_ui if self._path() is not None else 0.0
        return np.vstack([phases, phases + skew]) if skew else phases

    def _trained(self, st, settings, first, sym):
        """The symbols the detector reads for UIs ``first`` on: the transmitted ones before ``train_ui``, the decisions from it (only
        the UIs before ``train_ui`` read a transmitted symbol)."""
        from linkelf.blocks.receiver import _known_take

        if first >= self.train_ui:                                 # training is over: what still comes is not read
            if st["known"].size:
                st["known"] = np.zeros(0, np.int64)
            return sym
        n_t = min(int(self.train_ui) - int(first), sym.size)
        return np.r_[_known_take(self.name, st, settings, first, n_t, int(self.known_delay_ui or 0)), sym[n_t:]]

    # ------------------------------------------------------------------ locked and stated
    def locked_state(self, timebase: TimeBase, rng: np.random.Generator, locked):
        """Its process state in the locked or stated mode (class notes, "Its modes"): the core loop started at the lock with no
        integral, its clock path's and reference clock's streams drawn as the live loop draws them (the path from ``rng``, the
        reference clock from a generator spawned from it), the detector's own noise (one value per update) from a second spawned
        generator, so a reference clock added moves no other realization, and the copies of the transmitter's and the sampler's
        jitter in ``locked``.

        Parameters
        ----------
        timebase : TimeBase
        rng : numpy.random.Generator
            The block's own generator, as the run spawns it.
        locked : LockedClock
            The loop's model at its lock, which the time domain builds from the link.

        Returns
        -------
        dict

        Raises
        ------
        ValueError
            A mode of ``locked`` that is not the block's, or a gain that is not positive and finite.
        """
        from linkelf.core.noise.streams import white_noise_new

        if locked.mode != self.mode or self.mode == "live":
            raise ValueError(f"{self.name}: its mode is {self.mode!r}, and the model handed to it is {locked.mode!r}'s")
        if not (math.isfinite(float(locked.gain)) and float(locked.gain) > 0 and math.isfinite(float(locked.lock_ui))):
            raise ValueError(f"{self.name}: the locked mode needs a positive gain and a lock point, not {locked.gain!r} at "
                             f"{locked.lock_ui!r}")
        st = {"locked": True, "cdr": self._cdr(phase0_ui=float(locked.lock_ui), rounding=bool(locked.rounding)),
              "path": self._path_stream(timebase, rng),
              "path_next": 0}
        ref_rng, self_rng = self._own_generators(rng)
        st["ref"] = (self.reference_clock.stream(1.0 / timebase.ui_s, ref_rng) if self.reference_clock is not None else None)
        st["self"] = white_noise_new(float(locked.self_rms), self_rng) if locked.self_rms > 0 else None
        st.update(gain=float(locked.gain), lock=float(locked.lock_ui), data=locked.data, data_mode=locked.data_mode,
                  smp=locked.sampler, x=np.zeros(0), x0=0, t_last=0.0, t_next=0,
                  skew=float(self._path().edge_skew_ui) if self._path() is not None else 0.0)
        return st

    def _data_timing(self, st, n):
        """The data's own timing at the next ``n`` UIs' instants the detector reads (class notes): the transmitter's offsets, read in
        order, as the bang-bang detector's edges or the Mueller-Muller detector's data samples see them under its jitter mode."""
        from linkelf.core.noise.streams import noise_read

        if st["data"] is None:
            return np.zeros(n)
        edges = self.phase_detector.edge_samples
        mode = st["data_mode"]
        need = n + (1 if (not edges and mode == "edge") else 0)          # a data sample's centre reads the next transition too
        have = st.get("t_buf", np.zeros(0))
        if have.size < need:
            st["data"], t = noise_read(st["data"], need - have.size)
            have = np.r_[have, t]
        if edges and mode == "edge":            # the transition into symbol k moves by its own offset
            theta = have[:n]
        elif edges:                             # whole pulses: the crossing between symbols k - 1 and k by the mean of theirs
            theta = 0.5 * (np.r_[st["t_last"], have[:n - 1]] + have[:n]) if n else np.zeros(0)
        elif mode == "edge":                    # a data sample: symbol k's centre, between its two transitions
            theta = 0.5 * (have[:n] + have[1:n + 1])
        else:
            theta = have[:n]
        if n:
            st["t_last"] = float(have[n - 1])
        st["t_buf"] = have[n:]
        return theta

    def _locked_hand(self, st, first, phases):
        """The phases the loop hands out with its offsets added, and each UI's linear detector input, lock + theta - tau, kept."""
        from linkelf.core.noise.streams import noise_read

        if not phases.size:
            return phases
        handed = phases + self._offsets(st, first, phases.size)
        own = np.zeros(phases.size)
        if st["smp"] is not None:
            st["smp"], own = noise_read(st["smp"], phases.size)
        read = handed + own + (st["skew"] if self.phase_detector.edge_samples else 0.0)
        x = st["lock"] + self._data_timing(st, phases.size) - read
        if st["x"].size > 1 << 16:                                   # the UIs no update reads again
            drop = st["x"].size - (1 << 12)
            st["x"], st["x0"] = st["x"][drop:], st["x0"] + drop
        st["x"] = np.r_[st["x"], x]
        return handed

    def _locked_forward(self, chunk: Chunk, state) -> ProcessResult:
        """The locked and stated modes' step: every update the observed decisions complete, on the linear detector."""
        from linkelf.core.noise.streams import noise_read
        from linkelf.core.signal.dsp.cdr import cdr_loop

        st = dict(state)
        cdr = st["cdr"]
        avail = chunk.start + chunk.n if chunk.n else 0
        c = cdr.decision_delay_ui
        rows, out, first_out = [], [], cdr.timing_next
        if cdr.timing_next == 0 and st["x"].size == 0:                # the phases decided before any update
            f0, ph, cdr = cdr_timing(cdr)
            out.append(self._locked_hand(st, f0, ph))
        while cdr.next_update <= avail:
            j0, j1 = cdr.next_update - cdr.update_ui, cdr.next_update
            k = np.arange(j0, j1) - c
            i = k - st["x0"]
            if np.any(i >= st["x"].size):
                raise RuntimeError(f"{self.name}: its model reads UI {int(k.max())}, decided after it")
            z = np.where(k >= 0, st["x"][np.clip(i, 0, None)], np.nan) * st["gain"]
            if self.start_ui:
                z = np.where(np.arange(j0, j1) < self.start_ui, np.nan, z)
            if st["self"] is not None and not np.all(np.isnan(z)):
                st["self"], w = noise_read(st["self"], 1)
                z = z + float(w[0])
            r = cdr_loop(cdr, z, j0)
            cdr = r.state
            rows.append(r.updates)
            f0, ph, cdr = cdr_timing(cdr)
            out.append(self._locked_hand(st, f0, ph))
        st["cdr"] = cdr
        phases = np.concatenate(out) if out else np.zeros(0)
        skew = st["skew"]
        values = np.vstack([phases, phases + skew]) if skew else phases
        updates = np.concatenate(rows) if rows else np.zeros((0, 4))
        return ProcessResult(out=Chunk(values, first_out, chunk.timebase, "timing", "UI"), state=st, consumed=chunk.n,
                             observables={"updates": updates})

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed slicer input (a samples chunk)")
        if isinstance(state, dict) and state.get("locked"):
            return self._locked_forward(chunk, state)
        given = {s.name: s for s in settings}
        trained = self.train_ui is not None
        wrapped = isinstance(state, dict)
        st = dict(state) if wrapped else None
        if wrapped:
            state = st["cdr"]
            if not chunk.n and "known" in given:                    # symbols that come before their UIs: kept for them
                self._trained(st, settings, chunk.start, np.zeros(0, np.int64))
        updates = np.zeros((0, 4))
        edges = given.get("edges")
        if chunk.n or (edges is not None and np.size(edges.value)):
            if chunk.n and "symbols" not in given:
                raise ValueError(f"{self.name}: decisions come as SettingUpdate('symbols', ...)")
            sym = np.asarray(given["symbols"].value) if "symbols" in given else np.zeros(0, np.int64)
            if trained and chunk.n:
                sym = self._trained(st, settings, chunk.start, np.asarray(sym, dtype=np.int64))
            y, e = chunk.values, None if edges is None else edges.value
            e_first = None if edges is None else edges.apply_at_symbol
            delay = int(self.decision_delay_ui or 0)
            if self.phase_detector.edge_samples and delay and e_first == 0:
                # the first decisions belong to sampler UIs before 0, which have no edge
                e, e_first = np.r_[np.full(delay, np.nan), e], -delay
            if self.start_ui:                                         # NaN: no detector output (cdr_loop)
                y = np.where(chunk.start + np.arange(chunk.n) < self.start_ui, np.nan, y)
                if edges is not None:
                    e = np.where(e_first + np.arange(np.size(e)) < self.start_ui, np.nan, e)
            r = cdr_chunk(state, y, sym, chunk.start, e, e_first)
            state, updates = r.state, r.updates
        first, phases, state = cdr_timing(state)
        if wrapped and "path_next" in st:                             # its clock path, inside the loop
            phases = self._with_path(st, first, phases)
        out = Chunk(phases, first, chunk.timebase, "timing", "UI")
        if wrapped:
            st["cdr"], state = state, st
        return ProcessResult(out=out, state=state, consumed=chunk.n, observables={"updates": updates})
