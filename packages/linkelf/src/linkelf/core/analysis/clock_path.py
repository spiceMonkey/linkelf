"""The dual-loop clock path: a supplied clock phase-noise spectrum against a clock recovery design.

The clock path is a dual loop: the PLL makes the clock phases and is modelled only by its output phase noise, supplied
as a spectrum (a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` or a timing :class:`~linkelf.core.types.NoiseSource`); the clock recovery (CDR) loop steers the phase interpolator and is the one loop simulated. This module answers, for a
supplied spectrum and a CDR design, what the loop does with it:

- **the loop** (:class:`LoopDesign`, :func:`loop_design`): proportional plus integral gains per update (``kp``, ``ki``; no derivative
  path), the update interval, the latency and the decision delay, as :class:`~linkelf.blocks.clock.base.ClockRecovery` holds them; its
  jitter transfer H(f) and error transfer 1 - H(f), exact for the sampled loop
  (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`), the -3 dB bandwidth and the peaking (:func:`loop_peaking`);
- **the residual jitter** at the sampling instants: each spectrum through |1 - H|^2 (:func:`spectrum_residual_ui2`, as the statistical
  engine integrates it), a white RJ through the same (:func:`white_residual_ui`), total and per band;
- **the linear jitter tolerance** (:func:`~linkelf.core.analysis.jtol.jtol_linear`) against a mask, any object with
  ``amplitude_ui(f)`` (such as :class:`linkelf.profiles.jtol.JtolMask`), judged only where the mask states a requirement (its
  ``specified(f)``): a mask of cases (:class:`linkelf.profiles.jtol.JtolCases`, the 802.3 electrical clauses) at its cases only;
- **a bang-bang detector's operating point** (:func:`bb_operating_point`): its gain depends on the jitter at the data edges, which
  includes what the loop leaves, so the gain and the residual are solved together, with the loop's hunting (:func:`bb_hunting`); and
  under a drift its orbit (:func:`bb_orbit`);
- **a sweep** over designs (:func:`clock_path_sweep`), as a table;
- **the phase interpolator** (:func:`interpolator_jitter`): what its code-to-phase table
  (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`) adds at the sampling instants, its tones under a
  frequency offset through 1 - H and its rounding.

**Loop dynamics** (Gardner, *Phaselock Techniques*, 3rd ed., 2005, chapters 2 and 4). A second-order (type-II) loop
H(s) = (2 zeta w_n s + w_n^2) / (s^2 + 2 zeta w_n s + w_n^2) peaks by |H|^2_max = a^2 / (a^2 - (s - 1)^2), a = 4 zeta^2,
s = sqrt(1 + 8 zeta^2); the sampled loop tends to it as its bandwidth falls below the update rate. A first-order loop's error
transfer has the noise bandwidth pi f_c / 2.

**The bang-bang loop.** A sign detector's gain is set by the spread of the crossings at its edge samples
(:mod:`linkelf.core.analysis.bb_detector`). Linearized, the detector output is z = K e + q: K the slope of its S-curve at the lock
point, read with the jitter at the edges, and q its own randomness. At the lock E[z] = 0 and E[z^2] = p_t (p_t the density of used
transitions), and all of it is taken as q, independent from UI to UI. That holds when the spread at the edges comes from the
voltage noise and the interference, whose signs change from UI to UI: against closed-loop time-domain runs the residual is within
0.2 % with noise and RJ and 8 % low with a little noise alone on a curve with steps. When the
spread comes from the loop's own motion (a sharp detector, no noise) the sign follows the phase error, which K e already carries in
part, and the motion is a relay's with random steps: the model was 3 to 5 % low on noiseless NRZ links with no interference at their
edges, and 15 % low where the hunting starts. The loop's gains on the true phase error are
``kp K / pd_gain`` and ``ki K / pd_gain`` (what the time-domain loop does: it divides its detector's mean by ``pd_gain``). q enters
the loop as q / K added to the error, once per update with variance p_t / (U K^2), and moves the phase by that times the loop's noise
gain (:func:`loop_noise_gain`): the detector's own noise, part of the residual. The jitter at the edges is the input's residual, the
detector's own noise and the hunting, so K, the residual and the hunting are a fixed point (:func:`bb_operating_point`).

K is read from the S-curve the loop runs on: a closed loop runs on its own decisions, and the statistical engine's curve takes their
error ratio at each offset where it has a slicer to read it from (:mod:`linkelf.core.analysis.bb_detector`, "The decisions"), the decisions' own errors and a DFE's propagation of them. On a link noisy enough to err the slope near the lock is then
lower than on the symbols sent, and the loop tracks a tone less: on the noisy link of a test (26.5625
GBd PAM4, its DFE fed its decisions, noise flat to f_b) 1.398 against 1.434 on the symbols sent, the time domain's 1.358 and 1.429
(straight-line fits within 0.03 UI of the lock). The curve is still
3 to 4 % steep there (the DFE's error propagation, taken in part), so what the loop leaves of a tone reads a few per cent low: a clock
tone of 0.005 to 0.03 UI at 2.66 MHz, no table and no drift, 3 to 7 % below closed-loop runs (four seeds of 1,000,000 UI; 6 to 9 %
on the symbols sent). Where the curve takes the decisions as right (a sequence detector, a level table, a link with no slicer), the
whole of it.

**Hunting** (:func:`bb_hunting`). When the loop linearized at the gain its jitter allows is unstable, the detector acts as a relay and
the loop settles on a limit cycle. For a first-order loop with a sharp detector and a latency of D updates the cycle has a period of
4D + 2 updates and a peak to peak of (2D + 1) Delta, Delta = kp p_t / pd_gain the phase step (Da Dalt, "A design-oriented study
of the nonlinear dynamics of digital bang-bang PLLs", IEEE Trans. Circuits Syst. I 52(1), 2005), and over a period its values are
spaced by Delta, the two extremes once and the others twice, so its standard deviation is Delta sqrt((4 D^2 + 4 D + 3) / 12)
(derived here: Delta / 2, sqrt(11/12) Delta and 1.5 Delta at D = 0, 1, 2, T20's numbers). :func:`bb_limit_cycle` gives these
closed forms. In general the cycle is found by running the loop's own update recursion with the detector replaced by its mean
output, the S-curve smoothed by the random jitter at the edges: the mean-field orbit. It is exact for a sharp detector and transitions
on every UI, and extends T20 to any latency, to a fractional latency (part of an interval sees the older phase), to the
phase interpolator's rounding and to the second-order loop, whose integral path changes the step from update to update; with an
integral path the loop can settle on more than one orbit depending on where it starts, so three starts are run and the largest kept.
With random data the number of transitions in an interval varies, which this mean field leaves to the detector's own noise. The
hunting is bounded, so the statistical engine takes it as a dual-Dirac term at half its peak to peak, as it takes a tone at its peak;
for the gain it dithers the detector as a jitter of its RMS.

**The orbit under a drift** (:func:`bb_orbit`). Under a frequency offset or a spread spectrum the data's phase ramps
against the loop's, and the hunting with no drift does not hold: the drift moves the code through the interpolator's steps (the
rounding), sets a first-order loop's lag (its mean output must hold the drift, so it sits off the lock where the curve is flatter, and
tracks the table's tones less than the loop at its lock), and turns the relay's cycle. The loop's own update recursion is run on the
detector's mean output with the ramp in its argument (theta_n = n U ppm 1e-6, a spread spectrum's profile summed UI by UI) and the
interpolator looked up inside, over whole turns of the code after one turn settled (one turn of 2500 updates at 100 ppm, U = 16 and 4
UI per turn: on the clean NRZ link of the record below, four turns read within 0.02 % of eight settled and 32 read, one within
0.15 %), and read at every UI as the time domain's sampling offsets
are read: the part synchronous with the turn, averaged on its phase and kept to half the codes of a turn, peaks at the bounded term,
and the rest, the hunting and the rounding, has the RMS that joins the random jitter. The synchronous part is read from a second run
with the table looked up band-limited and no rounding: a mean-field orbit holds the rounding's steps locked to the turn, where a run's
own noise spreads them, which would put harmonics in the band that a run averages away (on the noisy link 2 to 24 % on the peak at
tables of 0.03 to 0.005 UI).
The orbit replaces the hunting with no drift and the harmonic balance wherever it holds the drift: on the noisy link, where the
detector's noise at the edges is large against the code's step and the drift's step per update, its synchronous part is the balance's
within 0.4 % and its spread the rounding the balance leaves out, the random term then within 0.3 % of closed-loop runs (7 to 9 % low
before), and its bounded term 0.4 to 2.6 % below the runs' intervals at tables of 0.02 and 0.03 UI and the quadrature table, inside at
0.005 UI (the curve still 3 to 4 % steep there; it was 2.5 to 5.4 % below); on a clean NRZ link with little noise, where it is small,
its random term is within 2.1 % of closed-loop runs at 100, 10 and 1 ppm (the hunting with no drift 26 to 41 % low), and its bounded
term inside the runs' intervals at every RJ from 0.002 to 0.03 UI and with none, where the balance, which takes the loop at its lock,
falls below them at every RJ but 0.005 UI, a first-order loop lagging the drift. A loop with no randomness at all (a transition on every UI and
no noise, a clock pattern, which the walk's random symbols are not) keeps the rounding's steps locked to the turn: its synchronous peak
0.0042 UI against the orbit's 0.0015, and 0.0034 with the table looked up as applied. The orbit is
read over at most :data:`ORBIT_MAX_UPDATES` updates (about 0.1 s): a drift so slow that a turn is longer (below about 1.25 ppm at 16 UI
per update and 4 UI per turn) is read over that many updates with no synchronous part, its tones then deep inside the loop's band
(1e-5 UI at 1 ppm). Its cost on a walk: 0.02 to 0.08 s at 100 ppm, 0.16 s at 10 ppm and 0.1 s at 1 ppm. A slip and acquisition are time-domain only: an
orbit that leaves the curve read around the lock (``held`` False) is not taken.

**Slewing** (:func:`bb_slew_bound`). A bang-bang loop moves its phase by at most its step per update: kp p_t / pd_gain per update
for the proportional path, and the integral path changes the phase's slope by at most ki p_t / pd_gain per update. A sinusoidal jitter
of peak A at f needs a slope 2 pi f A, and its slope changes at (2 pi f)^2 A; a first-order loop cannot follow a frequency offset whose
drift per update exceeds its step, and a second-order loop one past what its frequency register holds and its proportional path adds,
and from a step at its lock one past its lock-in range (the clock recovery's ``slew_bound_ui_per_ui``). Beyond these the loop slews
and the linear model does not hold. Each is an upper estimate (an ideal saturated detector, the eye open to the unstable point half a
UI away): near its lock a detector's output is a noisy mean in its linear region, not its saturated value, and a drift near the
estimate walks the phase out of it; PAM4's decisions fail before half a UI. The walk's notes (:func:`bb_slew_notes`) take
:data:`SLEW_SAFE_SHARE` of each, held with no slip in every closed-loop time-domain run of the module record.

**The phase interpolator** (:func:`interpolator_jitter`). The interpolator applies phase(c) = c Delta + e(c mod N)
for the code c the loop's phase rounds to. Its table's error e enters the loop where the applied phase leaves it: the sampling error is
theta - phi - e, and the loop moves phi on that error, so phi follows theta - e within its bandwidth and the sampling instants keep
(theta - e)(1 - H). An error of the table is therefore taken through the error transfer exactly as the data's jitter is:

- **under a frequency offset** the code turns at f_rot, and harmonic k of the table is a tone at k f_rot of amplitude a_k, left at
  the sampling instants as a_k |1 - H(k f_rot)| to first order. The harmonics of one table are locked in phase, so their sum is one
  periodic waveform, and its peak over a turn, not the sum of the peaks, is the bounded term (the dual-Dirac amplitude, as a tone is
  taken at its peak). The first order is not enough for a table of a few hundredths of a UI: what indexes the table is the loop's own
  phase, theta + delta, which follows the data less the table's error, delta = -H * e(theta + delta), so the table's slope (its DNL)
  modulates where it is read, bends each tone and mixes them (a tone of 0.03 UI on a 4 UI turn inside the loop's band moves its
  neighbours by 10 to 30 %). The loop's periodic state over one rotation with the table inside is solved instead (a harmonic balance:
  a damped fixed point of that equation on the rotation's harmonics), and the sampling error -delta - e(theta + delta) is the
  waveform whose peak is taken; against the loop's own update recursion with an ideal detector its harmonics agree within 1 %,
  and it tends to the first order as the table shrinks. Against closed-loop time-domain
  runs with a Mueller-Muller detector the largest tone is within 3 % and the peak 2 to 7 % below the runs' (the detector's curvature
  adds harmonics of a large tone; the first order's peak is 3 to 14 % below).
  The table is read band-limited
  (its harmonics up to N / 2): the hold of each code for its dwell (sinc(k / N) on harmonic k, 0.998 at k = 4 of 128) and the images
  near the code rate are left to the rounding's term;
- **the rounding**, a Mueller-Muller loop (measured on closed-loop time-domain runs): when the offset
  carries the code through the codes, the applied phase misses the loop's by a sawtooth of the step, uniform, variance Delta^2 / 12. It is
  carried when the drift per update, |ppm| 1e-6 U, is at least twice the loop's correction per update at half a step, |kp| Delta / 2
  (the time domain shows Delta^2 / 12 within 2 % from there on, at loop bandwidths of 1, 4 and 16 MHz). With no offset the loop does not
  dither the rounding away: it holds the two codes whose phases bracket the lock and alternates between them so that their mean is the
  lock, x of the way from the lower, so the error takes -x Delta_c and (1 - x) Delta_c, variance x (1 - x) Delta_c^2 (Delta_c the step
  between those two codes: the table's static error at the lock is taken up by the loop, its local step stays). That swings from 0 to
  Delta_c^2 / 4 with where the lock falls between the codes, which the absolute delay of the clock against the data sets and a link does
  not fix to a fraction of a step (the walk's lock is within about 1e-3 UI of a time-domain run's, a third of a 1/32 UI step), so the
  term is its mean over that place and over the codes of a turn, the mean of Delta_c^2 / 6; the codes and x at the walk's own lock are
  reported beside it. A slower offset sweeps the lock over the codes, so the dither takes that mean in time; it bounds what the time
  domain shows there (between Delta^2 / 12 and Delta^2 / 6). The variance joins the random jitter. An ideal interpolator (no table:
  a clock recovery's ``pi_steps_per_ui`` alone, which the time-domain loop rounds to exactly as it does) has one step, so its
  rounding is Delta^2 / 12 or Delta^2 / 6 and it has no tones; the statistical walk counts it so;
- **a bang-bang loop** holds its rounding with no drift in its hunting (:func:`bb_hunting` runs the interpolator's lookup, or the
  rounding of ``pi_steps_per_ui``, in its mean-field orbit), so no second term is counted. Under a drift its orbit under the drift
  (:func:`bb_orbit`, above) holds the rounding the drift carries, the hunting and the table's tones with the loop as it runs, lagging
  the drift; the statistical engine takes its terms in place of the hunting and this balance. The balance here, its
  tones tracked at the describing-function gain of each one's residual (:func:`bb_operating_point`'s per-tone transfer), is the
  orbit's synchronous part on a noisy link whose loop does not lag (second
  order; within 0.4 % on its four cases), and holds the harmonics the sign detector makes of a large tone; it takes the
  loop at its lock, so where a first-order loop
  lags a drift it reads the tones low (below the runs' intervals at every RJ but 0.005 UI on a clean NRZ link at 100 ppm). The probes (2026-11-28) read the walk's
  bounded term 3.4 times below closed-loop runs on that clean link at 0.005 UI of RJ; those runs' peaks were over 8 turns, mostly the
  measurement's floor: over 256 turns and two seeds the runs' synchronous peak is 0.00065 to 0.00113 UI, the balance 0.0006 and the
  orbit 0.00098.
"""

from __future__ import annotations

import math
import warnings
from typing import NamedTuple

import numpy as np
from scipy import linalg, optimize, signal
from scipy.special import ndtr

from linkelf.core.analysis.bb_detector import BbEdgeCurve, _lock, bb_curve_at, gaussian_edge_curve
from linkelf.core.noise.phase_noise import PhaseNoiseProfile, spectrum_variance
from linkelf.core.signal.ams.phase_interpolator import rotation_hz
from linkelf.core.signal.dsp.cdr import jitter_transfer, jitter_transfer_bandwidth, loop_gains, vote_gain, vote_mean, vote_variance

__all__ = ["LoopDesign", "loop_design", "loop_transfer", "loop_peaking", "loop_is_stable", "loop_noise_gain", "white_residual_ui",
           "spectrum_residual_ui2", "Hunting", "NO_HUNTING", "bb_limit_cycle", "bb_hunting", "bb_describing_gain", "bb_slew_bound",
           "bb_slew_notes", "SLEW_SAFE_SHARE", "BbOrbit", "bb_orbit", "ORBIT_SETTLE_TURNS", "ORBIT_READ_TURNS", "ORBIT_MAX_UPDATES",
           "BbOperatingPoint", "bb_operating_point", "ClockPathStudy", "clock_path_study", "ClockPathTable", "clock_path_sweep",
           "PI_CARRIED", "InterpolatorJitter", "held_rounding_ui2", "interpolator_quantization", "interpolator_jitter", "update_gain"]

_STARTS = (0.3090, 1.1710, 2.6180)          # the hunting recursion's starting offsets, in phase steps: none a multiple of another
_ITERATION_PASSES = 12                      # passes of the fixed-point iteration before it bisects
_MARGINAL = 1e-9                            # a pole this close to the unit circle is taken as unstable


# ------------------------------------------------------------------ the loop

class LoopDesign(NamedTuple):
    """A clock recovery loop's design: what :class:`~linkelf.blocks.clock.base.ClockRecovery` holds of its loop.

    Attributes
    ----------
    kp, ki : float
        Proportional and integral gains per update, on the phase error in UI (``ki = 0``: first order). No derivative path.
    update_ui : int
        The update interval U, in UI.
    latency_ui : int
        L: an update's phase applies from L UI after it.
    decision_delay_ui : int
        c: the delay between a sample and the decision the detector pairs it with (an Rx FFE's cursor).
    pi_steps_per_ui : float or None
        The phase interpolator's resolution, steps per UI (a whole number or not); None or 0: continuous. With no ``interpolator`` it
        is an ideal interpolator of that step: the loop's phase is rounded to it (:func:`bb_hunting`'s orbit runs that rounding), and
        its rounding at the sampling instants is :func:`interpolator_quantization`'s for
        ``PhaseInterpolator(steps_per_ui=pi_steps_per_ui)``, which the statistical walk counts for a Mueller-Muller loop.
    name : str
    interpolator : PhaseInterpolator or None
        The phase interpolator with its code-to-phase table, in place of ``pi_steps_per_ui``
        (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`); None: the rounding of ``pi_steps_per_ui``, an ideal
        interpolator of that step.
    vote : bool
        Each update's error is the majority vote of its sign detector's outputs, not their mean: its small-signal
        gain against the mean's is :func:`update_gain`, its large-signal law :func:`~linkelf.core.signal.dsp.cdr.vote_mean`, its
        variance at the lock :func:`~linkelf.core.signal.dsp.cdr.vote_variance`, which the bang-bang analyses here take.
        False: the mean.
    """

    kp: float
    ki: float = 0.0
    update_ui: int = 16
    latency_ui: int = 0
    decision_delay_ui: int = 0
    pi_steps_per_ui: float | None = None
    name: str = ""
    interpolator: object = None
    vote: bool = False

    def scaled(self, factor) -> "LoopDesign":
        """The same loop with both gains times ``factor``: a detector of gain K behind a ``pd_gain`` of G is the loop at K / G."""
        return self._replace(kp=self.kp * float(factor), ki=self.ki * float(factor))


def _design(d) -> LoopDesign:
    """A :class:`LoopDesign` from one, from a clock recovery through its contract (its ``loop_design()``), or from any
    object with its attributes."""
    if isinstance(d, LoopDesign):
        return d
    if getattr(d, "decision_delay_ui", 0) is None:
        raise TypeError(f"{getattr(d, 'name', 'a loop')}: a loop design has its decision_delay_ui, a whole number of UI; a clock "
                        "recovery's None is the wiring's, which an engine binds")
    if callable(getattr(d, "loop_design", None)):
        return d.loop_design()
    try:
        return LoopDesign(float(d.kp), float(getattr(d, "ki", 0.0)), int(d.update_ui), int(getattr(d, "latency_ui", 0)),
                          int(getattr(d, "decision_delay_ui", 0)), getattr(d, "pi_steps_per_ui", None), str(getattr(d, "name", "")),
                          getattr(d, "interpolator", None), bool(getattr(d, "vote", False)))
    except AttributeError as e:
        raise TypeError(f"a loop design has kp, ki, update_ui, latency_ui and decision_delay_ui, not {type(d).__name__}") from e


def loop_design(bandwidth_hz, f_baud_hz, update_ui, *, damping=None, latency_ui=0, decision_delay_ui=0, pi_steps_per_ui=None,
                name="", interpolator=None) -> LoopDesign:
    """A loop designed for a jitter-transfer bandwidth (:func:`~linkelf.core.signal.dsp.cdr.loop_gains`): first order, or second
    order of a damping.

    Examples
    --------
    >>> d = loop_design(10e6, 10e9, 16)
    >>> round(d.kp, 6), d.ki, d.update_ui
    (0.100531, 0.0, 16)
    """
    kp, ki = loop_gains(bandwidth_hz, f_baud_hz, update_ui, damping=damping)
    return LoopDesign(float(kp), float(ki), int(update_ui), int(latency_ui), int(decision_delay_ui), pi_steps_per_ui,
                      name or f"{bandwidth_hz / 1e6:.4g} MHz" + ("" if damping is None else f", zeta {damping:g}"), interpolator)


def loop_transfer(design, f_hz, f_baud_hz) -> np.ndarray:
    """The jitter transfer H(f) of the sampled loop (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`); 1 - H is the error transfer.

    Examples
    --------
    >>> np.abs(loop_transfer(LoopDesign(0.05, 0.0, 8), [1e3, 1e8], 1e10)).round(3).tolist()
    [1.0, 0.1]
    """
    d = _design(design)
    return jitter_transfer(f_hz, f_baud_hz, d.kp, d.ki, d.update_ui, d.latency_ui, d.decision_delay_ui)


def loop_peaking(design, f_baud_hz) -> tuple:
    """The jitter transfer's peaking: the largest |H| in dB above its value of 1 at DC, and where it is.

    Returns
    -------
    tuple
        ``(peaking_db, f_peak_hz)``: 20 log10 max |H| over 0 to f_baud / (2 update_ui), and the frequency of the maximum (0 when
        |H| never exceeds 1 there).

    Examples
    --------
    A type-II loop of damping 1, far below its update rate, peaks by 1.2494 dB; the sampled loop tends to it as its bandwidth
    falls against the update rate (here 1.6e-5 of it):

    >>> db, f = loop_peaking(loop_design(1e4, 10e9, 16, damping=1.0), 10e9)
    >>> round(db, 4)
    1.2494
    """
    d = _design(design)
    f_max = f_baud_hz / (2 * d.update_ui)
    grid = np.geomspace(f_max * 1e-8, f_max, 1601)
    mag = np.abs(loop_transfer(d, grid, f_baud_hz))
    i = int(np.argmax(mag))
    if mag[i] <= 1.0:
        return 0.0, 0.0
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]
    r = optimize.minimize_scalar(lambda lf: -abs(loop_transfer(d, [10.0 ** lf], f_baud_hz)[0]), bounds=(np.log10(lo), np.log10(hi)),
                                 method="bounded", options={"xatol": 1e-10})
    peak = max(float(-r.fun), float(mag[i]))
    return float(20 * np.log10(peak)), float(10.0 ** r.x if -r.fun >= mag[i] else grid[i])


def _lags(d: LoopDesign) -> tuple:
    """The update lags of the held phases an interval's detector outputs see, and their weights: phi_(n - lag), weight w."""
    i = np.arange(1, d.update_ui + 1)
    lag = -np.floor((-i - d.decision_delay_ui - d.latency_ui) / d.update_ui).astype(int)
    lags, counts = np.unique(lag, return_counts=True)
    return lags, counts / d.update_ui


def _polynomials(d: LoopDesign) -> tuple:
    """The loop's transfer from an error added once per update to the phase, phi / w = b(x) / a(x), x = z^-1."""
    lags, w = _lags(d)
    g = np.zeros(int(lags.max()) + 1)
    g[lags] = w
    if d.ki:
        b = np.array([d.kp + d.ki, -d.kp])
        a = np.polynomial.polynomial.polyadd([1.0, -2.0, 1.0], np.polynomial.polynomial.polymul(b, g))
    else:
        b = np.array([d.kp])
        a = np.polynomial.polynomial.polyadd([1.0, -1.0], d.kp * g)
    return b, a


def loop_is_stable(design) -> bool:
    """Whether the sampled loop with ideal (linear) detection is stable: every pole of its update recursion inside the unit circle.

    Examples
    --------
    A first-order loop with one update of latency is stable for kp < 1:

    >>> loop_is_stable(LoopDesign(0.99, 0.0, 4, 4)), loop_is_stable(LoopDesign(1.01, 0.0, 4, 4))
    (True, False)
    """
    _, a = _polynomials(_design(design))
    return bool(np.all(np.abs(np.roots(a)) < 1.0 - _MARGINAL))


def loop_noise_gain(design) -> float:
    """The variance the loop's phase takes per unit variance of a white error added once per update: sum_n h_n^2.

    The detector's own noise enters this way (see the module notes). Exact, from the loop's update recursion
    (a discrete Lyapunov equation on its state).

    Raises
    ------
    ValueError
        An unstable loop, whose phase has no stationary variance.

    Examples
    --------
    A first-order loop with no latency, h_n = kp (1 - kp)^n: kp / (2 - kp).

    >>> round(loop_noise_gain(LoopDesign(0.3, 0.0, 4, 0)), 12) == round(0.3 / 1.7, 12)
    True
    """
    d = _design(design)
    b, a = _polynomials(d)
    r = float(np.max(np.abs(np.roots(a)))) if a.size > 1 else 0.0
    if not r < 1.0 - _MARGINAL:
        raise ValueError("an unstable loop has no stationary phase variance")
    n = max(a.size, b.size)
    A, B, C, D = signal.tf2ss(np.r_[b, np.zeros(n - b.size)], np.r_[a, np.zeros(n - a.size)])
    if A.size == 0:
        return float(D[0, 0] ** 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", linalg.LinAlgWarning)
        P = linalg.solve_discrete_lyapunov(A, B @ B.T)
    out = float((C @ P @ C.T)[0, 0] + D[0, 0] ** 2)
    if not (np.isfinite(out) and out > 0) or r > 1.0 - 1e-4:
        # near the stability boundary the Lyapunov solve is ill-conditioned: sum the impulse response instead
        steps = int(min(np.ceil(np.log(1e-17) / np.log(r)) + 10 * a.size, 2e7)) if r > 0 else 10 * a.size
        h = signal.lfilter(b, a, np.r_[1.0, np.zeros(steps - 1)])
        out = float(np.dot(h, h))
    return out


def white_residual_ui(rj_ui, design, f_baud_hz, *, n=2048, aliases=False) -> float:
    """The RMS a white jitter of ``rj_ui`` (one value per UI, flat from 0 to f_baud / 2) leaves at the sampling instants: its RMS times
    the RMS of |1 - H| over that band (the midpoints of ``n`` bins).

    ``aliases=True``: the exact residual of a white input, rj sqrt(1 + A), A the loop's noise
    gain per UI (:func:`loop_noise_gain` over the update interval). The input J and the loop's phase tau at the same UI are
    independent (the loop's phase there was decided from earlier UIs), so Var(J - tau) = sigma^2 + Var(tau) = sigma^2 (1 + A). The
    band mean of |1 - H|^2 reads the hold-averaged transfer, which leaves out the held phase's aliases: 2.1 % of A on the clock-recovery bench's design. An unstable loop keeps the band mean. The statistical walk keeps the default until its moved figures are
    decided; the time domain's locked mode takes the exact form.

    Examples
    --------
    >>> round(white_residual_ui(0.01, LoopDesign(0.05, 0.0, 8, 1), 1e10), 4)        # a narrow loop tracks little of it
    0.01
    >>> d = LoopDesign(0.05, 0.0, 8, 1)
    >>> round(white_residual_ui(0.01, d, 1e10, aliases=True) ** 2 / 1e-4 - 1 - loop_noise_gain(d) / 8, 15)
    0.0
    """
    if aliases:
        d = _design(design)
        if loop_is_stable(d):
            return float(rj_ui) * math.sqrt(1.0 + loop_noise_gain(d) / d.update_ui)
    f = (np.arange(n) + 0.5) * f_baud_hz / (2 * n)
    return float(rj_ui) * float(np.sqrt(np.mean(np.abs(1 - loop_transfer(design, f, f_baud_hz)) ** 2)))


def _tables(sources, f_baud_hz) -> list:
    """``(name, f_hz, psd)`` of each timing spectrum: a profile, a timing source, or a table."""
    out = []
    for i, s in enumerate(sources):
        if isinstance(s, PhaseNoiseProfile):
            src = s.timing_source(s.source or f"profile {i}", f_baud_hz)
            out.append((src.source_id, src.spectrum.f_hz, src.spectrum.psd))
        elif getattr(s, "spectrum", None) is not None:
            if getattr(s, "quantity", "timing") != "timing":
                raise ValueError(f"{s.source_id} is a {s.quantity} source; a clock's spectrum is timing")
            out.append((s.source_id, s.spectrum.f_hz, s.spectrum.psd))
        elif isinstance(s, tuple) and len(s) == 2:
            out.append((f"table {i}", np.asarray(s[0], dtype=float), np.asarray(s[1], dtype=float)))
        else:
            raise TypeError("a clock spectrum is a PhaseNoiseProfile, a timing NoiseSource with a spectrum, or (f_hz, psd_ui2_per_hz)")
    return out


def spectrum_residual_ui2(f_hz, psd, design, f_baud_hz, f_lo=0.0, f_hi=None) -> float:
    """The variance a timing spectrum (UI^2/Hz, one-sided) leaves at the sampling instants over a band: int S |1 - H|^2 df, as the
    statistical engine integrates it (:func:`~linkelf.core.noise.phase_noise.spectrum_variance`); ``design=None``: no loop.

    Examples
    --------
    >>> round(spectrum_residual_ui2([0.0, 5e9], [2e-14, 2e-14], None, 1e10), 12)      # 1e-4 UI^2: 0.01 UI RMS, no loop
    0.0001
    """
    hi = f_baud_hz / 2 if f_hi is None else float(f_hi)
    weight = None if design is None else (lambda f: np.abs(1 - loop_transfer(design, f, f_baud_hz)) ** 2)
    return float(spectrum_variance(f_hz, psd, f_lo, hi, weight))


# ------------------------------------------------------------------ hunting

class Hunting(NamedTuple):
    """A bang-bang loop's limit cycle (:func:`bb_hunting`, :func:`bb_limit_cycle`).

    Attributes
    ----------
    period_updates : int
        The cycle's period in updates; 0 when the loop settles (no cycle), or when its orbit does not repeat within the window
        analysed (then the other fields describe that window).
    peak_to_peak_ui : float
    std_ui : float
        About the orbit's mean, over whole periods.
    mean_ui : float
        The orbit's mean relative to the lock point.
    orbit_ui : numpy.ndarray
        The applied phase of each update over the periods analysed, minus the lock point.
    """

    period_updates: int
    peak_to_peak_ui: float
    std_ui: float
    mean_ui: float
    orbit_ui: np.ndarray


#: a loop that settles
NO_HUNTING = Hunting(0, 0.0, 0.0, 0.0, np.zeros(0))


def bb_limit_cycle(latency_updates, step_ui) -> Hunting:
    """The first-order bang-bang loop's limit cycle with a sharp detector, in closed form.

    Parameters
    ----------
    latency_updates : int
        D: the detector outputs of an update see the phase D updates older than the last one applied.
    step_ui : float
        Delta, the phase step per update, kp p_t / pd_gain.

    Returns
    -------
    Hunting
        Period 4D + 2, peak to peak (2D + 1) Delta, standard deviation Delta sqrt((4 D^2 + 4 D + 3) / 12), the orbit over one period
        (rising 2D + 1 steps, then falling as many).

    Examples
    --------
    >>> [round(bb_limit_cycle(d, 1.0).std_ui, 4) for d in (0, 1, 2)]           # T20: 1/2, sqrt(11/12), 3/2
    [0.5, 0.9574, 1.5]
    >>> h = bb_limit_cycle(1, 0.01)
    >>> h.period_updates, round(h.peak_to_peak_ui, 12)
    (6, 0.03)
    """
    D, step = int(latency_updates), float(step_ui)
    if D < 0 or not step >= 0:
        raise ValueError("a latency of 0 updates or more and a step that is not negative")
    up = np.arange(2 * D + 2) * step
    orbit = np.r_[up, up[-2:0:-1]]
    orbit = orbit - orbit.mean()
    return Hunting(4 * D + 2, (2 * D + 1) * step, step * math.sqrt((4 * D * D + 4 * D + 3) / 12), 0.0, orbit)


def update_gain(design, transition_density) -> float:
    """The small-signal gain of a loop's update against the mean of its sign detector's outputs: 1 where the update takes their mean;
    a majority vote's (:func:`~linkelf.core.signal.dsp.cdr.vote_gain`, ``design.vote``) at the transition density, so that a
    detector of gain K per UI runs the loop at K times this over ``pd_gain``. A vote's gain, its law and
    its variance here are those of identically distributed outputs; an edge comparator's offset makes NRZ's alternate between the
    two directions' means, for which they are not derived (the statistical walk refuses a vote with an offset).

    Examples
    --------
    >>> update_gain(LoopDesign(0.01, 0.0, 4), 0.5), update_gain(LoopDesign(0.01, 0.0, 4, vote=True), 0.5)
    (1.0, 2.1875)
    """
    d = _design(design)
    return vote_gain(d.update_ui, transition_density) if d.vote else 1.0


def _saturated(d: LoopDesign, pt) -> float:
    """An update's largest mean output (before ``pd_gain``) with every transition on one side: p_t for the mean of its outputs,
    1 - (1 - p_t)^U for a vote, which is 0 only where no UI of the update has a transition."""
    return 1.0 - (1.0 - float(pt)) ** int(d.update_ui) if d.vote else pt


def _law(d: LoopDesign, pt):
    """The update's mean error (before ``pd_gain``) against the mean of its UIs' outputs: None for the mean (the identity); a vote's
    law (:func:`~linkelf.core.signal.dsp.cdr.vote_mean`), tabulated on 4,001 points over [-p_t, p_t] and read linearly."""
    if not d.vote:
        return None
    grid = np.linspace(-float(pt), float(pt), 4001)
    table = vote_mean(d.update_ui, pt, grid)
    return lambda x: np.interp(x, grid, table)


def _detector_variance(d: LoopDesign, pt, k) -> float:
    """The detector's whole output variance on the phase axis, per UI, for its own noise: an update's output variance
    at the lock times U over its gain squared, p_t / K^2 for the mean of U outputs (each +-1 with probability p_t); for a vote
    U P(S != 0) / (G K)^2, G its :func:`update_gain`."""
    if not d.vote:
        return pt / (k * k)
    g = vote_gain(d.update_ui, pt) * k
    return d.update_ui * vote_variance(d.update_ui, pt) / (g * g)


def _white_density(curve, pt, lock, edge, dd_ui, d, tones_ui=()) -> float:
    """p_t, or p_t (1 - mu^2) with an edge comparator's offset on NRZ (the curve's ``direction``, smoothed as the S-curve is at the
    lock): the part of the output that alternates with NRZ's edges (a rising transition's mean mu, a falling one's -mu) is at
    high frequency and the loop's low-pass leaves it, so the detector's own noise is the rest. A vote's
    law is read on the whole p_t (its variance about the alternating means not derived: high, on the safe side).

    Tones move the operating point slowly, so mu follows them: the part left out is E[mu^2] over their phases, each tone's arcsine
    law by 32 Gauss-Chebyshev nodes, mu itself smoothed by the random and bounded jitter at each phase; with no tone, mu at the
    lock (E[mu]^2, the mean read through the tones, left more in, on the safe side). One or two
    tones: every pair of their nodes (32 or 1,024 points). More: the law of their sum on a grid of :data:`_TONE_SUM_POINTS`
    points, each tone's nodes put on it linearly and convolved in turn (:func:`_tone_sum_law`), so the work grows with the tones'
    number and not as 32^n (16.8 million points at 16 tones); against the law from the
    product of the tones' characteristic functions J0(a w), 16 tones within 1e-5 of E[mu^2]."""
    direction = getattr(curve, "direction", None)
    if direction is None or d.vote:
        return pt
    table = BbEdgeCurve(curve.offsets_ui, np.asarray(direction, dtype=float), curve.transition_density, curve.n_levels,
                        curve.transitions)
    nodes = np.cos((2.0 * np.arange(1, 33) - 1.0) * np.pi / 64.0)
    amps = sorted((abs(float(x)) for x in tones_ui if float(x)), reverse=True)
    weights = None
    if len(amps) <= 2:
        moved = np.zeros(1)
        for a in amps:
            moved = (moved[:, None] + (a * nodes)[None, :]).ravel()
    else:
        moved, weights = _tone_sum_law(amps, nodes)
    mu = bb_curve_at(table, float(lock) + moved, rj_ui=float(edge), dd_ui=float(dd_ui))[0]
    m2 = float(np.mean(mu * mu)) if weights is None else float(np.sum(weights * mu * mu))
    return pt * max(0.0, 1.0 - m2)


#: the grid the law of three or more tones' sum is held on (:func:`_tone_sum_law`)
_TONE_SUM_POINTS = 4097


def _tone_sum_law(amps, nodes) -> tuple:
    """The law of a sum of tones of peaks ``amps`` at independent uniform phases, each tone's arcsine law at its nodes a cos(theta)
    (equal weights): on a grid of :data:`_TONE_SUM_POINTS` points over +-sum(amps), each tone's nodes put on it linearly (the two
    nearest points, its mean kept) and convolved in turn, in full and its centre kept: a tone of more than 2047/2048 of the sum
    (one large tone beside slow ones the loop tracks to a residual of 1e-5 UI, say) has a kernel longer than the grid, whose
    ``mode="same"`` convolution grew past it. ``(points, weights)``, the weights summing
    to 1, the points with none dropped."""
    span = float(np.sum(amps))
    n = _TONE_SUM_POINTS
    h = 2.0 * span / (n - 1)
    w = np.zeros(n)
    w[(n - 1) // 2] = 1.0
    for a in amps:
        v = a * np.asarray(nodes, dtype=float) / h
        m = int(np.ceil(a / h)) + 1
        k = np.zeros(2 * m + 1)
        lo = np.floor(v).astype(int)
        f = v - lo
        np.add.at(k, lo + m, (1.0 - f) / v.size)
        np.add.at(k, lo + m + 1, f / v.size)
        w = np.convolve(w, k)[m: m + n]                  # the centre: the sum never leaves +-span, so nothing is cut
    x = -span + h * np.arange(n)
    keep = w > 0
    return x[keep], w[keep] / float(np.sum(w))


def _step(d: LoopDesign, pd_gain, pt) -> float:
    return abs(d.kp) * _saturated(d, pt) / float(pd_gain)


def _orbit(d: LoopDesign, s_of, pd_gain, start, lock, n_updates, law=None):
    """The mean-field recursion: the loop's update rule (as the time-domain loop runs it) with the detector's mean output s_of(offset)."""
    lags, w = _lags(d)
    step = 1.0 / d.pi_steps_per_ui if d.pi_steps_per_ui else 0.0
    applied = np.zeros(n_updates + 1)
    phase = lock + start
    look = d.interpolator.applied_phase if d.interpolator is not None else None       # the table's lookup in place of the rounding
    applied[0] = look(phase) if look else np.round(phase / step) * step if step else phase
    integral = 0.0
    for n in range(1, n_updates + 1):
        idx = np.maximum(n - lags, 0)
        e = float(np.dot(w, s_of(applied[idx])))
        e = (float(law(e)) if law is not None else e) / pd_gain
        integral += d.ki * e
        phase = phase + d.kp * e + integral
        applied[n] = look(phase) if look else np.round(phase / step) * step if step else phase
    return applied


def _cycle(x, tol):
    """The smallest period of a sequence's tail, 0 if none within half of it."""
    for p in range(1, x.size // 2):
        if np.max(np.abs(x[p:] - x[:-p])) <= tol:
            return p
    return 0


def bb_hunting(design, curve, pd_gain, *, rj_ui=0.0, dd_ui=0.0, tones_ui=(), lock_ui=None, n_updates=6000, window=2400) -> Hunting:
    """The hunting of a bang-bang loop: the limit cycle of its mean-field recursion, or none when the loop settles.

    The loop's own update recursion (proportional plus integral, interval averaging, latency, decision delay, the interpolator's
    rounding) is run with the detector replaced by its mean output, the edge curve smoothed by the random and bounded jitter at the
    edges (:func:`~linkelf.core.analysis.bb_detector.bb_curve_at`). If the loop linearized at the lock point is stable, the lock
    point attracts and there is no cycle. Otherwise the recursion runs from three starting offsets (fractions of the phase step
    that are not multiples of one another) and the orbit of largest peak to peak is kept (with an integral path more than one can
    exist).

    Parameters
    ----------
    design : LoopDesign or ClockRecovery
    curve : BbEdgeCurve
    pd_gain : float
        The loop's normalization: its mean detector output over this is the phase error.
    rj_ui, dd_ui, tones_ui : default 0, 0, ()
        The jitter at the edges the curve is smoothed by (:func:`~linkelf.core.analysis.bb_detector.bb_curve_at`).
    lock_ui : float, optional
        Default: the smoothed curve's own.
    n_updates : int, default 6000
    window : int, default 2400
        The last updates analysed.

    Returns
    -------
    Hunting

    Examples
    --------
    A sharp detector (NRZ, p_t = 1/2) with one update of latency and a step of 0.01 UI: T20's cycle.

    >>> c = BbEdgeCurve(np.array([-1.0, -1e-7, 1e-7, 1.0]), np.array([0.5, 0.5, -0.5, -0.5]), 0.5, 2, "symmetric")
    >>> h = bb_hunting(LoopDesign(0.02, 0.0, 4, 4), c, 1.0)
    >>> h.period_updates, round(h.peak_to_peak_ui, 9), round(h.std_ui / bb_limit_cycle(1, 0.01).std_ui, 6)
    (6, 0.03, 1.0)
    """
    d = _design(design)
    if not pd_gain > 0:
        raise ValueError("pd_gain is positive")
    lock, gain = _lock(curve, rj_ui, dd_ui, tones_ui)
    if lock_ui is not None:
        lock = float(lock_ui)
        _, der = bb_curve_at(curve, [lock], rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)
        gain = float(-der[0])
    if not np.isfinite(lock):
        raise ValueError("the curve has no lock point")
    pt = curve.transition_density
    if np.isfinite(gain) and gain > 0 and loop_is_stable(d.scaled(gain * update_gain(d, pt) / pd_gain)):
        return NO_HUNTING
    delta = _step(d, pd_gain, pt)
    law = _law(d, pt)
    lags, _ = _lags(d)
    reach = (2 * int(lags.max()) + 1) * delta * (1 + 20 * abs(d.ki) / max(abs(d.kp), 1e-300)) + 6 * (rj_ui + dd_ui) + sum(tones_ui)
    best = None
    half = min(max(4 * reach, 0.01), 1.0)
    grid = mean = None
    for start in _STARTS:
        while True:
            if grid is None:
                grid = lock + np.linspace(-half, half, 4001)
                mean = bb_curve_at(curve, grid, rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)[0]
            x = _orbit(d, lambda o: np.interp(o, grid, mean), pd_gain, start * delta, lock, int(n_updates), law)[-int(window):]
            if np.max(np.abs(x - lock)) < 0.9 * half or half >= 1.0:
                break
            half, grid = min(2 * half, 1.0), None
        pp = float(np.ptp(x))
        p = _cycle(x, 1e-9 * max(pp, 1e-15))
        orbit = x[-(x.size // p) * p:] if p else x
        h = Hunting(p, pp, float(np.std(orbit)), float(np.mean(orbit) - lock), orbit - lock)
        if best is None or h.peak_to_peak_ui > best.peak_to_peak_ui:
            best = h
    return best


# ------------------------------------------------------------------ the orbit under a drift

#: the turns of the orbit under a drift run before it is read (:func:`bb_orbit`), and read: whole turns of the code (or of the step,
#: with no table), chosen by a convergence check (the module notes)
ORBIT_SETTLE_TURNS = 1
ORBIT_READ_TURNS = 4
#: the most updates an orbit runs: a drift so slow that its settling and reading turns need more is read over fewer turns (at least
#: one), and one whose single turn needs more is read over this many updates' worth of whole steps of the code
ORBIT_MAX_UPDATES = 200_000


class BbOrbit(NamedTuple):
    """A bang-bang loop's mean-field orbit under a drift (:func:`bb_orbit`).

    Attributes
    ----------
    ppm : float
        The drift's mean, ppm, positive when the loop's phase grows.
    turn_ui : float
        The UIs of one turn at that mean: of the interpolator's code through its table, or through one step with no table (the
        rounding's period); 0 for a continuous phase, read over updates instead.
    settle_turns, read_turns : int
        Whole turns run before the orbit is read, and read.
    updates : int
        The loop's updates run in all.
    bounded_ui : float
        The peak over a turn of the orbit's part synchronous with the turn, its harmonics up to half the codes of a turn (the table's
        band, as :func:`interpolator_jitter` reads it), about its mean: the dual-Dirac amplitude the statistical engine adds.
    spread_ui : float
        The RMS of the rest of the sampling error, about its mean: the hunting and the rounding under the drift (the code's steps,
        the loop's motion that is not locked to the turn).
    mean_ui : float
        The sampling error's mean against the lock: the loop's lag behind the drift, and the hunting's asymmetry under it.
    std_ui : float
        The sampling error's RMS about its mean, every part of it.
    harmonics_ui : numpy.ndarray
        The synchronous part's harmonics 1, 2, ... of the turn, amplitudes, up to the band.
    waveform_ui : numpy.ndarray
        The synchronous part over one turn, band-limited, about its mean.
    held : bool
        Whether the loop held the drift: its sampling error stayed within the curve read around the lock (no slip).
    applied_bounded_ui : float
        The same synchronous peak of the run with the interpolator as the loop applies it, its rounding's steps locked to the turn:
        what a loop with no randomness at all (no noise, a transition on every UI) keeps, and a run's own noise spreads away.
    """

    ppm: float
    turn_ui: float
    settle_turns: int
    read_turns: int
    updates: int
    bounded_ui: float
    spread_ui: float
    mean_ui: float
    std_ui: float
    harmonics_ui: np.ndarray
    waveform_ui: np.ndarray
    held: bool
    applied_bounded_ui: float = 0.0


def _drift_ui(ppm, spread, f_baud_hz, n_ui) -> np.ndarray:
    """theta_j, the phase the loop follows at UI j = 0 .. n_ui, UI: the constant drift and each spread spectrum's profile summed
    UI by UI (0 at UI 0)."""
    rate = np.full(int(n_ui), float(ppm) * 1e-6)
    if spread:
        t = np.arange(int(n_ui)) / float(f_baud_hz)
        for sign, s in spread:
            rate = rate + sign * np.asarray(s.frequency_ppm(t), dtype=float) * 1e-6
    return np.r_[0.0, np.cumsum(rate)]


def _look(d: LoopDesign):
    """The applied phase for the loop's phase, as the time-domain loop applies it: the interpolator's table, the rounding of
    ``pi_steps_per_ui``, or the phase itself; and ``(the turn of the code in UI of phase, codes per turn)`` (None, 0 for a continuous
    phase)."""
    pi = d.interpolator
    if pi is not None:
        step = float(pi.step_ui)
        if pi.table_ui:
            table = [float(v) for v in pi.table]
            n = len(table)

            def look(p):
                c = round(p / step)
                return c * step + table[c % n]

            return look, (float(pi.ui_per_turn), int(pi.codes_per_turn))
        return (lambda p: round(p / step) * step), (step, 1)
    if d.pi_steps_per_ui:
        step = 1.0 / float(d.pi_steps_per_ui)
        return (lambda p: round(p / step) * step), (step, 1)
    return (lambda p: p), (None, 0)


def bb_orbit(design, curve, pd_gain, ppm, *, spread=(), f_baud_hz=None, rj_ui=0.0, dd_ui=0.0, tones_ui=(), lock_ui=None,
             settle_turns=ORBIT_SETTLE_TURNS, read_turns=ORBIT_READ_TURNS, max_updates=ORBIT_MAX_UPDATES, n_grid=4001) -> BbOrbit:
    """A bang-bang loop's orbit under a drift: its own update recursion with the data's phase ramp in the detector's argument and
    the interpolator looked up inside, the detector its mean output (the mean field, as :func:`bb_hunting` runs it with no drift; the
    module notes, "The orbit under a drift").

    The data's phase on the loop's axis moves by theta_j at UI j (``ppm`` 1e-6 per UI, and each spread spectrum's profile), so the
    edge of the decision of UI k reads the curve at the applied phase less theta there; the loop's phase is looked up in the
    interpolator's table, or rounded to ``pi_steps_per_ui``, as the time-domain loop applies it (:func:`_look`); the curve is the
    edge curve smoothed by the random and bounded jitter at the edges (:func:`~linkelf.core.analysis.bb_detector.bb_curve_at`), each
    update's UIs averaged at their own offsets of the mean drift. It runs ``settle_turns`` whole turns (of the code through the table,
    or through one step with no table: the rounding's period; at least a spread spectrum's period), then ``read_turns`` more, read at
    every UI: the sampling error is the applied phase less theta and the lock. Its mean is ``mean_ui``; about it, the part
    synchronous with the turn (averaged on the turn's phase, its harmonics up to half the codes of a turn) of a second run, with the
    table looked up band-limited and continuous (no rounding, whose steps a mean field locks to the turn), peaks at ``bounded_ui``; the
    first run's rest, less its own synchronous part, the hunting and the rounding under the drift, has the RMS ``spread_ui``. With an
    integral path the loop starts with the integral at the drift's slope per update; a first-order loop starts where its curve's mean
    holds the drift (``kp`` E[z] / ``pd_gain`` = U ppm 1e-6), or at the lock if none does (it slips; ``held`` False).

    Parameters
    ----------
    design : LoopDesign or ClockRecovery
        At its own gains: the detector's mean output over ``pd_gain`` is the phase error, as the loop takes it.
    curve : BbEdgeCurve
    pd_gain : float
    ppm : float
        The drift the loop's phase follows, constant part, ppm (positive: its phase grows).
    spread : sequence, default ()
        Spread spectrum profiles added to it (:class:`~linkelf.core.noise.jitter.SpreadSpectrum`), each a level or ``(sign, level)``,
        the sign with which the loop follows its frequency (1 for a sampler's, the loop's phase rising with the frequency), with
        ``f_baud_hz``.
    f_baud_hz : float, optional
    rj_ui, dd_ui, tones_ui : default 0, 0, ()
        The jitter at the edges the curve is smoothed by (an interpolator's own tones are in the recursion, not here).
    lock_ui : float, optional
        The reference the sampling error is read from. Default: the smoothed curve's own lock.
    settle_turns, read_turns : int
    max_updates : int
        A cap on the updates: fewer read turns when the cap needs it (at least one); and when one turn of settling and one of
        reading need more, a continuous phase's reading: the turns are given up and the cap's updates read (``read_turns`` 0).
    n_grid : int, default 4001
        Points of the curve read around the lock.

    Returns
    -------
    BbOrbit

    Raises
    ------
    ValueError
        No drift (:func:`bb_hunting` is the orbit with none), a ``pd_gain`` that is not positive, a curve with no lock point, or a
        spread spectrum with no ``f_baud_hz``.

    Examples
    --------
    A first-order loop on a sharp detector under 100 ppm, an ideal interpolator of 1/64 UI: the drift carries the code, and the
    sampling error is the relay's steps and the rounding, its spread about the step over sqrt(12) or more.

    >>> from linkelf.core.analysis.bb_detector import BbEdgeCurve
    >>> c = BbEdgeCurve(np.array([-1.0, -1e-7, 1e-7, 1.0]), np.array([0.5, 0.5, -0.5, -0.5]), 0.5, 2, "symmetric")
    >>> o = bb_orbit(LoopDesign(0.004, 0.0, 16, 16, 0, 64), c, 1.0, 100.0, rj_ui=0.002)
    >>> o.held, o.bounded_ui, bool(o.spread_ui > (1 / 64) / np.sqrt(12))
    (True, 0.0, True)
    """
    d = _design(design)
    if not pd_gain > 0:
        raise ValueError("pd_gain is positive")
    spread = tuple((float(x[0]), x[1]) if isinstance(x, tuple) else (1.0, x) for x in spread)
    if spread and f_baud_hz is None:
        raise ValueError("a spread spectrum's profile needs f_baud_hz")
    mean_ppm = float(ppm) + sum(sign * (s.deviation_ppm / 2 if s.spread == "down" else 0.0) for sign, s in spread)    # its mean
    if not mean_ppm and not spread:
        raise ValueError("an orbit under a drift needs a drift: with none, bb_hunting is the orbit")
    nu = mean_ppm * 1e-6                                              # the mean drift, UI per UI
    lock, _ = _lock(curve, rj_ui, dd_ui, tones_ui)
    if lock_ui is not None:
        lock = float(lock_ui)
    if not np.isfinite(lock):
        raise ValueError("the curve has no lock point")
    U, L, c = d.update_ui, d.latency_ui, d.decision_delay_ui
    look, (turn_phase, n_codes) = _look(d)
    # the turns: of the code, at the mean drift; with no table and no rounding, none
    turn_ui = abs(turn_phase / nu) if turn_phase and nu else 0.0
    if spread:
        period = max(float(f_baud_hz) / s.rate_hz for _, s in spread)
        turn_ui = max(turn_ui, period) if turn_ui else period
    settle, read = int(settle_turns), int(read_turns)
    if turn_ui:
        per_turn = turn_ui / U
        read = max(min(read, int((max_updates - settle * per_turn) // per_turn)), 1)
        if (settle + read) * per_turn > max_updates:                   # one turn is more than the cap: read the cap's updates
            settle, read, turn_ui = 0, 0, 0.0
    n_settle = int(math.ceil(settle * turn_ui / U)) if turn_ui else min(int(max_updates) // 5, 20000)
    n_read = int(math.ceil(read * turn_ui / U)) if turn_ui else int(max_updates) - n_settle
    n = n_settle + n_read
    theta = _drift_ui(float(ppm), spread, f_baud_hz, (n + 2) * U + L + c + 1)
    # the curve around the lock, each lag group's UIs averaged at their offsets of the mean drift (exact for a constant drift)
    lags, w = _lags(d)
    table = getattr(d.interpolator, "table", None)
    amp = float(np.max(np.abs(table))) if table is not None and np.size(table) else 0.0
    step = 1.0 / d.pi_steps_per_ui if d.pi_steps_per_ui else (float(d.interpolator.step_ui) if d.interpolator is not None else 0.0)
    delta = _step(d, pd_gain, curve.transition_density)
    half = max(4 * (amp + step + delta * (2 * int(lags.max()) + 1) + 3 * (rj_ui + dd_ui) + float(sum(tones_ui)) + U * abs(nu)), 0.05)
    if spread:
        half += float(np.ptp(theta - np.arange(theta.size) * nu))
    half = min(half, 1.0)
    grid = lock + np.linspace(-half, half, int(n_grid))
    groups = _orbit_groups(d, nu, grid, lambda t: bb_curve_at(curve, t, rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)[0])
    # the start: a first-order loop where its mean output holds the drift, a second-order one at the lock with the drift in its
    # integral
    kp, ki = d.kp, d.ki
    start, integ = lock, 0.0
    if ki:
        integ = U * nu
    elif kp:
        need = pd_gain * U * nu / kp
        held_mean = np.sum([wg * np.asarray(v) for _, wg, v in groups], axis=0)
        if d.vote:                                                    # what the vote makes of the mean output
            held_mean = vote_mean(U, curve.transition_density, held_mean)
        hit = np.flatnonzero(np.diff(np.sign(held_mean - need)) != 0)
        if hit.size:
            j = hit[np.argmin(np.abs(grid[hit] - lock))]
            start = float(grid[j])
    base = [float(theta[k * U]) for k in range(n + 1)]
    law = _law(d, curve.transition_density)
    hard, out = _recursion(d, groups, grid, base, pd_gain, start, integ, look, law)
    j = np.arange(n_settle * U + L, n * U + L)                       # every UI read: update m's phase holds from UI m U + L
    x = hard[(j - L) // U] - theta[j] - lock
    mean = float(np.mean(x))
    x = x - mean
    band = n_codes // 2 if turn_ui and read and turn_phase else 0
    phi = np.mod((lock + theta[j]) / turn_phase, 1.0) if band else None
    bins = int(min(max(8 * n_codes, 64), max(turn_ui // 4, 8))) if band else 0
    band = min(band, bins // 4)
    _, applied_bounded, wave = _synchronous(x, phi, bins, band, n_codes)
    rest = x - wave
    harmonics, waveform, bounded = np.zeros(0), np.zeros(0), 0.0
    if band:                                    # the synchronous part: the table looked up band-limited, the rounding left out
        smooth, out_smooth = _recursion(d, groups, grid, base, pd_gain, start, integ, _band_limited(d.interpolator), law)
        xs = smooth[(j - L) // U] - theta[j] - lock
        harmonics, bounded, _ = _synchronous(xs - np.mean(xs), phi, bins, band, n_codes)
        waveform = _synchronous(xs - np.mean(xs), phi, bins, band, n_codes, on_bins=True)[2]
        out = out or out_smooth
    return BbOrbit(float(mean_ppm), float(turn_ui), settle if turn_ui else 0, read if turn_ui else 0, int(n), float(bounded),
                   float(np.std(rest)), mean, float(np.std(x)), harmonics, waveform, not out, float(applied_bounded))


def _orbit_groups(d: LoopDesign, nu, grid, smoothed) -> list:
    """The loop's detector output by lag group for :func:`_recursion`: ``(lag, weight, values on grid)``, each group's UIs of an
    update averaged at their own offsets of the drift ``nu`` (UI per UI): the decision of UI k = n U - i reads its edge at sampler UI
    k - c, where the data's phase is theta(n U) - (i + c) nu, so the group's curve at y = applied - theta(n U) is the mean of the
    curve at y + (i + c) nu. ``smoothed`` gives the curve at offsets; it is read once, on a grid wide enough for every UI's shift."""
    U, L, c = d.update_ui, d.latency_ui, d.decision_delay_ui
    lags, w = _lags(d)
    i = np.arange(1, U + 1)
    lag_of = -np.floor((-i - c - L) / U).astype(int)
    reach = float(np.max(np.abs((i + c) * nu)))                     # the curve smoothed once, read at each UI's offset
    n_grid = len(grid)
    wide = np.linspace(grid[0] - reach, grid[-1] + reach, n_grid + 2 * int(np.ceil(reach / (grid[1] - grid[0]))) + 2)
    smooth = np.asarray(smoothed(wide), dtype=float)
    groups = []
    for g, wg in zip(lags, w):
        shifts = (i[lag_of == g] + c) * nu
        vals = np.mean([np.interp(grid + s, wide, smooth) for s in shifts], axis=0)
        groups.append((int(g), float(wg), vals.tolist()))
    return groups


def _band_limited(interpolator):
    """The interpolator's table band-limited (its harmonics up to half its codes, :func:`_fine_table`) and read continuously: the
    applied phase the loop's phase would get with no rounding, which keeps the table's tones and none of the code's steps."""
    fine = int(max(16 * interpolator.codes_per_turn, 4096))
    e = _fine_table(interpolator, fine)
    grid = [float(v) for v in np.r_[e, e[:1]]]
    turn = float(interpolator.ui_per_turn)
    scale = fine / turn

    def look(p):
        u = (p % turn) * scale
        j = int(u)
        if j >= fine:
            j = fine - 1
        return p + grid[j] + (u - j) * (grid[j + 1] - grid[j])

    return look


def _recursion(d, groups, grid, base, pd_gain, start, integ, look, law=None):
    """The loop's update recursion on the mean output (:func:`bb_orbit`): its applied phase at each update, and whether the phase left
    the curve read around the lock."""
    n_grid = len(groups[0][2])
    g0, inv = float(grid[0]), (n_grid - 1) / (float(grid[-1]) - float(grid[0]))
    top = n_grid - 1
    kp, ki = d.kp, d.ki
    n = len(base) - 1
    applied = [0.0] * (n + 1)
    phase = start
    applied[0] = look(phase)
    out = False
    for m in range(1, n + 1):
        e = 0.0
        b = base[m]
        for g, wg, v in groups:
            k = m - g
            u = ((applied[k] if k > 0 else applied[0]) - b - g0) * inv
            if u <= 0.0:
                s = v[0]
                out = True
            elif u >= top:
                s = v[top]
                out = True
            else:
                i = int(u)
                s = v[i] + (u - i) * (v[i + 1] - v[i])
            e += wg * s
        if law is not None:                                     # a vote's law on the update's mean output
            e = float(law(e))
        e /= pd_gain
        integ += ki * e
        phase += kp * e + integ
        applied[m] = look(phase)
    return np.asarray(applied), out


def _synchronous(x, phi, bins, band, n_codes, *, on_bins=False):
    """A sampling error's part synchronous with the turn: averaged on the turn's phase ``phi`` in ``bins`` bins, its harmonics 1 to
    ``band`` kept. Returns ``(amplitudes, peak, waveform)``: the waveform at each sample (on the bins' centres with ``on_bins``);
    nothing with no band."""
    if not band:
        return np.zeros(0), 0.0, (np.zeros(0) if on_bins else np.zeros(np.shape(x)))
    idx = np.minimum((phi * bins).astype(np.int64), bins - 1)
    avg = np.bincount(idx, weights=x, minlength=bins) / np.maximum(np.bincount(idx, minlength=bins), 1)
    spec = np.fft.rfft(avg)
    k = np.arange(1, band + 1)
    coef = 2 * spec[k] / bins
    z = np.zeros(spec.size, dtype=complex)
    z[k] = spec[k]
    wave = np.fft.irfft(z, bins)
    if not on_bins:
        centres = (np.arange(bins) + 0.5) / bins
        wave = np.interp(phi, np.r_[centres - 1, centres, centres + 1], np.r_[wave, wave, wave])
    return np.abs(coef), _turn_peak(coef, k, n_codes), wave


# ------------------------------------------------------------------ a tone's own gain

def bb_describing_gain(curve, amplitude_ui, lock_ui, *, rj_ui=0.0, dd_ui=0.0, n=128, law=None) -> float:
    """The gain a bang-bang detector shows a sinusoidal phase error of peak B about its lock point: its describing function.

    N(B) = -(1 / (pi B)) int_0^(2 pi) S(lock + B sin theta) sin theta d theta, the fundamental of the mean output over B (Gelb and
    Vander Velde, *Multiple-Input Describing Functions and Nonlinear System Design*, 1968), with S the curve smoothed by the random
    and bounded jitter at the edges. A tone that the loop tracks sees this gain at its own residual amplitude, not the slope at the
    lock: by parts N(B) = E[2 cos^2(theta) S'(lock + B sin theta)], which weights the curve near the lock where a dither of the same
    amplitude (the arcsine law, :func:`~linkelf.core.analysis.bb_detector.bb_curve_at`) weights its extremes. Far beyond the
    crossings' spread it falls as 4 p_t / (pi B), the relay's.

    Parameters
    ----------
    curve : BbEdgeCurve
    amplitude_ui : float
        B, the tone's peak at the edges; 0 gives the slope at the lock.
    lock_ui : float
    rj_ui, dd_ui : float, default 0
    n : int, default 128
        Points over a period (the midpoint rule, exact for a trigonometric polynomial below degree n).
    law : callable, optional
        What the loop's update makes of the mean output, applied to S before the fundamental is taken: a majority vote's law
        (:func:`~linkelf.core.signal.dsp.cdr.vote_mean`), which saturates within the crossings' spread.
        Read with ``amplitude_ui`` above 0. None: the mean, as before.

    Returns
    -------
    float

    Examples
    --------
    A sharp step of p_t = 1/2: N(B) = 4 p_t / (pi B), the relay's describing function.

    >>> c = BbEdgeCurve(np.array([-1.0, -1e-7, 1e-7, 1.0]), np.array([0.5, 0.5, -0.5, -0.5]), 0.5, 2, "symmetric")
    >>> round(bb_describing_gain(c, 0.05, 0.0) / (4 * 0.5 / (np.pi * 0.05)), 3)
    1.0
    """
    b = float(amplitude_ui)
    if b <= 0:
        return float(-bb_curve_at(curve, [float(lock_ui)], rj_ui=rj_ui, dd_ui=dd_ui)[1][0])
    theta = (np.arange(int(n)) + 0.5) * 2 * np.pi / int(n)
    mean = bb_curve_at(curve, float(lock_ui) + b * np.sin(theta), rj_ui=rj_ui, dd_ui=dd_ui)[0]
    if law is not None:
        mean = law(mean)
    return float(-2 * np.mean(mean * np.sin(theta)) / b)


def _tone_left(curve, d, pd_gain, f_baud_hz, tones, lock, edge, dd_ui, start_gain, tol=1e-6, max_iter=60):
    """Each tone's residual at the edges and the gain it sees: B = A |1 - H_N(f)| with N = N(B), solved per tone."""
    left, gains = [], []
    g = update_gain(d, curve.transition_density)
    law = _law(d, curve.transition_density)             # a vote's tone sees its own law's describing gain
    for a, f in tones:
        k = float(start_gain)
        for _ in range(max_iter):
            b = a * abs(1 - loop_transfer(d.scaled(k * g / pd_gain), [f], f_baud_hz)[0])
            k_new = (bb_describing_gain(curve, b, lock, rj_ui=edge, dd_ui=dd_ui, law=law) / g if law is not None and b > 0
                     else bb_describing_gain(curve, b, lock, rj_ui=edge, dd_ui=dd_ui))
            if not (np.isfinite(k_new) and k_new > 0):
                break
            done = abs(k_new / k - 1) < tol
            k = 0.5 * (k + k_new)
            if done:
                break
        left.append(float(a * abs(1 - loop_transfer(d.scaled(k * g / pd_gain), [f], f_baud_hz)[0])))
        gains.append(float(k))
    return tuple(left), tuple(gains)


# ------------------------------------------------------------------ slewing

def bb_slew_bound(design, pd_gain, transition_density, f_baud_hz) -> tuple:
    """How fast a bang-bang loop can move its phase: ``(slope_ui_per_s, slope_change_ui_per_s2)``.

    The proportional path moves the phase by at most kp s / pd_gain per update, so kp s f_u / pd_gain UI/s with f_u = f_baud /
    update_ui; the integral path changes the phase's slope by at most ki s / pd_gain per update, ki s f_u^2 / pd_gain UI/s^2 (0
    for a first-order loop). Each by the sizes of kp, ki and pd_gain: a rate, not signed (a
    negative pd_gain read "beyond -1.038e+07 UI/s"). s is the update's saturated output: p_t for the mean of its outputs, 1 - (1 - p_t)^U for a majority
    vote (``design.vote``).

    Examples
    --------
    >>> s, a = bb_slew_bound(LoopDesign(0.05, 0.001, 16), 4.0, 0.25, 26.5625e9)
    >>> round(s / 1e6, 4), round(a / 1e12, 4)
    (5.188, 172.2574)
    """
    d = _design(design)
    fu = float(f_baud_hz) / d.update_ui
    k = float(_saturated(d, float(transition_density))) / abs(float(pd_gain))     # its size
    return abs(d.kp) * k * fu, abs(d.ki) * k * fu * fu


#: the share of a bang-bang loop's slew estimates (:func:`bb_slew_bound`, a clock recovery's ``slew_bound_ui_per_ui``: an ideal
#: saturated detector, the eye open to the unstable point) that :func:`bb_slew_notes` takes as followed.
#: The module record's part ``round4``: a steady drift at 0.7 of the estimate held with no slip in all of its
#: closed-loop time-domain runs (NRZ at 0.03 and 0.08 UI RMS of edge jitter and PAM4 at 0.03 and 0.05; 4, 8, 16 and 32 UI per
#: update; first and second order, a vote, full precision and frequency registers that step rarely; two seeds each, 100,000 UI and
#: 400,000 on the hardest), and slipped at 0.8 on PAM4 at 0.05 UI (U = 8 and 16); other runs slipped from 0.85 of it
#: (PAM4), 0.9 (NRZ at 0.08 UI) and 0.85 of the reach term alone with the proportional path saturated.
SLEW_SAFE_SHARE = 0.7


def bb_slew_notes(design, pd_gain, transition_density, f_baud_hz, *, tones=(), ppm=(), name="cdr", lock_in_ui=None,
                  range_ui=None) -> tuple:
    """Warnings for jitter a bang-bang loop may not follow: a tone, or a frequency offset, past :data:`SLEW_SAFE_SHARE` of its
    estimate (on the safe side: the estimates are upper ones, an ideal saturated detector and the eye open to the unstable point).

    A tone of peak A at f needs a phase slope 2 pi f A; a first-order loop follows it while that is within its slope bound
    (:func:`bb_slew_bound`). A second-order loop also follows it when its integral path can (the slope's change (2 pi f)^2 A within
    the integral bound), so only a tone beyond both is reported (an inference: the two paths are taken one at a time). A frequency
    offset of ppm drifts ppm 1e-6 f_baud UI/s. A first-order loop does not follow one past its slope bound. A second-order loop's
    integral follows one up to what its frequency register holds, and its proportional path adds its slope bound past that
    (``range_ui``, the register's range as a drift in UI per UI; None: no word length, no limit); from a step at its lock it
    takes one with no slip only up to its lock-in range (``lock_in_ui``, UI per UI: the clock recovery's
    ``slew_bound_ui_per_ui``, itself an upper estimate; None: not said): past it the loop slips while its integral builds, and the
    walk, which takes the loop locked, does not show those slips.

    Returns
    -------
    tuple of str

    Examples
    --------
    >>> notes = bb_slew_notes(LoopDesign(0.05, 0.0, 16), 4.0, 0.25, 26.5625e9, tones=((1.0, 1e6),), ppm=(300.0,))
    >>> len(notes), notes[0].split(":")[0]
    (2, 'cdr')
    """
    slope, change = bb_slew_bound(design, pd_gain, transition_density, f_baud_hz)
    share, fb = SLEW_SAFE_SHARE, float(f_baud_hz)
    out = []
    for a, f in tones:
        need = 2 * np.pi * float(f) * abs(float(a))
        bend = (2 * np.pi * float(f)) ** 2 * abs(float(a))
        if need > share * slope and (change == 0 or bend > share * change):
            whole = need > slope and (change == 0 or bend > change)
            out.append(f"{name}: a tone of {abs(a):.4g} UI at {f:.4g} Hz needs a phase slope of {need:.4g} UI/s, " + (
                f"beyond the bang-bang loop's {slope:.4g} UI/s{'' if change == 0 else ' and its integral path'}: it slews, and the "
                "linear model does not hold" if whole else
                f"past {share:g} of the bang-bang loop's {slope:.4g} UI/s{'' if change == 0 else ' and of its integral path'} (an upper "
                "estimate): it may slew, and the linear model then does not hold"))
    for p in ppm:
        drift = abs(float(p)) * 1e-6 * fb
        if change == 0:
            if drift > share * slope:
                out.append(f"{name}: a frequency offset of {p:g} ppm drifts {drift:.4g} UI/s, " + (
                    f"beyond the first-order bang-bang loop's {slope:.4g} UI/s: it cannot follow it" if drift > slope else
                    f"past {share:g} of the first-order bang-bang loop's {slope:.4g} UI/s (an upper estimate): it may not follow it"))
            continue
        hold = math.inf if range_ui is None else float(range_ui) * fb + slope
        if drift > share * hold:
            out.append(f"{name}: a frequency offset of {p:g} ppm drifts {drift:.4g} UI/s, " + (
                f"beyond what the bang-bang loop's frequency register holds with its proportional path's slope ({hold:.4g} UI/s): "
                "it cannot follow it" if drift > hold else
                f"past {share:g} of what the bang-bang loop's frequency register holds with its proportional path's slope "
                f"({hold:.4g} UI/s, an upper estimate): it may not follow it"))
        elif lock_in_ui is not None and drift > share * float(lock_in_ui) * fb:
            out.append(f"{name}: a frequency offset of {p:g} ppm drifts {drift:.4g} UI/s, past {share:g} of the bang-bang loop's lock-in "
                       f"range ({float(lock_in_ui) * fb:.4g} UI/s, an upper estimate): from a step at its lock it may slip while its "
                       "integral builds, which a time-domain run shows and the walk, taking the loop locked, does not")
    return tuple(out)


# ------------------------------------------------------------------ the operating point

class BbOperatingPoint(NamedTuple):
    """A bang-bang clock recovery's operating point (:func:`bb_operating_point`).

    Attributes
    ----------
    gain : float
        K, the detector's gain at the lock point with the jitter at the edges, per UI.
    lock_ui : float
        The lock point on the clock recovery's phase axis.
    kp, ki : float
        The loop's gains on the true phase error: the design's times K / pd_gain.
    random_ui : float
        The random jitter at the sampling instants: the input's residual and the detector's own noise, in quadrature.
    input_ui : float
        The input's random jitter (white RJ and spectra) through 1 - H.
    self_ui : float
        The detector's own noise through the loop: its output's noise about its slope (Bussgang's w, of variance p_t - K^2
        sigma_e^2 with sigma_e the whole spread at the edges), not its whole variance p_t, which would count the
        edges' jitter again.
    bounded_ui : float
        The bounded jitter left at the sampling instants, as a dual-Dirac amplitude: the dual-Dirac levels, which the loop does not
        track, and each tone's residual.
    tones_ui : tuple of float
        Each tone's residual peak, A |1 - H_N(f)|, with N the describing-function gain at that residual
        (:func:`bb_describing_gain`), in the order given.
    tone_gains : tuple of float
        That N for each tone.
    hunting : Hunting
    edge_ui : float
        The RMS of the jitter the gain is read with: the random jitter and the hunting.
    stable : bool
        Whether the loop linearized at K is stable.
    converged : bool
    iterations : int
    history : tuple
        K after each pass.
    given : bool
        The gain (and lock point) were given rather than solved.
    """

    gain: float
    lock_ui: float
    kp: float
    ki: float
    random_ui: float
    input_ui: float
    self_ui: float
    bounded_ui: float
    tones_ui: tuple
    tone_gains: tuple
    hunting: Hunting
    edge_ui: float
    stable: bool
    converged: bool
    iterations: int
    history: tuple
    given: bool

    @property
    def total_bounded_ui(self) -> float:
        """The dual-Dirac amplitude the statistical engine adds: the bounded input left and half the hunting's peak to peak."""
        return self.bounded_ui + 0.5 * self.hunting.peak_to_peak_ui


def bb_operating_point(curve, design, pd_gain, f_baud_hz, *, rj_ui=0.0, spectra=(), tones=(), dd_ui=0.0, gain=None, lock_ui=None,
                       n_levels=None, transitions=None, tol=1e-6, max_iter=100, aliases=False) -> BbOperatingPoint:
    """A bang-bang clock recovery's gain, residual jitter and hunting, solved together.

    The gain K is the slope of the detector's S-curve at its lock point (:mod:`~linkelf.core.analysis.bb_detector`; the statistical
    engine's curve is on the loop's own decisions where it has a slicer), read with the jitter at the edges; the
    loop's gains are the design's times K / ``pd_gain``; the jitter at the edges is what that loop leaves
    of the input (each spectrum and the white RJ through |1 - H|^2, each tone through |1 - H|, the dual-Dirac levels untracked), the
    detector's own noise through the loop, and the hunting (see the module notes). So K is a fixed point. A tone is tracked at the
    describing-function gain of its own residual (:func:`bb_describing_gain`), which is solved per tone within each pass, and dithers
    the detector for everything else by its arcsine law.

    **The iteration.** The unknown is the RMS sigma_e of the jitter at the edges, which K is read with. Start with the input
    untracked (H = 0) and no hunting. A pass: read the lock point and K from the curve smoothed by sigma_e (Gaussian), the dual-Dirac
    levels and each tone left at the edges by its arcsine law (a sharp curve dithered by tones alone, no random jitter at the edges,
    reads flat at the lock on the tones' nodes: its gain is then the largest tone's describing gain, :func:`bb_describing_gain`); scale
    the loop; compute the input's residual and the detector's own noise (none while the linearized loop is unstable); find the hunting with the curve smoothed by that random jitter (:func:`bb_hunting`); the new sigma_e is the random
    jitter and the hunting's RMS in quadrature. Stop when K and sigma_e both change by less than ``tol`` (relative) from one pass to
    the next. If 12 passes do not settle (a curve with steps converges slowly, and the hunting switching on and off across the
    loop's stability boundary makes the passes alternate), sigma_e is bisected (Brent's method) on the pass's change, bracketed by
    the passes seen, to ``tol``. If that finds
    no bracket, or ``max_iter`` passes in all run out, the last pass is returned with ``converged=False``, and the caller reports it
    (the statistical engine warns in its provenance). The hunting is the orbit with no drift; under a drift the statistical engine
    runs the loop's orbit under it (:func:`bb_orbit`) at this operating point and takes its terms in place of the
    hunting.

    **The detector's own noise**: about its slope (Bussgang), own = A (p_t / K^2 - inp) / (1 + A), A the loop's
    noise gain per UI; for a vote its output variance at the lock in place of p_t, and on NRZ with an edge
    comparator's offset p_t (1 - mu^2), the alternating means left out, mu^2 averaged over the tones' phases where tones move
    the operating point. A vote's own noise is entered in the same form, A (U P(S != 0) / (G K)^2
    - inp) / (1 + A); the vote's own Bussgang split, whose conditional variance P(S != 0 | m) - E[V | m]^2 falls with m at its own
    rate, gives (1 + c A) in the denominator with c = U (1 - P_2 / G^2), P_2 the coefficient of m^2 in P(S != 0 | m) (c = 3.2 at
    U = 4 and 14.3 at U = 16 on NRZ), which reads 0.5 to 4 % lower for loops of kp 0.02 to 0.1 per update: the form here is that
    much high, on the safe side (its derivation not checked independently here). A known gap: A is
    read through the hold-averaged transfer, which leaves out the held phase's aliases (about 2 % of the noise gain).

    **Two branches**. With tones the fixed point can have two branches, the describing function's jump: one
    where the loop tracks a tone, and one where the tone, left whole at the edges, dithers the detector to a gain that tracks it no
    more. A loop locked before its tones grow is on the first, as a run started at its lock is. So the iteration is started a second
    time, each tone at the loop's gain with no tone (A |1 - H(f)|), and that solution is kept where it leaves the tones less in sum;
    elsewhere the first is returned as it is. On the NRZ reference link a sinusoid of 0.80 UI peak to peak at 1.93 MHz on the
    transmitter jumped from the first start to a residual of 0.33 UI where closed-loop runs leave 0.085 (up to 0.75 UI peak to peak
    the walk's residual was within 1 % of the runs').

    Parameters
    ----------
    curve : BbEdgeCurve or None
        The detector's jitter-free curve (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`). None: both ``gain`` and
        ``lock_ui`` are given.
    design : LoopDesign or ClockRecovery
    pd_gain : float
        The loop's normalization (``ClockRecovery.pd_gain``).
    f_baud_hz : float
    rj_ui : float, default 0
        White random jitter on the clocks (one value per UI), RMS.
    spectra : sequence, default ()
        Timing spectra on the clocks: PhaseNoiseProfile, timing NoiseSource with a spectrum, or ``(f_hz, psd_ui2_per_hz)``.
    tones : sequence of (amplitude_ui, f_hz), default ()
    dd_ui : float, default 0
        Dual-Dirac amplitude on the clocks, untracked.
    gain, lock_ui : float, optional
        A gain and lock point measured (:func:`linkelf.engines.timedomain.s_curve.measure_s_curve`) or computed elsewhere. A given
        gain is used as it is (no fixed point: it was read with the jitter of its measurement), and the detector is taken as the
        Gaussian curve of that gain and lock point (:func:`~linkelf.core.analysis.bb_detector.gaussian_edge_curve`) for the
        hunting. A given lock point alone fixes the lock, and the gain is read there.
    n_levels, transitions : optional
        With no curve, the decisions' levels and the transitions used, which set p_t. Default: the curve's; 2 and ``"symmetric"``
        with none.
    tol : float, default 1e-6
    max_iter : int, default 100
        Passes in all, the bisection's included.
    aliases : bool, default False
        The white input's residual with the held phase's aliases, sigma^2 (1 + A) (:func:`white_residual_ui`'s ``aliases``): the time domain's locked mode takes it; the walk keeps the default.

    Returns
    -------
    BbOperatingPoint

    Raises
    ------
    ValueError
        No curve and no gain and lock point, a ``pd_gain`` or given gain that is not positive, or a curve with no lock point.
    """
    d = _design(design)
    if not pd_gain > 0:
        raise ValueError("pd_gain is positive")
    given = gain is not None
    if given and not (np.isfinite(gain) and gain > 0):
        raise ValueError("a given gain is positive and finite")
    if curve is None and (not given or lock_ui is None):
        raise ValueError("with no curve, give both the gain and the lock point")
    if given:                                         # the detector is the Gaussian curve of the given gain and lock point
        levels = (2, "symmetric") if curve is None else (curve.n_levels, curve.transitions)
        n_levels, transitions = levels[0] if n_levels is None else int(n_levels), levels[1] if transitions is None else transitions
        lock_ui = float(lock_ui) if lock_ui is not None else _lock(curve, float(rj_ui), float(dd_ui))[0]
        if not np.isfinite(lock_ui):
            raise ValueError("the detector's curve has no lock point")
        curve = gaussian_edge_curve(float(gain), lock_ui, n_levels, transitions)
    pt = curve.transition_density
    g_upd = update_gain(d, pt)                       # a vote's gain over the mean's; 1 for the mean
    law = _law(d, pt)                                # a vote's law on the curve, None for the mean
    tables = _tables(spectra, f_baud_hz)
    tones = tuple((abs(float(a)), float(f)) for a, f in tones)
    f_tones = np.array([f for _, f in tones])
    a_tones = np.array([a for a, _ in tones])

    def residual(eff):
        """The input's random variance left by a loop."""
        return white_residual_ui(rj_ui, eff, f_baud_hz, aliases=aliases) ** 2 + sum(spectrum_residual_ui2(f, s, eff, f_baud_hz)
                                                                                     for _, f, s in tables)

    def read(edge, left):
        """The lock point and K with this jitter at the edges."""
        if given:
            return float(lock_ui), float(gain)
        lock, k = _lock(curve, edge, float(dd_ui), left)
        if lock_ui is not None:
            lock = float(lock_ui)
            k = float(-bb_curve_at(curve, [lock], rj_ui=edge, dd_ui=float(dd_ui), tones_ui=left)[1][0])
        if np.isfinite(lock) and not k > 0 and left and not edge:
            # a sharp curve dithered by tones alone (no random jitter: a noiseless link, the first pass): their nodes leave it flat at
            # the lock, and the gain the loop sees is the largest tone's describing gain, a vote's through its law as the tones'
            # own
            k = (bb_describing_gain(curve, max(left), lock, dd_ui=float(dd_ui), law=law) / g_upd if law is not None
                 else bb_describing_gain(curve, max(left), lock, dd_ui=float(dd_ui)))
        if not (np.isfinite(lock) and np.isfinite(k) and k > 0):
            raise ValueError("the detector's curve has no falling zero crossing with this jitter: it has no lock point")
        return lock, k

    def one_pass(edge, left):
        """K read with this jitter at the edges, the loop it gives, and the jitter at the edges that loop leaves."""
        lock, k = read(edge, left)
        eff = d.scaled(k * g_upd / pd_gain)
        stable = loop_is_stable(eff)
        inp = residual(eff)
        # the detector's own noise about its slope: Bussgang splits its output at the
        # edges as z = K e + w, Var(w) = p_t - K^2 sigma_e^2, sigma_e^2 the whole Gaussian spread there, the input's residual and the
        # loop's own noise: own = A Var(w) / K^2 = A (p_t / K^2 - inp - own), so own = A (p_t / K^2 - inp) / (1 + A), A the loop's
        # noise gain per UI; the detector's whole variance p_t would count the edges' jitter again
        a = loop_noise_gain(eff) / d.update_ui if stable else 0.0
        own = max(0.0, a * (_detector_variance(d, _white_density(curve, pt, lock, edge, dd_ui, d, left), k) - inp) / (1.0 + a))
        left_new, tone_gains = _tone_left(curve, d, pd_gain, f_baud_hz, tones, lock, edge, float(dd_ui), k)
        if given:
            hunt = bb_hunting(d, curve, pd_gain, lock_ui=lock)
        else:
            hunt = bb_hunting(d, curve, pd_gain, rj_ui=math.sqrt(inp + own), dd_ui=float(dd_ui), tones_ui=left_new)
        state = (lock, k, eff, stable, inp, own, float(dd_ui) + float(sum(left_new)), left_new, tone_gains, hunt)
        return math.sqrt(inp + own + hunt.std_ui ** 2), left_new, state

    def solve(edge, bounded):
        """The fixed point from a start: ``edge``, the jitter at the edges, and ``bounded``, each tone's residual."""
        history, seen, converged = [], [], given
        budget = 1 if given else int(max_iter)
        passes = min(budget, _ITERATION_PASSES)
        for _ in range(passes):
            new, bounded_new, state = one_pass(edge, bounded)
            history.append(state[1])
            seen.append(edge)
            if len(history) > 1 and abs(history[-1] / history[-2] - 1) < tol and abs(new - edge) <= tol * max(edge, 1e-300):
                converged = True
                edge, bounded = new, bounded_new
                break
            edge, bounded = new, bounded_new
        if not converged and budget > passes:
            # the passes did not settle (the hunting turns on and off across the loop's stability boundary): bisect on the edge jitter
            def g(x):
                out = one_pass(x, bounded)
                history.append(out[2][1])
                return out[0] - x

            lo, hi = min(seen[-8:] + [edge]), max(seen[-8:] + [edge])
            lo, hi = max(lo * 0.5, 1e-9), hi * 2.0
            g_lo, g_hi, tries = g(lo), g(hi), 0
            while g_lo * g_hi > 0 and tries < 6 and len(history) < budget:
                lo, hi = max(lo * 0.25, 1e-9), min(hi * 4.0, 1.0)
                g_lo, g_hi, tries = g(lo), g(hi), tries + 1
            if g_lo * g_hi <= 0:
                left = max(budget - len(history), 2)
                try:
                    edge = float(optimize.brentq(g, lo, hi, xtol=tol * lo, rtol=4 * np.finfo(float).eps + tol, maxiter=left))
                    converged = True
                except RuntimeError:
                    edge = 0.5 * (lo + hi)
            _, bounded, state = one_pass(edge, bounded)
            history.append(state[1])
        lock, k, eff, stable, inp, own, bounded, left, tone_gains, hunt = state
        edge = math.sqrt(inp + own + hunt.std_ui ** 2)
        return BbOperatingPoint(float(k), float(lock), eff.kp, eff.ki, math.sqrt(inp + own), math.sqrt(inp), math.sqrt(own),
                                float(bounded), tuple(left), tuple(tone_gains), hunt, float(edge), bool(stable), bool(converged),
                                len(history), tuple(history), given)

    # the start: the input untracked, no hunting
    edge = math.sqrt(float(rj_ui) ** 2 + sum(spectrum_residual_ui2(f, s, None, f_baud_hz) for _, f, s in tables))
    point = solve(edge, tuple(a_tones))
    if tones and not given:
        # a loop locked before its tones grow is on the branch that tracks them (as a run started at its lock is): started there as
        # well, each tone at the loop's gain with no tone, and that branch kept where it leaves the tones less (from the start above a large slow tone's fixed point jumped to the branch the loop does not track, the describing
        # function's jump, which a locked loop does not take)
        try:
            k0 = read(edge, ())[1]
            eff0 = d.scaled(k0 * g_upd / pd_gain)
            tracked = solve(edge, tuple(a * abs(1 - loop_transfer(eff0, [f], f_baud_hz)[0]) for a, f in tones))
        except ValueError:
            tracked = None
        if tracked is not None and tracked.converged and sum(tracked.tones_ui) < (1 - 1e-6) * sum(point.tones_ui):
            point = tracked
    return point


# ------------------------------------------------------------------ the study

class ClockPathStudy(NamedTuple):
    """What a clock recovery design does with a supplied clock spectrum (:func:`clock_path_study`).

    Attributes
    ----------
    design : LoopDesign
        As given; with a bang-bang detector the loop runs at ``bb.kp``, ``bb.ki``.
    f_hz : numpy.ndarray
    transfer : numpy.ndarray
        H(f), complex.
    error : numpy.ndarray
        1 - H(f).
    bandwidth_hz : float
        The -3 dB frequency of H (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer_bandwidth`).
    peaking_db, peak_hz : float
        :func:`loop_peaking`.
    residual_ui : float
        RMS of the random jitter at the sampling instants: every source through |1 - H|^2, with a bang-bang detector its own noise.
    residual_by_source : dict
        ``{name: RMS}`` of each spectrum, ``"rj"`` for the white RJ, ``"detector"`` for a bang-bang detector's own noise.
    residual_by_band : tuple
        ``((f_lo, f_hi, RMS), ...)`` of the spectra over each band asked.
    bounded_ui : float
        The bounded jitter left, as a dual-Dirac amplitude: tones through |1 - H| and, with a bang-bang detector, half its hunting's
        peak to peak.
    jtol_ui, mask_ui : numpy.ndarray or None
        With a mask: the linear tolerance on ``f_hz`` and the mask's ``amplitude_ui`` there (peak to peak UI; a mask of cases is
        NaN off its cases).
    jtol_margin_db : float or None
        The minimum of 20 log10(jtol / mask) over the frequencies of ``f_hz`` where the mask states a requirement (its
        ``specified``; every frequency for a mask without one): positive passes the mask there. None with no mask, or when the
        mask states no requirement on ``f_hz`` (``notes`` says why).
    worst_hz : float or None
        Where that minimum is: a frequency the mask states a requirement at.
    jtol_gain : float or None
        With a bang-bang detector and a mask: the gain its tolerance is read with. At the tolerance the residual at the edges is the
        margin, so the loop runs at the describing-function gain at half the margin (:func:`bb_describing_gain`), and the tolerance
        is margin / |1 - H| of that loop: a bang-bang loop's tolerance is set by that large-signal gain, not by its small-signal
        bandwidth.
    bb : BbOperatingPoint or None
    notes : tuple of str
        What the tolerance against a mask leaves out: no margin, because the mask states no requirement on ``f_hz``; or the
        cases of a mask of cases that ``f_hz`` does not hold, which are not judged. () otherwise.
    """

    design: LoopDesign
    f_hz: np.ndarray
    transfer: np.ndarray
    error: np.ndarray
    bandwidth_hz: float
    peaking_db: float
    peak_hz: float
    residual_ui: float
    residual_by_source: dict
    residual_by_band: tuple
    bounded_ui: float
    jtol_ui: np.ndarray | None
    mask_ui: np.ndarray | None
    jtol_margin_db: float | None
    worst_hz: float | None
    jtol_gain: float | None
    bb: BbOperatingPoint | None
    notes: tuple = ()


def _linear_tolerance(transfer, margin) -> np.ndarray:
    """margin / |1 - H|: :func:`~linkelf.core.analysis.jtol.jtol_linear`'s form, written here so that a walk, which imports this
    module, does not import the time-domain tolerance procedures (the replay cache keys on what a run imports)."""
    return float(margin) / np.abs(1 - np.asarray(transfer))


def _judged(mask, f) -> np.ndarray:
    """Where a mask states a requirement on the grid ``f``: its ``specified(f)``, or every frequency for a mask without one."""
    if not hasattr(mask, "specified"):
        return np.ones(f.shape, dtype=bool)
    return np.broadcast_to(np.asarray(mask.specified(f), dtype=bool), f.shape)


def _grid(f) -> str:
    return f"f_hz ({f.size} points, {f.min():.6g} Hz to {f.max():.6g} Hz)" if f.size else "f_hz (no points)"


def _nothing_judged(mask, f) -> str:
    """Why a study against ``mask`` on the grid ``f`` has no margin: the mask states no requirement at any of its frequencies."""
    cases = getattr(mask, "sweep_hz", None)
    if cases is None:
        return f"no jitter-tolerance margin: the mask states no requirement on {_grid(f)}"
    hz = ", ".join(f"{float(c):.6g}" for c in cases)
    return (f"no jitter-tolerance margin: the mask states its requirement at its cases only (mask.sweep_hz: {hz} Hz), and none of "
            f"them is on {_grid(f)}; give f_hz that holds them, or no f_hz to have them added to the default grid")


def _cases_left_out(mask, f) -> list:
    """The cases of a mask of cases (one with ``sweep_hz``) that the grid ``f`` does not hold, as a note; [] when it holds every one."""
    cases = getattr(mask, "sweep_hz", None)
    if cases is None:
        return []
    want = np.asarray(cases, dtype=float)
    on = np.isin(want, f)
    if on.all():
        return []
    labels = getattr(mask, "labels", None)
    left = [(f"case {labels[k]} " if labels is not None and len(labels) == want.size else "") + f"at {want[k]:.6g} Hz"
            for k in np.flatnonzero(~on)]
    return [f"the jitter-tolerance margin is judged at {int(on.sum())} of the mask's {want.size} cases; not on f_hz, so not judged: "
            f"{', '.join(left)}"]


def _as_sources(x) -> tuple:
    """One spectrum or a sequence of them, as a tuple."""
    if x is None:
        return ()
    if isinstance(x, PhaseNoiseProfile) or hasattr(x, "spectrum"):
        return (x,)
    if isinstance(x, tuple) and len(x) == 2 and np.ndim(x[0]) == 1 and np.ndim(x[1]) == 1 and np.size(x[0]) and \
            np.issubdtype(np.asarray(x[0]).dtype, np.number):
        return (x,)
    return tuple(x)


def clock_path_study(design, f_baud_hz, *, tx=None, rx=None, rj_ui=0.0, tones=(), f_hz=None, bands=(), mask=None, margin_ui=None,
                     q=None, detector=None, pd_gain=1.0, gain=None, lock_ui=None, n_levels=2, transitions="symmetric") -> ClockPathStudy:
    """A supplied clock spectrum against a clock recovery design: transfer, peaking, residual jitter, linear tolerance.

    Parameters
    ----------
    design : LoopDesign or ClockRecovery
        ``kp`` and ``ki`` are the gains on the phase error for an ideal detector; with a bang-bang ``detector`` they are scaled by
        its gain over ``pd_gain``, as the loop scales them.
    f_baud_hz : float
    tx, rx : PhaseNoiseProfile, timing NoiseSource, (f_hz, psd) or a sequence of them, optional
        The clock spectra at the transmitter and at the sampler (each its own clock: independent). Both are tracked by the loop
        alike; they are kept apart so that each is reported.
    rj_ui : float, default 0
        A white RJ besides, RMS.
    tones : sequence of (amplitude_ui, f_hz), default ()
        Spurs as tones (a profile's :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.spur_jitter`).
    f_hz : array_like, optional
        Where H and the tolerance are given. Default: 400 points log-spaced from f_baud / (2 update_ui) / 1e6 to f_baud / (2
        update_ui), and with a mask of cases (one with ``sweep_hz``) its cases as well, so that each is judged.
    bands : sequence of (f_lo, f_hi), default ()
        Bands for ``residual_by_band``.
    mask : object with ``amplitude_ui(f)``, optional
        A jitter-tolerance mask, peak to peak UI (:class:`linkelf.profiles.jtol.JtolMask`, :class:`linkelf.profiles.jtol.JtolCases`;
        core reads it by its methods only). One with ``specified(f)`` is judged only where that holds, as
        :func:`~linkelf.core.analysis.jtol.jtol_sweep` judges it: from its first corner up for a mask that states nothing below
        it, at its cases only for a mask of cases (IEEE Std 802.3ck-2022 Table 162-17, IEEE P802.3dj D3.3 Table 179-16), a
        frequency being a case's when it equals that case's frequency. When ``f_hz`` holds some of a mask's cases the margin is
        theirs and ``notes`` names the others; when the mask states no requirement on ``f_hz`` (a grid that holds none of the
        cases) there is no margin: ``jtol_margin_db`` and ``worst_hz`` are None and ``notes`` says why. A mask with no
        ``specified`` is judged at every frequency.
    margin_ui : float, optional
        The residual sinusoidal jitter, peak to peak UI, the receiver tolerates at its sampling instants with no clock jitter: the
        horizontal eye opening it has for the clock (a walk's eye, or a time-domain tolerance point far above the loop). Needed with
        a mask.
    q : float, optional
        With it, the margin is first reduced by the clock's own residual: 2 q times the random jitter and twice the bounded amplitude
        (the dual-Dirac budget), so that the tolerance shows what the loop leaves of the supplied spectrum. Default: the margin as
        given.
    detector : BbEdgeCurve, optional
        A bang-bang detector's jitter-free curve (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`); the study then solves its
        operating point (:func:`bb_operating_point`). None: an ideal detector, the design's gains as they are.
    pd_gain : float, default 1
    gain, lock_ui : float, optional
        A bang-bang detector's measured gain and lock point (``detector`` may then be None).
    n_levels, transitions : default 2, "symmetric"
        With a given gain and no ``detector``: the decisions' levels and the transitions used.

    Returns
    -------
    ClockPathStudy

    Raises
    ------
    ValueError
        A mask without a margin, or a margin the clock's residual uses up.

    Examples
    --------
    White phase noise on the sampler's clock through a first-order loop: the loop leaves almost all of it.

    >>> from linkelf.core.noise.phase_noise import PhaseNoiseProfile
    >>> p = PhaseNoiseProfile.from_points([(1e3, -140.0), (1e9, -140.0)], 5e9)
    >>> s = clock_path_study(loop_design(4e6, 10e9, 16), 10e9, rx=p)
    >>> round(s.bandwidth_hz / 1e6, 2), s.peaking_db, round(s.residual_ui / p.rms(0.0, 5e9, "UI", 10e9), 3)
    (4.08, 0.0, 1.001)
    """
    d = _design(design)
    srcs_tx, srcs_rx = _as_sources(tx), _as_sources(rx)
    tables = [("tx " + n, f, s) for n, f, s in _tables(srcs_tx, f_baud_hz)] + [("rx " + n, f, s) for n, f, s in _tables(srcs_rx, f_baud_hz)]
    bb = None
    loop = d
    bb_curve = detector
    if detector is not None or gain is not None:
        levels = (n_levels, transitions) if detector is None else (detector.n_levels, detector.transitions)
        bb = bb_operating_point(detector, d, pd_gain, f_baud_hz, rj_ui=rj_ui, spectra=[(f, s) for _, f, s in tables], tones=tones,
                                gain=gain, lock_ui=lock_ui, n_levels=levels[0], transitions=levels[1])
        loop = d._replace(kp=bb.kp, ki=bb.ki)
        if gain is not None:
            bb_curve = gaussian_edge_curve(bb.gain, bb.lock_ui, *levels)
    f_top = f_baud_hz / (2 * d.update_ui)
    f = np.geomspace(f_top * 1e-6, f_top, 400) if f_hz is None else np.asarray(f_hz, dtype=float)
    cases = None if mask is None else getattr(mask, "sweep_hz", None)
    if f_hz is None and cases is not None:             # a mask of cases: its cases join the default grid, so each is judged
        f = np.union1d(f, np.asarray(cases, dtype=float))
    h = loop_transfer(loop, f, f_baud_hz)
    try:
        bw = jitter_transfer_bandwidth(f_baud_hz, loop.kp, loop.ki, loop.update_ui, loop.latency_ui, loop.decision_delay_ui)
    except ValueError:                                 # no crossing below f_baud / (2 update_ui): wider than the loop resolves
        bw = float("nan")
    peak_db, peak_hz = loop_peaking(loop, f_baud_hz)
    by_source = {name: math.sqrt(spectrum_residual_ui2(fs, s, loop, f_baud_hz)) for name, fs, s in tables}
    if rj_ui:
        by_source["rj"] = white_residual_ui(rj_ui, loop, f_baud_hz)
    if bb is not None:
        by_source["detector"] = bb.self_ui
    residual = math.sqrt(sum(v * v for v in by_source.values()))
    by_band = tuple((float(lo), float(hi), math.sqrt(sum(spectrum_residual_ui2(fs, s, loop, f_baud_hz, lo, hi) for _, fs, s in tables)))
                    for lo, hi in bands)
    left = float(sum(abs(a) * abs(1 - loop_transfer(loop, [fr], f_baud_hz)[0]) for a, fr in tones))
    bounded = bb.total_bounded_ui if bb is not None else left
    jtol_gain = None
    jt = mk = margin_db = worst = None
    notes = []
    if mask is not None:
        if margin_ui is None:
            raise ValueError("a tolerance against a mask needs margin_ui, the residual jitter the receiver tolerates")
        m = float(margin_ui) - (0.0 if q is None else 2 * float(q) * residual + 2 * bounded)
        if not m > 0:
            raise ValueError(f"the clock's residual ({residual:.4g} UI RMS, {bounded:.4g} UI bounded) uses up the margin of "
                             f"{margin_ui:.4g} UI")
        if bb is None:
            jt = _linear_tolerance(h, m)
        else:                               # at the tolerance the residual at the edges is the margin: the gain is N(margin / 2)
            law = _law(d, bb_curve.transition_density)   # a vote's describing gain is its law's
            if law is None:
                jtol_gain = bb_describing_gain(bb_curve, m / 2, bb.lock_ui, rj_ui=bb.random_ui, dd_ui=float(bb.bounded_ui))
                jt = _linear_tolerance(loop_transfer(d.scaled(jtol_gain / pd_gain), f, f_baud_hz), m)
            else:                                        # the update's gain over the mean's, g, read out of the gain reported
                g = update_gain(d, bb_curve.transition_density)
                jtol_gain = bb_describing_gain(bb_curve, m / 2, bb.lock_ui, rj_ui=bb.random_ui, dd_ui=float(bb.bounded_ui), law=law) / g
                jt = _linear_tolerance(loop_transfer(d.scaled(jtol_gain * g / pd_gain), f, f_baud_hz), m)
        mk = np.asarray(mask.amplitude_ui(f), dtype=float)
        judged = _judged(mask, f)
        ratio = np.where(judged, 20 * np.log10(jt / mk), np.nan)
        if np.all(np.isnan(ratio)):                    # the mask states nothing on this grid: no margin, and the notes say why
            notes.append(_nothing_judged(mask, f))
        else:
            i = int(np.nanargmin(ratio))               # NaN-safe: a frequency the mask states nothing at is not the worst
            margin_db, worst = float(ratio[i]), float(f[i])
            notes.extend(_cases_left_out(mask, f))
    return ClockPathStudy(d, f, h, 1 - h, float(bw), peak_db, peak_hz, residual, by_source, by_band, float(bounded), jt, mk, margin_db,
                          worst, jtol_gain, bb, tuple(notes))


class ClockPathTable(NamedTuple):
    """A sweep's table (:func:`clock_path_sweep`): one entry per design in each column, and the studies themselves."""

    name: tuple
    bandwidth_hz: np.ndarray
    peaking_db: np.ndarray
    residual_ui: np.ndarray
    bounded_ui: np.ndarray
    hunting_pp_ui: np.ndarray
    gain: np.ndarray
    jtol_margin_db: np.ndarray
    studies: tuple


def clock_path_sweep(designs, f_baud_hz, **study) -> ClockPathTable:
    """:func:`clock_path_study` for each design, as a table.

    Parameters
    ----------
    designs : sequence of LoopDesign or ClockRecovery
    f_baud_hz : float
    **study
        As :func:`clock_path_study`.

    Returns
    -------
    ClockPathTable
        ``gain`` and ``hunting_pp_ui`` are a bang-bang detector's (NaN and 0 with an ideal one), ``jtol_margin_db`` NaN with no mask
        and where a study has no margin (a mask of cases none of whose cases is on its grid: that study's ``notes`` says so).

    Examples
    --------
    >>> from linkelf.core.noise.phase_noise import PhaseNoiseProfile
    >>> p = PhaseNoiseProfile.from_points([(1e4, -80.0), (1e6, -120.0), (1e8, -140.0)], 5e9)
    >>> t = clock_path_sweep([loop_design(b, 10e9, 16) for b in (1e6, 4e6)], 10e9, rx=p)
    >>> bool(t.residual_ui[1] < t.residual_ui[0])                    # the wider loop tracks more of a 1/f^2 profile
    True
    """
    studies = tuple(clock_path_study(d, f_baud_hz, **study) for d in designs)
    col = lambda f: np.array([f(s) for s in studies], dtype=float)  # noqa: E731
    return ClockPathTable(tuple(s.design.name for s in studies), col(lambda s: s.bandwidth_hz), col(lambda s: s.peaking_db),
                          col(lambda s: s.residual_ui), col(lambda s: s.bounded_ui),
                          col(lambda s: s.bb.hunting.peak_to_peak_ui if s.bb is not None else 0.0),
                          col(lambda s: s.bb.gain if s.bb is not None else np.nan),
                          col(lambda s: s.jtol_margin_db if s.jtol_margin_db is not None else np.nan), studies)


# ------------------------------------------------------------------ the phase interpolator

#: the drift per update over the loop's correction at half a step, |ppm| 1e-6 U / (|kp| Delta / 2), from which the offset carries the
#: code through the codes and the rounding is a sawtooth of variance Delta^2 / 12 (measured: see the module notes)
PI_CARRIED = 2.0


class InterpolatorJitter(NamedTuple):
    """What a clock recovery's phase interpolator adds at the sampling instants (:func:`interpolator_jitter`).

    Attributes
    ----------
    rotation_hz : float
        f_rot (:func:`~linkelf.core.signal.ams.phase_interpolator.rotation_hz`); 0 with no offset, no turn or no table.
    ppm : float
        The drift the loop's phase follows, ppm (its sign the direction the code turns).
    orders : numpy.ndarray
        The table's harmonics k that are tones.
    f_hz : numpy.ndarray
        k f_rot.
    amplitudes_ui : numpy.ndarray
        a_k, at the interpolator.
    residual_ui : numpy.ndarray
        a_k |1 - H(k f_rot)|: each tone at the sampling instants, to first order.
    left_ui : numpy.ndarray
        The same harmonics of the waveform the loop leaves with the table inside it (``waveform_ui``).
    peak_ui : float
        That waveform's peak over a turn: the dual-Dirac amplitude the statistical engine adds.
    linear_peak_ui : float
        The peak of the first-order tones' sum over a turn (their phases locked to one another): at most the sum of ``residual_ui``,
        and that sum for one tone.
    quantization_ui2 : float
        The variance the rounding adds at the sampling instants (:func:`interpolator_quantization`); 0 for a bang-bang loop.
    regime : str
        How the code moves: ``"rotating"`` (the offset carries it through the codes), ``"slow"`` (the loop dithers it about a lock
        that moves), ``"static"`` (no offset: between the two codes about the lock), ``"hunting"`` (a bang-bang loop, whose hunting
        holds the rounding).
    lock : tuple
        With no offset, ``(code, x, step_ui)`` at the walk's own lock
        (:meth:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator.lock_codes`), for the record: the dither there would be
        x (1 - x) step^2; () otherwise.
    waveform_ui : numpy.ndarray
        The sampling error the table leaves over one rotation period, on ``len(waveform_ui)`` points from code 0 (empty with no
        tones).
    converged : bool
        Whether the balance settled to its tolerance (True with no tones).
    iterations : int
    """

    rotation_hz: float
    ppm: float
    orders: np.ndarray
    f_hz: np.ndarray
    amplitudes_ui: np.ndarray
    residual_ui: np.ndarray
    left_ui: np.ndarray
    peak_ui: float
    linear_peak_ui: float
    quantization_ui2: float
    regime: str
    lock: tuple
    waveform_ui: np.ndarray
    converged: bool
    iterations: int

    @property
    def quantization_ui(self) -> float:
        """The rounding's RMS at the sampling instants."""
        return math.sqrt(self.quantization_ui2)


def _log_code_width(a, d) -> np.ndarray:
    """log |(1 - exp(-a d)) / a|, the mass of a code of width ``d`` under exp(-a u) from its lower edge, for a != 0, without overflow."""
    z = np.abs(a) * d
    big = z > 30.0
    out = np.empty(a.shape)
    out[~big] = np.log(np.abs(np.expm1(-a[~big] * d)))
    pos = a > 0
    out[big & pos] = np.log1p(-np.exp(-z[big & pos]))                       # 1 - exp(-z)
    out[big & ~pos] = z[big & ~pos] + np.log1p(-np.exp(-z[big & ~pos]))    # exp(z) - 1
    return out - np.log(np.abs(a))


def held_rounding_ui2(step_ui, spread_ui, *, points=64) -> float:
    """The variance an interpolator's rounding adds to a loop's phase that its own noise spreads over the codes while the loop holds
    the rounded phase's mean at its lock.

    **The rounded loop's own law.** Within a code the applied phase does not move, so the detector's mean pull on the loop's phase is
    that code's error, the same over the whole code: the loop's phase u (its error before the rounding) runs in a staircase force
    y(u) = Delta round((u + c) / Delta) - c, the applied phase's error, c the lock's place above the code below it. With the loop's own
    noise driving it, its stationary law is that of a diffusion in the potential V(u) = int_0^u y, p(u) proportional to
    exp(-V(u) / sigma^2), sigma (``spread_ui``) the loop's own spread with no rounding (where y(u) = u, the same form gives the Gaussian
    of variance sigma^2). The potential is linear over each code, so the mass of code k, of error y_k = k Delta - c, is in closed form,
    exp(-V(b_k) / sigma^2) (1 - exp(-y_k Delta / sigma^2)) / y_k from its lower edge b_k; the rounded error's mean is 0 (the loop's
    integral path need not act), and its variance less sigma^2 is what the rounding adds. The lock falls anywhere between two codes, a
    link not fixing where, so it is averaged over the place, uniform over a step (the convention).

    Its known answers: with no spread the two codes about the lock alone, x (1 - x) Delta^2 at the place x = c / Delta (the two-state
    chain: the masses 1 - x and x make the rounded mean 0), Delta^2 / 6 at its mean; with a spread of many steps the rounding of a phase
    spread over many codes, Delta^2 / 12 (within 0.8 % from sigma = 2 Delta, 0.2 % from 4 Delta); and a first-order loop with Gaussian
    steps, run as its own recursion, within 1 % between. Between the limits it falls more slowly
    than rounding a Gaussian phase does (Sheppard's correction, within 0.3 % of Delta^2 / 12 from sigma = Delta / 2 on, the form until
    this step): a loop whose phase is rounded drifts within a code with no pull back to the lock, so it spreads further. At its own
    place of the lock it is within 5 % of closed-loop runs on the NRZ reference link's two channels (0.30 and 0.42 of a step), where
    the Gaussian form read 8 and 31 % low.

    Parameters
    ----------
    step_ui : float
        Delta, the interpolator's step (its steps' RMS for a table), positive.
    spread_ui : float
        sigma, the loop's own phase spread before the rounding, at least 0.
    points : int, default 64
        Places of the lock between two codes the mean is taken over (midpoints of equal intervals).

    Returns
    -------
    float
        UI^2.

    Raises
    ------
    ValueError
        A step that is not positive, or a spread that is negative.

    Examples
    --------
    >>> d = 1 / 64
    >>> round(held_rounding_ui2(d, 0.0) / (d * d / 6), 3), round(held_rounding_ui2(d, 0.3 * d) / (d * d), 4)
    (1.0, 0.1148)
    >>> round(held_rounding_ui2(d, 4 * d) / (d * d / 12), 3)
    1.002
    """
    d, s = float(step_ui), float(spread_ui)
    if not d > 0 or s < 0:
        raise ValueError("a positive step and a spread of at least 0")
    x = (np.arange(int(points)) + 0.5) / int(points)
    if s == 0 or s < 1e-6 * d:
        return float(np.mean(x * (1 - x))) * d * d
    reach = int(np.ceil(10 * s / d)) + 3
    k = np.arange(-reach, reach + 2)                       # codes about the lock; code 1 the first above it
    one = int(reach + 1)                                   # the index of code 1
    s2 = s * s
    out = []
    for xi in x:
        y = (k - xi) * d                                   # each code's applied error, never 0 at a midpoint place
        rise = y * d                                       # V rises by y_k Delta across code k
        v = np.zeros(k.size)                               # V at each code's lower edge; 0 where the error turns positive
        v[one:] = np.r_[0.0, np.cumsum(rise[one:-1])]
        v[:one] = -np.cumsum(rise[:one][::-1])[::-1]
        log_mass = -v / s2 + _log_code_width(y / s2, d)
        mass = np.exp(log_mass - log_mass.max())
        mass /= mass.sum()
        mean = float(np.dot(mass, y))
        out.append(float(np.dot(mass, (y - mean) ** 2)))
    return float(max(np.mean(out) - s2, 0.0))


def interpolator_quantization(interpolator, design, ppm, *, lock_ui=0.0, detector="mm") -> tuple:
    """The variance a phase interpolator's rounding adds at the sampling instants: ``(variance_ui2, regime, lock)``.

    See the module notes: Delta^2 / 12 when the offset carries the code (|ppm| 1e-6 U at least :data:`PI_CARRIED` times |kp| Delta / 2);
    otherwise the dither between the two codes about the lock, x (1 - x) Delta_c^2, taken at its mean over where the lock falls and over
    the codes of a turn, the mean of Delta_c^2 / 6 (``"slow"`` with an offset, ``"static"`` with none, the codes and x at ``lock_ui``
    then reported); 0 for a bang-bang loop, whose hunting holds it.

    Parameters
    ----------
    interpolator : PhaseInterpolator
        With a table, or ideal (``PhaseInterpolator(steps_per_ui=...)``: a clock recovery's ``pi_steps_per_ui`` alone), whose one
        step gives Delta^2 / 12 or Delta^2 / 6.
    design : LoopDesign or ClockRecovery
    ppm : float
        The drift the loop's phase follows, ppm.
    lock_ui : float, default 0
        The lock on the loop's phase axis (with no offset, which codes it sits between).
    detector : {"mm", "bb"}, default "mm"

    Returns
    -------
    tuple

    Raises
    ------
    ValueError
        An unknown detector.

    Examples
    --------
    >>> from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator
    >>> pi, d = PhaseInterpolator(steps_per_ui=32), LoopDesign(0.0122, 1e-5, 16, 1)
    >>> v, regime, _ = interpolator_quantization(pi, d, 200.0)                  # 200 ppm carries the code
    >>> round(v * 12 * 32 ** 2, 12), regime
    (1.0, 'rotating')
    >>> v, regime, lock = interpolator_quantization(pi, d, 0.0, lock_ui=-0.085)   # held between codes -3 and -2
    >>> round(v * 6 * 32 ** 2, 12), regime, lock[:2]
    (1.0, 'static', (-3, 0.28))
    """
    if detector not in ("mm", "bb"):
        raise ValueError(f"detector must be 'mm' or 'bb', not {detector!r}")
    if detector == "bb":
        return 0.0, "hunting", ()
    d = _design(design)
    s = float(interpolator.step_ui)
    nu = float(ppm)
    steps = s * (1 + interpolator.dnl_lsb) if interpolator.table_ui else np.array([s])
    dither = float(np.mean(steps ** 2)) / 6                       # x (1 - x) Delta_c^2 over x in [0, 1) and the codes of a turn
    if not nu:
        return dither, "static", interpolator.lock_codes(lock_ui)
    drift = abs(nu) * 1e-6 * d.update_ui
    correction = abs(d.kp) * s / 2
    if correction == 0 or drift >= PI_CARRIED * correction:
        return s * s / 12, "rotating", ()
    return dither, "slow", ()


def _waveform(coefficients, orders, n_codes, u):
    """sum_k Re(C_k exp(j 2 pi k u / N)) at code positions u."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    return np.real(np.exp(2j * np.pi * np.outer(u, orders) / n_codes) @ coefficients)


def _turn_peak(coefficients, orders, n_codes) -> float:
    """The largest size over a turn of sum_k Re(C_k exp(j 2 pi k u / N)): on a fine grid, then refined about the grid's peak."""
    if not len(orders):
        return 0.0
    m = int(max(64 * n_codes, 4096))
    y = np.zeros(m // 2 + 1, dtype=complex)
    y[np.asarray(orders, dtype=np.int64)] = coefficients * m / 2
    r = np.fft.irfft(y, m)
    i = int(np.argmax(np.abs(r)))
    du = n_codes / m
    u0 = i * du
    res = optimize.minimize_scalar(lambda u: -abs(float(_waveform(coefficients, orders, n_codes, u)[0])), bounds=(u0 - du, u0 + du),
                                   method="bounded", options={"xatol": 1e-9 * du})
    return float(max(abs(r[i]), -res.fun))


def _fine_table(interpolator, points):
    """The table band-limited onto ``points`` positions over a turn (its harmonics up to N / 2 kept, the one at N / 2 split)."""
    n = interpolator.codes_per_turn
    x = np.fft.rfft(interpolator.table)
    y = np.zeros(points // 2 + 1, dtype=complex)
    y[: x.size] = x * (points / n)
    if n % 2 == 0:
        y[n // 2] = x[n // 2] * (points / n) / 2
    return np.fft.irfft(y, points)


def _balance(interpolator, transfer, sign, points, tol, max_iter):
    """The loop's periodic state over one turn of the code with its table inside: ``(eps, iterations, converged)``.

    With theta(tau) = sign tau T (T the turn in UI, tau the fraction of a rotation period) the loop's phase is theta + delta, the
    applied phase theta + delta + e(theta + delta), and the loop follows the data less the table's error: delta = -H * e(theta +
    delta), solved by a damped fixed-point iteration on the harmonics of the rotation; eps = -delta - e(theta + delta) is the
    sampling error. As the table's slope (its DNL) goes to 0 this is -(1 - H) * e(theta), the first-order tones.
    """
    turn = float(interpolator.ui_per_turn)
    fine = int(max(16 * interpolator.codes_per_turn, 4096))
    e_fine = _fine_table(interpolator, fine)
    grid = np.r_[e_fine, e_fine[:1]]
    at = np.arange(fine + 1)

    def e(x):
        return np.interp(np.mod(x, turn) * (fine / turn), at, grid)

    m = int(points)
    theta = sign * np.arange(m) / m * turn
    h = transfer(np.arange(m // 2 + 1))
    delta = -np.fft.irfft(h * np.fft.rfft(e(theta)), m)
    converged, it = False, 0
    for it in range(1, int(max_iter) + 1):
        new = -np.fft.irfft(h * np.fft.rfft(e(theta + delta)), m)
        step = float(np.max(np.abs(new - delta)))
        delta = 0.5 * (delta + new)
        if step <= tol:
            converged = True
            break
    return -delta - e(theta + delta), it, converged


def _peak(wave, oversample=8) -> float:
    """The largest size of a periodic waveform, read on its band-limited interpolation ``oversample`` times finer."""
    m = wave.size
    y = np.fft.rfft(wave - np.mean(wave))
    z = np.zeros(oversample * m // 2 + 1, dtype=complex)
    z[: y.size] = y * oversample
    return float(np.max(np.abs(np.fft.irfft(z, oversample * m))))


def interpolator_jitter(interpolator, design, f_baud_hz, ppm, *, lock_ui=0.0, detector="mm", tone_gains=None, gain=None,
                        pd_gain=1.0, points=4096, tol=1e-12, max_iter=400) -> InterpolatorJitter:
    """What a phase interpolator's code-to-phase table adds at a clock recovery's sampling instants (see the module notes).

    Under a frequency offset the table's harmonics are tones at k f_rot
    (:meth:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator.rotation_tones`), each left as a_k |1 - H(k f_rot)| to first
    order (``residual_ui``). The table sits inside the loop: the loop's own phase, which follows the data less the table's error, is
    what indexes the table, so its slope (the DNL) bends the tones and mixes them; the loop's periodic state over a turn with the
    table inside (a harmonic balance) gives the waveform left at the sampling instants (``waveform_ui``), its harmonics
    (``left_ui``) and its peak, the bounded term (``peak_ui``; ``linear_peak_ui`` is the first-order sum's). The rounding adds
    :func:`interpolator_quantization`'s variance. The balance takes the loop linear about its lock: for a bang-bang loop under a drift
    the statistical engine takes the loop's orbit under the drift instead (:func:`bb_orbit`), which is this balance
    within 0.1 % on a loop that does not lag the drift and holds the lag, the hunting and the rounding where it does.

    Parameters
    ----------
    interpolator : PhaseInterpolator
    design : LoopDesign or ClockRecovery
        The loop: H is :func:`loop_transfer`'s at the design's gains, or at ``gain / pd_gain`` times them.
    f_baud_hz : float
    ppm : float
        The drift the loop's phase follows, ppm: the data's clock against the sampling clock
        (:func:`~linkelf.engines.statistical.walk.clock_rotation`); its sign is the direction the code turns.
    lock_ui : float, default 0
        The lock on the loop's phase axis, with no offset.
    detector : {"mm", "bb"}, default "mm"
    tone_gains : mapping of int to float, optional
        A bang-bang loop: ``{order k: gain}``, the gain a tone of the table is tracked at (its describing-function gain,
        :func:`bb_operating_point`'s ``tone_gains``): that tone's H is the loop's at ``gain / pd_gain`` times the design's gains.
    gain : float, optional
        A bang-bang loop: the detector's gain at its operating point, for every other harmonic of the waveform. Default: the
        design's gains as they are.
    pd_gain : float, default 1
        With ``tone_gains`` or ``gain``: the loop's normalization.
    points : int, default 4096
        Points over a turn of the waveform.
    tol : float, default 1e-12
        UI: the balance stops when an iteration moves the loop's phase by less.
    max_iter : int, default 400

    Returns
    -------
    InterpolatorJitter

    Raises
    ------
    ValueError
        A tone gain for an order that is not one of the table's tones, or an unknown detector.

    Examples
    --------
    A 4th harmonic of 0.04 UI under 100 ppm at 53.125 GBd and 4 UI per turn, a tone at 5.31 MHz, through a 4 MHz loop: to first
    order it is left as 0.04 |1 - H|; with the table inside the loop its peak is 7 % above that.

    >>> from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator
    >>> pi = PhaseInterpolator.harmonic(32, ui_per_turn=4, orders=[4], amplitudes_ui=[0.04])
    >>> d = loop_design(4e6, 53.125e9, 16, damping=1.0, latency_ui=8)
    >>> j = interpolator_jitter(pi, d, 53.125e9, 100.0)
    >>> left = 0.04 * abs(1 - loop_transfer(d, j.f_hz, 53.125e9)[0])
    >>> round(float(j.f_hz[0]) / 1e6, 4), bool(abs(j.residual_ui[0] - left) < 1e-15), bool(abs(j.linear_peak_ui - left) < 1e-12)
    (5.3125, True, True)
    >>> j.converged, round(float(j.peak_ui / left), 2), j.regime
    (True, 1.07, 'rotating')
    """
    d = _design(design)
    nu = float(ppm)
    tones = interpolator.rotation_tones(nu, f_baud_hz).tones
    q, regime, lock = interpolator_quantization(interpolator, d, nu, lock_ui=lock_ui, detector=detector)
    if not tones:
        empty = np.zeros(0)
        return InterpolatorJitter(0.0, nu, np.zeros(0, np.int64), empty, empty, empty, empty, 0.0, 0.0, q, regime, lock, empty, True, 0)
    f_rot = rotation_hz(nu, f_baud_hz, interpolator.ui_per_turn)
    h = interpolator.harmonics()
    keep = h.amplitudes_ui > 1e-12 * float(h.amplitudes_ui.max())        # the tones rotation_tones lists, in its order
    k, a, th = h.orders[keep], h.amplitudes_ui[keep], h.phases_rad[keep]
    f = k * f_rot
    base = d if gain is None else d.scaled(float(gain) / float(pd_gain))
    own = {}
    if tone_gains:
        unknown = sorted(set(int(o) for o in tone_gains) - set(int(o) for o in k))
        if unknown:
            raise ValueError(f"tone gains for orders {unknown}, which are not the table's tones {k.tolist()}")
        own = {int(o): d.scaled(float(gi) / float(pd_gain)) for o, gi in tone_gains.items()}
    top = f_baud_hz / (2 * d.update_ui)                                    # beyond the update rate's half the loop does not follow

    def transfer(harmonics):
        """H at the rotation's harmonics (0 above the loop's update band; each tone's own loop where it has one)."""
        n = np.asarray(harmonics)
        fr = n * f_rot
        out = np.zeros(n.size, dtype=complex)
        ok = (fr > 0) & (fr < top)
        out[ok] = loop_transfer(base, fr[ok], f_baud_hz)
        out[fr == 0] = 1.0
        for ki, loop in own.items():
            if ki < n.size and fr[ki] < top:
                out[ki] = loop_transfer(loop, [fr[ki]], f_baud_hz)[0]
        return out

    err = 1 - transfer(np.arange(int(k.max()) + 1))[k]
    turned = np.conj(err) if nu < 0 else err      # the code turns down: harmonic k is at -k f_rot, where 1 - H is conjugate
    linear = _turn_peak(a * np.exp(1j * (th - np.pi / 2)) * turned, k, interpolator.codes_per_turn)
    m = int(max(int(points), 8 * int(k.max())))
    eps, it, ok = _balance(interpolator, transfer, 1.0 if nu > 0 else -1.0, m, float(tol), int(max_iter))
    left = 2 * np.abs(np.fft.rfft(eps)[k]) / m
    return InterpolatorJitter(float(f_rot), nu, k, f, a, a * np.abs(err), left, _peak(eps), linear, q, regime, lock, eps, bool(ok), int(it))
