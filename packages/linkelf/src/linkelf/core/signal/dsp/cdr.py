"""Clock and data recovery (CDR) for the time-domain engine: phase detectors, the loop, its linear model.

A CDR is a loop of its own (LinkElf's loop rule): it
reads the receiver's decisions, and sends a sampling phase back to the sampler with chunk-delayed
feedback, not sample by sample:

1. **Phase detectors**, stateless and vectorized: :func:`mm_phase_detector` (Mueller-Mueller, baud
   rate, on the slicer input and its decisions; locks where IEEE 802.3 Eq. (93A-25) puts t_s when the
   slicer input is after the DFE) and :func:`bb_phase_detector` (bang-bang, Alexander: an edge sample
   between two decisions, from a second sampling phase of the sampler).
2. **The loop** (:func:`cdr_new`, :func:`cdr_timing`, :func:`cdr_loop`, :func:`cdr_chunk`): every
   ``update_ui`` UI, at absolute symbol indices n U, the mean phase-detector output of the interval
   just ended, normalized by the detector's gain to a phase error e in UI, updates a first- or
   second-order loop filter and the phase accumulator,

       psi_n = psi_(n-1) + k_i e_n,      phi_n = phi_(n-1) + k_p e_n + psi_n,

   and the phase interpolator applies phi_n (rounded to its step, if it has one, or looked up in its code-to-phase table,
   :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`) from UI n U + L on, ``L = latency_ui``. The
   phase of UI k is therefore known as soon as every update before k - L is done: :func:`cdr_timing` hands out exactly
   those phases, so the sampler (which waits for its timing) and the CDR advance together and the result does not depend
   on how the run is cut into chunks.
3. **A sequence detector's decisions** (:func:`mlse_observer_new`, :func:`mlse_observer_chunk`): a loop on an
   MLSE's decisions (:mod:`~linkelf.core.signal.dsp.viterbi`) is handed each decision with its own input at the UI the decision is
   made, ``depth`` UI later, and the input less its target's post-cursors, so the Mueller-Muller detector reads the target's
   error as it reads a DFE's slicer input; the detector's depth is a decision delay in the loop.
4. **The linear model** (:func:`jitter_transfer`, :func:`jitter_transfer_bandwidth`, :func:`loop_gains`):
   the exact steady-state response of this sampled loop to sinusoidal jitter (interval averaging,
   zero-order hold, latency and decision delay included), the -3 dB bandwidth, and loop gains for a
   target bandwidth from the continuous-time second-order design.
5. **Detector characteristics** from the pulse response: :func:`mm_s_curve` (the mean MM output
   against the sampling time), :func:`mm_pd_gain` (its slope), :func:`mm_lock_point` (its zero), and
   the linearized bang-bang gain for Gaussian crossing jitter on straight edges, :func:`bb_pd_gain`. On a link, a detector's
   S-curve, gain and lock point are measured with the loop open by
   :func:`linkelf.engines.timedomain.s_curve.measure_s_curve`.

The simple form of the loop (a timing source: fixed phase plus jitter) is the open-loop sampler
(:func:`linkelf.core.signal.ams.sampler.sampler_chunk` with ``timing_ui``); this module is its closed-loop form.

Phase convention: phi and the data's own timing theta are in UI, positive later. The phase error is
e = theta - phi; a positive e (data later than the sampling instant) increases phi.

New for the time-domain loops (plan: jitter, CDR, JTOL). Annex 93A defines no CDR loop: it fixes t_s by
Eq. (93A-25), the point the Mueller-Mueller loop settles on.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import optimize

from linkelf.core.operators.distributions import pam_levels, pam_power

__all__ = ["mm_phase_detector", "bb_phase_detector", "mm_pd_gain", "mm_s_curve", "mm_lock_point", "bb_pd_gain",
           "bb_transition_density", "vote_mean", "vote_gain", "vote_variance", "Cdr", "CdrChunk", "cdr_new", "cdr_timing",
           "cdr_loop", "cdr_chunk",
           "MlseObserver", "MlseObserved", "mlse_observer_new", "mlse_observer_chunk",
           "jitter_transfer", "jitter_transfer_bandwidth", "loop_gains"]

_DETECTORS = ("mm", "bb")
_TRANSITIONS = ("symmetric", "zero-crossing")


# ------------------------------------------------------------------ phase detectors

def mm_phase_detector(y, a, y_prev=np.nan, a_prev=np.nan):
    """Mueller-Mueller phase detector (type A): z_k = y_k a_(k-1) - y_(k-1) a_k.

    Parameters
    ----------
    y : array_like
        Slicer inputs, one per UI (V).
    a : array_like
        Decided levels normalized to [-1, 1] (``pam_levels(n)[symbols]``), aligned with ``y``.
    y_prev, a_prev : float
        The previous UI's slicer input and level (NaN: none, the first output is NaN).

    Returns
    -------
    numpy.ndarray
        z (V), one per UI. With independent symbols of power sigma_a^2 = E[a^2],
        E[z] = sigma_a^2 (h_1 - h_(-1)) for a slicer-referred pulse h_j = h(t_s + j T); when the slicer
        input is after a DFE that subtracts b_1 h_0 a_(k-1), E[z] = sigma_a^2 (h_1 - b_1 h_0 - h_(-1)),
        zero where IEEE 802.3 Eq. (93A-25) places the sampling time (93A.1.6 b): the pre-cursor equals
        the post-cursor left after the first DFE tap).

    Examples
    --------
    >>> mm_phase_detector([1.0, 0.3, -0.8], [1.0, 1.0, -1.0]).tolist()
    [nan, -0.7, -0.5]
    """
    y = np.asarray(y, dtype=float).ravel()
    a = np.asarray(a, dtype=float).ravel()
    if y.shape != a.shape:
        raise ValueError("y and a must be aligned")
    yp = np.r_[float(y_prev), y[:-1]]
    ap = np.r_[float(a_prev), a[:-1]]
    return y * ap - yp * a


def bb_phase_detector(edges, a, a_prev=np.nan, transitions="symmetric"):
    """Bang-bang (Alexander) phase detector: early (+1) or late (-1) from the edge sample of each transition.

    Parameters
    ----------
    edges : array_like
        Edge samples: ``edges[k]`` is taken half a UI before the data sample of UI k, between the
        decisions ``a[k - 1]`` and ``a[k]`` (V; compared with 0).
    a : array_like
        Decided levels normalized to [-1, 1], aligned with ``edges``.
    a_prev : float
        The level before ``a[0]`` (NaN: none).
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"
        Transitions used: ``a[k - 1] = -a[k]`` (their crossing of 0 lies half-way between the data
        samples for a symmetric pulse; every NRZ transition), or every transition through 0
        (``a[k - 1] a[k] < 0``).

    Returns
    -------
    numpy.ndarray
        z_k = sign(edges[k]) sign(a[k - 1] - a[k]) on a used transition, else 0: +1 when the edge
        sample still shows the old symbol (the clock is early), -1 when it already shows the new one.

    Examples
    --------
    >>> bb_phase_detector([0.4, -0.2, 0.1, 0.3], [1.0, -1.0, -1.0, 1.0], a_prev=-1.0).tolist()
    [-1.0, -1.0, 0.0, -1.0]
    """
    e = np.asarray(edges, dtype=float).ravel()
    a = np.asarray(a, dtype=float).ravel()
    if e.shape != a.shape:
        raise ValueError("edges and a must be aligned")
    if transitions not in _TRANSITIONS:
        raise ValueError(f"transitions must be one of {_TRANSITIONS}")
    ap = np.r_[float(a_prev), a[:-1]]
    use = (np.abs(ap + a) <= 1e-9) & (a != 0) if transitions == "symmetric" else (ap * a < 0)
    with np.errstate(invalid="ignore"):
        return np.where(use, np.sign(e) * np.sign(ap - a), 0.0)


def bb_transition_density(n_levels, transitions="symmetric"):
    """Probability that a UI carries a transition :func:`bb_phase_detector` uses (equiprobable symbols).

    Examples
    --------
    >>> bb_transition_density(2), bb_transition_density(4), bb_transition_density(4, "zero-crossing")
    (0.5, 0.25, 0.5)
    """
    lv = pam_levels(int(n_levels))
    if transitions == "symmetric":
        hits = sum(1 for x in lv for y in lv if np.isclose(x, -y) and x != 0)
    elif transitions == "zero-crossing":
        hits = sum(1 for x in lv for y in lv if x * y < 0)
    else:
        raise ValueError(f"transitions must be one of {_TRANSITIONS}")
    return hits / lv.size**2


def _vote_sums(n, density, mean_output):
    """The distribution of the sum S of ``n`` independent sign-detector outputs, each 0 with probability 1 - p (no transition it
    uses), +1 with probability (p + m) / 2 and -1 with (p - m) / 2, m the output's mean: shape ``m.shape + (2 n + 1,)``, S = -n to n."""
    n, p = int(n), float(density)
    if n < 1 or not 0 < p <= 1:
        raise ValueError("a vote over at least one output, at a transition density in (0, 1]")
    m = np.clip(np.asarray(mean_output, dtype=float), -p, p)
    up, down = ((p + m) / 2)[..., None], ((p - m) / 2)[..., None]
    dist = np.zeros(m.shape + (2 * n + 1,))
    dist[..., n] = 1.0
    for _ in range(n):
        new = (1.0 - p) * dist
        new[..., 1:] += up * dist[..., :-1]
        new[..., :-1] += down * dist[..., 1:]
        dist = new
    return dist


def vote_mean(n, density, mean_output):
    """The mean of a majority vote over ``n`` sign-detector outputs (the sign of their sum, a tie voting 0), each
    output of mean ``mean_output`` (in [-p, p]) at a transition density p: E[sign(S)], its large-signal law. The outputs are taken
    independent, as at a sampling phase that holds over the update; it saturates at +-(1 - (1 - p)^n), the vote being 0 only where
    no UI of the update has a transition.

    Examples
    --------
    >>> round(float(vote_mean(4, 0.5, 0.5)), 6), 1 - 0.5 ** 4          # every output with a transition is +1
    (0.9375, 0.9375)
    >>> float(vote_mean(4, 0.5, 0.0))
    0.0
    """
    dist = _vote_sums(n, density, mean_output)
    n = int(n)
    return dist[..., n + 1:].sum(axis=-1) - dist[..., :n].sum(axis=-1)


def vote_gain(n, density) -> float:
    """The small-signal gain of a majority vote over ``n`` sign-detector outputs against their mean's: the slope of
    :func:`vote_mean` at 0. Each output's mean m moves E[sign(S)] through each of the n outputs by (sign(S' + 1) - sign(S' - 1)) / 2,
    S' the sum of the other n - 1, so the slope is n (P(S' = 0) + P(|S'| = 1) / 2) at no bias: exact, and n times
    :func:`~linkelf.blocks.clock.digital.vote_gain_factor`, which enumerates the same outcomes another way.

    Examples
    --------
    >>> from fractions import Fraction
    >>> Fraction(vote_gain(4, 0.5)).limit_denominator(1000)                 # 35/64 of the sum's over 4 outputs, so 35/16 of the mean's
    Fraction(35, 16)
    """
    n = int(n)
    if n == 1:
        return 1.0
    rest = _vote_sums(n - 1, density, 0.0)
    return float(n * (rest[n - 1] + (rest[n - 2] + rest[n]) / 2))


def vote_variance(n, density) -> float:
    """The variance of a majority vote over ``n`` sign-detector outputs at no bias: P(S != 0), the vote being +-1
    unless the outputs' sum is 0 (its mean then 0). The mean of the n outputs has p / n.

    Examples
    --------
    >>> vote_variance(4, 0.5)                          # P(S = 0) = 1/16 + (6/16) (2/4) + (1/16) (6/16) = 35/128
    0.7265625
    """
    n = int(n)
    return float(1.0 - _vote_sums(n, density, 0.0)[n])


def mm_pd_gain(pulse, cursor, samples_per_ui, n_levels):
    """Gain of :func:`mm_phase_detector` at a sampling point: dE[z]/de in V per UI of phase error.

    Parameters
    ----------
    pulse : array_like
        Response at the slicer input to one symbol of the peak level (``amplitude_v``), on the
        engine grid (``samples_per_ui`` per UI), with the Rx FFE if there is one.
    cursor : float
        Sample index of the sampling point: the lock point, :func:`mm_lock_point`, fractional.
        Between grid samples the slope is interpolated linearly between the central differences of the two samples
        around it; at a whole sample it is that sample's central difference.
    samples_per_ui : int
    n_levels : int

    Returns
    -------
    float
        sigma_a^2 (h'(t_s - T) - h'(t_s + T)) with h' the slope per UI (central differences): the
        sampling instant is t_s - e, so a phase error e changes E[z] by this gain times e. A DFE does
        not change it (its feedback does not depend on the phase). Read at the rounded lock sample instead of the lock
        point, the gain of a recorded test channel is 3 to 5 % high.

    Examples
    --------
    A triangle pulse 2 UI wide on each side, cursor at its peak: slopes +-1/2 per UI at +-1 UI.

    >>> m = 8
    >>> p = np.r_[np.arange(17), np.arange(15, -1, -1)] / 16.0
    >>> mm_pd_gain(p, 16, m, 2)
    1.0
    >>> mm_pd_gain(p, 15.5, m, 2)          # half a sample early: the slopes still +-1/2 per UI on the straight flanks
    1.0
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m, t = int(samples_per_ui), float(cursor)
    c = int(np.floor(t))
    a = t - c
    near = int(np.floor(t + 0.5))
    if near - m - 1 < 0 or near + m + 1 >= p.size:
        raise ValueError("the pulse must reach one UI and a sample beyond the cursor on both sides")
    p, c = np.r_[0.0, p, 0.0], c + 1                                     # between samples, the pulse is 0 past its record
    cd = lambda i: (p[i + 1] - p[i - 1]) / 2 * m                        # noqa: E731, per UI
    slope = lambda i: cd(i) if a == 0 else (1 - a) * cd(i) + a * cd(i + 1)  # noqa: E731
    return float(pam_power(int(n_levels)) * (slope(c - m) - slope(c + m)))


def mm_s_curve(pulse, samples_per_ui, t_samples, n_levels, b1_v=0.0):
    """Mean output of :func:`mm_phase_detector` at sampling times ``t_samples``: its S-curve.

    E[z](t) = sigma_a^2 (h(t + T) - b1_v - h(t - T)) for independent equiprobable symbols, h the pulse
    at the slicer input (linearly interpolated). It drives a loop's mean trajectory far from lock,
    where the detector is not linear (:func:`mm_pd_gain` is its slope at the lock point).

    Parameters
    ----------
    pulse : array_like
        As :func:`mm_pd_gain`.
    samples_per_ui : int
    t_samples : array_like
        Sampling times in samples.
    n_levels : int
    b1_v : float, default 0
        As :func:`mm_lock_point`.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> m = 8
    >>> p = np.r_[np.arange(17), np.arange(15, -1, -1)] / 16.0
    >>> mm_s_curve(p, m, [12.0, 16.0, 20.0], 2).tolist()            # early: positive, lock at the peak
    [0.5, 0.0, -0.5]
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    t = np.asarray(t_samples, dtype=float)
    grid = np.arange(p.size, dtype=float)
    return pam_power(int(n_levels)) * (np.interp(t + m, grid, p) - float(b1_v) - np.interp(t - m, grid, p))


def mm_lock_point(pulse, samples_per_ui, start, b1_v=0.0):
    """Where :func:`mm_phase_detector` locks: the time t with h(t - T) = h(t + T) - b1_v (Eq. (93A-25) form).

    Parameters
    ----------
    pulse : array_like
        As :func:`mm_pd_gain` (linearly interpolated between grid samples).
    samples_per_ui : int
    start : float
        A guess, in samples (e.g. the pulse peak); the root is searched within half a UI of it.
    b1_v : float, default 0
        The first DFE tap times the cursor, ``taps[0] * levels_v[-1]`` (V); 0 without a DFE.

    Returns
    -------
    float
        The lock point in samples (fractional).

    Examples
    --------
    >>> m = 8
    >>> p = np.r_[np.arange(17), np.arange(15, -1, -1)] / 16.0
    >>> mm_lock_point(p, m, 15.0)
    16.0
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    grid = np.arange(p.size, dtype=float)
    f = lambda t: np.interp(t + m, grid, p) - b1_v - np.interp(t - m, grid, p)  # noqa: E731
    lo, hi = float(start) - m / 2, float(start) + m / 2
    ts = np.linspace(lo, hi, 4 * m + 1)
    v = np.array([f(t) for t in ts])
    k = np.flatnonzero(np.sign(v[:-1]) != np.sign(v[1:]))
    if v[np.argmin(np.abs(v))] == 0:
        return float(ts[np.argmin(np.abs(v))])
    if k.size == 0:
        raise ValueError("no Mueller-Mueller lock point within half a UI of start")
    i = k[np.argmin(np.abs(ts[k] - start))]
    return float(optimize.brentq(f, ts[i], ts[i + 1], xtol=1e-10))


def bb_pd_gain(sigma_ui, n_levels, transitions="symmetric"):
    """Linearized gain of :func:`bb_phase_detector` for Gaussian crossing jitter of rms ``sigma_ui``, on straight edges.

    **The edge model.** Between two data samples the signal runs straight from the old level x to the new level y
    (normalized, ``pam_levels``), the waveform a triangle pulse of +-1 UI gives, with no interference at the edge sample. It
    crosses zero

        t_c = (x + y) / (2 (x - y))

    UI after the symmetric point half-way between the data samples: 0 for a symmetric pair (y = -x, every NRZ transition),
    +-1/4 UI for PAM4's 1 to -1/3, -1/3 to 1 and their mirror images. With a Gaussian jitter J of RMS sigma on the crossing,
    the edge sample at phase error e (the data later than the sampling instant by e, :func:`bb_phase_detector`'s sign) reports
    sign(e + t_c + J), so each used transition, of probability 1 / L^2 with equiprobable symbols, adds

        E[z | e] = (2 Phi((e + t_c) / sigma) - 1) / L^2,    of slope 2 phi(t_c / sigma) / (L^2 sigma) at e = 0,

    with Phi and phi the standard normal distribution and density. The gain is the sum, in "per UI" (z is a sign):

        K = sqrt(2 / pi) / sigma * (1 / L^2) * sum over the used transitions of exp(-t_c^2 / (2 sigma^2)).

    When every used transition is symmetric (the ``"symmetric"`` rule at any L, and NRZ under either rule) this is
    p_t sqrt(2 / pi) / sigma, p_t the density of used transitions (:func:`bb_transition_density`): a +-1 detector's slope
    sqrt(2 / pi) / sigma times the density (Lee, Kundert and Razavi, "Analysis and modeling of bang-bang clock and data recovery
    circuits", IEEE J. Solid-State Circuits 39(9), 2004). Under ``"zero-crossing"``
    with more than two levels the transitions off the symmetric point add less: for PAM4, K = (phi(0) + phi(1 / (4 sigma)))
    / (2 sigma), half of p_t sqrt(2 / pi) / sigma while sigma is small against 1/4 UI. The transition from y back to x
    crosses at -t_c with the same probability, so E[z | 0] = 0: the lock point stays at the symmetric point.

    Counting every used transition at the symmetric point, p_t sqrt(2 / pi) /
    sigma, would read about twice too high for PAM4 even with no interference.

    The crossing jitter includes the data-dependent spread of the crossings, so an assumed sigma can be far off (about 3 times
    too high a gain on the CDR validation's channel), and a real pulse's edges are not straight: with a pulse, compute the
    S-curve with :func:`linkelf.core.analysis.bb_detector.bb_s_curve` (its interference at the edge included), or measure the
    gain on the link with :func:`linkelf.engines.timedomain.s_curve.measure_s_curve`. A bang-bang loop's
    bandwidth falls as the jitter grows (it slews).

    Parameters
    ----------
    sigma_ui : float
        RMS of the Gaussian jitter of the crossings, in UI, positive.
    n_levels : int
        Levels of the decisions (normalized with ``pam_levels``), at least 2.
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"
        The transitions the detector uses, as :func:`bb_phase_detector`.

    Returns
    -------
    float
        K, per UI.

    Raises
    ------
    ValueError
        A ``sigma_ui`` that is not positive, an unknown transition rule, or fewer than two levels.

    Examples
    --------
    >>> round(bb_pd_gain(0.02, 2), 4)                                # 0.5 * 0.7979 / 0.02
    19.9471
    >>> round(bb_pd_gain(0.02, 4, "zero-crossing"), 4)               # (phi(0) + phi(12.5)) / 0.04: the off-centre four add ~0
    9.9736
    """
    if not sigma_ui > 0:
        raise ValueError(f"sigma_ui is positive, not {sigma_ui!r}")
    p_t = bb_transition_density(n_levels, transitions)
    lv = pam_levels(int(n_levels))
    off = ([(x + y) / (2 * (x - y)) for x in lv for y in lv if x * y < 0 and not np.isclose(x, -y)]
           if transitions == "zero-crossing" else [])
    if not off:                                       # every used transition crosses at the symmetric point: T19
        return float(p_t * np.sqrt(2 / np.pi) / float(sigma_ui))
    s = float(sigma_ui)
    n_symmetric = sum(1 for x in lv for y in lv if x * y < 0 and np.isclose(x, -y))
    t = np.asarray(off) / s
    return float(np.sqrt(2 / np.pi) / s * (n_symmetric + float(np.sum(np.exp(-0.5 * t * t)))) / lv.size**2)


# ------------------------------------------------------------------ the loop

class Cdr(NamedTuple):
    """State of a CDR: settings, the loop filter and phase accumulator, the phase-detector values of
    the interval in progress, and the phases scheduled for the sampler.

    ``schedule``: ``((apply_from_ui, phase_ui), ...)``, the applied (interpolator) phase from each
    index on; ``timing_next``: the next UI :func:`cdr_timing` hands out; ``next_update``: the absolute
    UI index of the next update; ``pd_values`` hold the detector outputs of UIs ``pd_start`` on (NaN
    where there is none); ``prev``: the last slicer input (MM) and normalized level; ``edges`` (from
    ``edges_start``): edge samples not used yet (BB). The digital details, off by default: ``vote`` (each update's
    error is the majority vote of its detector outputs), ``freq_lsb_ui`` and ``freq_max_ui`` (the integral register's resolution and
    saturation, UI per update), ``phase_lsb_ui`` (the phase register's resolution, UI) and ``edge_offset_v`` (the edge comparator's
    threshold, V)."""

    detector: str
    kp: float
    ki: float
    update_ui: int
    latency_ui: int
    pd_gain: float
    n_levels: int
    transitions: str
    decision_delay_ui: int
    pi_step_ui: float
    freeze_ui: int | None
    phase_ui: float
    integral_ui: float
    next_update: int
    pd_values: np.ndarray
    pd_start: int
    next_input: int
    prev: tuple
    edges: np.ndarray
    edges_start: int
    schedule: tuple
    timing_next: int
    interpolator: object = None
    vote: bool = False
    freq_lsb_ui: float = 0.0
    freq_max_ui: float = float("inf")
    phase_lsb_ui: float = 0.0
    edge_offset_v: float = 0.0


class CdrChunk(NamedTuple):
    """``updates``: one row per loop update done in the call, ``(ui, error_ui, phase_ui, integral_ui)``
    (``ui``: the update's symbol index n U; the new phase applies from ``ui + latency_ui``)."""

    updates: np.ndarray
    state: Cdr


def _quantize(phase, step):
    return float(np.round(phase / step) * step) if step else float(phase)


def _apply(state, phase):
    """The phase the interpolator applies for the loop's phase: its table's lookup, or the rounding to its step."""
    if state.interpolator is not None:
        return float(state.interpolator.applied_phase(phase))
    return _quantize(phase, state.pi_step_ui)


def cdr_new(detector="mm", *, kp, ki=0.0, update_ui=16, latency_ui=0, pd_gain=1.0, n_levels=2,
            phase0_ui=0.0, pi_steps_per_ui=None, transitions="symmetric", decision_delay_ui=0, freeze_ui=None, interpolator=None,
            pi_step_ui=None, vote=False, freq_lsb_ui=None, freq_max_ui=None, phase_lsb_ui=None, edge_offset_v=0.0):
    """A CDR at its initial phase, before any update.

    Parameters
    ----------
    detector : {"mm", "bb"}, default "mm"
        Mueller-Mueller on the slicer input and decisions, or bang-bang on edge samples.
    kp, ki : float
        Proportional and integral gains per update, on the normalized phase error (UI). ``ki=0``: a
        first-order loop (the phase accumulator is its only integrator); ``ki > 0``: second order,
        which tracks a frequency offset with no steady phase error. :func:`loop_gains` designs them.
    update_ui : int, default 16
        Update interval U in UI; updates happen at absolute symbol indices n U.
    latency_ui : int, default 0
        Declared latency L: the phase of update n applies from UI n U + L.
    pd_gain : float, default 1
        The detector's gain in V per UI (MM) or per UI (BB): the mean detector output of an interval
        divided by it is the phase error in UI. A design value that scales ``kp`` and ``ki`` to what
        :func:`loop_gains` designed, not a setting of the detector: a wrong value changes the loop
        bandwidth, not where the detector locks.
        :func:`linkelf.engines.timedomain.s_curve.measure_s_curve` supplies it from the link;
        it can still be given directly, from :func:`mm_pd_gain`, :func:`bb_pd_gain` or a number.
    n_levels : int, default 2
        Levels of the decisions (normalized with ``pam_levels``).
    phase0_ui : float, default 0
        Phase before the first update takes effect (an initial offset, UI).
    pi_steps_per_ui : float, optional
        Phase-interpolator resolution: the applied phase is rounded to 1 / ``pi_steps_per_ui`` UI
        (the accumulator keeps full precision). A number that is not an integer is allowed (100 codes
        over 8 UI is 12.5). None: continuous.
    transitions : {"symmetric", "zero-crossing"}
        Bang-bang only, see :func:`bb_phase_detector`.
    decision_delay_ui : int, default 0
        Bang-bang only: decisions of index k belong to the edge before sampler UI k - delay (the Rx
        FFE's cursor position, and a sequence detector's ``depth`` when the decisions are its, handed out at the UI they are made,
        :func:`mlse_observer_chunk`). The Mueller-Muller loop reads its delay from the indices it is given; the value is then
        what :func:`jitter_transfer` takes.
    freeze_ui : int, optional
        A mode schedule: the update at this symbol index and those after it keep their
        schedule but change nothing, so the loop holds the phase it reached, and its integral with it.
        A frequency offset is then no longer tracked.
    interpolator : PhaseInterpolator, optional
        A phase interpolator with its code-to-phase table
        (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`): one lookup per update replaces
        the rounding, the applied phase being the phase of the code the loop's phase rounds to, its table indexed modulo the
        turn (the loop's phase is unbounded under a frequency offset). It holds its own resolution, so ``pi_steps_per_ui`` is
        not given with it. An ideal one rounds exactly as ``pi_steps_per_ui`` does.
    pi_step_ui : float, optional
        The interpolator's step in UI, in place of ``pi_steps_per_ui`` (a resolution stated as bits, ``ui_per_turn / 2^N``, keeps its
        own rounding). Not with ``pi_steps_per_ui`` or an interpolator.
    vote : bool, default False
        Decimation by majority vote: each update's error is the sign of the sum of its detector outputs' signs, a tie
        voting 0, over ``pd_gain``, in place of their mean over ``pd_gain``. Its small-signal gain against the sum's is a function of
        the transition density (35/64 over 4 outputs of random NRZ, Stojanovic's thesis Eq. 2.11), so ``pd_gain`` is then the vote's
        gain.
    freq_lsb_ui : float, optional
        The integral register's resolution, UI per update: each update's increment ``ki e`` is truncated toward
        zero to a whole number of it (the bits below dropped), so an increment below one LSB is lost. None: full precision.
    freq_max_ui : float, optional
        The integral register's saturation, UI per update: the integral is held within +-this. None: unbounded.
    phase_lsb_ui : float, optional
        The phase register's resolution, UI (its fraction bits below the interpolator's code): the phase is rounded to it after each
        update, and the interpolator applies the code it rounds to. None: full precision.
    edge_offset_v : float, default 0
        Bang-bang only: the edge comparator's threshold, V; it reads sign(edge - ``edge_offset_v``).

    Returns
    -------
    Cdr

    Raises
    ------
    ValueError
        An unknown detector or transitions, an update interval below 1, a negative latency or decision delay, a ``pd_gain``
        that is not positive, a ``pi_steps_per_ui`` that is negative or not finite, an interpolator with
        ``pi_steps_per_ui`` or ``pi_step_ui`` as well, both of those, a register's resolution or saturation that is not positive and
        finite, or an edge offset on a Mueller-Muller detector.
    TypeError
        An interpolator that is not a :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`.

    Examples
    --------
    >>> st = cdr_new(kp=0.1, update_ui=4, latency_ui=2, phase0_ui=0.25)
    >>> first, tau, st = cdr_timing(st)
    >>> first, tau.tolist()                       # known until the first update (UI 4) takes effect
    (0, [0.25, 0.25, 0.25, 0.25, 0.25, 0.25])
    """
    if detector not in _DETECTORS:
        raise ValueError(f"detector must be one of {_DETECTORS}")
    if transitions not in _TRANSITIONS:
        raise ValueError(f"transitions must be one of {_TRANSITIONS}")
    if int(update_ui) < 1 or int(latency_ui) < 0 or int(decision_delay_ui) < 0:
        raise ValueError("update_ui must be >= 1, latency_ui and decision_delay_ui >= 0")
    if not pd_gain > 0:
        raise ValueError("pd_gain must be positive")
    if pi_steps_per_ui is not None and not (np.isfinite(pi_steps_per_ui) and pi_steps_per_ui >= 0):
        raise ValueError(f"pi_steps_per_ui is positive and finite (0 or None: continuous), not {pi_steps_per_ui!r}")
    if interpolator is not None:
        from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator

        if not isinstance(interpolator, PhaseInterpolator):
            raise TypeError(f"interpolator is a PhaseInterpolator, not {type(interpolator).__name__}")
        if pi_steps_per_ui or pi_step_ui:
            raise ValueError("give the resolution once: an interpolator holds its own, so pi_steps_per_ui is not given with it")
    if pi_step_ui is not None:
        if pi_steps_per_ui:
            raise ValueError("give the interpolator's resolution once: pi_steps_per_ui or pi_step_ui")
        if not (np.isfinite(pi_step_ui) and pi_step_ui > 0):
            raise ValueError(f"pi_step_ui is positive and finite, not {pi_step_ui!r}")
    regs = {"freq_lsb_ui": freq_lsb_ui, "freq_max_ui": freq_max_ui, "phase_lsb_ui": phase_lsb_ui}
    for k, v in regs.items():
        if v is not None and not (np.isfinite(v) and v > 0):
            raise ValueError(f"{k} is positive and finite (None: full precision, unbounded), not {v!r}")
    if edge_offset_v and detector != "bb":
        raise ValueError("an edge comparator's offset is a bang-bang detector's; a Mueller-Muller detector reads no edge")
    step = 1.0 / pi_steps_per_ui if pi_steps_per_ui else (float(pi_step_ui) if pi_step_ui is not None else 0.0)
    if interpolator is not None:
        step = interpolator.step_ui
    p0 = float(phase0_ui) if phase_lsb_ui is None else _quantize(float(phase0_ui), float(phase_lsb_ui))
    first = interpolator.applied_phase(p0) if interpolator is not None else _quantize(p0, step)
    return Cdr(detector, float(kp), float(ki), int(update_ui), int(latency_ui), float(pd_gain), int(n_levels),
               transitions, int(decision_delay_ui), step, None if freeze_ui is None else int(freeze_ui),
               p0, 0.0, int(update_ui), np.zeros(0), 0, 0,
               (np.nan, np.nan), np.zeros(0), 0, ((0, float(first)),), 0, interpolator, bool(vote),
               0.0 if freq_lsb_ui is None else float(freq_lsb_ui), float("inf") if freq_max_ui is None else float(freq_max_ui),
               0.0 if phase_lsb_ui is None else float(phase_lsb_ui), float(edge_offset_v))


def cdr_timing(state, max_ui=None):
    """The sampling phases the CDR has decided and not handed out yet.

    Parameters
    ----------
    state : Cdr
    max_ui : int, optional
        Hand out at most this many.

    Returns
    -------
    tuple
        ``(first_ui, phases_ui, state)``: the phases of UIs ``first_ui`` .. (one per UI, UI), up to
        the UI before the next update takes effect (``next_update + latency_ui``).
    """
    stop = state.next_update + state.latency_ui
    if max_ui is not None:
        stop = min(stop, state.timing_next + int(max_ui))
    first = state.timing_next
    n = max(stop - first, 0)
    k = first + np.arange(n)
    starts = np.array([s for s, _ in state.schedule])
    values = np.array([v for _, v in state.schedule])
    idx = np.searchsorted(starts, k, side="right") - 1
    phases = values[idx] if n else np.zeros(0)
    keep = max(int(np.searchsorted(starts, first + n - 1 if n else first, side="right")) - 1, 0)
    return first, phases, state._replace(schedule=state.schedule[keep:], timing_next=first + n)


def _register_update(state, phase, integ, e):
    """One update through the registers' word lengths: the integral's increment truncated toward zero to the
    frequency register's LSB and the register clipped to its range, then the phase register rounded to its LSB. The arithmetic of
    the plain update in the same order, so a register that drops nothing gives its bits."""
    inc = state.ki * e
    if state.freq_lsb_ui:                                  # the bits below the LSB dropped: truncated toward zero
        inc = float(np.trunc(inc / state.freq_lsb_ui)) * state.freq_lsb_ui
    integ = float(np.clip(integ + inc, -state.freq_max_ui, state.freq_max_ui))
    phase = (phase + state.kp * e) + integ
    if state.phase_lsb_ui:
        phase = _quantize(phase, state.phase_lsb_ui)
    return phase, integ


def cdr_loop(state, pd_values, first_ui):
    """Add phase-detector outputs (one per UI, raw, NaN for none) and run every update they complete.

    The loop part of :func:`cdr_chunk`, for any detector: the mean of the interval's values over
    ``pd_gain`` is the phase error.

    Parameters
    ----------
    state : Cdr
    pd_values : array_like
        Detector outputs of UIs ``first_ui`` ...
    first_ui : int
        Absolute index of ``pd_values[0]``; at or after the end of what was given before (a gap is
        no detector output).

    Returns
    -------
    CdrChunk

    Examples
    --------
    A first-order loop with an ideal detector (error 0.5 UI each interval), kp = 0.25:

    >>> st = cdr_new(kp=0.25, update_ui=2)
    >>> r = cdr_loop(st, [0.5, 0.5, 0.5, 0.5], 0)
    >>> r.updates.tolist()                          # (ui, error, phase, integral)
    [[2.0, 0.5, 0.125, 0.0], [4.0, 0.5, 0.25, 0.0]]

    Frozen from UI 4: the update there still happens, and changes nothing.

    >>> cdr_loop(cdr_new(kp=0.25, update_ui=2, freeze_ui=4), [0.5, 0.5, 0.5, 0.5], 0).updates.tolist()
    [[2.0, 0.5, 0.125, 0.0], [4.0, 0.5, 0.125, 0.0]]
    """
    z = np.asarray(pd_values, dtype=float).ravel()
    end = state.pd_start + state.pd_values.size
    first_ui = int(first_ui)
    if first_ui < end:
        raise ValueError(f"detector values for UI {first_ui} come after UI {end - 1}")
    buf = np.r_[state.pd_values, np.full(first_ui - end, np.nan), z]
    start = state.pd_start
    phase, integ, nxt = state.phase_ui, state.integral_ui, state.next_update
    U = state.update_ui
    sched = list(state.schedule)
    rows = []
    registers = bool(state.freq_lsb_ui or state.phase_lsb_ui or np.isfinite(state.freq_max_ui))
    while start + buf.size >= nxt:
        a, b = nxt - U - start, nxt - start
        seg = buf[max(a, 0): b]
        good = seg[~np.isnan(seg)]
        if state.vote:                                     # the majority of the outputs' signs, a tie voting 0
            e = float(np.sign(np.sum(np.sign(good)))) / state.pd_gain if good.size else 0.0
        else:
            e = float(np.mean(good)) / state.pd_gain if good.size else 0.0
        if registers and (state.freeze_ui is None or nxt < state.freeze_ui):    # the registers' word lengths
            phase, integ = _register_update(state, phase, integ, e)
        elif state.freeze_ui is None or nxt < state.freeze_ui:
            integ = integ + state.ki * e
            phase = phase + state.kp * e + integ
        sched.append((nxt + state.latency_ui, _apply(state, phase)))
        rows.append((nxt, e, phase, integ))
        buf, start = buf[b:], nxt
        nxt += U
    new =state._replace(phase_ui=phase, integral_ui=integ, next_update=nxt, pd_values=buf, pd_start=start,
                         next_input=max(state.next_input, first_ui + z.size), schedule=tuple(sched))
    return CdrChunk(np.array(rows, dtype=float).reshape(-1, 4), new)


def cdr_chunk(state, y, symbols, first_ui, edges=None, edges_first_ui=None):
    """Phase detection on one chunk of decisions, then the loop updates it completes.

    Parameters
    ----------
    state : Cdr
    y : array_like
        Slicer inputs of UIs ``first_ui`` ... (MM; ignored by BB but sets the count).
    symbols : array_like of int
        Decisions aligned with ``y``. A negative entry is a UI with no decision yet (the first ``depth`` UIs of a sequence
        detector's, :func:`mlse_observer_chunk`): it gives no detector output (NaN), and the UI after it is read as a run's
        first UI is, with no decision before it.
    first_ui : int
        Absolute index of ``y[0]``: the next index after the previous call (the first call may
        start anywhere).
    edges : array_like, optional
        BB: edge samples of sampler UIs ``edges_first_ui`` ... (any amount, buffered; the edge of
        decision k is that of sampler UI k - ``decision_delay_ui``).
    edges_first_ui : int, optional

    Returns
    -------
    CdrChunk

    Examples
    --------
    MM on an NRZ slicer input with post-cursor 0.3 and pre-cursor 0.1 (the clock is early: positive
    errors, 0.2 on average over many symbols):

    >>> a = np.array([1.0, -1.0, -1.0, 1.0, 1.0, -1.0, 1.0, -1.0, -1.0])
    >>> y = a + 0.3 * np.r_[0.0, a[:-1]] + 0.1 * np.r_[a[1:], 0.0]
    >>> r = cdr_chunk(cdr_new(kp=0.5, update_ui=4), y, (a > 0).astype(int), 0)
    >>> r.updates[:, 1].round(6).tolist()
    [0.3, 0.2]
    """
    y = np.asarray(y, dtype=float).ravel()
    s = np.asarray(symbols).ravel()
    if s.shape != y.shape:
        raise ValueError("symbols must align with y")
    first_ui = int(first_ui)
    if state.next_input and first_ui != state.next_input:
        raise ValueError(f"decisions must continue at UI {state.next_input}, not {first_ui}")
    s = s.astype(np.int64)
    undecided = s < 0                                                   # no decision yet: no level, so no detector output
    a = pam_levels(state.n_levels)[np.where(undecided, 0, s)] if s.size else np.zeros(0)
    if undecided.any():
        a = np.where(undecided, np.nan, a)
    st = state
    if edges is not None and np.size(edges):
        e_first = int(edges_first_ui)
        e_end = st.edges_start + st.edges.size
        if st.edges.size == 0:
            st = st._replace(edges=np.asarray(edges, dtype=float).ravel(), edges_start=e_first)
        elif e_first != e_end:
            raise ValueError(f"edge samples must continue at UI {e_end}, not {e_first}")
        else:
            st = st._replace(edges=np.r_[st.edges, np.asarray(edges, dtype=float).ravel()])
    if st.detector == "mm":
        z = mm_phase_detector(y, a, *st.prev)
    else:
        lo = first_ui - st.decision_delay_ui
        i0 = lo - st.edges_start
        if y.size and (i0 < 0 or i0 + y.size > st.edges.size):
            raise ValueError(f"edge samples for sampler UIs {lo} .. {lo + y.size - 1} are not all available")
        e = st.edges[i0: i0 + y.size] if y.size else np.zeros(0)
        if st.edge_offset_v:                                            # the edge comparator's threshold moved
            e = e - st.edge_offset_v
        z = bb_phase_detector(e, a, st.prev[1], st.transitions)
        if undecided.any():                                             # the sign detector reads no level as no transition
            z = np.where(undecided, np.nan, z)
        drop = max(i0 + y.size, 0)
        st = st._replace(edges=st.edges[drop:], edges_start=st.edges_start + drop)
    if y.size:
        st = st._replace(prev=(float(y[-1]), float(a[-1])))
    r = cdr_loop(st, z, first_ui)
    return CdrChunk(r.updates, r.state._replace(next_input=first_ui + y.size))


# ------------------------------------------------------------------ a sequence detector's decisions

class MlseObserver(NamedTuple):
    """What a CDR that observes a sequence detector holds between chunks (:func:`mlse_observer_chunk`): the detector's target
    and levels, its decision delay ``depth``, the detector inputs not decided yet (``held``, from UI ``held_start``), the target's
    feedback (a :class:`~linkelf.core.signal.dsp.detection.Dfe` fed the decisions), the first UI seen (``first``, None before any)
    and the next UI handed out (``next_ui``)."""

    taps: np.ndarray
    levels_v: np.ndarray
    depth: int
    held: np.ndarray
    held_start: int
    feedback: object
    first: int | None
    next_ui: int


class MlseObserved(NamedTuple):
    """What the CDR is given of one chunk of a sequence detector (:func:`mlse_observer_chunk`): ``y``, the target's error at the
    cursor, and ``symbols``, the decisions, both for UIs ``first_ui`` on (NaN and -1 where there is no decision yet), and the
    observer's new ``state``."""

    y: np.ndarray
    symbols: np.ndarray
    first_ui: int
    state: MlseObserver


def mlse_observer_new(levels_v, taps, depth) -> MlseObserver:
    """An observer of a sequence detector's decisions for a CDR, at rest.

    Parameters
    ----------
    levels_v : array_like
        The detector's levels at its input, increasing (``h0 * pam_levels(L)``).
    taps : array_like
        Its target's post-cursor taps, relative to the cursor: ``[b1]`` for the target 1 + b1 D.
    depth : int
        Its decision delay in UI: the decision of UI k comes with the input of UI k + ``depth``
        (:func:`~linkelf.core.signal.dsp.viterbi.viterbi_chunk`).

    Returns
    -------
    MlseObserver

    Raises
    ------
    ValueError
        Levels that do not increase, no tap, or a depth below 1.
    """
    from linkelf.core.signal.dsp.detection import dfe_new

    taps = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    if taps.size < 1:
        raise ValueError("a sequence detector's target has at least one post-cursor tap")
    if int(depth) < 1:
        raise ValueError("depth must be positive")
    fb = dfe_new(taps, levels_v)
    return MlseObserver(taps, fb.levels_v, int(depth), np.zeros(0), 0, fb, None, 0)


def mlse_observer_chunk(state: MlseObserver, y, first_ui, symbols) -> MlseObserved:
    """A chunk of a sequence detector, as a clock recovery loop observes it: each decision with its own input, at the UI it is made.

    A sequence detector (:mod:`~linkelf.core.signal.dsp.viterbi`) decides the symbol of UI k only once it has seen the input of
    UI k + ``depth``, and its input is the receiver's signal through its target, 1 + b1 D for the reference receiver of IEEE
    P802.3dj D3.3 178A.1.10 (a draft). A loop reads it as follows:

    - **Alignment.** The inputs are held until their decisions come, and each decision is handed out with its own input, at the UI
      the decision is made: the pair of UI k at UI k + ``depth``. So the loop's detector output for a sample comes ``depth`` UI after
      the sample, a decision delay in the loop (:func:`jitter_transfer`'s ``decision_delay_ui``), and the loop runs at the pace of
      the detector's input: the first ``depth`` UIs carry no decision (NaN and -1, which :func:`cdr_chunk` reads as no detector
      output).
    - **The target's error.** The detector's input holds the target's post-cursors, so a Mueller-Muller detector on it would see
      E[z] = sigma_a^2 (h_1 - h_(-1)) with h_1 near b1 h_0 and pull the phase away from the point the detector's target asks. The
      sample handed out is the input less the target's post-cursors times the decisions before it,
      ``z_k - sum_j b_j levels_v[d_(k-j)]``: the slicer input of a DFE whose taps are the target's (the DFE form of
      :func:`mm_phase_detector`, E[z] = sigma_a^2 (h_1 - b_1 h_0 - h_(-1))). At high SNR a loop on it locks where the DFE receiver's
      loop does, with the extra delay.

    Parameters
    ----------
    state : MlseObserver
    y : array_like
        The detector's input, one sample per UI, for UIs ``first_ui`` on (its output: the block passes its input on).
    first_ui : int
        The UI of ``y[0]``: where the last call ended (the first call may start anywhere).
    symbols : array_like of int
        The decisions the detector made on this chunk, in order: those of the oldest inputs not decided yet.

    Returns
    -------
    MlseObserved
        As many UIs as ``y``, from ``first_ui``: no decision for the first ``depth`` UIs of the stream, then the pair of
        UI k - ``depth`` at UI k.

    Raises
    ------
    ValueError
        A chunk that does not continue the last, or decisions that do not lag their inputs by ``depth`` UI.

    Examples
    --------
    PAM2 through 1 + 0.5 D, decided 2 UI late: the target's error is the symbol's level, each at the UI its decision is made.

    >>> lv = np.array([-1.0, 1.0])
    >>> sent = np.array([1, 0, 0, 1, 1, 0])
    >>> z = lv[sent] + 0.5 * np.r_[0.0, lv[sent[:-1]]]
    >>> r = mlse_observer_chunk(mlse_observer_new(lv, [0.5], 2), z, 0, sent[:4])
    >>> r.first_ui, r.symbols.tolist(), r.y.tolist()
    (0, [-1, -1, 1, 0, 0, 1], [nan, nan, 1.0, -1.0, -1.0, 1.0])
    """
    from linkelf.core.signal.dsp.detection import dfe_chunk

    y = np.asarray(y, dtype=float).ravel()
    d = np.asarray(() if symbols is None else symbols).ravel().astype(np.int64)
    first_ui = int(first_ui)
    if not y.size and not d.size:                                        # a turn with nothing new
        return MlseObserved(np.zeros(0), np.zeros(0, dtype=np.int64), first_ui, state)
    first = first_ui if state.first is None else state.first
    if state.first is not None and first_ui != state.next_ui:
        raise ValueError(f"the detector's input must continue at UI {state.next_ui}, not {first_ui}")
    seen = first_ui - first                                              # UIs of input before this chunk
    undecided = max(0, min(y.size, state.depth - seen))
    if d.size != y.size - undecided:
        raise ValueError(f"{d.size} decisions for {y.size} UIs of input: a detector of depth {state.depth} decides "
                         f"{y.size - undecided} here")
    held = np.r_[state.held, y] if state.held.size else y
    paired = held[: d.size]
    fb = dfe_chunk(state.feedback, paired, known_symbols=d) if d.size else None
    out_y = np.r_[np.full(undecided, np.nan), fb.slicer_in if fb is not None else np.zeros(0)]
    out_s = np.r_[np.full(undecided, -1, dtype=np.int64), d]
    new = state._replace(held=held[d.size:], held_start=(first if state.first is None else state.held_start) + d.size,
                         feedback=fb.state if fb is not None else state.feedback, first=first, next_ui=first_ui + y.size)
    return MlseObserved(out_y, out_s, first_ui, new)


# ------------------------------------------------------------------ linear model

def jitter_transfer(f_hz, f_baud_hz, kp, ki, update_ui, latency_ui=0, decision_delay_ui=0):
    """Jitter transfer of the loop: the sampling phase's response to sinusoidal data jitter, phi / theta.

    Parameters
    ----------
    f_hz : array_like
        Jitter frequencies (below f_baud / (2 update_ui) for a meaningful answer).
    f_baud_hz : float
    kp, ki, update_ui, latency_ui : as :func:`cdr_new`
    decision_delay_ui : int, default 0
        Delay between a sample and the detector output that measures it (an Rx FFE's cursor, plus a sequence detector's
        ``depth`` when the loop reads its decisions, :func:`mlse_observer_chunk`).

    Returns
    -------
    numpy.ndarray
        Complex H(f); 1 - H is the error transfer (the jitter left at the sampling instants).

    Notes
    -----
    Exact for the linearized loop of :func:`cdr_loop` (detector output = phase error times its gain),
    in steady state, for the component of phi_k at the input frequency (omega = 2 pi f / f_baud per
    UI, z = exp(j omega U)). With L the latency and c the decision delay:

    - the interval mean of theta: G_theta = (1/U) sum_{i=1..U} exp(-j omega (i + c));
    - of the held phase: G_phi = (1/U) sum_{i=1..U} exp(j omega U floor((-i - c - L) / U));
    - the loop filter and accumulator: C(z) = (k_p + k_i / (1 - z^-1)) / (1 - z^-1);
    - the update phasor Phi = C G_theta / (1 + C G_phi), and the held phase's component at omega,
      H = Phi (1/U) sum_{k=0..U-1} exp(j omega (U floor((k - L) / U) - k)).

    As omega U -> 0 this tends to the continuous loop (k_p s U T + k_i) / ((s U T)^2 + k_p s U T + k_i)
    (:func:`loop_gains`).

    Examples
    --------
    >>> h = jitter_transfer([1e3, 1e8], 1e10, 0.05, 0.0, 8)     # bandwidth ~10 MHz, first order
    >>> np.abs(h).round(3).tolist()
    [1.0, 0.1]
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    U, L, c = int(update_ui), int(latency_ui), int(decision_delay_ui)
    w = 2 * np.pi * f / float(f_baud_hz)
    i = np.arange(1, U + 1)
    k = np.arange(U)
    g_theta = np.exp(-1j * np.outer(w, i + c)).mean(axis=1)
    g_phi = np.exp(1j * np.outer(w, U * np.floor((-i - c - L) / U))).mean(axis=1)
    g_hold = np.exp(1j * np.outer(w, U * np.floor((k - L) / U) - k)).mean(axis=1)
    zi = np.exp(-1j * w * U)
    with np.errstate(divide="ignore", invalid="ignore"):
        acc = 1 / (1 - zi)
        C = (kp + ki * acc) * acc
        phi = C * g_theta / (1 + C * g_phi)
        h = phi * g_hold
    return np.where(w == 0, 1.0 + 0j, h)


def jitter_transfer_bandwidth(f_baud_hz, kp, ki, update_ui, latency_ui=0, decision_delay_ui=0):
    """The -3 dB frequency of :func:`jitter_transfer` (the highest crossing of 1/sqrt(2), after any peaking).

    Examples
    --------
    The continuous estimate kp f_b / (2 pi U) is 9.95 MHz; the sampled loop (bandwidth 1.6 % of
    its update rate) is 2.5 % wider:

    >>> f = jitter_transfer_bandwidth(1e10, 0.05, 0.0, 8)
    >>> round(f / 1e6, 2)
    10.2
    """
    def g(lf):
        return float(np.abs(jitter_transfer(10.0**lf, f_baud_hz, kp, ki, update_ui, latency_ui,
                                            decision_delay_ui))[0]) - 1 / np.sqrt(2)
    f_max = f_baud_hz / (2 * update_ui)
    grid = np.linspace(np.log10(f_max) - 8, np.log10(f_max), 801)
    v = np.array([g(x) for x in grid])
    idx = np.flatnonzero((v[:-1] > 0) & (v[1:] <= 0))
    if idx.size == 0:
        raise ValueError("no -3 dB crossing below f_baud / (2 update_ui)")
    i = idx[-1]
    return float(10.0 ** optimize.brentq(g, grid[i], grid[i + 1], xtol=1e-12))


def loop_gains(bandwidth_hz, f_baud_hz, update_ui, damping=None):
    """Loop gains ``(kp, ki)`` for a jitter-transfer bandwidth, from the continuous-time design.

    Parameters
    ----------
    bandwidth_hz : float
        Target -3 dB bandwidth of the jitter transfer.
    f_baud_hz : float
    update_ui : int
    damping : float, optional
        None: first order, kp = 2 pi f_bw U / f_baud, ki = 0. Otherwise the damping factor zeta of a
        second-order (type-2) loop, H(s) = (2 zeta w_n s + w_n^2) / (s^2 + 2 zeta w_n s + w_n^2), whose
        -3 dB frequency is w_n sqrt(1 + 2 zeta^2 + sqrt((1 + 2 zeta^2)^2 + 1)); then kp = 2 zeta w_n U T
        and ki = (w_n U T)^2 (T = 1 / f_baud).

    Returns
    -------
    tuple of float

    Notes
    -----
    The design holds while the bandwidth is far below the update rate f_baud / U; check the result
    with :func:`jitter_transfer_bandwidth`, which includes the sampling, averaging and latency.

    Examples
    --------
    >>> kp, ki = loop_gains(10e6, 10e9, 16)
    >>> round(kp, 6), ki
    (0.100531, 0.0)
    >>> kp, ki = loop_gains(1e6, 10e9, 16, damping=1.0)         # 0.16 % of the update rate
    >>> round(jitter_transfer_bandwidth(10e9, kp, ki, 16) / 1e6, 3)
    1.005
    """
    ut = int(update_ui) / float(f_baud_hz)
    if damping is None:
        return 2 * np.pi * float(bandwidth_hz) * ut, 0.0
    z2 = 1 + 2 * float(damping) ** 2
    wn = 2 * np.pi * float(bandwidth_hz) / np.sqrt(z2 + np.sqrt(z2**2 + 1))
    return 2 * float(damping) * wn * ut, (wn * ut) ** 2
