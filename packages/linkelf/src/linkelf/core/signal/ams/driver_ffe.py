"""A transmitter's FFE in its driver, at the system level: an analog FIR of segment groups.

A voltage-mode driver with pre-emphasis is a row of identical segments in parallel at the output pad; each segment drives either the
data or a delayed (or advanced) copy of it, so each tap of the FFE is a group of segments and its weight the group's share of the
whole (the thesis UCB/EECS-2016-178, Ch. 2: the segment law of the shunt-branch driver, Eqs. (2.22) and (2.23), PDF p. 37,
which keeps the termination at every setting; the built driver, 2 taps, the second pre- or post-cursor, and 15 segments, a weight
step of 1/15, PDF p. 40; its measured setting (10 x[n] - 5 x[n-1]) / 15, PDF p. 46). Every segment drives at once, so the weights'
magnitudes add to 1 and the peak output is the driver's swing whatever the taps: the swing the cursor gives up is what the other
taps take. Each tap's path (its flop, its pre-driver buffer) has its own delay, which the design matches but not exactly (the
thesis's three buffer chains sized for equal delays, PDF p. 41), and its own random timing; the taps share the output node and its
pole (the pad's and the ESD's capacitance with the termination: about 4 GHz from 1.3 pF in the thesis's test chip, PDF p. 46).

This is the system level only (of the analog circuits only the TIA's and the CTLE's are modelled), every
analog limit a behavioural parameter; the circuit (the segments' conductances, the decoder's power) is not built. What is here:

- :func:`driver_weights`: the weights the segments realize for the taps asked: as asked (continuous, the default), normalized to the
  peak (the magnitudes adding to 1), or each tap a whole number of the driver's N segments, the main tap taking what the others leave
  (:class:`DriverWeights`);
- :func:`swing_share`: what the taps give up at the same peak, the cursor's share and the low-frequency (DC) share
  (:class:`SwingShare`);
- :func:`shift_on_grid`: a waveform moved by a delay in samples as the transmitter's hold moves an edge (the step's area between two
  samples in proportion), so a fraction of a sample is a linear blend of the two whole-sample shifts;
- :func:`driver_pulse`: a sampled pulse through every tap's path, each tap delayed by its UIs and its own delay error;
- :func:`step_response`: a pulse's step response, what one edge moves;
- :func:`tap_jitter_autocorrelation`: the voltage one tap's own random jitter puts at the decisions, its autocorrelation over UI lags,
  exact under the transmitter's hold (a fraction of a sample splits a step between two samples), by the hold's mode (a driver's
  edges, or whole pulses); :func:`tap_jitter_psd` its density; :func:`transition_power` the size moved, for a first-order density;
- :func:`driver_ffe_basis`: what each tap does at the decision, for the solve (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`);
- :func:`driver_ffe_response`: the analog FIR's response, sum_k c_k exp(-j 2 pi f (k + delta_k) T) over the node's pole, a closed
  form, and :func:`driver_ffe_sampled_response`, what the sampled law of the blocks runs, exactly;
- :func:`pole_sos`: the node's pole discretized as the package's rational filters are (the bilinear transform).

**Jitter, counted once**. The serializer's clock is one: its jitter is the transmitter's stated jitter
(:class:`~linkelf.blocks.transmitter.PamTransmitter`'s ``jitter_rj_ui`` and the rest), which every tap shares, since each tap's flop
retimes its data on that clock's edge. A tap's own jitter here is only what its own flop and buffer add, independent from tap to tap
and from the clock's: given beside the transmitter's, never in its place.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from scipy.signal import fftconvolve
from scipy.special import ndtr

from linkelf.core.operators.filters import allpole_zpk, sos_chunk, zpk_to_sos
from linkelf.core.operators.sampled_filters import sos_response
from linkelf.core.signal.dsp.adapt import pulse_at_phase
from linkelf.core.signal.dsp.basis import FfeBasis, SolvePulse

__all__ = ["DriverWeights", "driver_weights", "SwingShare", "swing_share", "shift_on_grid", "driver_pulse", "step_response",
           "transition_power", "tap_jitter_autocorrelation", "tap_jitter_psd", "driver_ffe_basis", "driver_ffe_response",
           "driver_ffe_sampled_response", "pole_sos", "pole_tail_samples"]


class DriverWeights(NamedTuple):
    """The weights a driver's segments realize (:func:`driver_weights`).

    Attributes
    ----------
    taps : numpy.ndarray
        The weights applied, one per tap.
    codes : numpy.ndarray or None
        Each tap's signed number of segments, with ``segments`` given (their magnitudes add to N); None for continuous weights.
    requested : numpy.ndarray
        The taps asked.
    scale : float
        What the taps asked were multiplied by before any rounding: 1 / sum |c| with the peak normalized, else 1.
    """

    taps: np.ndarray
    codes: np.ndarray | None
    requested: np.ndarray
    scale: float


def driver_weights(taps, *, segments=None, normalize=False) -> DriverWeights:
    """The weights a driver's segments realize for the taps asked.

    Parameters
    ----------
    taps : array_like
        The taps asked, one per UI, the main tap the largest.
    segments : int, optional
        N, the driver's segments: each tap other than the main is the nearest whole number of segments to its share of the
        normalized taps (half away from zero), and the main tap takes the rest, so that every segment drives and the magnitudes
        add to 1 in steps of 1 / N (the thesis UCB/EECS-2016-178, PDF p. 40: 15 segments, a step of about 6.7 %). Implies
        the peak normalized. None: continuous weights.
    normalize : bool, default False
        Normalize the taps to the peak, sum |c| = 1, as a segmented driver's are (every segment drives): the taps asked divided by
        the sum of their magnitudes. False, with no ``segments``: the taps as asked, to the bit.

    Returns
    -------
    DriverWeights

    Raises
    ------
    ValueError
        Taps with no magnitude to normalize, or not finite; ``segments`` not a whole number of 1 or more; taps other than the main
        that take more than N segments between them.

    Examples
    --------
    The thesis's setting, a post-cursor of a third of the cursor on 15 segments:

    >>> w = driver_weights([0.75, -0.375], segments=15)
    >>> w.codes.tolist(), w.taps.tolist()
    ([10, -5], [0.6666666666666666, -0.3333333333333333])
    >>> driver_weights([0.8, -0.2]).taps.tolist(), driver_weights([0.8, -0.4], normalize=True).taps.round(6).tolist()
    ([0.8, -0.2], [0.666667, -0.333333])
    """
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    if segments is None and not normalize:
        return DriverWeights(c, None, c, 1.0)
    total = float(np.sum(np.abs(c)))
    if not (np.isfinite(total) and total > 0):
        raise ValueError(f"the taps {c.tolist()} have no magnitude to normalize to the driver's peak")
    w = c / total
    if segments is None:
        return DriverWeights(w, None, c, 1.0 / total)
    if isinstance(segments, bool) or int(segments) != segments or int(segments) < 1:
        raise ValueError(f"segments is a whole number of 1 or more, not {segments!r}")
    n = int(segments)
    main = int(np.argmax(np.abs(w)))
    k = np.sign(w) * np.floor(np.abs(w) * n + 0.5)
    others = float(np.sum(np.abs(np.delete(k, main))))
    if others > n:
        raise ValueError(f"the taps other than the main take {others:g} of the driver's {n} segments")
    k[main] = (1.0 if w[main] >= 0 else -1.0) * (n - others)
    return DriverWeights(k / n, k.astype(np.int64), c, 1.0 / total)


class SwingShare(NamedTuple):
    """What a driver's taps give up at its peak (:func:`swing_share`).

    Attributes
    ----------
    peak : float
        sum |c|: the largest output over the outer level (1 with the peak normalized).
    main : float
        |c_main| / sum |c|: the cursor's share of the peak.
    dc : float
        |sum c| / sum |c|: a long run's level over the peak.
    main_db, dc_db : float
        The two in dB, 20 log10 (0 dB: nothing given up; -inf for a share of 0).
    """

    peak: float
    main: float
    dc: float
    main_db: float
    dc_db: float


def swing_share(taps) -> SwingShare:
    """What the taps give up at the driver's peak: the cursor's share of it and a long run's (the swing given up to fit the taps).

    Examples
    --------
    >>> s = swing_share([10 / 15, -5 / 15])
    >>> round(s.main, 6), round(s.dc, 6), round(s.main_db, 3), round(s.dc_db, 3)
    (0.666667, 0.333333, -3.522, -9.542)
    """
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    peak = float(np.sum(np.abs(c)))
    if not peak > 0:
        raise ValueError("taps with no magnitude have no peak")
    main = float(np.max(np.abs(c))) / peak
    dc = abs(float(np.sum(c))) / peak
    db = lambda x: 20.0 * math.log10(x) if x > 0 else -math.inf                    # noqa: E731
    return SwingShare(peak, main, dc, db(main), db(dc))


def shift_on_grid(x, shift_samples, size=None) -> np.ndarray:
    """A sampled waveform moved later by ``shift_samples`` (any real number) as the transmitter's hold moves an edge: by the whole
    samples, and a fraction f of the next sample's step, ``(1 - f) x[t - W] + f x[t - W - 1]`` with W the whole part
    (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_chunk`). Zero before the start, cut at ``size`` (default the input's
    length); a move earlier drops the first samples, which a transmitter's pulse holds as its hold's delay.

    Examples
    --------
    >>> shift_on_grid([0.0, 1.0, 1.0, 0.0, 0.0], 1.25).tolist()
    [0.0, 0.0, 0.75, 1.0, 0.25]
    >>> shift_on_grid([0.0, 1.0, 2.0], -1).tolist()
    [1.0, 2.0, 0.0]
    """
    x = np.asarray(x, dtype=float).ravel()
    n = x.size if size is None else int(size)
    s = float(shift_samples)
    whole = math.floor(s)
    frac = s - whole
    out = np.zeros(n)
    for weight, k in ((1.0 - frac, whole), (frac, whole + 1)):
        if weight == 0.0:
            continue
        lo, hi = max(0, k), min(n, x.size + k)
        if hi > lo:
            out[lo:hi] += weight * x[lo - k: hi - k]
    return out


def driver_pulse(pulse, samples_per_ui, taps, delays_ui=None, *, main=0) -> np.ndarray:
    """A sampled pulse through every tap's path: sum_k c_k times the pulse moved by (k - ``main``) UI plus the tap's delay error
    (:func:`shift_on_grid`), the same length, lined up with the main tap as a Tx FFE on a pulse is. With no delay errors it is the
    UI-spaced FIR on the pulse.

    Parameters
    ----------
    pulse : array_like
        One symbol's pulse on the waveform grid.
    samples_per_ui : int
    taps : array_like
        The weights applied (:func:`driver_weights`).
    delays_ui : array_like, optional
        Each tap's delay error in UI, positive later. None: none.
    main : int, default 0
        The tap the result is lined up with.

    Examples
    --------
    >>> driver_pulse([0.0, 1.0, 1.0, 0.0, 0.0, 0.0], 2, [1.0, -0.5], [0.0, 0.25]).tolist()
    [0.0, 1.0, 1.0, -0.25, -0.5, -0.25]
    """
    p = np.asarray(pulse, dtype=float).ravel()
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    d = np.zeros(c.size) if delays_ui is None else np.asarray(delays_ui, dtype=float).ravel()
    m = int(samples_per_ui)
    out = np.zeros(p.size)
    for k, (ck, dk) in enumerate(zip(c, d)):
        if ck:
            out += ck * shift_on_grid(p, (k - int(main)) * m + dk * m)
    return out


def step_response(pulse, samples_per_ui) -> np.ndarray:
    """The step response of a sampled one-UI pulse, the same length: at each sample the pulse there and at every UI before it, the
    response to a level that steps at sample 0 and stays.

    Examples
    --------
    >>> step_response([0.0, 1.0, 1.0, 0.5, 0.0, 0.0], 2).tolist()
    [0.0, 1.0, 1.0, 1.5, 1.0, 1.5]
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    n = -(-p.size // m) * m
    return np.cumsum(np.r_[p, np.zeros(n - p.size)].reshape(-1, m), axis=0).ravel()[: p.size]


def transition_power(levels, mode="edge") -> float:
    """The mean square size one tap's offset moves, per unit weight, for independent equiprobable symbols on ``levels``: in ``"edge"``
    mode (a driver's edges, the transmitter's default) a transition, E[(a_n - a_(n-1))^2] = 2 var(a); in ``"pulse"`` mode (whole
    pulses) a symbol, E[a^2].

    Examples
    --------
    >>> round(transition_power([-1.0, -1 / 3, 1 / 3, 1.0]), 6), round(transition_power([-1.0, -1 / 3, 1 / 3, 1.0], "pulse"), 6)
    (1.111111, 0.555556)
    """
    a = np.asarray(levels, dtype=float).ravel()
    if mode == "edge":
        return float(2.0 * np.var(a))
    if mode != "pulse":
        raise ValueError(f"the hold's mode is 'edge' or 'pulse', not {mode!r}")
    return float(np.mean(a ** 2))


def _lagged(x, y) -> np.ndarray:
    """sum_j x_j y_(j + L) for L = 0 .. n - 1."""
    n = x.size
    return fftconvolve(y, x[::-1])[n - 1: 2 * n - 1] if n > 64 else np.convolve(y, x[::-1])[n - 1: 2 * n - 1]


def tap_jitter_autocorrelation(unit, phase_samples, samples_per_ui, offset_samples, sigma_samples, *, mode="edge", level_var=1.0,
                               level_mean=0.0) -> np.ndarray:
    """The autocorrelation over UI lags of the voltage one tap's own random jitter puts at the decisions, per unit weight, as the
    transmitter's hold moves its edges, beyond first order (the counted once).

    The tap's offsets are Gaussian, white and independent of the symbols. Each of its edges (``"edge"`` mode: each transition, of size
    a_n - a_(n-1); ``"pulse"`` mode: each symbol's whole pulse, of size a_n) is moved from ``offset_samples`` (its skew, in samples) by
    its own draw. A hold moved by a fraction of a sample splits the step's area between two samples
    (:func:`shift_on_grid`), so the move D of the unit response at a decision is linear in the offset between whole samples: its mean
    and second moments are exact, interval by interval, from the normal's truncated moments, as the walk takes the transmitter's own
    random jitter. With the moves' moments mu_j and G_jk at the decision's positions p_j = phase + j M, and the sizes' correlation, the
    error's autocorrelation at lag L is, per unit weight,

    - ``"edge"``: var(a) sum_j (2 G_(j, j+L) - mu_j mu_(j+L-1) - mu_j mu_(j+L+1)) (adjacent transitions share a symbol);
    - ``"pulse"``: var(a) sum_j G_(j, j+L) + mean(a)^2 sum_j (G_(j, j+L) - mu_j mu_(j+L)).

    At lag 0 it is the variance; to first order, for a small offset on a smooth response, the first form is
    2 var(a) sigma^2 sum_j slope_j^2, the step's slope per UI of offset at the decision.

    Parameters
    ----------
    unit : array_like
        The response to one unit edge at sample 0, on the waveform grid: the step response (:func:`step_response`) in ``"edge"`` mode,
        which stays at its last value after its end; the one-UI pulse in ``"pulse"`` mode, 0 after its end. 0 before sample 0.
    phase_samples : float
        The decision's sample on that grid, modulo a UI (read between samples linearly).
    samples_per_ui : int
    offset_samples : float
        The edges' place without jitter, in samples late (the tap's skew times M).
    sigma_samples : float
        The tap's own random jitter, RMS in samples (sigma_UI times M).
    mode : {"edge", "pulse"}, default "edge"
    level_var, level_mean : float
        The symbols' levels' variance and mean (normalized levels: their power and 0).

    Returns
    -------
    numpy.ndarray
        R[L], L = 0, 1, ... (0 past the end); R[0] the variance.

    Examples
    --------
    A step that ramps over two UIs (slope 1/16 per sample at 8 samples per UI), read half a UI into each: each edge's move is linear
    in its offset, -x / 16, so each of the two decisions on the ramp has a second moment sigma^2 / 256, and two transitions sharing a
    symbol (sizes' variance 2 var(a), correlation -var(a)) give R[0] = 4 sigma^2 / 256, R[1] = 2 sigma^2 / 256 at var(a) = 1:

    >>> r = tap_jitter_autocorrelation(np.clip(np.arange(64) / 16, 0, 1), 4.0, 8, 0.0, 0.5)
    >>> (np.round(r[:3] * 1024, 9) + 0.0).tolist()
    [4.0, 2.0, 0.0]
    """
    u = np.asarray(unit, dtype=float).ravel()
    s, s0, m = float(sigma_samples), float(offset_samples), int(samples_per_ui)
    if mode not in ("edge", "pulse"):
        raise ValueError(f"the hold's mode is 'edge' or 'pulse', not {mode!r}")
    if s <= 0 or not u.size:
        return np.zeros(1)
    settled = mode == "edge"
    xs = np.arange(-1.0, u.size + 1.0)
    vs = np.r_[0.0, u, u[-1] if settled else 0.0]

    def read(x):
        return np.interp(x, xs, vs, left=0.0, right=vs[-1])

    reach = abs(s0) + 8 * s + 2
    phase = float(phase_samples) % m
    j = np.arange(math.floor((-reach - phase) / m), math.ceil((u.size + reach - phase) / m) + 1)
    pos = phase + m * j
    k0 = math.floor(s0)
    still = (1 - (s0 - k0)) * read(pos - k0) + (s0 - k0) * read(pos - k0 - 1)
    n = pos.size
    mu, g = np.zeros(n), np.zeros(n)
    for k in range(math.floor(s0 - 8 * s) - 1, math.ceil(s0 + 8 * s) + 1):
        a_, b_ = (k - s0) / s, (k + 1 - s0) / s
        p0 = float(ndtr(b_) - ndtr(a_))
        if p0 < 1e-16:
            continue
        c = s0 - k                                                  # the offset's mean from k, in samples
        pa, pb = math.exp(-a_ * a_ / 2) / math.sqrt(2 * math.pi), math.exp(-b_ * b_ / 2) / math.sqrt(2 * math.pi)
        e1 = c * p0 + s * (pa - pb)                                 # E[y; k <= x < k + 1], y = x - k
        e2 = c * c * p0 + 2 * c * s * (pa - pb) + s * s * (p0 + a_ * pa - b_ * pb)
        lo, hi = read(pos - k), read(pos - k - 1)
        beta = hi - lo
        alpha = lo - still                                          # D = alpha + beta y on the interval
        mu += alpha * p0 + beta * e1
        g += p0 * _lagged(alpha, alpha) + e1 * (_lagged(alpha, beta) + _lagged(beta, alpha)) + e2 * _lagged(beta, beta)
    mm = _lagged(mu, mu)
    if mode == "edge":
        before = np.r_[mm[1] if n > 1 else 0.0, mm[:-1]]            # lag L - 1 (the autocorrelation is even)
        after = np.r_[mm[1:], 0.0]                                  # lag L + 1
        r = float(level_var) * (2 * g - before - after)
    else:
        r = float(level_var) * g + float(level_mean) ** 2 * (g - mm)
    return r


def tap_jitter_psd(autocorrelation, num_ui, f_baud_hz) -> np.ndarray:
    """A UI-rate autocorrelation (:func:`tap_jitter_autocorrelation`) as a two-sided density on ``k f_b / num_ui``, the form of
    :func:`~linkelf.core.analysis.slicer_noise.response_psd`: its integral over the grid is R[0].

    Examples
    --------
    >>> tap_jitter_psd([2.0, 0.5], 4, 1.0).tolist()
    [3.0, 2.0, 1.0, 2.0]
    """
    r = np.asarray(autocorrelation, dtype=float).ravel()
    n = int(num_ui)
    c = np.zeros(n)
    c[0] = r[0]
    lags = np.arange(1, r.size)
    np.add.at(c, lags % n, r[1:])
    np.add.at(c, (-lags) % n, r[1:])
    return np.real(np.fft.fft(c)) / float(f_baud_hz)



def pole_sos(pole_hz, fs_hz) -> np.ndarray:
    """The output node's pole, 1 / (1 + j f / f_p), discretized by the bilinear transform, as the package's rational filters are
    (:func:`~linkelf.core.operators.filters.zpk_to_sos`).

    Raises
    ------
    ValueError
        A pole not between 0 and fs / 2.
    """
    if not 0 < float(pole_hz) < 0.5 * float(fs_hz):
        raise ValueError(f"the node's pole is between 0 and fs / 2 = {0.5 * float(fs_hz):g} Hz, not {pole_hz!r}")
    return zpk_to_sos(allpole_zpk((1.0, 1.0), float(pole_hz)), float(fs_hz))


def pole_tail_samples(pole_hz, fs_hz, tolerance=1e-12) -> int:
    """Samples a pole's response takes to fall to ``tolerance`` of its start: ln(1 / tolerance) time constants."""
    return int(math.ceil(math.log(1.0 / tolerance) * float(fs_hz) / (2.0 * math.pi * float(pole_hz))))


def driver_ffe_basis(pulse: SolvePulse, n_taps, main, *, delays_ui=None, sos=None, tail_samples=0, jitter_rms_ui=None,
                     symbol_power=None, jitter_mode="edge") -> FfeBasis:
    """What each tap of a driver's FFE does at the decision, for the solve (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`).

    Row i is the response at the slicer to tap i alone, per unit weight: the pulse with the driver's FFE taken out (``pulse``,
    :class:`~linkelf.core.signal.dsp.basis.SolvePulse`) through tap i's path, delayed by i UI and its own delay error
    (:func:`shift_on_grid`) and through the node's pole, read UI-spaced at the sampler's phase. The decision is the main tap's.
    The receiver's noise does not pass through a transmitter's taps, so the noise paths are zero; a tap's own jitter is the block's
    own noise at the decision (``own_cov_v2``): c_i^2 times the variance of :func:`tap_jitter_autocorrelation` per unit
    weight, the moves of tap i's step (or whole pulse) as the hold makes them, at its skew, for symbols of power s^2. With no delay
    errors, no pole and no jitter it is the ideal basis written out (:func:`~linkelf.core.signal.dsp.basis.ideal_ffe_basis`), on which
    a solve gives the ideal FIR's taps to rounding.

    Parameters
    ----------
    pulse : SolvePulse
        The pulse at the sampler's input with this FFE bypassed (no taps, no delay errors, no pole), sample 0 the symbol's start.
    n_taps, main : int
        The taps and the main tap's index.
    delays_ui : array_like, optional
        Each tap's delay error in UI. None: none.
    sos : numpy.ndarray, optional
        The node's pole (:func:`pole_sos`) at the pulse's sample rate. None: none.
    tail_samples : int, default 0
        Zeros added after the pulse before the pole, so that its tail is kept (:func:`pole_tail_samples`).
    jitter_rms_ui : float or array_like, optional
        Each tap's own random jitter, RMS in UI. None or 0: none.
    symbol_power : float, optional
        s^2, the symbols' power in normalized levels (:func:`~linkelf.core.signal.dsp.taps.pam_symbol_power`): needed with a tap
        jitter, whose noise is in proportion to it.
    jitter_mode : {"edge", "pulse"}, default "edge"
        The transmitter's hold: its edges moved, or whole pulses (:func:`tap_jitter_autocorrelation`).

    Returns
    -------
    FfeBasis

    Raises
    ------
    ValueError
        A tap jitter with no ``symbol_power``; delay errors not one per tap.

    Examples
    --------
    >>> from linkelf.core.signal.dsp.basis import ideal_ffe_basis
    >>> sp = SolvePulse(np.r_[np.zeros(2), np.ones(4), 0.5 * np.ones(4), np.zeros(6)], 4, 3.0, 5, 1, "linear")
    >>> b = driver_ffe_basis(sp, 2, 0)
    >>> from linkelf.core.signal.dsp.adapt import pulse_at_phase
    >>> ideal = ideal_ffe_basis(pulse_at_phase(sp.pulse_v, 4, 3.0, 5, 1, interp="linear"), 1, 2, 0)
    >>> bool(np.array_equal(b.responses, ideal.responses)), b.decision
    (True, 1)
    """
    n, m = int(n_taps), int(pulse.samples_per_ui)
    d = np.zeros(n) if delays_ui is None else np.asarray(delays_ui, dtype=float).ravel()
    if d.size != n:
        raise ValueError(f"the delay errors are one per tap: {n}, not {d.size}")
    sig = np.zeros(n) if jitter_rms_ui is None else np.broadcast_to(np.asarray(jitter_rms_ui, dtype=float), (n,))
    if np.any(sig) and symbol_power is None:
        raise ValueError("a tap's own jitter is a noise in proportion to the symbols' power: give symbol_power")
    p = np.asarray(pulse.pulse_v, dtype=float).ravel()
    reach = int(math.ceil(float(np.max(np.abs(d))) * m)) + 1 if d.size else 1
    w0 = np.r_[p, np.zeros(n * m + reach + int(tail_samples))]
    if sos is not None:
        w0 = sos_chunk(sos, w0).y
    n_g = int(pulse.n_p) + n - 1
    rows, own = [], np.zeros((n, n))
    for i in range(n):
        wi = shift_on_grid(w0, (i + d[i]) * m)
        rows.append(pulse_at_phase(wi, m, pulse.phase_samples, n_g, pulse.d_p, interp=pulse.interp))
        if sig[i]:
            unit = step_response(w0, m) if jitter_mode == "edge" else w0
            own[i, i] = tap_jitter_autocorrelation(unit, pulse.phase_samples, m, d[i] * m, sig[i] * m, mode=jitter_mode,
                                                   level_var=float(symbol_power))[0]
    return FfeBasis(np.array(rows), int(pulse.d_p) + int(main), np.zeros((n, 1)), own if np.any(sig) else None)


def driver_ffe_response(f_hz, taps, ui_s, *, delays_ui=None, pole_hz=None) -> np.ndarray:
    """The analog FIR of a driver's taps, a closed form: H(f) = sum_k c_k exp(-j 2 pi f (k + delta_k) T) / (1 + j f / f_p), on the
    waveform the taps act on (the hold and the transmitter's edge apart).

    Examples
    --------
    >>> h = driver_ffe_response([0.0, 0.5 / 1e-10], [0.75, -0.25], 1e-10)
    >>> np.round(h.real, 12).tolist()
    [0.5, 1.0]
    """
    f = np.asarray(f_hz, dtype=float)
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    d = np.zeros(c.size) if delays_ui is None else np.asarray(delays_ui, dtype=float).ravel()
    t = (np.arange(c.size) + d) * float(ui_s)
    h = np.exp(-2j * np.pi * f[..., None] * t) @ c
    return h if pole_hz is None else h / (1.0 + 1j * f / float(pole_hz))


def driver_ffe_sampled_response(f_hz, taps, timebase, *, delays_ui=None, sos=None) -> np.ndarray:
    """What the blocks run, exactly: each tap's whole-UI delay and its delay error by the hold's law (:func:`shift_on_grid`: a
    linear blend of the two whole-sample shifts), times the node's discretized pole (``sos``, :func:`pole_sos`), on the grid of
    ``timebase``. It approaches :func:`driver_ffe_response` as the grid is refined against f.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=32)
    >>> f = np.array([1e9, 4e9])
    >>> a = driver_ffe_sampled_response(f, [0.75, -0.25], tb, delays_ui=[0.0, 0.1])
    >>> b = driver_ffe_response(f, [0.75, -0.25], 1e-10, delays_ui=[0.0, 0.1])
    >>> bool(np.max(np.abs(a - b)) < 1e-3)
    True
    """
    f = np.asarray(f_hz, dtype=float)
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    d = np.zeros(c.size) if delays_ui is None else np.asarray(delays_ui, dtype=float).ravel()
    m, dt = int(timebase.samples_per_ui), float(timebase.dt_s)
    h = np.zeros(f.shape, dtype=complex)
    for k, (ck, dk) in enumerate(zip(c, d)):
        s = (k + float(dk)) * m
        whole = math.floor(s)
        frac = s - whole
        z = np.exp(-2j * np.pi * f * dt)
        h = h + ck * z ** whole * ((1.0 - frac) + frac * z)
    return h if sos is None else h * sos_response(sos, f, 1.0 / dt)
