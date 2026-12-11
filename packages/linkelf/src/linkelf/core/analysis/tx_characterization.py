"""Transmitter characterization of IEEE 802.3's electrical PAM4 interfaces: the linear fit to a captured waveform, and the
measurements built on it.

The electrical clauses judge a transmitter from a waveform captured at its test point while it sends a short repeating pattern
(PRBS13Q, or PRBS9Q for some jitter quantities). Every quantity here is a function of that capture, its pattern and the
numbers of the clause, which the caller passes (:mod:`linkelf.profiles.tx_characterization` holds them per clause):

- **The linear fit** (:func:`periodic_linear_fit`): IEEE Std 802.3-2022 85.8.3.3.5, Equations (85-4) to (85-9). The capture
  holds a whole number of repetitions of the pattern, M samples per UI and aligned with its symbols (85.8.3.3.4). The waveform
  is laid out as an M-by-N matrix (one column per UI), the symbols are rotated by the pulse delay D_p and made into a circulant
  matrix, whose first N_p rows with a row of ones are the regressors; the least-squares coefficient matrix holds the pulse
  (its first N_p columns, read column-wise) and an offset per sample of the UI (its last column); the error is the fit less the
  waveform, read column-wise. Because the symbol matrix is circulant, the pattern is taken as periodic: every UI of the capture
  enters the fit. :func:`linkelf.core.signal.dsp.adapt.linear_fit_pulse`, the pulse fit of the adaptation loops, is a plain
  least squares over a non-periodic record with no offset, and stays as it is.
- **Signal levels and linearity** (:func:`mean_signal_levels`, :func:`linearity`): 120D.3.1.2 and 120D.3.1.2.1, Equations
  (120D-3) to (120D-6): the mean of the central samples per symbol, ES1, ES2, R_LM, and ES = (|ES1| + |ES2|) / 2, the inner
  amplitude the fit gives its symbols (120D.3.1.3, 162.9.4.1.1, 179.9.4.2.1; :func:`fit_amplitudes`).
- **Steady-state voltage and peak** (:func:`steady_state`): 120D.3.1.4, 162.9.4.1.2 (Equation (162-5)) and 179.9.4.2.2
  (Equation (179-5)): v_f is the sum of the first M N_v samples of the pulse over M, v_peak their largest, R_peak their ratio.
- **The normalized transmit equalizer coefficients** (:func:`tx_equalizer_coefficients`): 802.3ck-2022 162.9.4.1.1,
  Equations (162-1) to (162-4), and P802.3dj D3.3 179.9.4.2.1, Equations (179-1) to (179-4): the pulse as a sum of the
  preset-1 pulse r(k) shifted by whole UI, by least squares, at the sub-UI phase m that leaves the smallest residual.
- **SNDR** (:func:`low_slope_noise`, :func:`sndr`): 120D.3.1.6, Equation (120D-7), with the exceptions of 162.9.4.6 and
  179.9.4.6 (Equations (179-6) to (179-8): the signal is the sum of the squared pulse samples one UI apart through its peak).
- **Jitter**: the times of the transitions a table names (Table 120D-4 on PRBS13Q, 802.3ck-2022 Table 162-13 on PRBS9Q;
  :class:`TransitionTable`, :func:`locate_transitions`, :func:`transition_times`), read on the clock the reference clock
  recovery unit recovers (:func:`recovered_clock_phase`); then J4u and J_RMS (120D.3.1.8.1), J3u and J3u03 (162.9.4.7) by
  :func:`uncorrelated_jitter`; even-odd jitter (120D.3.1.8.2 with 162.9.4.7's exceptions; :func:`even_odd_jitter`) and EOJ03
  (179.9.4.7.3, Equation (179-13); :func:`eoj03`); JH_RMS and JH4u (179.9.4.7.1 and 179.9.4.7.2, Equations (179-9) to
  (179-12); :func:`slope_extrapolated_rms`, :func:`dual_dirac`, :func:`slope_extrapolated_j4u`).

How a capture's jitter goes through the reference clock recovery unit. The clauses state the unit by a first-order high-pass
jitter filter, a corner of 4 MHz and 20 dB per decade (120D.3.1.3, 162.9.4.1.1, 179.9.4.2.1;
:func:`~linkelf.core.analysis.clock_recovery.reference_cru_transfer`). :func:`recovered_clock_phase` realizes it as a software
loop: at every UI boundary where the symbol changes, from level a to level b, the time the waveform crosses (V_a + V_b) / 2
(the threshold the transition tables use for their transitions) is read by linear interpolation between samples; a
first-order loop follows those times, ``theta += g (t - theta)`` at each crossing with ``g = 1 - exp(-2 pi f_c / (f_baud d))``
and d the crossings per UI (the law of :func:`~linkelf.core.analysis.optical.tdecq.recover_clock`, so its jitter transfer is a
low-pass at the corner), started at the mean of the crossings of its first time constant, and causal. Timing each transition
at its own midpoint, and not every transition at the middle level, keeps the threshold's own offsets (a transition from 1 to
3 crosses the middle level well before its midpoint) out of what the loop follows: they repeat with the pattern, and the loop
would follow their slow part. A transition's time is then the time its threshold is crossed less the recovered clock's phase
just before it: the data's jitter through the error transfer 1 - H(f), so jitter slower than the corner is tracked out and
faster jitter stays. The loop needs some time constants (f_baud / (2 pi f_c) UI) to settle from its start; the measurement
leaves out the capture's first repetitions for that (``skip_repetitions``).

Each transition is looked for around the clock the unit recovers, so that a jitter of several UI that the unit tracks (the
jitter tolerance tests' low-frequency cases: 5 UI peak to peak at 40 kHz) is followed, and only what the unit leaves of it
must stay within the reading's window: the clock recovery's window (half a UI) moves with the loop's phase, from a start found
by correlation where the capture's first transitions may lie far from its boundaries (``reach_ui``), and the tables'
transitions are read within a UI of the recovered clock. While the clock stays on the capture's own grid (within
:data:`ON_GRID_UI` of the nominal boundaries: :attr:`ClockPhase.on_grid`), the capture is read at its boundaries and as it
is, the same crossings and the same levels for every such capture; where the clock moves further, the windows are centred on
it, and the levels and the repetitions' mean are read on the capture read on it (:func:`on_recovered_clock`), as the clauses
capture the waveform on the unit's clock. A transition that the clock does not take within the window (a jitter the unit does
not track, of more than the window) cannot be acquired, and the times are refused (:func:`transition_times`).

A closed eye. Where a transition's crossing is not there to be read (the waveform does not pass the transition's threshold within a
UI of the clock: an eye closed by the channel's loss, or a jitter beyond the window), :func:`transition_times` and
:func:`recovered_clock_phase` raise :class:`NoCrossing`, a ``ValueError`` that names the transitions, so a caller can tell it from
a capture that is not one (a pattern of one symbol, too few repetitions, a clock of another length: plain ``ValueError``) and report
the quantities that need the transitions as not measured (:func:`linkelf.system.tx_characterization.characterize_captures`). The
linear fit, the levels and SNDR need no transition and are read on whatever clock was recovered.

All times are in UI; the waveform in any unit (V for the clauses' limits).

**A sinusoidal jitter's amplitude** (:func:`sinusoidal_jitter`): the peak-to-peak of a jitter of known frequency in a capture,
against the nominal clock and through the reference unit referred back by its error transfer: how the jitter tolerance tests'
sinusoidal jitter is checked at the transmitter's test point (802.3ck-2022 162.9.5.4.2 and 163.9.3.6; P802.3dj D3.3 178.9.3.5.2
and 179.9.5.4.2), which state no method.

Elsewhere: the residual ISI of 120D.3.1.7 (SNR_ISI, with the continuous-time filter of 93A.1.4.3) on the fit's pulse is in
:mod:`linkelf.core.analysis.residual_isi`; the presets, initial conditions, step sizes and coefficient ranges of 162.9.4.1.3 to
162.9.4.1.5 and 179.9.4.2.3 to 179.9.4.2.5, judged on the coefficients :func:`tx_equalizer_coefficients` measures in each state,
are in :mod:`linkelf.core.analysis.tx_equalizer`. The difference quantities of Annex 163A (dv_f, dR_peak, dERL at TP0v and TP5v)
take :func:`steady_state` on the preset-1 fit and are in :mod:`linkelf.core.analysis.fixture_differences`. Not built: the
normalized coefficients of the three-tap equalizer of 120D.3.1.3 (by 92.8.3.5.1, which LinkElf does not cover).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import signal
from scipy.special import ndtri

__all__ = ["PeriodicLinearFit", "SignalLevels", "SteadyState", "TxCoefficients", "LowSlopeNoise", "SndrTerms", "Transition",
           "TransitionTable", "LocatedTransitions", "ClockPhase", "TransitionTimes", "JitterSpread", "EvenOdd", "SlopeFit",
           "DualDirac", "SlopeExtrapolatedJ4u", "J4U_EXCLUDED", "J3U_EXCLUDED", "Q4", "central_sample", "average_repetitions",
           "interpolate_capture", "periodic_linear_fit", "mean_signal_levels", "linearity", "fit_amplitudes", "steady_state",
           "tx_equalizer_coefficients", "low_slope_noise", "sndr", "locate_transitions", "recovered_clock_phase",
           "on_recovered_clock", "transition_times", "uncorrelated_jitter", "even_odd_jitter", "eoj03",
           "slope_extrapolated_rms", "dual_dirac", "slope_extrapolated_j4u", "SinusoidalJitter",
           "sinusoidal_jitter", "ON_GRID_UI", "CaptureClock", "capture_clock", "NoCrossing"]

#: the share of the distribution J4u leaves out, half in each tail: from the 0.005th to the 99.995th percentile (120D.3.1.8.1)
J4U_EXCLUDED = 1e-4
#: the share J3u leaves out: from the 0.05th to the 99.95th percentile (802.3ck-2022 162.9.4.7)
J3U_EXCLUDED = 1e-3
#: Q4 of JH4u, Equation (179-12) (P802.3dj D3.3 179.9.4.7.2: the Q of 5e-5, rounded as the draft gives it)
Q4 = 3.891

#: the condition number above which the fit's normal equations are taken as singular
_COND_MAX = 1e10


class NoCrossing(ValueError):
    """A transition's threshold crossing that a measurement needs is not in the capture: the waveform does not pass the
    threshold within the window around the clock (a closed eye, or a jitter the clock does not follow moving the crossing beyond
    it). Raised by :func:`transition_times` and :func:`recovered_clock_phase`; a ``ValueError``, so a caller that refuses it as
    before still does.

    Attributes
    ----------
    labels : tuple of str
        The transitions of the table not found (empty where no transition of the capture is: no clock to recover).
    every_repetition : tuple of str
        Those of them missing in every repetition read (the eye closed the same way each time).

    Examples
    --------
    >>> e = NoCrossing("no crossing", ("R01",), ("R01",))
    >>> isinstance(e, ValueError), e.labels, e.every_repetition
    (True, ('R01',), ('R01',))
    """

    def __init__(self, message: str, labels=(), every_repetition=()):
        super().__init__(message)
        self.labels = tuple(labels)
        self.every_repetition = tuple(every_repetition)


# ------------------------------------------------------------------ the capture

def _whole(y, m, period, what="waveform"):
    """Repetitions in a capture of ``y.size`` samples, refusing anything but whole repetitions (85.8.3.3.4)."""
    if y.size == 0 or y.size % (m * period):
        raise ValueError(f"the {what} is whole repetitions of the pattern (85.8.3.3.4): a multiple of {m} x {period} = "
                         f"{m * period} samples, not {y.size}")
    if not np.all(np.isfinite(y)):
        raise ValueError(f"the {what} has NaN or infinite samples")
    return y.size // (m * period)


def _m(samples_per_ui) -> int:
    m = int(samples_per_ui)
    if m != samples_per_ui or m < 1:
        raise ValueError(f"samples_per_ui is a positive integer, not {samples_per_ui!r}")
    return m


def _pam4(symbols) -> np.ndarray:
    s = np.asarray(symbols).ravel()
    if s.size == 0 or not np.all(np.isin(s, (0, 1, 2, 3))):
        raise ValueError("symbols are one period of a PAM4 pattern, 0 to 3")
    return s.astype(int)


def central_sample(samples_per_ui) -> int:
    """The index (from 0) of a UI's central sample: the m-th of its M samples, m the integer closest to M / 2 (120D.3.1.2.1).

    For an odd M, M / 2 is halfway between two integers; the larger is taken (LinkElf's choice: the clauses that use it ask
    M of at least 32, which is even, or leave M odd only at 7 and above, where either is near the centre).

    Examples
    --------
    >>> central_sample(32), central_sample(7), central_sample(2)
    (15, 3, 0)
    """
    m = _m(samples_per_ui)
    return int(np.floor(m / 2 + 0.5)) - 1


def average_repetitions(waveform, samples_per_ui, period) -> np.ndarray:
    """The mean of a capture's repetitions of the pattern: one period, ``period M`` samples.

    85.8.3.3.4 recommends averaging several captures; a capture of whole repetitions averaged this way is one period of the
    pattern with the noise and the jitter that do not repeat with it reduced by the number of repetitions.

    Examples
    --------
    >>> average_repetitions([1.0, 3.0, 3.0, 5.0], 1, 2).tolist()
    [2.0, 4.0]
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m, n = _m(samples_per_ui), int(period)
    k = _whole(y, m, n)
    return y.reshape(k, n * m).mean(axis=0)


def interpolate_capture(waveform, samples_per_ui, to_samples_per_ui) -> np.ndarray:
    """A capture of whole repetitions at another number of samples per UI, by Fourier (band-limited, periodic) interpolation.

    802.3ck-2022 162.9.4.1.1 and P802.3dj D3.3 179.9.4.2.1 ask M of at least 32 for the fit and allow the captured waveform to be
    interpolated to reach it. A capture of whole repetitions is one period of a periodic signal, so the Fourier series through
    its samples is the interpolation; it is exact for a waveform with no content at or above half the sample rate.

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern (the length must be a multiple of ``samples_per_ui``).
    samples_per_ui, to_samples_per_ui : int

    Returns
    -------
    numpy.ndarray
        ``waveform.size / samples_per_ui * to_samples_per_ui`` samples; the waveform itself when the two are equal.

    Examples
    --------
    >>> t = np.arange(64) / 8                                         # 8 UI at 8 samples per UI
    >>> y = np.cos(2 * np.pi * t / 8)
    >>> z = interpolate_capture(y, 8, 32)
    >>> bool(np.allclose(z, np.cos(2 * np.pi * (np.arange(256) / 32) / 8)))
    True
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m, to = _m(samples_per_ui), _m(to_samples_per_ui)
    if y.size == 0 or y.size % m:
        raise ValueError(f"the waveform is whole UI: a multiple of {m} samples, not {y.size}")
    if to == m:
        return y.copy()
    return signal.resample(y, y.size // m * to)


# ------------------------------------------------------------------ the linear fit (85.8.3.3.5)

class PeriodicLinearFit(NamedTuple):
    """The linear fit of 85.8.3.3.5 (:func:`periodic_linear_fit`).

    ``pulse``: p(k), k = 1 to M N_p (index 0 is p(1)), the first N_p columns of P read column-wise (Equation (85-9));
    ``offset``: the last column of P, the fit's constant term at each of the M samples of the UI; ``error``: e(k), k = 1 to
    M N, the matrix E = P X_1 - Y of Equation (85-8) read column-wise (the fit less the waveform, over every repetition);
    ``samples_per_ui``, ``n_p``, ``d_p``; ``repetitions``: the pattern's repetitions in the capture.
    """

    pulse: np.ndarray
    offset: np.ndarray
    error: np.ndarray
    samples_per_ui: int
    n_p: int
    d_p: int
    repetitions: int

    @property
    def sigma_e(self) -> float:
        """The standard deviation of e(k), sigma_e of 120D.3.1.6."""
        return float(np.std(self.error))


def periodic_linear_fit(waveform, symbols, samples_per_ui, n_p, d_p, *, min_samples_per_ui=7) -> PeriodicLinearFit:
    """The linear fit to a captured waveform of IEEE Std 802.3-2022 85.8.3.3.5: pulse, offset and error.

    With y(k) the capture and x(n) its symbols' amplitudes, both over N UI of whole repetitions:

    - Y is the M-by-N matrix of the waveform, column n the M samples of UI n (Equation (85-4));
    - x_r is x rotated by D_p, x_r(n) = x(n + D_p) cyclically (Equation (85-5));
    - X is the N-by-N circulant of x_r, row j being x_r delayed by j - 1 UI cyclically (Equation (85-6)); X_1 is its first
      N_p rows with a row of N ones under them;
    - P = Y X_1^T (X_1 X_1^T)^-1 is the M-by-(N_p + 1) coefficient matrix (Equation (85-7)), E = P X_1 - Y the error
      (Equation (85-8)), and P_1, the first N_p columns of P, holds the pulse (Equation (85-9)); both are read column-wise.

    So the model is y(n M + i) = sum_j p(j M + i) x(n + D_p - j) + c(i), cyclically in n: the pulse's UI j = D_p is the symbol's
    own UI, the first D_p UI of the pulse come before it. Since X is circulant and the pattern repeats, X_1 X_1^T and Y X_1^T are
    circular correlations; they are computed by FFT, and over K repetitions they are K times those of one period with the
    repetitions' mean, so P is the fit to the mean of the repetitions. The error is over every repetition.

    Parameters
    ----------
    waveform : array_like
        The capture: a whole number of repetitions of the pattern, M samples per UI, sample 0 the first of the pattern's first
        UI (85.8.3.3.4).
    symbols : array_like
        One period of the pattern's symbol amplitudes x(n) (for the electrical PAM4 clauses -1, -ES, ES, 1 for the symbols
        0 to 3: :func:`fit_amplitudes`); the pulse is per unit of these.
    samples_per_ui : int
        M.
    n_p, d_p : int
        The linear fit pulse length N_p and delay D_p, in UI, 0 <= D_p < N_p.
    min_samples_per_ui : int, default 7
        The least M accepted: 7 in 85.8.3.3.4; the clauses that ask for more (32 in 162.9.4.1.1 and 179.9.4.2.1) pass theirs,
        and a capture with fewer is interpolated first (:func:`interpolate_capture`).

    Returns
    -------
    PeriodicLinearFit

    Raises
    ------
    ValueError
        M below ``min_samples_per_ui``; a capture that is not whole repetitions of the pattern; D_p outside 0 to N_p - 1; a
        pattern shorter than N_p + 1 UI; symbols that do not tell the pulse's UIs and the offset apart (a singular fit).

    Examples
    --------
    A pulse of two samples per UI over three UI, an offset, and a short pattern:

    >>> x = np.array([1.0, -1, -1, 1, 1, 1, -1, 1, -1, -1, -1, 1, 1, -1, 1])
    >>> p = np.array([0.0, 0.1, 0.6, 1.0, 0.4, 0.2])                   # p(1) to p(6): UI 0, 1, 2 of the pulse, 2 samples each
    >>> y = np.zeros((15, 2))
    >>> for n in range(15):
    ...     for j in range(3):
    ...         y[n] += p[2 * j: 2 * j + 2] * x[(n + 1 - j) % 15]       # D_p = 1
    >>> fit = periodic_linear_fit((y + 0.05).ravel(), x, 2, 3, 1, min_samples_per_ui=2)
    >>> fit.pulse.round(12).tolist(), fit.offset.round(12).tolist(), bool(np.abs(fit.error).max() < 1e-12)
    ([0.0, 0.1, 0.6, 1.0, 0.4, 0.2], [0.05, 0.05], True)
    """
    y = np.asarray(waveform, dtype=float).ravel()
    x = np.asarray(symbols, dtype=float).ravel()
    m, n_p, d_p = _m(samples_per_ui), int(n_p), int(d_p)
    if m < int(min_samples_per_ui):
        raise ValueError(f"M = {m} samples per UI is below the least the clause asks ({int(min_samples_per_ui)}; 7 in 85.8.3.3.4, "
                         "32 in 162.9.4.1.1 and 179.9.4.2.1): interpolate the capture first (interpolate_capture)")
    if n_p < 1 or not 0 <= d_p < n_p:
        raise ValueError(f"N_p is at least 1 and 0 <= D_p < N_p; not N_p = {n_p}, D_p = {d_p}")
    big_n = x.size
    if not np.all(np.isfinite(x)):
        raise ValueError("the symbols' amplitudes are finite numbers")
    if big_n < n_p + 1:
        raise ValueError(f"a pattern of {big_n} UI is too short for a fit of N_p = {n_p} UI with its offset: it needs at least "
                         f"N_p + 1 = {n_p + 1}")
    k = _whole(y, m, big_n)
    reps = y.reshape(k, big_n, m)                     # repetition, UI n, sample i: Y[i, n] of each repetition
    mean = reps.mean(axis=0)                          # (N, M)
    xr = np.roll(x, -d_p)                             # x_r(n) = x(n + D_p), Equation (85-5)
    fx = np.fft.rfft(xr)
    auto = np.fft.irfft(fx * np.conj(fx), n=big_n)    # sum_n x_r(n) x_r(n + d)
    lags = np.abs(np.arange(n_p)[:, None] - np.arange(n_p)[None, :])
    gram = np.empty((n_p + 1, n_p + 1))
    gram[:n_p, :n_p] = auto[lags]                     # X_1 X_1^T: rows of a circulant correlate by their lag
    gram[:n_p, n_p] = gram[n_p, :n_p] = xr.sum()      # each row of X sums to sum(x); the row of ones
    gram[n_p, n_p] = big_n
    if not np.all(np.isfinite(gram)) or np.linalg.cond(gram) > _COND_MAX:
        raise ValueError("the symbols do not tell the pulse's UIs and the offset apart (X_1 X_1^T is singular)")
    # Y X_1^T: column j < N_p is sum_n Y[i, n] x_r(n - j), a circular cross-correlation; the last, the sum over n
    cross = np.fft.irfft(np.fft.rfft(mean, axis=0) * np.conj(fx)[:, None], n=big_n, axis=0)[:n_p]     # (N_p, M)
    rhs = np.vstack([cross, mean.sum(axis=0)[None, :]])                                                # (N_p + 1, M)
    coef = np.linalg.solve(gram, rhs)                 # P^T, Equation (85-7)
    p1, offset = coef[:n_p], coef[n_p]                # P_1^T (N_p, M) and the offset (M,)
    pulse = p1.ravel()                                # P_1 read column-wise: p(j M + i) = P_1[i, j]
    padded = np.zeros((big_n, m))
    padded[:n_p] = p1
    model = np.fft.irfft(np.fft.rfft(padded, axis=0) * fx[:, None], n=big_n, axis=0) + offset[None, :]   # (P X_1)^T
    error = (model[None, :, :] - reps).ravel()        # E = P X_1 - Y, read column-wise, every repetition
    return PeriodicLinearFit(pulse, offset, error, m, n_p, d_p, k)


# ------------------------------------------------------------------ levels and linearity (120D.3.1.2)

class SignalLevels(NamedTuple):
    """Equations (120D-3) to (120D-6): ``levels`` V0 to V3, ``v_mid``, ``es1``, ``es2``, ``rlm`` (R_LM), and ``es``, the fit's
    inner amplitude (|ES1| + |ES2|) / 2 (120D.3.1.3, 162.9.4.1.1, 179.9.4.2.1)."""

    levels: np.ndarray
    v_mid: float
    es1: float
    es2: float
    rlm: float
    es: float


def mean_signal_levels(waveform, samples_per_ui, symbols, *, clock=None) -> np.ndarray:
    """V0 to V3 of 120D.3.1.2.1: the mean of each UI's central sample over the UIs of each PAM4 symbol.

    With a recovered clock (:func:`recovered_clock_phase`) that moves more than :data:`ON_GRID_UI` from the nominal boundaries
    (a jitter the reference unit tracks: a UI's central sample is then near an edge, or past it in another symbol), the levels
    are read on the capture read on that clock (:func:`on_recovered_clock`), as the clauses capture it (162.9.4.1.1,
    179.9.4.2.1); while the clock stays on the capture's grid (:attr:`ClockPhase.on_grid`), on the capture as it is.

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern, M samples per UI, aligned with the symbols (85.8.3.3.4).
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, symbols 0 to 3.
    clock : ClockPhase or array_like, optional
        The recovered clock, or its phase per UI.

    Returns
    -------
    numpy.ndarray
        V0, V1, V2, V3.

    Raises
    ------
    ValueError
        A capture that is not whole repetitions; a pattern without one of the four symbols; a clock of another length.

    Examples
    --------
    >>> s = np.array([0, 1, 2, 3, 3, 1])
    >>> mean_signal_levels(np.repeat([-0.9, -0.3, 0.32, 1.0, 1.0, -0.3], 4), 4, s).tolist()
    [-0.9, -0.3, 0.32, 1.0]
    >>> late = np.roll(np.repeat([-0.9, -0.3, 0.32, 1.0, 1.0, -0.3], 4), 8)      # 2 UI late
    >>> mean_signal_levels(late, 4, s, clock=np.full(6, 2.0)).tolist()
    [-0.9, -0.3, 0.32, 1.0]
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    _whole(y, m, s.size)
    if clock is not None:
        ph = np.asarray(clock.phase if isinstance(clock, ClockPhase) else clock, dtype=float).ravel()
        if ph.size * m != y.size:
            raise ValueError(f"the clock gives {ph.size} UI, the capture has {y.size // m}")
        if not _on_grid(ph):
            y = on_recovered_clock(y, m, ph)
    centre = y.reshape(-1, m)[:, central_sample(m)]
    sym = np.resize(s, centre.size)
    missing = [v for v in range(4) if not np.any(sym == v)]
    if missing:
        raise ValueError(f"the pattern has no symbol {missing}: no mean level for it")
    return np.array([centre[sym == v].mean() for v in range(4)])


def linearity(levels) -> SignalLevels:
    """ES1, ES2 and the level separation mismatch ratio R_LM from V0 to V3 (120D.3.1.2, Equations (120D-3) to (120D-6)).

    V_mid = (V0 + V3) / 2; ES1 = (V1 - V_mid) / (V0 - V_mid); ES2 = (V2 - V_mid) / (V3 - V_mid);
    R_LM = min(3 ES1, 3 ES2, 2 - 3 ES1, 2 - 3 ES2). Equally spaced levels give ES1 = ES2 = 1/3 and R_LM = 1.

    Examples
    --------
    >>> lin = linearity([-1.0, -0.3, 0.3, 1.0])
    >>> round(lin.es1, 6), round(lin.es2, 6), round(lin.rlm, 6), round(lin.es, 6)
    (0.3, 0.3, 0.9, 0.3)
    """
    v = np.asarray(levels, dtype=float).ravel()
    if v.size != 4 or not np.all(np.isfinite(v)):
        raise ValueError("levels are V0, V1, V2, V3")
    if v[3] == v[0]:
        raise ValueError("V0 equals V3: no swing to normalize by")
    v_mid = 0.5 * (v[0] + v[3])
    es1 = (v[1] - v_mid) / (v[0] - v_mid)
    es2 = (v[2] - v_mid) / (v[3] - v_mid)
    rlm = min(3 * es1, 3 * es2, 2 - 3 * es1, 2 - 3 * es2)
    return SignalLevels(v, float(v_mid), float(es1), float(es2), float(rlm), float(0.5 * (abs(es1) + abs(es2))))


def fit_amplitudes(symbols, es) -> np.ndarray:
    """The amplitudes the fit gives PAM4 symbols 0 to 3: -1, -ES, ES, 1 (120D.3.1.3, 162.9.4.1.1, 179.9.4.2.1).

    Examples
    --------
    >>> fit_amplitudes([0, 1, 2, 3, 2], 0.32).tolist()
    [-1.0, -0.32, 0.32, 1.0, 0.32]
    """
    return np.array([-1.0, -float(es), float(es), 1.0])[_pam4(symbols)]


# ------------------------------------------------------------------ steady state and peak (120D.3.1.4, 162.9.4.1.2, 179.9.4.2.2)

class SteadyState(NamedTuple):
    """``vf`` (V), ``vpeak`` (V), ``rpeak`` = vpeak / vf (Equations (162-5), (179-5)), from the first ``n_v`` UI of the pulse."""

    vf: float
    vpeak: float
    rpeak: float
    n_v: int


def steady_state(pulse, samples_per_ui, n_v) -> SteadyState:
    """The steady-state voltage v_f, the pulse peak v_peak and their ratio R_peak of a linear fit pulse.

    v_f is the sum of p(1) to p(M N_v) over M, the response to a long run of one symbol; v_peak is the largest of those
    samples (120D.3.1.4 with N_v = 13; 802.3ck-2022 162.9.4.1.2 with N_v = 200; P802.3dj D3.3 179.9.4.2.2 with N_v = 400).
    R_peak = v_peak / v_f (Equations (162-5), (179-5)). The clauses take them from the pulse at preset 1 (no equalization).

    Raises
    ------
    ValueError
        N_v longer than the pulse, or not positive.

    Examples
    --------
    >>> p = np.r_[np.zeros(4), np.full(4, 0.5), np.full(4, 0.25), np.zeros(4)]   # 4 samples per UI
    >>> s = steady_state(p, 4, 4)
    >>> s.vf, s.vpeak, s.rpeak
    (0.75, 0.5, 0.6666666666666666)
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m, n_v = _m(samples_per_ui), int(n_v)
    if n_v < 1 or n_v * m > p.size:
        raise ValueError(f"N_v = {n_v} UI must be at least 1 and within the pulse's {p.size // m} UI")
    seg = p[: n_v * m]
    vf = float(seg.sum() / m)
    vpeak = float(seg.max())
    return SteadyState(vf, vpeak, vpeak / vf if vf != 0 else float("nan"), n_v)


# ------------------------------------------------------------------ normalized coefficients (162-1 to 162-4, 179-1 to 179-4)

class TxCoefficients(NamedTuple):
    """The normalized transmit equalizer coefficients (:func:`tx_equalizer_coefficients`): ``coefficients`` c(i) for ``taps``
    i (c(-3) to c(1) for the five-tap equalizers), at the ``phase`` m (samples) that minimizes ``residual`` epsilon^2(m)
    (Equation (162-4)); ``residuals`` per phase, for ``phases``."""

    coefficients: np.ndarray
    taps: tuple
    phase: int
    residual: float
    residuals: np.ndarray
    phases: np.ndarray


def tx_equalizer_coefficients(pulse, reference, samples_per_ui, *, taps=(-3, 1)) -> TxCoefficients:
    """The normalized transmit equalizer coefficients of a linear fit pulse, against the preset-1 pulse r(k).

    802.3ck-2022 162.9.4.1.1 and P802.3dj D3.3 179.9.4.2.1: for each phase m from -M/2 to M/2 - 1 (M even) or -(M - 1)/2 to
    (M - 1)/2 (M odd), R_m is the M N_p-by-(number of taps) matrix whose column for tap i holds r(m + j - M i) at row j,
    zero where that index leaves 1 to M N_p (Equations (162-1), (179-1)); the coefficients are the least-squares solution
    (R_m^T R_m)^-1 R_m^T p (Equations (162-2), (179-2)); the pulse rebuilt from them is R_m c_m (Equations (162-3), (179-3)),
    and epsilon^2(m) is the sum of the squared differences (Equations (162-4), (179-4)). The coefficients are those of the m
    with the least epsilon^2(m) (the first in a tie).

    Parameters
    ----------
    pulse : array_like
        p(k), k = 1 to M N_p, the linear fit pulse at the setting measured.
    reference : array_like
        r(k), the linear fit pulse at preset 1, as long as ``pulse``.
    samples_per_ui : int
    taps : (int, int), default (-3, 1)
        The first and last tap i, both included: the five-tap equalizer c(-3) to c(1) of Clauses 162, 163, 178 and 179.

    Returns
    -------
    TxCoefficients

    Examples
    --------
    A pulse made of the reference by known taps is given back its taps:

    >>> m = 4
    >>> r = np.exp(-0.5 * ((np.arange(40 * m) - 6.5 * m) / (0.6 * m)) ** 2)
    >>> c = [0.02, 0.05, -0.15, 0.7, -0.1]
    >>> p = sum(ci * np.roll(r, m * i) for ci, i in zip(c, range(-3, 2)))
    >>> got = tx_equalizer_coefficients(p, r, m)
    >>> got.coefficients.round(9).tolist(), got.phase
    ([0.02, 0.05, -0.15, 0.7, -0.1], 0)
    """
    p = np.asarray(pulse, dtype=float).ravel()
    r = np.asarray(reference, dtype=float).ravel()
    m = _m(samples_per_ui)
    if p.size != r.size or p.size == 0 or p.size % m:
        raise ValueError(f"pulse and reference are each M N_p samples, the same length; not {p.size} and {r.size}")
    lo, hi = (int(t) for t in taps)
    if lo > hi:
        raise ValueError(f"taps are (first, last) with first <= last, not {taps}")
    tap = np.arange(lo, hi + 1)
    phases = np.arange(-(m // 2), m // 2) if m % 2 == 0 else np.arange(-((m - 1) // 2), (m - 1) // 2 + 1)
    j = np.arange(p.size)
    best = None
    residuals = np.empty(phases.size)
    for a, ph in enumerate(phases):
        idx = ph + j[:, None] - m * tap[None, :]                  # r(m + j - M i) at 0-based j, as r[index - 1] 1-based
        inside = (idx >= 0) & (idx < r.size)
        rm = np.where(inside, r[np.clip(idx, 0, r.size - 1)], 0.0)
        c, *_ = np.linalg.lstsq(rm, p, rcond=None)
        e = float(np.sum((p - rm @ c) ** 2))
        residuals[a] = e
        if best is None or e < best[2]:
            best = (c, int(ph), e)
    return TxCoefficients(best[0], tuple(int(t) for t in tap), best[1], best[2], residuals, phases)


# ------------------------------------------------------------------ SNDR (120D.3.1.6, 162.9.4.6, 179.9.4.6)

class LowSlopeNoise(NamedTuple):
    """sigma_n of 120D.3.1.6 (:func:`low_slope_noise`): ``sigma_n`` the mean of ``per_level`` (the RMS deviation at the point
    of each symbol's run, symbols 0 to 3); ``points``: those points, as sample indices into one period; ``runs``: the UI where
    each run starts; ``repetitions``: the samples behind each RMS."""

    sigma_n: float
    per_level: np.ndarray
    points: np.ndarray
    runs: np.ndarray
    repetitions: int


def _first_run(s, value, length):
    """The first UI (cyclically) that starts a run of at least ``length`` symbols ``value``, or -1."""
    n = s.size
    eq = np.r_[s, s[: length - 1]] == value
    hit = np.convolve(eq.astype(int), np.ones(length, dtype=int), "valid") == length
    starts = np.flatnonzero(hit[:n])
    if starts.size == 0:
        return -1
    # the start of the whole run that holds the first window
    i = int(starts[0])
    while s[(i - 1) % n] == value and i > starts[0] - n:
        i -= 1
    return i % n


def low_slope_noise(waveform, samples_per_ui, symbols, *, min_run=6) -> LowSlopeNoise:
    """sigma_n of 120D.3.1.6: the noise at a fixed low-slope point in a run of identical symbols, one run per level, averaged.

    For each PAM4 level, the first run of at least ``min_run`` identical symbols of the pattern (PRBS13Q holds one for each
    level); in it, the sample of one period where the mean of the repetitions changes least (the smallest central difference)
    among the samples of the run's second half (LinkElf's choice of the point the clause leaves to the measurer: late in the
    run, where the response has settled). The RMS deviation of the repetitions' samples at that point from their mean is that
    level's measurement; sigma_n is the mean of the four (the clause averages the four measurements).

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern (at least two: the deviation is across them), aligned with the symbols.
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, 0 to 3.
    min_run : int, default 6
        The shortest run used (120D.3.1.6: at least 6).

    Raises
    ------
    ValueError
        Fewer than two repetitions; a level with no run of ``min_run`` symbols.

    Examples
    --------
    >>> s = np.array([0] * 6 + [1] * 6 + [2] * 6 + [3] * 6)
    >>> rng = np.random.default_rng(1)
    >>> y = np.tile(np.repeat(s / 3.0, 8), 400) + rng.normal(0, 0.01, 400 * 24 * 8)
    >>> round(low_slope_noise(y, 8, s).sigma_n, 3)
    0.01
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    k = _whole(y, m, s.size)
    if k < 2:
        raise ValueError("sigma_n is the deviation across repetitions: the capture needs at least two")
    reps = y.reshape(k, s.size * m)
    mean = reps.mean(axis=0)
    slope = np.abs(np.roll(mean, -1) - np.roll(mean, 1))
    per, points, runs = np.empty(4), np.empty(4, dtype=int), np.empty(4, dtype=int)
    for v in range(4):
        start = _first_run(s, v, int(min_run))
        if start < 0:
            raise ValueError(f"the pattern has no run of {int(min_run)} symbols {v}: no low-slope point for that level")
        length = 0
        while length < s.size and s[(start + length) % s.size] == v:
            length += 1
        first_ui = start + length // 2
        cand = (np.arange(first_ui * m, (start + length) * m)) % (s.size * m)
        pt = int(cand[np.argmin(slope[cand])])
        per[v] = float(np.sqrt(np.mean((reps[:, pt] - reps[:, pt].mean()) ** 2)))
        points[v], runs[v] = pt, start
    return LowSlopeNoise(float(per.mean()), per, points, runs, k)


class SndrTerms(NamedTuple):
    """SNDR (:func:`sndr`): ``sndr_db``, ``signal`` (p_max^2, or P_signal of Equation (179-7)), ``sigma_e``, ``sigma_n``,
    ``form`` ("peak" or "cursors")."""

    sndr_db: float
    signal: float
    sigma_e: float
    sigma_n: float
    form: str


def sndr(fit: PeriodicLinearFit, sigma_n, *, form="peak") -> SndrTerms:
    """The signal-to-noise-and-distortion ratio of a transmitter.

    ``form="peak"``: 120D.3.1.6, Equation (120D-7), which 802.3ck-2022 162.9.4.6 takes: SNDR = 10 log10(p_max^2 /
    (sigma_e^2 + sigma_n^2)), p_max the largest sample of the pulse, sigma_e the standard deviation of the fit's error.
    ``form="cursors"``: P802.3dj D3.3 179.9.4.6, Equations (179-6) to (179-8): the signal is P_signal, the sum of p(M i + m0)^2
    for i = 0 to N_p - 1, m0 the sampling phase of the pulse's peak (m0 = 1 + (k_peak - 1) mod M).

    Parameters
    ----------
    fit : PeriodicLinearFit
    sigma_n : float
        sigma_n (:func:`low_slope_noise`).
    form : {"peak", "cursors"}

    Examples
    --------
    >>> f = PeriodicLinearFit(np.r_[0.0, 0.2, 1.0, 0.6, 0.1, 0.0], np.zeros(2), np.array([0.01, -0.01]), 2, 3, 1, 1)
    >>> round(sndr(f, 0.0).sndr_db, 6), round(sndr(f, 0.0, form="cursors").signal, 6)
    (40.0, 1.01)
    """
    if form not in ("peak", "cursors"):
        raise ValueError(f"form is 'peak' (Equation (120D-7)) or 'cursors' (Equations (179-6) to (179-8)), not {form!r}")
    p = np.asarray(fit.pulse, dtype=float)
    if form == "peak":
        sig = float(p.max()) ** 2
    else:
        m0 = int(np.argmax(p)) % fit.samples_per_ui
        sig = float(np.sum(p[m0:: fit.samples_per_ui][: fit.n_p] ** 2))
    se, sn = fit.sigma_e, float(sigma_n)
    if not sn >= 0:
        raise ValueError("sigma_n is a non-negative RMS")
    den = se ** 2 + sn ** 2
    return SndrTerms(float(10 * np.log10(sig / den)) if den > 0 else float("inf"), sig, se, sn, form)


# ------------------------------------------------------------------ transitions (Table 120D-4, Table 162-13)

class Transition(NamedTuple):
    """One row of a transition table: ``label`` (R03, F30, ...); ``symbols``, the row's Gray-coded symbols from its first to its
    last, as one string; ``first``, ``begins``, ``ends``, ``last``, the table's indices (from 1 at the reference run's first
    symbol, cyclic in the pattern); ``levels`` (a, b), the threshold being (V_a + V_b) / 2."""

    label: str
    symbols: str
    first: int
    begins: int
    ends: int
    last: int
    levels: tuple


class TransitionTable(NamedTuple):
    """A table of transitions for the jitter measurements: ``name`` (e.g. "IEEE Std 802.3-2022 Table 120D-4"), ``pattern``
    ("PRBS13Q"), ``reference`` (symbol, run length): the run the indices count from, ``rows`` (:class:`Transition`)."""

    name: str
    pattern: str
    reference: tuple
    rows: tuple


class LocatedTransitions(NamedTuple):
    """Where a table's transitions sit in a pattern: ``labels``; ``boundary``, the UI (from 0, in one period) that each
    transition ends in, its time being that UI's start; ``rising``; ``levels`` (a, b) per row; ``reference``, the UI of the
    reference run's first symbol."""

    labels: tuple
    boundary: np.ndarray
    rising: np.ndarray
    levels: tuple
    reference: int


def locate_transitions(symbols, table: TransitionTable) -> LocatedTransitions:
    """The UIs of a transition table's rows in one period of a pattern, each row checked against the pattern's symbols.

    The table's indices count from 1 at the first symbol of its reference, a run of exactly ``reference[1]`` symbols
    ``reference[0]`` (seven 3s in PRBS13Q for Table 120D-4, five 3s in PRBS9Q for Table 162-13), cyclically: a row may wrap past
    the period's end. Every row's symbols, from its first index to its last, must be the pattern's.

    Raises
    ------
    ValueError
        No reference run, or more than one; a row whose symbols are not the pattern's there (the table belongs to another
        pattern, or the pattern is not the one the table names); a row that is not a transition between its levels.

    Examples
    --------
    >>> t = TransitionTable("toy", "toy", (3, 3), (Transition("R03", "0033", 5, 6, 7, 8, (0, 3)),))
    >>> loc = locate_transitions([1, 3, 3, 3, 2, 0, 0, 3, 3, 1], t)
    >>> loc.reference, loc.boundary.tolist(), loc.rising.tolist()
    (1, [7], [True])
    """
    s = _pam4(symbols)
    n = s.size
    ref_sym, ref_run = (int(v) for v in table.reference)
    starts = [i for i in range(n) if all(s[(i + k) % n] == ref_sym for k in range(ref_run))
              and s[(i - 1) % n] != ref_sym and s[(i + ref_run) % n] != ref_sym]
    if len(starts) != 1:
        raise ValueError(f"{table.name}: the pattern has {len(starts)} runs of exactly {ref_run} symbols {ref_sym}, not one: "
                         f"it is not the table's {table.pattern}")
    ref = starts[0]
    bounds, rising, labels, levels = [], [], [], []
    for row in table.rows:
        length = (int(row.last) - int(row.first)) % n + 1
        got = "".join(str(s[(ref + int(row.first) - 1 + k) % n]) for k in range(length))
        if got != row.symbols:
            raise ValueError(f"{table.name}, {row.label}: the pattern has {got} at indices {row.first} to {row.last}, the table "
                             f"{row.symbols}: it is not the table's {table.pattern}")
        b, e = (ref + int(row.begins) - 1) % n, (ref + int(row.ends) - 1) % n
        if (e - b) % n != 1 or s[b] == s[e]:
            raise ValueError(f"{table.name}, {row.label}: indices {row.begins} and {row.ends} are not a transition")
        lo, hi = sorted(int(v) for v in row.levels)
        if {int(s[b]), int(s[e])} != {lo, hi}:
            raise ValueError(f"{table.name}, {row.label}: the transition is {s[b]} to {s[e]}, its threshold is of levels {lo} and {hi}")
        bounds.append(e)
        rising.append(bool(s[e] > s[b]))
        labels.append(row.label)
        levels.append((lo, hi))
    return LocatedTransitions(tuple(labels), np.array(bounds, dtype=int), np.array(rising), tuple(levels), ref)


# ------------------------------------------------------------------ crossings and the reference clock recovery unit

def _crossings(y, m, boundary_ui, threshold, rising, half=None, centre=None):
    """The time (UI, from the start of each boundary's UI) where ``y`` crosses ``threshold`` in the direction given, nearest the
    window's centre, within ``half`` samples each side of it (half a UI by default); NaN where it does not. The centre is
    ``centre`` samples after each boundary (whole samples, one per boundary: where a clock places it), the boundary itself by
    default. The window wraps around the capture's ends.

    A crossing's place is the whole samples from the boundary to the sample before it, an exact integer, plus the linear
    interpolation's fraction, so a crossing read through windows of different centres has the same time to the bit."""
    half = m // 2 if half is None else int(half)
    k = np.arange(-half, half + 1)
    b = np.asarray(boundary_ui)
    off = k[None, :] if centre is None else np.asarray(centre, dtype=np.int64).reshape(-1, 1) + k[None, :]   # samples from b
    idx = (b[:, None] * m + off) % y.size
    d = y[idx] - np.asarray(threshold, dtype=float).reshape(-1, 1)
    up = np.asarray(rising, dtype=bool).reshape(-1, 1)
    change = np.where(up, (d[:, :-1] < 0) & (d[:, 1:] >= 0), (d[:, :-1] >= 0) & (d[:, 1:] < 0))
    d0, d1 = d[:, :-1], d[:, 1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = d0 / (d0 - d1)
    pos = off[:, :-1] + frac
    dist = np.where(change, np.abs(k[None, :-1] + frac), np.inf)
    j = np.argmin(dist, axis=1)
    rows = np.arange(j.size)
    found = np.isfinite(dist[rows, j])
    return np.where(found, pos[rows, j] / m, np.nan), (idx[rows, j], found)


#: transitions per block of :func:`_follow` and :func:`_tracked_crossings`: the window's centre is predicted once a block
_TRACK_BLOCK_UI = 256
#: samples per chunk of :func:`on_recovered_clock` (the interpolation's temporaries stay small on long captures)
_READ_CHUNK = 1 << 22


#: how far, UI, a recovered clock may move from the nominal boundaries over a capture for the capture to be read on its own grid
#: (LinkElf's): the transitions within half a UI of the boundaries, each UI's central sample its symbol's, the repetitions as
#: they are. Windows of half a UI at the boundaries then hold every transition within a quarter UI of the clock; beyond it the
#: transitions are read around the clock, and the levels and the repetitions' mean on the capture read on it
#: (:func:`on_recovered_clock`).
ON_GRID_UI = 0.25


def _on_grid(phase) -> bool:
    """Whether a clock's phase (UI, per UI) stays within :data:`ON_GRID_UI` of the nominal boundaries over the capture."""
    ph = np.asarray(phase, dtype=float)
    return bool(ph.size == 0 or np.max(np.abs(ph)) < ON_GRID_UI)


class ClockPhase(NamedTuple):
    """The reference clock recovery unit's clock over a capture (:func:`recovered_clock_phase`): ``phase`` per UI (UI, the
    recovered clock's place against the nominal one just before that UI starts); ``crossings``, the UIs that start with a
    transition; ``times``, those transitions' times (UI from the nominal boundary); ``gain``, the loop's update per crossing;
    ``corner_hz``."""

    phase: np.ndarray
    crossings: np.ndarray
    times: np.ndarray
    gain: float
    corner_hz: float

    @property
    def on_grid(self) -> bool:
        """Whether the clock stays within :data:`ON_GRID_UI` of the nominal boundaries over the capture: the capture is then read
        on its own grid (the transitions at the boundaries, the levels and the repetitions' mean as they are); otherwise around
        and on the clock (:func:`transition_times`, :func:`mean_signal_levels`, :func:`on_recovered_clock`)."""
        return _on_grid(self.phase)


def _acquire(y, m, sym, levels, start_ui, reach_ui) -> int:
    """The delay, in samples within +-``reach_ui`` UI, at which the waveform from UI ``start_ui`` best matches its symbols held."""
    span = min(512, sym.size - start_ui - int(np.ceil(reach_ui)) - 1)
    ref = np.repeat(np.asarray(levels, dtype=float)[sym[start_ui: start_ui + span]], m)
    ref = ref - ref.mean()
    lags = np.arange(-int(np.ceil(reach_ui * m)), int(np.ceil(reach_ui * m)) + 1)
    seg = y[max(0, start_ui * m + lags[0]): start_ui * m + lags[-1] + ref.size]
    score = np.correlate(seg - seg.mean(), ref, mode="valid")
    return int(lags[0] + max(0, -(start_ui * m + lags[0])) + np.argmax(score))


def _follow(y, m, b, th, up, g, start):
    """Each transition's crossing (UI from its nominal boundary, NaN where there is none), read within half a UI of the loop's
    clock as the loop follows the crossings: the window's centre is the loop's phase carried forward along its last slope, to the
    nearest sample, predicted once every :data:`_TRACK_BLOCK_UI` transitions; the first block's windows are centred ``start``
    samples after their boundaries. ``b`` are the transitions' UIs in order, ``th`` and ``up`` their thresholds and directions,
    ``g`` the loop's gain."""
    t = np.full(b.size, np.nan)
    theta, slope, last_b = None, 0.0, 0
    for lo in range(0, b.size, _TRACK_BLOCK_UI):
        hi = lo + _TRACK_BLOCK_UI
        bb = b[lo:hi]
        centre = (np.rint((theta + slope * (bb - last_b)) * m).astype(np.int64) if theta is not None
                  else np.full(bb.size, int(start), dtype=np.int64))
        got = _crossings(y, m, bb, th[lo:hi], up[lo:hi], centre=centre)[0]
        t[lo:hi] = got
        ok = np.isfinite(got)
        if not ok.any():
            continue
        bo, to = bb[ok], got[ok]
        first = theta is None
        if first:
            theta = float(np.mean(to[: max(1, int(np.ceil(1.0 / g)))]))
        after = signal.lfilter([g], [1.0, -(1.0 - g)], to, zi=[(1.0 - g) * theta])[0]
        if not first and bo[-1] > last_b:
            slope = (float(after[-1]) - theta) / float(bo[-1] - last_b)
        theta, last_b = float(after[-1]), int(bo[-1])
    return t


def recovered_clock_phase(waveform, samples_per_ui, symbols, levels, baud_hz, corner_hz, *, reach_ui=0.5) -> ClockPhase:
    """The clock the reference clock recovery unit recovers from a capture: a first-order loop, its corner at ``corner_hz``.

    At every UI boundary where the symbol changes, from level a to level b, the time the waveform crosses (V_a + V_b) / 2 in
    that direction is read by linear interpolation, within half a UI of the loop's clock (the nearest such crossing to it). A
    first-order loop follows those times, ``theta += g (t - theta)`` at each crossing with
    ``g = 1 - exp(-2 pi corner_hz / (baud_hz d))``, d the crossings per UI: its jitter transfer is the low-pass of the reference
    unit (120D.3.1.3, 162.9.4.1.1, 179.9.4.2.1; :func:`~linkelf.core.analysis.clock_recovery.reference_cru_transfer`), and a
    time less the phase just before it sees the data's jitter through 1 - H. The loop starts at the mean of the crossings of its
    first time constant (1 / g crossings) and is causal; it needs a few time constants, ``baud_hz / (2 pi corner_hz)`` UI, to
    settle from there.

    The window follows the loop: its centre is the loop's phase carried forward along its last slope, to the nearest sample,
    predicted once every 256 transitions, so a jitter of any size that the unit tracks is read, and only what the unit leaves of
    it (through 1 - H) must stay within the half UI. The first transitions are looked for at the nominal boundaries, or, with
    ``reach_ui`` above half a UI, at the delay within +-``reach_ui`` UI where the capture's first 512 UI best match their symbols
    (a capture aligned at one end of a jitter of several UI starts that far off). Where the clock so found stays on the capture's
    grid, within :data:`ON_GRID_UI` of the nominal boundaries over the whole capture (:attr:`ClockPhase.on_grid`), the
    transitions are read again within half a UI of the nominal boundaries, and that reading is the clock: a capture whose clock
    stays on its grid is read at its boundaries; where the clock moves further, the reading that follows it is the clock.

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern, aligned with it.
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, 0 to 3.
    levels : array_like
        V0 to V3 (:func:`mean_signal_levels`).
    baud_hz, corner_hz : float
    reach_ui : float, default 0.5
        How far from the nominal boundaries the capture's first transitions may lie (at least half a UI).

    Returns
    -------
    ClockPhase

    Raises
    ------
    ValueError
        A corner not above 0 or not below a tenth of the rate; a reach below half a UI, or a capture too short to acquire within
        it; a pattern of one symbol.
    NoCrossing
        No crossing found near any transition: an eye closed at every transition, no clock to recover.

    Examples
    --------
    Crossings that keep one time give a constant clock:

    >>> s = np.resize([0, 3, 3, 0, 3, 0, 0, 3], 64)
    >>> y = np.interp(np.arange(64 * 8 * 50) / 8, np.arange(64 * 50) + 0.5, np.tile(s, 50) / 3.0)
    >>> c = recovered_clock_phase(y, 8, s, [0, 1 / 3, 2 / 3, 1], 53.125e9, 4e6)
    >>> bool(np.allclose(c.phase, c.phase[0])), round(float(c.phase[0]), 6), c.on_grid
    (True, 0.0, True)

    A delay of 2.25 UI over the whole capture, acquired and followed:

    >>> d = recovered_clock_phase(np.roll(y, 18), 8, s, [0, 1 / 3, 2 / 3, 1], 53.125e9, 4e6, reach_ui=4)
    >>> round(float(d.phase[-1]), 6), d.on_grid
    (2.25, False)
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    _whole(y, m, s.size)
    fb, fc = float(baud_hz), float(corner_hz)
    if not 0 < fc < 0.1 * fb:
        raise ValueError("corner_hz must be above 0 and below a tenth of the symbol rate")
    v = np.asarray(levels, dtype=float).ravel()
    if v.size != 4:
        raise ValueError("levels are V0 to V3")
    reach = float(reach_ui)
    if not reach >= 0.5:
        raise ValueError(f"reach_ui is at least half a UI (the window's own), not {reach_ui!r}")
    n_ui = y.size // m
    sym = np.resize(s, n_ui)
    b = np.flatnonzero(sym[1:] != sym[:-1]) + 1                         # UI b starts with a transition
    if b.size == 0:
        raise ValueError("the pattern is one symbol: no transition, no clock to recover")
    start = 0
    if reach > 0.5:
        first = int(np.ceil(reach)) + 1
        if n_ui - 2 * first < 64:
            raise ValueError(f"a capture of {n_ui} UI is too short to acquire its clock within {reach:g} UI")
        start = _acquire(y, m, sym, v, first, reach)
    th = 0.5 * (v[sym[b - 1]] + v[sym[b]])
    up = sym[b] > sym[b - 1]
    clock = _loop(b, _follow(y, m, b, th, up, 1.0 - np.exp(-2.0 * np.pi * fc / (fb * b.size / n_ui)), start), n_ui, fb, fc)
    if clock is None or clock.on_grid:                                  # the clock stays on the grid: read at the boundaries
        clock = _loop(b, _crossings(y, m, b, th, up)[0], n_ui, fb, fc)
    if clock is None:
        raise NoCrossing("no crossing found near the UI boundaries: no clock to recover (the eye is closed at every transition)")
    return clock


def _loop(b, t, n_ui, fb, fc) -> ClockPhase | None:
    """The first-order loop over the crossings found (``t`` per transition UI ``b``, NaN where none), or None without one."""
    ok = np.isfinite(t)
    if not ok.any():
        return None
    b, t = b[ok], t[ok]
    g = 1.0 - np.exp(-2.0 * np.pi * fc / (fb * b.size / n_ui))
    start = float(np.mean(t[: max(1, int(np.ceil(1.0 / g)))]))
    after = signal.lfilter([g], [1.0, -(1.0 - g)], t, zi=[(1.0 - g) * start])[0]   # theta after each crossing
    last = np.searchsorted(b, np.arange(n_ui), side="left") - 1                     # the last crossing before UI n
    phase = np.where(last >= 0, after[np.clip(last, 0, None)], start)
    return ClockPhase(phase, b, t, float(g), fc)


class CaptureClock(NamedTuple):
    """The reference unit's clock over a capture and the levels its thresholds take (:func:`capture_clock`): ``clock``
    (:class:`ClockPhase`), ``levels`` (V0 to V3: the capture's own while the clock stays on its grid, else read on the clock)."""

    clock: ClockPhase
    levels: np.ndarray


def capture_clock(waveform, samples_per_ui, symbols, baud_hz, corner_hz, *, reach_ui=0.5) -> CaptureClock:
    """The reference clock recovery unit's clock over a capture, with the levels whose midpoints its transitions are timed at.

    The levels are the capture's own (:func:`mean_signal_levels`) and the clock is :func:`recovered_clock_phase` with them while it
    stays on the capture's grid (:attr:`ClockPhase.on_grid`) and the levels are levels: increasing, V3 - V0 at least half the
    spread of the quantiles below. Where the clock moves further (a jitter of more than :data:`ON_GRID_UI` that the unit tracks),
    or the capture's UIs do not hold their symbols (a capture delayed by whole UIs), the capture's own levels are blurred or mixed
    (each UI's central sample near an edge, or in another symbol): the clock is found again from levels that need no alignment
    (the quantiles of the capture's samples at 1/8, 3/8, 5/8 and 7/8: the four levels of a pattern whose symbols are equally
    likely), the levels are read on it (:func:`mean_signal_levels` with the clock), and the clock is recovered with them.

    Parameters
    ----------
    waveform, samples_per_ui, symbols, baud_hz, corner_hz, reach_ui
        As :func:`recovered_clock_phase`.

    Returns
    -------
    CaptureClock

    Examples
    --------
    A capture of held symbols 2.5 UI late (each crossing half a sample before its step):

    >>> s = np.resize([0, 3, 1, 2, 3, 0, 2, 1], 64)
    >>> c = capture_clock(np.roll(np.tile(np.repeat(s / 3.0, 8), 50), 20), 8, s, 53.125e9, 4e6, reach_ui=4)
    >>> c.clock.on_grid, round(float(c.clock.phase[-1]), 6), np.round(c.levels, 6).tolist()
    (False, 2.4375, [0.0, 0.333333, 0.666667, 1.0])
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    levels = mean_signal_levels(y, m, s)
    clock = recovered_clock_phase(y, m, s, levels, baud_hz, corner_hz, reach_ui=reach_ui)
    sampled = np.quantile(y, (0.125, 0.375, 0.625, 0.875))
    if clock.on_grid and np.all(np.diff(levels) > 0) and levels[3] - levels[0] > 0.5 * (sampled[3] - sampled[0]):
        return CaptureClock(clock, levels)
    rough = recovered_clock_phase(y, m, s, sampled, baud_hz, corner_hz, reach_ui=reach_ui)
    levels = mean_signal_levels(y, m, s, clock=rough)
    return CaptureClock(recovered_clock_phase(y, m, s, levels, baud_hz, corner_hz, reach_ui=reach_ui), levels)


def on_recovered_clock(waveform, samples_per_ui, phase) -> np.ndarray:
    """The capture read on a recovered clock: each UI's samples taken ``phase`` UI later, less the phase's mean while the phase
    stays on the capture's grid (within :data:`ON_GRID_UI` of the nominal boundaries).

    The clauses capture the waveform on the reference unit's clock (162.9.4.1.1, 179.9.4.2.1), so wander slower than its corner
    leaves the waveform the fit and the levels see. While the phase stays on the grid, its mean over the capture is left out: a
    constant offset is only where the sampling grid sits, which the alignment and the fit's own phases take care of, and moving
    every sample by a fraction of a sample would only smooth the waveform. A phase that moves further (a jitter the unit tracks
    of more than the grid holds: a capture aligned at one end of it is not aligned with its symbols elsewhere) is taken whole, so
    that what is read has its transitions at the UI boundaries throughout. Between samples the waveform is read by cubic
    convolution (Keys, a = -1/2: exact for quadratics, its error of third order in the sample spacing), cyclically over the
    capture. A phase that stays within 1e-9 UI of its mean returns the capture as it is.

    Examples
    --------
    A constant phase on the grid moves nothing; on a quadratic, 0.4 sample earlier and later is read exactly; a phase off the grid
    (here 2 UI) is taken whole:

    >>> on_recovered_clock(np.arange(8.0), 2, np.full(4, 0.2)).tolist()
    [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]
    >>> z = on_recovered_clock(np.arange(40.0) ** 2, 4, np.r_[np.zeros(5), np.full(5, 0.2)])
    >>> np.round(z[[8, 22]], 9).tolist(), round(7.6 ** 2, 9), round(22.4 ** 2, 9)
    ([57.76, 501.76], 57.76, 501.76)
    >>> on_recovered_clock(np.arange(16.0), 2, np.full(8, 2.0))[:4].tolist()
    [4.0, 5.0, 6.0, 7.0]
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    ph = np.asarray(phase, dtype=float).ravel()
    if ph.size * m != y.size:
        raise ValueError(f"one phase per UI: {y.size // m}, not {ph.size}")
    if _on_grid(ph):
        ph = ph - ph.mean()
        if np.max(np.abs(ph)) < 1e-9:
            return y.copy()
    shift = np.repeat(ph, m) * m
    out = np.empty_like(y)
    for lo in range(0, y.size, _READ_CHUNK):
        hi = min(lo + _READ_CHUNK, y.size)
        where = np.arange(lo, hi) + shift[lo:hi]
        base = np.floor(where).astype(np.int64)
        u = where - base
        w = (((-0.5 * u + 1.0) * u - 0.5) * u,                 # Keys' cubic convolution weights of y[base - 1] .. y[base + 2]
             (1.5 * u - 2.5) * u * u + 1.0,
             ((-1.5 * u + 2.0) * u + 0.5) * u,
             (0.5 * u - 0.5) * u * u)
        out[lo:hi] = sum(wk * y[(base + k - 1) % y.size] for k, wk in enumerate(w))
    return out


class TransitionTimes(NamedTuple):
    """The times of a table's transitions in each repetition (:func:`transition_times`).

    ``labels``; ``times``, shape (rows, repetitions): UI from the nominal start of the transition's UI, less the recovered
    clock's phase (modulo the pattern's period: the same place in every repetition); ``boundary``, the UI (in one period)
    each transition ends in; ``thresholds`` (the waveform's unit); ``slopes``, the slope of the repetitions' mean at its
    crossing (unit per UI, signed); ``period`` (UI); ``first_repetition``, the capture's repetition the first column is."""

    labels: tuple
    times: np.ndarray
    boundary: np.ndarray
    thresholds: np.ndarray
    slopes: np.ndarray
    period: int
    first_repetition: int


def transition_times(waveform, samples_per_ui, symbols, table: TransitionTable, levels, *, clock=None,
                     skip_repetitions=0) -> TransitionTimes:
    """The time of each of a table's transitions in each repetition of the pattern, on the recovered clock.

    For a row (:func:`locate_transitions`), its threshold is (V_a + V_b) / 2 of the mean levels (120D.3.1.8, Table 120D-4,
    Table 162-13); in each repetition the waveform's crossing of it in the transition's direction nearest the clock, within a UI
    of it each side (the UI the transition begins in and the UI it ends in: the rows have runs of at least two identical symbols
    on each side, so no other transition is there), is read by linear interpolation; less the recovered clock's phase at that UI
    (``clock``), it is the transition's time modulo the pattern's period (120D.3.1.8.1). The window is centred on the nominal
    boundary while the clock stays on the capture's grid (:attr:`ClockPhase.on_grid`; and without a clock), and on the recovered
    clock's place at that UI, to the nearest sample, where it moves further: a jitter of several UI that the reference unit tracks
    is followed, and only what the unit leaves of it (through 1 - H) must stay within the window.

    The slope of a row is that of the repetitions' mean at its crossing: the mean of the capture's repetitions as they are while
    the clock stays on the grid, and of the capture read on the clock (:func:`on_recovered_clock`) where it moves further (the
    repetitions of a capture aligned at one end of a jitter of several UI do not lie on one another).

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern, aligned with it.
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, 0 to 3.
    table : TransitionTable
    levels : array_like
        V0 to V3 (:func:`mean_signal_levels`; with a clock off the capture's grid, read on it:
        ``mean_signal_levels(..., clock=clock)``).
    clock : ClockPhase or array_like, optional
        The recovered clock (:func:`recovered_clock_phase`), or its phase per UI; None: the nominal clock.
    skip_repetitions : int, default 0
        Repetitions at the start left out (the clock recovery's settling).

    Returns
    -------
    TransitionTimes

    Raises
    ------
    ValueError
        As :func:`locate_transitions`; no repetition left; a clock of another length; a transition the clock places beyond the
        capture's ends (a jitter of several UI, the capture not aligned at the end the repetitions are read to).
    NoCrossing
        A transition whose crossing is not found within a UI of the clock in some repetition, or in the repetitions' mean: the eye
        is closed at its threshold (the waveform does not pass it within the transition's two UIs), or the jitter that the clock
        does not follow (what the reference unit leaves, through 1 - H, or the whole jitter on the nominal clock) moves it
        further, where it cannot be acquired. Its ``labels`` name the transitions, ``every_repetition`` those missing in every
        repetition. No time is then given for any transition: the jitter quantities of 120D.3.1.8, 162.9.4.7 and 179.9.4.7 take
        them all.

    Examples
    --------
    >>> t = TransitionTable("toy", "toy", (3, 3), (Transition("R03", "0033", 5, 6, 7, 8, (0, 3)),))
    >>> s = np.array([1, 3, 3, 3, 2, 0, 0, 3, 3, 1])
    >>> y = np.interp(np.arange(10 * 16 * 3) / 16, np.arange(30) + 0.5, np.tile(s, 3) / 3.0)
    >>> tt = transition_times(y, 16, s, t, [0, 1 / 3, 2 / 3, 1])
    >>> tt.times.round(9).tolist(), tt.boundary.tolist()
    ([[0.0, 0.0, 0.0]], [7])

    The same transitions 1.5 UI late, read on a clock 1.5 UI late:

    >>> late = transition_times(np.roll(y, 24), 16, s, t, [0, 1 / 3, 2 / 3, 1], clock=np.full(30, 1.5))
    >>> late.times.round(9).tolist()
    [[0.0, 0.0, 0.0]]
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    k = _whole(y, m, s.size)
    skip = int(skip_repetitions)
    if not 0 <= skip < k:
        raise ValueError(f"skip_repetitions is 0 to {k - 1}: the capture has {k} repetitions")
    v = np.asarray(levels, dtype=float).ravel()
    if v.size != 4:
        raise ValueError("levels are V0 to V3")
    loc = locate_transitions(s, table)
    n = s.size
    ph = None
    if clock is not None:
        ph = np.asarray(clock.phase if isinstance(clock, ClockPhase) else clock, dtype=float).ravel()
        if ph.size != k * n:
            raise ValueError(f"the clock gives {ph.size} UI, the capture has {k * n}")
    th = np.array([0.5 * (v[a] + v[b]) for a, b in loc.levels])
    reps = np.arange(skip, k)
    ui = (reps[None, :] * n + loc.boundary[:, None]).ravel()
    centre = None if ph is None or _on_grid(ph) else np.rint(ph[ui] * m).astype(np.int64)
    t, _ = _crossings(y, m, ui, np.repeat(th, reps.size), np.repeat(loc.rising, reps.size), half=m, centre=centre)
    t = t.reshape(loc.boundary.size, reps.size)
    if not np.all(np.isfinite(t)):
        missing = ~np.isfinite(t)
        bad = [loc.labels[i] for i in np.flatnonzero(np.any(missing, axis=1))]
        if centre is not None:
            at = (ui + ph[ui]).reshape(t.shape)[missing]                     # where the clock places them, UI
            if np.all((at < 1.0) | (at > k * n - 1.0)):                    # only there: none missing elsewhere
                raise ValueError(f"{table.name}: the recovered clock places {bad} beyond the capture's ends in some repetitions "
                                 "(a jitter of several UI moves the transitions against the capture's grid): align the capture "
                                 "at its end, or capture more repetitions and leave the first out (skip_repetitions)")
        which = "recovered" if ph is not None else "nominal"
        always = [loc.labels[i] for i in np.flatnonzero(np.all(missing, axis=1))]
        raise NoCrossing(f"{table.name}: no crossing of the threshold within a UI of the {which} clock for {bad} in some repetitions"
                         + (f" ({always} in every one)" if always else "") + ": the eye is closed there, or the jitter the clock "
                         "does not follow (what the reference clock recovery unit leaves of it, through 1 - H) moves them further, "
                         "where they cannot be acquired", bad, always)
    if ph is not None:
        t = t - ph[ui].reshape(t.shape)
    src = y if ph is None or _on_grid(ph) else on_recovered_clock(y, m, ph)
    mean = src.reshape(k, n * m)[skip:].mean(axis=0)
    tm, (j, found) = _crossings(mean, m, loc.boundary, th, loc.rising, half=m)
    if not np.all(found):
        bad = [loc.labels[i] for i in np.flatnonzero(~found)]
        raise NoCrossing(f"{table.name}: the repetitions' mean does not cross a threshold within a UI for {bad}: the eye is closed "
                         "there", bad, bad)
    slopes = (mean[(j + 1) % mean.size] - mean[j]) * m
    return TransitionTimes(loc.labels, t, loc.boundary, th, slopes, n, skip)


# ------------------------------------------------------------------ J4u, J3u, J_RMS (120D.3.1.8.1, 162.9.4.7)

class JitterSpread(NamedTuple):
    """The distribution f_J(t) of 120D.3.1.8.1 (:func:`uncorrelated_jitter`): ``rms`` (J_RMS), ``span`` (J4u, J3u: the interval
    holding all but ``excluded`` of it), ``count`` (samples), ``tail_samples`` (the samples expected beyond each end of the span:
    below a few, the span is the sample's extent and understated), ``labels`` (the transitions used)."""

    rms: float
    span: float
    excluded: float
    count: int
    tail_samples: float
    labels: tuple


def _rows(times: TransitionTimes, labels):
    if labels is None:
        return np.arange(len(times.labels)), tuple(times.labels)
    labels = tuple(labels)
    unknown = [x for x in labels if x not in times.labels]
    if unknown:
        raise ValueError(f"no transition {unknown}; the times hold {times.labels}")
    return np.array([times.labels.index(x) for x in labels]), labels


def uncorrelated_jitter(times: TransitionTimes, *, labels=None, excluded=J4U_EXCLUDED) -> JitterSpread:
    """J_RMS and J4u of 120D.3.1.8.1, or J3u and J3u03 of 802.3ck-2022 162.9.4.7, from the transitions' times.

    Each transition's set of times has its mean subtracted; the sets combined are f_J(t). J_RMS is its standard deviation; the
    span is the interval from the ``excluded / 2`` to the ``1 - excluded / 2`` quantile: J4u with ``excluded = 1e-4`` (the
    0.005th to the 99.995th percentile), J3u with 1e-3 (the 0.05th to the 99.95th), J3u03 the same on R03 and F30 only.
    Percentiles of the samples, linearly interpolated.

    Parameters
    ----------
    times : TransitionTimes
    labels : sequence of str, optional
        The transitions used; all by default.
    excluded : float, default :data:`J4U_EXCLUDED`

    Examples
    --------
    >>> rng = np.random.default_rng(0)
    >>> tt = TransitionTimes(("a", "b"), rng.normal(0, 0.01, (2, 2_000_000)) + [[0.1], [-0.2]], np.array([1, 2]),
    ...                      np.zeros(2), np.ones(2), 8191, 0)
    >>> j = uncorrelated_jitter(tt)
    >>> round(j.rms, 4), round(j.span / (2 * 3.8906 * 0.01), 2)
    (0.01, 1.0)
    """
    rows, labels = _rows(times, labels)
    e = float(excluded)
    if not 0 < e < 1:
        raise ValueError("excluded is a share between 0 and 1")
    t = np.asarray(times.times, dtype=float)[rows]
    f = (t - t.mean(axis=1, keepdims=True)).ravel()
    lo, hi = np.percentile(f, [50.0 * e, 100.0 * (1.0 - e / 2.0)])
    return JitterSpread(float(np.std(f)), float(hi - lo), e, int(f.size), 0.5 * e * f.size, labels)


# ------------------------------------------------------------------ even-odd jitter (120D.3.1.8.2, 162.9.4.7, 179.9.4.7.3)

class EvenOdd(NamedTuple):
    """Even-odd jitter (:func:`even_odd_jitter`): ``eoj`` the largest of ``per_transition`` (|(T2 - T1) - (T4 - T3)| per
    transition); ``signed``: per transition, the mean time at its even UIs less that at its odd UIs (the side the even UIs
    lean to: + when they are late); ``period_ui``: T4 - T3, the pattern's period as estimated; ``windows``: the 2-repetition
    and 3-repetition windows averaged; ``labels``."""

    eoj: float
    per_transition: np.ndarray
    signed: np.ndarray
    period_ui: float
    windows: tuple
    labels: tuple


def even_odd_jitter(times: TransitionTimes, *, labels=None, period_label=None, first_ui=0) -> EvenOdd:
    """Even-odd jitter by 120D.3.1.8.2: the scope's triggers once every three and once every two repetitions, emulated.

    The pattern's period is odd (8191 UI for PRBS13Q, 511 for PRBS9Q), so a transition falls on an even UI in one repetition
    and on an odd UI in the next. A trigger once in three repetitions alternates the parity of its windows; the mean times T3
    and T4 of one transition in the first and second repetition of the window differ by the period, the even-odd offset
    averaging out, and T4 - T3 estimates the period. A trigger once in two repetitions keeps it: T2 - T1 is the period plus
    the transition's even-odd offset. Per transition, the even-odd jitter is |(T2 - T1) - (T4 - T3)|; EOJ is the largest
    (120D.3.1.8.2). Here the k-th repetition starts ``k period`` UI after the capture's first, and its times are the
    transitions' (:func:`transition_times`); the windows are whole, the 3-repetition ones an even number of them (so that both
    parities start as many windows).

    802.3ck-2022 162.9.4.7 takes this with PRBS13Q (the reference unit at 4 or 1 MHz) or PRBS9Q; P802.3dj D3.3 179.9.4.7.3
    takes R03 and F30 only and combines them by :func:`eoj03`.

    Parameters
    ----------
    times : TransitionTimes
        At least six repetitions.
    labels : sequence of str, optional
        The transitions measured; all by default.
    period_label : str, optional
        The one transition T3 and T4 are taken on (the clause takes one of the twelve); the first measured by default.
    first_ui : int, default 0
        The absolute index of the capture's first UI, for ``signed`` (which UIs are even); the jitter itself does not depend on it.

    Examples
    --------
    Even UIs 0.02 UI late, odd UIs on time, a period of 7 UI:

    >>> k = np.arange(12)
    >>> t = np.where((k * 7 + 3) % 2 == 0, 0.02, 0.0)[None, :]
    >>> tt = TransitionTimes(("R03",), t, np.array([3]), np.zeros(1), np.ones(1), 7, 0)
    >>> e = even_odd_jitter(tt)
    >>> round(e.eoj, 9), round(float(e.signed[0]), 9), round(e.period_ui, 9)
    (0.02, 0.02, 7.0)
    """
    rows, labels = _rows(times, labels)
    t_all = np.asarray(times.times, dtype=float)
    k = t_all.shape[1]
    if k < 6:
        raise ValueError(f"even-odd jitter needs at least six repetitions (two windows of three), not {k}")
    pr = rows[0] if period_label is None else _rows(times, (period_label,))[0][0]
    n2 = k // 2
    n3 = (k // 3) // 2 * 2
    per = float(times.period)
    tp = t_all[pr]
    t3, t4 = tp[0: 3 * n3: 3].mean(), per + tp[1: 3 * n3: 3].mean()
    t = t_all[rows]
    t1, t2 = t[:, 0: 2 * n2: 2].mean(axis=1), per + t[:, 1: 2 * n2: 2].mean(axis=1)
    each = np.abs((t2 - t1) - (t4 - t3))
    rep = np.arange(k)
    even = ((int(first_ui) + (int(times.first_repetition) + rep)[None, :] * times.period
             + np.asarray(times.boundary)[rows][:, None]) % 2) == 0
    signed = np.array([t[i][even[i]].mean() - t[i][~even[i]].mean() for i in range(rows.size)])
    return EvenOdd(float(each.max()), each, signed, float(t4 - t3), (n2, n3), labels)


def eoj03(eoj_r03, eoj_f30) -> float:
    """EOJ03 of P802.3dj D3.3 179.9.4.7.3, Equation (179-13): the RMS of the even-odd jitter of R03 and F30.

    Examples
    --------
    >>> round(eoj03(0.03, 0.04), 6)
    0.035355
    """
    return float(np.sqrt(0.5 * (float(eoj_r03) ** 2 + float(eoj_f30) ** 2)))


# ------------------------------------------------------------------ JH_RMS and JH4u (179.9.4.7.1, 179.9.4.7.2)

class SlopeFit(NamedTuple):
    """A fit in powers of 1 / s (:func:`slope_extrapolated_rms`): ``value`` the extrapolation to an infinite slope (JH_RMS or
    RJ_rms: sqrt(a), 0 when a is negative; DJ_dd: a), ``coefficients`` (a, b[, c]), ``count`` (transitions)."""

    value: float
    coefficients: np.ndarray
    count: int


def slope_extrapolated_rms(sigmas, slopes) -> SlopeFit:
    """JH_RMS of P802.3dj D3.3 179.9.4.7.1: the transitions' jitter extrapolated to an infinite slope, Equation (179-9).

    sigma_i^2 = a + b / s_i^2 + c / s_i^4 is fitted by least squares over the transitions (sigma_i the standard deviation of
    transition i's times, s_i the signal's slope at its mean time); additive noise of RMS sigma_v adds sigma_v^2 / s_i^2 to a
    transition's variance, so a, the variance at an infinite slope, is the clock's. JH_RMS = sqrt(a) (0 if a is negative).
    The same fit gives RJ_rms of Equation (179-10) from the dual-Dirac RJ of each transition.

    Parameters
    ----------
    sigmas : array_like
        sigma_i, UI.
    slopes : array_like
        s_i (any unit per UI; only 1 / s^2 enters, so the sign does not).

    Raises
    ------
    ValueError
        Fewer than three transitions, or slopes that do not tell the three terms apart.

    Examples
    --------
    >>> s = np.array([0.5, 0.8, 1.0, 1.6, 2.0, 2.5])
    >>> sig = np.sqrt(0.01 ** 2 + 0.004 ** 2 / s ** 2)
    >>> round(slope_extrapolated_rms(sig, s).value, 9)
    0.01
    """
    sig = np.asarray(sigmas, dtype=float).ravel()
    s = np.asarray(slopes, dtype=float).ravel()
    if sig.size != s.size or sig.size < 3:
        raise ValueError("the fit of Equation (179-9) needs at least three transitions, a sigma and a slope each")
    u = 1.0 / s ** 2
    a = np.c_[np.ones_like(u), u, u ** 2]
    if np.linalg.matrix_rank(a) < 3:
        raise ValueError("the slopes do not tell the terms of Equation (179-9) apart: give transitions of different slopes")
    coef, *_ = np.linalg.lstsq(a, sig ** 2, rcond=None)
    return SlopeFit(float(np.sqrt(max(coef[0], 0.0))), coef, int(sig.size))


class DualDirac(NamedTuple):
    """A dual-Dirac decomposition (:func:`dual_dirac`): ``rj`` (RJ_rms, the mean of the tails' sigmas), ``dj`` (DJ_dd, the
    distance between the tails' means), ``mean_left``, ``mean_right``, ``sigma_left``, ``sigma_right``, ``tail``."""

    rj: float
    dj: float
    mean_left: float
    mean_right: float
    sigma_left: float
    sigma_right: float
    tail: float


def dual_dirac(samples, *, tail=0.1) -> DualDirac:
    """The dual-Dirac decomposition of a set of times: random jitter RJ_rms and deterministic jitter DJ_dd.

    The dual-Dirac model is two Diracs of equal weight, DJ_dd apart, each spread by a Gaussian of RMS RJ_rms. Each tail of the
    empirical distribution is fitted on its Q scale: with F the empirical CDF (at (i + 1/2) / n for the i-th smallest of n),
    the samples below F = ``tail`` follow t = mu_L + sigma_L Q(2 F) (Q the standard normal quantile; the 2 is the weight 1/2 of
    each Dirac), those above 1 - ``tail`` likewise with 2 (1 - F); RJ_rms = (sigma_L + sigma_R) / 2 and DJ_dd = mu_R - mu_L.
    P802.3dj D3.3 179.9.4.7.2 names the method and not its details; the fit's region (``tail``, 10 % on each side by default)
    and the plotting position are LinkElf's choices. For a Gaussian alone it gives DJ_dd near 1.0 sigma and RJ_rms near
    0.88 sigma, whose DJ_dd + 2 Q4 RJ_rms is within about 2 % of the Gaussian's 2 Q4 sigma (the model is built to keep the
    total at low probabilities, not the split).

    Parameters
    ----------
    samples : array_like
        The times (at least 40, so that each tail has four points).
    tail : float, default 0.1
        The share of the samples in each tail's fit, below 0.5.

    Examples
    --------
    >>> rng = np.random.default_rng(3)
    >>> x = rng.choice([-0.03, 0.03], 400_000) + rng.normal(0, 0.01, 400_000)
    >>> d = dual_dirac(x)
    >>> round(d.dj, 3), round(d.rj, 3)
    (0.06, 0.01)
    """
    x = np.sort(np.asarray(samples, dtype=float).ravel())
    n = x.size
    tl = float(tail)
    if not 0 < tl < 0.5:
        raise ValueError("tail is a share below 0.5")
    if n * tl < 4:
        raise ValueError(f"{n} samples leave fewer than four in a tail of {tl:g}: too few for the decomposition")
    f = (np.arange(n) + 0.5) / n
    out = []
    for xs, fs in ((x[f <= tl], f[f <= tl]), (-x[f >= 1 - tl][::-1], (1 - f[f >= 1 - tl])[::-1])):
        q = ndtri(2.0 * fs)
        a = np.c_[np.ones_like(q), q]
        (mu, sig), *_ = np.linalg.lstsq(a, xs, rcond=None)
        out.append((float(mu), float(sig)))
    (ml, sl), (mr_neg, sr) = out
    mr = -mr_neg
    return DualDirac(0.5 * (sl + sr), mr - ml, ml, mr, sl, sr, tl)


class SlopeExtrapolatedJ4u(NamedTuple):
    """JH4u of P802.3dj D3.3 179.9.4.7.2 (:func:`slope_extrapolated_j4u`): ``jh4u`` = DJ_dd + 2 Q4 RJ_rms (Equation
    (179-12)); ``rj`` and ``dj`` the extrapolations (Equations (179-10), (179-11)); ``per_transition``, the dual-Dirac
    decompositions; ``labels``."""

    jh4u: float
    rj: SlopeFit
    dj: SlopeFit
    per_transition: tuple
    labels: tuple


def slope_extrapolated_j4u(times: TransitionTimes, *, labels=None, tail=0.1) -> SlopeExtrapolatedJ4u:
    """JH4u of P802.3dj D3.3 179.9.4.7.2: dual-Dirac RJ and DJ per transition, extrapolated to an infinite slope.

    For each transition, its times (less their mean) are decomposed (:func:`dual_dirac`); RJ_rms,i^2 = a_RJ + b_RJ / s_i^2 +
    c_RJ / s_i^4 (Equation (179-10)) and DJ_dd,i = a_DJ + b_DJ / |s_i| (Equation (179-11)) are fitted by least squares; RJ_rms =
    sqrt(a_RJ), DJ_dd = a_DJ, and JH4u = DJ_dd + 2 Q4 RJ_rms with Q4 = 3.891 (Equation (179-12)).

    Examples
    --------
    >>> rng = np.random.default_rng(5)
    >>> s = np.array([0.5, 0.8, 1.0, 1.6, 2.0, 2.5])
    >>> t = rng.normal(0, 1, (6, 100_000)) * np.sqrt(0.01 ** 2 + (0.003 / s[:, None]) ** 2)
    >>> tt = TransitionTimes(tuple("abcdef"), t, np.arange(6), np.zeros(6), s, 8191, 0)
    >>> j = slope_extrapolated_j4u(tt)
    >>> round(j.rj.value, 3), round(j.jh4u / (2 * Q4 * 0.01), 1)
    (0.009, 1.0)
    """
    rows, labels = _rows(times, labels)
    t = np.asarray(times.times, dtype=float)[rows]
    s = np.asarray(times.slopes, dtype=float)[rows]
    dd = tuple(dual_dirac(r - r.mean(), tail=tail) for r in t)
    rj = slope_extrapolated_rms([d.rj for d in dd], s)
    a = np.c_[np.ones(s.size), 1.0 / np.abs(s)]
    if s.size < 2 or np.linalg.matrix_rank(a) < 2:
        raise ValueError("the fit of Equation (179-11) needs transitions of at least two slopes")
    coef, *_ = np.linalg.lstsq(a, np.array([d.dj for d in dd]), rcond=None)
    dj = SlopeFit(float(coef[0]), coef, int(s.size))
    return SlopeExtrapolatedJ4u(float(dj.value + 2.0 * Q4 * rj.value), rj, dj, dd, labels)


# ------------------------------------------------------------------ a sinusoidal jitter's amplitude (the jitter tolerance tests)

class SinusoidalJitter(NamedTuple):
    """The sinusoidal jitter at one frequency in a capture (:func:`sinusoidal_jitter`).

    ``f_hz``; ``pp_ui``, its peak-to-peak amplitude against the nominal clock (the capture's own UI grid); ``through_cru_pp_ui``,
    what the reference clock recovery unit leaves of it (the transitions' times less the recovered clock's phase);
    ``error_transfer``, abs(1 - H(f)) of that unit at ``f_hz``; ``referred_pp_ui``, ``through_cru_pp_ui`` over ``error_transfer``:
    the amplitude the unit's residual implies at its input; ``corner_hz``; ``crossings``, the transitions read after
    ``skipped_ui``; ``periods``, the jitter's periods they span."""

    f_hz: float
    pp_ui: float
    through_cru_pp_ui: float
    error_transfer: float
    referred_pp_ui: float
    corner_hz: float
    crossings: int
    skipped_ui: int
    periods: float


def _tone_pp(k, x, w) -> float:
    a = np.c_[np.sin(w * k), np.cos(w * k), np.ones(k.size)]
    c, *_ = np.linalg.lstsq(a, x, rcond=None)
    return float(2.0 * np.hypot(c[0], c[1]))


def _tracked_crossings(y, m, sym, levels, baud_hz, corner_hz, reach_ui):
    """Each transition's time against the nominal boundary (UI), read within half a UI of the reference unit's clock, which follows
    them: the window's centre is the recovered phase carried forward along the phase's last slope, predicted once every
    :data:`_TRACK_BLOCK_UI` transitions, so a jitter of many UI is read. Returns the transitions' UIs, their times, the recovered
    phase just before each, and the loop's gain."""
    n_ui = sym.size
    v = np.asarray(levels, dtype=float)
    b_all = np.flatnonzero(sym[1:] != sym[:-1]) + 1
    first = int(np.ceil(reach_ui)) + 1
    b_all = b_all[(b_all >= first) & (b_all < n_ui - first)]
    if b_all.size == 0:
        raise ValueError("no transition away from the capture's ends: no clock to recover")
    g = 1.0 - np.exp(-2.0 * np.pi * float(corner_hz) / (float(baud_hz) * b_all.size / n_ui))
    shift = _acquire(y, m, sym, v, first, reach_ui) if reach_ui > 0.5 else 0
    theta = None
    slope, last_b = 0.0, 0
    bs, ts, before = [], [], []
    half = m // 2
    k = np.arange(-half, half + 1)
    for lo in range(0, b_all.size, _TRACK_BLOCK_UI):
        b = b_all[lo: lo + _TRACK_BLOCK_UI]
        centre = (np.rint((theta + slope * (b - last_b)) * m).astype(np.int64) if theta is not None
                  else np.full(b.size, shift, dtype=np.int64))
        idx = (b[:, None] * m + centre[:, None] + k[None, :]) % y.size
        th = 0.5 * (v[sym[b - 1]] + v[sym[b]])
        d = y[idx] - th[:, None]
        up = (sym[b] > sym[b - 1])[:, None]
        change = np.where(up, (d[:, :-1] < 0) & (d[:, 1:] >= 0), (d[:, :-1] >= 0) & (d[:, 1:] < 0))
        d0, d1 = d[:, :-1], d[:, 1:]
        with np.errstate(divide="ignore", invalid="ignore"):
            pos = k[None, :-1] + d0 / (d0 - d1)
        dist = np.where(change, np.abs(pos), np.inf)
        j = np.argmin(dist, axis=1)
        rows = np.arange(j.size)
        ok = np.isfinite(dist[rows, j])
        t = (centre + pos[rows, j]) / m
        b, t = b[ok], t[ok]
        if t.size == 0:
            continue
        start = theta is None
        if start:
            theta = float(np.mean(t[: max(1, int(np.ceil(1.0 / g)))]))
        after = signal.lfilter([g], [1.0, -(1.0 - g)], t, zi=[(1.0 - g) * theta])[0]
        before.append(np.r_[theta, after[:-1]])
        if not start and b[-1] > last_b:
            slope = (float(after[-1]) - theta) / float(b[-1] - last_b)
        theta, last_b = float(after[-1]), int(b[-1])
        bs.append(b)
        ts.append(t)
    if not bs:
        raise ValueError("no crossing found near the transitions: no clock to recover")
    return np.concatenate(bs), np.concatenate(ts), np.concatenate(before), float(g)


def sinusoidal_jitter(waveform, samples_per_ui, symbols, levels, baud_hz, f_hz, *, corner_hz, skip_ui=None,
                      reach_ui=0.5) -> SinusoidalJitter:
    """The peak-to-peak amplitude of a sinusoidal jitter of known frequency in a capture, against the nominal clock and through the
    reference clock recovery unit.

    The jitter tolerance tests set a sinusoidal jitter's peak-to-peak amplitude as measured at the transmitter's test point
    (IEEE Std 802.3ck-2022 162.9.5.4.2 and 163.9.3.6; IEEE P802.3dj D3.3 178.9.3.5.2 and 179.9.5.4.2, a draft); they state no
    method. Here each transition's time is read as :func:`recovered_clock_phase` reads it (the crossing of its own midpoint
    threshold, by linear interpolation, the nearest within half a UI), but around the reference unit's clock rather than the
    nominal boundary, so that a jitter of several UI is read (the loop law is :func:`recovered_clock_phase`'s; its window moves
    with the recovered phase every 256 transitions, from a start found by correlating the capture with its symbols within
    +-``reach_ui``); then a sine, a cosine and a constant at ``f_hz`` are fitted to the times by least squares:

    - against the nominal clock (the times from the UI boundaries of the capture): ``pp_ui``, twice the fitted sinusoid's
      amplitude;
    - through the reference unit (a first-order loop, its corner at ``corner_hz``; 162.9.4.1.1 and 179.9.4.2.1 state 4 MHz for the
      electrical transmitter measurements, :func:`~linkelf.core.analysis.clock_recovery.reference_cru_transfer`): the times less
      the recovered clock's phase just before each, which hold the jitter through the error transfer 1 - H(f);
      ``through_cru_pp_ui``, and that over abs(1 - H(f)), ``referred_pp_ui``, which equals ``pp_ui`` within the loop's settling and the
      fit's noise.

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of ``symbols``, aligned with them (as :func:`recovered_clock_phase`).
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, 0 to 3 (or the whole sequence the capture holds once).
    levels : array_like
        V0 to V3 (:func:`mean_signal_levels`), from a capture whose symbols sit on the pattern's (without the jitter: a jitter of
        more than a fraction of a UI moves the symbols against the pattern and blurs the levels).
    baud_hz, f_hz : float
        The symbol rate and the jitter's frequency.
    corner_hz : float
        The reference unit's corner.
    skip_ui : int, optional
        UIs left out at the start while the unit settles; default five of its time constants, 5 baud_hz / (2 pi corner_hz).
    reach_ui : float, default 0.5
        How far from the nominal boundaries the capture's transitions may start: above half a UI, the start is found by
        correlation within this reach (a jitter of more than a UI peak).

    Returns
    -------
    SinusoidalJitter

    Raises
    ------
    ValueError
        A frequency that is not positive or not below half the symbol rate; transitions after ``skip_ui`` that span less than
        one period of the jitter (the fit then cannot tell the sinusoid from a slope); no transition or crossing found.

    Examples
    --------
    A waveform whose symbols' centres move by 0.1 UI peak to peak at 1/64 of the symbol rate, read with a unit whose corner is a
    tenth of that frequency (it leaves the jitter almost whole):

    >>> rng = np.random.default_rng(1)
    >>> s = rng.integers(0, 4, 4096)
    >>> m, k = 16, np.arange(4096)
    >>> centres = k + 0.5 + 0.05 * np.sin(2 * np.pi * k / 64)
    >>> y = np.interp(np.arange(4096 * m) / m, centres, s / 3.0)
    >>> j = sinusoidal_jitter(y, m, s, [0, 1 / 3, 2 / 3, 1], 64e9, 1e9, corner_hz=1e8, skip_ui=64)
    >>> round(j.pp_ui, 2), round(j.referred_pp_ui, 2), round(j.error_transfer, 3)
    (0.1, 0.1, 0.995)
    """
    from linkelf.core.analysis.clock_recovery import reference_cru_transfer

    fb, f, fc = float(baud_hz), float(f_hz), float(corner_hz)
    if not 0.0 < f < 0.5 * fb:
        raise ValueError(f"the jitter's frequency is above 0 and below half the symbol rate, not {f_hz!r}")
    if not 0 < fc < 0.1 * fb:
        raise ValueError("corner_hz must be above 0 and below a tenth of the symbol rate")
    y = np.asarray(waveform, dtype=float).ravel()
    m = _m(samples_per_ui)
    s = _pam4(symbols)
    k = _whole(y, m, s.size)
    if np.asarray(levels, dtype=float).size != 4:
        raise ValueError("levels are V0 to V3")
    b_all, t_all, before, _ = _tracked_crossings(y, m, np.tile(s, k), levels, fb, fc, float(reach_ui))
    skip = int(np.ceil(5.0 * fb / (2.0 * np.pi * fc))) if skip_ui is None else int(skip_ui)
    keep = b_all >= skip
    b = b_all[keep].astype(float)
    t = t_all[keep]
    span = (b[-1] - b[0]) * f / fb if b.size > 1 else 0.0
    if span < 1.0:
        raise ValueError(f"the transitions after the first {skip} UI span {span:.3g} periods of the jitter: a capture spans at least "
                         f"one period, {fb / f:.0f} UI")
    w = 2.0 * np.pi * f / fb
    nominal = _tone_pp(b, t, w)
    through = _tone_pp(b, t - before[keep], w)
    e = float(np.abs(reference_cru_transfer([f], fc).error[0]))
    return SinusoidalJitter(f, nominal, through, e, through / e, fc, int(b.size), skip, float(span))
