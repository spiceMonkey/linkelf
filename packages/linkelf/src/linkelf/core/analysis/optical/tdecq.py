"""TDECQ: the transmitter and dispersion eye closure for PAM4 of IEEE 802.3's single-mode PMDs, from a captured waveform.

TDECQ asks how much Gaussian noise an ideal receiver behind a reference equalizer could add to a transmitter's signal and
still reach a target symbol error ratio; the less it can add, the more the transmitter (and the worst-case fiber) closed
the eye. With ``sigma_G`` that largest noise, ``S`` the reference receiver's own noise and ``Qt`` the Q factor of the
target, TDECQ = 10 log10(OMA / (6 Qt R)) dB with R = sqrt(sigma_G^2 + S^2): 0 dB for a clean eye, more for a worse one.

Two method families share the equation and differ in the equalizer and the error estimate:

- **Histogram family**: IEEE 802.3-2022 121.8.5.3 with the reference equalizer of 121.8.5.4, which Clauses 124, 140 and
  151 (with 122.8.5.4) reuse with their own rate, receiver bandwidth and channel. A feed-forward equalizer of
  symbol-spaced taps summing to 1 is applied to the whole captured waveform; two vertical histograms 0.1 UI apart
  (nominally 0.45 and 0.55 UI after the eye's mean crossing at the average power) each give a symbol error ratio, as a
  sum over thresholds of the samples' Gaussian tail probabilities (Equations (121-4) to (121-8)); the thresholds move
  within a fraction of the OMA and the pair of histograms moves in time. The clause offers an iteration over the taps as
  one way; :func:`tdecq_histogram` is TDECQ at given taps and :func:`min_tdecq` searches the taps.
- **MMSE family**: P802.3dj D3.3 180.9.6.4 with the reference equalizer of 180.9.6.3 (feed-forward taps and one feedback
  tap with correct decisions, Table 180-16's limits), which Clauses 181 to 183 reuse. At each sampling phase and trial
  noise the taps are the MMSE solution with the trial noise, coloured by the reference receiver's Bessel-Thomson
  response, added before the equalizer, scaled so the feed-forward taps sum to 1; the error ratio is a mean of per-sample
  probabilities given each sample's known symbol (Equation (180-8)) over two regions 0.1 UI apart; the thresholds move;
  TDECQ is the minimum over the sampling phase (:func:`tdecq_mmse`).

In both, C_eq (Equations (121-9), (180-9)) is the RMS gain of the feed-forward equalizer for white noise through a
fourth-order Bessel-Thomson filter at the reference receiver's bandwidth: ``sqrt(w' P w)`` with ``P`` that noise's
normalized autocorrelation at symbol lags (:func:`reference_noise_autocorr`, :func:`ceq`). Qt follows from the target
SER as ``sqrt(2) erfcinv(4 SER / 3)`` (Equation (180-15); it gives 121.8.5.3's 3.414 at 4.8e-4 too).

TECQ (180.9.7, and the TECQ of Clauses 140 and 151) is the same measurement on a capture taken without the test fiber:
no separate math, the capture differs.

No standard's numbers live here: a :class:`TdecqMethod` carries them, built by the caller from the clause it measures
to. The capture is whole periods of the pattern from the reference receiver's output (any unit: W or V), with its
symbols (:func:`capture`).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import optimize, signal
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.special import erfc, erfcinv

from linkelf.core.operators.filters import bessel_thomson_zpk
from linkelf.warn import LinkElfWarning
from linkelf.core.signal.dsp.taps import (MainTapRule, RatioTapRule, constraint_violation, mmse_ffe_dfe)

__all__ = ["CapturedWaveform", "TdecqMethod", "TdecqResult", "TdecqSearch", "TdecqNotConvergedWarning", "TDECQ_FAMILIES",
           "MIN_TDECQ_ALGORITHMS", "MIN_TDECQ_POLISH", "capture", "recover_clock", "equalized_waveform", "qt_from_ser",
           "reference_noise_autocorr", "ceq", "oma_outer", "outer_levels",
           "ser_histogram", "ser_per_sample", "mmse_reference_taps", "tdecq_histogram", "tdecq_mmse", "tdecq", "min_tdecq"]

#: the method families of :class:`TdecqMethod`
TDECQ_FAMILIES = ("histogram", "mmse")

#: the algorithms of :func:`min_tdecq`
MIN_TDECQ_ALGORITHMS = ("nelder-mead", "powell", "differential-evolution")

#: :func:`min_tdecq`'s polish passes by algorithm when ``polish`` is not given: one for Nelder-Mead, the
#: algorithm the evidence measured; none for the others, whose results stay as they were
MIN_TDECQ_POLISH = {"nelder-mead": 1, "powell": 0, "differential-evolution": 0}

#: 3 dB frequency of the fourth-order Bessel-Thomson prototype 105 / theta_4(s), rad/s
_BT4_3DB = 2.1139176749042154

#: the least OMA, as a fraction of the waveform's peak-to-peak, that is an eye: below it no noise could be added, and
#: the amplitude bins (a fraction of the OMA wide) would grow without bound
_MIN_OMA_OF_SPAN = 0.01


class TdecqNotConvergedWarning(LinkElfWarning, RuntimeWarning):
    """:func:`min_tdecq` stopped without meeting its tolerance; its result is the best point found."""


class CapturedWaveform(NamedTuple):
    """A captured waveform for TDECQ: whole periods of the pattern, and its symbols (:func:`capture`)."""

    waveform: np.ndarray        # the reference receiver's output, whole pattern periods
    samples_per_ui: int
    symbols: np.ndarray         # one period of the pattern, 0 to 3
    offset: int                 # sample at the centre of the first symbol's UI


@dataclass(frozen=True)
class TdecqMethod:
    """The numbers of one TDECQ measurement, taken from the clause it measures to.

    Attributes
    ----------
    family : {"histogram", "mmse"}
        The method (module docstring).
    baud_hz : float
        Signalling rate.
    receiver_bw_hz : float
        3 dB frequency of the reference receiver's fourth-order Bessel-Thomson response: the noise spectrum N(f) of
        C_eq, and in the MMSE family the colour of the trial noise.
    target_ser : float
    tap_rule : MainTapRule or RatioTapRule
        The reference equalizer's taps and their limits (:mod:`linkelf.core.signal.dsp.taps`). The histogram family
        takes a feed-forward rule only.
    threshold_range : float
        The thresholds move from their nominal values by up to this fraction of the OMA they are set from.
    qt : float, optional
        Qt; default ``sqrt(2) erfcinv(4 target_ser / 3)``.
    window_ui : float, default 0.04
        Width of each histogram or region.
    window_spacing_ui : float, default 0.1
        Distance between the two.
    window_shift_ui : float, default 0.05
        How far the pair may move from its nominal place to lower TDECQ (the clauses let it move and set no bound).
    scope_noise : float, default 0.0
        S (sigma_S): the RMS noise of the reference receiver with no input, in the capture's unit.
    bin_fraction : float, default 1e-3
        Width of the amplitude bins, as a fraction of the OMA, on which the error sums are taken (small enough that the
        sums are the clauses' sums over samples: each bin's offset from its centre enters to first order, so the
        width enters at second order), and the step of the thresholds' search.
    phase_step : int, default 1
        MMSE family: scan every ``phase_step``-th sample phase of the UI.
    """

    family: str
    baud_hz: float
    receiver_bw_hz: float
    target_ser: float
    tap_rule: MainTapRule | RatioTapRule
    threshold_range: float
    qt: float | None = None
    window_ui: float = 0.04
    window_spacing_ui: float = 0.1
    window_shift_ui: float = 0.05
    scope_noise: float = 0.0
    bin_fraction: float = 1e-3
    phase_step: int = 1

    def __post_init__(self):
        if self.family not in TDECQ_FAMILIES:
            raise ValueError(f"family must be one of {TDECQ_FAMILIES}, not {self.family!r}")
        if self.family == "histogram" and self.tap_rule.n_dfe:
            raise ValueError("the histogram family's reference equalizer is feed-forward only: a rule with no DFE tap")
        if not 0 < self.target_ser < 0.75:
            raise ValueError("target_ser must be in (0, 0.75)")
        for name in ("baud_hz", "receiver_bw_hz", "window_ui", "window_spacing_ui", "bin_fraction"):
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} must be more than 0")
        for name in ("threshold_range", "window_shift_ui", "scope_noise"):
            if not getattr(self, name) >= 0:
                raise ValueError(f"{name} must not be negative")
        if int(self.phase_step) < 1:
            raise ValueError("phase_step must be at least 1")

    @property
    def q_t(self) -> float:
        """Qt, given or from the target SER."""
        return float(self.qt) if self.qt is not None else qt_from_ser(self.target_ser)


class TdecqResult(NamedTuple):
    """One TDECQ measurement."""

    tdecq_db: float             # inf when no noise reaches the target (the eye is closed)
    ceq: float
    tdecq_less_ceq_db: float    # TDECQ - 10 log10(C_eq)
    sigma_g: float              # the largest added noise, before the equalizer
    r: float                    # sqrt(sigma_g^2 + S^2)
    oma: float                  # the OMA of TDECQ's equation
    oma_thresholds: float       # the OMA the thresholds are set from (OMA_TDECQ in the MMSE family)
    p_ave: float
    thresholds: np.ndarray      # the three thresholds used
    windows_ui: tuple           # centres of the two histograms or regions, UI from the symbol centre
    ser: float                  # max(SER_L, SER_R) at sigma_g
    taps: np.ndarray            # feed-forward taps, summing to 1
    dfe: np.ndarray             # feedback taps, in the capture's unit (empty without)
    b1: float                   # the feedback tap relative to the target gain (NaN without)
    b1_reference: float         # OMA_TDECQ / 2 measured at the result, beside the target gain b1 is taken against
    main: int                   # index of the main tap
    phase_ui: float             # MMSE: the sampling phase of the minimum; histogram: the eye centre; UI from the symbol centre
    per_phase_db: np.ndarray    # MMSE: TDECQ at each phase scanned; histogram: empty


class TdecqSearch(NamedTuple):
    """The outcome of :func:`min_tdecq`.

    ``converged``, ``restarts`` and ``simplex_spread`` are those of the last run: the last polish pass when one ran, else
    the search at the main position that won.
    """

    result: TdecqResult
    start_taps: np.ndarray
    start_tdecq_db: float
    converged: bool
    n_evaluations: int          # every TDECQ evaluation, the polish passes' included
    restarts: int               # the last run's restarts on non-convergence
    simplex_spread: float       # largest distance of a final simplex vertex from the best, in tap units (NaN without)
    algorithm: str
    per_main_db: dict           # best TDECQ per main tap position searched, the polished one after its passes
    polish_passes: int = 0      # passes run from the best point after the search (``polish``)
    polish_evaluations: int = 0  # the evaluations those passes took (within n_evaluations)


# ------------------------------------------------------------------ inputs and shared pieces

def capture(waveform, samples_per_ui, symbols, *, offset=None) -> CapturedWaveform:
    """A :class:`CapturedWaveform`: the waveform checked against its pattern, and aligned with it.

    Parameters
    ----------
    waveform : array_like
        Whole periods of the pattern, the reference receiver's output sampled ``samples_per_ui`` times per UI, sample 0
        anywhere in the pattern (the alignment is found).
    samples_per_ui : int
    symbols : array_like
        One period of the pattern, symbols 0 to 3, lowest level first.
    offset : int, optional
        Sample at the centre of the first symbol's UI; default the sample phase and delay whose samples correlate best
        with the symbols.

    Returns
    -------
    CapturedWaveform

    Examples
    --------
    >>> s = np.array([0, 3, 1, 2, 3, 3, 0, 1, 2, 2, 0, 3])
    >>> capture(np.roll(np.repeat(s / 3.0, 8), 5), 8, s).offset     # the first UI is samples 5 to 12
    9
    """
    r = np.asarray(waveform, dtype=float).ravel()
    s = np.asarray(symbols).astype(int).ravel()
    m = int(samples_per_ui)
    if m < 2:
        raise ValueError("samples_per_ui must be at least 2")
    if s.size == 0 or s.min() < 0 or s.max() > 3:
        raise ValueError("symbols are one period of a PAM4 pattern, 0 to 3")
    if r.size == 0 or r.size % (m * s.size):
        raise ValueError(f"the waveform is whole periods of the pattern: a multiple of {m * s.size} samples, not {r.size}")
    if not np.all(np.isfinite(r)):
        raise ValueError("the waveform has NaN or infinite samples")
    if offset is None:
        fold = r.reshape(-1, s.size * m).mean(axis=0)
        x = s - s.mean()
        fx = np.conj(np.fft.rfft(x))
        score = {}
        for j in range(m):
            z = fold[j::m] - fold[j::m].mean()
            corr = np.fft.irfft(np.fft.rfft(z) * fx, n=s.size)
            k = int(np.argmax(corr))
            score[(k * m + j) % fold.size] = float(corr[k])
        top = max(score, key=score.get)
        near = {o for o, v in score.items() if v >= score[top] - 1e-9 * abs(score[top])}
        lo, hi = top, top
        while (lo - 1) % fold.size in near and hi - lo < m:
            lo -= 1
        while (hi + 1) % fold.size in near and hi - lo < m:
            hi += 1
        offset = lo + (hi - lo + 1) // 2            # the middle of a flat top, as on a flat pulse
    return CapturedWaveform(r, m, s, int(offset) % r.size)


def _crossing_times(c: CapturedWaveform) -> tuple[np.ndarray, np.ndarray]:
    """The UIs of a capture that start with a crossing of its average, and each crossing's time from the nominal boundary, UI
    (linear interpolation between samples, the crossing nearest the boundary within half a UI)."""
    m = c.samples_per_ui
    r = c.waveform
    n_ui = r.size // m
    level = float(r.mean())
    sym = np.resize(c.symbols, n_ui)
    side = 2 * sym > sym.max()                                             # the upper half of the pattern's levels
    across = np.flatnonzero(side != np.roll(side, 1))                     # UI n starts with a crossing
    if across.size == 0:
        raise ValueError("the pattern never crosses its average: no clock to recover")
    half = m // 2
    start = c.offset - half                                                # the sample where UI 0 starts
    k = np.arange(-half, half + 1)
    idx = (start + across[:, None] * m + k[None, :]) % r.size
    d = r[idx] - level
    change = (d[:, :-1] < 0) != (d[:, 1:] < 0)
    dist = np.where(change, np.abs(k[:-1] + 0.5), np.inf)
    j = np.argmin(dist, axis=1)
    found = np.isfinite(dist[np.arange(across.size), j])
    if not found.any():
        raise ValueError("no crossing of the average found near the UI boundaries: no clock to recover")
    rows, j = np.flatnonzero(found), j[found]
    d0, d1 = d[rows, j], d[rows, j + 1]
    return across[found], (k[j] + d0 / (d0 - d1)) / m


def recover_clock(c: CapturedWaveform, baud_hz, corner_hz) -> tuple[CapturedWaveform, np.ndarray]:
    """The capture read on a clock recovered from it: a first-order loop, 20 dB per decade, with its corner at ``corner_hz``.

    The clock recovery unit of the TDECQ setups (IEEE 802.3-2022 121.8.5.1: a 4 MHz corner and a 20 dB/decade slope, which
    a software unit may implement; P802.3dj D3.3 180.9.6 and its exceptions). Each UI boundary the waveform crosses its average
    at (a symbol 0 or 1 next to a 2 or 3; on a two-level capture, a 0 next to a 1) gives the time of that crossing, by linear interpolation; a first-order loop
    follows those times, ``phi += g (t - phi)`` at each crossing, with ``g = 1 - exp(-2 pi corner_hz / (baud_hz d))`` and
    ``d`` the pattern's crossings per UI, so its jitter transfer is a low-pass at about the corner. It runs twice around the
    periodic capture and keeps the second turn, so it starts settled. The waveform is then read at each UI's recovered time,
    less the mean over the capture (linear interpolation between samples, the time interpolated between UI), so jitter slower
    than the corner leaves the eye and faster jitter stays, and a capture whose recovered time stays within 1e-9 UI of its
    mean is returned as it is.

    Parameters
    ----------
    c : CapturedWaveform
    baud_hz, corner_hz : float

    Returns
    -------
    CapturedWaveform
        The waveform read on the recovered clock, the same symbols and offset.
    numpy.ndarray
        The recovered clock's time per UI of the capture, UI from its mean (row n: the n-th UI after the offset).

    Raises
    ------
    ValueError
        A corner not above 0 or not below a tenth of the rate, or a waveform with no crossing.

    Examples
    --------
    Crossings that keep one time move nothing:

    >>> s = np.resize(np.array([0, 3, 3, 0, 3, 0, 0, 3]), 4096)
    >>> m = 16
    >>> clean = np.interp(np.arange(s.size * m) / m, np.arange(s.size) + 0.5, s / 3.0, period=s.size)
    >>> c = capture(clean, m, s[:8], offset=m // 2)
    >>> same, phi = recover_clock(c, 26.5625e9, 4e6)
    >>> bool(np.array_equal(same.waveform, c.waveform)), float(np.abs(phi).max())
    (True, 0.0)
    """
    m = c.samples_per_ui
    r = c.waveform
    n_ui = r.size // m
    if not 0 < float(corner_hz) < 0.1 * float(baud_hz):
        raise ValueError("corner_hz must be above 0 and below a tenth of the symbol rate")
    at, t = _crossing_times(c)                                            # UI from the nominal boundary
    t = t - t.mean()
    g = 1.0 - np.exp(-2.0 * np.pi * float(corner_hz) / (float(baud_hz) * at.size / n_ui))
    phi = signal.lfilter([g], [1.0, -(1.0 - g)], np.r_[t, t])[t.size:]   # the second turn
    per_ui = phi[np.searchsorted(at, np.arange(n_ui), side="right") - 1]   # held from each crossing on
    per_ui = per_ui - per_ui.mean()
    if np.max(np.abs(per_ui)) < 1e-9:
        return c, np.zeros(n_ui)
    centre = np.arange(n_ui) * m                                           # UI n's centre, samples after the offset
    lag = np.interp(np.arange(r.size), centre, per_ui * m, period=r.size)  # samples, per sample after the offset
    where = (c.offset + np.arange(r.size) + lag) % r.size
    lo = np.floor(where).astype(np.int64)
    frac = where - lo
    shifted = r[lo % r.size] * (1.0 - frac) + r[(lo + 1) % r.size] * frac
    return CapturedWaveform(np.roll(shifted, c.offset), m, c.symbols, c.offset), per_ui


def equalized_waveform(c: CapturedWaveform, taps, main, dfe=0.0, phase_ui=0.0) -> tuple[np.ndarray, np.ndarray]:
    """The capture through a reference equalizer on every sample, for its eye: tap k weights the waveform k - ``main`` UI
    earlier, and the feedback tap, fed the pattern's previous symbol (correct decisions, P802.3dj D3.3 180.9.6.3), is
    subtracted, that symbol changing half a UI before the sampling instant.

    Parameters
    ----------
    c : CapturedWaveform
    taps : array_like
        Feed-forward taps.
    main : int
        The main tap's index.
    dfe : float, default 0
        The feedback tap in the capture's unit (``TdecqResult.dfe[0]``).
    phase_ui : float, default 0
        The sampling instant, UI from the symbol centre (``TdecqResult.phase_ui``).

    Returns
    -------
    time_ui : numpy.ndarray
        Each sample's time in UI from the sampling instant of the capture's first UI: the sampling instants are the whole
        numbers, and ``time_ui - round(time_ui)`` is a sample's time from its own instant (fold it modulo 2 for an eye over two
        UI).
    y : numpy.ndarray

    Examples
    --------
    >>> s = np.array([0, 3, 1, 2, 3, 3, 0, 1, 2, 2, 0, 3])
    >>> c = capture(np.repeat(s / 3.0, 8), 8, s, offset=4)
    >>> u, y = equalized_waveform(c, [0.0, 1.0, 0.0], 1)
    >>> bool(np.array_equal(y, c.waveform)), float(u[4]), float(u[12]), float(u.max())
    (True, 0.0, 1.0, 11.375)
    """
    m = c.samples_per_ui
    r = c.waveform
    w = np.asarray(taps, dtype=float).ravel()
    y = np.zeros_like(r)
    for k, wk in enumerate(w):
        if wk:
            y = y + wk * np.roll(r, (k - int(main)) * m)
    v = (np.arange(r.size) - c.offset) / m - float(phase_ui)              # UI from the sampling instant of UI 0
    n = np.floor(v + 0.5).astype(np.int64)
    if dfe:
        n_ui = r.size // m
        x_prev = 2.0 * np.resize(c.symbols, n_ui)[(n - 1) % n_ui] / 3.0 - 1.0
        y = y - float(dfe) * x_prev
    return v, y


def qt_from_ser(ser) -> float:
    """Qt of a target symbol error ratio for Gray-mapped PAM4: ``sqrt(2) erfcinv(4 SER / 3)`` (P802.3dj D3.3 Eq.
    (180-15)).

    Examples
    --------
    >>> round(qt_from_ser(4.8e-4), 3), round(qt_from_ser(4.56e-4), 3), round(qt_from_ser(9.6e-3), 3)
    (3.414, 3.428, 2.489)
    """
    return float(np.sqrt(2.0) * erfcinv(4.0 * float(ser) / 3.0))


def reference_noise_autocorr(baud_hz, receiver_bw_hz, n_lags) -> np.ndarray:
    """Normalized autocorrelation, at lags of whole UI, of white noise through the fourth-order Bessel-Thomson response.

    The noise N(f) of C_eq (IEEE 802.3-2022 Eq. (121-9), P802.3dj D3.3 Eq. (180-9)), whose integral is 1: the
    autocorrelation of the filter's output from its state-space form (a Lyapunov solve for the variance, the matrix
    exponential over one UI for each lag), exact for the rational response.

    Parameters
    ----------
    baud_hz : float
    receiver_bw_hz : float
        3 dB frequency of the response.
    n_lags : int
        Lags 0 to ``n_lags - 1``.

    Returns
    -------
    numpy.ndarray
        ``rho[k]``, ``rho[0] = 1``.

    Examples
    --------
    >>> rho = reference_noise_autocorr(26.5625e9, 13.28125e9, 3)
    >>> float(rho[0]), bool(0 < rho[1] < 1)
    (1.0, True)
    """
    zpk = bessel_thomson_zpk(float(receiver_bw_hz) / _BT4_3DB, 4)
    poles = zpk.poles_rad_s / float(baud_hz)                 # time in UI: the state matrix is of order 1
    A, B, C, _ = signal.zpk2ss(np.zeros(0), poles, float(np.real(np.prod(-poles))))
    A, B, C = np.real(A), np.real(B), np.real(C)
    P = solve_continuous_lyapunov(A, -B @ B.T)
    step = expm(A)
    out, X = np.empty(int(n_lags)), P
    for k in range(int(n_lags)):
        out[k] = (C @ X @ C.T).item()
        X = step @ X
    return out / out[0]


def ceq(taps, rho) -> float:
    """C_eq: the feed-forward equalizer's RMS gain for the reference receiver's noise, ``sqrt(w' P w)``.

    ``P[i, j] = rho[|i - j|]`` (:func:`reference_noise_autocorr`): Equations (121-9) and (180-9) of the clauses, the
    integral of N(f) |H_eq(f)|^2 over frequency for a symbol-spaced equalizer, with N(f) and H_eq(0) normalized to 1.

    Examples
    --------
    >>> ceq([0.0, 1.0, 0.0], [1.0, 0.5, 0.1])
    1.0
    """
    w = np.asarray(taps, dtype=float)
    rho = np.asarray(rho, dtype=float)
    if rho.size < w.size:
        raise ValueError(f"rho needs {w.size} lags, has {rho.size}")
    lag = np.abs(np.arange(w.size)[:, None] - np.arange(w.size)[None, :])
    return float(np.sqrt(w @ rho[lag] @ w))


def _grid(c: CapturedWaveform):
    """The waveform as rows of one UI, row n the symbol n of the capture (its pattern index n mod N), column m // 2 the
    UI's centre; and the symbol of each row."""
    m = c.samples_per_ui
    r2 = np.roll(c.waveform, -(c.offset - m // 2)).reshape(-1, m)
    return r2, np.resize(c.symbols, r2.shape[0])


def _runs(sym, value, length):
    """Starts of every run of at least ``length`` symbols equal to ``value`` in a periodic sequence."""
    hit = sym == value
    if hit.all():
        raise ValueError("the pattern is one level only")
    first = int(np.argmin(hit))                       # a symbol that is not ``value``: no run wraps past it
    h = np.roll(hit, -first)
    d = np.diff(np.r_[0, h.astype(int), 0])
    starts, stops = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    keep = stops - starts >= length
    return (starts[keep] + first) % sym.size


def _run_samples(c: CapturedWaveform):
    """Flat sample indices (of the grid's rows) of the central 2 UI of the first 7 UI of every run of at least 7 threes,
    and of the first 6 UI of every run of at least 6 zeros (P802.3dj D3.3 180.9.5, the form of 802.3-2022 121.8.4)."""
    m, n_sym = c.samples_per_ui, c.waveform.size // c.samples_per_ui
    sym = np.resize(c.symbols, n_sym)
    three, zero = _runs(sym, 3, 7), _runs(sym, 0, 6)
    if three.size == 0 or zero.size == 0:
        raise ValueError("OMA needs a run of 7 threes and a run of 6 zeros in the pattern")
    span = np.arange(2 * m)
    p3 = ((three[:, None] + 2) * m + m // 2 + span[None, :]).ravel() % c.waveform.size
    p0 = ((zero[:, None] + 2) * m + span[None, :]).ravel() % c.waveform.size
    return p3, p0


def oma_outer(c: CapturedWaveform, waveform=None) -> float:
    """OMA_outer: the mean of the central 2 UI of the first 7 UI of every run of at least 7 threes, less that of the
    first 6 UI of every run of at least 6 zeros.

    The measurement of P802.3dj D3.3 180.9.5 for the SSPRQ pattern, and of IEEE 802.3-2022 121.8.4, which names a run of
    7 threes and a run of 6 zeros (every such run averaged here).

    Parameters
    ----------
    c : CapturedWaveform
    waveform : array_like, optional
        Another waveform on the capture's grid (rows of one UI as :func:`capture` aligned them), e.g. the equalized one;
        default the capture's.

    Examples
    --------
    >>> s = np.r_[[3] * 7, [0] * 6, [1, 2, 1, 2]]
    >>> c = capture(np.repeat(s / 3.0, 4), 4, s, offset=2)
    >>> round(oma_outer(c), 12)
    1.0
    """
    p3, p0 = outer_levels(c, waveform)
    return p3 - p0


def outer_levels(c: CapturedWaveform, waveform=None) -> tuple[float, float]:
    """P3 and P0 of the outer OMA (:func:`oma_outer`): the mean of the central 2 UI of the first 7 UI of every run of at least 7
    threes, and of the first 6 UI of every run of at least 6 zeros. Their ratio is the extinction ratio (IEEE 802.3-2022
    121.8.6, 140.7.8; P802.3dj D3.3 180.9.5).

    Parameters
    ----------
    c : CapturedWaveform
    waveform : array_like, optional
        As :func:`oma_outer`'s.

    Returns
    -------
    (float, float)
        P3 and P0, in the capture's unit.

    Examples
    --------
    >>> s = np.r_[[3] * 7, [0] * 6, [1, 2, 1, 2]]
    >>> c = capture(np.repeat(0.2 + s / 3.0, 4), 4, s, offset=2)
    >>> tuple(round(v, 12) for v in outer_levels(c))
    (1.2, 0.2)
    """
    p3, p0 = _run_samples(c)
    y = (np.roll(c.waveform, -(c.offset - c.samples_per_ui // 2)) if waveform is None else np.asarray(waveform, float).ravel())
    return float(y[p3].mean()), float(y[p0].mean())


def _q(x):
    return 0.5 * erfc(np.asarray(x) / np.sqrt(2.0))


def ser_histogram(samples, thresholds, sigma, bin_width) -> float:
    """The error ratio of one histogram as IEEE 802.3-2022 121.8.5.3 sums it: Equations (121-4), (121-5), (121-7),
    (121-8) for the three thresholds.

    The samples are put in bins of ``bin_width``; for each threshold, the cumulative fraction from the threshold outward
    (Equation (121-4)) is weighted by the Gaussian of RMS ``sigma`` centred on the threshold, integrated over each bin
    (Equation (121-5)), and summed. ``sigma`` is C_eq sigma_G. The sums run over every amplitude: the bins past the
    extreme samples are empty but their cumulative fraction is not, and they carry the outer levels' tails (the
    histogram's height boundaries, set beyond the extremes, make sure every sample is counted; they do not cut the
    Gaussian). Each sample counts as if it sat at its bin's inner edge, so the sum errs high by up to one bin.

    Parameters
    ----------
    samples : array_like
    thresholds : array_like
        The three thresholds.
    sigma : float
    bin_width : float

    Returns
    -------
    float

    Examples
    --------
    >>> y = np.repeat([-0.5, -1 / 6, 1 / 6, 0.5], 1000)
    >>> round(ser_histogram(y, [-1 / 3, 0.0, 1 / 3], (1 / 6) / 3.414, 1e-4) / 4.8e-4, 2)
    1.0
    """
    y = np.asarray(samples, dtype=float).ravel()
    dy = float(bin_width)
    lo = y.min() - dy
    k = np.floor((y - lo) / dy).astype(int)
    counts = np.bincount(k)
    F = counts / y.size
    centre = lo + (np.arange(F.size) + 0.5) * dy
    total = 0.0
    for t in np.asarray(thresholds, dtype=float):
        above = centre >= t
        # sum_i CF(y_i) G(y_i) = sum_k F_k * (the Gaussian's mass from bin k's inner edge outward)
        mass = np.where(above, _q((centre - dy / 2 - t) / sigma), _q((t - centre - dy / 2) / sigma))
        total += float(np.sum(F * mass))
    return total


def ser_per_sample(samples, symbols, thresholds, sigma) -> float:
    """The error ratio of a region as P802.3dj D3.3 Equations (180-8), (180-11) sum it: each sample's probability of
    crossing a threshold next to its known symbol, given Gaussian noise of RMS ``sigma`` (C_eq sigma_G), averaged.

    Examples
    --------
    >>> y = np.repeat([-0.5, -1 / 6, 1 / 6, 0.5], 1000)
    >>> x = np.repeat([0, 1, 2, 3], 1000)
    >>> round(ser_per_sample(y, x, [-1 / 3, 0.0, 1 / 3], (1 / 6) / 3.414) / 4.8e-4, 2)
    1.0
    """
    y = np.asarray(samples, dtype=float).ravel()
    x = np.asarray(symbols).astype(int).ravel()
    t = np.asarray(thresholds, dtype=float)
    p = np.zeros(y.size)
    for j in range(3):
        below, above = x == j, x == j + 1
        p[below] += _q((t[j] - y[below]) / sigma)
        p[above] += _q((y[above] - t[j]) / sigma)
    return float(p.mean())


# ------------------------------------------------------------------ the error ratio, fast, over thresholds and windows

class _Bins(NamedTuple):
    lo: float
    dy: float
    n: int


def _bin_index(bins: _Bins, y):
    return np.clip(np.floor((y - bins.lo) / bins.dy).astype(np.int64), 0, bins.n - 1)


def _moments(bins: _Bins, y, total):
    """Per bin: the fraction of ``total`` samples in it, and the sum of their offsets from its centre over ``total``."""
    k = _bin_index(bins, y)
    centre = bins.lo + (k + 0.5) * bins.dy
    return (np.bincount(k, minlength=bins.n) / total, np.bincount(k, weights=y - centre, minlength=bins.n) / total)


def _phi(u):
    return np.exp(-0.5 * u * u) / np.sqrt(2.0 * np.pi)


def _threshold_sums(above, below, bins: _Bins, t0, g0, sigma, signed):
    """Partial error ratio of one threshold at t0 + g dy, g = -g0..g0: the sum over samples of Q(d / sigma), d each
    sample's distance to the threshold (unsigned: every sample, as a histogram knows no symbols; signed: the samples of
    the symbol above it err below it, those below err above).

    Taken on bins as correlations with Q at the bins' centres, plus the first-order term of each bin's offset from its
    centre (``above``, ``below``: :func:`_moments`), so the bin width enters only at second order."""
    dy = bins.dy
    reach = int(np.ceil(8.0 * sigma / dy)) + g0 + 1           # beyond 8 sigma of every candidate: Q is 0 or 1
    kc = int(np.floor((t0 - bins.lo) / dy))
    k_lo, k_hi = max(kc - reach, 0), min(kc + reach, bins.n - 1)
    if k_lo > k_hi:
        k_lo = k_hi = min(max(kc, 0), bins.n - 1)
    n = k_hi - k_lo + 1
    e = bins.lo + (k_lo + 0.5) * dy - t0                      # bin k_lo's centre less the nominal threshold
    off = e + np.arange(-g0, n + g0) * dy                     # d for k - g = -g0 .. n - 1 + g0
    u = off / sigma
    win = sliding_window_view

    def side(kernel, slope, F):
        return win(kernel, n) @ F[0][k_lo:k_hi + 1] + win(slope, n) @ F[1][k_lo:k_hi + 1]

    if signed:
        dens = _phi(u) / sigma
        out = side(_q(u), -dens, above) + side(_q(-u), dens, below)
        out = out + above[0][:k_lo].sum() + below[0][k_hi + 1:].sum()   # far on the wrong side: certain errors
    else:
        out = side(_q(np.abs(u)), -np.sign(u) * _phi(u) / sigma, above)
    return out[::-1]                                          # index g + g0


def _minmax(left, right):
    """min over the three thresholds' grids of max(SER_L, SER_R); and the argmin (index per threshold)."""
    L = left[0][:, None, None] + left[1][None, :, None] + left[2][None, None, :]
    R = right[0][:, None, None] + right[1][None, :, None] + right[2][None, None, :]
    worst = np.maximum(L, R)
    k = int(np.argmin(worst))
    return float(worst.flat[k]), np.unravel_index(k, worst.shape)


def _solve_sigma(f, target, s0):
    """The sigma at which f, increasing, meets the target (the largest with f <= target); 0 when f stays above it as
    sigma goes to 0 (no noise can be added: the eye is closed). Bracketed from s0 with a growing step, then Brent's
    method on the logarithms to 1e-6 relative."""
    def g(log_s):
        return np.log(max(f(np.exp(log_s)), 1e-300)) - np.log(target)

    a = np.log(s0)
    ga = g(a)
    b, gb = a, ga
    step = 0.05
    for _ in range(200):
        if (ga <= 0) != (gb <= 0):
            break
        if ga > 0:
            b, gb = a, ga
            a -= step
            ga = g(a)
            if a < np.log(s0) - 30:
                return 0.0
        else:
            a, ga = b, gb
            b += step
            gb = g(b)
        step *= 1.6
    lo, hi = (a, b) if a < b else (b, a)
    root = optimize.brentq(g, lo, hi, xtol=1e-6)
    return float(np.exp(root))


def _window_columns(m, centre_ui, width_ui):
    """Column offsets (samples from the symbol centre, any integer) inside a window [centre - w/2, centre + w/2]."""
    lo, hi = centre_ui - width_ui / 2 - 1e-9, centre_ui + width_ui / 2 + 1e-9
    return np.arange(int(np.ceil(lo * m)), int(np.floor(hi * m)) + 1)


def _shifts(m, shift_ui):
    k = int(np.floor(shift_ui * m + 1e-9))
    return np.arange(-k, k + 1) / m


# ------------------------------------------------------------------ the histogram family

def _ffe_grid(r2, w, main):
    """The feed-forward equalizer on the whole waveform: tap k weights the waveform k - main UI earlier."""
    y = np.zeros_like(r2)
    for k, wk in enumerate(np.asarray(w, dtype=float)):
        if wk:
            y += wk * np.roll(r2, k - main, axis=0)
    return y


def _crossing_ui(y2, level):
    """The mean time of the waveform's crossings of ``level``, UI from the symbol centre (circular mean)."""
    m = y2.shape[1]
    y = y2.ravel() - level
    nxt = np.roll(y, -1)
    i = np.flatnonzero((y < 0) != (nxt < 0))
    if i.size == 0:
        raise ValueError("the waveform does not cross its average: no eye")
    t = i + y[i] / (y[i] - nxt[i])
    phase = 2 * np.pi * ((t % m) - m // 2) / m
    return float(np.angle(np.mean(np.exp(1j * phase))) / (2 * np.pi))


def _wrap(u):
    return (u + 0.5) % 1.0 - 0.5


def _check_eye(oma, span):
    """Refuse a waveform with no eye: an OMA that is not positive (inverted levels) or under 1 % of the peak-to-peak."""
    if not oma > _MIN_OMA_OF_SPAN * span:
        raise ValueError(f"no eye: the OMA ({oma:.4g}) is not positive or is under {_MIN_OMA_OF_SPAN:.0%} of the waveform's "
                         f"peak-to-peak ({span:.4g}): inverted levels, or an eye closed by the taps or the channel")


def tdecq_histogram(c: CapturedWaveform, taps, method: TdecqMethod) -> TdecqResult:
    """TDECQ by the histogram family at given feed-forward taps (IEEE 802.3-2022 121.8.5.3).

    The taps are applied to the whole waveform; the average power, the eye's mean crossing at it and the OMA
    (:func:`oma_outer`) are measured on the equalized waveform; the two histograms are centred 0.45 and 0.55 UI after
    the crossing and may move together by up to ``method.window_shift_ui``; the three thresholds start at the average
    power and a third of the OMA either side and may move by ``method.threshold_range`` of the OMA, the same for both
    histograms. sigma_G is the largest noise for which the larger histogram's error ratio, at the best thresholds and
    time, is the target: C_eq sigma_G of it at the equalizer's output. The error sums are those of :func:`ser_histogram`
    on fine bins (``method.bin_fraction``). A waveform whose OMA is not positive or is under 1 % of its peak-to-peak
    has no eye and is refused.

    Parameters
    ----------
    c : CapturedWaveform
    taps : array_like
        Feed-forward taps; they must sum to 1 (the clause's reference equalizer). Their largest is the main tap: the
        equalized waveform keeps its time.
    method : TdecqMethod
        Of the histogram family.

    Returns
    -------
    TdecqResult

    Examples
    --------
    A clean PAM4 eye measures 0 dB:

    >>> from linkelf.core.signal.dsp.taps import MainTapRule
    >>> from linkelf.core.signal.sources.symbols import prbs13q
    >>> s = prbs13q()
    >>> c = capture(np.repeat(s / 3.0, 32), 32, s, offset=16)
    >>> m = TdecqMethod("histogram", 26.5625e9, 13.28125e9, 4.8e-4, MainTapRule(5, (0, 1, 2), 0.8), 0.01)
    >>> abs(tdecq_histogram(c, [0, 1, 0, 0, 0], m).tdecq_db) < 1e-3
    True
    """
    if method.family != "histogram":
        raise ValueError("tdecq_histogram takes a method of the histogram family")
    w = np.asarray(taps, dtype=float).ravel()
    if w.size != method.tap_rule.n_taps:
        raise ValueError(f"the rule has {method.tap_rule.n_taps} taps, not {w.size}")
    if not abs(w.sum() - 1.0) <= 1e-9:
        raise ValueError(f"the reference equalizer's taps sum to 1, not {w.sum():.12g}")
    m = c.samples_per_ui
    main = int(np.argmax(np.abs(w)))
    r2, _ = _grid(c)
    y2 = _ffe_grid(r2, w, main)
    p_ave = float(y2.mean())
    oma = oma_outer(c, y2)
    _check_eye(oma, float(y2.max() - y2.min()))
    rho = reference_noise_autocorr(method.baud_hz, method.receiver_bw_hz, w.size)
    c_eq = ceq(w, rho)
    crossing = _crossing_ui(y2, p_ave)
    centre = _wrap(crossing + 0.5)
    half = method.window_spacing_ui / 2
    dy = method.bin_fraction * oma
    bins = _Bins(float(y2.min()) - dy, dy, int(np.ceil((y2.max() - y2.min()) / dy)) + 3)
    flat = y2.ravel()
    t0 = np.array([p_ave - oma / 3, p_ave, p_ave + oma / 3])
    g0 = int(np.floor(method.threshold_range * oma / dy + 1e-9))
    windows = []
    for shift in _shifts(m, method.window_shift_ui):
        hist = []
        for side in (-half, half):
            cols = _window_columns(m, centre + side + shift, method.window_ui)
            if cols.size == 0:
                raise ValueError(f"no sample phase falls in a {method.window_ui} UI window at {m} samples per UI")
            idx = ((np.arange(r2.shape[0])[:, None] * m + m // 2 + cols[None, :]) % flat.size).ravel()
            hist.append(_moments(bins, flat[idx], idx.size))
        windows.append((shift, hist))

    def worst(sigma, full=False):
        s = c_eq * sigma
        best = (np.inf, None, None)
        for shift, (fl, fr) in windows:
            left = [_threshold_sums(fl, None, bins, t, g0, s, False) for t in t0]
            right = [_threshold_sums(fr, None, bins, t, g0, s, False) for t in t0]
            v, at = _minmax(left, right)
            if v < best[0]:
                best = (v, shift, at)
        return best if full else best[0]

    s0 = oma / (6 * method.q_t * c_eq)
    sigma_g = _solve_sigma(worst, method.target_ser, s0)
    ser, shift, at = worst(sigma_g if sigma_g > 0 else s0 * 1e-6, full=True)
    thresholds = t0 + (np.asarray(at) - g0) * dy
    return _result(sigma_g, c_eq, oma, oma, p_ave, thresholds, (centre - half + shift, centre + half + shift), ser, w,
                   np.zeros(0), np.nan, np.nan, main, centre, np.zeros(0), method)


def _result(sigma_g, c_eq, oma, oma_th, p_ave, thresholds, windows, ser, w, b, b1, b1_ref, main, phase, per_phase, method):
    r = float(np.hypot(sigma_g, method.scope_noise))
    tdecq_db = float(10 * np.log10(oma / (6 * method.q_t * r))) if r > 0 else np.inf
    return TdecqResult(tdecq_db, float(c_eq), tdecq_db - 10 * np.log10(c_eq), float(sigma_g), r, float(oma), float(oma_th),
                       float(p_ave), np.asarray(thresholds, dtype=float), tuple(float(u) for u in windows), float(ser),
                       np.asarray(w, dtype=float), np.asarray(b, dtype=float), float(b1), float(b1_ref), int(main),
                       float(phase), np.asarray(per_phase, dtype=float))


# ------------------------------------------------------------------ the MMSE family

class _PhaseStats(NamedTuple):
    cz: np.ndarray              # autocorrelation of the mean-removed samples, lags 0.. (circular)
    czx: np.ndarray             # E[z_(n-i) x_n] for i = -n_pre_max .. n_taps
    s2: float                   # symbol power of the mean-removed symbols
    rho_x1: float               # E[x_(n-1) x_n] / s2


def _phase_stats(z, x, n_lags, i_lo, i_hi):
    zt, xt = z - z.mean(), x - x.mean()
    n = z.size
    fz, fx = np.fft.rfft(zt), np.fft.rfft(xt)
    cz = np.fft.irfft(fz * np.conj(fz), n=n)[:n_lags] / n
    cross = np.fft.irfft(np.conj(fz) * fx, n=n) / n          # cross[i] = E[z_(n-i) x_n]
    s2 = float(np.mean(xt * xt))
    rho_x1 = float(np.mean(np.roll(xt, 1) * xt)) / s2
    return _PhaseStats(cz, cross[np.arange(i_lo, i_hi + 1) % n], s2, rho_x1)


def _system(st: _PhaseStats, n_taps, main, n_dfe, sigma, rho, i_lo):
    """R, h0, Hb and symbol_corr of :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe` for taps at offsets -main ..
    n_taps - 1 - main, with the trial noise sigma^2 rho added: the normal equations of the least-squares fit on the
    captured pattern. Its symbols are not independent (SSPRQ's lag-1 correlation is about 0.05), so the correlation of
    the fed-back symbol with the decided one goes in as ``symbol_corr``."""
    k = np.arange(n_taps)
    lag = np.abs(k[:, None] - k[None, :])
    R = (st.cz[lag] + sigma * sigma * rho[lag]) / st.s2
    off = k - main
    h0 = st.czx[off - i_lo] / st.s2
    Hb = np.zeros((n_dfe, n_taps))
    if n_dfe:
        Hb[0] = st.czx[off - 1 - i_lo] / st.s2
    return R, h0, Hb, (np.full(n_dfe, st.rho_x1) if n_dfe else None)


def _cost(R, h0, Hb, symbol_corr, w, b):
    """1 / SINR of taps (w, b): the error power left beside the decided symbol over that symbol's power, the gain on it
    ``h0 . w - b . symbol_corr`` (the fed-back symbols carry part of the decided one when they correlate). Infinite where that gain
    is zero or below it: a feedback tap held at a value the taps can meet only by giving the symbol no gain, or taps that turn the
    decided symbol over (the ratio would read such taps by the gain's square, as if they kept its sign)."""
    g = float(h0 @ w) - (float(b @ symbol_corr) if symbol_corr is not None and b.size else 0.0)
    if g <= 0.0:
        return np.inf
    power = float(w @ R @ w + b @ b - 2 * w @ Hb.T @ b)
    return (power - g * g) / (g * g)


def _solve_main(R, h0, Hb, symbol_corr, rule, main):
    """The MMSE taps for one main position: the feedback tap free in its range, and when that breaks a limit coupled
    with it, the best taps with it held, by a bounded search over it."""
    n_dfe = Hb.shape[0]

    def solve(b1=None):
        h = mmse_ffe_dfe(R, h0, Hb, normalize="sum", constraints=rule.constraints(main, b1), symbol_corr=symbol_corr)
        return (h, _cost(R, h0, Hb, symbol_corr, h.w, h.b)) if np.all(np.isfinite(h.w)) else (h, np.inf)

    t, cost = solve()
    if not np.isfinite(cost):
        return None
    if n_dfe == 0:
        return t.w, t.b, cost
    b1 = float(t.b[0] / (h0 @ t.w))
    if constraint_violation(rule.constraints(main, b1), t.w, t.b, h0) <= 1e-9:
        return t.w, t.b, cost
    grid = np.linspace(rule.b1_min, rule.b1_max, 12)
    costs = [solve(float(v))[1] for v in grid]
    k = int(np.argmin(costs))
    if not np.isfinite(costs[k]):
        return None
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, grid.size - 1)]
    r = optimize.minimize_scalar(lambda v: solve(float(v))[1], bounds=(lo, hi), method="bounded", options={"xatol": 1e-6})
    t, cost = solve(float(r.x if r.fun <= costs[k] else grid[k]))
    return t.w, t.b, cost


def mmse_reference_taps(system, rule):
    """The MMSE family's reference equalizer: over the rule's main positions, the MMSE taps scaled so the feed-forward
    taps sum to 1, inside the rule's limits (P802.3dj D3.3 180.9.6.3, 180.9.6.4).

    The clause asks for the taps of least mean squared error between the equalizer's output, its mean removed, and the
    symbols scaled so that the feed-forward taps sum to 1: the least-squares taps for the symbols, rescaled
    (``normalize="sum"`` of :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`), the rule's rows at each
    main position taken on the rescaled taps. The feedback tap b(1) is relative to the cursor gain ``h0 . w``, which
    stands for the clause's OMA_TDECQ / 2 (they agree on an equalized eye; :func:`tdecq_mmse` records both). A limit that
    couples b(1) with the main tap (the main tap's floor, the pre/post-cursor difference) is linear only with b(1) held:
    when the taps with it free break one, a bounded search over it finds the best held value. The main position kept is
    the one of least error relative to the signal (1 / SINR).

    Parameters
    ----------
    system : callable
        ``system(main)`` gives ``(R, h0, Hb)`` or ``(R, h0, Hb, symbol_corr)`` of
        :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe` for the main tap at ``main``.
    rule : MainTapRule or RatioTapRule

    Returns
    -------
    tuple or None
        ``(w, b, main, cost)``: the taps, the main position and 1 / SINR; None if no taps meet the rule.

    Examples
    --------
    >>> from linkelf.core.signal.dsp.taps import MainTapRule, mmse_system
    >>> def system(main):
    ...     return mmse_system([0.0, 1.0, 0.3], 0.01 * 0.5 ** np.arange(8), 1 + main, 0, np.arange(5), 5 / 9)
    >>> w, b, main, cost = mmse_reference_taps(system, MainTapRule(5, (0, 1, 2), 0.8))
    >>> round(float(w.sum()), 12), bool(w[main] >= 0.8)
    (1.0, True)
    """
    best = None
    for main in rule.main_positions:
        sysm = tuple(system(int(main)))
        R, h0, Hb = sysm[:3]
        got = _solve_main(R, h0, Hb, sysm[3] if len(sysm) > 3 else None, rule, int(main))
        if got is not None and (best is None or got[2] < best[3]):
            best = (got[0], got[1], int(main), got[2])
    return best


def tdecq_mmse(c: CapturedWaveform, method: TdecqMethod, *, taps=None) -> TdecqResult:
    """TDECQ by the MMSE family (P802.3dj D3.3 180.9.6.4): the minimum over the sampling phase.

    At each sampling phase phi0 (every ``method.phase_step``-th sample of a UI) and each trial noise sigma_G:

    - the taps are :func:`mmse_reference_taps` for the samples at phi0, with the trial noise (white through the
      reference receiver's Bessel-Thomson response, :func:`reference_noise_autocorr`) added before the equalizer;
    - the taps equalize the waveform at every sample phase, the feedback tap subtracting its weight times the previous
      symbol (correct decisions), so the eye is the oversampled equalized waveform; its average power and OMA_TDECQ
      (:func:`oma_outer`) set the nominal thresholds, which move by ``method.threshold_range`` of OMA_TDECQ;
    - the left and right regions are ``method.window_ui`` wide, centred ``window_spacing_ui / 2`` before and after
      phi0, and may move together by ``method.window_shift_ui``; each sample's error probability given its symbol
      (:func:`ser_per_sample`, on fine bins) is averaged per region;
    - sigma_G is the trial noise at which the larger region's error ratio, at the best thresholds and shift, is the
      target.

    TDECQ(phi0) uses the OMA of the captured (unequalized) waveform, 180.9.5; TDECQ is the least over phi0.

    Parameters
    ----------
    c : CapturedWaveform
    method : TdecqMethod
        Of the MMSE family.
    taps : (array_like, array_like), optional
        Feed-forward taps (summing to 1) and feedback taps (in the capture's unit), held at every phase and trial noise
        instead of the MMSE solve: a check of the measurement at known taps.

    Returns
    -------
    TdecqResult
        At the phase of the minimum, with ``per_phase_db`` the scan.

    Examples
    --------
    >>> from linkelf.core.signal.dsp.taps import MainTapRule
    >>> from linkelf.core.signal.sources.symbols import prbs13q
    >>> s = prbs13q()
    >>> c = capture(np.repeat(s / 3.0, 16), 16, s, offset=8)
    >>> m = TdecqMethod("mmse", 106.25e9, 53.125e9, 4.56e-4, MainTapRule(5, (1,), 0.8), 0.02, window_ui=0.06, phase_step=4)
    >>> abs(tdecq_mmse(c, m).tdecq_db) < 0.02
    True
    """
    if method.family != "mmse":
        raise ValueError("tdecq_mmse takes a method of the MMSE family")
    rule = method.tap_rule
    m = c.samples_per_ui
    n_taps, n_dfe = rule.n_taps, rule.n_dfe
    if taps is not None:
        w_fix = np.asarray(taps[0], dtype=float).ravel()
        b_fix = np.asarray(taps[1], dtype=float).ravel()
        if w_fix.size != n_taps or b_fix.size != n_dfe:
            raise ValueError(f"the rule has {n_taps} feed-forward and {n_dfe} feedback taps")
        if not abs(w_fix.sum() - 1.0) <= 1e-9:
            raise ValueError(f"the feed-forward taps sum to 1, not {w_fix.sum():.12g}")
    r2, sym = _grid(c)
    flat = r2.ravel()
    n_rows = r2.shape[0]
    x = 2.0 * sym / 3.0 - 1.0
    x_prev = np.roll(x, 1)
    oma = oma_outer(c)
    _check_eye(oma, float(flat.max() - flat.min()))
    p3, p0 = _run_samples(c)
    mains = (int(np.argmax(np.abs(w_fix))),) if taps is not None else tuple(int(p) for p in rule.main_positions)
    i_lo, i_hi = -max(mains) - 1, n_taps
    rho = reference_noise_autocorr(method.baud_hz, method.receiver_bw_hz, n_taps)
    half = method.window_spacing_ui / 2
    shifts = _shifts(m, method.window_shift_ui)
    dy = method.bin_fraction * oma
    lo_y, hi_y = float(flat.min()), float(flat.max())
    span = hi_y - lo_y

    def column(cc):
        return flat[(np.arange(n_rows) * m + m // 2 + cc) % flat.size]

    def equalize(z_or_idx, w, b, main):
        out = np.zeros(n_rows)
        for k, wk in enumerate(w):
            if wk:
                out += wk * np.roll(z_or_idx, k - main)
        if b.size:
            out -= b[0] * x_prev
        return out

    per_phase, best, last = [], None, None
    phases = np.sort((np.arange(0, m, int(method.phase_step)) + m // 2) % m - m // 2)   # a grid through the centre
    for c0 in phases:
        z = column(c0)
        st = _phase_stats(z, x, n_taps, i_lo, i_hi)
        zcols = {}
        cache = {}

        def solve(sigma):
            key = float(sigma)
            if key in cache:
                return cache[key]
            if taps is not None:
                got = (w_fix, b_fix, mains[0])
            else:
                eq = mmse_reference_taps(lambda p: _system(st, n_taps, p, n_dfe, sigma, rho, i_lo), rule)
                got = None if eq is None else eq[:3]
            cache[key] = got
            return got

        def measure(sigma, full=False):
            got = solve(sigma)
            if got is None:
                return (np.inf, None) if full else np.inf
            w, b, main = got
            c_eq = ceq(w, rho)
            # the oversampled equalized waveform's average and OMA_TDECQ (feedback constant along each run)
            ffe_runs = np.zeros(p3.size + p0.size)
            idx = np.r_[p3, p0]
            for k, wk in enumerate(w):
                if wk:
                    ffe_runs += wk * flat[(idx - (k - main) * m) % flat.size]
            bb = float(b[0]) if b.size else 0.0
            oma_t = float(ffe_runs[:p3.size].mean() - ffe_runs[p3.size:].mean()) - 2 * bb
            p_ave = float(flat.mean()) - bb * float(x.mean())
            if not oma_t > 0:
                return (np.inf, None) if full else np.inf
            t0 = np.array([p_ave - oma_t / 3, p_ave, p_ave + oma_t / 3])
            g0 = int(np.floor(method.threshold_range * oma_t / dy + 1e-9))
            bins = _Bins(lo_y - 0.5 * span - dy, dy, int(np.ceil(2.0 * span / dy)) + 3)
            ys = {}
            best_v = (np.inf, None)
            for shift in shifts:
                sides = []
                for side in (-half, half):
                    cc = _window_columns(m, c0 / m + side + shift, method.window_ui)
                    if cc.size == 0:
                        raise ValueError(f"no sample phase falls in a {method.window_ui} UI region at {m} samples per UI")
                    for k in cc:
                        k = int(k)
                        if k not in ys:
                            if k not in zcols:
                                zcols[k] = column(k)
                            ys[k] = equalize(zcols[k], w, b, main)
                    yy = np.concatenate([ys[int(k)] for k in cc])
                    xx = np.tile(sym, cc.size)
                    F = [_moments(bins, yy[xx == v], yy.size) for v in range(4)]
                    sides.append([_threshold_sums(F[j + 1], F[j], bins, t0[j], g0, c_eq * sigma, True) for j in range(3)])
                v, at = _minmax(*sides)
                if v < best_v[0]:
                    best_v = (v, (shift, at, t0, g0, p_ave, oma_t, w, b, main, c_eq))
            return best_v if full else best_v[0]

        s0 = last if last else oma / (6 * method.q_t)
        sigma_g = _solve_sigma(measure, method.target_ser, s0)
        last = sigma_g if sigma_g > 0 else last
        if sigma_g <= 0:
            per_phase.append(np.inf)
            continue
        ser, info = measure(sigma_g, full=True)
        if info is None:
            per_phase.append(np.inf)
            continue
        shift, at, t0, g0, p_ave, oma_t, w, b, main, c_eq = info
        th = t0 + (np.asarray(at) - g0) * dy
        bb = float(b[0]) if b.size else 0.0
        g = float(st.czx[np.arange(n_taps) - main - i_lo] @ w) / st.s2   # the target gain h0 . w
        res = _result(sigma_g, c_eq, oma, oma_t, p_ave, th, (c0 / m - half + shift, c0 / m + half + shift), ser, w, b,
                      bb / g if b.size and g else np.nan, oma_t / 2 if b.size else np.nan, main, c0 / m, np.zeros(0), method)
        per_phase.append(res.tdecq_db)
        if best is None or res.tdecq_db < best.tdecq_db:
            best = res
    if best is None:
        nan = np.full(3, np.nan)
        return TdecqResult(np.inf, np.nan, np.nan, 0.0, method.scope_noise, oma, np.nan, np.nan, nan, (np.nan, np.nan),
                           np.nan, np.full(n_taps, np.nan), np.full(n_dfe, np.nan), np.nan, np.nan, -1, np.nan,
                           np.asarray(per_phase))
    return best._replace(per_phase_db=np.asarray(per_phase, dtype=float))


def tdecq(c: CapturedWaveform, method: TdecqMethod, *, taps=None, **search):
    """TDECQ of a capture by its method's family: :func:`tdecq_mmse`, or for the histogram family :func:`tdecq_histogram`
    at ``taps`` when given and else the taps of :func:`min_tdecq` (``search`` its options).

    Returns
    -------
    TdecqResult
    """
    if method.family == "mmse":
        return tdecq_mmse(c, method, taps=taps)
    if taps is not None:
        return tdecq_histogram(c, taps, method)
    return min_tdecq(c, method, **search).result


# ------------------------------------------------------------------ min_tdecq: the histogram family's tap search

def _eye_centre_column(c: CapturedWaveform):
    """Sample offset of the unequalized eye's centre from the symbol centre: half a UI after its mean crossing."""
    r2, _ = _grid(c)
    return int(np.round(_wrap(_crossing_ui(r2, float(r2.mean())) + 0.5) * c.samples_per_ui))


def _mmse_start(c: CapturedWaveform, method: TdecqMethod, main):
    """The MMSE start of :func:`min_tdecq`: the unit-sum MMSE taps at the eye's centre, the rule's rows at ``main``,
    with trial noise of the clean eye's sigma_G (OMA / (6 Qt)) through the reference receiver's response."""
    rule = method.tap_rule
    m = c.samples_per_ui
    r2, sym = _grid(c)
    flat = r2.ravel()
    z = flat[(np.arange(r2.shape[0]) * m + m // 2 + _eye_centre_column(c)) % flat.size]
    x = 2.0 * sym / 3.0 - 1.0
    n = rule.n_taps
    st = _phase_stats(z, x, n, -main - 1, n)
    rho = reference_noise_autocorr(method.baud_hz, method.receiver_bw_hz, n)
    sigma = oma_outer(c) / (6 * method.q_t)
    R, h0, Hb, _ = _system(st, n, main, 0, sigma, rho, -main - 1)
    t = mmse_ffe_dfe(R, h0, Hb, normalize="sum", constraints=rule.constraints(main))
    return t.w if np.all(np.isfinite(t.w)) else None


def min_tdecq(c: CapturedWaveform, method: TdecqMethod, start="mmse", algorithm="nelder-mead", tol=1e-3, restarts=1,
              on_fail="warn", *, maxiter=None, box=1.0, seed=0, simplex_step=0.1, polish=None) -> TdecqSearch:
    """The histogram family's reference equalizer: the taps of least TDECQ under the rule.

    For each permitted main position: from the start, ``algorithm`` minimizes :func:`tdecq_histogram` over the other
    taps, the main tap set by the sum rule (taps summing to 1) and a trial outside the rule's rows scored as infeasible
    (1000 dB plus the violation) and one with no eye (refused by the measurement) as 2000 dB; the thresholds and the
    histograms' time are its inner search. The best position wins, and the search then runs ``polish`` more times from
    its best taps at their main position, each from the last one's best.
    IEEE 802.3-2022 121.8.5.3 describes an iteration over the taps as one way; any search that finds the least TDECQ is
    the measurement.

    Parameters
    ----------
    c : CapturedWaveform
    method : TdecqMethod
        Of the histogram family, with a :class:`~linkelf.core.signal.dsp.taps.MainTapRule`.
    start : "mmse" or array_like, default "mmse"
        ``"mmse"``: per main position, the unit-sum MMSE taps under the rule's rows at the eye's centre with trial noise
        OMA / (6 Qt) (``normalize="sum"`` of :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`). Taps: one start, its
        largest tap the main one; they must meet the rule.
    algorithm : {"nelder-mead", "powell", "differential-evolution"}, default "nelder-mead"
        SciPy's Nelder-Mead (bounded, its initial simplex ``simplex_step`` around the start), Powell (bounded) or
        differential evolution (seeded with the start), each on the box ``[-box, box]`` per free tap.
    tol : float, default 1e-3
        Nelder-Mead: tolerance on TDECQ (dB) and on the taps; Powell: on TDECQ; differential evolution: relative.
    restarts : int, default 1
        Within each run (the search at a main position, and each polish pass): when it does not converge, it runs again
        from its best point with a fresh simplex (a fresh start for Powell and differential evolution), up to this many
        times.
    on_fail : {"warn", "raise"}, default "warn"
        The last run (the last polish pass when one ran) not converged after its restarts: return the best point with
        ``converged=False`` and a :class:`TdecqNotConvergedWarning`, or raise (for compliance runs).
    maxiter : int, optional
        Iterations per run; SciPy's default when None.
    box : float, default 1.0
        Bound on each tap other than the main one.
    seed : int, default 0
        Differential evolution's seed.
    simplex_step : float, default 0.1
        Nelder-Mead's initial simplex: the start, and the start moved by this much along each free tap. TDECQ is only
        piecewise smooth in the taps (its inner search moves the windows by whole samples and the thresholds on a grid),
        and a small simplex settles on a step: on two of four captures a 0.02 simplex stopped 0.07 and 0.08 dB above
        the least TDECQ, which 0.05 to 0.2 reached in fewer evaluations.
    polish : int, optional
        Polish passes: after the search, ``algorithm`` runs again from the best taps found, at their main position, with
        a fresh simplex of ``simplex_step`` (a fresh start for Powell and differential evolution), even when the search
        reported convergence; each pass starts from the last one's best, has its own restarts, and its point is kept
        only when no worse, so a pass never raises TDECQ. ``0``: the search alone. Default
        :data:`MIN_TDECQ_POLISH` by algorithm (LinkElf's choice: 121.8.5.3 leaves the search open): one
        pass for Nelder-Mead, which on a step of TDECQ can report convergence above the least (the search alone was
        within 0.01 dB of the best of four algorithms on 4 of 8 captures, 0.12 dB above it at worst; with one pass on
        8 of 8, 0.007 dB at worst, for about 1.3 times the evaluations); none for Powell and differential evolution,
        which keep their results (the evidence measured Nelder-Mead; a pass can be asked of them).

    Returns
    -------
    TdecqSearch

    Raises
    ------
    ValueError
        A start outside the rule, an unknown algorithm or ``on_fail``, a method of the other family, a ``polish`` that
        is not a count (a negative number, a non-integer or a bool).
    RuntimeError
        ``on_fail="raise"`` and no convergence; or a result worse than its start (a bug).
    """
    if method.family != "histogram":
        raise ValueError("min_tdecq searches the histogram family's taps; the MMSE family solves them")
    if algorithm not in MIN_TDECQ_ALGORITHMS:
        raise ValueError(f"algorithm must be one of {MIN_TDECQ_ALGORITHMS}, not {algorithm!r}")
    if on_fail not in ("warn", "raise"):
        raise ValueError(f"on_fail must be 'warn' or 'raise', not {on_fail!r}")
    passes = MIN_TDECQ_POLISH[algorithm] if polish is None else polish
    if isinstance(passes, (bool, np.bool_)) or not isinstance(passes, (int, np.integer)) or passes < 0:
        raise ValueError(f"polish is a count of passes (0, 1, 2, ...), not {polish!r}")
    passes = int(passes)
    rule = method.tap_rule
    n = rule.n_taps
    if isinstance(start, str):
        if start != "mmse":
            raise ValueError(f"start must be 'mmse' or taps, not {start!r}")
        starts = {}
        for p in rule.main_positions:
            w = _mmse_start(c, method, int(p))
            if w is not None:
                starts[int(p)] = w
        if not starts:
            raise ValueError("no MMSE start meets the rule at any main position")
    else:
        w = np.asarray(start, dtype=float).ravel()
        p = int(np.argmax(np.abs(w)))
        if w.size != n or p not in rule.main_positions or not abs(w.sum() - 1.0) <= 1e-9 \
                or constraint_violation(rule.constraints(p), w, ()) > 1e-12:
            raise ValueError("the start taps do not meet the rule (size, main position, sum of 1, limits)")
        starts = {p: w}

    evaluations = [0]

    def taps_of(free, main):
        w = np.insert(np.asarray(free, dtype=float), main, 0.0)
        w[main] = 1.0 - w.sum()
        return w

    def score(free, main):
        evaluations[0] += 1
        w = taps_of(free, main)
        bad = constraint_violation(rule.constraints(main), w, ())
        if bad > 0:
            return 1e3 + 1e3 * bad
        try:
            return tdecq_histogram(c, w, method).tdecq_db
        except ValueError:                          # taps that close the eye entirely: no OMA, no crossing
            return 2e3

    def run(x, fx, main):
        """One run from the free taps ``x`` (TDECQ ``fx``) at ``main``, restarted from its best point while it does not
        converge: its best point and TDECQ (``x`` kept unless a point is no worse), convergence, restarts, spread."""
        bounds = [(-box, box)] * x.size
        converged, used, spread = False, 0, np.nan
        for attempt in range(int(restarts) + 1):
            used = attempt
            opts = {} if maxiter is None else {"maxiter": int(maxiter)}
            if algorithm == "nelder-mead":
                simplex = np.vstack([x] + [x + float(simplex_step) * np.eye(x.size)[i] for i in range(x.size)])
                res = optimize.minimize(score, x, args=(main,), method="Nelder-Mead", bounds=bounds,
                                        options={"xatol": tol, "fatol": tol, "initial_simplex": simplex, **opts})
                verts = res.final_simplex[0]
                spread = float(np.max(np.abs(verts - verts[0])))
            elif algorithm == "powell":
                res = optimize.minimize(score, x, args=(main,), method="Powell", bounds=bounds,
                                        options={"ftol": tol, "xtol": tol, **opts})
            else:
                res = optimize.differential_evolution(score, bounds, args=(main,), x0=x, tol=tol, seed=seed, polish=False,
                                                      **opts)
            if res.fun <= fx:
                x, fx = np.asarray(res.x, dtype=float), float(res.fun)
            converged = bool(res.success)
            if converged:
                break
        return x, fx, (converged, used, spread)

    best_all, per_main, start_best, record = None, {}, None, None
    for main, w0 in starts.items():
        free0 = np.delete(w0, main)
        f0 = score(free0, main)
        if start_best is None or f0 < start_best[1]:
            start_best = (w0, f0)
        x, fx, ran = run(free0, f0, main)
        per_main[main] = fx
        if best_all is None or fx < best_all[1]:
            best_all = (x, fx, main)
            record = ran
    x, fx, main = best_all
    searched = evaluations[0]
    for _ in range(passes):                         # again from the best point, even when converged
        x, fx, record = run(x, fx, main)
    per_main[main] = fx
    w_best = taps_of(x, main)
    converged, used, spread = record
    result = tdecq_histogram(c, w_best, method)
    if result.tdecq_db > start_best[1] + 1e-9:
        raise RuntimeError(f"min_tdecq: the result ({result.tdecq_db:.6f} dB) is worse than its start "
                           f"({start_best[1]:.6f} dB): a bug")
    if not converged:
        where = " in its last polish pass" if passes else ""
        msg = f"min_tdecq ({algorithm}) did not converge after {used} restart(s){where}; the best point found is returned"
        if on_fail == "raise":
            raise RuntimeError(msg)
        warnings.warn(msg, TdecqNotConvergedWarning, stacklevel=2)
    return TdecqSearch(result, start_best[0], float(start_best[1]), converged, evaluations[0], used, spread, algorithm,
                       per_main, passes, evaluations[0] - searched)
