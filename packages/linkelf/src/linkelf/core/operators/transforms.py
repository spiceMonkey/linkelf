"""Responses: frequency response to impulse response, and pulse and step views.

:func:`impulse_from_response` turns a one-sided frequency response into a real impulse response, with
an optional causality projection (:func:`causal_project`) and tail truncation (:func:`truncate_tail`).
The TDR helpers drive an impulse response with an edge (:func:`~linkelf.core.analysis.tdr.tdr_edge_drive`,
:func:`drive_response`) and read impedance from the reflected voltage (:func:`~linkelf.core.analysis.tdr.impedance_from_step`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import signal

from linkelf.core.operators.numeric import _vector, round_half_away

__all__ = ["ImpulseResponse", "causal_project", "impulse_from_response", "truncate_tail", "drive_response",
           "mirror_spectrum", "power_spectrum", "fit_length", "symbol_spaced", "boxcar_pulse", "phase_samples", "minimum_phase_response"]


class ImpulseResponse(NamedTuple):
    ir: np.ndarray
    causality_correction_db: float
    truncation_db: float
    threshold_samples: int = 0      # what the threshold alone keeps; more than ir.size when a length limit cut it
    dropped_energy: float = 0.0     # the dropped tail's share of the response's energy


# ------------------------------------------------------------------ response -> impulse

def causal_project(ir, mag_half, pulse_tol, rel_tol, diff_tol, *, shifted_gate=False):
    """Causal time response with a given magnitude spectrum, by alternating projections.

    Gate in time, restore the magnitude in frequency, repeat (Quatieri and Oppenheim, IEEE Trans.
    ASSP-29, 1981). The gate keeps the samples from the first one above ``pulse_tol * max|ir|`` (in the
    first half of the record) up to half the record.

    Parameters
    ----------
    ir : numpy.ndarray
        Starting time response, length n (even).
    mag_half : numpy.ndarray
        Target magnitude on the n/2 + 1 one-sided bins.
    pulse_tol : float
        Gate start threshold, relative to the peak.
    rel_tol : float
        Stop when max|gated - restored| / max|gated| falls below this.
    diff_tol : float
        Stop when that error changes by less than this between iterations.
    shifted_gate : bool, default False
        Verification switch (``chan-causality-gate``). True starts the gate one sample after
        the first sample above tolerance, ends it one sample before half the record, and measures
        convergence against the signed peak max(gated). Default: the gate described above (802.3 93A.1.5
        NOTE 1 leaves the method open).

    Returns
    -------
    numpy.ndarray
        The gated (causal) response.

    See Also
    --------
    impulse_from_response

    Examples
    --------
    >>> ir = np.r_[0.0, 1.0, 0.5, np.zeros(5)]
    >>> h = causal_project(ir, np.abs(np.fft.rfft(ir)), 0.01, 0.01, 1e-3)
    >>> h.round(12).tolist() == ir.tolist()
    True
    """
    n = len(ir)
    head = np.abs(ir[:n // 2])
    gate = np.zeros(n, dtype=bool)
    first = int(np.argmax(head > head.max() * pulse_tol))
    if shifted_gate:
        gate[first + 1: n // 2 - 1] = True
    else:
        gate[first: n // 2] = True
    h, err = ir, np.inf
    while np.any(h != 0):
        gated = np.where(gate, h, 0.0)
        restored = np.fft.irfft(mag_half * np.exp(1j * np.angle(np.fft.rfft(gated))), n)
        peak = np.max(gated) if shifted_gate else np.max(np.abs(gated))
        err, previous = np.max(np.abs(gated - restored)) / peak, err
        if err < rel_tol or abs(previous - err) < diff_tol:
            return gated
        h = restored
    return h


def _level_ratio_db(numerator, denominator):
    return float(20 * np.log10(np.linalg.norm(numerator) / np.linalg.norm(denominator)))


def impulse_from_response(h_half, truncation_threshold=0.0, enforce_causality=False, pulse_tol=None, rel_tol=0.01,
                          diff_tol=1e-3, *, shifted_gate=False, max_samples=None):
    """Real impulse response of a one-sided frequency response on 0..fs/2.

    Parameters
    ----------
    h_half : numpy.ndarray
        Complex response on the n/2 + 1 bins from DC to fs/2 (``numpy.fft.rfft`` layout).
    truncation_threshold : float, default 0
        Drop the tail after the last sample above ``truncation_threshold * max|ir|``.
    enforce_causality : bool, default False
        Return the causality projection rather than the plain inverse transform (needs ``pulse_tol``).
    pulse_tol : float, optional
        Gate threshold of :func:`causal_project`; ``None`` skips the projection.
    rel_tol, diff_tol : float
        Convergence limits of :func:`causal_project`.
    shifted_gate : bool, default False
        Verification switch (``chan-causality-gate``), passed to :func:`causal_project`. True
        shifts the ends of the gate.
    max_samples : int, optional
        A length limit: the shorter of this and what the threshold keeps is used. None: no
        limit.

    Returns
    -------
    ImpulseResponse
        ``ir`` (samples at fs), ``causality_correction_db`` (level of the change the projection makes,
        relative to its result; NaN when skipped), ``truncation_db`` (level of the dropped tail
        relative to the kept part; -inf when nothing is dropped), ``threshold_samples`` (what the
        threshold alone keeps) and ``dropped_energy`` (the tail's share of the response's energy).

    Raises
    ------
    ValueError
        When ``h_half`` is not finite.

    See Also
    --------
    causal_project

    Examples
    --------
    >>> r = impulse_from_response(np.fft.rfft(np.r_[1.0, 0.5, 0.25, 0.0, 0.0, 0.0]), 0.3)
    >>> r.ir.round(12).tolist(), round(r.truncation_db, 2)
    ([1.0, 0.5], -13.01)

    A length limit shorter than what the threshold keeps cuts there, and the record says how much went:

    >>> r = impulse_from_response(np.fft.rfft(np.r_[1.0, 0.5, 0.25, 0.0, 0.0, 0.0]), 0.1, max_samples=1)
    >>> r.ir.round(12).tolist(), r.threshold_samples, round(r.dropped_energy, 4)
    ([1.0], 3, 0.2381)
    """
    if max_samples is not None and not int(max_samples) >= 1:
        raise ValueError("max_samples must be at least 1")
    if not np.all(np.isfinite(h_half)):
        raise ValueError("frequency response contains NaN or Inf")
    plain = np.fft.irfft(h_half)
    ir, correction_db = plain, np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        if pulse_tol is not None:
            mag = np.abs(np.r_[h_half[0].real, h_half[1:-1], h_half[-1].real])
            causal = causal_project(plain, mag, pulse_tol, rel_tol, diff_tol, shifted_gate=shifted_gate)
            correction_db = _level_ratio_db(causal - plain, causal)
            ir = causal if enforce_causality else plain
        n_threshold = truncate_tail(ir, truncation_threshold).size
        if n_threshold == 0:
            return ImpulseResponse(ir[:0], correction_db, np.nan)
        n_keep = n_threshold if max_samples is None else min(n_threshold, int(max_samples))
        tail = ir[n_keep:]
        return ImpulseResponse(ir[:n_keep], correction_db, _level_ratio_db(tail, ir[:n_keep]), n_threshold,
                               float(tail @ tail / (ir @ ir)))


def truncate_tail(x, rel_threshold):
    """A response up to its last sample above ``rel_threshold`` times its peak magnitude.

    Parameters
    ----------
    x : array_like
        Response samples, shape (n,).
    rel_threshold : float
        Fraction of ``max |x|``; 0 keeps everything up to the last nonzero sample.

    Returns
    -------
    numpy.ndarray
        ``x[:n_keep]``; empty when no sample is above the threshold.

    Examples
    --------
    >>> truncate_tail([0.1, 1.0, -0.5, 0.01, 0.002], 0.005).tolist()
    [0.1, 1.0, -0.5, 0.01]
    """
    x = np.asarray(x)
    level = np.abs(x)
    if level.size == 0:
        return x
    return x[: int(np.max(np.flatnonzero(level > level.max() * rel_threshold), initial=-1)) + 1]


def drive_response(ir, drive):
    """Response of ``ir`` to ``drive`` (their convolution), truncated to the length of ``ir``.

    Parameters
    ----------
    ir : array_like
        Impulse response samples.
    drive : array_like
        Drive waveform samples on the same grid.

    Returns
    -------
    numpy.ndarray
        ``len(ir)`` samples.

    Examples
    --------
    >>> drive_response([1.0, 0.5, 0.0], [1.0, 1.0]).tolist()
    [1.0, 1.5, 0.5]
    """
    return signal.lfilter(np.asarray(drive, dtype=float), [1.0], np.asarray(ir, dtype=float))


def mirror_spectrum(half):
    """Even extension of a real spectrum given from DC to Nyquist, symmetric bit for bit.

    Parameters
    ----------
    half : array_like
        n/2 + 1 values from DC to Nyquist.

    Returns
    -------
    numpy.ndarray
        n values in FFT order.

    Examples
    --------
    >>> mirror_spectrum([1.0, 2.0, 3.0]).tolist()
    [1.0, 2.0, 3.0, 2.0]
    """
    half = _vector(half)
    return np.concatenate([half, half[-2:0:-1]])


def power_spectrum(h):
    """|FFT(h)|^2 along the last axis; real h gives an exactly symmetric result.

    Parameters
    ----------
    h : array_like
        Symbol-spaced response; leading axes are cases.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> power_spectrum([1.0, 1.0, 0.0, 0.0]).round(12).tolist()
    [4.0, 2.0, 0.0, 2.0]
    """
    h = np.asarray(h)
    if np.iscomplexobj(h):
        return np.abs(np.fft.fft(h, axis=-1)) ** 2
    n = h.shape[-1]
    half = np.abs(np.fft.rfft(h, axis=-1)) ** 2
    return np.concatenate([half, half[..., (n + 1) // 2 - 1: 0: -1]], axis=-1)


def fit_length(x, n):
    """Exactly n samples: truncated, or padded with zeros.

    Examples
    --------
    >>> fit_length([1.0, 2.0], 3).tolist(), fit_length([1.0, 2.0], 1).tolist()
    ([1.0, 2.0, 0.0], [1.0])
    """
    x = _vector(x)
    out = np.zeros(n, dtype=x.dtype)
    out[: min(n, x.size)] = x[:n]
    return out


def symbol_spaced(pulse_v, phase, samples_per_ui, num_ui):
    """num_ui samples of a pulse, one per UI from 0-based sample ``phase``.

    Examples
    --------
    >>> symbol_spaced(np.arange(8.0), 1, 4, 3).tolist()
    [1.0, 5.0, 0.0]
    """
    return fit_length(_vector(pulse_v)[phase:: int(samples_per_ui)], int(num_ui))


def boxcar_pulse(impulse_v, samples_per_ui):
    """Pulse response of a one-UI data bit from an impulse response, same length.

    Examples
    --------
    >>> boxcar_pulse([1.0, 0.0, 0.0, 0.0], 2).tolist()
    [1.0, 1.0, 0.0, 0.0]
    """
    h = _vector(impulse_v)
    return np.convolve(h, np.ones(int(samples_per_ui)))[: h.size]


def phase_samples(response_v, phase, samples_per_ui, *, skip_edge_uis=False):
    """Symbol-spaced samples of a response at one 0-based phase, every UI.

    Parameters
    ----------
    response_v : array_like
    phase : int
        0-based sample within the UI.
    samples_per_ui : int
    skip_edge_uis : bool, default False
        Verification switch (``noise-phase-window``). True skips the first and the last of the
        response's round(n / M) UIs. Default: every UI (93A-33 and 93A-39 sum over every component).

    Examples
    --------
    >>> phase_samples(np.arange(6.0), 1, 2).tolist()
    [1.0, 3.0, 5.0]
    """
    if skip_edge_uis:
        r, M = _vector(response_v), int(samples_per_ui)
        n = int(round_half_away(r.size / M))
        return r[int(phase) + M * np.arange(1, n - 1)]
    return _vector(response_v)[int(phase):: int(samples_per_ui)]


# ------------------------------------------------------------------ a magnitude made causal

def minimum_phase_response(f_hz, magnitude) -> np.ndarray:
    """The minimum-phase frequency response with a given magnitude: the causal response of least delay whose magnitude it is, by the
    real cepstrum (the log-magnitude's inverse transform folded onto positive times; Oppenheim and Schafer, the homomorphic
    method).

    The grid is the one-sided frequency axis of a real signal: uniform, from 0 to its last point, which is taken as the Nyquist
    frequency. The cepstrum is periodic in the grid's time span (one over its step), so a magnitude with fine structure needs a
    fine step; a smooth loss curve does not.

    Parameters
    ----------
    f_hz : array_like
        Uniform, starting at 0, at least three points.
    magnitude : array_like
        abs(H) on ``f_hz``, positive (values under 1e-300 are taken as 1e-300).

    Returns
    -------
    numpy.ndarray
        H on ``f_hz``, complex, abs(H) equal to ``magnitude``.

    Raises
    ------
    ValueError
        A grid that does not start at 0 or is not uniform; a magnitude of another length.

    Examples
    --------
    A first-order low-pass, minimum phase: its phase comes back from its magnitude, -45 degrees at its corner (within 0.1 degree:
    the grid stops where the magnitude has not vanished):

    >>> f = np.linspace(0.0, 1e12, 100_001)
    >>> h = minimum_phase_response(f, 1.0 / np.sqrt(1.0 + (f / 1e9) ** 2))
    >>> round(float(np.degrees(np.angle(h[100]))), 0), round(float(abs(h[100])), 6)
    (-45.0, 0.707107)
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    mag = np.asarray(magnitude, dtype=float).ravel()
    if f.size < 3 or mag.size != f.size:
        raise ValueError("a grid of at least three points and one magnitude per point")
    step = f[1] - f[0]
    if f[0] != 0.0 or not step > 0 or not np.allclose(np.diff(f), step, rtol=1e-9, atol=0.0):
        raise ValueError("the grid is uniform and starts at 0 Hz")
    n = f.size
    log_mag = np.log(np.maximum(mag, 1e-300))
    full = np.r_[log_mag, log_mag[-2:0:-1]]                 # the real, even spectrum of a signal of 2 (n - 1) samples
    c = np.fft.ifft(full).real
    fold = np.zeros(full.size)
    fold[0] = 1.0
    fold[1: n - 1] = 2.0
    fold[n - 1] = 1.0
    return np.exp(np.fft.fft(c * fold))[:n]
