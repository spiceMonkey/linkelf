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

__all__ = ["ImpulseResponse", "causal_project", "impulse_from_response", "truncate_tail", "fold_wrapped_precursor",
           "WRAP_TAPER_FRACTION", "WRAP_ENVELOPE_FACTOR", "WRAP_MOMENT_LIMIT", "drive_response",
           "mirror_spectrum", "power_spectrum", "fit_length", "symbol_spaced", "boxcar_pulse", "phase_samples", "minimum_phase_response"]


class ImpulseResponse(NamedTuple):
    ir: np.ndarray
    causality_correction_db: float
    truncation_db: float
    threshold_samples: int = 0      # what the threshold alone keeps; more than ir.size when a length limit cut it
    dropped_energy: float = 0.0     # the dropped tail's share of the response's energy
    wrapped_samples: int = 0        # samples of a wrapped precursor folded onto the first tap (fold_wrapped_precursor); 0: none
    wrapped_abs_sum: float = 0.0    # their sum of magnitudes over the response's peak magnitude
    dropped_tail: object = None     # the dropped tail's samples, for a caller's own measures of it (None when nothing is dropped)
    unfolded_samples: int = 0       # samples above the threshold at the record's end that a fold left there (not a precursor)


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


#: the share of the band, below fs / 2, over which :func:`fold_wrapped_precursor` tapers a response that wraps
WRAP_TAPER_FRACTION = 0.125

#: how far above the taper's own kernel a wrapped precursor may lie and still be folded (:func:`fold_wrapped_precursor`): a
#: unit sample at a fraction of a sample's delay, tapered, has a precursor of at most 2.2 / (4 pi beta^2 k^3) of its peak k
#: samples before time 0 (beta = taper / (2 - taper)); the fold takes up to this many times 1 / (4 pi beta^2 k^3)
WRAP_ENVELOPE_FACTOR = 4.0

#: the largest sum, and the largest first moment in samples, of a wrapped precursor that is folded, over the response's
#: peak: a unit sample's are at most 0.21 and 0.14 (at half a sample's delay), a response's that starts with a step less
WRAP_MOMENT_LIMIT = 0.25


def fold_wrapped_precursor(h_half, rel_threshold, *, taper_fraction=WRAP_TAPER_FRACTION):
    """The impulse response of a one-sided response whose precursor ringing wraps to the record's end, made one-sided.

    The inverse transform of H on 0..fs/2 is circular, and a response that is not small at fs / 2 (a short, low-loss section) rings
    on both sides of its main part as 1 / (pi k): what would come before time 0 wraps to the record's end, where a tail cut by a
    threshold finds it and keeps the whole record, with the precursor as echoes thousands of UI late. Where that is so, this

    1. tapers H by a raised cosine over the top ``taper_fraction`` of the band, so the ringing falls as 1 / k^3 and the
       response's main part and its precursor are a few samples long (a waveform sampled M times per UI holds little there:
       the top eighth of the band is above 7 f_b at M = 16);
    2. finds the wrapped precursor: the run of samples above the threshold that reaches the record's end, with no stretch below
       the threshold longer than the taper kernel's beat period inside it (2 / ``taper_fraction``, 16 samples), parted from
       the response before it by a stretch below the threshold that is longer than both together;
    3. drops them and puts their sum S and their first moment M_1 = sum_k k p_k (k < 0) on the first two samples, S - M_1 on
       sample 0 and M_1 on sample 1: the response's sum (its DC gain) and its delay at low frequency are kept, and the error
       grows as f^2.

    **Only a precursor is folded**. A first moment is a lever: content k samples before the record's end puts
    k times its size on the first two samples, with opposite signs, so a stray sample of 2e-5 of the peak at 0.7 of the record
    would give taps of half the peak, and an echo of 1e-3 at 0.6 of the record taps 70 times the peak (the rule was: all that
    follows the longest stretch below the threshold). So the run at the record's end is folded only if it is what the taper's
    own kernel leaves before time 0:

    - every sample of it, k samples before the end, lies under ``WRAP_ENVELOPE_FACTOR`` (4) times the kernel's envelope,
      1 / (4 pi beta^2 k^3) of the peak with beta = ``taper_fraction`` / (2 - ``taper_fraction``): a unit sample at any delay
      reaches 2.2 times the envelope, a bond wire's response 1.4. The run is then no longer than
      (4 / (4 pi beta^2 threshold))^(1/3) samples: 41 at a threshold of 1e-3, 193 at 1e-5, 415 at 1e-6;
    - its sum and its first moment are each within ``WRAP_MOMENT_LIMIT`` (0.25) of the peak: a unit sample's are at most 0.21
      and 0.14, at half a sample's delay;
    - it stands clear of the response before it: the stretch below the threshold between them is longer than the two
      together (and there is a response before it).

    A run that fails any of these is not folded: it is no precursor (an echo or a spur at a measured file's record's end, a
    response the record does not hold), or content late in the record leaves no clear stretch before it. The record is then
    left as it is, untapered, as with ``wrapped_precursor="keep"``, and :func:`impulse_from_response` counts the run in
    ``unfolded_samples``. Where a run is folded, content above the threshold before it (an echo in the record's first half)
    stays where it is, as taps: only the run at the end is folded.

    Chosen by known answers,
    each the distance of the FIR's response from H over H's peak, at 16 samples
    per UI and a threshold of 1e-5. A lossless line whose delay of 8.5 UI falls between samples: 2e-5 up to 1.5 f_b in 18 UI of
    taps (the plain record: exact, and 5,312 UI long). A bond wire's series inductance in a 100 ohm differential reference, whose
    response starts at time 0: 0.3 nH, 7e-4 up to f_b / 2 and 7e-3 up to 1.5 f_b; 1 nH, 3e-4 and 2e-3; 0.1 nH, 1.3e-3 and 1.2e-2
    (cut by a length limit before its wrapped end, as a design's rules did, the same wires lost the precursor's sum: 1.4 to 8 % of
    the DC gain). The error falls about four times with each doubling of the samples per UI, and at 4 or 8 per UI a response that
    is large at fs / 2 is coarse (0.1 nH at 8: 5e-3 and 4e-2). With the sum alone on sample 0 the bond wires were 2 to 7 times
    further off, a delay error of 0.003 UI (the line, under 2e-5 either way, a little closer); a causality projection of the
    tapered record was worse than either; a cut at the gap with no taper leaves the 1 / k ringing, which at a threshold of 1e-5 has
    no gap to find. A delay of whole UIs before the transform would hold the precursor exactly, and would give the process view a
    latency that the linear view, where a sampler's phase is found, does not have.

    Parameters
    ----------
    h_half : numpy.ndarray
        Complex response on the n/2 + 1 bins from DC to fs/2.
    rel_threshold : float
        The tail's threshold, a fraction of the peak magnitude.
    taper_fraction : float, default 0.125

    Returns
    -------
    tuple or None
        ``(ir, kept, wrapped_samples, wrapped_abs_sum)``: the tapered record without its wrapped end, the precursor folded;
        ``kept``, how many of its samples the threshold keeps (read against the tapered record's own peak); the precursor's
        length; and its sum of magnitudes over that peak. None where the plain record does not wrap (its last sample above the
        threshold is not within the record's last hundredth) or the run at the tapered record's end is not a precursor by the
        bounds above: the record is then used as it is.

    Examples
    --------
    >>> n = 4096
    >>> f = np.arange(n // 2 + 1) / n
    >>> ir, kept, wrapped, _ = fold_wrapped_precursor(np.exp(-2j * np.pi * f * 2.5), 1e-3)      # a delay of 2.5 samples
    >>> kept < 100, wrapped > 0, round(float(ir.sum()), 9), round(float(ir[:kept].sum()), 2)
    (True, True, 1.0, 1.0)
    >>> fold_wrapped_precursor(np.fft.rfft(np.r_[1.0, 0.5, 0.25, np.zeros(61)]), 1e-3) is None
    True
    """
    return _fold(h_half, rel_threshold, taper_fraction)[0]


def _fold(h_half, rel_threshold, taper_fraction=WRAP_TAPER_FRACTION):
    """:func:`fold_wrapped_precursor`'s result, and the length of a run at the record's end that it did not fold (0: none)."""
    h_half = np.asarray(h_half)
    plain = np.fft.irfft(h_half)
    n = plain.size
    edge = max(2, n // 100)
    if n < 8 or truncate_tail(plain, rel_threshold).size < n - edge:
        return None, 0                                        # nothing above the threshold at the record's end: no wrap
    taper = float(taper_fraction)
    f = np.arange(h_half.size) / max(h_half.size - 1, 1)
    x = (f - (1.0 - taper)) / taper
    tapered = np.fft.irfft(h_half * 0.5 * (1 + np.cos(np.pi * np.clip(x, 0.0, 1.0))))
    level = np.abs(tapered)
    peak = float(level.max())
    above = np.flatnonzero(level > peak * rel_threshold)
    if above.size < 2:
        return None, 0
    if above[-1] < n - edge:
        return (tapered, int(above[-1]) + 1, 0, 0.0), 0        # the taper alone ended the wrap
    # the run that reaches the record's end: no stretch below the threshold longer than the kernel's beat period inside it
    wide = np.flatnonzero(np.diff(above) > int(np.ceil(2.0 / taper)))
    first = int(above[wide[-1] + 1]) if wide.size else int(above[0])
    tail = n - first
    pre = tapered[first:]
    k = np.arange(tail, 0, -1)                                # samples before the record's end
    beta = taper / (2.0 - taper)
    envelope = WRAP_ENVELOPE_FACTOR * peak / (4.0 * np.pi * beta ** 2 * k.astype(float) ** 3)
    total, moment = float(pre.sum()), float(-(pre @ k))
    head = int(above[wide[-1]]) + 1 if wide.size else 0       # the response before the run, to its last sample above the threshold
    if (not head or not first - (head - 1) > head + tail or np.any(np.abs(pre) > envelope)
            or abs(total) > WRAP_MOMENT_LIMIT * peak or abs(moment) > WRAP_MOMENT_LIMIT * peak):
        return None, int(tail)                                # not a precursor: an echo, a spur, a response that fills the record
    ir = tapered[:first].copy()
    ir[0] += total - moment
    ir[1] += moment
    return (ir, head, int(tail), float(np.abs(pre).sum() / peak)), 0


def impulse_from_response(h_half, truncation_threshold=0.0, enforce_causality=False, pulse_tol=None, rel_tol=0.01,
                          diff_tol=1e-3, *, shifted_gate=False, max_samples=None, wrapped_precursor="keep"):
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
    wrapped_precursor : {"keep", "fold"}, default "keep"
        ``"keep"``: the circular record as it is, a COM sheet's way, so a precursor that wraps to the record's end is kept there
        with everything before it. ``"fold"``: where the record wraps, :func:`fold_wrapped_precursor`'s, what a
        network section runs; a record that does not wrap is the same to the bit. Not with ``enforce_causality``.

    Returns
    -------
    ImpulseResponse
        ``ir`` (samples at fs), ``causality_correction_db`` (level of the change the projection makes,
        relative to its result; NaN when skipped), ``truncation_db`` (level of the dropped tail
        relative to the kept part; -inf when nothing is dropped), ``threshold_samples`` (what the
        threshold alone keeps), ``dropped_energy`` (the tail's share of the response's energy), ``wrapped_samples`` and
        ``wrapped_abs_sum`` (a folded precursor's length and its sum of magnitudes over the peak; 0 with none),
        ``dropped_tail`` (the samples the cut dropped) and ``unfolded_samples`` (with ``"fold"``: the length of a run above the
        threshold at the record's end that is not a precursor by :func:`fold_wrapped_precursor`'s bounds and was left there, the
        record used as it is; 0 with none).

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
    if wrapped_precursor not in ("keep", "fold"):
        raise ValueError(f'wrapped_precursor is "keep" or "fold", not {wrapped_precursor!r}')
    plain = np.fft.irfft(h_half)
    ir, correction_db = plain, np.nan
    wrapped, wrapped_sum = 0, 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        if pulse_tol is not None:
            mag = np.abs(np.r_[h_half[0].real, h_half[1:-1], h_half[-1].real])
            causal = causal_project(plain, mag, pulse_tol, rel_tol, diff_tol, shifted_gate=shifted_gate)
            correction_db = _level_ratio_db(causal - plain, causal)
            ir = causal if enforce_causality else plain
        if wrapped_precursor == "fold" and not enforce_causality:
            folded, unfolded = _fold(h_half, truncation_threshold)
        else:
            folded, unfolded = None, 0
        if folded is not None:
            ir, n_threshold, wrapped, wrapped_sum = folded     # the cut read before the fold moved the first samples
        else:
            n_threshold = truncate_tail(ir, truncation_threshold).size
        if n_threshold == 0:
            return ImpulseResponse(ir[:0], correction_db, np.nan)
        n_keep = n_threshold if max_samples is None else min(n_threshold, int(max_samples))
        tail = ir[n_keep:]
        return ImpulseResponse(ir[:n_keep], correction_db, _level_ratio_db(tail, ir[:n_keep]), n_threshold,
                               float(tail @ tail / (ir @ ir)), wrapped, wrapped_sum, tail if tail.size else None, unfolded)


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
