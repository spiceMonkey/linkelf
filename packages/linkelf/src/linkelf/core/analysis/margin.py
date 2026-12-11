"""Margin figures of the statistical engine: the eye scanned across the UI (per-offset interference
and noise PDFs, BER contours, eye width and the time-windowed vertical eye opening), DFE error-burst
probabilities, the reference SNDR of Tx presets, the search hard cap, and the first-order eye height
that screens candidate settings.

Voltages are in V, sampling offsets in samples from the main cursor, PDFs are
:class:`linkelf.core.operators.distributions.BinnedPdf`. A PDF shifted by a signal level sits off the bin grid
(fractional ``min_bin``) and keeps its exact position through convolution.

Equation numbers refer to IEEE 802.3 annex 93A and clause 120E (eye width and VEC).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp.taps import dfe_residual
from linkelf.core.analysis.jitter_to_voltage import jitter_response
from linkelf.core.operators.transforms import phase_samples
from linkelf.core.analysis.budget import jitter_rms_v, noise_rss_v
from linkelf.core.operators.distributions import (BinnedPdf, ber_to_q, pdf_convolve, pdf_gaussian, pdf_peak_distortion,
                                                  pdf_tails)
from linkelf.core.operators.numeric import _vector, round_half_away
from linkelf.core.analysis.eye import ber_contour, eye_width

__all__ = ["ResampledPulse", "resample_pulse", "EyeScan", "eye_scan", "pdf_shift", "eye_noise_pdf",
           "level_pdfs", "BerEdges", "ber_edges", "EyeOpening", "eye_opening", "timing_window_weights",
           "pdf_mix", "WorstEye", "worst_eye", "tail_probability", "BurstProbability", "burst_probability",
           "reference_sndr_db", "hard_cap", "gaussian_eye_height_v"]


# ------------------------------------------------------------------ eye scan across the UI

class ResampledPulse(NamedTuple):
    pulse_v: np.ndarray
    cursor: int  # 0-based sample of the main cursor on the new grid


def resample_pulse(pulse_v, cursor, samples_per_ui, new_samples_per_ui):
    """Pulse response on a finer (or coarser) grid that keeps the main cursor on a sample.

    The new grid is t = k / new_samples_per_ui UI from the cursor, covering the span of the
    original pulse; values are interpolated linearly.

    Parameters
    ----------
    pulse_v : array_like
        Pulse response, ``samples_per_ui`` samples per UI.
    cursor : int
        0-based sample of the main cursor.
    samples_per_ui, new_samples_per_ui : int

    Returns
    -------
    ResampledPulse

    Examples
    --------
    >>> r = resample_pulse([0.0, 1.0, 0.0], 1, 1, 2)
    >>> r.pulse_v.tolist(), r.cursor
    ([0.0, 0.5, 1.0, 0.5, 0.0], 2)
    """
    pulse_v = _vector(pulse_v).astype(float)
    M, S, c = int(samples_per_ui), int(new_samples_per_ui), int(cursor)
    first, last = -((c * S) // M), ((pulse_v.size - 1 - c) * S) // M
    t_old = (np.arange(pulse_v.size) - c) / M
    t_new = np.arange(first, last + 1) / S
    return ResampledPulse(np.interp(t_new, t_old, pulse_v), -first)


class EyeScan(NamedTuple):
    offsets: np.ndarray  # sampling offsets in samples from the cursor
    signal_v: np.ndarray  # pulse at each offset: the main-cursor amplitude there
    interference: tuple  # BinnedPdf per offset: residual ISI after DFE (93A-39)
    h_j_v_per_ui: np.ndarray  # (n_offsets, num_ui): jitter slope at each offset (93A-28)


def eye_scan(pulse_v, cursor, samples_per_ui, cancelled_v, offsets, n_levels, bin_v, *, skip_edge_uis=False,
             jitter_trim_edge_uis=False, drop_small_cursors=False):
    """Signal, residual interference PDF and jitter slope at sampling offsets across the UI.

    A DFE decided at the cursor holds each cancelled value for one UI centred on its postcursor
    (:func:`linkelf.core.signal.dsp.taps.dfe_residual`), so moving the sampling point leaves part of the
    postcursors uncancelled. The cursor UI carries the signal and is removed from the interference.
    At each offset the residual's symbol-spaced samples give the interference PDF, and the
    undecided pulse gives the slope h_J by central difference.

    Parameters
    ----------
    pulse_v : array_like
        Equalized pulse response (before DFE).
    cursor : int
        0-based sample of the main cursor (the DFE's decision point).
    samples_per_ui : int
    cancelled_v : array_like
        Value the DFE cancels at each postcursor 1, 2, ... (already limited to the tap range,
        :func:`linkelf.core.signal.dsp.taps.dfe_limited_cursors`).
    offsets : array_like of int
        Sampling offsets in samples from the cursor, e.g. ``range(-M // 2, M - M // 2)``.
    n_levels : int
    bin_v : float
    skip_edge_uis : bool, default False
        Verification switch (``noise-phase-window``), passed to
        :func:`linkelf.core.operators.transforms.phase_samples` for the interference. True leaves out the first and the last UI.
    jitter_trim_edge_uis : bool, default False
        Verification switch (``noise-jitter-wrap-row``), passed to
        :func:`linkelf.core.analysis.jitter_to_voltage.jitter_response` as ``trim_edge_uis``. True leaves the edge UIs out of h_J and pads
        it with a zero at the two phases next to a UI boundary.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`linkelf.core.operators.distributions.pdf_peak_distortion`. True removes cursors of at most one bin.

    Returns
    -------
    EyeScan

    Notes
    -----
    Every UI of the pulse is sampled, for the interference and for h_J, and every cursor is kept.

    See Also
    --------
    resample_pulse, level_pdfs, linkelf.core.analysis.eye.worst_phase_pdf

    Examples
    --------
    >>> s = eye_scan([0.0, 0.0, 0.5, 1.0, 0.6, 0.3, 0.0, 0.0], 3, 2, [0.3], [0, 1], 2, 0.1)
    >>> s.signal_v.tolist(), [p.y.size for p in s.interference]
    ([1.0, 0.6], [1, 7])
    """
    pulse_v = _vector(pulse_v).astype(float)
    M, c = int(samples_per_ui), int(cursor)
    offsets = np.asarray(offsets, dtype=int).ravel()
    residual = dfe_residual(pulse_v, c, M, np.r_[0.0, _vector(cancelled_v)])
    start = c - M // 2
    residual[max(start, 0): start + M] = 0.0
    num_ui = -(-pulse_v.size // M)
    interference = tuple(pdf_peak_distortion(phase_samples(residual, (c + d) % M, M, skip_edge_uis=skip_edge_uis),
                                             n_levels, bin_v, drop_small_cursors=drop_small_cursors)
                         for d in offsets)
    h_j = np.array([jitter_response(pulse_v, c + d, M, num_ui, trim_edge_uis=jitter_trim_edge_uis)
                    for d in offsets]).reshape(offsets.size, -1)
    return EyeScan(offsets, pulse_v[c + offsets], interference, h_j)


def pdf_shift(pdf, offset_v):
    """The PDF of X + offset_v: the same probabilities, moved (off the bin grid if need be).

    Examples
    --------
    >>> p = pdf_shift(BinnedPdf(-1, np.array([0.5, 0.5]), 0.5), 0.25)
    >>> float(p.min_bin), p.x_v.tolist()
    (-0.5, [-0.25, 0.25])
    """
    return BinnedPdf(pdf.min_bin + offset_v / pdf.bin_v, pdf.y, pdf.bin_v)


def eye_noise_pdf(h_j_v_per_ui, sigma_v, sigma_rj_ui, a_dd_ui, symbol_power, half_span_sigmas, n_levels,
                  bin_v, extra=(), *, eps_floor=False, snap_to_grid=False, drop_small_cursors=False):
    """Noise PDF at one sampling offset: Gaussian noise with random jitter, and dual-Dirac jitter.

    The Gaussian has sigma = rss(sigma_v, sigma_RJ sigma_X ||h_J||); it is convolved with each PDF in
    ``extra`` and with the peak-distortion PDF of A_DD * h_J (93A-41 to 93A-44, per offset).

    Parameters
    ----------
    h_j_v_per_ui : array_like
        Jitter slope at this offset (:class:`EyeScan`).
    sigma_v : float or array_like
        Other Gaussian terms in V (e.g. sigma_N and sigma_TX), combined in RSS.
    sigma_rj_ui, a_dd_ui : float
        Random jitter RMS and dual-Dirac amplitude in UI.
    symbol_power : float
    half_span_sigmas : float
        Gaussian truncation half-width (:func:`linkelf.core.operators.distributions.pdf_gaussian`).
    n_levels : int
    bin_v : float
    extra : sequence of BinnedPdf, optional
        Further independent noise PDFs, convolved in after the Gaussian.
    eps_floor, snap_to_grid, drop_small_cursors : bool, default False
        Verification switches (``noise-gaussian-floor``, ``noise-conv-grid-snap``,
        ``noise-small-cursor-drop``), passed to :func:`linkelf.core.operators.distributions.pdf_gaussian`,
        :func:`linkelf.core.operators.distributions.pdf_convolve` and :func:`linkelf.core.operators.distributions.pdf_peak_distortion`. True adds machine
        epsilon to the Gaussian's exponent, rounds each convolution's offset to the grid, and removes cursors of
        at most one bin, in that order.

    Returns
    -------
    BinnedPdf

    Examples
    --------
    >>> p = eye_noise_pdf([0.0, 1.0], 0.0, 0.0, 0.1, 1.0, 4.0, 2, 0.05)
    >>> p.min_bin, p.y.tolist()
    (-2, [0.5, 0.0, 0.0, 0.0, 0.5])
    """
    sigma_g = noise_rss_v([jitter_rms_v(h_j_v_per_ui, sigma_rj_ui, symbol_power), sigma_v])
    pdf = pdf_gaussian(sigma_g, half_span_sigmas, bin_v, eps_floor=eps_floor)
    for p in extra:
        pdf = pdf_convolve(pdf, p, snap_to_grid=snap_to_grid)
    dd = pdf_peak_distortion(a_dd_ui * _vector(h_j_v_per_ui), n_levels, bin_v, drop_small_cursors=drop_small_cursors)
    return pdf_convolve(pdf, dd, snap_to_grid=snap_to_grid)


def level_pdfs(scan, level, crosstalk_pdf, noise_pdfs, *, snap_to_grid=False):
    """PDF of the slicer voltage at each scanned offset for one transmitted level.

    level * signal + interference + crosstalk + noise, with the interference and noise of each offset.

    Parameters
    ----------
    scan : EyeScan
    level : float
        Transmitted level in signal units (e.g. R_LM * a for a PAM level a in [-1, 1]).
    crosstalk_pdf : BinnedPdf
        Combined crosstalk interference, the same at every offset.
    noise_pdfs : sequence of BinnedPdf
        Noise at each offset (:func:`eye_noise_pdf`).
    snap_to_grid : bool, default False
        Verification switch (``noise-conv-grid-snap``), passed to
        :func:`linkelf.core.operators.distributions.pdf_convolve`. True rounds each result to the bin grid.

    Returns
    -------
    list of BinnedPdf

    Notes
    -----
    The shifted PDFs keep their exact position. Rounding each result to the bin grid would move the eye contours
    by up to half a bin.

    Examples
    --------
    >>> s = EyeScan(np.array([0]), np.array([1.0]), (BinnedPdf(0, np.ones(1), 0.5),), np.zeros((1, 1)))
    >>> d = BinnedPdf(-1, np.array([0.5, 0.5]), 0.5)
    >>> level_pdfs(s, 1.0, d, [d])[0].x_v.tolist()
    [0.0, 0.5, 1.0]
    """
    return [pdf_convolve(pdf_convolve(pdf_shift(p, level * a), crosstalk_pdf, snap_to_grid=snap_to_grid), n,
                         snap_to_grid=snap_to_grid)
            for p, a, n in zip(scan.interference, scan.signal_v, noise_pdfs)]


class BerEdges(NamedTuple):
    bottom_v: np.ndarray  # lower edge of each PDF's region above the BER
    top_v: np.ndarray  # upper edge


def ber_edges(pdfs, ber):
    """Voltages bounding each PDF where its smaller tail exceeds ``ber`` (93A-46 contour per PDF).

    Parameters
    ----------
    pdfs : sequence of BinnedPdf
    ber : float

    Returns
    -------
    BerEdges
        nan where a PDF never exceeds ``ber``.

    See Also
    --------
    linkelf.core.analysis.eye.ber_contour

    Examples
    --------
    >>> e = ber_edges([BinnedPdf(-1, np.array([0.1, 0.8, 0.1]), 1.0)], 0.15)
    >>> e.bottom_v.tolist(), e.top_v.tolist()
    ([0.0], [0.0])
    """
    edges = [ber_contour(p.x_v, pdf_tails(p.y).contour, ber) for p in pdfs]
    return BerEdges(np.array([e.bottom_v for e in edges], dtype=float),
                    np.array([e.top_v for e in edges], dtype=float))


class EyeOpening(NamedTuple):
    left_samples: float
    right_samples: float
    level_v: float  # decision level: middle of the eye at the centre sample


def eye_opening(top_v, bottom_v, center_sample, samples_per_ui):
    """Eye width around a decision level halfway between the contours at the centre sample.

    Parameters
    ----------
    top_v, bottom_v : array_like
        Upper and lower eye contours over one UI, in V (e.g. the lower BER edge of the upper level
        and the upper BER edge of the lower level).
    center_sample : int
        0-based sample of the eye centre.
    samples_per_ui : int

    Returns
    -------
    EyeOpening

    See Also
    --------
    linkelf.core.analysis.eye.eye_width

    Examples
    --------
    >>> top = np.array([0.0, 1.0, 2.0, 1.0, 0.0])
    >>> o = eye_opening(top, -top, 2, 5)
    >>> float(o.left_samples), float(o.right_samples), float(o.level_v)
    (3.0, 2.0, 0.0)
    """
    top_v, bottom_v = np.asarray(top_v), np.asarray(bottom_v)
    level_v = top_v[center_sample] / 2 + bottom_v[center_sample] / 2
    w = eye_width(top_v, bottom_v, center_sample, samples_per_ui, level_v)
    return EyeOpening(w.left_samples, w.right_samples, level_v)


def timing_window_weights(kind, half_width_samples, ql=None):
    """Weights of the sampling-time window of the vertical eye opening (120E, T_O and QL).

    Parameters
    ----------
    kind : {"gaussian", "triangle", "rectangle", "dual_rayleigh"}
    half_width_samples : int
        T_O in samples; the window has 2 T_O + 1 weights.
    ql : float, optional
        Gaussian and dual-Rayleigh shape: sigma = T_O / ql.

    Returns
    -------
    numpy.ndarray

    Notes
    -----
    A COM config sheet may also say "norm", "normal" or the misspelling "guassian" for the Gaussian; the caller
    maps those names (:mod:`linkelf.engines.statistical.eye`).

    Examples
    --------
    >>> timing_window_weights("triangle", 2).tolist()
    [0.0, 0.5, 1.0, 0.5, 0.0]
    >>> timing_window_weights("gaussian", 1, ql=1.0).round(4).tolist()
    [0.6065, 1.0, 0.6065]
    """
    t = int(half_width_samples)
    x = np.arange(-t, t + 1, dtype=float)
    kind = str(kind).lower()
    if kind == "rectangle":
        return np.ones(x.size)
    if kind == "triangle":
        return 1 - np.abs(x) / t
    sigma = t / ql
    if kind == "gaussian":
        return np.exp(-1 / 2 * (x / sigma) ** 2)
    if kind == "dual_rayleigh":
        w = ((x + t) / sigma**2 * np.exp(-1 / 2 * ((x + t) / sigma) ** 2)
             - (x - t) / sigma**2 * np.exp(-1 / 2 * ((x - t) / sigma) ** 2))
        return w / w.max()
    raise ValueError(f"unknown window {kind!r}")


def pdf_mix(pdfs, weights):
    """Weighted mixture of PDFs on one grid, normalized: the PDF over a window of sampling times.

    Parameters
    ----------
    pdfs : sequence of BinnedPdf
        Same ``bin_v``. An off-grid PDF is placed on its nearest bin (at most half a bin).
    weights : array_like
        One weight per PDF.

    Returns
    -------
    BinnedPdf

    Examples
    --------
    >>> a, b = BinnedPdf(0, np.array([1.0]), 1.0), BinnedPdf(2, np.array([1.0]), 1.0)
    >>> p = pdf_mix([a, b], [3.0, 1.0])
    >>> p.min_bin, p.y.tolist()
    (0, [0.75, 0.0, 0.25])
    """
    firsts = [int(round_half_away(p.min_bin)) for p in pdfs]
    first = min(firsts)
    y = np.zeros(max(f + p.y.size for f, p in zip(firsts, pdfs)) - first)
    for f, p, w in zip(firsts, pdfs, _vector(weights)):
        y[f - first: f - first + p.y.size] += p.y * w
    return BinnedPdf(first, y / y.sum(), pdfs[0].bin_v)


class WorstEye(NamedTuple):
    top_v: float
    bottom_v: float
    eye: int  # 0-based eye index, from the lowest


def worst_eye(level_bottom_v, level_top_v):
    """The eye with the smallest height between adjacent levels' BER edges (the first on a tie).

    Eye k lies between level k (upper edge ``level_top_v[k]``) and level k + 1 (lower edge
    ``level_bottom_v[k + 1]``).

    Notes
    -----
    The outer eyes of a symmetric PAM4 signal have nearly equal heights, so the choice between them can flip
    with sub-bin changes; their heights stay equal.

    Examples
    --------
    >>> worst_eye([-1.2, -0.2, 0.7], [-0.8, 0.3, 1.2])
    WorstEye(top_v=0.7, bottom_v=0.3, eye=1)
    """
    tops, bottoms = _vector(level_bottom_v)[1:], _vector(level_top_v)[:-1]
    k = int(np.argmin(tops - bottoms))
    return WorstEye(float(tops[k]), float(bottoms[k]), k)


# ------------------------------------------------------------------ DFE error propagation

def tail_probability(pdf, threshold_v, floor=1e-20):
    """P(X >= threshold_v) from a PDF; ``floor`` when the PDF has no bin at or above the threshold.

    Examples
    --------
    >>> tail_probability(BinnedPdf(-1, np.array([0.25, 0.5, 0.25]), 1.0), 0.5)
    0.25
    >>> tail_probability(BinnedPdf(-1, np.array([0.25, 0.5, 0.25]), 1.0), 2.0)
    1e-20
    """
    above = pdf.x_v >= threshold_v
    return float(np.sum(pdf.y[np.argmax(above):])) if above.any() else floor


class BurstProbability(NamedTuple):
    burst: np.ndarray  # probability of an error burst of length 1, 2, ...
    propagation: np.ndarray  # probability that an error continues to the next symbol


def burst_probability(pdf, threshold_v, signal_v, dfe_taps, n_levels, max_length, *, simple_model=False,
                      snap_to_grid=False, drop_small_cursors=False):
    """Probability of DFE error bursts of each length (error propagation).

    An error makes each DFE tap subtract the wrong level: the n-th following symbol sees an extra
    PAM-distributed term of amplitude 2 * signal_v * |b|. Taps are taken largest first (worst case).
    The burst continues while the noise PDF, widened by those terms, exceeds ``threshold_v``.

    Parameters
    ----------
    pdf : BinnedPdf
        Interference and noise PDF without error propagation.
    threshold_v : float
        Noise level that causes an error. The statistical engine uses A_s reduced by the pass threshold less the
        EP margin.
    signal_v : float
        Signal amplitude A_s.
    dfe_taps : array_like
        DFE taps relative to the cursor.
    n_levels : int
    max_length : int
        Longest burst evaluated (the statistical engine uses min(ndfe, nburst)); at least 1.
    simple_model : bool, default False
        Use the largest tap for every step, each time on the uncorrelated PDF.
    snap_to_grid, drop_small_cursors : bool, default False
        Verification switches (``noise-conv-grid-snap``, ``noise-small-cursor-drop``), passed to
        :func:`linkelf.core.operators.distributions.pdf_convolve` and :func:`linkelf.core.operators.distributions.pdf_peak_distortion`. True rounds each
        convolution's offset to the grid and removes cursors of at most one bin.

    Returns
    -------
    BurstProbability

    Examples
    --------
    >>> p = BinnedPdf(-2, np.array([0.1, 0.2, 0.4, 0.2, 0.1]), 1.0)
    >>> r = burst_probability(p, 2.0, 1.0, [0.5], 2, 2)
    >>> r.propagation.round(4).tolist(), r.burst.round(4).tolist()
    ([0.1, 0.15], [0.1, 0.015])
    """
    taps = np.sort(np.abs(_vector(dfe_taps)))[::-1]
    steps = [pdf]
    p_continue = [tail_probability(pdf, threshold_v)]
    for k in range(1, int(max_length)):
        if simple_model:
            steps.append(pdf_convolve(steps[0], pdf_peak_distortion(2 * signal_v * taps[:1], n_levels, pdf.bin_v,
                                                                    drop_small_cursors=drop_small_cursors),
                                      snap_to_grid=snap_to_grid))
        else:
            if k > taps.size:
                raise IndexError("fewer DFE taps than the burst length")
            steps.append(pdf_convolve(steps[-1], pdf_peak_distortion(2 * signal_v * taps[k - 1: k], n_levels,
                                                                     pdf.bin_v, drop_small_cursors=drop_small_cursors),
                                      snap_to_grid=snap_to_grid))
        p_continue.append(tail_probability(steps[-1], threshold_v))
    p_continue = np.array(p_continue)
    return BurstProbability(np.cumprod(p_continue), p_continue)


# ------------------------------------------------------------------ reported figures

def reference_sndr_db(h_sym_v, h_ref_sym_v, snr_tx_db):
    """SNDR of a Tx setting at a reference receiver: SNR_TX scaled by the pulse energy ratio.

    SNDR = SNR_TX + 10 log10(||h|| ^ 2 / ||h_ref|| ^ 2), with h the symbol-spaced pulse with the Tx FFE
    and h_ref without it (the Tx noise is set by the unequalized output).

    Parameters
    ----------
    h_sym_v, h_ref_sym_v : array_like
        Symbol-spaced pulses; last axis UI.
    snr_tx_db : float

    Returns
    -------
    float or numpy.ndarray

    Notes
    -----
    Callers sample the reference pulse at every UI and apply the Tx presets as a linear filter.

    Examples
    --------
    >>> round(float(reference_sndr_db([0.5, 0.0], [1.0], 30.0)), 4)
    23.9794
    """
    energy = lambda h: np.sum(np.abs(np.asarray(h)) ** 2, axis=-1)
    return 10 * np.log10(energy(h_sym_v) * 10 ** (snr_tx_db / 10) / energy(h_ref_sym_v))


def hard_cap(multiplier, value, min_value):
    """Cap of a local search step: max(min_value, round(multiplier * value)), halves away from zero.

    Parameters
    ----------
    multiplier : float
    value : float or array_like
        The current search value (the adaptive local search's largest radius).
    min_value : float
        Smallest cap (the search's smallest radius).

    Returns
    -------
    float or numpy.ndarray

    Examples
    --------
    >>> hard_cap(1.5, 2, 1), hard_cap(1.25, 2, 0), hard_cap(0.4, 2, 3)
    (3.0, 3.0, 3.0)
    """
    cap = np.maximum(min_value, round_half_away(np.multiply(multiplier, value)))
    return float(cap) if np.ndim(cap) == 0 else cap


# ------------------------------------------------------------------ figure of merit

def gaussian_eye_height_v(amplitude_v, noise_rms_v, ber):
    """First-order vertical eye opening: 2 (A_s - Q(ber) sigma), all noise and interference taken as
    Gaussian with RMS ``noise_rms_v``.

    A quick lower-effort estimate of the eye height that a search uses to drop candidate settings
    before the full eye scan (:func:`eye_opening`).

    Parameters
    ----------
    amplitude_v : float or array_like
        Signal amplitude A_s at the sampling point, in V.
    noise_rms_v : float or array_like
        Total noise and interference RMS at the slicer, in V (:func:`linkelf.core.analysis.budget.noise_rss_v`).
    ber : float
        Target bit error ratio (one-sided tail probability).

    Returns
    -------
    float or numpy.ndarray
        Eye height in V; negative when the eye is closed.

    See Also
    --------
    linkelf.core.operators.distributions.ber_to_q, linkelf.core.signal.dsp.taps.snr_db

    Examples
    --------
    >>> round(float(gaussian_eye_height_v(0.1, 0.01, 1e-12)), 6)
    0.05931
    """
    return 2 * (np.asarray(amplitude_v) - ber_to_q(ber) * np.asarray(noise_rms_v))[()]
