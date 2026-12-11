"""ADC clip levels and clipping tails, and the VGA's gain solve.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import (_PeakDistortionBins, BinnedPdf, cdf_inverse_v, pdf_convolve,
                                                  pdf_gaussian, pdf_peak_distortion, pdf_rms_v)
from linkelf.core.operators.numeric import _vector
from linkelf.core.signal.ams.adc import adc_backoff_clip_v
from linkelf.core.signal.analog.vga import VgaGain, vga_gain, vga_gain_linear

__all__ = ["AdcClipLevel", "adc_clip_level", "VGA_RULES", "VgaSolve", "vga_solve_gain", "adc_clip_peak_v", "AdcClip",
           "adc_clip_at_probability", "adc_clip_from_pdf", "AdcClipTail", "adc_clip_tail", "adc_clip_tail_at"]


class AdcClipLevel(NamedTuple):
    clip_v: float
    signal_rms_v: float      # RMS of the noisy signal at the ADC (0 for the "fast" method)
    p_lower: float           # probability used on the lower tail


def adc_clip_level(h_sym_v, n_levels, *, method="slow", p_qc=None, sigma_noise_v=None, noise_pdf=None,
                   bin_v=None, per_side="one_tail"):
    """Clip level of the ADC from the symbol-spaced pulse at its input.

    Parameters
    ----------
    h_sym_v : array_like
        Symbol-spaced pulse at the ADC input (Tx FFE, channel and CTLE; no Rx FFE), at the sampling phase.
    n_levels : int
    method : {"slow", "fast"}, default "slow"
        "slow": the noiseless signal PDF (93A.1.7.1 on ``h_sym_v``) convolved with the noise, and the
        level the sum exceeds with the clip probability (178A-29, 178A-30 of IEEE P802.3dj D3.3, a draft; sheet method "Slow"). "fast": the
        peak sum |h| (sheet method "Fast"; no clipping without noise).
    p_qc : float
        P_qc, for "slow".
    sigma_noise_v : float, optional
        RMS of Gaussian noise at the ADC (178A-31), for "slow"; or give ``noise_pdf``.
    noise_pdf : BinnedPdf, optional
        Noise and interference PDF at the ADC, for "slow" (its bin width is used).
    bin_v : float, optional
        PDF bin for "slow" with ``sigma_noise_v`` (default: 1/2000 of sum |h|).
    per_side : {"one_tail", "split"}, default "one_tail"
        "one_tail": probability ``p_qc`` on the lower tail, the level ``-CDF^-1(p_qc)``, so 2 ``p_qc`` in total for
        a symmetric PDF. "split": ``p_qc / 2`` on the lower tail (178A-29), i.e. ``p_qc`` in total for
        a symmetric PDF.

    Returns
    -------
    AdcClipLevel

    Examples
    --------
    >>> round(adc_clip_level([1.0, 0.5], 2, method="fast").clip_v, 6)
    1.5
    >>> c = adc_clip_level([1.0], 2, p_qc=2e-3, sigma_noise_v=0.1, bin_v=1e-3)
    >>> round(c.clip_v, 2), c.p_lower                      # 1 + 0.1 Q^-1(2 * 2e-3), half the symbols at -1
    (1.27, 0.002)
    """
    if method == "fast":
        return AdcClipLevel(float(adc_clip_peak_v(h_sym_v)), 0.0, 0.0)
    if method != "slow":
        raise ValueError('method must be "slow" or "fast"')
    if p_qc is None or not 0 < p_qc < 1:
        raise ValueError("the slow method needs 0 < p_qc < 1")
    if per_side not in ("one_tail", "split"):
        raise ValueError('per_side must be "one_tail" or "split"')
    p = float(p_qc) if per_side == "one_tail" else float(p_qc) / 2
    if noise_pdf is None:
        if sigma_noise_v is None:
            raise ValueError("the slow method needs sigma_noise_v or noise_pdf")
        b = float(bin_v) if bin_v else float(np.sum(np.abs(h_sym_v))) / 2000
        noise_pdf = pdf_gaussian(float(sigma_noise_v), 2 * 8.0, b)
    elif not isinstance(noise_pdf, BinnedPdf):
        raise TypeError("noise_pdf must be a BinnedPdf")
    signal = pdf_peak_distortion(np.asarray(h_sym_v, dtype=float), int(n_levels), noise_pdf.bin_v)
    c = adc_clip_from_pdf(signal, noise_pdf, p)
    return AdcClipLevel(float(c.clip_v), float(c.signal_rms_v), p)


#: rules of :func:`vga_solve_gain`
VGA_RULES = ("clip_probability", "peak")


# ------------------------------------------------------------------ Fixed: solved once

class VgaSolve(NamedTuple):
    """``gain``: the realized setting. ``rule_clip_v``: the level the rule asks for at the VGA's input;
    ``clip_v``: the ADC's clip level referred there at the realized gain (they differ only by the VGA's
    range and step). ``clip_probability``: P(|x| > clip_v) at that gain, both tails."""

    gain: VgaGain
    rule_clip_v: float
    clip_v: float
    clip_probability: float


def vga_solve_gain(h_sym_v, n_levels, full_scale_v, *, rule="clip_probability", p_qc=None, sigma_noise_v=None,
                   noise_pdf=None, sigma_output_v=0.0, per_side="one_tail", bin_v=None, min_db=-np.inf, max_db=np.inf,
                   step_db=0.0, clip_backoff_db=0.0):
    """Solve a VGA's gain once: the Fixed mode of gain control.

    Everything is referred to the VGA's input: the rule gives a clip level CL there, the gain that puts
    it at the ADC's clip level (the full scale F, without a backoff) is g = F / CL, and the VGA's range
    and step make of that what they can.

    Parameters
    ----------
    h_sym_v : array_like
        Symbol-spaced pulse at the ADC with the VGA at 0 dB (at the sampling phase).
    n_levels : int
    full_scale_v : float
        The ADC's full scale F, at its input.
    rule : {"clip_probability", "peak"}, default "clip_probability"
        "clip_probability": the noiseless signal PDF convolved with the noise, and the level the sum
        exceeds with probability ``p_qc`` (178A-29, 178A-30; :func:`~linkelf.core.analysis.clipping.adc_clip_level`,
        ``method="slow"``). "peak": the peak sum of |h| (``method="fast"``), no clipping without noise.
    p_qc : float, optional
        Target clip probability, for "clip_probability".
    sigma_noise_v : float, optional
        RMS of the Gaussian noise referred to the VGA's input; or give ``noise_pdf``.
    noise_pdf : BinnedPdf, optional
        Noise and interference PDF referred to the VGA's input.
    sigma_output_v : float, default 0
        RMS of noise that joins after the gain (the VGA's output-referred noise, the ADC's own): it
        does not scale with the gain, so the solve iterates on the gain; only with ``sigma_noise_v``.
    per_side : {"one_tail", "split"}, default "one_tail"
        As :func:`~linkelf.core.analysis.clipping.adc_clip_level`: ``p_qc`` on one tail (2 ``p_qc`` in total), or
        ``p_qc / 2`` per tail (the proposed text).
    bin_v : float, optional
        PDF bin (default: 1/2000 of sum |h|; ignored with ``noise_pdf``, whose bin is used).
    min_db, max_db, step_db : float
        The VGA's knobs (:func:`~linkelf.core.signal.analog.vga.vga_gain`).
    clip_backoff_db : float, default 0
        The ADC's clip backoff: the rule's level goes on F 10^(-backoff / 20), so the gain is
        lower by the backoff and the rule's probability stays.

    Returns
    -------
    VgaSolve

    Examples
    --------
    >>> s = vga_solve_gain([0.5, 0.25], 2, 1.5, rule="peak")
    >>> round(s.gain.gain_db, 3), round(s.rule_clip_v, 6), s.clip_probability    # 1.5 / 0.75 = 6.02 dB
    (6.021, 0.75, 0.0)
    >>> s = vga_solve_gain([0.5], 2, 0.8, p_qc=1e-3, sigma_noise_v=0.05, bin_v=1e-4)
    >>> round(s.rule_clip_v, 3), f"{s.clip_probability:.1e}"          # 0.5 + 0.05 Q^-1(2e-3); twice p_qc in total
    (0.644, '2.0e-03')
    >>> round(vga_solve_gain([0.5, 0.25], 2, 1.5, rule="peak", clip_backoff_db=6.0).gain.gain_db, 3)
    0.021
    """
    if rule not in VGA_RULES:
        raise ValueError(f"rule must be one of {VGA_RULES}")
    full_scale_v = float(full_scale_v)
    if not full_scale_v > 0:
        raise ValueError("full_scale_v must be positive")
    clip_at_adc_v = adc_backoff_clip_v(full_scale_v, clip_backoff_db)
    h = np.asarray(h_sym_v, dtype=float)
    b = float(noise_pdf.bin_v) if isinstance(noise_pdf, BinnedPdf) else (
        float(bin_v) if bin_v else float(np.sum(np.abs(h))) / 2000)
    gain, sigma = 1.0, sigma_noise_v
    if rule == "peak":
        rule_clip = adc_clip_level(h, n_levels, method="fast").clip_v
    else:
        for _ in range(16):                                               # one pass without output-referred noise
            if sigma_noise_v is not None:
                sigma = float(np.hypot(sigma_noise_v, float(sigma_output_v) / gain))
            rule_clip = adc_clip_level(h, n_levels, method="slow", p_qc=p_qc, sigma_noise_v=sigma, noise_pdf=noise_pdf,
                                       bin_v=b, per_side=per_side).clip_v
            new = clip_at_adc_v / rule_clip
            done = new == gain or not sigma_output_v
            gain = new
            if done:
                break
    setting = vga_gain(20 * np.log10(clip_at_adc_v / rule_clip), min_db=min_db, max_db=max_db, step_db=step_db)
    g = float(vga_gain_linear(setting.gain_db))
    clip_v = clip_at_adc_v / g
    signal = pdf_peak_distortion(h, int(n_levels), b)
    if noise_pdf is None and sigma_noise_v is None:                       # no noise: the PDF's bins are true atoms
        p = float(np.sum(signal.y[np.abs(signal.x_v) > clip_v * (1 + 1e-12)]))
    else:
        noise = noise_pdf if noise_pdf is not None else pdf_gaussian(
            float(np.hypot(sigma_noise_v, float(sigma_output_v) / g)), 8.0, b)
        p = adc_clip_tail(pdf_convolve(signal, noise), clip_v).probability
    return VgaSolve(setting, float(rule_clip), clip_v, p)


def adc_clip_peak_v(h_sym_v):
    """Peak of the symbol-spaced signal for worst-case data (sum of |h|).

    Examples
    --------
    >>> float(adc_clip_peak_v([0.5, -0.25]))
    0.75
    """
    return np.abs(_vector(h_sym_v)).sum()


class AdcClip(NamedTuple):
    clip_v: float
    signal_rms_v: float


def adc_clip_at_probability(h_sym_v, n_levels, bin_v, sigma_noise_v, p_clip, *, drop_small_cursors=False,
                            sequential_sum=False, rms=True):
    """Clip level reached with probability p_clip by the signal plus Gaussian noise.

    Parameters
    ----------
    h_sym_v : array_like
        Symbol-spaced pulse at the ADC.
    n_levels : int
    bin_v : float
    sigma_noise_v : float
        RMS of the noise at the ADC.
    p_clip : float
        Clipping probability.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`linkelf.core.operators.distributions.pdf_peak_distortion` for the signal PDF. True removes cursors of at most one bin.
    sequential_sum : bool, default False
        Verification switch (``noise-rms-pairwise``), passed to :func:`adc_clip_from_pdf`. True
        sums the PDF of the sum left to right.
    rms : bool, default True
        Compute the RMS of signal plus noise. False returns NaN for it and needs only the lowest bins
        of the signal PDF for the clip level, which is the same number.

    Returns
    -------
    AdcClip
        Clip level and the RMS of signal plus noise.

    Notes
    -----
    The noise is evaluated on the signal PDF's grid as density * bin, without renormalizing. The signal PDF
    keeps every cursor.

    Computation: as :func:`adc_clip_from_pdf`. With ``rms=False`` the signal PDF is built only from
    its lowest bin up to the bins the clip level reads (:func:`linkelf.core.operators.distributions.pdf_peak_distortion`
    builds every bin by the same operations; the lower ones depend on no higher bin); a clip level
    the bound does not decide is taken from the whole PDF.

    Examples
    --------
    >>> c = adc_clip_at_probability([1.0], 2, 0.01, 0.05, 1e-3)
    >>> round(float(c.clip_v), 2)
    1.14
    >>> float(adc_clip_at_probability([1.0], 2, 0.01, 0.05, 1e-3, rms=False).clip_v) == float(c.clip_v)
    True
    """
    bins = _PeakDistortionBins(h_sym_v, n_levels, bin_v, drop_small_cursors=drop_small_cursors)
    x_v = (bins.min_bin + np.arange(bins.size, dtype=float)) * bin_v  # the signal PDF's grid (BinnedPdf.x_v)
    density = np.exp(-x_v**2 / (2 * sigma_noise_v**2)) / (np.sqrt(2 * np.pi) * sigma_noise_v)
    noise = BinnedPdf(bins.min_bin, density * bin_v, bin_v)
    if not rms:
        p = np.real(p_clip)
        if _tail_inputs_ok(noise.y, p) and p <= noise.y.sum() / 4:  # the signal PDF's mass is 1
            search = _TailSearch(noise.y, bins.size, p, signal_mass=2.0)
            n_bins = search.first_guess(bins.size)
            while n_bins < bins.size:  # the whole PDF is the fall-back below
                lower = bins.lower(n_bins)
                k, n_bins = search.bin(lower)
                if k is not None:
                    return AdcClip(-(2 * bins.min_bin + float(k)) * bin_v, np.nan)
                if n_bins <= lower.size:
                    break
    signal = BinnedPdf(bins.min_bin, bins.lower(bins.size), bin_v)
    clip = _adc_clip(signal, noise, p_clip, sequential_sum=sequential_sum, rms=rms)
    return clip if rms else AdcClip(clip.clip_v, np.nan)


def adc_clip_from_pdf(signal_pdf, noise_pdf, p_clip, *, sequential_sum=False):
    """Clip level reached with probability p_clip by the signal plus independent noise and
    interference, given both as PDFs.

    Parameters
    ----------
    signal_pdf : BinnedPdf
        Signal at the ADC (e.g. :func:`linkelf.core.operators.distributions.pdf_peak_distortion` of the symbol-spaced
        pulse).
    noise_pdf : BinnedPdf
        Noise and interference at the ADC, same bin width.
    p_clip : float
        Clipping probability (lower tail of the sum).
    sequential_sum : bool, default False
        Verification switch (``noise-rms-pairwise``), passed to :func:`linkelf.core.operators.distributions.pdf_rms_v`.
        True sums left to right instead of pairwise.

    Returns
    -------
    AdcClip
        Clip level (the magnitude of the ``p_clip`` point of the lower tail) and the RMS of the sum.

    Notes
    -----
    Computation: the clip level is the first bin where the CDF of the sum (the running sum of the
    bins of ``pdf_convolve(signal_pdf, noise_pdf)``) reaches ``p_clip``. That CDF at bin k is also
    sum_t noise[t] * CDF_signal[k - t], one dot product per bin, so the bin is found by bisection.
    Both sums have nonnegative terms, so each has a small relative error bound (:class:`_TailSearch`);
    the bisection's bin is taken only when the bound decides it for the running sum too (the CDF at
    the bin and the one below are on the right sides of ``p_clip`` by more than the bound), so it is
    the same bin, whatever the summation order. Otherwise (a CDF within about 1e-10 relative of
    ``p_clip`` for PDFs of 15,000 bins) the PDF of the sum is convolved up to the bin where its CDF
    reaches ``p_clip`` (growing blocks of direct convolution, the same running sum of the same
    bins). The RMS comes from the moments of the two
    PDFs. With ``sequential_sum`` the whole PDF of the sum is formed on the nonzero supports and
    summed left to right, and the clip level is read from it. A ``p_clip`` above half
    the mass falls where the CDF is flat to rounding; there the full convolution is used as before.
    All agree with the full convolution.

    See Also
    --------
    adc_clip_at_probability : the same with Gaussian noise of a given RMS.
    linkelf.core.analysis.slicer_noise.quantization_noise_pdf

    Examples
    --------
    >>> from linkelf.core.operators.distributions import pdf_peak_distortion, pdf_delta
    >>> c = adc_clip_from_pdf(pdf_peak_distortion([1.0], 2, 0.5), pdf_delta(0.5), 0.25)
    >>> float(c.clip_v), float(c.signal_rms_v)
    (1.0, 1.0)
    """
    return _adc_clip(signal_pdf, noise_pdf, p_clip, sequential_sum=sequential_sum)


class AdcClipTail(NamedTuple):
    probability: float
    sigma_v: float


def adc_clip_tail(pdf, clip_v):
    """What saturation at +-clip_v does to a signal of a given PDF: how often it clips, and by how much.

    Parameters
    ----------
    pdf : BinnedPdf
        Signal plus noise at the ADC's input (or referred to any point, with ``clip_v`` referred there
        too), each bin's probability spread uniformly over the bin.
    clip_v : float
        Clip level, positive: where the input saturates, the full scale unless there is a backoff.

    Returns
    -------
    AdcClipTail
        ``probability``: P(|x| > clip_v), both tails. ``sigma_v``: the RMS of the saturation error
        x - sat(x), from sigma_c^2 = E[(|x| - clip_v)^2; |x| > clip_v], which is
        2 * integral from clip_v up of (x - clip_v)^2 p(x) dx for a symmetric PDF.

    Notes
    -----
    Not part of the draft Annex 178A, which defines the clip level by a probability and models no clipping
    error. This is LinkElf's own measure: its variance is exact for the given PDF, but it says
    nothing about how the error is correlated with the signal or in time; see ``adc_clipping`` in
    :mod:`linkelf.engines.statistical.noise`.

    Examples
    --------
    A uniform input on +-1 V clipped at +-0.5 V: half the samples clip, sigma_c^2 = (1 - 0.5)^3 / 3.

    >>> u = BinnedPdf(-1000, np.r_[0.5, np.ones(1999), 0.5] / 2000, 1e-3)
    >>> t = adc_clip_tail(u, 0.5)
    >>> round(t.probability, 4), round(t.sigma_v**2, 5)
    (0.5, 0.04167)
    """
    clip_v = float(clip_v)
    if not clip_v > 0:
        raise ValueError("clip_v must be positive")
    x, half = pdf.x_v, pdf.bin_v / 2
    density = np.asarray(pdf.y, dtype=float) / pdf.bin_v
    p = s2 = 0.0
    for sign in (1.0, -1.0):                                              # upper tail, then the mirrored lower
        hi = sign * x + half - clip_v                                     # bin edges above clip_v
        lo = np.maximum(sign * x - half - clip_v, 0.0)
        over = hi > 0
        p += float(np.sum(density[over] * (hi[over] - lo[over])))
        s2 += float(np.sum(density[over] * (hi[over] ** 3 - lo[over] ** 3))) / 3
    return AdcClipTail(p, float(np.sqrt(s2)))


def adc_clip_tail_at(h_sym_v, n_levels, bin_v, sigma_noise_v, clip_v, *, drop_small_cursors=False):
    """:func:`adc_clip_tail` of a symbol-spaced pulse plus Gaussian noise of a given RMS.

    Parameters
    ----------
    h_sym_v : array_like
        Symbol-spaced pulse at the ADC.
    n_levels : int
    bin_v : float
    sigma_noise_v : float
        RMS of the noise at the ADC.
    clip_v : float
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`linkelf.core.operators.distributions.pdf_peak_distortion` for the signal PDF. True removes cursors of at most one bin.

    Returns
    -------
    AdcClipTail

    Examples
    --------
    NRZ levels +-1 V with 0.1 V of noise, clipped at 1.2 V: the 2 sigma tail of each level's outer side.

    >>> t = adc_clip_tail_at([1.0], 2, 1e-3, 0.1, 1.2)
    >>> round(t.probability, 3)
    0.023
    """
    signal = pdf_peak_distortion(h_sym_v, int(n_levels), bin_v, drop_small_cursors=drop_small_cursors)
    noise = pdf_gaussian(float(sigma_noise_v), 8.0, bin_v)
    return adc_clip_tail(pdf_convolve(signal, noise), clip_v)


def _adc_clip(signal_pdf, noise_pdf, p_clip, *, sequential_sum=False, rms=True):
    """:func:`adc_clip_from_pdf`; ``rms=False`` skips the RMS (NaN) where it costs a convolution.

    ``sequential_sum`` is a verification switch (``noise-rms-pairwise``), as on
    :func:`adc_clip_from_pdf`.

    The public functions call this one, not each other, so that a test patch of one does not reach
    the other."""
    a, b = signal_pdf, noise_pdf
    if a.bin_v != b.bin_v:
        raise ValueError("bin size must be equal")
    # Lower tail (p_clip up to half the mass): the CDF there grows by much more than its rounding, so
    # the bin where it reaches p_clip does not depend on the summation order. Higher up the CDF is
    # flat to rounding, and the plain full convolution decides the bin as before.
    p = np.real(p_clip)
    lower_tail = (np.isfinite(a.y).all() and np.isfinite(b.y).all() and a.y.any() and b.y.any()
                  and 0 < p <= a.y.sum() * b.y.sum() / 2)
    if lower_tail and (not sequential_sum or not rms):
        k = None
        if _tail_inputs_ok(b.y, p) and (a.y >= 0).all():
            k, _ = _TailSearch(b.y, a.y.size, p, signal_mass=a.y.sum()).bin(a.y)
        if k is not None:
            return AdcClip(-(a.min_bin + b.min_bin + float(k)) * a.bin_v, _sum_rms_v(a, b) if rms else np.nan)
        if not sequential_sum:
            return AdcClip(-_lower_tail_point_v(a, b, p_clip), _sum_rms_v(a, b) if rms else np.nan)
    # the whole PDF of the sum (COM's left-to-right RMS needs every bin), on the nonzero supports
    both = _convolve_on_support(a, [b]) if lower_tail else pdf_convolve(a, b)
    return AdcClip(-cdf_inverse_v(both.x_v, np.cumsum(both.y), p_clip),
                   pdf_rms_v(both.x_v, both.y, sequential_sum=sequential_sum) if rms else np.nan)


def _tail_inputs_ok(noise_y, p):
    return bool(np.isfinite(p) and p > 0 and np.isfinite(noise_y).all() and (noise_y >= 0).all()
                and noise_y.any())


class _TailSearch:
    """The first bin where the CDF of signal + noise reaches ``p``, decided by a rounding bound.

    The PDF of the sum is ``c = pdf_convolve(a, b)`` (signal a, noise b, on the grid of the full
    convolution: bin k of c starts at a.min_bin + b.min_bin + k). Its CDF is

        C(k) = sum_{j <= k} sum_t b[t] a[j - t] = sum_t b[t] A[k - t],    A = cumsum(a),

    one dot product per bin instead of the running sum of the convolved bins. Every term is
    nonnegative, so whatever the order, a sum of n rounded terms is within a relative
    gamma_n = n u / (1 - n u) of its exact value (u = 2^-53; Higham, Accuracy and Stability of
    Numerical Algorithms, 2nd ed., chapters 3 and 4); products that underflow add at most 2^-1074 each.
    Along any term, the running sum of the convolved bins (any of the three forms in
    :func:`_adc_clip`) takes one product, at most ``n_a + n_b`` adds in its bin and as many in the
    running sum, and the dot product here takes ``n_a`` adds in A, one product and ``n_b`` adds. So
    they are within relative ``3 (n_a + n_b + 1) u`` of each other, and ``tol = 16 (n_a + n_b + 4) u``
    leaves a factor of 5 to spare; ``ETA`` covers underflow. When the dot products at k and at k - 1
    are farther from ``p`` than ``3 tol``, the running sum crosses ``p`` at k too, and the running
    sum never decreases (nonnegative bins), so k is its first bin at or above ``p``. Otherwise
    :meth:`bin` gives no answer and the caller computes the bins.

    Only b's core enters the dot products: the bins outside it carry at most ``1e-3 tol p`` of b's
    mass, which bounds what they add to C(k). The signal may be given as its lowest bins only
    (``a_lower``): bins of C that read above them are not decided, and :meth:`bin` asks for more.
    """

    #: absolute allowance for underflowed products (2^-1074 per product, about 1e8 products at most)
    ETA = 1e-300

    def __init__(self, noise_y, signal_size, p, *, signal_mass):
        b = np.asarray(noise_y, dtype=float)
        self.b, self.n_a, self.p = b, int(signal_size), float(p)
        self.tol = 16.0 * (self.n_a + b.size + 4) * (np.finfo(float).eps / 2)
        lower, upper_rev = np.cumsum(b), np.cumsum(b[::-1])  # mass at or below each bin / at or above, reversed
        self.a_mass = float(signal_mass) * (1 + self.tol)  # upper bound of the signal's total mass
        drop = 1e-3 * self.tol * self.p / (2 * self.a_mass)
        nz = np.flatnonzero(b)
        self.ib = int(nz[0])
        # core t1..t2: the bins below t1 and those above t2 carry at most `drop` each
        self.t1 = max(int(np.searchsorted(lower, drop, side="right")), self.ib)
        self.t2 = max(min(b.size - 1 - int(np.searchsorted(upper_rev, drop, side="right")), int(nz[-1])), self.t1)
        outside = ((lower[self.t1 - 1] if self.t1 > 0 else 0.0)
                   + (upper_rev[b.size - 2 - self.t2] if self.t2 + 1 < b.size else 0.0))
        self.dropped = self.a_mass * float(outside) * (1 + self.tol)  # bound of what the bins outside add
        # a bin of b with at least half of b's mass at or below it (for the bound on how far to look)
        self.t_half = int(np.searchsorted(lower, lower[-1] / 2, side="left"))
        self.mass_below_half = float(lower[self.t_half]) * (1 - self.tol)

    def first_guess(self, signal_size):
        """Signal bins to build first: the noise core below its middle, and an eighth of the grid."""
        return int(min(signal_size, max(self.t_half - self.t1, 0) + max(256, signal_size // 8)))

    def bin(self, a_lower):
        """``(k, 0)`` with k the decided bin of c; ``(None, n)`` when not decided: n > a_lower.size
        signal bins may decide it, n <= a_lower.size means none will (compute the bins)."""
        a = np.asarray(a_lower, dtype=float)
        n_lower, full = a.size, a.size >= self.n_a
        nza = np.flatnonzero(a)
        if nza.size == 0:
            return None, (0 if full else 2 * n_lower + 256)
        cdf = np.cumsum(a)
        rev = cdf[::-1].copy()  # rev[n_lower - 1 - m] = A[m]
        b, t1, t2, tol, eta, p = self.b, self.t1, self.t2, self.tol, self.ETA, self.p

        def C(k):  # sum_{t1 <= t <= t2} b[t] A[k - t]
            hi, lo = min(t2, k), max(t1, k - (n_lower - 1))
            s = n_lower - 1 - k
            value = float(np.dot(b[lo: hi + 1], rev[s + lo: s + hi + 1])) if lo <= hi else 0.0
            if lo > t1:  # A[k - t] for k - t past the last signal bin: the whole mass (full signal only)
                value += float(cdf[-1]) * float(np.sum(b[t1: min(lo, hi + 1)]))
            return value

        k_first = int(nza[0]) + self.ib  # the bins of c below are exactly 0
        k_last = self.n_a + b.size - 2
        k_top = k_last if full else min(k_last, n_lower - 1 + t1)  # above, C reads unbuilt signal bins
        if k_top < k_first or C(k_top) < p:
            if full:
                return None, 0
            # more signal bins: C(k) >= A[k - t_half] * (b's mass at or below t_half), so C reaches p
            # by the bin where A reaches p over that mass, if a_lower gets there
            reach = np.flatnonzero(cdf * self.mass_below_half >= p * (1 + 4 * tol))
            need = (int(reach[0]) + self.t_half - t1 + 2) if reach.size else 2 * n_lower + 256
            return None, int(min(max(need, n_lower + 1), self.n_a))
        lo, hi = k_first, k_top
        if C(lo) >= p:
            hi = lo
        while hi - lo > 1:  # C(lo) < p <= C(hi)
            mid = (lo + hi) // 2
            if C(mid) >= p:
                hi = mid
            else:
                lo = mid
        k = hi
        decided = C(k) * (1 - 3 * tol) - 3 * eta >= p
        if decided and k > k_first:
            decided = (C(k - 1) + self.dropped) * (1 + 3 * tol) + 3 * eta < p
        return (k, 0) if decided else (None, 0)


def _lower_tail_point_v(a, b, probability):
    """:func:`linkelf.core.operators.distributions.cdf_inverse_v` of the PDF of the sum (``pdf_convolve(a, b)``) at
    ``probability`` > 0, computing that PDF only up to the bin where its CDF reaches it.

    The CDF is the same running sum of the same bins, which start where both supports start (the
    bins before are 0); they are computed in growing blocks of direct convolution."""
    ia, ib = int(np.flatnonzero(a.y)[0]), int(np.flatnonzero(b.y)[0])
    ya, yb = a.y[ia:], b.y[ib:]
    n = ya.size + yb.size - 1  # bins of the sum from the first nonzero one
    first = a.min_bin + b.min_bin  # as pdf_convolve
    total = 0.0
    start, stop = 0, min(n, 256)
    while start < n:
        # bins k = start..stop-1, c[k] = sum_t yb[t] ya[k - t] (t < stop): a valid-mode convolution
        # of yb[:stop] with ya[start - len + 1: stop], zero outside ya
        v = yb[:stop]
        lo = start - v.size + 1
        seg = ya[max(lo, 0): min(stop, ya.size)]
        left = max(0, -lo)
        x = np.concatenate([np.zeros(left), seg, np.zeros(stop - lo - left - seg.size)])
        block = np.convolve(x, v, mode="valid")
        cdf = np.cumsum(np.concatenate([[total], block]))[1:]
        reached = cdf >= np.real(probability)
        if reached.any():
            return (first + float(ia + ib + start + int(np.argmax(reached)))) * a.bin_v
        total = cdf[-1]
        start, stop = stop, min(n, stop + max(stop // 2, 256))
    return (first + float(a.y.size + b.y.size - 2)) * a.bin_v  # never reached: the last bin


def _sum_rms_v(a, b):
    """RMS about 0 V of the PDF of the sum (``pdf_convolve(a, b)``) from the moments of ``a`` and
    ``b``: sum_k x_k^2 c_k = S2a S0b + 2 S1a S1b + S0a S2b, the same bins summed in another order."""
    xa, xb = a.x_v, b.x_v
    s0a, s1a, s2a = a.y.sum(), (xa * a.y).sum(), (np.square(xa) * a.y).sum()
    s0b, s1b, s2b = b.y.sum(), (xb * b.y).sum(), (np.square(xb) * b.y).sum()
    return np.sqrt(s2a * s0b + 2 * s1a * s1b + s0a * s2b)


def _convolve_on_support(first, terms):
    """``first`` convolved with every PDF of ``terms`` in turn (:func:`pdf_convolve`), on the
    nonzero supports only: the result has the same grid as the full convolutions, and the bins
    outside the support, exactly 0 there, are filled in once at the end. With the ``grid`` form of
    :func:`~linkelf.core.analysis.slicer_noise.quantization_noise_pdf` each term spans the whole interference grid but is nonzero on a few bins."""

    def support(y):
        nz = np.flatnonzero(y)
        return (int(nz[0]), int(nz[-1]) + 1) if nz.size else (0, 0)

    lo, hi = support(first.y)
    y, offset, size, min_bin = first.y[lo:hi], lo, first.y.size, first.min_bin
    for t in terms:
        if t.bin_v != first.bin_v:
            raise ValueError("bin size must be equal")
        a, b = support(t.y)
        y = np.convolve(y, t.y[a:b]) if y.size and b > a else np.zeros(0)
        offset, size, min_bin = offset + a, size + t.y.size - 1, min_bin + t.min_bin
    out = np.zeros(size)
    out[offset: offset + y.size] = y
    return BinnedPdf(min_bin, out, first.bin_v)
