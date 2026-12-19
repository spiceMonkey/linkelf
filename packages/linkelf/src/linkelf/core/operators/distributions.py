"""Binned probability distributions: PDFs of interference and noise, and their CDFs.

A :class:`BinnedPdf` holds probabilities on a uniform voltage grid ``(min_bin + k) * bin_v``. The
statistical engine builds interference PDFs from symbol-spaced cursors (:func:`pdf_peak_distortion`),
noise PDFs from Gaussians (:func:`pdf_gaussian`), combines independent contributions by convolution
(:func:`pdf_convolve`) and reads error probabilities from the tails (:func:`pdf_tails`,
:func:`~linkelf.core.analysis.eye.cdf_at_margin`).

Equation numbers refer to IEEE 802.3 annex 93A.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.special import erfcinv

from linkelf.core.operators.numeric import _vector, round_half_away

__all__ = ["BinnedPdf", "CdfCurves", "pdf_delta", "pdf_convolve", "pdf_gaussian", "pdf_uniform", "pdf_from_masses",
           "pam_levels", "pam_power", "pdf_peak_distortion", "pdf_stretch", "pdf_sum", "pdf_std_v", "pdf_rms_v",
           "pdf_tails", "cdf_inverse_v", "ber_to_q", "peak_at_probability_v"]


# ------------------------------------------------------------------ binned PDF

class BinnedPdf(NamedTuple):
    """Probability ``y[k]`` at voltage ``(min_bin + k) * bin_v``.

    ``min_bin`` is an integer for a PDF on the bin grid; a fractional value places the whole PDF off
    the grid by that fraction of a bin (for example an eye contour offset), and convolution keeps it.
    """

    min_bin: float
    y: np.ndarray
    bin_v: float

    @property
    def x_v(self) -> np.ndarray:
        """Voltage of each bin, in V."""
        return (self.min_bin + np.arange(self.y.size, dtype=float)) * self.bin_v


def pdf_delta(bin_v):
    """All probability at 0 V.

    Parameters
    ----------
    bin_v : float
        Bin width in V.

    Returns
    -------
    BinnedPdf

    Examples
    --------
    >>> p = pdf_delta(1e-3)
    >>> p.min_bin, p.y.tolist()
    (0, [1.0])
    """
    return BinnedPdf(0, np.ones(1), bin_v)



#: the relative error :func:`_tail_exact_convolve` allows a bin, against the largest bin at or beyond it on its side of the peak
_TAIL_TOLERANCE = 1e-10
#: the bins at each end of a convolution summed directly
_DIRECT_END = 1024


def _tail_exact_convolve(a, b) -> np.ndarray:
    """The linear convolution of two non-negative sequences by FFT, accurate far down its tails.

    One FFT's rounding error is about 1e-16 of the largest bin wherever a bin is, so the tails of a PDF below that are lost. Multiplied
    first by a common exponential, exp(theta i), the two sequences' convolution is the wanted one times exp(theta k), whose largest bin
    lies where theta puts it: its FFT is accurate there, and dividing the exponential out gives the tail (the method of exponential
    shifts; Wilson and Keich, "Accurate pairwise convolutions of non-negative vectors via FFT", Computational Statistics and Data
    Analysis 101, 2016). The peak is read with no tilt and each side by as many tilts as it needs, until every bin's error is below
    :data:`_TAIL_TOLERANCE` of the largest bin at or beyond it; the last :data:`_DIRECT_END` bins at each end, and any bin no tilt
    reaches, are summed directly."""
    import scipy.fft

    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    n_out = a.size + b.size - 1
    n = scipy.fft.next_fast_len(n_out, real=True)
    i, j = np.arange(a.size, dtype=float), np.arange(b.size, dtype=float)
    k = np.arange(n_out, dtype=float)
    with np.errstate(divide="ignore"):
        la, lb = np.log(a), np.log(b)

    def tilted(theta):
        """The convolution read at one tilt, its error bound per bin, and where the tilted one's mean lies."""
        ea, eb = la + theta * i, lb + theta * j
        ma, mb = ea.max(), eb.max()
        ta, tb = np.exp(ea - ma), np.exp(eb - mb)
        y = scipy.fft.irfft(scipy.fft.rfft(ta, n) * scipy.fft.rfft(tb, n), n)[:n_out]
        scale = np.exp(np.minimum(ma + mb - theta * k, 700.0))
        error = 4e-16 * np.sqrt(np.sum(ta * ta) * np.sum(tb * tb)) * np.log2(n)
        return np.maximum(y, 0.0) * scale, error * scale

    def mean(theta):
        ea, eb = la + theta * i, lb + theta * j
        ta, tb = np.exp(ea - ea.max()), np.exp(eb - eb.max())
        return float(ta @ i / ta.sum() + tb @ j / tb.sum())

    out, bound = tilted(0.0)
    peak = int(np.argmax(out))
    direct = np.zeros(n_out, dtype=bool)
    for side in (1, -1):
        # the bins from the peak to this end, in order away from the peak
        at = np.arange(peak, n_out) if side > 0 else np.arange(peak, -1, -1)
        edge = at.size - min(_DIRECT_END, at.size)                      # beyond it the direct sums
        beyond = np.maximum.accumulate(out[at][::-1])[::-1]
        good = bound[at] <= _TAIL_TOLERANCE * beyond
        reached = int(np.argmin(good)) if not good.all() else at.size   # the first bin not yet accurate
        step = max(reached, 16)
        while reached < edge:
            target, lo, hi = float(at[min(reached + step // 2, at.size - 1)]), 0.0, 1e-6
            while side * (mean(side * hi) - target) < 0 and hi < 50.0:
                lo, hi = hi, 2 * hi
            for _ in range(24):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if side * (mean(side * mid) - target) < 0 else (lo, mid)
            y, e = tilted(side * hi)
            y, e = y[at], e[at]
            beyond = np.maximum.accumulate(y[::-1])[::-1]
            good = e <= _TAIL_TOLERANCE * beyond
            good[:reached] = True
            stop = int(np.argmin(good)) if not good.all() else at.size
            if stop <= reached:                                         # this tilt lies past the first bin: one nearer it, or the sum
                if step <= 2:
                    break
                step //= 4
                continue
            out[at[reached:stop]] = y[reached:stop]
            step, reached = max(stop - reached, 16), stop
        direct[at[min(reached, edge):]] = True
    for m in np.flatnonzero(direct):
        lo, hi = max(0, m - b.size + 1), min(a.size, m + 1)
        out[m] = float(a[lo:hi] @ b[m - hi + 1: m - lo + 1][::-1])
    return out


def pdf_convolve(a, b, *, snap_to_grid=False):
    """PDF of the sum of two independent variables on the same grid (93A-39 step).

    Parameters
    ----------
    a, b : BinnedPdf
        Same ``bin_v``.
    snap_to_grid : bool, default False
        Verification switch (``noise-conv-grid-snap``). True rounds the summed ``min_bin`` to the
        nearest bin, half away from zero. Default: keep the exact fractional offset (93A.1.7.1 NOTE 1 leaves the
        grid handling open).

    Returns
    -------
    BinnedPdf
        ``min_bin`` is the exact sum of the two, fractional parts included (rounded with
        ``snap_to_grid``).

    Notes
    -----
    Only a PDF that starts off the grid has a fractional ``min_bin``. Eye contours are the usual case, and
    rounding would move them by at most half a bin.

    See Also
    --------
    pdf_peak_distortion, pdf_sum

    Examples
    --------
    >>> p = pdf_convolve(BinnedPdf(-1, np.array([0.5, 0.5]), 1.0), BinnedPdf(0, np.array([0.5, 0.5]), 1.0))
    >>> p.min_bin, p.y.tolist()
    (-1, [0.25, 0.5, 0.25])
    """
    if a.bin_v != b.bin_v:
        raise ValueError("bin size must be equal")
    min_bin = a.min_bin + b.min_bin
    if snap_to_grid:
        min_bin = int(round_half_away(min_bin))
    return BinnedPdf(min_bin, np.convolve(a.y, b.y), a.bin_v)


def pdf_gaussian(sigma_v, half_span_sigmas, bin_v, *, eps_floor=False):
    """Gaussian PDF truncated at +-half_span_sigmas * sigma_v and normalized on the grid (93A-42).

    Parameters
    ----------
    sigma_v : float
        Standard deviation in V.
    half_span_sigmas : float
        Truncation half-width in units of ``sigma_v``; the grid spans
        ``round(half_span_sigmas * sigma_v / bin_v)`` bins on each side of 0.
    bin_v : float
        Bin width in V.
    eps_floor : bool, default False
        Verification switch (``noise-gaussian-floor``). True adds machine epsilon to 2 sigma^2 in
        the exponent. Default: the plain Gaussian of 93A-42.

    Returns
    -------
    BinnedPdf
        A delta at 0 V when the span is less than half a bin.

    Notes
    -----
    The truncation is the caller's: the span is stated here in standard deviations, so nothing is implied by
    the bin width.

    See Also
    --------
    ber_to_q

    Examples
    --------
    >>> p = pdf_gaussian(1.0, 2.0, 1.0)
    >>> p.min_bin, round(float(p.y[2]), 4)
    (-2, 0.4026)
    """
    half_bins = int(round_half_away(half_span_sigmas * sigma_v / bin_v))
    if half_bins == 0 or sigma_v == 0:
        return pdf_delta(bin_v)
    r_v = np.arange(1, half_bins + 1) * bin_v
    two_var = 2 * sigma_v**2 + np.finfo(float).eps if eps_floor else 2 * sigma_v**2
    wing = np.exp(-(r_v**2) / two_var)
    y = np.concatenate([wing[::-1], [1.0], wing])
    return BinnedPdf(-half_bins, y / y.sum(), bin_v)


def pdf_uniform(half_width_v, bin_v):
    """Uniform distribution on [-half_width_v, half_width_v], binned exactly.

    Each bin ``[(k - 1/2) bin_v, (k + 1/2) bin_v)`` holds the fraction of the interval it covers, so
    the PDF keeps the variance ``half_width_v^2 / 3`` up to the binning's own ``bin_v^2 / 12`` at most.

    Parameters
    ----------
    half_width_v : float
        Half width in V, at least 0.
    bin_v : float
        Bin width in V.

    Returns
    -------
    BinnedPdf
        Symmetric about 0; a delta at 0 V when the interval lies inside the centre bin.

    See Also
    --------
    linkelf.core.analysis.slicer_noise.quantization_noise_pdf : ADC quantization noise through an FFE.

    Examples
    --------
    >>> p = pdf_uniform(1.0, 1.0)
    >>> p.min_bin, p.y.tolist()
    (-1, [0.25, 0.5, 0.25])
    >>> pdf_uniform(0.2, 1.0).y.tolist()
    [1.0]
    """
    a = abs(float(half_width_v)) / bin_v  # half width in bins
    n = int(np.floor(a + 0.5))
    if n == 0:
        return pdf_delta(bin_v)
    k = np.arange(-n, n + 1)
    y = np.minimum(k + 0.5, a) - np.maximum(k - 0.5, -a)
    return BinnedPdf(-n, y / y.sum(), bin_v)


def pdf_from_masses(values_v, probabilities, bin_v, *, normalize=False, trim=False):
    """Collect point masses on their nearest bins, in any order.

    Parameters
    ----------
    values_v : array_like
        Positions of the masses in V.
    probabilities : array_like
        Mass at each position.
    bin_v : float
        Bin width in V.
    normalize : bool, default False
        Scale the result to sum to 1.
    trim : bool, default False
        Drop empty bins at both ends.

    Returns
    -------
    BinnedPdf

    Examples
    --------
    >>> p = pdf_from_masses([0.9, -1.1, 0.2], [0.25, 0.5, 0.25], 1.0)
    >>> p.min_bin, p.y.tolist()
    (-1, [0.5, 0.25, 0.25])
    """
    probabilities = _vector(probabilities)
    bins = round_half_away(_vector(values_v) / bin_v).astype(np.int64)
    first = int(bins.min())
    y = np.bincount(bins - first, weights=probabilities)
    if normalize:
        y = y / y.sum()
    if trim:
        support = np.flatnonzero(y)
        first, y = first + int(support[0]), y[support[0]: support[-1] + 1]
    return BinnedPdf(first, y, bin_v)


def pam_levels(n_levels):
    """Equally spaced PAM symbol amplitudes in [-1, 1].

    Parameters
    ----------
    n_levels : int
        Number of levels (2 for NRZ, 4 for PAM4).

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> pam_levels(4).round(4).tolist()
    [-1.0, -0.3333, 0.3333, 1.0]
    """
    if n_levels < 2:
        raise ValueError("n_levels must be at least 2")
    return np.linspace(-1.0, 1.0, int(n_levels))


def pam_power(n_levels):
    """Variance sigma_X^2 of equiprobable PAM symbols with peak 1: (L + 1) / (3 (L - 1)).

    Parameters
    ----------
    n_levels : int

    Returns
    -------
    float

    Examples
    --------
    >>> pam_power(2), round(pam_power(4), 6)
    (1.0, 0.555556)
    """
    return (n_levels + 1) / (3 * (n_levels - 1))


#: cursors whose symbol set spans at most this many bins are convolved in as dense kernels, one power
#: per distinct symbol set (:func:`pdf_peak_distortion`); wider ones as shifted copies
DENSE_SPAN_BINS = 32


def _kernel_power(kernel, n):
    """``kernel`` convolved with itself to the ``n``-th power (n >= 1), by squaring.

    Direct convolution of nonnegative terms: every bin keeps a relative rounding error of a few
    ulps per product, whatever the grouping."""
    out = None
    while True:
        if n & 1:
            out = kernel if out is None else np.convolve(out, kernel)
        n >>= 1
        if not n:
            return out
        kernel = np.convolve(kernel, kernel)


class _PeakDistortionBins:
    """:func:`pdf_peak_distortion` computed from its lowest bin up, as far as asked (:meth:`lower`).

    Every cursor's symbol set is rounded to the grid at once. Cursors whose symbols all round to 0 V
    change nothing and are skipped. Narrow cursors (most of a long pulse tail, symbol sets spanning at
    most ``DENSE_SPAN_BINS`` bins) are grouped by symbol set: one dense kernel per set, raised to its
    number of cursors and convolved in, all at construction. Wide cursors are then added one at a time
    as ``n_levels`` shifted copies (stages). The PDF is the same product of kernels in another order
    than one cursor at a time; with nonnegative terms every bin keeps a relative error of a few ulps
    per cursor.

    Bin ``j`` of a stage is the sum, in symbol order, of the bins ``j - shift`` of the stage before,
    divided by ``n_levels``: it depends on no higher bin. So :meth:`lower` carries only the lowest bins
    through the stages, by the same operations in the same order as the whole PDF, and they are the
    same numbers bit for bit. The ADC clip level (:func:`linkelf.core.analysis.clipping.adc_clip_at_probability`)
    needs only those. Each call starts again from the narrow cursors' product and keeps no stage, so
    memory stays that of one PDF.

    Attributes
    ----------
    min_bin, size : int
        Grid of the whole PDF.
    """

    def __init__(self, cursors_v, n_levels, bin_v, *, drop_small_cursors=False, levels=None):
        """``drop_small_cursors`` is a verification switch (``noise-small-cursor-drop``), as on
        :func:`pdf_peak_distortion`: it removes cursors of at most one bin and takes the rest largest first. ``levels``: the
        symbols' levels when they are not the equally spaced ones, as on :func:`pdf_peak_distortion`."""
        if levels is None:
            amplitudes_v = np.abs(_vector(cursors_v))
        else:                                                     # any level set: the sign of a cursor matters
            amplitudes_v = _vector(cursors_v)
            levels = np.asarray(levels, dtype=float).ravel()
            if levels.size != int(n_levels):
                raise ValueError(f"{levels.size} levels for n_levels {n_levels}")
        if drop_small_cursors:
            amplitudes_v = amplitudes_v[np.abs(amplitudes_v) > bin_v]
            amplitudes_v = amplitudes_v[np.argsort(-np.abs(amplitudes_v), kind="stable")]
        amplitudes_v = amplitudes_v[np.abs(amplitudes_v) > 0]
        y, min_bin = np.ones(1), 0
        wide = np.zeros((0, int(n_levels)), dtype=np.int64)
        if amplitudes_v.size:
            if levels is None:
                shifts = round_half_away(amplitudes_v[:, None] * pam_levels(n_levels)[None, :] / bin_v).astype(np.int64)
            else:
                shifts = np.sort(round_half_away(amplitudes_v[:, None] * levels[None, :] / bin_v).astype(np.int64), axis=1)
            shifts = shifts[shifts.any(axis=1)]
            narrow = (shifts[:, -1] - shifts[:, 0]) <= DENSE_SPAN_BINS
            if narrow.any():
                sets, counts = np.unique(shifts[narrow], axis=0, return_counts=True)
                for s, n in zip(sets, counts):
                    y = np.convolve(y, _kernel_power(np.bincount(s - s[0]) / n_levels, int(n)))
                    min_bin += int(s[0]) * int(n)
            wide = shifts[~narrow]
        self._n_levels = n_levels
        self._narrow = y
        self._offsets = [(s - s[0]).tolist() for s in wide]  # each wide cursor's shifts from its lowest
        self._sizes = (y.size + np.r_[0, np.cumsum(wide[:, -1] - wide[:, 0])]).astype(int).tolist()  # per stage
        self.min_bin = min_bin + int(wide[:, 0].sum())
        self.size = self._sizes[-1]

    def lower(self, n_bins):
        """The lowest ``min(n_bins, size)`` bins of the PDF (``pdf_peak_distortion(...).y[:n_bins]``)."""
        n_bins = int(min(n_bins, self.size))
        y = self._narrow[:n_bins]
        for offsets, size in zip(self._offsets, self._sizes[1:]):
            stop = min(n_bins, size)
            out = np.zeros(stop)
            for lo in offsets:
                hi = min(lo + y.size, stop)
                if lo < hi:
                    out[lo: hi] += y[: hi - lo]
            out /= self._n_levels
            y = out
        return y


def pdf_peak_distortion(cursors_v, n_levels, bin_v, *, drop_small_cursors=False, levels=None):
    """PDF of sum_k a_k * cursors_v[k] for independent equiprobable PAM symbols a_k (93A-39).

    Each cursor's symbol set is rounded to the grid and convolved in. The order of the cursors does not matter, nor, with the
    equally spaced levels, their sign.

    Parameters
    ----------
    cursors_v : array_like
        Symbol-spaced samples of a response, in V.
    n_levels : int
        PAM levels.
    bin_v : float
        Bin width in V.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``). True removes cursors of at most one
        bin and convolves the rest largest first. Default: keep every cursor (the normative 93A-39 and 93A-40
        convolve every component; 93A.1.7.1 NOTE 2 recommends ignoring components below 0.1 % of A_s).
    levels : array_like, optional
        The symbols' levels a_k takes, equally likely, when they are not the equally spaced ones (a level table); a
        cursor's sign then matters. Default: :func:`pam_levels`, the PDF of 93A-39.

    Returns
    -------
    BinnedPdf

    Notes
    -----
    Every cursor is kept. Cursors below half a bin round to no shift; those between half a bin and one bin
    widen the PDF by up to one bin per cursor, which matters only for PDFs a few bins wide.

    Computation: cursors whose symbols all round to 0 V are skipped (they change nothing); cursors
    whose symbol set spans at most ``DENSE_SPAN_BINS`` bins are grouped by symbol set, and each group
    is convolved in as one kernel raised to the group's size (direct convolution, by squaring); wider
    cursors are added as shifted copies, one cursor at a time. All terms are nonnegative, so every
    bin agrees with the one-cursor-at-a-time loop to a relative 1e-11 or better, bins near
    underflow excepted, on the same grid.

    See Also
    --------
    pdf_convolve, pam_levels

    Examples
    --------
    >>> p = pdf_peak_distortion([1.0], 2, 0.5)
    >>> p.min_bin, p.y.tolist()
    (-2, [0.5, 0.0, 0.0, 0.0, 0.5])
    >>> q = pdf_peak_distortion([-1.0], 2, 0.5, levels=[-1.0, 0.5])         # the levels -1 and 0.5, mirrored by the cursor
    >>> q.min_bin, q.y.tolist()
    (-1, [0.5, 0.0, 0.0, 0.5])
    """
    bins = _PeakDistortionBins(cursors_v, n_levels, bin_v, drop_small_cursors=drop_small_cursors, levels=levels)
    return BinnedPdf(bins.min_bin, bins.lower(bins.size), bin_v)


def pdf_stretch(pdf, factor, *, overwrite_end_bins=False):
    """Stretch the voltage axis by ``factor`` (the PDF of factor * X).

    The new PDF is read at x / factor with linear interpolation, 0 outside the support, and
    renormalized (a probability per bin, so no 1/factor density term).

    Parameters
    ----------
    pdf : BinnedPdf
        On the grid (integer ``min_bin``).
    factor : float
        Positive scale factor.
    overwrite_end_bins : bool, default False
        Verification switch (``noise-pdf-stretch-ends``). True sets the upper grid end from the
        lower one (a grid symmetric about 0) and overwrites each end bin with its neighbour before renormalizing.
        Default: rescale without overwriting (93A.1.7.1 NOTE 1 leaves the step open).

    Returns
    -------
    BinnedPdf
        Same bin width; the grid covers the stretched support.

    Notes
    -----
    Overwriting the end bins with a tiny factor turns a 3-bin grid into a uniform PDF, so a very small Rx FFE
    tap would widen a stretched quantization PDF. The default therefore only rescales, and by default
    :func:`linkelf.core.analysis.slicer_noise.quantization_noise_pdf` does not stretch at all.

    Examples
    --------
    >>> pdf_stretch(BinnedPdf(-1, np.array([0.25, 0.5, 0.25]), 1.0), 2.0).y.round(4).tolist()
    [0.1429, 0.2143, 0.2857, 0.2143, 0.1429]
    """
    first = int(np.floor(pdf.min_bin * factor))
    last = -first if overwrite_end_bins else int(np.ceil((pdf.min_bin + pdf.y.size - 1) * factor))
    source_bin = np.arange(first, last + 1) / factor - pdf.min_bin
    y = np.interp(source_bin, np.arange(pdf.y.size), pdf.y, left=0.0, right=0.0)
    if overwrite_end_bins:
        y[0], y[-1] = y[1], y[-2]
    return BinnedPdf(first, y / y.sum(), pdf.bin_v)


def pdf_sum(a, b):
    """Pointwise sum of two sub-PDFs on a common grid; the caller renormalizes.

    Parameters
    ----------
    a, b : BinnedPdf
        Same ``bin_v``, integer ``min_bin``.

    Returns
    -------
    BinnedPdf
        Covers both supports.

    Examples
    --------
    >>> p = pdf_sum(BinnedPdf(0, np.array([0.5]), 1.0), BinnedPdf(2, np.array([0.5]), 1.0))
    >>> p.min_bin, p.y.tolist()
    (0, [0.5, 0.0, 0.5])
    """
    if a.bin_v != b.bin_v:
        raise ValueError("bin size must be equal")
    first = min(a.min_bin, b.min_bin)
    y = np.zeros(max(a.min_bin + a.y.size, b.min_bin + b.y.size) - first)
    for p in (a, b):
        y[p.min_bin - first: p.min_bin - first + p.y.size] += p.y
    return BinnedPdf(first, y, a.bin_v)


def pdf_std_v(x_v, y):
    """Standard deviation of a PDF about its mean.

    Parameters
    ----------
    x_v, y : array_like
        Bin voltages and probabilities.

    Returns
    -------
    float

    Examples
    --------
    >>> float(pdf_std_v([-1.0, 1.0], [0.5, 0.5]))
    1.0

    Notes
    -----
    Both sums are numpy's pairwise sums of the elementwise products, whose order is fixed by the array's length alone, so the
    result is the same to the bit wherever the arrays lie in memory. A BLAS dot product may take a different
    vector path by the arrays' alignment and so differ in the last bit from one run to the next.
    """
    x = np.ascontiguousarray(x_v, dtype=float)
    p = np.ascontiguousarray(y, dtype=float)
    mean_v = np.add.reduce(x * p)
    return np.sqrt(np.add.reduce((x - mean_v) ** 2 * p))


def pdf_rms_v(x_v, y, *, sequential_sum=False):
    """RMS of a PDF about 0 V.

    Parameters
    ----------
    x_v, y : array_like
        Bin voltages and probabilities.
    sequential_sum : bool, default False
        Verification switch (``noise-rms-pairwise``). True sums left to right (a running sum)
        instead of NumPy's pairwise sum.

    Returns
    -------
    float

    Notes
    -----
    The two summation orders can differ in the last bit, which could break an exact tie between sampling
    phases.

    Examples
    --------
    >>> float(pdf_rms_v([1.0, 3.0], [0.5, 0.5]))
    2.23606797749979
    """
    if sequential_sum:
        return np.sqrt(np.cumsum(np.ravel(np.square(x_v) * np.asarray(y)))[-1])
    return np.sqrt(np.sum(np.square(x_v) * np.asarray(y)))


# ------------------------------------------------------------------ CDF and contour

class CdfCurves(NamedTuple):
    bottom: np.ndarray  # P(X <= x)
    top: np.ndarray  # P(X >= x)
    contour: np.ndarray  # the smaller tail at each x


def pdf_tails(y):
    """Both one-sided tails of a PDF, and their elementwise minimum.

    Parameters
    ----------
    y : array_like
        Probabilities per bin.

    Returns
    -------
    CdfCurves
        ``bottom`` = P(X <= x_k), ``top`` = P(X >= x_k), ``contour`` = min of the two.

    Examples
    --------
    >>> pdf_tails([0.25, 0.5, 0.25]).contour.tolist()
    [0.25, 0.75, 0.25]
    """
    y = _vector(y)
    bottom = np.cumsum(y)
    top = np.cumsum(y[::-1])[::-1]
    return CdfCurves(bottom, top, np.fmin(bottom, top))


def cdf_inverse_v(x_v, cdf, probability):
    """First bin voltage whose CDF reaches ``probability``; the last one if none does.

    Parameters
    ----------
    x_v, cdf : array_like
    probability : float

    Returns
    -------
    float

    Examples
    --------
    >>> float(cdf_inverse_v([-1.0, 0.0, 1.0], [0.1, 0.6, 1.0], 0.5))
    0.0
    """
    x_v, cdf = _vector(x_v), np.real(_vector(cdf))
    reached = cdf >= np.real(probability)
    return x_v[int(np.argmax(reached))] if reached.any() else x_v[-1]


def ber_to_q(ber):
    """Gaussian Q factor of a one-sided tail probability (93A-42).

    Examples
    --------
    >>> round(float(ber_to_q(1e-12)), 4)
    7.0345
    """
    return np.sqrt(2) * erfcinv(2 * ber)


def peak_at_probability_v(x_v, y, probability):
    """|x| at the first bin where the cumulative probability reaches ``probability``.

    Parameters
    ----------
    x_v, y : array_like
    probability : float

    Returns
    -------
    numpy.ndarray
        One value, or empty if the probability is never reached.

    Examples
    --------
    >>> peak_at_probability_v([-2.0, -1.0, 0.0], [0.1, 0.2, 0.7], 0.25).tolist()
    [1.0]
    """
    return np.abs(_vector(x_v)[np.cumsum(_vector(y)) >= probability][:1])
