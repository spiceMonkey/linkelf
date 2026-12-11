"""BER contours, eye width and the worst-phase PDF.

Equation numbers refer to IEEE 802.3 annexes 93A and 178A.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.numeric import _vector
from linkelf.core.operators.distributions import BinnedPdf, pdf_peak_distortion, pdf_rms_v
from linkelf.core.operators.transforms import phase_samples

__all__ = ["BerContour", "EyeWidth", "ber_contour", "cdf_at_margin", "amplitude_at_probability_v", "eye_center_sample", "crossing_position",
           "eye_width", "WorstPhase", "worst_phase_pdf"]


class BerContour(NamedTuple):
    bottom_v: float
    top_v: float


def ber_contour(x_v, contour, ber):
    """Voltages bounding the region where the contour exceeds ``ber``; nan if it never does.

    Parameters
    ----------
    x_v, contour : array_like
        Bin voltages and the contour of :func:`~linkelf.core.operators.distributions.pdf_tails`.
    ber : float
        Target probability.

    Returns
    -------
    BerContour

    Examples
    --------
    >>> tuple(map(float, ber_contour([-1.0, 0.0, 1.0], [0.1, 0.5, 0.1], 0.2)))
    (0.0, 0.0)
    """
    above = np.flatnonzero(_vector(contour) > ber)
    if above.size == 0:
        return BerContour(np.nan, np.nan)
    x_v = _vector(x_v)
    return BerContour(x_v[above[0]], x_v[above[-1]])


def cdf_at_margin(x_v, cdf, margin_v, *, next_bin=False):
    """Error probability at signal margin ``margin_v``: the CDF interpolated linearly at x = -margin_v.

    Parameters
    ----------
    x_v, cdf : array_like
        Bin voltages (increasing) and the cumulative probability at each bin.
    margin_v : float
        Signal margin in V.
    next_bin : bool, default False
        Verification switch (``noise-der-dfe-bin-edge``, ``noise-colon-grid``). True takes the CDF
        at the first bin at or above -margin_v instead of interpolating (93A-37 and 93A.1.7.1 NOTE 1 leave the
        lookup open).

    Returns
    -------
    float
        The CDF at -margin_v; ``cdf[0]`` below the grid, nan beyond its end.

    Notes
    -----
    Interpolating gives the CDF at the bin whenever -margin_v falls on a bin, and it has no sensitivity there. A
    next-bin lookup does: with a bin width of A_s / 1000, -A_s falls exactly on a bin, and 1 to 4 ulp of A_s
    flip the bin, a 2 to 2.5 % change of DER_DFE.

    See Also
    --------
    linkelf.core.operators.distributions.cdf_inverse_v

    Examples
    --------
    >>> float(cdf_at_margin([-2.0, -1.0, 0.0], [0.1, 0.3, 1.0], 1.5))
    0.2
    """
    x_v, cdf = _vector(x_v), _vector(cdf)
    if next_bin:
        at = int(np.argmax(x_v >= -margin_v))
        return cdf[at] if x_v[at] >= -margin_v else np.nan
    at_v = -float(margin_v)
    return np.nan if at_v > x_v[-1] else float(np.interp(at_v, x_v, cdf))


def amplitude_at_probability_v(x_v, cdf, probability, *, bin_centre=False, reached="above"):
    """The amplitude y0 below which the probability is ``probability``: P(y0) = ``probability``, the inverse of
    :func:`cdf_at_margin` (the noise and interference amplitude A_ni = |y0| at DER_0 of IEEE Std 802.3-2022 93A.1.7, Equation
    (93A-37), and of P802.3dj D3.3 178A.1.9.2, Equation (178A-40), a draft).

    The cumulative distribution is read as :func:`cdf_at_margin` reads it, linear between the bins' centres, and y0 is where that
    line crosses ``probability``: between the last bin at or below it and the first past it.
    Read back with :func:`cdf_at_margin`, -y0 gives ``probability``.

    Parameters
    ----------
    x_v, cdf : array_like
        Bin voltages (increasing) and the cumulative probability at each bin.
    probability : float
    bin_centre : bool, default False
        Verification switch (``noise-ani-bin-centre``). True gives the centre of the first bin past
        ``probability`` (``reached``), on the grid.
    reached : {"above", "at_or_above"}, default "above"
        With ``bin_centre``: whether the first bin past is the first whose cumulative probability is above ``probability``, or
        at or above it.

    Returns
    -------
    float
        y0 (a voltage, negative for a probability below one half); nan if the cumulative probability never passes
        ``probability``. At or before the first bin, the first bin's voltage.

    Examples
    --------
    >>> amplitude_at_probability_v([-2.0, -1.0, 0.0], [0.1, 0.3, 1.0], 0.2)
    -1.5
    >>> amplitude_at_probability_v([-2.0, -1.0, 0.0], [0.1, 0.3, 1.0], 0.2, bin_centre=True)
    -1.0
    >>> float(cdf_at_margin([-2.0, -1.0, 0.0], [0.1, 0.3, 1.0], 1.5))
    0.2
    """
    if reached not in ("above", "at_or_above"):
        raise ValueError(f'reached must be "above" or "at_or_above", not {reached!r}')
    x_v, cdf = _vector(x_v), np.real(_vector(cdf))
    p = float(np.real(probability))
    past = cdf >= p if (bin_centre and reached == "at_or_above") else cdf > p
    if not past.any():
        return np.nan
    i = int(np.argmax(past))
    if bin_centre or i == 0:
        return float(x_v[i])
    return float(x_v[i - 1] + (p - cdf[i - 1]) / (cdf[i] - cdf[i - 1]) * (x_v[i] - x_v[i - 1]))


# ------------------------------------------------------------------ eye

class EyeWidth(NamedTuple):
    left_samples: float
    right_samples: float


def eye_center_sample(samples_per_ui):
    """0-based sample of the UI nearest mid-UI, the earlier one on a tie.

    Examples
    --------
    >>> eye_center_sample(32), eye_center_sample(31)
    (16, 15)
    """
    return int(samples_per_ui) // 2


def crossing_position(y_before, y_after, position_before, level):
    """Position of ``level`` on the segment from ``y_before`` to ``y_after``, one sample apart.

    Examples
    --------
    >>> float(crossing_position(0.0, 2.0, 3.0, 0.5))
    3.25
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        return position_before + (np.float64(level) - y_before) / (y_after - y_before)


def _width_along(contour_v, level_v, *, falling, open_samples):
    contour_v = np.asarray(contour_v)
    past = contour_v < level_v if falling else contour_v > level_v
    if not past.any():
        return open_samples
    d = int(np.argmax(past))
    return 0.0 if d == 0 else crossing_position(contour_v[d - 1], contour_v[d], float(d - 1), level_v)


def eye_width(top_v, bottom_v, center_sample, samples_per_ui, level_v):
    """Left and right eye opening, in samples from ``center_sample``.

    Each side is the narrower of the top and bottom contours, with the crossing of ``level_v``
    interpolated linearly. A side that never crosses counts up to the end of the UI window.

    Parameters
    ----------
    top_v, bottom_v : array_like
        Upper and lower eye contours over one UI, in V.
    center_sample : int
        0-based sample the widths are measured from.
    samples_per_ui : int
    level_v : float
        Decision level in V.

    Returns
    -------
    EyeWidth

    Examples
    --------
    >>> top = np.array([0.0, 1.0, 2.0, 1.0, 0.0])
    >>> [float(w) for w in eye_width(top, -top, 2, 5, 0.5)]
    [1.5, 1.5]
    """
    top_v, bottom_v = np.asarray(top_v), np.asarray(bottom_v)
    open_left = float(center_sample + 1)
    open_right = float(samples_per_ui - center_sample - 1)
    left, right = (lambda c: c[center_sample::-1]), (lambda c: c[center_sample:])
    return EyeWidth(
        np.fmin(_width_along(left(top_v), level_v, falling=True, open_samples=open_left),
                _width_along(left(bottom_v), level_v, falling=False, open_samples=open_left)),
        np.fmin(_width_along(right(top_v), level_v, falling=True, open_samples=open_right),
                _width_along(right(bottom_v), level_v, falling=False, open_samples=open_right)))


class WorstPhase(NamedTuple):
    pdf: BinnedPdf
    phase: int
    rms_v: float


def worst_phase_pdf(response_v, phases, samples_per_ui, n_levels, bin_v, *, skip_edge_uis=False,
                    drop_small_cursors=False, sequential_sum=False, levels=None):
    """Peak-distortion PDF of the sampling phase with the largest RMS, the first on a tie (93A.1.7).

    Parameters
    ----------
    response_v : array_like
        Residual response (e.g. :func:`~linkelf.core.signal.dsp.taps.dfe_residual` or a crosstalk pulse).
    phases : iterable of int
        0-based phases to try.
    samples_per_ui, n_levels : int
    bin_v : float
    skip_edge_uis, drop_small_cursors, sequential_sum : bool, default False
        Verification switches (``noise-phase-window``, ``noise-small-cursor-drop``,
        ``noise-rms-pairwise``), passed to :func:`~linkelf.core.operators.transforms.phase_samples`, :func:`linkelf.core.operators.distributions.pdf_peak_distortion` and
        :func:`linkelf.core.operators.distributions.pdf_rms_v`. True skips the edge UIs, removes cursors of at most one bin and sums
        left to right, in that order.
    levels : array_like, optional
        The symbols' levels when they are not equally spaced (a level table), passed to
        :func:`~linkelf.core.operators.distributions.pdf_peak_distortion`.

    Returns
    -------
    WorstPhase

    Examples
    --------
    >>> w = worst_phase_pdf([0.0, 1.0, 0.0, 0.5], range(2), 2, 2, 0.25)
    >>> w.phase, round(float(w.rms_v), 4)
    (1, 1.118)
    """
    def at(phase):
        pdf = pdf_peak_distortion(phase_samples(response_v, phase, samples_per_ui, skip_edge_uis=skip_edge_uis),
                                  n_levels, bin_v, drop_small_cursors=drop_small_cursors, levels=levels)
        return WorstPhase(pdf, int(phase), pdf_rms_v(pdf.x_v, pdf.y, sequential_sum=sequential_sum))
    return max((at(p) for p in phases), key=lambda r: r.rms_v)
