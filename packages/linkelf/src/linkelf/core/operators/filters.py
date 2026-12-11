"""Filters: rational filters (one Zpk definition, two views) and non-rational responses.

A rational filter is defined once as a :class:`Zpk` in rad/s and has two views:
:func:`zpk_response` (analog H(f), used for noise and frequency-domain work) and
:func:`zpk_to_sos` / :func:`zpk_to_ba` (bilinear transform, used for time-domain pulses), with
stateful one-chunk filtering in :func:`sos_chunk` and :func:`ba_chunk`.

Defaults follow the IEEE 802.3 text (the 4th-order receiver filter with the coefficients printed in
Eq. (93A-20), the transmitter filter H_t of Eq. (93A-46)).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import signal

__all__ = ["Zpk", "BaCoeffs", "FilterChunk", "BUTTERWORTH4_REFERENCE", "zpk_response", "zpk_to_sos", "zpk_to_ba",
           "sos_chunk", "ba_chunk", "allpole_zpk", "butterworth_zpk", "bessel_poly_ascending", "bessel_thomson_zpk",
           "bessel_thomson_3db_scale", "bessel_thomson_3db_zpk", "tukey_response"]


#: denominator of the 4th-order receiver noise filter as printed in IEEE 802.3 Eq. (93A-20), highest power
#: first: the Butterworth polynomial with its coefficients rounded to six decimals
BUTTERWORTH4_REFERENCE = (1.0, 2.613126, 3.414214, 2.613126, 1.0)


class Zpk(NamedTuple):
    zeros_rad_s: np.ndarray
    poles_rad_s: np.ndarray
    gain: float


class BaCoeffs(NamedTuple):
    b: np.ndarray
    a: np.ndarray


class FilterChunk(NamedTuple):
    y: np.ndarray
    state: np.ndarray


# ------------------------------------------------------------------ rational filters

def zpk_response(f_hz, zpk):
    """Analog frequency response of a rational filter.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz, any shape.
    zpk : Zpk
        Zeros and poles in rad/s and the gain.

    Returns
    -------
    numpy.ndarray
        Complex H(j 2 pi f), same shape as ``f_hz``.

    See Also
    --------
    zpk_to_sos, linkelf.core.signal.analog.filters.ctle_zpk, butterworth_zpk

    Examples
    --------
    >>> from linkelf.core.signal.analog.filters import ctle_zpk
    >>> h = zpk_response([0.0, 26.5625e9], ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0))
    >>> round(float(20 * np.log10(abs(h[0]))), 3)
    -6.0
    """
    f_hz = np.asarray(f_hz, dtype=float)
    return signal.freqs_zpk(*zpk, worN=2 * np.pi * f_hz.ravel())[1].reshape(f_hz.shape)


def zpk_to_sos(zpk, fs_hz):
    """Discrete-time second-order sections of a rational filter (bilinear transform, no prewarping).

    Parameters
    ----------
    zpk : Zpk
        Analog filter.
    fs_hz : float
        Sample rate in Hz.

    Returns
    -------
    numpy.ndarray
        Second-order sections, shape (n_sections, 6), for :func:`sos_chunk`.

    See Also
    --------
    zpk_to_ba, sos_chunk
    """
    return signal.zpk2sos(*signal.bilinear_zpk(*zpk, fs_hz))


def zpk_to_ba(zpk, fs_hz):
    """Discrete-time numerator and denominator of a rational filter (bilinear transform, no prewarping).

    Parameters
    ----------
    zpk : Zpk
        Analog filter.
    fs_hz : float
        Sample rate in Hz.

    Returns
    -------
    BaCoeffs
        ``b`` and ``a`` coefficient arrays, for :func:`ba_chunk`.
    """
    return BaCoeffs(*map(np.real, signal.zpk2tf(*signal.bilinear_zpk(*zpk, fs_hz))))


def sos_chunk(sos, x, state=None):
    """Filter one chunk of samples through second-order sections, carrying state between chunks.

    Parameters
    ----------
    sos : numpy.ndarray
        Sections from :func:`zpk_to_sos`.
    x : array_like
        Input samples of this chunk.
    state : numpy.ndarray, optional
        State returned for the previous chunk; ``None`` starts from rest.

    Returns
    -------
    FilterChunk
        ``y`` (output samples) and ``state`` (pass it with the next chunk). Splitting a signal into
        chunks gives the same output as one call.
    """
    return FilterChunk(*signal.sosfilt(sos, x, zi=np.zeros((len(sos), 2)) if state is None else state))


def ba_chunk(coeffs, x, state=None):
    """Filter one chunk of samples through b/a coefficients, carrying state between chunks.

    Parameters
    ----------
    coeffs : BaCoeffs
        From :func:`zpk_to_ba`.
    x : array_like
        Input samples of this chunk.
    state : numpy.ndarray, optional
        State returned for the previous chunk; ``None`` starts from rest.

    Returns
    -------
    FilterChunk
        ``y`` and ``state``.
    """
    b, a = coeffs
    return FilterChunk(*signal.lfilter(b, a, x, zi=np.zeros(max(len(b), len(a)) - 1) if state is None else state))


def allpole_zpk(denominator_desc, f_norm_hz):
    """All-pole low-pass D(0) / D(s/w) with unity DC gain.

    Parameters
    ----------
    denominator_desc : array_like
        Coefficients of D, highest power first.
    f_norm_hz : float
        Normalization frequency in Hz (w = 2 pi f_norm_hz).

    Returns
    -------
    Zpk
    """
    d = np.asarray(denominator_desc, dtype=float)
    w = 2 * np.pi * f_norm_hz
    return Zpk(np.zeros(0), w * np.roots(d), float(d[-1] / d[0] * w ** (len(d) - 1)))


def butterworth_zpk(f_3db_hz, order=4):
    """Butterworth low-pass; the 4th order with the coefficients of IEEE 802.3 Eq. (93A-20).

    The 4th-order filter is the all-pole response 1 / (1 + 2.613126 s + 3.414214 s^2 + 2.613126 s^3
    + s^4), s = j f / f_3db, as Eq. (93A-20) prints it for the receiver noise filter H_r (93A.1.4.1);
    other orders use the exact Butterworth polynomial.

    Parameters
    ----------
    f_3db_hz : float
        3 dB frequency in Hz (f_r f_b for H_r).
    order : int, default 4
        Filter order.

    Returns
    -------
    Zpk

    Examples
    --------
    >>> h = zpk_response(26.5625e9, butterworth_zpk(26.5625e9))
    >>> round(float(20 * np.log10(abs(h))), 4)
    -3.0103
    """
    if order == 4:
        return allpole_zpk(list(BUTTERWORTH4_REFERENCE), f_3db_hz)
    return allpole_zpk(np.real(np.poly(signal.buttap(order)[1])), f_3db_hz)


def bessel_poly_ascending(order):
    """Coefficients of the reverse Bessel polynomial theta_n, constant term first.

    Built from the recurrence theta_n(x) = (2n - 1) theta_(n-1)(x) + x^2 theta_(n-2)(x).

    Parameters
    ----------
    order : int
        Polynomial order n.

    Returns
    -------
    numpy.ndarray
        n + 1 coefficients, constant term first.

    Examples
    --------
    >>> bessel_poly_ascending(4).tolist()
    [105.0, 105.0, 45.0, 10.0, 1.0]
    """
    older, newer = np.array([1.0]), np.array([1.0, 1.0])
    if int(order) == 0:
        return older
    for n in range(2, int(order) + 1):
        older, newer = newer, np.r_[(2 * n - 1) * newer, 0.0] + np.r_[0.0, 0.0, older]
    return newer


def bessel_thomson_zpk(f_scale_hz, order=4):
    """Bessel-Thomson low-pass theta_n(0) / theta_n(s/w).

    Parameters
    ----------
    f_scale_hz : float
        Scale frequency in Hz (w = 2 pi f_scale_hz); this is the unit-delay scale, not the 3 dB point.
    order : int, default 4
        Filter order.

    Returns
    -------
    Zpk
    """
    return allpole_zpk(bessel_poly_ascending(order)[::-1], f_scale_hz)


def bessel_thomson_3db_scale(order=4) -> float:
    """The -3 dB frequency of the Bessel-Thomson prototype theta_n(0) / theta_n(s) of unit scale, in units of its scale.

    Parameters
    ----------
    order : int, default 4
        Filter order, 1 or more.

    Returns
    -------
    float
        x such that |H(j x)|^2 = 1/2 for the prototype, so that :func:`bessel_thomson_zpk` at the scale f_3dB / x has its
        -3 dB point at f_3dB: 1 for the first order, about 1.3617 for the second and 2.1139 for the fourth.

    Raises
    ------
    ValueError
        An order below 1.

    Examples
    --------
    >>> round(bessel_thomson_3db_scale(4), 10)
    2.1139176749
    >>> bessel_thomson_3db_scale(1)
    1.0
    """
    from scipy.optimize import brentq

    n = int(order)
    if n < 1:
        raise ValueError(f"a Bessel-Thomson filter's order is 1 or more, not {order!r}")
    if n == 1:
        return 1.0
    theta = np.polynomial.Polynomial(bessel_poly_ascending(n))
    gain2 = lambda x: abs(theta(0.0) / theta(1j * x)) ** 2 - 0.5        # noqa: E731 - falls through 0 once
    return float(brentq(gain2, 1e-3, 10.0 * n, xtol=1e-15, rtol=4 * np.finfo(float).eps))


def bessel_thomson_3db_zpk(f_3db_hz, order=4) -> Zpk:
    """A Bessel-Thomson low-pass set by its -3 dB frequency: :func:`bessel_thomson_zpk` at the scale
    f_3dB / :func:`bessel_thomson_3db_scale`.

    Parameters
    ----------
    f_3db_hz : float
        The -3 dB frequency in Hz.
    order : int, default 4

    Returns
    -------
    Zpk

    Examples
    --------
    >>> h = zpk_response(45e9, bessel_thomson_3db_zpk(45e9, 4))
    >>> round(float(20 * np.log10(abs(h))), 4)
    -3.0103
    """
    return bessel_thomson_zpk(float(f_3db_hz) / bessel_thomson_3db_scale(order), order)


def tukey_response(f_hz, f_start_hz, f_stop_hz):
    """Raised-cosine (Tukey) taper in frequency.

    1 up to ``f_start_hz``, 0 from ``f_stop_hz``, and 0.5 (1 + cos(pi x)) between, with
    x = (f - f_start) / (f_stop - f_start).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    f_start_hz, f_stop_hz : float
        Start and end of the taper in Hz.

    Returns
    -------
    numpy.ndarray
        Real taper, same shape as ``f_hz``.

    Examples
    --------
    >>> tukey_response([0.0, 1.5, 3.0], 1.0, 2.0).tolist()
    [1.0, 0.5, 0.0]
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        x = (np.asarray(f_hz, dtype=float) - f_start_hz) / (f_stop_hz - f_start_hz)
    return 0.5 * (1 + np.cos(np.pi * np.clip(x, 0.0, 1.0)))
