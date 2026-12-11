"""The specific circuits' responses: the CTLE, the receiver's noise filter and the 802.3 Tx filter.

Each is built on the rational filters of :mod:`linkelf.core.operators.filters`. Defaults follow the IEEE 802.3 text
(the transmitter filter H_t of Eq. (93A-46)).
"""

from __future__ import annotations

from functools import reduce

import numpy as np

from linkelf.core.operators.filters import Zpk
from linkelf.core.operators import filters as _filters
from linkelf.core.operators.numeric import db_to_ratio

__all__ = ["GAUSSIAN_EDGE_CONSTANT", "ctle_zpk", "gaussian_response", "bessel_edge_scale", "rx_ctf", "rx_lowpass"]


GAUSSIAN_EDGE_CONSTANT = 1.6832


def ctle_zpk(f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db):
    """Continuous-time linear equalizer of IEEE 802.3 eq. 93A-22.

    H(s) = (g + s/w_z) / ((1 + s/w_p1)(1 + s/w_p2)), with g = 10^(dc_gain_db/20) and w = 2 pi f.

    Parameters
    ----------
    f_zero_hz : float
        Zero frequency f_z in Hz. The actual zero sits at g * f_zero_hz.
    f_pole1_hz, f_pole2_hz : float
        Pole frequencies in Hz; ``numpy.inf`` removes that pole.
    dc_gain_db : float
        DC gain in dB (negative for peaking).

    Returns
    -------
    Zpk
        The CTLE as zeros, poles and gain.

    See Also
    --------
    linkelf.core.operators.filters.zpk_response, linkelf.core.operators.filters.zpk_to_sos

    Examples
    --------
    >>> z = ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0)
    >>> len(z.poles_rad_s), len(ctle_zpk(10.625e9, 26.5625e9, np.inf, -6.0).poles_rad_s)
    (2, 1)
    """
    g = 10.0 ** (dc_gain_db / 20)
    wp = 2 * np.pi * np.array([f for f in (f_pole1_hz, f_pole2_hz) if np.isfinite(f)], dtype=float)
    wz = 2 * np.pi * f_zero_hz
    return Zpk(np.array([-g * wz]), -wp, float(np.prod(wp) / wz))


# ------------------------------------------------------------------ non-rational filters

def gaussian_response(f_ghz, t_r_ns, passes=2.0, delays_ns=(), edge_constant=GAUSSIAN_EDGE_CONSTANT):
    """Gaussian transmitter filter H_t of IEEE 802.3 Eq. (93A-46), with optional pure delays.

    H(f) = exp(-passes (pi f T_r / 1.6832)^2) prod_k exp(-j 2 pi f d_k). With the default
    ``passes=2`` this is Eq. (93A-46): a Gaussian whose step response rises from 20 % to 80 % in T_r
    (impulse sigma = T_r / 1.6832), the transmitter's transition-time filter of 93A.1.4 and 93A.2
    and the TDR edge of 93A.5.1 (Eq. (93A-58), which adds a delay).

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.
    t_r_ns : float
        20-80 % transition time T_r in ns.
    passes : float, default 2
        Exponent factor: 2 is Eq. (93A-46).
        ``passes=1`` is a verification switch (``chan-ht-one-pass``): the form without the
        factor 2, a 20-80 % edge of T_r / sqrt(2).
    delays_ns : sequence of float
        Pure delays in ns, each applied as a separate factor.
    edge_constant : float, default 1.6832
        Ratio of the Gaussian edge's 20-80 % time to its sigma (2 Phi^-1(0.8)).

    Returns
    -------
    numpy.ndarray
        Complex response, same shape as ``f_ghz``.

    Notes
    -----
    The statistical engine applies the Eq. (93A-46) form in every path.

    The arithmetic is in GHz and ns. TDR outputs react to the phase round-off, so the units matter at that
    level.

    Examples
    --------
    >>> round(float(gaussian_response(1 / (np.pi * 0.01), 0.01 * 1.6832)), 6)   # exp(-2)
    0.135335
    >>> round(float(gaussian_response(1 / (np.pi * 0.01), 0.01 * 1.6832, passes=1)), 6)
    0.367879
    """
    f_ghz = np.asarray(f_ghz, dtype=float)
    h = np.exp(-passes * (np.pi * f_ghz * t_r_ns / edge_constant) ** 2)
    return reduce(lambda acc, d: acc * np.exp(-2j * np.pi * f_ghz * d), np.ravel(delays_ns), h)


def bessel_edge_scale(t_r_ns):
    """Scale factor k of the 4th-order Bessel transmitter edge model.

    Parameters
    ----------
    t_r_ns : float
        Rise time in ns.

    Returns
    -------
    float or complex
        k; the filter's ``f_scale`` in GHz is 1 / (k * t_r_ns).
    """
    return 1.9466 + 7.12 * np.emath.sqrt(1 - 6.51e-3 / t_r_ns)


def rx_ctf(f_hz, g_dc_db, g_lf_db, f_z_hz, f_p1_hz, f_p2_hz, f_lf_hz):
    """Receiver continuous-time filter: CTLE times a low-frequency shelf (93A-22, 120D).

    H(f) = (g_dc + jf/f_z) / ((1 + jf/f_p1)(1 + jf/f_p2)) * (g_lf + jf/f_lf) / (1 + jf/f_lf), with
    g = 10^(gain_db/20).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    g_dc_db : float
        CTLE DC gain in dB.
    g_lf_db : float
        Shelf gain in dB; 0 with ``f_lf_hz = numpy.inf`` gives no shelf.
    f_z_hz, f_p1_hz, f_p2_hz : float
        CTLE zero and poles in Hz, of the selected CTLE setting.
    f_lf_hz : float
        Shelf zero and pole frequency in Hz.

    Returns
    -------
    numpy.ndarray
        Complex response, same shape as ``f_hz``.

    Examples
    --------
    >>> round(float(abs(rx_ctf(0.0, -6.0, 0.0, 1e9, 2e9, 4e9, np.inf))), 4)
    0.5012
    """
    s = 1j * np.asarray(f_hz, dtype=float)
    ctle = (db_to_ratio(g_dc_db) + s / f_z_hz) / ((1 + s / f_p1_hz) * (1 + s / f_p2_hz))
    shelf = (db_to_ratio(g_lf_db) + s / f_lf_hz) / (1 + s / f_lf_hz)
    return ctle * shelf


def rx_lowpass(f_hz, f_cut_hz, order=4):
    """Receiver noise filter H_r of IEEE 802.3 Eq. (93A-20): a 4th-order Butterworth low-pass.

    The 4th order is evaluated with the coefficients Eq. (93A-20) prints, 1 / (1 + 2.613126 s
    + 3.414214 s^2 + 2.613126 s^3 + s^4), s = j f / f_cut; other orders use the exact Butterworth
    polynomial (:func:`linkelf.core.operators.filters.butterworth_zpk`).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    f_cut_hz : float
        3 dB frequency in Hz (sheet parameter ``f_r`` times ``f_b``).
    order : int, default 4

    Returns
    -------
    numpy.ndarray
        Complex response.

    See Also
    --------
    linkelf.core.operators.filters.butterworth_zpk

    Examples
    --------
    >>> round(float(20 * np.log10(abs(rx_lowpass(40e9, 40e9)))), 4)
    -3.0103
    """
    if order == 4:
        return 1.0 / np.polyval(_filters.BUTTERWORTH4_REFERENCE, 1j * np.asarray(f_hz, dtype=float) / f_cut_hz)
    return _filters.zpk_response(f_hz, _filters.butterworth_zpk(f_cut_hz, order))
