"""Optical units, levels and the complex-envelope convention shared by the optical functions.

**The optical signal** is the complex envelope E(t) of one polarization of the optical field, in
sqrt(W), so that the power averaged over an optical cycle is P(t) = |E(t)|^2 in W. Its carrier
frequency nu_0 (or wavelength lambda_0 = c / nu_0) travels beside the samples. Arrays are batch-first:
leading axes broadcast, the last axis is time.

**Sign convention** (every optical module follows it):

- the real field is proportional to Re{E(t) exp(+j 2 pi nu_0 t)}: the engineering convention, the
  same as :mod:`numpy.fft` (forward transform with exp(-j 2 pi f t));
- a baseband offset frequency f stands for the optical frequency nu_0 + f, so f > 0 is above the
  carrier (a shorter wavelength); :func:`field_frequencies_hz` gives the two-sided grid of a record;
- a wave that travels a length L picks up exp(-j beta(nu) L), so a fiber's transfer on the envelope
  is exp(-j (beta2 / 2) L w^2 - j (beta3 / 6) L w^3), w = 2 pi f, after the carrier phase beta0 L and
  the group delay beta1 L are taken out (:mod:`linkelf.core.signal.optical.fiber`);
- the instantaneous optical frequency is nu_0 + (1 / 2 pi) d(arg E)/dt. A chirp factor alpha puts the
  phase (alpha / 2) ln P on the field, so the frequency shift is (alpha / 4 pi) d(ln P)/dt: with
  alpha > 0 the frequency rises with the power (the sign Koch and Bowers, 1984, give a semiconductor
  laser's linewidth enhancement factor; :mod:`linkelf.core.signal.optical.modulators`).

Agrawal's textbooks write the field with exp(-j omega_0 t); his envelope is the complex conjugate
of this one, and his formulas carry over with j replaced by -j.

**Records** handed to the frequency-domain functions (a fiber, a fractional delay) are one period of
a periodic signal: the transforms are circular. A periodic pattern, or a record padded by more than
the filter's spread, avoids wrap-around.

**Levels.** An intensity-modulated transmitter is described by its optical modulation amplitude (OMA,
the outer levels' difference), its extinction ratio (ER, the outer levels' ratio) and its average
power. :func:`levels_to_oma_er` and :func:`oma_er_to_levels` convert between levels and these three;
the definitions are those of the IEEE 802.3 optical PMD clauses for NRZ and PAM4 (outer levels; to be
checked against the clause text, unverified here).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core import constants

__all__ = ["SPEED_OF_LIGHT_M_S", "ELEMENTARY_CHARGE_C", "dbm_to_w", "w_to_dbm", "wavelength_to_frequency_hz",
           "frequency_to_wavelength_m", "field_power_w", "field_frequencies_hz", "apply_field_transfer", "delay_field",
           "total_power_w", "OmaEr", "levels_to_oma_er", "oma_er_to_levels"]

#: speed of light in vacuum, m/s (exact in the SI)
SPEED_OF_LIGHT_M_S = constants.SPEED_OF_LIGHT_M_S
#: elementary charge, C (exact in the SI since 2019)
ELEMENTARY_CHARGE_C = constants.ELEMENTARY_CHARGE_C


# ------------------------------------------------------------------ units

def dbm_to_w(power_dbm):
    """Power in W from dBm: P = 1 mW * 10^(P_dBm / 10).

    Parameters
    ----------
    power_dbm : array_like
        Power in dBm; ``-numpy.inf`` gives 0 W.

    Returns
    -------
    numpy.ndarray or float
        Power in W, same shape.

    See Also
    --------
    w_to_dbm

    Examples
    --------
    >>> float(dbm_to_w(0.0)), float(dbm_to_w(10.0)), round(float(dbm_to_w(-3.0)) * 1e3, 4)
    (0.001, 0.01, 0.5012)
    """
    return 1e-3 * 10.0 ** (np.asarray(power_dbm, dtype=float) / 10.0)


def w_to_dbm(power_w):
    """Power in dBm from W: 10 log10(P / 1 mW).

    Parameters
    ----------
    power_w : array_like
        Power in W, at least 0 (0 W gives ``-inf``).

    Returns
    -------
    numpy.ndarray or float
        Power in dBm, same shape.

    See Also
    --------
    dbm_to_w

    Examples
    --------
    >>> float(w_to_dbm(1e-3)), round(float(w_to_dbm(2e-3)), 4)
    (0.0, 3.0103)
    """
    p = np.asarray(power_w, dtype=float)
    if np.any(p < 0):
        raise ValueError("a power cannot be negative")
    with np.errstate(divide="ignore"):
        return 10.0 * np.log10(p / 1e-3)


def wavelength_to_frequency_hz(wavelength_m):
    """Optical frequency nu = c / lambda of a vacuum wavelength.

    Parameters
    ----------
    wavelength_m : array_like
        Vacuum wavelength in m.

    Returns
    -------
    numpy.ndarray or float
        Frequency in Hz.

    See Also
    --------
    frequency_to_wavelength_m

    Examples
    --------
    >>> round(float(wavelength_to_frequency_hz(1310e-9)) / 1e12, 3)     # THz
    228.849
    """
    return SPEED_OF_LIGHT_M_S / np.asarray(wavelength_m, dtype=float)


def frequency_to_wavelength_m(f_hz):
    """Vacuum wavelength lambda = c / nu of an optical frequency.

    Parameters
    ----------
    f_hz : array_like
        Optical frequency in Hz.

    Returns
    -------
    numpy.ndarray or float
        Wavelength in m.

    See Also
    --------
    wavelength_to_frequency_hz

    Examples
    --------
    >>> round(float(frequency_to_wavelength_m(193.1e12)) * 1e9, 3)       # nm, the ITU grid anchor
    1552.524
    """
    return SPEED_OF_LIGHT_M_S / np.asarray(f_hz, dtype=float)


def field_power_w(field):
    """Power |E|^2 of a complex field envelope in sqrt(W).

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W).

    Returns
    -------
    numpy.ndarray
        Power in W, same shape.

    Examples
    --------
    >>> float(field_power_w(np.sqrt(2e-3) * np.exp(0.7j)))
    0.002
    """
    field = np.asarray(field)
    return field.real**2 + field.imag**2


def total_power_w(field):
    """Power of a field summed over its polarization components: |E|^2 for one, |E_x|^2 + |E_y|^2 for two.

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W), shape (n,) or (2, n), as a ``"field"`` chunk holds it.

    Returns
    -------
    numpy.ndarray
        Power in W, shape (n,).

    Examples
    --------
    >>> np.round(total_power_w(np.sqrt([[1e-3, 2e-3], [0.5e-3, 0.0]]) + 0j) * 1e3, 12).tolist()       # mW
    [1.5, 2.0]
    """
    e = np.asarray(field)
    if e.ndim == 2 and e.shape[0] == 2:
        return field_power_w(e).sum(axis=0)
    if e.ndim != 1:
        raise ValueError(f"a field is (n,) or (2, n), not {e.shape}")
    return field_power_w(e)


# ------------------------------------------------------------------ frequency grid and circular transfers

def field_frequencies_hz(n_samples, fs_hz):
    """Two-sided baseband offset frequencies of a record of ``n_samples`` at ``fs_hz``, in FFT order.

    Bin k is the optical frequency nu_0 + f[k]: 0, fs/n, ..., then the negative offsets
    (:func:`numpy.fft.fftfreq`). For an even record the last positive bin, fs/2, is listed as -fs/2.

    Parameters
    ----------
    n_samples : int
        Record length.
    fs_hz : float
        Sample rate in Hz.

    Returns
    -------
    numpy.ndarray
        Offsets in Hz, shape (n_samples,).

    Examples
    --------
    >>> field_frequencies_hz(4, 100e9).tolist()
    [0.0, 25000000000.0, -50000000000.0, -25000000000.0]
    """
    return np.fft.fftfreq(int(n_samples), 1.0 / float(fs_hz))


def apply_field_transfer(field, transfer):
    """Filter a field record with a transfer function given on :func:`field_frequencies_hz` (circular).

    Parameters
    ----------
    field : array_like
        Complex envelope, last axis time (one period of a periodic record).
    transfer : array_like
        Complex transfer on the record's FFT grid, broadcast against ``field``.

    Returns
    -------
    numpy.ndarray
        The filtered field, complex, same shape as ``field``.

    Examples
    --------
    >>> x = np.array([1.0, 2.0, 3.0, 4.0], dtype=complex)
    >>> np.allclose(apply_field_transfer(x, np.ones(4)), x)
    True
    """
    return np.fft.ifft(np.fft.fft(np.asarray(field, dtype=complex), axis=-1) * transfer, axis=-1)


def delay_field(field, fs_hz, delay_s):
    """Delay a field record by any time, a fraction of a sample included (circular, band-limited).

    The record is one period of a periodic signal, and the delay is the transfer exp(-j 2 pi f tau)
    on :func:`field_frequencies_hz`. An integer number of samples is an exact circular shift.

    Parameters
    ----------
    field : array_like
        Complex envelope, last axis time.
    fs_hz : float
        Sample rate in Hz.
    delay_s : float
        Delay in s; negative values advance.

    Returns
    -------
    numpy.ndarray
        The delayed field, complex, same shape.

    Notes
    -----
    With an even record the bin at -fs/2 takes the phase of -fs/2; a signal with power at the Nyquist
    frequency has no unique fractional delay.

    Examples
    --------
    >>> x = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    >>> (np.round(delay_field(x, 1.0, 1.0).real, 12) + 0.0).tolist()       # one sample
    [0.0, 1.0, 0.0, 0.0]
    """
    field = np.asarray(field, dtype=complex)
    f = field_frequencies_hz(field.shape[-1], fs_hz)
    return apply_field_transfer(field, np.exp(-2j * np.pi * f * float(delay_s)))


# ------------------------------------------------------------------ levels: OMA, ER, average power

class OmaEr(NamedTuple):
    """The three numbers of an intensity-modulated signal's levels, in W and dB."""

    oma_w: np.ndarray                 # optical modulation amplitude: highest level minus lowest
    extinction_ratio_db: np.ndarray   # 10 log10(highest / lowest); inf when the lowest level is 0
    average_w: np.ndarray             # mean of the levels (equiprobable symbols)


def levels_to_oma_er(levels_w):
    """OMA, extinction ratio and average power of an intensity-modulated signal's levels.

    Parameters
    ----------
    levels_w : array_like
        Optical power of each level in W (2 for NRZ, 4 for PAM4), last axis the levels, in any order.

    Returns
    -------
    OmaEr
        ``oma_w`` = P_max - P_min (the outer OMA of PAM4), ``extinction_ratio_db`` =
        10 log10(P_max / P_min), ``average_w`` = the mean of the levels, which is the average power when
        the symbols are equiprobable.

    Notes
    -----
    The outer-level definitions follow the IEEE 802.3 optical PMD clauses (not checked against the clause
    text).

    See Also
    --------
    oma_er_to_levels

    Examples
    --------
    >>> m = levels_to_oma_er([0.2e-3, 1.0e-3])
    >>> round(float(m.oma_w) * 1e3, 6), round(float(m.extinction_ratio_db), 4), round(float(m.average_w) * 1e3, 6)
    (0.8, 6.9897, 0.6)
    """
    levels = np.asarray(levels_w, dtype=float)
    if levels.shape[-1] < 2:
        raise ValueError("give at least two levels")
    if np.any(levels < 0):
        raise ValueError("an optical power cannot be negative")
    lo, hi = levels.min(axis=-1), levels.max(axis=-1)
    with np.errstate(divide="ignore"):
        er_db = 10.0 * np.log10(hi / lo)
    return OmaEr(hi - lo, er_db, levels.mean(axis=-1))


def oma_er_to_levels(*, average_w=None, oma_w=None, extinction_ratio_db=None, n_levels=2):
    """Evenly spaced levels from any two of average power, OMA and extinction ratio.

    The inverse of :func:`levels_to_oma_er` for equally spaced levels (an ideal NRZ or PAM-M
    transmitter): the outer levels P_0 and P_(M-1) from two of the three numbers, and M levels evenly
    between them.

    Parameters
    ----------
    average_w : float, optional
        Average power in W (the mean of the levels).
    oma_w : float, optional
        Outer OMA in W, P_(M-1) - P_0.
    extinction_ratio_db : float, optional
        10 log10(P_(M-1) / P_0), more than 0; ``numpy.inf`` puts the lowest level at 0.
    n_levels : int, default 2
        Number of levels M (2 for NRZ, 4 for PAM4).

    Returns
    -------
    numpy.ndarray
        The M levels in W, lowest first.

    Notes
    -----
    With r = 10^(ER/10): from (average, ER), P_0 = 2 P_avg / (r + 1) and P_(M-1) = r P_0; from (OMA, ER),
    P_0 = OMA / (r - 1); from (average, OMA), P_0 = P_avg - OMA / 2.

    See Also
    --------
    levels_to_oma_er

    Examples
    --------
    >>> np.round(oma_er_to_levels(average_w=0.6e-3, extinction_ratio_db=10 * np.log10(5)) * 1e3, 12).tolist()
    [0.2, 1.0]
    >>> np.round(oma_er_to_levels(average_w=1e-3, oma_w=1.2e-3, n_levels=4) * 1e3, 12).tolist()
    [0.4, 0.8, 1.2, 1.6]
    """
    given = [x is not None for x in (average_w, oma_w, extinction_ratio_db)]
    if sum(given) != 2:
        raise ValueError("give exactly two of average_w, oma_w and extinction_ratio_db")
    n = int(n_levels)
    if n < 2:
        raise ValueError("n_levels must be at least 2")
    if extinction_ratio_db is not None:
        if not extinction_ratio_db > 0:
            raise ValueError("the extinction ratio must be more than 0 dB")
        r = 10.0 ** (float(extinction_ratio_db) / 10.0)
    if average_w is not None and oma_w is not None:
        lo, hi = float(average_w) - float(oma_w) / 2, float(average_w) + float(oma_w) / 2
    elif average_w is not None:
        lo = 0.0 if np.isinf(r) else 2.0 * float(average_w) / (r + 1.0)
        hi = 2.0 * float(average_w) - lo
    else:
        lo = 0.0 if np.isinf(r) else float(oma_w) / (r - 1.0)
        hi = lo + float(oma_w)
    if lo < 0:
        raise ValueError("these numbers give a negative lowest level")
    return np.linspace(lo, hi, n)
