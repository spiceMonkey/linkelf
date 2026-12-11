"""Laser noise: relative intensity noise (RIN) and phase noise, and the line's coherence time.

The laser's field stream (:mod:`linkelf.core.signal.optical.laser`) draws both.
"""

from __future__ import annotations

import numpy as np

__all__ = ["coherence_time_s", "phase_noise_variance_rad2", "rin_variance", "rin_density_per_hz"]


def coherence_time_s(linewidth_hz):
    """Coherence time of a Lorentzian line, tau_c = 1 / (pi Delta_nu).

    Parameters
    ----------
    linewidth_hz : array_like
        Full width at half maximum Delta_nu in Hz, more than 0.

    Returns
    -------
    numpy.ndarray or float
        tau_c in s.

    Notes
    -----
    Definitions differ by factors of 2 and pi between texts; this one is the time at which the phase
    variance 2 pi Delta_nu tau reaches 2, and the field's autocorrelation exp(-pi Delta_nu |tau|) falls to 1/e.

    Examples
    --------
    >>> round(float(coherence_time_s(1e6)) * 1e9, 2)                  # ns
    318.31
    """
    lw = np.asarray(linewidth_hz, dtype=float)
    if np.any(lw <= 0):
        raise ValueError("linewidth_hz must be more than 0")
    return 1.0 / (np.pi * lw)


def phase_noise_variance_rad2(linewidth_hz, tau_s):
    """Variance of the laser phase change over a time tau: 2 pi Delta_nu |tau| (Wiener phase).

    Parameters
    ----------
    linewidth_hz : array_like
        Lorentzian full width at half maximum in Hz.
    tau_s : array_like
        Time difference in s.

    Returns
    -------
    numpy.ndarray or float
        Variance in rad^2.

    Examples
    --------
    >>> round(float(phase_noise_variance_rad2(1e6, 1e-9)), 9)
    0.006283185
    """
    return 2.0 * np.pi * np.asarray(linewidth_hz, dtype=float) * np.abs(np.asarray(tau_s, dtype=float))


def _rin_psd(rin_db_per_hz, f_hz):
    """One-sided RIN density in 1/Hz on ``f_hz`` from a dB/Hz spec: a pair (f, dB/Hz) or a callable."""
    if callable(rin_db_per_hz):
        db = np.asarray(rin_db_per_hz(f_hz), dtype=float)
    else:
        f_tab, db_tab = (np.asarray(a, dtype=float) for a in rin_db_per_hz)
        db = np.interp(f_hz, f_tab, db_tab)
    return 10.0 ** (np.broadcast_to(db, np.shape(f_hz)) / 10.0)


def rin_variance(rin_db_per_hz, fs_hz, *, n_fft=4096):
    """Variance of the relative intensity noise n(t) at a sample rate: the RIN integrated from 0 to fs / 2.

    Parameters
    ----------
    rin_db_per_hz : float, (array_like, array_like) or callable
        A flat RIN in dB/Hz (one-sided); or a pair ``(f_hz, rin_db_per_hz)``, linearly interpolated
        in dB and held beyond its ends; or a callable ``f_hz -> dB/Hz``.
    fs_hz : float
        Sample rate in Hz.
    n_fft : int, default 4096
        Frequency grid of a shaped RIN (k fs / n_fft), as in :func:`~linkelf.core.signal.optical.laser.cw_laser_field`.

    Returns
    -------
    float
        Variance of n (dimensionless), so that the power's variance is P_0^2 times it.

    Examples
    --------
    >>> round(rin_variance(-140.0, 100e9), 12)                        # 1e-14 / Hz * 50 GHz
    0.0005
    """
    if np.isscalar(rin_db_per_hz):
        return 10.0 ** (float(rin_db_per_hz) / 10.0) * float(fs_hz) / 2.0
    f = np.arange(int(n_fft) // 2 + 1) * float(fs_hz) / int(n_fft)
    return float(np.trapezoid(_rin_psd(rin_db_per_hz, f), f))


def rin_density_per_hz(rin_db_per_hz, f_hz) -> np.ndarray:
    """The one-sided RIN density in 1/Hz on ``f_hz``: a flat level, a table or a callable, as the laser takes it.

    A photocurrent R P (1 + n) carries the noise current density R^2 P^2 times this, at the power P of the moment: what the
    statistical engine gives each symbol pattern.

    Parameters
    ----------
    rin_db_per_hz : float, (array_like, array_like) or callable
        As :func:`rin_variance`.
    f_hz : array_like

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> rin_density_per_hz(-140.0, [0.0, 1e9]).tolist()
    [1e-14, 1e-14]
    """
    f = np.asarray(f_hz, dtype=float)
    if np.isscalar(rin_db_per_hz):
        return np.full(f.shape, 10.0 ** (float(rin_db_per_hz) / 10.0))
    return _rin_psd(rin_db_per_hz, f)
