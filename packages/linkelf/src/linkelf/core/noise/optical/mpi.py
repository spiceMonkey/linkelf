"""Multipath interference (MPI): the intensity and beat noise of a delayed copy of the field.

The copy itself is :mod:`linkelf.core.signal.optical.reflections`.
"""

from __future__ import annotations

import numpy as np
from scipy.special import erfc, ndtri

__all__ = ["mpi_intensity_variance_w2", "mpi_beat_variance_w2", "mpi_beat_phasors"]


def mpi_intensity_variance_w2(power_w, reflectance1_db, reflectance2_db, *, delayed_power_w=None, linewidth_hz=None,
                              bandwidth_hz=None):
    """Variance of the MPI intensity noise in the incoherent regime: 2 R_1 R_2 P_s P_d.

    Parameters
    ----------
    power_w : array_like
        Optical power of the signal P_s in W (a CW level, or one level of a modulated signal).
    reflectance1_db, reflectance2_db : float
        Power reflectances in dB.
    delayed_power_w : array_like, optional
        Power P_d of the light that is delayed, in W; ``None`` takes ``power_w`` (a CW laser). For a level
        of a modulated signal, the average power.
    linewidth_hz, bandwidth_hz : float, optional
        Laser linewidth Delta_nu and a receiver's bandwidth B (an ideal low-pass). Given together, the
        variance is taken in that band: times (2 / pi) arctan(B / Delta_nu). Otherwise the whole variance.

    Returns
    -------
    numpy.ndarray or float
        Variance of the detected optical power in W^2 (times R^2 for a current in A^2).

    Notes
    -----
    Valid when the delay is much longer than the coherence time 1 / (pi Delta_nu), so that the residual
    term exp(-2 pi Delta_nu tau) of the beat's correlation is negligible, and for aligned polarizations
    (Gimlett and Cheung, J. Lightwave Technol. 7(6), 1989).

    Examples
    --------
    >>> round(float(mpi_intensity_variance_w2(1e-3, -30.0, -30.0)) * 1e12, 6)            # (uW)^2 at 1 mW
    2.0
    >>> f = mpi_intensity_variance_w2(1.0, -30.0, -30.0, linewidth_hz=1e6, bandwidth_hz=50e9) / 2e-6
    >>> round(float(f), 6)
    0.999987
    """
    ps = np.asarray(power_w, dtype=float)
    pd = ps if delayed_power_w is None else np.asarray(delayed_power_w, dtype=float)
    var = 2.0 * 10.0 ** ((float(reflectance1_db) + float(reflectance2_db)) / 10.0) * ps * pd
    if (linewidth_hz is None) != (bandwidth_hz is None):
        raise ValueError("give linewidth_hz and bandwidth_hz together, or neither")
    if linewidth_hz is not None:
        var = var * 2.0 / np.pi * np.arctan(float(bandwidth_hz) / float(linewidth_hz))
    return var


def mpi_beat_variance_w2(power_w, reflectance1_db, reflectance2_db, *, delay_s, linewidth_hz, phase_rad, delayed_power_w=None):
    """Variance of the MPI beat of a CW laser for any delay and phase: from the coherent regime to the incoherent.

    Parameters
    ----------
    power_w : array_like
        Power of the signal P_s in W.
    reflectance1_db, reflectance2_db : float
        Power reflectances in dB.
    delay_s : float
        Round trip tau.
    linewidth_hz : float
        Lorentzian linewidth Delta_nu of the laser: its phase changes over tau by a Gaussian of variance
        s^2 = 2 pi Delta_nu tau.
    phase_rad : float
        theta, the round trip's phase.
    delayed_power_w : array_like, optional
        Power P_d of the delayed light; ``None`` takes ``power_w``.

    Returns
    -------
    numpy.ndarray or float
        4 R_1 R_2 P_s P_d [(1 + cos(2 theta) exp(-2 s^2)) / 2 - cos^2(theta) exp(-s^2)], in W^2.

    Notes
    -----
    Over a record much longer than tau, with the phase noise the only randomness and aligned polarizations; the record's
    mean, the offset 2 sqrt(R_1 R_2 P_s P_d) cos(theta) exp(-s^2 / 2), is not part of it. For s^2 >> 1 it is
    :func:`mpi_intensity_variance_w2`.

    Examples
    --------
    >>> far = mpi_beat_variance_w2(1e-3, -20.0, -20.0, delay_s=1e-6, linewidth_hz=10e6, phase_rad=0.3)
    >>> bool(np.isclose(far, mpi_intensity_variance_w2(1e-3, -20.0, -20.0), rtol=1e-12))
    True
    >>> near = mpi_beat_variance_w2(1e-3, -20.0, -20.0, delay_s=2e-9, linewidth_hz=1e5, phase_rad=0.0)
    >>> round(float(near / mpi_intensity_variance_w2(1e-3, -20.0, -20.0)), 8)                 # at the crest of the cosine
    1.58e-06
    """
    ps = np.asarray(power_w, dtype=float)
    pd = ps if delayed_power_w is None else np.asarray(delayed_power_w, dtype=float)
    s2 = 2.0 * np.pi * float(linewidth_hz) * float(delay_s)
    th = float(phase_rad)
    r = 10.0 ** ((float(reflectance1_db) + float(reflectance2_db)) / 10.0)
    return 4.0 * r * ps * pd * ((1.0 + np.cos(2.0 * th) * np.exp(-2.0 * s2)) / 2.0 - np.cos(th) ** 2 * np.exp(-s2))


def mpi_beat_phasors(*, phase_rad=None, phase_variance_rad2=np.inf, n_points=12) -> tuple[np.ndarray, complex]:
    """The angle of one reflection pair's beat as equally likely phasors: exp(j Phi), Phi = theta + phi, phi the laser's phase change
    over the round trip.

    The photocurrent of a signal and its copy holds 2 sqrt(R1 R2) Re(exp(j Phi) b), b the product of the two fields (for a decision,
    referred to it through the receiver), phi Gaussian of variance 2 pi Delta_nu tau. The circle of Phi is cut into ``n_points`` arcs
    of equal probability and each arc is replaced by the mean of exp(j Phi) over it, so the phasors' mean is E[exp(j Phi)] =
    exp(j theta - s^2 / 2) exactly, and Re(c b) over the phasors c is the beat at equally likely values: far from coherence (theta
    random, or s^2 at least 4 pi^2) the arcs are equal and the beat has the arcsine distribution of a cosine; near it, the arcs crowd
    round theta and the beat is an offset. What each arc's own spread adds is restored by E[exp(2 j Phi)], returned beside them:
    E[Re(exp(j Phi) b)^2] = (|b|^2 + Re(E[exp(2 j Phi)] b^2)) / 2.

    Parameters
    ----------
    phase_rad : float, optional
        theta; None: random, so the angle is uniform.
    phase_variance_rad2 : float, default inf
        s^2 = 2 pi Delta_nu tau. At 4 pi^2 or more the angle is taken as uniform.
    n_points : int, default 12
        The arcs.

    Returns
    -------
    tuple
        ``(phasors, second)``: the ``n_points`` complex phasors, equally likely, and the complex E[exp(2 j Phi)].

    Notes
    -----
    Up to s = 1 rad the arcs are the Gaussian's quantile bins, each mean exact through the complex error function:
    the integral of exp(j s z) over a bin of the standard normal z is exp(-s^2 / 2) times the normal CDF's increase over the bin
    moved by -j s. Between 1 rad and 2 pi the arcs are those of the Gaussian wrapped on the circle, integrated on a grid of
    8192 points.

    Examples
    --------
    >>> c, m2 = mpi_beat_phasors()                                    # uniform: mean 0, a cosine's second moment 1/2
    >>> abs(complex(c.mean())) < 1e-12, m2 == 0
    (True, True)
    >>> c, m2 = mpi_beat_phasors(phase_rad=0.3, phase_variance_rad2=0.5)   # partly coherent: E[exp(j Phi)], E[exp(2 j Phi)]
    >>> bool(np.isclose(c.mean(), np.exp(0.3j - 0.25), rtol=1e-12)), bool(np.isclose(m2, np.exp(0.6j - 1.0), rtol=1e-12))
    (True, True)
    """
    n = int(n_points)
    if n < 1:
        raise ValueError("n_points is at least 1")
    s2 = float(phase_variance_rad2)
    if not s2 >= 0.0:
        raise ValueError(f"phase_variance_rad2 is at least 0, not {phase_variance_rad2}")
    if phase_rad is None or s2 >= 4.0 * np.pi ** 2:
        return np.sinc(1.0 / n) * np.exp(2j * np.pi * (np.arange(n) + 0.5) / n), 0j
    theta, s = float(phase_rad), float(np.sqrt(s2))
    second = complex(np.exp(2j * theta - 2.0 * s2))
    if s <= 1.0:
        edges = np.r_[-np.inf, ndtri(np.arange(1, n) / n), np.inf]
        z = np.empty(n + 1, dtype=complex)                            # the CDF's argument -(x - j s) / sqrt(2), set by parts at x = -+inf
        z.real, z.imag = -edges / np.sqrt(2.0), s / np.sqrt(2.0)
        cdf = 0.5 * erfc(z)
        return np.exp(1j * theta) * n * np.exp(-0.5 * s2) * np.diff(cdf), second
    grid = 8192
    phi = -np.pi + (np.arange(grid) + 0.5) * (2.0 * np.pi / grid)
    wraps = np.arange(-int(np.ceil(6.0 * s / (2.0 * np.pi))) - 1, int(np.ceil(6.0 * s / (2.0 * np.pi))) + 2)
    f = np.exp(-0.5 * ((phi[:, None] + 2.0 * np.pi * wraps[None, :]) / s) ** 2).sum(axis=1)
    f = f / f.sum()
    prob = np.r_[0.0, np.cumsum(f)]
    moment = np.r_[0.0, np.cumsum(f * np.exp(1j * phi))]
    at = np.arange(n + 1) / n
    q = np.interp(at, prob, moment.real) + 1j * np.interp(at, prob, moment.imag)
    return np.exp(1j * theta) * n * np.diff(q), second
