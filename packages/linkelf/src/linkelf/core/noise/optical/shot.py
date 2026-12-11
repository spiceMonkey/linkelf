"""Shot noise: the white current noise of density 2 q i that the photocurrent and the dark current carry.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C

__all__ = ["shot_noise_density_a2_per_hz", "shot_noise_a"]


def shot_noise_density_a2_per_hz(current_a):
    """One-sided shot-noise density 2 q i of a current through a junction.

    Parameters
    ----------
    current_a : array_like
        The total mean current i in A, at least 0: photocurrent plus dark current, as
        :func:`~linkelf.core.signal.optical.photodetector.photocurrent_a` returns it, so the density is 2 q (R P + I_d).

    Returns
    -------
    numpy.ndarray or float
        Density in A^2/Hz, same shape.

    Examples
    --------
    >>> round(float(shot_noise_density_a2_per_hz(1e-3)) * 1e22, 6)          # 2 q (1 mA)
    3.204353
    """
    i = np.asarray(current_a, dtype=float)
    if np.any(i < 0):
        raise ValueError("a mean current through the photodiode cannot be negative")
    return 2.0 * ELEMENTARY_CHARGE_C * i


def shot_noise_a(current_a, fs_hz, rng):
    """A realization of shot noise for a sampled current: Gaussian, variance q i fs per sample.

    Parameters
    ----------
    current_a : array_like
        Instantaneous noiseless current in A (photocurrent plus dark current), any shape, at least 0.
    fs_hz : float
        Sample rate in Hz: the noise is white over 0 to fs / 2, so its variance is 2 q i (fs / 2).
    rng : numpy.random.Generator
        Source of the randomness.

    Returns
    -------
    numpy.ndarray
        Noise current in A, same shape as ``current_a``, to add to it.

    Examples
    --------
    >>> x = shot_noise_a(np.full(400000, 1e-3), 100e9, np.random.default_rng(1))
    >>> round(float(np.std(x)) / float(np.sqrt(1.602176634e-19 * 1e-3 * 100e9)), 2)      # 2 q I B, B = fs / 2
    1.0
    """
    var = shot_noise_density_a2_per_hz(current_a) * float(fs_hz) / 2.0
    return np.sqrt(var) * rng.standard_normal(np.shape(var))
