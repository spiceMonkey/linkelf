"""Numeric helpers: rounding half away from zero, dB to ratio, array checks.
"""

from __future__ import annotations

import numpy as np

__all__ = ["round_half_away", "db_to_ratio"]


def round_half_away(x):
    """Nearest integer, halves away from zero, as a float array.

    Parameters
    ----------
    x : array_like

    Returns
    -------
    numpy.ndarray
        Rounded values (float).

    Examples
    --------
    >>> round_half_away([-2.5, -0.5, 0.5, 1.4]).tolist()
    [-3.0, -1.0, 1.0, 1.0]
    """
    a = np.asarray(x, dtype=float)
    return np.sign(a) * np.floor(np.abs(a) + 0.5)


def _vector(x) -> np.ndarray:
    return np.atleast_1d(np.asarray(x)).ravel(order="F")


def db_to_ratio(gain_db):
    """Voltage ratio of a gain in dB.

    Examples
    --------
    >>> db_to_ratio(20.0)
    10.0
    """
    return 10.0 ** (gain_db / 20)
