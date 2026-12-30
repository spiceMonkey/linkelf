"""Numeric helpers: rounding half away from zero, dB to ratio, a table of a complex response, array checks.
"""

from __future__ import annotations

import numpy as np

__all__ = ["round_half_away", "db_to_ratio", "interp_polar"]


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


def interp_polar(x, x_tab, h_tab):
    """A tabulated complex response between its points: magnitude and unwrapped phase, each straight against ``x`` (rule 3), held at the table's ends.

    Read as real and imaginary parts instead, a response that turns between two points cuts the corner and loses magnitude.

    Parameters
    ----------
    x : array_like
    x_tab : array_like
        Increasing.
    h_tab : array_like
        Complex, one value per ``x_tab``; its phase turns by less than half a turn from point to point.

    Returns
    -------
    numpy.ndarray
        Complex, the shape of ``x``.

    Examples
    --------
    A quarter turn between two points of magnitude 1 passes through magnitude 1 (its parts, read apart, give 0.707):

    >>> h = interp_polar(0.5, [0.0, 1.0], [1.0, 1.0j])
    >>> round(float(abs(h)), 12), round(float(np.angle(h) / np.pi), 12)
    (1.0, 0.25)
    """
    x, x_tab, h_tab = np.asarray(x, dtype=float), np.asarray(x_tab, dtype=float), np.asarray(h_tab, dtype=complex)
    return np.interp(x, x_tab, np.abs(h_tab)) * np.exp(1j * np.interp(x, x_tab, np.unwrap(np.angle(h_tab))))
