"""The level table of a PAM mapper: symbols to levels, the first stage of the transmit DSP.

The transmit DSP runs bits, Gray map, **level table**, then the FFE or the DPD FFE, the memoryless DPD and the DAC.
The level table gives each symbol its level, normalized to the peak (the transmitter's swing scales it). Three ways to set
it:

- equal spacing with a level separation mismatch R_LM (:func:`level_table`; :func:`~linkelf.core.signal.sources.stimulus.rlm_levels`,
  802.3 Annex 93A's R_LM as a transmitter parameter): the default, ``pam_levels`` exactly when R_LM is 1;
- per-level offsets added to it (``offsets``), to compensate a curve or a level mismatch by hand, by an optimizer or by
  adaptation;
- levels from inverting a known curve (:func:`levels_from_curve`): the drive levels whose outputs through a monotone curve are
  equally spaced. A Mach-Zehnder driven over 80 % of V_pi at quadrature gives optical eyes of 0.27, 0.41 and 0.27 of its range
  with equally spaced drive; moving the two inner drive levels 0.03 V_pi toward the centre makes them equal.

With bandwidth before the curve, the Tx FFE undoes it at the sampling instant, so the curve sees the table's levels and the
offsets are exact there; with bandwidth after the curve it is the memoryless DPD that is exact.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.operators.transfer_curves import CurveInverse
from linkelf.core.signal.sources.stimulus import rlm_levels

__all__ = ["level_table", "check_level_table", "is_equal_spacing", "levels_from_curve", "chain_curves", "map_levels", "level_indices"]


def check_level_table(table, n_levels: int) -> np.ndarray:
    """A level table as an array: ``n_levels`` finite levels, strictly increasing.

    Raises
    ------
    ValueError
        Another number of levels, a level that is not finite, or levels that do not increase.

    Examples
    --------
    >>> check_level_table([-1, -0.3, 0.3, 1], 4).tolist()
    [-1.0, -0.3, 0.3, 1.0]
    """
    t = np.asarray(table, dtype=float).ravel()
    if t.size != int(n_levels):
        raise ValueError(f"a level table of {n_levels} levels holds {n_levels} entries, not {t.size}")
    if not np.all(np.isfinite(t)):
        raise ValueError("a level table's levels are finite")
    if np.any(np.diff(t) <= 0):
        raise ValueError(f"a level table's levels increase with the symbol: {t.tolist()}")
    return t


def level_table(n_levels: int, *, rlm: float = 1.0, rlm_direction: str = "inner-in", offsets=None) -> np.ndarray:
    """A normalized level table: equal spacing from -1 to 1 with a level mismatch, plus offsets per level.

    Parameters
    ----------
    n_levels : int
    rlm : float, default 1
        R_LM, in (0, 1] (:func:`~linkelf.core.signal.sources.stimulus.rlm_levels`); 1: equally spaced.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"
    offsets : array_like, optional
        Added to each level, in units of the peak.

    Returns
    -------
    numpy.ndarray
        Increasing. With ``rlm=1`` and no offsets it is :func:`~linkelf.core.operators.distributions.pam_levels` itself.

    Raises
    ------
    ValueError
        Offsets of another length, or offsets that make the levels cross.

    Examples
    --------
    >>> level_table(4).round(4).tolist()
    [-1.0, -0.3333, 0.3333, 1.0]
    >>> level_table(4, offsets=[0, 0.075, -0.075, 0]).round(4).tolist()
    [-1.0, -0.2583, 0.2583, 1.0]
    """
    t = rlm_levels(int(n_levels), rlm, rlm_direction=rlm_direction)
    if offsets is None:
        return t
    o = np.asarray(offsets, dtype=float).ravel()
    if o.size != t.size:
        raise ValueError(f"{o.size} offsets for {t.size} levels")
    return check_level_table(t + o, n_levels)


def is_equal_spacing(table, n_levels: int) -> bool:
    """Whether a table is the default, equally spaced levels from -1 to 1, to the last bit."""
    return bool(np.array_equal(np.asarray(table, dtype=float), pam_levels(int(n_levels))))


def chain_curves(*curves):
    """Curves applied one after another, y = f_n(... f_2(f_1(x))): a static chain, such as a driver's compression and then a
    modulator's curve at its bias and swing.

    Parameters
    ----------
    *curves : callable
        At least one, each ``f(x)`` on arrays, elementwise; the first takes the chain's input.

    Returns
    -------
    callable
        The chain; one curve is returned as it is.

    Raises
    ------
    ValueError
        No curve, or one that is not callable.

    Examples
    --------
    >>> f = chain_curves(lambda x: 2 * x, lambda y: y + 1)
    >>> f(np.array([0.0, 1.0])).tolist()
    [1.0, 3.0]
    """
    if not curves:
        raise ValueError("a chain holds one curve or more")
    bad = [i for i, c in enumerate(curves) if not callable(c)]
    if bad:
        raise ValueError(f"every curve of a chain is callable; curve {bad[0]} is a {type(curves[bad[0]]).__name__}")
    if len(curves) == 1:
        return curves[0]

    def chained(x):
        y = x
        for c in curves:
            y = c(y)
        return y

    return chained


def levels_from_curve(curve, n_levels: int, lo: float, hi: float) -> np.ndarray:
    """The drive levels whose outputs through a monotone curve, or a chain of curves, are equally spaced from ``curve(lo)`` to
    ``curve(hi)``.

    Parameters
    ----------
    curve : callable or sequence of callable
        ``f(x)``, strictly monotone on ``[lo, hi]`` (:class:`~linkelf.core.operators.transfer_curves.CurveInverse`); or several,
        applied in order (:func:`chain_curves`): a driver's compression, then a modulator's curve at its bias and
        swing, so that the light's levels come out equal through both.
    n_levels : int
    lo, hi : float
        The outer drive levels, in the input unit of the curve (of the chain's first).

    Returns
    -------
    numpy.ndarray
        The drive levels, increasing, ``lo`` and ``hi`` at the ends. Divided by the peak drive they are a level table.

    Examples
    --------
    A Mach-Zehnder at quadrature, P = (1 + sin(pi v)) / 2 with v in V_pi, driven over 80 % of V_pi:

    >>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
    >>> v = levels_from_curve(mzm, 4, -0.4, 0.4)
    >>> np.round(v, 4).tolist(), np.round(np.diff(mzm(v)), 4).tolist()
    ([-0.4, -0.1027, 0.1027, 0.4], [0.317, 0.317, 0.317])

    The same modulator behind a driver that compresses, y = 0.5 tanh(x / 0.5): the chain's inverse moves the inner levels further
    out than the modulator's alone:

    >>> drv = lambda x: 0.5 * np.tanh(x / 0.5)
    >>> u = levels_from_curve([drv, mzm], 4, -0.5 * np.arctanh(0.8), 0.5 * np.arctanh(0.8))
    >>> np.round(np.diff(mzm(drv(u))), 4).tolist()
    [0.317, 0.317, 0.317]
    """
    if not callable(curve):
        curve = chain_curves(*curve)
    lo, hi = float(lo), float(hi)
    g = CurveInverse(curve, lo, hi)
    y = np.linspace(float(curve(lo)), float(curve(hi)), int(n_levels))
    v = g(y)
    v[0], v[-1] = lo, hi
    return v if v[-1] > v[0] else v[::-1]


def map_levels(symbols, table, amplitude: float = 1.0) -> np.ndarray:
    """The level of each symbol: ``amplitude * table[symbols]``.

    Parameters
    ----------
    symbols : array_like of int
        0 .. len(table) - 1, any shape.
    table : array_like
        The normalized level table.
    amplitude : float, default 1
        The peak, A_v in V for a transmitter.

    Returns
    -------
    numpy.ndarray
        With the default table, the same numbers as :func:`~linkelf.core.signal.sources.stimulus.symbol_levels`, to the last bit.

    Examples
    --------
    >>> map_levels([0, 3, 1], [-1.0, -0.25, 0.25, 1.0], 0.5).tolist()
    [-0.5, 0.5, -0.125]
    """
    t = np.asarray(table, dtype=float)
    symbols = np.asarray(symbols)
    if symbols.size and (symbols.min() < 0 or symbols.max() >= t.size):
        raise ValueError(f"symbols must be in 0 .. {t.size - 1}")
    return amplitude * t[symbols]


def level_indices(values, levels_v, *, tolerance: float = 1e-9) -> np.ndarray:
    """The symbol of each value that is one of the levels: the inverse of :func:`map_levels`.

    Parameters
    ----------
    values : array_like
    levels_v : array_like
        The levels, increasing.
    tolerance : float, default 1e-9
        Of the smallest spacing: a value farther than this from every level is refused.

    Returns
    -------
    numpy.ndarray of int64

    Raises
    ------
    ValueError
        A value that is not one of the levels.

    Examples
    --------
    >>> level_indices([0.5, -0.5, 0.1666666666666667], [-0.5, -1 / 6, 1 / 6, 0.5]).tolist()
    [3, 0, 2]
    """
    lv = np.asarray(levels_v, dtype=float).ravel()
    x = np.asarray(values, dtype=float)
    i = np.clip(np.searchsorted(0.5 * (lv[1:] + lv[:-1]), x), 0, lv.size - 1)
    far = np.abs(x - lv[i]) > tolerance * float(np.min(np.diff(lv))) if lv.size > 1 else np.zeros(x.shape, bool)
    if np.any(far):
        raise ValueError(f"{int(np.count_nonzero(far))} values are none of the levels {lv.tolist()}, e.g. {float(x[far].ravel()[0])}")
    return i.astype(np.int64)
