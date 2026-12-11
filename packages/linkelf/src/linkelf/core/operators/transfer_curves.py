"""Memoryless transfer curves y = f(x): tabulated points and a fitted compression model.

A block's :class:`~linkelf.blocks.stages.TransferCurve` holds a curve in one of three forms: linear (y = x,
the default of every analog block, its gain staying in its filter), analytic (a callable from the device's physics, such
as a modulator's transmission or a photodiode's square law), or characterized (measured or simulated points, or a model
fitted to a data-sheet figure, with its source recorded). This module holds the characterized forms, as plain data that
a link's spec can write and read back:

- :class:`CurvePoints`: a table of (x, y), a monotone cubic through the points, straight beyond them;
- :class:`TanhCompression`: y = L tanh(g x / L), the smooth limiter of a compressing amplifier, its limit L from the
  1 dB compression point (:func:`tanh_limit_from_compression`), the third-order intercept
  (:func:`tanh_limit_from_intercept`) or a data sheet's total harmonic distortion at full swing (:func:`tanh_limit_from_thd`,
  :func:`tanh_thd`; a linear EML driver's 2 % puts its full swing at half the limit);
- :class:`CurveInverse` (:func:`curve_inverse`): the inverse of a monotone curve over a range of its input, to the last bits, which a
  memoryless DPD (1D LUT) is filled from with no training, and a level table's levels for equally spaced outputs.

The amplitudes are in the curve's input unit (V for a voltage block), peak values of a single tone.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

__all__ = ["CurvePoints", "TanhCompression", "tanh_limit_from_compression", "tanh_limit_from_intercept",
           "TANH_COMPRESSION_ARGUMENT", "tanh_thd", "tanh_limit_from_thd", "TANH_THD_MAX", "CurveInverse", "curve_inverse"]

#: the grid on which a curve is checked to be monotone before it is inverted
_MONOTONE_GRID = 4097
#: bisection steps of an inverse: enough to reach adjacent floating-point numbers on any range
_BISECTION_STEPS = 80


def _one_db_argument() -> float:
    """u at which tanh(u) / u = 10^(-1/20): the argument of the 1 dB compression point of a tanh limiter."""
    return float(brentq(lambda u: np.tanh(u) / u - 10.0 ** (-1.0 / 20.0), 0.1, 2.0, xtol=1e-15))


#: u = g x / L at the 1 dB compression point of y = L tanh(g x / L), about 0.5838
TANH_COMPRESSION_ARGUMENT = _one_db_argument()


@dataclass(frozen=True, eq=False)
class CurvePoints:
    """A curve from points: y through the (x, y) table by a monotone cubic (PCHIP), straight beyond the end points with
    the end slopes.

    Parameters
    ----------
    x, y : array_like
        At least two points, ``x`` strictly increasing.

    Raises
    ------
    ValueError
        Fewer than two points, ``x`` not increasing, or arrays of different lengths.

    Examples
    --------
    >>> c = CurvePoints([-1.0, 0.0, 1.0], [-0.8, 0.0, 0.8])
    >>> np.round(c(np.array([-2.0, 0.5, 1.0])), 6).tolist()
    [-1.6, 0.4, 0.8]
    """

    x: np.ndarray
    y: np.ndarray
    _f: object = field(init=False, repr=False)

    def __post_init__(self):
        x, y = np.asarray(self.x, dtype=float).ravel(), np.asarray(self.y, dtype=float).ravel()
        if x.size < 2 or x.size != y.size:
            raise ValueError("a curve from points needs at least two points and as many y as x")
        if np.any(np.diff(x) <= 0):
            raise ValueError("the points' x must increase")
        object.__setattr__(self, "x", x)
        object.__setattr__(self, "y", y)
        object.__setattr__(self, "_f", PchipInterpolator(x, y, extrapolate=False))

    def __call__(self, v) -> np.ndarray:
        v = np.asarray(v, dtype=float)
        out = self._f(np.clip(v, self.x[0], self.x[-1]))
        d0, d1 = self._f.derivative()(self.x[[0, -1]])
        out = np.where(v < self.x[0], self.y[0] + d0 * (v - self.x[0]), out)
        return np.where(v > self.x[-1], self.y[-1] + d1 * (v - self.x[-1]), out)


@dataclass(frozen=True)
class TanhCompression:
    """y = limit tanh(gain x / limit): a smooth limiter, linear with ``gain`` for small x and flat at +-``limit``.

    Parameters
    ----------
    gain : float
        The small-signal gain, more than 0.
    limit : float
        The output it saturates at, more than 0.

    Examples
    --------
    >>> c = TanhCompression(2.0, 1.0)
    >>> round(float(c(1e-6) / 1e-6), 6), round(float(c(10.0)), 6)
    (2.0, 1.0)
    """

    gain: float
    limit: float

    def __post_init__(self):
        if not (self.gain > 0 and self.limit > 0):
            raise ValueError("gain and limit are more than 0")

    def __call__(self, v) -> np.ndarray:
        return self.limit * np.tanh(self.gain * np.asarray(v, dtype=float) / self.limit)


def tanh_limit_from_compression(gain, input_1db_amplitude) -> float:
    """The limit L of y = L tanh(g x / L) whose output is 1 dB below g x at the input amplitude given.

    Parameters
    ----------
    gain : float
    input_1db_amplitude : float
        The input at which the curve's output is 1 dB below the linear gain's: x_1dB.

    Returns
    -------
    float
        g x_1dB / u_1, u_1 = :data:`TANH_COMPRESSION_ARGUMENT`.

    Examples
    --------
    >>> L = tanh_limit_from_compression(1.0, 0.5)
    >>> round(float(20 * np.log10(TanhCompression(1.0, L)(0.5) / 0.5)), 9)
    -1.0
    """
    if not (gain > 0 and input_1db_amplitude > 0):
        raise ValueError("gain and input_1db_amplitude are more than 0")
    return float(gain) * float(input_1db_amplitude) / TANH_COMPRESSION_ARGUMENT


#: samples of one period on which a tone's harmonics are read (:func:`tanh_thd`)
_THD_SAMPLES = 1 << 14
#: the largest total harmonic distortion of a limiter: a square wave's, sqrt(pi^2 / 8 - 1)
TANH_THD_MAX = float(np.sqrt(np.pi ** 2 / 8.0 - 1.0))


def tanh_thd(argument) -> float:
    """The total harmonic distortion of a single tone through y = L tanh(g x / L), at u = g A / L for a tone of peak A.

    THD is the RMS of every harmonic over the fundamental's, sqrt(sum_(k >= 2) |Y_k|^2) / |Y_1| (the harmonics' amplitudes
    relative to the fundamental, as a data sheet states it). The curve is odd, so only odd harmonics appear; they are read from one
    period of 16,384 samples, on which the harmonics of tanh(u sin) up to the grid's half are exact to rounding for any u below
    a few hundred (they fall as exp(-k asinh(pi / 2u))).

    Parameters
    ----------
    argument : float
        u = g A / L, 0 or more: the tone's peak at the curve's input over the limit, through the small-signal gain.

    Returns
    -------
    float
        THD as a ratio (0.02 is 2 %): about u^2 / 12 for a small u, rising to a square wave's sqrt(pi^2 / 8 - 1) = 0.4834
        (:data:`TANH_THD_MAX`).

    Examples
    --------
    >>> round(tanh_thd(0.5), 4), round(tanh_thd(0.75), 4)          # a full swing at half and three quarters of the limit
    (0.0196, 0.0412)
    >>> round(tanh_thd(1e-3) / (1e-3 ** 2 / 12), 6)
    1.0
    """
    u = float(argument)
    if not (u >= 0 and np.isfinite(u)):
        raise ValueError(f"the argument g A / L is 0 or more and finite, not {argument!r}")
    if u == 0:
        return 0.0
    y = np.tanh(u * np.sin(2 * np.pi * np.arange(_THD_SAMPLES) / _THD_SAMPLES))
    a = np.abs(np.fft.rfft(y))
    return float(np.sqrt(np.sum(a[2:] ** 2)) / a[1])


def tanh_limit_from_thd(gain, amplitude, thd) -> float:
    """The limit L of y = L tanh(g x / L) whose total harmonic distortion is ``thd`` for a tone of peak ``amplitude`` at its input.

    Parameters
    ----------
    gain : float
        g, the small-signal gain, more than 0.
    amplitude : float
        A, the tone's peak at the curve's input (the full swing a data sheet states the THD at), more than 0.
    thd : float
        The THD as a ratio (:func:`tanh_thd`), in (0, :data:`TANH_THD_MAX`).

    Returns
    -------
    float
        g A / u, u the argument at which :func:`tanh_thd` is ``thd`` (to 1e-14 of it).

    Raises
    ------
    ValueError
        A gain or an amplitude not above 0, or a THD outside (0, sqrt(pi^2 / 8 - 1)).

    Examples
    --------
    >>> L = tanh_limit_from_thd(1.0, 0.6, 0.02)                       # 2 % at a 0.6 V peak
    >>> round(0.6 / L, 3), round(tanh_thd(0.6 / L), 12)
    (0.505, 0.02)
    """
    from scipy.optimize import brentq

    if not (gain > 0 and amplitude > 0):
        raise ValueError("gain and amplitude are more than 0")
    target = float(thd)
    if not 0.0 < target < TANH_THD_MAX:
        raise ValueError(f"a limiter's THD lies in (0, {TANH_THD_MAX:.4f}), the square wave's; not {thd!r}")
    hi = 1.0
    while tanh_thd(hi) < target:
        hi *= 2.0
    u = brentq(lambda x: tanh_thd(x) - target, 0.0, hi, xtol=1e-15, rtol=4 * np.finfo(float).eps)
    return float(gain) * float(amplitude) / float(u)


def tanh_limit_from_intercept(gain, input_ip3_amplitude) -> float:
    """The limit L of y = L tanh(g x / L) whose third-order intercept is at the input amplitude given.

    The cubic term of the series, -g^3 x^3 / (3 L^2), against the linear term g x: the intercept of a two-tone test is at
    the amplitude sqrt(4/3 |a1 / a3|) = 2 L / g (the usual memoryless-polynomial definition).

    Parameters
    ----------
    gain : float
    input_ip3_amplitude : float
        A_IIP3, the input amplitude of the third-order intercept.

    Returns
    -------
    float
        g A_IIP3 / 2.

    Examples
    --------
    >>> tanh_limit_from_intercept(2.0, 1.5)
    1.5
    """
    if not (gain > 0 and input_ip3_amplitude > 0):
        raise ValueError("gain and input_ip3_amplitude are more than 0")
    return float(gain) * float(input_ip3_amplitude) / 2.0


@dataclass(frozen=True, eq=False)
class CurveInverse:
    """x = f^-1(y) for a curve ``f`` strictly monotone on ``[lo, hi]``, by bisection to adjacent floating-point numbers.

    Parameters
    ----------
    curve : callable
        ``f(x)`` on arrays, elementwise.
    lo, hi : float
        The range of x it is inverted over, ``lo < hi``.

    Raises
    ------
    ValueError
        ``lo >= hi``, or a curve that is not strictly monotone on the range (checked on a grid of 4,097 points).

    Notes
    -----
    A y beyond the curve's range, past f(lo) or f(hi), takes the end of the range, lo or hi: the inverse saturates, as the drive of
    a device cannot leave its range. The result is the x whose image brackets y most tightly, so f(x) equals y to the curve's own
    rounding.

    Examples
    --------
    >>> f = TanhCompression(1.0, 1.0)
    >>> g = CurveInverse(f, -2.0, 2.0)
    >>> x = np.array([-1.5, 0.0, 0.3, 1.9])
    >>> bool(np.max(np.abs(g(f(x)) - x)) < 1e-15), float(g(5.0))
    (True, 2.0)
    """

    curve: object
    lo: float
    hi: float
    rising: bool = field(init=False)

    def __post_init__(self):
        lo, hi = float(self.lo), float(self.hi)
        if not lo < hi:
            raise ValueError(f"an inverse is taken over lo < hi; got {self.lo} and {self.hi}")
        y = np.asarray(self.curve(np.linspace(lo, hi, _MONOTONE_GRID)), dtype=float)
        d = np.diff(y)
        if not (np.all(d > 0) or np.all(d < 0)):
            raise ValueError(f"a curve is inverted where it is strictly monotone; it is not on [{lo}, {hi}]")
        object.__setattr__(self, "lo", lo)
        object.__setattr__(self, "hi", hi)
        object.__setattr__(self, "rising", bool(d[0] > 0))

    def __call__(self, y) -> np.ndarray:
        y = np.asarray(y, dtype=float)
        a = np.full(y.shape, self.lo)
        b = np.full(y.shape, self.hi)
        sign = 1.0 if self.rising else -1.0
        for _ in range(_BISECTION_STEPS):
            m = 0.5 * (a + b)
            below = sign * (np.asarray(self.curve(m), dtype=float) - y) < 0
            a = np.where(below, m, a)
            b = np.where(below, b, m)
        fa = sign * (np.asarray(self.curve(a), dtype=float) - y)
        fb = sign * (np.asarray(self.curve(b), dtype=float) - y)
        return np.where(np.abs(fa) <= np.abs(fb), a, b)


def curve_inverse(curve, lo: float, hi: float) -> CurveInverse:
    """The inverse of a curve over ``[lo, hi]`` (:class:`CurveInverse`).

    Examples
    --------
    >>> g = curve_inverse(lambda v: 0.5 * (1 + np.sin(np.pi * v)), -0.4, 0.4)       # a Mach-Zehnder at quadrature
    >>> abs(float(g(0.5))) < 1e-15, round(float(g(0.75)), 12)                    # quadrature; sin(pi v) = 1/2 at v = 1/6
    (True, 0.166666666667)
    """
    return CurveInverse(curve, lo, hi)
