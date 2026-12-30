"""Memoryless transfer curves y = f(x): tabulated points and a fitted compression model.

A block's :class:`~linkelf.blocks.stages.TransferCurve` holds a curve in one of three forms: linear (y = x,
the default of an analog block outside a network section, its gain staying in its filter), analytic (a callable from the device's physics, such
as a modulator's transmission or a photodiode's square law), or characterized (measured or simulated points, or a model
fitted to a data-sheet figure, with its source recorded). This module holds the characterized forms, as plain data that
a link's spec can write and read back:

- :class:`CurvePoints`: a table of (x, y), a monotone cubic through the points, straight beyond them;
- :class:`TanhCompression`: y = L tanh(g x / L), the smooth limiter of a compressing amplifier, its limit L from the
  1 dB compression point (:func:`tanh_limit_from_compression`), the third-order intercept
  (:func:`tanh_limit_from_intercept`) or a data sheet's total harmonic distortion at full swing (:func:`tanh_limit_from_thd`,
  :func:`tanh_thd`; a linear EML driver's 2 % puts its full swing at half the limit);
- :class:`CurveInverse` (:func:`curve_inverse`): the inverse of a monotone curve over a range of its input, to the last bits, which a
  memoryless DPD (1D LUT) is filled from with no training, and a level table's levels for equally spaced outputs;
- :class:`DifferentialPairLaw`: a differential pair's large-signal law, the differential current its tail current allows against the
  pair's differential drive, a MOS pair's square law or a bipolar pair's tanh: the analytic curve a CTLE built from its circuit puts
  inside its degeneration's loop (:mod:`linkelf.core.signal.analog.ctle_circuit`).

The amplitudes are in the curve's input unit (V for a voltage block), peak values of a single tone.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

__all__ = ["CurvePoints", "TanhCompression", "tanh_limit_from_compression", "tanh_limit_from_intercept",
           "TANH_COMPRESSION_ARGUMENT", "tanh_thd", "tanh_limit_from_thd", "TANH_THD_MAX", "CurveInverse", "curve_inverse",
           "PAIR_LAWS", "DifferentialPairLaw", "TanhSaturation", "SaturationFit", "saturation_fit", "saturation_harmonics",
           "SATURATION_TOLERANCE", "SATURATION_EVEN_MAX"]

#: the grid on which a curve is checked to be monotone before it is inverted
_MONOTONE_GRID = 4097
#: bisection steps of an inverse: enough to reach adjacent floating-point numbers on any range
_BISECTION_STEPS = 80


def _one_db_argument() -> float:
    """u at which tanh(u) / u = 10^(-1/20): the argument of the 1 dB compression point of a tanh limiter."""
    return float(brentq(lambda u: np.tanh(u) / u - 10.0 ** (-1.0 / 20.0), 0.1, 2.0, xtol=1e-15))


#: u = g x / L at the 1 dB compression point of the static curve y = L tanh(g x / L), about 0.6125: where the curve itself is 1 dB
#: under g x. A tone's fundamental is 1 dB down at 1.164 times that amplitude (u = 0.7127), a spectrum analyser's P1dB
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
        The input at which the curve's output is 1 dB below the linear gain's: x_1dB, a point of the static curve (a DC or a
        slow sweep's reading). A data sheet's P1dB is usually a tone's: the amplitude at which the tone's fundamental is 1 dB
        down, 1.164 times the static point for a tanh; divide a tone's figure by 1.164 before giving it here.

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


#: two stated figures that each fix a saturation's limit L agree when their two values of L differ by at most this fraction of the one
#: used (5 %, a starting figure until a data sheet's tolerance is known; :func:`saturation_fit`)
SATURATION_TOLERANCE = 0.05
#: the even coefficient b of y = L (tanh(u) + b tanh(u)^2) stays below this in size, where the curve stays monotone: dy/du = L (1 -
#: t^2)(1 + 2 b t), t = tanh(u), is above 0 for every t in (-1, 1) only when abs(b) < 1/2
SATURATION_EVEN_MAX = 0.5


@dataclass(frozen=True)
class TanhSaturation:
    """y = L (tanh(u) + b tanh(u)^2), u = g x / L: a smooth limiter with an optional even term, the system
    level's one canonical memoryless model (:meth:`~linkelf.blocks.stages.TransferCurve.saturation`).

    Linear with gain g for small x, flat at +L (1 + b) and -L (1 - b) far out; odd at b = 0, where it is
    :class:`TanhCompression`'s curve to the bit (the same expression). The even term makes even harmonics and leaves the fundamental
    alone: tanh(u sin) has odd harmonics only, tanh(u sin)^2 even ones only, so a tone's fundamental, its 1 dB point and its
    third-order intercept are the odd part's, and its second harmonic over its fundamental, HD2, is b times that ratio of the two
    (:func:`saturation_harmonics`), close to b u / 2 for a small tone of argument u. The even term also moves the output's mean by b L
    tanh^2 averaged, the offset an even nonlinearity makes.

    Parameters
    ----------
    gain : float
        g, more than 0.
    limit : float
        L, more than 0.
    even : float, default 0
        b, below :data:`SATURATION_EVEN_MAX` in size, where the curve is monotone.
    figures : tuple, default ()
        The stated figures it was fitted from, ``(name, value, limit)`` each, the one used first and the checks after
        (:func:`saturation_fit`); a record, not compared.

    Examples
    --------
    >>> c = TanhSaturation(2.0, 1.0)
    >>> bool(np.array_equal(c(np.linspace(-3, 3, 7)), TanhCompression(2.0, 1.0)(np.linspace(-3, 3, 7))))
    True
    >>> round(float(TanhSaturation(1.0, 1.0, 0.2)(50.0)), 6), round(float(TanhSaturation(1.0, 1.0, 0.2)(-50.0)), 6)
    (1.2, -0.8)
    """

    gain: float
    limit: float
    even: float = 0.0
    figures: tuple = field(default=(), compare=False, repr=False)

    def __post_init__(self):
        if not (self.gain > 0 and self.limit > 0):
            raise ValueError("gain and limit are more than 0")
        if not abs(float(self.even)) < SATURATION_EVEN_MAX:
            raise ValueError(f"the even coefficient b is below {SATURATION_EVEN_MAX:g} in size, where the curve stays monotone; not "
                             f"{self.even!r}")
        object.__setattr__(self, "figures", tuple(self.figures))

    def __call__(self, v) -> np.ndarray:
        if self.even == 0.0:
            return self.limit * np.tanh(self.gain * np.asarray(v, dtype=float) / self.limit)
        t = np.tanh(self.gain * np.asarray(v, dtype=float) / self.limit)
        return self.limit * (t + self.even * t * t)


def _tone_spectra(argument: float) -> tuple:
    """``(abs(FFT(tanh(u sin))), abs(FFT(tanh(u sin)^2)))`` over one period of :data:`_THD_SAMPLES` samples."""
    t = np.tanh(float(argument) * np.sin(2 * np.pi * np.arange(_THD_SAMPLES) / _THD_SAMPLES))
    return np.abs(np.fft.rfft(t)), np.abs(np.fft.rfft(t * t))


def saturation_harmonics(argument, even: float = 0.0) -> tuple:
    """``(thd, hd2)`` of a single tone through y = L (tanh(u) + b tanh(u)^2) at u = g A / L (:class:`TanhSaturation`): the total
    harmonic distortion, every harmonic's RMS over the fundamental's, and the second harmonic over the fundamental, read by a numerical
    harmonic analysis over one period of 16,384 samples (as :func:`tanh_thd`). At b = 0 the THD is :func:`tanh_thd`'s and HD2 is 0.

    Examples
    --------
    >>> thd, hd2 = saturation_harmonics(0.5, 0.0)
    >>> round(thd, 4), hd2
    (0.0196, 0.0)
    >>> round(saturation_harmonics(1e-3, 0.1)[1] / (0.1 * 1e-3 / 2), 6)          # HD2 close to b u / 2 for a small tone
    1.0
    """
    u = float(argument)
    if not (u > 0 and np.isfinite(u)):
        raise ValueError(f"the argument g A / L is above 0 and finite, not {argument!r}")
    odd, sq = _tone_spectra(u)
    b = float(even)
    even_part = b * sq
    harmonics = np.where(np.arange(odd.size) % 2 == 1, odd, even_part)
    thd = float(np.sqrt(np.sum(harmonics[2:] ** 2)) / odd[1])
    return thd, float(abs(b) * sq[2] / odd[1])


def _even_from_hd2(argument: float, hd2: float) -> float:
    """b whose tone at argument u has HD2 ``hd2``: HD2 = b abs(T2_2) / abs(T_1), linear in b (b 0 or more)."""
    odd, sq = _tone_spectra(argument)
    return float(hd2) * float(odd[1]) / float(sq[2])


class SaturationFit(NamedTuple):
    """What :func:`saturation_fit` gives.

    Attributes
    ----------
    limit : float
        L.
    even : float
        b.
    used : str
        The figure L was taken from.
    figures : tuple
        ``(name, value, limit)`` of every figure that fixes L, the one used first, then the checks, each within the tolerance.
    """

    limit: float
    even: float
    used: str
    figures: tuple


#: the figures that fix L, by least rounding first: the swing is L itself, the intercept a closed form, the 1 dB point a closed form
#: with a constant solved once, the THD a numerical solve
_LIMIT_FIGURES = ("output_swing_v", "input_ip3_v", "input_1db_v", "thd")


def saturation_fit(*, gain: float = 1.0, output_swing_v=None, input_1db_v=None, input_ip3_v=None, thd=None, hd2=None,
                   amplitude_v=None, tolerance: float = SATURATION_TOLERANCE) -> SaturationFit:
    """L and b of y = L (tanh(u) + b tanh(u)^2), u = g x / L (:class:`TanhSaturation`), from whichever figures are stated.

    Each of ``output_swing_v`` (L itself), ``input_ip3_v`` (:func:`tanh_limit_from_intercept`), ``input_1db_v`` (the static curve's
    point, :func:`tanh_limit_from_compression`) and ``thd`` at ``amplitude_v`` (:func:`tanh_limit_from_thd`; with ``hd2`` beside it,
    the total THD with the even term's harmonics, solved together) fixes L; ``hd2`` at ``amplitude_v`` fixes b at that L. The odd
    figures are the odd part's: the even term leaves a tone's fundamental, its 1 dB point and its intercept where they are. Two or more
    figures for L must agree within ``tolerance`` of the one used, which is the one with the least rounding (the swing, then the
    intercept, then the 1 dB point, then the THD); the others are recorded as checks.

    Parameters
    ----------
    gain : float, default 1
        g, the small-signal gain.
    output_swing_v, input_1db_v, input_ip3_v : float, optional
        L; the static curve's 1 dB point at its input; the input third-order intercept. Above 0.
    thd, hd2 : float, optional
        Ratios (0.02 for 2 %) at ``amplitude_v``: THD in (0, 0.4834); HD2 0 or more. A THD stated beside an HD2 is read as the
        total, every harmonic from the second up with HD2's among them (:func:`saturation_harmonics`), not as the odd harmonics
        alone: the L it fixes is solved with b, so the curve's own total at ``amplitude_v`` is the stated THD.
    amplitude_v : float, optional
        The tone's peak at the curve's input at which ``thd`` and ``hd2`` are stated, above 0.
    tolerance : float, default :data:`SATURATION_TOLERANCE`

    Returns
    -------
    SaturationFit

    Raises
    ------
    ValueError
        No figure that fixes L (HD2 alone among them); a THD or an HD2 with no amplitude; two figures whose values of L differ by more
        than ``tolerance`` (both printed, with the tolerance); a figure outside its range (a THD at or above 0.4834, an HD2 below 0 or
        one that needs b at or above 1/2); a gain or an amplitude not above 0.

    Examples
    --------
    >>> f = saturation_fit(output_swing_v=0.35)
    >>> f.limit, f.even, f.used
    (0.35, 0.0, 'output_swing_v')
    >>> f = saturation_fit(output_swing_v=0.35, input_1db_v=0.35 * TANH_COMPRESSION_ARGUMENT * 1.02)
    >>> f.used, [name for name, _, _ in f.figures]
    ('output_swing_v', ['output_swing_v', 'input_1db_v'])
    """
    if (thd is not None or hd2 is not None) and amplitude_v is None:
        raise ValueError("a THD or an HD2 is stated at a tone's amplitude: give amplitude_v")
    if hd2 is not None and not float(hd2) >= 0:
        raise ValueError(f"hd2 is 0 or more, not {hd2!r}")
    given = {"output_swing_v": output_swing_v, "input_1db_v": input_1db_v, "input_ip3_v": input_ip3_v, "thd": thd}
    stated = [n for n in _LIMIT_FIGURES if given[n] is not None]
    if not stated:
        raise ValueError("no figure fixes the limit L: give the output swing, the 1 dB point, the IP3 or a THD (an HD2 fixes only the "
                         "even term, at a limit one of those gives)")

    def limit_of(name):
        v = given[name]
        if name == "output_swing_v":
            if not (float(v) > 0 and np.isfinite(float(v))):
                raise ValueError(f"output_swing_v is above 0 and finite, not {v!r}")
            return float(v)
        if name == "input_ip3_v":
            return tanh_limit_from_intercept(gain, v)
        if name == "input_1db_v":
            return tanh_limit_from_compression(gain, v)
        if hd2 is None or float(hd2) == 0.0:
            return tanh_limit_from_thd(gain, amplitude_v, v)
        return _limit_from_thd_with_hd2(gain, amplitude_v, float(v), float(hd2))

    limits = [(n, given[n], limit_of(n)) for n in stated]
    used, _, limit = limits[0]
    for name, value, other in limits[1:]:
        if abs(other / limit - 1.0) > float(tolerance):
            raise ValueError(f"the stated figures disagree on the limit L: {used} gives {limit:.6g} V and {name} gives {other:.6g} V, "
                             f"{abs(other / limit - 1.0):.3%} apart, more than the tolerance of {float(tolerance):.0%}: give the one "
                             "you trust")
    even = 0.0
    if hd2 is not None and float(hd2) > 0:
        if not (gain > 0 and amplitude_v > 0):
            raise ValueError("gain and amplitude are more than 0")
        even = _even_from_hd2(float(gain) * float(amplitude_v) / limit, float(hd2))
        if not even < SATURATION_EVEN_MAX:
            raise ValueError(f"an HD2 of {float(hd2):g} at {float(amplitude_v):g} V on a limit of {limit:.6g} V needs b = {even:.4g}, at or "
                             f"above {SATURATION_EVEN_MAX:g}, where the curve would not be monotone")
    return SaturationFit(limit, even, used, tuple(limits))


def _limit_from_thd_with_hd2(gain, amplitude, thd: float, hd2: float) -> float:
    """L whose tone of peak ``amplitude`` has a total THD ``thd`` with the even term b set at each L by ``hd2``."""
    if not (gain > 0 and amplitude > 0):
        raise ValueError("gain and amplitude are more than 0")
    if not 0.0 < thd < TANH_THD_MAX:
        raise ValueError(f"a limiter's THD lies in (0, {TANH_THD_MAX:.4f}), the square wave's; not {thd!r}")
    if not thd > hd2:
        raise ValueError(f"a total THD ({thd:g}) holds its HD2 ({hd2:g}): it is more")

    def total(u):
        return saturation_harmonics(u, _even_from_hd2(u, hd2))[0] - thd
    lo, hi = 1e-6, 1.0
    while total(hi) < 0 and hi < 1e6:
        hi *= 2.0
    if total(lo) > 0 or total(hi) < 0:
        raise ValueError(f"no limit gives a total THD of {thd:g} with an HD2 of {hd2:g}")
    u = brentq(total, lo, hi, xtol=1e-15, rtol=4 * np.finfo(float).eps)
    return float(gain) * float(amplitude) / float(u)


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


#: the large-signal laws of :class:`DifferentialPairLaw`
PAIR_LAWS = ("square", "tanh")


@dataclass(frozen=True)
class DifferentialPairLaw:
    """A differential pair's differential current against its differential drive, i_od = F(x): the tail current I_T shared by the two
    devices, i_1 + i_2 = I_T, i_od = i_1 - i_2, so the current saturates at +-I_T.

    x is the difference of the two devices' gate-source (base-emitter) voltages, v_GS1 - v_GS2: the input's differential voltage less
    whatever a degeneration drops between the two sources (:mod:`linkelf.core.signal.analog.ctle_circuit` solves that loop). Both laws
    have the small-signal slope ``g_m_s``, each device's transconductance at the balance point, I_T / 2 each:

    - ``"square"``: two MOS devices in saturation by the square law, i = (k / 2) (v_GS - V_T)^2, the pair's classic characteristic
      F(x) = (g_m / (2 V*)) x sqrt(4 V*^2 - x^2) for abs(x) <= sqrt(2) V*, and +-I_T beyond, where one device is off; V* = I_T / g_m is
      each device's overdrive at balance (the current efficiency 2 I_D / g_m of K. Jung, Y. Lu and E. Alon, "Power Analysis and
      Optimization for High-Speed I/O Transceivers", IEEE MWSCAS 2011, section III);
    - ``"tanh"``: I_T tanh(g_m x / I_T), a bipolar pair's (I_T / g_m = 2 V_T, twice the thermal voltage), or a smooth stand-in for any
      pair; it never fully switches.

    Parameters
    ----------
    g_m_s : float
        g_m, S, above 0.
    i_tail_a : float
        I_T, the whole tail current, A, above 0: with a source degeneration between two tail sources, their sum.
    law : {"square", "tanh"}, default "square"

    Raises
    ------
    ValueError
        g_m or I_T not above 0, or another law.

    Examples
    --------
    >>> F = DifferentialPairLaw(20e-3, 4e-3)
    >>> round(F.v_star_v, 6), round(float(F(1e-7) / 1e-7), 9), float(F(1.0)), round(float(F(F.full_switch_v)), 12)
    (0.2, 0.02, 0.004, 0.004)
    >>> T = DifferentialPairLaw(20e-3, 4e-3, "tanh")
    >>> round(float(T(0.1)), 9), T.full_switch_v
    (0.001848469, inf)
    """

    g_m_s: float
    i_tail_a: float
    law: str = "square"

    def __post_init__(self):
        if not (float(self.g_m_s) > 0 and float(self.i_tail_a) > 0):
            raise ValueError(f"a pair's g_m and tail current are above 0, not {self.g_m_s!r} and {self.i_tail_a!r}")
        if self.law not in PAIR_LAWS:
            raise ValueError(f"a pair's law is one of {PAIR_LAWS}, not {self.law!r}")
        object.__setattr__(self, "g_m_s", float(self.g_m_s))
        object.__setattr__(self, "i_tail_a", float(self.i_tail_a))

    @property
    def v_star_v(self) -> float:
        """V* = I_T / g_m, V: with the square law each device's overdrive at balance; with tanh, I_T / g_m."""
        return self.i_tail_a / self.g_m_s

    @property
    def full_switch_v(self) -> float:
        """The drive at which one device carries the whole tail current: sqrt(2) V* by the square law, ``math.inf`` by tanh."""
        return float(np.sqrt(2.0)) * self.v_star_v if self.law == "square" else float("inf")

    def __call__(self, x) -> np.ndarray:
        x = np.asarray(x, dtype=float)
        if self.law == "tanh":
            return self.i_tail_a * np.tanh(x / self.v_star_v)
        u = np.clip(x / self.v_star_v, -np.sqrt(2.0), np.sqrt(2.0))
        return self.i_tail_a * 0.5 * u * np.sqrt(np.maximum(4.0 - u * u, 0.0))

    def slope(self, x) -> np.ndarray:
        """dF/dx at ``x``, S: g_m at 0, 0 where a device is off (the square law past sqrt(2) V*)."""
        x = np.asarray(x, dtype=float)
        if self.law == "tanh":
            t = np.tanh(x / self.v_star_v)
            return self.g_m_s * (1.0 - t) * (1.0 + t)              # sech^2 without cosh, whose square overflows past about 355 V*
        u = x / self.v_star_v
        inside = np.abs(u) < np.sqrt(2.0)
        r = np.sqrt(np.maximum(4.0 - u * u, 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            d = np.where(inside, 0.5 * self.g_m_s * (4.0 - 2.0 * u * u) / np.where(inside, r, 1.0), 0.0)
        return d

    def inverse(self, i) -> np.ndarray:
        """x = F^-1(i) for abs(i) < I_T, V: the drive that makes the current ``i`` (+-``full_switch_v`` at +-I_T and beyond)."""
        i = np.asarray(i, dtype=float)
        r = np.clip(i / self.i_tail_a, -1.0, 1.0)
        if self.law == "tanh":
            with np.errstate(divide="ignore"):
                return self.v_star_v * np.arctanh(r)
        return np.sign(r) * self.v_star_v * np.sqrt(2.0 - 2.0 * np.sqrt(1.0 - r * r))
