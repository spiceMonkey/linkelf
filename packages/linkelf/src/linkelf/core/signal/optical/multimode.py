"""Graded-index multimode fiber: its mode groups, their delays, and the response they give, from the profile and the glass.

**The profile.** The core's index falls as a power of the radius, n^2(r) = n1^2 (1 - 2 Delta (r / a)^g) to the cladding's n2 at r = a,
Delta = (n1^2 - n2^2) / (2 n1^2). The cladding is silica and the core's centre silica with germania, its share set by the numerical
aperture sqrt(n1^2 - n2^2); both glasses follow Sellmeier's law at every wavelength (:func:`doped_silica_index`), so n1, Delta and all
that follows move with the wavelength by themselves.

**The groups.** Modes of one principal number mu share a propagation constant (D. Gloge and E. A. J. Marcatili, Bell Syst. Tech. J. 52,
1563 (1973); R. Olshansky and D. B. Keck, Appl. Opt. 15, 483 (1976)):

.. code-block:: text

    beta = n1 k sqrt(1 - 2 Delta B),   B = (mu / M)^(2 g / (g + 2)),   M = a n1 k sqrt(Delta g / (g + 2)),   mu = 1 ... M,

2 mu modes in group mu. The delay of a group is d beta / d omega at the profile held and the glass moving,

.. code-block:: text

    tau / L = [ P' - 4 / (g + 2) (P Delta)' B ] / (2 c beta),   P = n1^2 k^2,   ' = d / dk,

exact for that beta (:meth:`GradedIndexFiber.group_delays_s_per_m`); expanded in Delta it is their printed series. The delays part by
Delta at a wrong exponent and by Delta^2 at the best one, g = 2 + e - Delta (4 + e) (3 + e) / (5 + 2 e), with e = -2 (n1 / N1)
(lambda / Delta) dDelta / dlambda from the glasses (:func:`optimum_exponent`). Since e falls with the wavelength, a fiber made for 850 nm is
wrong at 1060 nm: that is why a bandwidth at one wavelength says nothing of another. The exponent itself is uncertain: a review gives
2.100 at 850 nm and 2.055 at 1060 nm for a contrast of 1 % (M.-J. Li, Photonics 13, 408 (2026)) where these glass laws give 2.027 and 1.972.
It rests on a small difference of two glasses' dispersions, and the review may quote the formula without its term in Delta. So say
an exponent by the wavelength it is best at (:meth:`GradedIndexFiber.for_wavelength`, :attr:`GradedIndexFiber.best_wavelength_m`): what a
link sees is the shift between two wavelengths, -0.045 there and -0.055 here.

**The profile's two errors.** A made fiber's exponent is not quite the one asked for, so it is best at another wavelength: measured fibers
sold for 850 nm peak anywhere from about 800 to 930 nm. And its index strays from any power law by parts in 10^6, which scatters the
groups' delays: ``delay_scatter_s_per_m`` is the rms of that scatter, the same at every wavelength. Both are fitted.
:meth:`GradedIndexFiber.with_bandwidth` fits the scatter to a bandwidth at one wavelength and leaves the peak where the exponent has it;
that says nothing of other wavelengths. :meth:`GradedIndexFiber.with_bandwidths` fits both to bandwidths at two.

The scatter enters as a Gaussian, so the response is the **average over fibers** with that scatter, not one fiber's: with some 14 groups,
fibers drawn with the rms that averages to 4,000 MHz km have from about 3,000 to 8,000 themselves (5th to 95th percentile).

**The light.** ``launch_spot_m`` is the 1/e^2 diameter of the light in the core, spread over the modes as evenly as that spot allows: group
mu takes power in proportion to 2 mu exp(-2 B (2 a / w)^2), w the diameter, which gives the core a Gaussian near field
(:meth:`GradedIndexFiber.encircled_flux`). None fills every mode alike (an overfilled launch). A given laser's own modes, an offset or
a connector change the powers: give them with ``powers``.

**What a detector sees.** The modes are orthogonal over the detector's face, so their beats cancel there and the groups' powers add:
an intensity x(t) leaves as Sum_mu P_mu x(t - tau_mu), the response

.. code-block:: text

    H(f) = exp(-(2 pi f sigma L)^2 / 2) Sum_mu P_mu exp(-j 2 pi f (tau_mu - tau_mean) L)

on the power (:meth:`GradedIndexFiber.modal_response`). Its -3 dB optical bandwidth, abs(H) = 1/2, times the length is the modal bandwidth
data sheets give in MHz km. Chromatic dispersion acts on each mode's field before that, with the laser's chirp
(:mod:`linkelf.core.signal.optical.fiber`); :meth:`GradedIndexFiber.chromatic_dispersion` gives its D and S.

**A light-emitting diode's light** is tens of nanometres wide, in every mode, with no phase between them. Every colour then carries its own share of the power in its own groups and the shares add (:meth:`GradedIndexFiber.wide_response`), with no field to disperse. At 430 nm the glass's -970 ps/(nm km) on 20 nm of light
spreads nine times what the modes of a fiber made for 850 nm do there, wrong as its exponent is: 82 ps rms against 9 over 10 m. No optics make such light brighter, so a core takes at most :meth:`GradedIndexFiber.most_launched` of it: its phase space, the integral of the local aperture squared over its face, over the source's,
which is g / (g + 2) of a step index's core.

**Where the closed form ends.** A real core stops at r = a. Against a solve of the modes the lower groups' delays agree within 1
ps/km; the last four run early, the last by 1 to 2 ns/km. What that does rests on the light in them: with every mode alike a perfect
profile's bandwidth is 5.9 GHz km by the solve against 17.8 by the formula at 1060 nm; with a 30 um spot it is 8.2 against 9.3, and away
from the optimum the two are within 2 %.

Not modelled: the last groups' higher loss, modes changing into one another along the fiber or at a connector, a lens or a detector that takes some modes and not others (the
beats then no longer cancel: modal noise), and the laser's own modes at different wavelengths (mode partition).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from functools import lru_cache
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["SILICA_SELLMEIER", "GERMANIA_SELLMEIER", "doped_silica_index", "doped_silica_group_index", "germania_share", "optimum_exponent",
           "ModeGroups", "GradedIndexFiber", "delays_fir"]

#: how far a wide spectrum is taken, in full widths either side, and in how many colours
_SPAN, _COLOURS = 1.6, 161
#: fused silica's Sellmeier terms (amplitude, resonance in um): I. H. Malitson, J. Opt. Soc. Am. 55, 1205 (1965)
SILICA_SELLMEIER = ((0.6961663, 0.0684043), (0.4079426, 0.1162414), (0.8974794, 9.896161))
#: vitreous germania's: J. W. Fleming, Appl. Opt. 23, 4486 (1984), who also gives the mixture's rule used here
GERMANIA_SELLMEIER = ((0.80686642, 0.068972606), (0.71815848, 0.15396605), (0.85416831, 11.841931))


def _n2(wavelength_m: float, germania: float) -> tuple:
    """n^2 and d(n^2) / d lambda of silica with a mole fraction ``germania``: Fleming's rule, every term moved in proportion."""
    lam, x = float(wavelength_m) * 1e6, float(germania)
    n2, slope = 1.0, 0.0
    for (a, l), (ga, gl) in zip(SILICA_SELLMEIER, GERMANIA_SELLMEIER):
        a, l = a + x * (ga - a), l + x * (gl - l)
        den = lam * lam - l * l
        n2 += a * lam * lam / den
        slope -= 2 * a * lam * l * l / (den * den)
    return n2, slope * 1e6


def doped_silica_index(wavelength_m: float, germania: float = 0.0) -> float:
    """The index of silica with a mole fraction ``germania`` of GeO2, 0.4 to 2 um.

    Examples
    --------
    >>> round(doped_silica_index(850e-9), 4), round(doped_silica_index(850e-9, 0.1), 4)
    (1.4525, 1.4674)
    """
    return math.sqrt(_n2(wavelength_m, germania)[0])


def doped_silica_group_index(wavelength_m: float, germania: float = 0.0) -> float:
    """The group index N = n - lambda dn / dlambda of the same glass.

    Examples
    --------
    >>> round(doped_silica_group_index(850e-9), 4)
    1.4657
    """
    n2, slope = _n2(wavelength_m, germania)
    return math.sqrt(n2) - float(wavelength_m) * slope / (2 * math.sqrt(n2))


@lru_cache(maxsize=256)
def germania_share(numerical_aperture: float, wavelength_m: float) -> float:
    """The mole fraction of germania at the core's centre that gives sqrt(n1^2 - n2^2) over a silica cladding at a wavelength.

    Raises
    ------
    ValueError
        An aperture that takes more than half germania, or not above 0.

    Examples
    --------
    >>> round(germania_share(0.2, 850e-9), 4)
    0.0917
    """
    from scipy.optimize import brentq

    na2 = float(numerical_aperture) ** 2
    clad = _n2(wavelength_m, 0.0)[0]
    if not (numerical_aperture > 0 and _n2(wavelength_m, 0.5)[0] - clad > na2):
        raise ValueError(f"a numerical aperture is above 0 and below what half germania gives, not {numerical_aperture!r}")
    return float(brentq(lambda x: _n2(wavelength_m, x)[0] - clad - na2, 0.0, 0.5, xtol=1e-15, rtol=1e-14))


def _contrast(wavelength_m: float, germania: float) -> tuple:
    """n1, N1, Delta and dDelta / dlambda."""
    (c, cs), (k, ks) = _n2(wavelength_m, germania), _n2(wavelength_m, 0.0)
    n1 = math.sqrt(c)
    return n1, n1 - float(wavelength_m) * cs / (2 * n1), (c - k) / (2 * c), (cs - ks) / (2 * c) - (c - k) * cs / (2 * c * c)


def optimum_exponent(wavelength_m: float, *, numerical_aperture: float = 0.2, na_wavelength_m: float = 850e-9) -> float:
    """The exponent that brings the groups' delays closest at a wavelength (module notes; Olshansky and Keck 1976).

    Examples
    --------
    >>> round(optimum_exponent(850e-9), 3), round(optimum_exponent(1060e-9), 3)
    (2.029, 1.974)
    """
    n1, group, delta, slope = _contrast(wavelength_m, germania_share(numerical_aperture, na_wavelength_m))
    e = -2 * n1 / group * float(wavelength_m) / delta * slope
    return 2 + e - delta * (4 + e) * (3 + e) / (5 + 2 * e)


class ModeGroups(NamedTuple):
    """A fiber's mode groups at a wavelength, lowest first."""

    number: np.ndarray                # mu, 1 to M
    level: np.ndarray                 # B = (mu / M)^(2 g / (g + 2)), 0 at the axis, 1 at the cladding's index
    radius_m: np.ndarray              # where the group's light turns back, a B^(1 / g)
    beta_per_m: np.ndarray            # propagation constant
    delay_s_per_m: np.ndarray         # tau / L
    power: np.ndarray                 # the launch's share, summing to 1


@dataclass(frozen=True)
class GradedIndexFiber:
    """A graded-index multimode fiber (module notes).

    Parameters
    ----------
    exponent : float
        g of the profile; :meth:`for_wavelength` takes the best one at a wavelength.
    core_radius_m : float, default 25e-6
    numerical_aperture : float, default 0.2
        At ``na_wavelength_m``: it sets the core's germania.
    na_wavelength_m : float, default 850e-9
    delay_scatter_s_per_m : float, default 0
        sigma, the rms scatter of the groups' delays about the power law's; fitted (:meth:`with_bandwidth`, :meth:`with_bandwidths`), and
        its effect the average over fibers with it.
    launch_spot_m : float or None, default 30e-6
        The 1/e^2 diameter of the light in the core, an assumption: inside the encircled-flux limits of the 10 Gb/s short-wavelength
        launch (at most 30 % within 4.5 um, at least 86 % within 19 um). None: every mode alike.
    powers : tuple of float, optional
        The power of each group from the lowest, in place of the spot; groups past its end get none.

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    >>> f = GradedIndexFiber.for_wavelength(850e-9)
    >>> round(f.exponent, 3), len(f.groups(850e-9).number), len(f.groups(1060e-9).number)
    (2.029, 18, 14)
    """

    exponent: float
    core_radius_m: float = 25e-6
    numerical_aperture: float = 0.2
    na_wavelength_m: float = 850e-9
    delay_scatter_s_per_m: float = 0.0
    launch_spot_m: float | None = 30e-6
    powers: tuple | None = None

    def __post_init__(self):
        for name in ("exponent", "core_radius_m", "numerical_aperture", "na_wavelength_m") + (() if self.launch_spot_m is None else ("launch_spot_m",)):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a multimode fiber's {name} is finite and above 0, not {v!r}")
        if not (math.isfinite(self.delay_scatter_s_per_m) and self.delay_scatter_s_per_m >= 0):
            raise ValueError(f"a delay scatter is finite and 0 or more, not {self.delay_scatter_s_per_m!r}")
        if self.powers is not None:
            p = tuple(float(x) for x in self.powers)
            if not p or min(p) < 0 or not (0 < sum(p) < math.inf):
                raise ValueError("the groups' powers are 0 or more, with some above 0")
            object.__setattr__(self, "powers", p)
        germania_share(self.numerical_aperture, self.na_wavelength_m)

    @classmethod
    def for_wavelength(cls, wavelength_m: float, **rest) -> "GradedIndexFiber":
        """The fiber whose exponent is the best at ``wavelength_m`` (:func:`optimum_exponent`). ``rest``: the class's other fields."""
        g = optimum_exponent(wavelength_m, numerical_aperture=rest.get("numerical_aperture", cls.numerical_aperture),
                             na_wavelength_m=rest.get("na_wavelength_m", cls.na_wavelength_m))
        return cls(g, **rest)

    @property
    def best_wavelength_m(self) -> float:
        """The wavelength this exponent is the best at (:func:`optimum_exponent`), m: for a fiber made for another, its exponent's error said
        as a wavelength.

        Raises
        ------
        ValueError
            An exponent that is the best at no wavelength from 0.5 to 2 um.

        Examples
        --------
        >>> round(GradedIndexFiber.for_wavelength(850e-9).best_wavelength_m * 1e9, 6)
        850.0
        """
        from scipy.optimize import brentq

        def over(lam):
            return optimum_exponent(lam, numerical_aperture=self.numerical_aperture, na_wavelength_m=self.na_wavelength_m) - float(self.exponent)

        if over(0.5e-6) * over(2e-6) > 0:
            raise ValueError(f"an exponent of {float(self.exponent):.4g} is the best at no wavelength from 0.5 to 2 um")
        return float(brentq(over, 0.5e-6, 2e-6, xtol=1e-18, rtol=1e-14))

    @property
    def germania(self) -> float:
        """The mole fraction of germania at the core's centre."""
        return germania_share(self.numerical_aperture, self.na_wavelength_m)

    def contrast(self, wavelength_m: float) -> float:
        """Delta at a wavelength."""
        return _contrast(wavelength_m, self.germania)[2]

    def _groups(self, wavelength_m: float) -> tuple:
        """mu and B at a wavelength."""
        n1, _, delta, _ = _contrast(wavelength_m, self.germania)
        g = float(self.exponent)
        top = float(self.core_radius_m) * n1 * 2 * math.pi / float(wavelength_m) * math.sqrt(delta * g / (g + 2))
        if top < 1:
            raise ValueError(f"the core holds no group of modes at {float(wavelength_m) * 1e9:g} nm: a single-mode fiber is another model")
        mu = np.arange(1, int(top) + 1, dtype=float)
        return mu, (mu / top) ** (2 * g / (g + 2))

    def _delay(self, level: np.ndarray, wavelength_m: float) -> np.ndarray:
        """tau / L of a group at level B (module notes)."""
        n1, group, delta, slope = _contrast(wavelength_m, self.germania)
        k = 2 * math.pi / float(wavelength_m)
        dp = 2 * k * n1 * group
        dpd = dp * delta - k * n1 * n1 * float(wavelength_m) * slope
        return (dp - 4 / (float(self.exponent) + 2) * dpd * level) / (2 * SPEED_OF_LIGHT_M_S * n1 * k * np.sqrt(1 - 2 * delta * level))

    def groups(self, wavelength_m: float) -> ModeGroups:
        """The mode groups at a wavelength (:class:`ModeGroups`)."""
        mu, level = self._groups(wavelength_m)
        n1, _, delta, _ = _contrast(wavelength_m, self.germania)
        if self.powers is not None:
            p = np.zeros(mu.size)
            p[:min(mu.size, len(self.powers))] = self.powers[:mu.size]
            if not p.sum() > 0:
                raise ValueError("no group that carries power is guided at this wavelength")
        elif self.launch_spot_m is None:
            p = mu.copy()
        else:
            p = mu * np.exp(-2 * level * (2 * float(self.core_radius_m) / float(self.launch_spot_m)) ** 2)
        beta = n1 * 2 * math.pi / float(wavelength_m) * np.sqrt(1 - 2 * delta * level)
        return ModeGroups(mu, level, float(self.core_radius_m) * level ** (1 / float(self.exponent)), beta, self._delay(level, wavelength_m), p / p.sum())

    def group_delays_s_per_m(self, wavelength_m: float) -> np.ndarray:
        """Each group's delay per length less their power-weighted mean, s/m."""
        g = self.groups(wavelength_m)
        return g.delay_s_per_m - g.power @ g.delay_s_per_m

    def rms_delay_s_per_m(self, wavelength_m: float) -> float:
        """The rms width of an impulse's power per length, the groups' spread and the scatter, s/m."""
        g = self.groups(wavelength_m)
        t = g.delay_s_per_m - g.power @ g.delay_s_per_m
        return math.sqrt(float(g.power @ (t * t)) + float(self.delay_scatter_s_per_m) ** 2)

    def encircled_flux(self, radius_m, wavelength_m: float) -> np.ndarray:
        """The share of the light within a radius at the fiber's face: each group fills the disc to its turning radius evenly."""
        g = self.groups(wavelength_m)
        r = np.atleast_1d(np.asarray(radius_m, dtype=float))[:, None]
        out = np.minimum(1.0, (r / g.radius_m) ** 2) @ g.power
        return out if np.ndim(radius_m) else out[0]

    def delay_spread_s_per_m(self, wavelength_m: float, within_m: float = math.inf) -> float:
        """The latest less the earliest delay among the groups that turn back within ``within_m`` of the axis, the scatter left out, s/m."""
        g = self.groups(wavelength_m)
        t = g.delay_s_per_m[g.radius_m <= within_m]
        return float(t.max() - t.min()) if t.size else 0.0

    # ------------------------------------------------------------------ the responses

    def modal_response(self, f_hz, length_m: float, wavelength_m: float) -> np.ndarray:
        """H(f) on the detected power over a length, the mean delay taken out (module notes), 1 at DC."""
        w = 2 * np.pi * np.asarray(f_hz, dtype=float) * float(length_m)
        g = self.groups(wavelength_m)
        t = g.delay_s_per_m - g.power @ g.delay_s_per_m
        return np.exp(-(w * float(self.delay_scatter_s_per_m)) ** 2 / 2) * (np.exp(-1j * w[..., None] * t) @ g.power)

    def modal_bandwidth_hz_m(self, wavelength_m: float) -> float:
        """The -3 dB optical bandwidth, abs(H) = 1/2, times the length, Hz m (1 MHz km is 1e9 Hz m).

        Examples
        --------
        >>> f = GradedIndexFiber.for_wavelength(850e-9).with_bandwidth(4700e9, 850e-9)
        >>> round(f.modal_bandwidth_hz_m(850e-9) / 1e9), round(f.delay_scatter_s_per_m * 1e15, 1)          # MHz km; ps/km
        (4700, 34.5)
        """
        from scipy.optimize import brentq

        rms = self.rms_delay_s_per_m(wavelength_m)
        if rms == 0:
            return math.inf

        def over(f):
            return np.abs(self.modal_response(f, 1.0, wavelength_m)) - 0.5

        step = 0.01 / rms
        start = 0.0
        while start < 100 / rms:
            grid = start + step * np.arange(101)
            below = np.flatnonzero(over(grid) < 0)
            if below.size:
                return float(brentq(lambda f: float(over(np.array([f]))[0]), grid[below[0] - 1], grid[below[0]], rtol=1e-13))
            start = float(grid[-1])
        return math.inf                                                  # one group holds more than half the power

    def with_bandwidth(self, bandwidth_hz_m: float, wavelength_m: float) -> "GradedIndexFiber":
        """This fiber with the scatter that brings its modal bandwidth at ``wavelength_m`` to ``bandwidth_hz_m``: how a grade's
        specified bandwidth becomes the profile's error.

        Raises
        ------
        UnrealizableResponse
            A bandwidth above what the profile gives with no scatter: the exponent, the launch or the contrast must change.
        """
        from scipy.optimize import brentq

        want = float(bandwidth_hz_m)
        if not want > 0:
            raise UnrealizableResponse(f"a bandwidth is above 0, not {bandwidth_hz_m!r}")
        clean = dataclasses.replace(self, delay_scatter_s_per_m=0.0)
        best = clean.modal_bandwidth_hz_m(wavelength_m)
        if want > best:
            raise UnrealizableResponse(f"the profile g = {float(self.exponent):.4g} gives at most {best / 1e9:.4g} MHz km at {float(wavelength_m) * 1e9:g} nm, below "
                                       f"{want / 1e9:.4g}: its exponent is best at another wavelength, or its contrast is too high")
        if want == best:
            return clean
        top = math.sqrt(2 * math.log(2)) / (2 * math.pi * want)             # the scatter that gives it alone: never too little
        size = float(brentq(lambda s: dataclasses.replace(self, delay_scatter_s_per_m=float(s)).modal_bandwidth_hz_m(wavelength_m) - want,
                            0.0 if math.isfinite(best) else top * 1e-6, top * (1 + 1e-9), xtol=top * 1e-13, rtol=1e-13))
        return dataclasses.replace(self, delay_scatter_s_per_m=size)

    def with_bandwidths(self, bandwidth_hz_m: float, wavelength_m: float, second_bandwidth_hz_m: float,
                        second_wavelength_m: float) -> "GradedIndexFiber":
        """This fiber with both its profile's errors set by its modal bandwidth at two wavelengths: the wavelength its exponent is the best
        at (:attr:`best_wavelength_m`), and the scatter. A made fiber's peak lies anywhere from about 800 to 930 nm whatever it was made for,
        and its fall to one side is what tells where.

        Raises
        ------
        UnrealizableResponse
            Two bandwidths no such pair gives with this launch, with the range the second can have.
        """
        from scipy.optimize import brentq

        first, w1, second, w2 = float(bandwidth_hz_m), float(wavelength_m), float(second_bandwidth_hz_m), float(second_wavelength_m)
        kept = {f.name: getattr(self, f.name) for f in dataclasses.fields(self) if f.name not in ("exponent", "delay_scatter_s_per_m")}

        def made(best):
            return GradedIndexFiber.for_wavelength(best, **kept)

        def room(best):
            return made(best).modal_bandwidth_hz_m(w1) - first

        if not (first > 0 and second > 0) or w1 == w2:
            raise UnrealizableResponse("two bandwidths above 0 at two wavelengths fix a profile's errors")
        if room(w1) < 0:
            raise UnrealizableResponse(f"no exponent gives {first / 1e9:.4g} MHz km at {w1 * 1e9:g} nm with this contrast and launch")
        ends = []
        for step in (0.99, 1.01):                                        # how far the peak may stand from w1 with no scatter left
            near, far = w1, w1 * step
            while room(far) > 0:
                near, far = far, far * step
            ends.append(float(brentq(room, *sorted((near, far)), xtol=1e-16)))

        def at_second(best):
            fiber = made(best)
            return (fiber if room(best) <= 0 else fiber.with_bandwidth(first, w1)).modal_bandwidth_hz_m(w2) - second

        lo, hi = at_second(ends[0]), at_second(ends[1])
        if lo * hi > 0:
            raise UnrealizableResponse(f"with {first / 1e9:.4g} MHz km at {w1 * 1e9:g} nm this launch and contrast leave {(min(lo, hi) + second) / 1e9:.4g} to "
                                       f"{(max(lo, hi) + second) / 1e9:.4g} MHz km at {w2 * 1e9:g} nm, not {second / 1e9:.4g}")
        return made(float(brentq(at_second, *ends, xtol=1e-16))).with_bandwidth(first, w1)

    # ------------------------------------------------------------------ a light-emitting diode's light

    def most_launched(self, source_m: float, wavelength_m: float) -> float:
        """The largest share of a Lambertian source's light, ``source_m`` wide, that optics put into the core (module notes): g / (g + 2) (2 a NA / source)^2, at most 1, with NA at ``wavelength_m``. A step index's core would take (2 a NA / source)^2: the graded one's
        acceptance falls to 0 at its edge. A lens takes less where its own aperture is below 1, and a source butted to the core with no lens gives about NA^2.

        Examples
        --------
        >>> f = GradedIndexFiber.for_wavelength(850e-9, launch_spot_m=None)
        >>> [round(f.most_launched(d, 850e-9), 3) for d in (6e-6, 10e-6, 20e-6)]
        [1.0, 0.504, 0.126]
        """
        if not (math.isfinite(source_m) and source_m > 0):
            raise ValueError(f"a source is finite and above 0 wide, not {source_m!r}")
        g = float(self.exponent)
        return min(1.0, g / (g + 2) * (self.aperture(wavelength_m) * 2 * float(self.core_radius_m) / float(source_m)) ** 2)

    def launched_by_lens(self, source_m: float, lens_aperture: float, wavelength_m: float) -> tuple:
        """The share of a Lambertian source's light that one lossless lens of ``lens_aperture`` on the source's side puts into the core, and the magnification that does it best: ``(share, magnification)``.

        A lens takes lens_aperture^2 of the light. Magnified m times, the source's image is m wider and its angles m narrower, and the core takes at each radius what is within its aperture there. A small enough source loses nothing more: one up to a NA / lens_aperture wide, a the core's radius, for g = 2.

        Raises
        ------
        ValueError
            A source or a lens out of its range.

        Examples
        --------
        >>> f = GradedIndexFiber(2.0, launch_spot_m=None)
        >>> [round(-10 * math.log10(f.launched_by_lens(d, 0.4, 850e-9)[0]), 2) for d in (4e-6, 12e-6, 25e-6)]                       # dB: 7.96 at the lens alone
        [7.96, 7.96, 10.97]
        """
        from scipy.optimize import minimize_scalar

        lens, na, a, g = float(lens_aperture), self.aperture(wavelength_m), float(self.core_radius_m), float(self.exponent)
        if not (math.isfinite(source_m) and source_m > 0 and 0 < lens <= 1):
            raise ValueError(f"a source is finite and above 0 wide and a lens's aperture above 0 and at most 1, not {source_m!r} and {lens_aperture!r}")
        b = float(source_m) / 2

        def share(m):
            top = min(m * b, a)
            u = 1 - (lens / (m * na)) ** 2                                      # within r / a = u^(1 / g) the core holds every angle the lens sends
            flat = min(top, a * u ** (1 / g)) if u > 0 else 0.0
            rest = (top ** 2 - flat ** 2) - 2 / (g + 2) * (top ** (g + 2) - flat ** (g + 2)) / a ** g
            return (lens ** 2 * flat ** 2 + (m * na) ** 2 * rest) / (m * b) ** 2

        grid = np.geomspace(0.1 * lens / na, 10 * max(lens / na, a / b), 400)
        k = int(np.argmax([share(m) for m in grid]))
        best = minimize_scalar(lambda x: -share(math.exp(x)), bounds=(math.log(grid[max(k - 1, 0)]), math.log(grid[min(k + 1, grid.size - 1)])), method="bounded", options={"xatol": 1e-10})
        return float(-best.fun), float(math.exp(best.x))

    def aperture(self, wavelength_m: float) -> float:
        """The numerical aperture at the core's centre at a wavelength: the glasses' own, ``numerical_aperture`` at ``na_wavelength_m``."""
        n1, _, delta, _ = _contrast(wavelength_m, self.germania)
        return n1 * math.sqrt(2 * delta)

    def wide_delays(self, wavelength_m: float, width_m: float) -> tuple:
        """A wide spectrum's delays about their mean, s/m, and their shares: every colour of a Gaussian of full width ``width_m`` with the glass's own delay there, in each of the groups the core holds at that colour (module notes)."""
        w0, width = float(wavelength_m), float(width_m)
        if not (width >= 0 and w0 > _SPAN * width):
            raise ValueError(f"a spectrum's width_m is 0 or more and far below its wavelength, not {width_m!r}")
        x = np.linspace(-_SPAN, _SPAN, _COLOURS) if width else np.zeros(1)
        shares = np.exp(-4 * math.log(2) * x * x)
        got = [(s, self.groups(w0 + y * width)) for y, s in zip(x, shares / shares.sum())]
        t, p = np.concatenate([g.delay_s_per_m for _, g in got]), np.concatenate([s * g.power for s, g in got])
        return t - p @ t, p

    def wide_response(self, f_hz, length_m: float, wavelength_m: float, width_m: float) -> np.ndarray:
        """H(f) on the power of a wide spectrum over a length, 1 at DC, its mean delay taken out."""
        t, p = self.wide_delays(wavelength_m, width_m)
        w = 2 * np.pi * np.asarray(f_hz, dtype=float) * float(length_m)
        return np.exp(-(w * float(self.delay_scatter_s_per_m)) ** 2 / 2) * (np.exp(-1j * w[..., None] * t) @ p)

    def wide_bandwidth_hz(self, length_m: float, wavelength_m: float, width_m: float) -> float:
        """Where :meth:`wide_response` halves, Hz.

        Examples
        --------
        >>> f = GradedIndexFiber.for_wavelength(850e-9, launch_spot_m=None)
        >>> round(f.wide_bandwidth_hz(10.0, 430e-9, 20e-9) / 1e9, 2), round(f.modal_bandwidth_hz_m(430e-9) / 1e10, 1)      # GHz over 10 m: 20 nm of blue light, and its modes alone
        (2.27, 19.5)
        """
        from scipy.optimize import brentq

        t, p = self.wide_delays(wavelength_m, width_m)
        rms = math.sqrt(float(p @ (t * t)) + float(self.delay_scatter_s_per_m) ** 2) * float(length_m)
        if rms == 0:
            return math.inf
        f = np.linspace(0.0, 1.0 / rms, 401)
        k = int(np.flatnonzero(np.abs(self.wide_response(f, length_m, wavelength_m, width_m)) < 0.5)[0])
        return float(brentq(lambda x: abs(complex(self.wide_response(np.array([x]), length_m, wavelength_m, width_m)[0])) - 0.5, f[k - 1], f[k], rtol=1e-12))

    def wide_fir(self, length_m: float, wavelength_m: float, width_m: float, dt_s: float) -> tuple:
        """The spread as taps on the power, ``(taps, delay_samples)`` (:func:`delays_fir`): each 0 or more, summing to 1."""
        t, p = self.wide_delays(wavelength_m, width_m)
        return delays_fir(t * float(length_m), p, dt_s, scatter_s=float(self.delay_scatter_s_per_m) * float(length_m))

    def chromatic_dispersion(self, wavelength_m: float) -> tuple:
        """D in ps/(nm km) and its slope S in ps/(nm^2 km): how the groups' mean delay moves with the wavelength, each group at its own level."""
        mu, level = self._groups(wavelength_m)
        p = self.groups(wavelength_m).power
        h = 0.5e-9

        def mean(lam):
            top = mu[-1] / self._groups(wavelength_m)[1][-1] ** ((float(self.exponent) + 2) / (2 * float(self.exponent)))
            n1, _, delta, _ = _contrast(lam, self.germania)
            n0, _, d0, _ = _contrast(wavelength_m, self.germania)
            moved = top * (n1 / lam * math.sqrt(delta)) / (n0 / float(wavelength_m) * math.sqrt(d0))          # M follows the wavelength
            g = float(self.exponent)
            return float(p @ self._delay((mu / moved) ** (2 * g / (g + 2)), lam))

        lam = float(wavelength_m)
        lo, mid, hi = mean(lam - h), mean(lam), mean(lam + h)
        return (hi - lo) / (2 * h) * 1e6, (hi - 2 * mid + lo) / (h * h) * 1e-3

    def figures(self, wavelength_m: float) -> tuple:
        """``((name, value, unit), ...)`` at a wavelength."""
        g = self.groups(wavelength_m)
        d, s = self.chromatic_dispersion(wavelength_m)
        return (("exponent", float(self.exponent), ""), ("best_wavelength", self.best_wavelength_m, "m"), ("contrast", self.contrast(wavelength_m), ""), ("germania", self.germania, "mole fraction"),
                ("groups", float(g.number.size), ""), ("modal_bandwidth", self.modal_bandwidth_hz_m(wavelength_m), "Hz m"),
                ("rms_delay", self.rms_delay_s_per_m(wavelength_m), "s/m"), ("delay_scatter", float(self.delay_scatter_s_per_m), "s/m"),
                ("dispersion", d, "ps/(nm km)"), ("dispersion_slope", s, "ps/(nm^2 km)"))


def delays_fir(delays_s, powers, dt_s: float, *, scatter_s: float = 0.0) -> tuple:
    """Delays as an FIR on a sample grid, no tap below 0: ``(taps, delay_samples)``, time 0 at tap ``delay_samples``.

    Each delay, spread as a Gaussian of rms ``scatter_s``, is shared between the samples about it by linear interpolation, so the taps sum
    to the powers' sum, their mean delay is the delays' own, and a power that goes in at 0 or more comes out so. The interpolation costs
    a tone of frequency f at most (pi f dt)^2 / 2 of its size.

    Examples
    --------
    >>> taps, at = delays_fir([-0.25e-12, 1e-12], [0.5, 0.5], 1e-12)
    >>> taps.round(12).tolist(), at
    ([0.125, 0.375, 0.5], 1)
    """
    from scipy.special import ndtr

    t, p, dt, s = np.asarray(delays_s, dtype=float), np.asarray(powers, dtype=float), float(dt_s), float(scatter_s)
    first = math.floor((t.min() - 6 * s) / dt - 1e-9)
    last = max(math.ceil((t.max() + 6 * s) / dt + 1e-9), first)
    first = min(first, 0)
    last = max(last, 0)
    x = (np.arange(first - 1, last + 2) * dt)[:, None]
    if s > 0:
        z = (t - x) / s
        over = s * np.exp(-z * z / 2) / math.sqrt(2 * math.pi) + (t - x) * ndtr(z)             # E[(T - x)+]
    else:
        over = np.maximum(t - x, 0.0)
    taps = np.maximum(((over[:-2] - 2 * over[1:-1] + over[2:]) / dt) @ p, 0.0)
    keep = np.flatnonzero(taps > 1e-15 * taps.max())
    lo, hi = min(int(keep[0]), -first), max(int(keep[-1]), -first)
    taps = taps[lo:hi + 1]
    return taps * (p.sum() / taps.sum()), -first - lo
