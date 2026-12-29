"""An imaging fiber's core for wide spontaneous light: how its glass and its angles spread a pulse of power.

An imaging fiber is a bundle of thousands of step-index cores a few micrometres wide; a micro-LED's light fills some of them. The light is some 20 nm wide in very many modes with no phase between them, so nothing beats:
every wavelength and every angle carries its own share of the power with its own delay, and the shares add. A power x(t) leaves as Sum_k w_k x(t - tau_k L), and its response is

.. code-block:: text

    H(f) = Int s(l) e^{-j 2 pi f L (N(l) - N_0) / c} dl  *  Int_0^1 e^{-j 2 pi f L N_0 / c (1 / sqrt(1 - x U) - 1)} dx,         N_0 = N(l_0).

**The glass** (the first integral). s is the light's spectrum in wavelength, a Gaussian of the full width given, and N the glass's group index by Sellmeier's law
(:func:`~linkelf.core.signal.optical.multimode.doped_silica_group_index`). Silica at 430 nm has D = -900 ps/(nm km), fifty times what it has at 1550 nm, and D itself changes by a sixth over the 20 nm: the whole curve N(l) is kept. What lies beyond D is
still worth little: 2 % of the rms delay, and 0.7 dB where the response is 24 dB down.

**The angles** (the second). By ray optics a ray at an angle t in the core takes 1 / cos t times the axis's time. Light that fills an aperture evenly over the solid angle has its power even in sin^2 t, from 0 to
U = (light_aperture / n)^2. That is a large spread: 5 ps a metre at an aperture of 0.07, 180 ps a metre at 0.4. No source here prints what its light fills, so ``light_aperture`` is 0 unless given, all angles together, and
:meth:`StepCore.with_bandwidth` gives the aperture a measured bandwidth leaves room for.

**The launch.** No lens makes light brighter. A diode that shines alike in all directions (Lambert's law) gives a cone of aperture A the share A^2 of its light, and a lens that spreads its face, D_s wide, over a channel D_c wide trades area for angle one for one, so
at most (A D_c / D_s)^2 of the light reaches the channel within A. A channel wider than a core is the bundle's cores side by side, each filled alike, with cladding between them, and what falls on the cladding is lost: the share the cores take is that times their ``fill``, the part of the
channel's face that is core (:func:`most_launched`). A loss that is stated therefore needs an aperture, 10^(-loss / 20) / sqrt(fill) D_s / D_c or more (:func:`least_aperture`), and that aperture has its spread of delays: light saved at the launch is paid for in the fiber. The fill is asked
for wherever it enters: 1 is one core over the whole channel, and no bundle. A silica bundle's is 0.2 to 0.4 (:func:`bundle_fill`); only a lens on every core could gather what falls between them.

**The glass follows from the aperture it must hold**, too: :meth:`StepCore.for_aperture` is a core of silica with the germania that gives a numerical aperture over a silica cladding, 20 to 30 mole per cent at 0.3 to 0.38, whose dispersion is a fifth to a third above silica's. A cladding doped down
with fluorine holds some of it without.

Not modelled: light that crosses from core to core or from angle to angle on the way (which makes the angles' spread grow more slowly than the length), cores of different sizes, the steep angles' higher loss, the loss's own colour, the cladding's share of the light.

Published fibers: B. Pezeshki et al., paper F3A.1, OFC 2021, and B. Pezeshki, CS MANTECH 2022; S. N. Richards et al., arXiv:1701.03760 (2017); G. Weinberg et al., arXiv:2402.00148 (2024).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.multimode import delays_fir, doped_silica_group_index, doped_silica_index, germania_share

__all__ = ["StepCore", "bundle_fill", "most_launched", "least_aperture"]

_COLOURS, _ANGLES = 401, 64
_SPAN = 2.0                                                    # full widths to either side: 1.5e-5 of the peak


def bundle_fill(cores: float, core_m: float, bundle_m: float) -> float:
    """The part of a round bundle's face that is core: the cores' areas over the bundle's.

    Examples
    --------
    >>> round(bundle_fill(5000, 4e-6, 0.5e-3), 2)                                     # the imaging fiber of the first published micro-LED links
    0.32
    """
    fill = float(cores) * (float(core_m) / float(bundle_m)) ** 2
    if not 0 < fill <= 1:
        raise ValueError(f"{cores:g} cores of {core_m * 1e6:.3g} um fill {fill:.3g} of a bundle {bundle_m * 1e6:.3g} um wide: above 0 and at most 1")
    return fill


def _launch(source_m, spot_m, fill) -> float:
    if not (source_m > 0 and spot_m > 0 and math.isfinite(source_m) and math.isfinite(spot_m)):
        raise ValueError(f"a source and a channel are finite and above 0 wide, not {source_m!r} and {spot_m!r}")
    if not 0 < fill <= 1:
        raise ValueError(f"fill is the part of the channel's face that is core, above 0 and at most 1, not {fill!r}")
    return float(spot_m) / float(source_m)


def most_launched(source_m: float, spot_m: float, aperture: float, *, fill: float) -> float:
    """The largest share of a Lambertian source's light, ``source_m`` wide, that a lens puts into the cores of a channel ``spot_m`` wide within an aperture: fill (aperture spot / source)^2, at most ``fill`` (module notes).

    Parameters
    ----------
    source_m, spot_m, aperture : float
    fill : float
        The part of the channel's face that is core (:func:`bundle_fill`); 1 for one core as wide as the channel.

    Examples
    --------
    >>> round(10 * math.log10(most_launched(5e-6, 4e-6, 0.39, fill=1.0)), 1)          # dB: a 5 um diode into one 4 um core
    -10.1
    """
    if not 0 <= aperture <= 1:
        raise ValueError(f"an aperture is a sine, 0 to 1, not {aperture!r}")
    return float(fill) * min(1.0, (aperture * _launch(source_m, spot_m, fill)) ** 2)


def least_aperture(source_m: float, spot_m: float, loss_db: float, *, fill: float) -> float:
    """The least aperture through which a launch can lose no more than ``loss_db`` into a channel whose cores are ``fill`` of its face.

    Raises
    ------
    UnrealizableResponse
        A loss no aperture allows: less than the cladding between the cores alone takes, or a channel too small for the source.

    Examples
    --------
    >>> [round(least_aperture(5e-6, 15e-6, 9.0, fill=x), 3) for x in (1.0, 0.32)]
    [0.118, 0.209]
    """
    wider = _launch(source_m, spot_m, fill)
    into = 10 ** (-float(loss_db) / 10) / float(fill)                           # of what falls on the cores, all told
    a = math.sqrt(into) / wider
    if into > 1 + 1e-12 or a > 1:
        raise UnrealizableResponse(f"a source {source_m * 1e6:.3g} um wide cannot put its light into a channel of {spot_m * 1e6:.3g} um, {fill:.3g} of it core, with {loss_db:.3g} dB lost: at every angle the channel takes, the least is "
                                   f"{-10 * math.log10(most_launched(source_m, spot_m, 1.0, fill=fill)):.3g} dB")
    return a


@dataclass(frozen=True)
class StepCore:
    """A step-index core of an imaging fiber, and how the light fills it (module notes).

    Parameters
    ----------
    diameter_m : float, default 4e-6
        The core's; it sets how many modes it holds (:meth:`modes`), and nothing of the delays.
    light_aperture : float, default 0
        The sine of the half angle, in air, the light in the core fills evenly. 0: no spread of angles.
    germania : float, default 0
        The core's mole fraction of GeO2, which raises its dispersion: by a fifth at 0.2.

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    >>> core = StepCore()
    >>> round(core.dispersion_ps_per_nm_km(430e-9))
    -896
    >>> [round(core.bandwidth_hz(m, 430e-9, 20e-9) / 1e9, 2) for m in (3, 10, 30)]                  # GHz: 20 nm of light
    [8.21, 2.46, 0.82]
    """

    diameter_m: float = 4e-6
    light_aperture: float = 0.0
    germania: float = 0.0

    def __post_init__(self):
        if not (math.isfinite(self.diameter_m) and self.diameter_m > 0):
            raise ValueError(f"a core's diameter_m is finite and above 0, not {self.diameter_m!r}")
        if not 0 <= self.light_aperture < 1:
            raise ValueError(f"light_aperture is a sine, 0 or more and below 1, not {self.light_aperture!r}")
        if not 0 <= self.germania <= 0.5:
            raise ValueError(f"germania is a mole fraction, 0 to 0.5, not {self.germania!r}")

    @classmethod
    def for_aperture(cls, numerical_aperture: float, *, wavelength_m: float = 430e-9, **rest) -> "StepCore":
        """The core whose germania gives ``numerical_aperture`` over a silica cladding at a wavelength (:func:`~linkelf.core.signal.optical.multimode.germania_share`). ``rest``: the class's other fields.

        Examples
        --------
        >>> [round(StepCore.for_aperture(a).dispersion_ps_per_nm_km(430e-9), -1) for a in (0.2, 0.3, 0.38)]
        [-980.0, -1080.0, -1210.0]
        """
        return cls(germania=germania_share(numerical_aperture, wavelength_m), **rest)

    def dispersion_ps_per_nm_km(self, wavelength_m: float) -> float:
        """D of the glass at a wavelength."""
        h = 0.1e-9
        return (doped_silica_group_index(wavelength_m + h, self.germania) - doped_silica_group_index(wavelength_m - h, self.germania)) / (2 * h) / SPEED_OF_LIGHT_M_S * 1e6

    def modes(self, wavelength_m: float) -> float:
        """The modes the light fills, both polarizations, at least 2."""
        return max((math.pi * self.diameter_m * self.light_aperture / wavelength_m) ** 2 / 2, 2.0)

    def _colours(self, wavelength_m: float, width_m: float) -> tuple:
        """The colours' delays about their mean, s/m, and their shares."""
        if not (width_m >= 0 and wavelength_m > _SPAN * width_m):
            raise ValueError(f"a spectrum's width_m is 0 or more and far below its wavelength, not {width_m!r}")
        if width_m == 0:
            return np.zeros(1), np.ones(1)
        x = np.linspace(-_SPAN, _SPAN, _COLOURS)
        w = np.exp(-4 * math.log(2) * x * x)
        w /= w.sum()
        t = np.array([doped_silica_group_index(wavelength_m + y * width_m, self.germania) for y in x]) / SPEED_OF_LIGHT_M_S
        return t - w @ t, w

    def _angles(self, wavelength_m: float) -> tuple:
        """The angles' delays behind the axis's, about their mean, s/m, and their shares."""
        if self.light_aperture == 0:
            return np.zeros(1), np.ones(1)
        nodes, w = np.polynomial.legendre.leggauss(_ANGLES)
        u = (self.light_aperture / doped_silica_index(wavelength_m, self.germania)) ** 2 * (nodes + 1) / 2
        t = doped_silica_group_index(wavelength_m, self.germania) / SPEED_OF_LIGHT_M_S * np.expm1(-0.5 * np.log1p(-u))
        return t - (w / 2) @ t, w / 2

    def response(self, f_hz, length_m: float, wavelength_m: float, width_m: float) -> np.ndarray:
        """H(f) on the power over a length, 1 at DC, its mean delay taken out (module notes)."""
        a = -2j * np.pi * np.asarray(f_hz, dtype=float)[..., None] * float(length_m)
        (t, w), (s, v) = self._colours(wavelength_m, width_m), self._angles(wavelength_m)
        return (np.exp(a * t) @ w) * (np.exp(a * s) @ v)

    def rms_delay_s_per_m(self, wavelength_m: float, width_m: float) -> float:
        """The rms width of an impulse per length, both spreads, s/m."""
        return math.sqrt(sum(float(w @ (t * t)) for t, w in (self._colours(wavelength_m, width_m), self._angles(wavelength_m))))

    def bandwidth_hz(self, length_m: float, wavelength_m: float, width_m: float, *, electrical: bool = False) -> float:
        """The -3 dB bandwidth of the power over a length, Hz: where it halves, or falls to its root, -3 dB at 20 log10 (``electrical``); inf with nothing to spread it."""
        from scipy.optimize import brentq

        rms = self.rms_delay_s_per_m(wavelength_m, width_m) * float(length_m)
        if rms == 0:
            return math.inf
        level = math.sqrt(0.5) if electrical else 0.5

        def over(f):
            return abs(complex(self.response(np.array([f]), length_m, wavelength_m, width_m)[0])) - level

        f = np.linspace(0.0, 1.0 / rms, 401)
        k = int(np.flatnonzero(np.abs(self.response(f, length_m, wavelength_m, width_m)) < level)[0])
        return float(brentq(over, f[k - 1], f[k], rtol=1e-12))

    def with_bandwidth(self, bandwidth_hz: float, length_m: float, wavelength_m: float, width_m: float) -> "StepCore":
        """This core with the ``light_aperture`` that leaves it a bandwidth over a length.

        Raises
        ------
        UnrealizableResponse
            More than the glass alone gives, or less than light at every angle up to 0.9.
        """
        from scipy.optimize import brentq

        def at(aperture):
            return dataclasses.replace(self, light_aperture=aperture).bandwidth_hz(length_m, wavelength_m, width_m)

        best, least = at(0.0), at(0.9)
        if not least <= bandwidth_hz <= best:
            raise UnrealizableResponse(f"{length_m:g} m of this glass gives {width_m * 1e9:g} nm of light {least / 1e9:.4g} to {best / 1e9:.4g} GHz, by the angles it fills, not {bandwidth_hz / 1e9:.4g}")
        return self if bandwidth_hz == best and self.light_aperture == 0 else dataclasses.replace(self, light_aperture=float(brentq(lambda a: at(a) - bandwidth_hz, 0.0, 0.9, xtol=1e-14)))

    def fir(self, length_m: float, wavelength_m: float, width_m: float, dt_s: float) -> tuple:
        """The spread as taps on the power, ``(taps, delay_samples)`` (:func:`~linkelf.core.signal.optical.multimode.delays_fir`): each 0 or more, summing to 1."""
        (t, w), (s, v) = self._colours(wavelength_m, width_m), self._angles(wavelength_m)
        return delays_fir((t[:, None] + s).ravel() * float(length_m), (w[:, None] * v).ravel(), dt_s)

    def figures(self, length_m: float, wavelength_m: float, width_m: float) -> tuple:
        """``((name, value, unit), ...)`` over a length."""
        glass = dataclasses.replace(self, light_aperture=0.0)
        return (("dispersion", self.dispersion_ps_per_nm_km(wavelength_m), "ps/(nm km)"), ("modes", self.modes(wavelength_m), ""),
                ("rms_delay", self.rms_delay_s_per_m(wavelength_m, width_m) * length_m, "s"), ("rms_delay_of_the_glass", glass.rms_delay_s_per_m(wavelength_m, width_m) * length_m, "s"),
                ("bandwidth", self.bandwidth_hz(length_m, wavelength_m, width_m), "Hz"))
