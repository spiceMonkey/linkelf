"""A lateral p-i-n photodiode in silicon for blue light, as a device: its fingers, its layer and its bias give its responsivity, capacitance, transit response and dark current.

Silicon takes blue light in a fraction of a micrometre, so a standard process's own surface is a photodiode: thin p and n fingers side by side, the light absorbed between them, the carriers drifting along the surface from finger to finger. The sibling whose
light crosses the junction, :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`, ties the light it takes, its capacitance and its carriers' path to one thickness; here the three part. The depth takes the light, the gap between the fingers sets the path, and
the capacitance is that of thin lines side by side, a tenth of a plate's. :class:`LateralPin` holds the geometry and these laws:

- **Responsivity.** eta (q lambda / h c) times the light absorbed times the share of the area that collects, the gaps' and ``finger_collection`` of the fingers'. The light absorbed is a stack of films' at normal incidence (:func:`film_absorption`): a thin layer over a buried
  oxide is a cavity, and takes more or less than its thickness alone would, by the colour; it is averaged over the light's spectrum. A layer of no given depth is the substrate itself, and takes all that enters.
- **Capacitance.** Of lines that alternate in sign on a surface, by conformal mapping: per length and period of two fingers eps_0 (eps_above + eps_below) K(k) / K'(k), k = sin(pi / 2 * finger / pitch), and in a thin layer the plates' own beside it, eps_0 eps_Si depth / gap a gap.
- **Transit.** Between two fingers the field is taken even, (V + V_bi) / gap, and the light too, so each carrier is born anywhere in the gap alike: :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`'s law with no slope to the absorption. The carriers' velocities follow
  the field (:func:`silicon_drift_m_per_s`), which a low bias leaves far from saturation.

Not modelled: the field's fall with the depth and round the fingers, carriers from under the fingers beyond the share given, a gap the bias does not deplete (refused, as the sibling's), the steps between films, light at an angle, avalanche gain.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C
from linkelf.core.signal.optical.photodetector import UNIFORM_TRANSIT_F3DB_TAU, quantum_responsivity_a_per_w, rc_response
from linkelf.core.signal.optical.pin_photodiode import _drift, _f3db
from linkelf.core.signal.optical.waveguide_photodiode import EPSILON_0

__all__ = ["SILICON_INDEX", "silicon_index", "silicon_drift_m_per_s", "film_absorption", "finger_capacitance_f_per_m", "LateralPin"]

#: silicon's index n + j k by the wavelength in nm at 300 K: M. A. Green and M. J. Keevers, Prog. Photovolt. 3, 189 (1995)
SILICON_INDEX = {390: 5.976 + 0.465j, 400: 5.587 + 0.303j, 410: 5.305 + 0.220j, 420: 5.091 + 0.167j, 430: 4.925 + 0.134j, 440: 4.793 + 0.109j, 450: 4.676 + 0.091j, 460: 4.577 + 0.077j,
                 470: 4.491 + 0.064j}
_SILICON_EPS_R = 11.7
_OXIDE_N, _OXIDE_EPS_R = 1.468, 3.9


def silicon_index(wavelength_m: float) -> complex:
    """n + j k of silicon, 390 to 470 nm, by a straight line between :data:`SILICON_INDEX`'s points; its absorption is 4 pi k / lambda.

    Examples
    --------
    >>> n = silicon_index(420e-9)
    >>> round(420e-9 / (4 * math.pi * n.imag) * 1e6, 2)                      # um: how deep blue light goes
    0.2
    """
    nm = float(wavelength_m) * 1e9
    at = list(SILICON_INDEX)
    if not at[0] <= nm <= at[-1]:
        raise ValueError(f"silicon's index is held from {at[0]} to {at[-1]} nm, not at {nm:g}")
    return complex(np.interp(nm, at, [SILICON_INDEX[x].real for x in at]), np.interp(nm, at, [SILICON_INDEX[x].imag for x in at]))


def silicon_drift_m_per_s(field_v_per_m: float) -> tuple:
    """The (electrons', holes') drift velocity in lightly doped silicon at 300 K: v_m (E / E_c) / (1 + (E / E_c)^b)^(1 / b) (C. Jacoboni, C. Canali, G. Ottaviani, A. Alberigi Quaranta, Solid-State Electron. 20, 77 (1977)).

    Examples
    --------
    >>> [round(v / 1e4, 1) for v in silicon_drift_m_per_s(1.5e6)]            # 15 kV/cm: 1e4 m/s is 1e6 cm/s
    [7.8, 4.3]
    """
    e = float(field_v_per_m)
    if not e >= 0:
        raise ValueError(f"a field is 0 or more, not {field_v_per_m!r}")
    return tuple(v * (e / c) / (1 + (e / c) ** b) ** (1 / b) for v, c, b in ((1.07e5, 6.98e5, 1.11), (8.34e4, 1.80e6, 1.21)))


def film_absorption(wavelength_m: float, layer_m: float, *, above=(), below=((_OXIDE_N, 400e-9),), substrate: complex | None = None) -> float:
    """The share of light at normal incidence that a silicon layer absorbs among films, by the films' own matrices.

    Parameters
    ----------
    wavelength_m, layer_m : float
    above, below : sequence of (index, thickness)
        The films over it, the outermost first, and under it, the uppermost first; air over all.
    substrate : complex, optional
        Under all, thick; None: silicon.

    Examples
    --------
    >>> round(film_absorption(420e-9, 130e-9), 2)
    0.31
    """
    si = silicon_index(wavelength_m)
    films = [(complex(n).conjugate(), float(d)) for n, d in (*above, (si, layer_m), *below)]                 # time as e^{+j w t}: a passive film is n - j k
    end = (si if substrate is None else complex(substrate)).conjugate()
    # the fields E and H at the substrate's top, for one unit there, brought up film by film; the power into each face is Re(E H*)
    e, h, flow = 1.0 + 0j, end, []
    flow.append((e * h.conjugate()).real)
    for n, d in reversed(films):
        phase = 2 * math.pi * n * d / wavelength_m
        c, s = np.cos(phase), np.sin(phase)
        e, h = c * e + 1j * s / n * h, 1j * n * s * e + c * h
        flow.append((e * np.conj(h)).real)
    into = abs(e + h) ** 2 / 4                                                 # the wave coming in from air
    k = len(films) - len(above)                                                # the layer's upper face
    return float((flow[k] - flow[k - 1]) / into)


def finger_capacitance_f_per_m(finger_m: float, gap_m: float, eps_above: float, eps_below: float) -> float:
    """The capacitance per length of one period, two fingers of opposite sign, of many alternate fingers between two media (conformal mapping): eps_0 (eps_above + eps_below) K(k) / K'(k).

    Examples
    --------
    >>> round(finger_capacitance_f_per_m(1e-6, 1e-6, 1.0, 1.0) * 1e12, 2)    # as wide as their gaps: eps_0 times the two media's sum
    17.71
    """
    from scipy.special import ellipk

    if not (finger_m > 0 and gap_m > 0):
        raise ValueError("fingers and gaps are above 0 wide")
    m = math.sin(math.pi / 2 * finger_m / (finger_m + gap_m)) ** 2
    return EPSILON_0 * (eps_above + eps_below) * float(ellipk(m) / ellipk(1 - m))


@dataclass(frozen=True)
class LateralPin:
    """A lateral p-i-n photodiode of silicon fingers (module notes).

    Parameters
    ----------
    area_m2 : float
        The lit area, fingers and gaps.
    gap_m : float, default 2.5e-6
        The undoped silicon between two fingers.
    finger_m : float, default 1e-6
        A finger's width.
    layer_m : float or None, default None
        The silicon's thickness over a buried oxide; None: the substrate itself, which takes all the light that enters.
    oxide_m : float, default 400e-9
        The buried oxide's thickness, under a ``layer_m``.
    cover : tuple of (index, thickness), default ()
        Films over the silicon, the outermost first; none: bare.
    wavelength_m, width_m : float, default 430e-9 and 20e-9
        The light's middle and full width, over which the absorption is averaged; 0 wide: one colour.
    finger_collection : float, default 0
        The share of the carriers born under the fingers that is collected in time.
    quantum_efficiency : float, default 1
        Carriers collected per photon absorbed in the gaps.
    bias_v, built_in_v : float, default 3 and 0.8
    background_per_m3 : float, default 5e20
        The undoped silicon's residual doping (5e14 per cm^3, assumed: a standard process's 1e15 takes 4 V across 2.5 um).
    cover_eps_r : float, default 3.9
        Of what lies over the fingers, for their capacitance: an oxide.
    c_contact_f, r_s_ohm, dark_a_per_m2 : float, default 0
        The wiring's capacitance beside the fingers, the series resistance, the dark current per area.

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    >>> d = LateralPin(math.pi * 7.5e-6 ** 2)                                 # 15 um across, in the substrate
    >>> round(d.c_junction_f * 1e15, 1), round(d.transit_hz / 1e9, 1), round(d.responsivity_a_per_w, 2)
    (2.5, 11.4, 0.14)
    """

    area_m2: float
    gap_m: float = 2.5e-6
    finger_m: float = 1e-6
    layer_m: float | None = None
    oxide_m: float = 400e-9
    cover: tuple = ()
    wavelength_m: float = 430e-9
    width_m: float = 20e-9
    finger_collection: float = 0.0
    quantum_efficiency: float = 1.0
    bias_v: float = 3.0
    built_in_v: float = 0.8
    background_per_m3: float = 5e20
    cover_eps_r: float = _OXIDE_EPS_R
    c_contact_f: float = 0.0
    r_s_ohm: float = 0.0
    dark_a_per_m2: float = 0.0

    def __post_init__(self):
        for name in ("area_m2", "gap_m", "finger_m", "oxide_m", "wavelength_m", "background_per_m3", "cover_eps_r") + (() if self.layer_m is None else ("layer_m",)):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a lateral photodiode's {name} is finite and above 0, not {v!r}")
        for name in ("width_m", "bias_v", "built_in_v", "c_contact_f", "r_s_ohm", "dark_a_per_m2"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"a lateral photodiode's {name} is finite and 0 or more, not {v!r}")
        if not (0 <= self.finger_collection <= 1 and 0 < self.quantum_efficiency <= 1):
            raise ValueError("finger_collection is in [0, 1] and quantum_efficiency in (0, 1]")
        object.__setattr__(self, "cover", tuple((complex(n), float(d)) for n, d in self.cover))

    # ------------------------------------------------------------------ the light

    @property
    def absorbed_fraction(self) -> float:
        """The light the silicon takes, of the light on it, averaged over the spectrum."""
        x = np.linspace(-1.5, 1.5, 31) if self.width_m else np.zeros(1)
        w = np.exp(-4 * math.log(2) * x * x)
        return float(w @ [self._absorbed_at(self.wavelength_m + y * self.width_m) for y in x] / w.sum())

    def _absorbed_at(self, lam: float) -> float:
        if self.layer_m is not None:
            return film_absorption(lam, self.layer_m, above=self.cover, below=((_OXIDE_N, self.oxide_m),))
        si = silicon_index(lam)                                                 # deep enough to take it all: 20 absorption lengths of it
        return film_absorption(lam, 20 * lam / (4 * math.pi * si.imag), above=self.cover, below=())

    @property
    def collected_share(self) -> float:
        """The share of the area whose carriers count: the gaps', and ``finger_collection`` of the fingers'."""
        return (self.gap_m + self.finger_collection * self.finger_m) / (self.gap_m + self.finger_m)

    @property
    def external_efficiency(self) -> float:
        """Electrons out per photon on it."""
        return self.quantum_efficiency * self.absorbed_fraction * self.collected_share

    @property
    def responsivity_a_per_w(self) -> float:
        return float(quantum_responsivity_a_per_w(self.external_efficiency, self.wavelength_m))

    # ------------------------------------------------------------------ the junction

    @property
    def gaps_length_m(self) -> float:
        """The length of all the gaps, m: the area over the pitch."""
        return self.area_m2 / (self.gap_m + self.finger_m)

    @property
    def c_junction_f(self) -> float:
        """The fingers' capacitance, F."""
        below = _SILICON_EPS_R if self.layer_m is None else _OXIDE_EPS_R
        c = finger_capacitance_f_per_m(self.finger_m, self.gap_m, self.cover_eps_r, below) / 2                    # a gap's: half a period
        if self.layer_m is not None:
            c += EPSILON_0 * _SILICON_EPS_R * self.layer_m / self.gap_m
        return c * self.gaps_length_m

    @property
    def c_pd_f(self) -> float:
        """The fingers' and the wiring's, F; no pad."""
        return self.c_junction_f + self.c_contact_f

    @property
    def dark_current_a(self) -> float:
        return self.dark_a_per_m2 * self.area_m2

    @property
    def field_v_per_m(self) -> float:
        """The mean field between two fingers."""
        return (self.bias_v + self.built_in_v) / self.gap_m

    @property
    def punch_through_v(self) -> float:
        """The reverse bias that depletes a gap, V."""
        return max(0.0, ELEMENTARY_CHARGE_C * self.background_per_m3 * self.gap_m ** 2 / (2 * EPSILON_0 * _SILICON_EPS_R) - self.built_in_v)

    @property
    def depleted(self) -> bool:
        return self.bias_v >= self.punch_through_v

    # ------------------------------------------------------------------ the carriers

    def transit(self, f_hz) -> np.ndarray:
        """The carriers' transit response, complex, 1 at DC.

        Raises
        ------
        UnrealizableResponse
            A gap the bias does not deplete.
        """
        if not self.depleted:
            raise UnrealizableResponse(f"{self.bias_v:g} V does not deplete a gap of {self.gap_m * 1e6:.3g} um at {self.background_per_m3 * 1e-6:.3g} per cm^3 (it takes {self.punch_through_v:.3g} V): "
                                       "light absorbed outside the field arrives by diffusion, which is not modelled")
        w = 2 * np.pi * np.asarray(f_hz, dtype=float)
        v_e, v_h = silicon_drift_m_per_s(self.field_v_per_m)
        return (_drift(0.0, self.gap_m, 0.0, 0.0, w / v_e, 1) + _drift(0.0, self.gap_m, 0.0, 0.0, w / v_h, -1)) / self.gap_m

    @property
    def transit_hz(self) -> float:
        """The transit response's -3 dB point, Hz."""
        return _f3db(self.transit, UNIFORM_TRANSIT_F3DB_TAU * max(silicon_drift_m_per_s(self.field_v_per_m)) / self.gap_m)

    @property
    def transit_time_s(self) -> float:
        """The transit time whose uniform form has :attr:`transit_hz` (what the block takes), s."""
        return UNIFORM_TRANSIT_F3DB_TAU / self.transit_hz

    def response(self, f_hz, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> np.ndarray:
        """The transit response times the output circuit's into ``load_ohm`` with ``c_extra_f`` beside the diode, 1 at DC."""
        f = np.asarray(f_hz, dtype=float)
        return self.transit(f) * rc_response(f, c_pd_f=self.c_pd_f + float(c_extra_f), r_sh_ohm=r_sh_ohm, r_pd_ohm=self.r_s_ohm, load_ohm=load_ohm)

    def bandwidth_hz(self, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> float:
        """The -3 dB point of :meth:`response`, Hz."""
        return _f3db(lambda f: self.response(f, load_ohm=load_ohm, c_extra_f=c_extra_f, r_sh_ohm=r_sh_ohm), 2 * self.transit_hz)

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``: what follows from the geometry."""
        return (("c_junction_f", self.c_junction_f, "F"), ("c_pd_f", self.c_pd_f, "F"), ("absorbed_fraction", self.absorbed_fraction, ""), ("collected_share", self.collected_share, ""),
                ("external_efficiency", self.external_efficiency, ""), ("responsivity_a_per_w", self.responsivity_a_per_w, "A/W"), ("transit_hz", self.transit_hz, "Hz"),
                ("field_v_per_m", self.field_v_per_m, "V/m"), ("punch_through_v", self.punch_through_v, "V"), ("dark_current_a", self.dark_current_a, "A"))

    def photodetector(self, name: str, timebase, *, r_sh_ohm: float, shot_noise: bool = True):
        """The :class:`~linkelf.blocks.optical.detection.Photodetector` of this diode, as :meth:`SurfacePin.photodetector <linkelf.core.signal.optical.pin_photodiode.SurfacePin.photodetector>` makes it."""
        from linkelf.blocks.optical.detection import Photodetector

        return Photodetector(name, timebase, responsivity_a_per_w=self.responsivity_a_per_w, dark_current_a=self.dark_current_a, shot_noise=shot_noise, c_pd_f=self.c_pd_f, r_sh_ohm=float(r_sh_ohm),
                             r_pd_ohm=float(self.r_s_ohm), transit_time_s=self.transit_time_s, transit_form="uniform")

    @classmethod
    def from_response(cls, *, bandwidth_hz: float, area_m2: float, load_ohm: float = 50.0, c_extra_f: float = 0.0, gap_range_m=(0.3e-6, 20e-6), **rest) -> "LateralPin":
        """The gap a bandwidth into a load asks for: the widest that still meets it, which has the least capacitance and shades the least.

        Raises
        ------
        UnrealizableResponse
            No gap in the range meets it, with the best one that is depleted.
        """
        from scipy.optimize import brentq

        def at(g):
            return cls(area_m2=area_m2, gap_m=float(g), **rest)

        def over(g):
            d = at(g)
            return d.bandwidth_hz(load_ohm=load_ohm, c_extra_f=c_extra_f) - bandwidth_hz if d.depleted else -bandwidth_hz

        grid = np.geomspace(gap_range_m[1], gap_range_m[0], 41)
        got = [over(g) for g in grid]
        for k, x in enumerate(got):
            if x >= 0:
                if k == 0:
                    return at(grid[0])
                if at(grid[k - 1]).depleted:
                    return at(brentq(over, grid[k], grid[k - 1], xtol=1e-16, rtol=1e-13))
                lo, hi = grid[k], grid[k - 1]                                   # the bias's limit lies between: just inside it, or where the bandwidth is met before it
                for _ in range(60):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if over(mid) >= 0 else (lo, mid)
                return at(lo)
        best = int(np.argmax(got))
        raise UnrealizableResponse(f"no gap from {gap_range_m[0] * 1e6:g} to {gap_range_m[1] * 1e6:g} um gives {bandwidth_hz / 1e9:.4g} GHz into {load_ohm:g} ohm: the best is "
                                   f"{(got[best] + bandwidth_hz) / 1e9:.4g} GHz at {grid[best] * 1e6:.3g} um; more bias, or a smaller area or load, raises it")

    def replace(self, **changes) -> "LateralPin":
        """This diode with some fields changed."""
        return dataclasses.replace(self, **changes)
