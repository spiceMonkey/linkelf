"""A waveguide germanium PIN photodiode as a device: the device topology under the photodiode's system level (its
responsivity, capacitance and bandwidth), in three forms, each a class over one set of laws.

**Three forms.** A waveguide photodiode's germanium sits on the silicon waveguide and takes the light along its length L; the PIN
junction sits across it one of three ways:

- :class:`SiContactedGePin`, the form a foundry micro-ring link uses: an undoped germanium strip on the waveguide, contacted through
  doped silicon on either side, no doping or metal on the germanium. Its capacitance is set by the depletion in the doped silicon
  around the germanium, which moves with the bias and which no geometric law holds: the plate law over the germanium, the silicon
  slab and the contacts gives 68 to 73 % less than a measured device (Chen et al. 2016 measure 6.8 fF at -1 V on 14.2 um; the
  plates give 1.9 to 2.2 fF). So the form is anchored on a measured device at its bias (:meth:`SiContactedGePin.from_measured`): its
  capacitance, series resistance and dark current scale with the length at the measured cross-section (C per length, R_s times the
  length, the dark current by W^2 L), its transit term is the measured device's (fixed by the cross-section), and its responsivity
  follows the absorbed fraction.
- :class:`LateralGePin`: a germanium fin between p and n silicon (or doped germanium) on either side, the intrinsic gap w_i across
  the strip, the field along the wafer. The junction is a plate pair the strip's height h tall and L long, w_i apart:
  C_j = eps_0 eps_Ge h L / w_i. On the fins of Lischke et al. 2021 the plate with their offshoots' parasitic is 2.5 % and 23 % low.
- :class:`VerticalGePin`: the germanium grown on a doped silicon layer and contacted on its top, the intrinsic germanium t_i thick,
  the field across the wafer. The junction is the strip's footprint W by L: C_j = eps_0 eps_Ge W L / t_i with Palmer's edge factor
  for each side, 1 + t / (pi a) (1 + ln(2 pi a / t)) for a side a (``fringe="palmer"``, the default). Against three measured
  vertical diodes (Shi et al. 2024, twice; Novack et al. 2013) the plate alone is 27 to 42 % low and with Palmer's factors 12 to 22 %
  low: the sidewall fringe and the field spreading past the implant are more than a homogeneous medium's edge.

The contacts, vias and local metal add a capacitance beside the junction (``c_contact_f``, or ``c_contact_per_m`` along an
anchored device; the contact rails' coplanar-strip form gives about 0.04 fF/um, which the offshoots of Lischke et al. 2021 confirm
at 0.04 to 0.06); the pads, bumps and bond are the package's crossing's, counted there once. So the device's capacitance is the
junction's and the contacts', a few fF: a waveguide photodiode is small, and the node it sits on is limited by its pads.

**The laws the forms share.**

- **Responsivity** from the fraction absorbed over the length, R = eta (q lambda / h c) (1 - exp(-Gamma alpha L)), Gamma alpha the
  mode's effective absorption, the material's (bulk germanium at 1310 nm, alpha = 8,260 /cm) times the mode's confinement in the
  germanium (0.18 on a thin lateral diode on 220 nm silicon). Across length the form is within 1 to 3 % of DeRose et al. 2011.
- **Transit** (the plate forms): uniform generation across the drift distance d (w_i or t_i), each carrier crossing it at its
  saturated velocity: the electrons' current falls linearly to 0 over d / v_e and the holes' over d / v_h, each carrying half the
  charge, so H(f) = (H_u(d / v_e) + H_u(d / v_h)) / 2, H_u the uniform form of one transit time
  (:func:`~linkelf.core.signal.optical.photodetector.transit_response`, ``form="uniform"``). The block takes the one transit time
  whose uniform form has the same -3 dB point (:attr:`~LateralGePin.transit_time_s`). An anchored device's transit term is the
  uniform form at the measured device's own -3 dB point.
- **Series resistance** from the contacts: the current reaches the junction through a doped-silicon strip of sheet resistance
  R_sh across a gap g, along the whole length, so each path is R_sh g / L; a lateral diode has two such paths in series (p and n),
  a vertical one its bottom layer's (its top contact a metal plug); an anchored device's R_s times L is the measured device's.
- **Dark current** in proportion to the junction's area (h L, or W L) at a stated density; an anchored device's by W^2 L, the law
  DeRose et al. 2011 find within one process (0.15 decades rms against an area law's 0.45).

:meth:`~LateralGePin.free_variables` names the length and the gap (lateral), the length and the width (vertical) or the length
(anchored, its cross-section the measured device's), bounded, and :meth:`~LateralGePin.realize` moves them, the rest held.
:meth:`~LateralGePin.from_figures` finds the length from a responsivity and the drift distance from a transit bandwidth.
:meth:`~LateralGePin.photodetector` gives the :class:`~linkelf.blocks.optical.detection.Photodetector` block.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

from linkelf.core import constants
from linkelf.core.signal.analog.circuit_contract import FreeVariable, UnrealizableResponse, check_values
from linkelf.core.signal.optical.photodetector import (UNIFORM_TRANSIT_F3DB_TAU, quantum_responsivity_a_per_w, rc_response,
                                                       transit_response)

__all__ = ["SiContactedGePin", "LateralGePin", "VerticalGePin", "GE_PIN_FORMS", "GE_RELATIVE_PERMITTIVITY",
           "GE_ELECTRON_SATURATION_M_PER_S", "GE_HOLE_SATURATION_M_PER_S", "GE_ABSORPTION_1310_PER_M", "EPSILON_0", "palmer_factor"]

#: F/m
EPSILON_0 = constants.VACUUM_PERMITTIVITY_F_PER_M
#: germanium's relative permittivity (S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed., Appendix G: 16.2)
GE_RELATIVE_PERMITTIVITY = 16.2
#: germanium's saturated electron drift velocity near 300 K, m/s (Jacoboni et al., Phys. Rev. B 24, 1014 (1981))
GE_ELECTRON_SATURATION_M_PER_S = 6.0e4
#: germanium's saturated hole drift velocity near 300 K, m/s (Reggiani et al., Phys. Rev. B 16, 2781 (1977))
GE_HOLE_SATURATION_M_PER_S = 6.5e4

#: bulk germanium's absorption at 1310 nm, 1/m: alpha = 4 pi k / lambda with k = 0.0861 (Nunley et al., J. Vac. Sci. Technol. B 34,
#: 061205 (2016), 300 K ellipsometry); at 1310 nm the photon is well above the direct gap, so the strain of germanium grown on
#: silicon moves it little
GE_ABSORPTION_1310_PER_M = 4 * math.pi * 0.0861 / 1310e-9

#: the forms by name
GE_PIN_FORMS = ("si_contacted_ge_pin", "lateral_ge_pin", "vertical_ge_pin")


def palmer_factor(side_m: float, gap_m: float) -> float:
    """Palmer's edge factor for one side ``a`` of a plate pair ``t`` apart, 1 + t / (pi a) (1 + ln(2 pi a / t)) (H. B. Palmer,
    "The capacitance of a parallel-plate capacitor by the Schwartz-Christoffel transformation", Trans. AIEE 56, 363 (1937)); the
    plate's capacitance times the factor of each of its two sides is the pair's with its fringe, in a homogeneous medium.

    Examples
    --------
    >>> round(palmer_factor(5e-6, 0.35e-6) * palmer_factor(8e-6, 0.35e-6), 4)
    1.2158
    """
    a, t = float(side_m), float(gap_m)
    if not (a > 0 and t > 0 and math.isfinite(a) and math.isfinite(t)):
        raise ValueError(f"a plate's side and gap are finite and above 0, not {side_m!r} and {gap_m!r}")
    return 1.0 + t / (math.pi * a) * (1.0 + math.log(2 * math.pi * a / t))


def _two_carrier(f, d_m, v_e, v_h) -> np.ndarray:
    """(H_u(d / v_e) + H_u(d / v_h)) / 2 on ``f``."""
    return 0.5 * (transit_response(f, form="uniform", transit_time_s=d_m / v_e)
                  + transit_response(f, form="uniform", transit_time_s=d_m / v_h))


def _f3db(fn, hi: float) -> float:
    """The -3 dB point of a response ``fn(f)`` that falls with frequency to it, by bisection."""
    from scipy.optimize import brentq

    def g(f):
        return float(abs(fn(np.array([f]))[0])) - 2 ** -0.5

    while g(hi) > 0:
        hi *= 2
    return float(brentq(g, 1.0, hi, xtol=1e-6, rtol=1e-14))


class _GePinLaws:
    """The laws both forms share (module notes); a form gives ``c_junction_f``, ``drift_m``, ``junction_area_m2``,
    ``CONTACT_PATHS``, ``_GEOMETRY`` (its free variables with their own bounds) and ``_DOMAIN`` (its geometry's names)."""

    CONTACT_PATHS = 1
    _GEOMETRY: tuple = ()
    _DOMAIN: tuple = ()

    def _check(self):
        for name in ("length_m",) + self._DOMAIN + ("wavelength_m", "absorption_per_m", "v_e_m_per_s", "v_h_m_per_s", "eps_r"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a waveguide photodiode's {name} is finite and above 0, not {v!r}")
        if not (0 < float(self.quantum_efficiency) <= 1):
            raise ValueError(f"a quantum efficiency is in (0, 1], not {self.quantum_efficiency!r}")
        for name in ("c_contact_f", "sheet_ohm_sq", "contact_gap_m", "dark_a_per_m2"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"a waveguide photodiode's {name} is finite and 0 or more, not {v!r}")

    @property
    def c_pd_f(self) -> float:
        """The diode's capacitance, the junction's and the contact's, F."""
        return self.c_junction_f + float(self.c_contact_f)

    @property
    def absorbed_fraction(self) -> float:
        """1 - exp(-alpha L)."""
        return -math.expm1(-float(self.absorption_per_m) * float(self.length_m))

    @property
    def responsivity_a_per_w(self) -> float:
        """eta (q lambda / h c) (1 - exp(-alpha L)), A/W."""
        return float(quantum_responsivity_a_per_w(float(self.quantum_efficiency), float(self.wavelength_m))) * self.absorbed_fraction

    def transit(self, f_hz) -> np.ndarray:
        """The two carriers' transit term, (H_u(d / v_e) + H_u(d / v_h)) / 2, 1 at DC."""
        return _two_carrier(np.asarray(f_hz, dtype=float), float(self.drift_m), float(self.v_e_m_per_s), float(self.v_h_m_per_s))

    @property
    def transit_hz(self) -> float:
        """The transit term's -3 dB point, Hz."""
        v = max(float(self.v_e_m_per_s), float(self.v_h_m_per_s))
        return _f3db(self.transit, UNIFORM_TRANSIT_F3DB_TAU * v / float(self.drift_m))

    @property
    def transit_time_s(self) -> float:
        """The one transit time whose uniform form has :attr:`transit_hz` (what the block takes), s."""
        return UNIFORM_TRANSIT_F3DB_TAU / self.transit_hz

    @property
    def r_s_ohm(self) -> float:
        """The contacts' paths, each R_sh g / L, ``CONTACT_PATHS`` of them in series, ohm."""
        return self.CONTACT_PATHS * float(self.sheet_ohm_sq) * float(self.contact_gap_m) / float(self.length_m)

    @property
    def dark_current_a(self) -> float:
        """The stated density times the junction's area, A."""
        return float(self.dark_a_per_m2) * self.junction_area_m2

    def response(self, f_hz, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> np.ndarray:
        """The diode's response into ``load_ohm`` with ``c_extra_f`` beside it: its two carriers' transit term times its output
        circuit's (:func:`~linkelf.core.signal.optical.photodetector.rc_response`), 1 at DC."""
        f = np.asarray(f_hz, dtype=float)
        return self.transit(f) * rc_response(f, c_pd_f=self.c_pd_f + float(c_extra_f), r_sh_ohm=r_sh_ohm, r_pd_ohm=self.r_s_ohm,
                                             load_ohm=load_ohm)

    def bandwidth_hz(self, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> float:
        """The -3 dB point of :meth:`response`, Hz."""
        return _f3db(lambda f: self.response(f, load_ohm=load_ohm, c_extra_f=c_extra_f, r_sh_ohm=r_sh_ohm), 2 * self.transit_hz)

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``: the geometry and what follows from it."""
        geo = tuple((n, float(getattr(self, n)), "m") for n in ("length_m",) + self._DOMAIN)
        return geo + (("c_junction_f", self.c_junction_f, "F"), ("c_contact_f", float(self.c_contact_f), "F"),
                      ("c_pd_f", self.c_pd_f, "F"), ("responsivity_a_per_w", self.responsivity_a_per_w, "A/W"),
                      ("transit_hz", self.transit_hz, "Hz"), ("r_s_ohm", self.r_s_ohm, "ohm"),
                      ("dark_current_a", self.dark_current_a, "A"), ("junction_area_m2", self.junction_area_m2, "m^2"))

    # ------------------------------------------------------------------ the contract below the system level

    def free_variables(self, bounds=None) -> tuple:
        """The form's free geometry, seeded at this diode's, bounded by ``bounds`` (name to ``(low, high[, source])``) or the
        form's own."""
        b = dict(bounds or {})
        out = []
        for name, default, src in self._GEOMETRY:
            lo, hi, *rest = tuple(b.get(name, default)) + (src,)
            out.append(FreeVariable(name, float(getattr(self, name)), float(lo), float(hi), "m", str(rest[0])))
        return tuple(out)

    def realize(self, values=None):
        """The diode with its free geometry at ``values``, every other value held; with none, itself."""
        v = check_values(self.free_variables({n: (0.0, math.inf) for n, _, _ in self._GEOMETRY}), values)
        return dataclasses.replace(self, **v) if v else self

    def evaluate(self, values, f_hz) -> tuple:
        """``(responsivity, transit term, output admittance)`` of :meth:`realize` at ``values`` on ``f_hz``: what a realization
        pass needs of the source."""
        d = self.realize(values)
        f = np.asarray(f_hz, dtype=float)
        return d.responsivity_a_per_w, d.transit(f), 2j * np.pi * f * d.c_pd_f

    def check(self, *, bandwidth_hz: float | None = None, transit_hz: float | None = None, load_ohm: float = 50.0,
              c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> tuple:
        """What the diode misses of its system level: its bandwidth into ``load_ohm`` with ``c_extra_f`` beside it below
        ``bandwidth_hz``, its transit term's -3 dB point below ``transit_hz``; each a reason, empty where it meets them."""
        out = []
        if bandwidth_hz is not None:
            bw = self.bandwidth_hz(load_ohm=load_ohm, c_extra_f=c_extra_f, r_sh_ohm=r_sh_ohm)
            if bw < float(bandwidth_hz) * (1 - 1e-9):
                out.append(f"the photodiode's bandwidth into {load_ohm:g} ohm is {bw:.6g} Hz, below its {float(bandwidth_hz):.6g} Hz")
        if transit_hz is not None and self.transit_hz < float(transit_hz) * (1 - 1e-9):
            out.append(f"the photodiode's transit term falls 3 dB at {self.transit_hz:.6g} Hz, below {float(transit_hz):.6g} Hz")
        return tuple(out)

    def photodetector(self, name: str, timebase, *, r_sh_ohm: float, shot_noise: bool = True):
        """The :class:`~linkelf.blocks.optical.detection.Photodetector` of this diode: its responsivity, dark current, capacitance,
        series resistance and a uniform transit term of :attr:`transit_time_s`, with ``r_sh_ohm`` across it."""
        from linkelf.blocks.optical.detection import Photodetector

        return Photodetector(name, timebase, responsivity_a_per_w=self.responsivity_a_per_w, dark_current_a=self.dark_current_a,
                             shot_noise=shot_noise, c_pd_f=self.c_pd_f, r_sh_ohm=float(r_sh_ohm), r_pd_ohm=self.r_s_ohm,
                             transit_time_s=self.transit_time_s, transit_form="uniform")

    @staticmethod
    def _length_for(responsivity_a_per_w, wavelength_m, absorption_per_m, quantum_efficiency) -> float:
        r_max = float(quantum_responsivity_a_per_w(float(quantum_efficiency), float(wavelength_m)))
        if not 0 < float(responsivity_a_per_w) < r_max:
            raise UnrealizableResponse(f"a responsivity of {responsivity_a_per_w!r} A/W is not below the {r_max:.6g} A/W the diode "
                                       "gives when it absorbs every photon (eta q lambda / h c)")
        return -math.log1p(-float(responsivity_a_per_w) / r_max) / float(absorption_per_m)

    @staticmethod
    def _drift_for(transit_hz, v_e, v_h) -> float:
        """The drift distance whose two-carrier transit term falls 3 dB at ``transit_hz``: d scales the term's frequency axis, so
        d = f_1 / f_t, f_1 the term's -3 dB point at 1 m."""
        if not float(transit_hz) > 0:
            raise UnrealizableResponse(f"a transit bandwidth is above 0, not {transit_hz!r}")
        f1 = _f3db(lambda f: _two_carrier(f, 1.0, float(v_e), float(v_h)), UNIFORM_TRANSIT_F3DB_TAU * max(float(v_e), float(v_h)))
        return f1 / float(transit_hz)


@dataclass(frozen=True)
class LateralGePin(_GePinLaws):
    """A lateral waveguide germanium PIN (module notes): C_j = eps_0 eps_Ge h L / w_i, the drift across w_i, the junction's area
    h L, two contact paths.

    Parameters
    ----------
    length_m, intrinsic_width_m, height_m : float
        L, the intrinsic gap w_i and the germanium's height h, m.
    wavelength_m : float
    absorption_per_m : float
        alpha, the mode's effective absorption, 1/m.
    quantum_efficiency : float, default 1
        eta, the carriers collected per photon absorbed.
    v_e_m_per_s, v_h_m_per_s : float, default 6.0e4 and 6.5e4
        The carriers' saturated drift velocities.
    c_contact_f : float, default 0
        The contacts', vias' and local metal's capacitance beside the junction, F (the pads are the package's).
    sheet_ohm_sq : float, default 0
        The doped silicon's sheet resistance from a contact to the junction, ohm per square.
    contact_gap_m : float, default 0
        That path's length, from the contact to the junction, m.
    dark_a_per_m2 : float, default 0
        The dark current per the junction's area, A/m^2.
    eps_r : float, default 16.2

    Examples
    --------
    An O-band lateral diode 18 um long, 210 nm tall, a 0.25 um gap (Xia et al., arXiv:2612.07112, 2026):

    >>> d = LateralGePin(18e-6, 0.25e-6, 0.21e-6, 1310e-9, absorption_per_m=1.563e5)
    >>> round(d.c_junction_f * 1e15, 3), round(d.responsivity_a_per_w, 3)
    (2.169, 0.993)
    """

    length_m: float
    intrinsic_width_m: float
    height_m: float
    wavelength_m: float
    absorption_per_m: float
    quantum_efficiency: float = 1.0
    v_e_m_per_s: float = GE_ELECTRON_SATURATION_M_PER_S
    v_h_m_per_s: float = GE_HOLE_SATURATION_M_PER_S
    c_contact_f: float = 0.0
    sheet_ohm_sq: float = 0.0
    contact_gap_m: float = 0.0
    dark_a_per_m2: float = 0.0
    eps_r: float = GE_RELATIVE_PERMITTIVITY

    CONTACT_PATHS = 2
    #: the free geometry and its own bounds where none are given (Lischke et al. 2021: a 0.1 um fin, 10 um long; Xia et al. 2026:
    #: 18 and 36 um long, a 0.25 um gap; a 1 um gap transit-limited near 30 GHz)
    _GEOMETRY = (("length_m", (5e-6, 40e-6), "Lischke et al. 2021; Xia et al. 2026"),
                 ("intrinsic_width_m", (0.1e-6, 1.0e-6), "Lischke et al. 2021; Xia et al. 2026"))
    _DOMAIN = ("intrinsic_width_m", "height_m")

    def __post_init__(self):
        self._check()

    @property
    def c_junction_f(self) -> float:
        """eps_0 eps_r h L / w_i, F."""
        return EPSILON_0 * float(self.eps_r) * float(self.height_m) * float(self.length_m) / float(self.intrinsic_width_m)

    @property
    def drift_m(self) -> float:
        """w_i, m."""
        return float(self.intrinsic_width_m)

    @property
    def junction_area_m2(self) -> float:
        """h L, m^2."""
        return float(self.height_m) * float(self.length_m)

    @classmethod
    def from_figures(cls, *, responsivity_a_per_w: float, transit_hz: float, height_m: float, wavelength_m: float,
                     absorption_per_m: float, **rest) -> "LateralGePin":
        """The geometry a responsivity and a transit bandwidth ask for: L = -ln(1 - R / R_max) / alpha and the gap
        whose two-carrier term falls 3 dB at ``transit_hz``; the capacitance then follows, junction and contact. ``rest``: the
        class's other fields.

        Raises
        ------
        UnrealizableResponse
            A responsivity at or above what the diode gives absorbing every photon; a transit bandwidth not above 0.
        """
        length = cls._length_for(responsivity_a_per_w, wavelength_m, absorption_per_m, rest.get("quantum_efficiency", 1.0))
        width = cls._drift_for(transit_hz, rest.get("v_e_m_per_s", GE_ELECTRON_SATURATION_M_PER_S),
                               rest.get("v_h_m_per_s", GE_HOLE_SATURATION_M_PER_S))
        return cls(length, width, float(height_m), float(wavelength_m), float(absorption_per_m), **rest)


@dataclass(frozen=True)
class VerticalGePin(_GePinLaws):
    """A vertical waveguide germanium PIN (module notes): C_j = eps_0 eps_Ge W L / t_i, the drift across t_i, the junction's area
    W L, one contact path (its bottom layer's).

    Parameters
    ----------
    length_m, width_m, intrinsic_thickness_m : float
        L, the germanium's width W and the intrinsic thickness t_i, m.
    wavelength_m, absorption_per_m, quantum_efficiency, v_e_m_per_s, v_h_m_per_s, c_contact_f, sheet_ohm_sq, contact_gap_m, \
dark_a_per_m2, eps_r
        As :class:`LateralGePin`'s.
    fringe : {"palmer", "none"}, default "palmer"
        The plate's edge: Palmer's factor for each side (:func:`palmer_factor`), or the plate alone. With the factors the law is
        still 12 to 22 % below three measured vertical diodes (module notes).

    Examples
    --------
    >>> d = VerticalGePin(15e-6, 2e-6, 0.4e-6, 1310e-9, absorption_per_m=2e5)
    >>> round(d.c_plate_f * 1e15, 3), round(d.c_junction_f * 1e15, 3)
    (10.758, 14.561)
    """

    length_m: float
    width_m: float
    intrinsic_thickness_m: float
    wavelength_m: float
    absorption_per_m: float
    quantum_efficiency: float = 1.0
    v_e_m_per_s: float = GE_ELECTRON_SATURATION_M_PER_S
    v_h_m_per_s: float = GE_HOLE_SATURATION_M_PER_S
    c_contact_f: float = 0.0
    sheet_ohm_sq: float = 0.0
    contact_gap_m: float = 0.0
    dark_a_per_m2: float = 0.0
    eps_r: float = GE_RELATIVE_PERMITTIVITY
    fringe: str = "palmer"

    CONTACT_PATHS = 1
    #: the free geometry and its own bounds where none are given
    _GEOMETRY = (("length_m", (5e-6, 40e-6), "the vertical diodes of the literature"),
                 ("width_m", (0.5e-6, 4.0e-6), "the vertical diodes of the literature"))
    _DOMAIN = ("width_m", "intrinsic_thickness_m")

    def __post_init__(self):
        self._check()
        if self.fringe not in ("palmer", "none"):
            raise ValueError(f"a vertical diode's fringe is 'palmer' or 'none', not {self.fringe!r}")

    @property
    def c_plate_f(self) -> float:
        """eps_0 eps_r W L / t_i, the plate alone, F."""
        return EPSILON_0 * float(self.eps_r) * float(self.width_m) * float(self.length_m) / float(self.intrinsic_thickness_m)

    @property
    def c_junction_f(self) -> float:
        """The plate with Palmer's factor for each side (``fringe="palmer"``), or the plate alone, F."""
        if self.fringe == "none":
            return self.c_plate_f
        t = float(self.intrinsic_thickness_m)
        return self.c_plate_f * palmer_factor(float(self.width_m), t) * palmer_factor(float(self.length_m), t)

    @property
    def drift_m(self) -> float:
        """t_i, m."""
        return float(self.intrinsic_thickness_m)

    @property
    def junction_area_m2(self) -> float:
        """W L, m^2."""
        return float(self.width_m) * float(self.length_m)

    @classmethod
    def from_figures(cls, *, responsivity_a_per_w: float, transit_hz: float, width_m: float, wavelength_m: float,
                     absorption_per_m: float, **rest) -> "VerticalGePin":
        """The geometry a responsivity and a transit bandwidth ask for: L from the responsivity, t_i from the transit,
        W stated.

        Raises
        ------
        UnrealizableResponse
            As :meth:`LateralGePin.from_figures`.
        """
        length = cls._length_for(responsivity_a_per_w, wavelength_m, absorption_per_m, rest.get("quantum_efficiency", 1.0))
        t_i = cls._drift_for(transit_hz, rest.get("v_e_m_per_s", GE_ELECTRON_SATURATION_M_PER_S),
                             rest.get("v_h_m_per_s", GE_HOLE_SATURATION_M_PER_S))
        return cls(length, float(width_m), t_i, float(wavelength_m), float(absorption_per_m), **rest)


@dataclass(frozen=True)
class SiContactedGePin(_GePinLaws):
    """A silicon-contacted lateral waveguide germanium PIN anchored on a measured device (module notes): its capacitance, series
    resistance and dark current scale with the length at the measured cross-section, its transit term is the measured device's, its
    responsivity follows the absorbed fraction. Build it with :meth:`from_measured`.

    Parameters
    ----------
    length_m : float
        L, m (the free variable).
    width_m : float
        The germanium's width W, the cross-section's, m (for the dark current's W^2 L).
    c_per_m : float
        The device's own capacitance per length at its bias, pads excluded, F/m: the measured device's over its length.
    c_contact_per_m : float
        The part of ``c_per_m`` that is its contact rails', F/m (the ledger's contact row; the rest its junction's and depletion's).
    wavelength_m : float
    absorption_per_m : float
        Gamma alpha, the mode's effective absorption, 1/m.
    transit_f3db_hz : float
        The transit term's -3 dB point, Hz: the measured device's, its cross-section's.
    r_s_ohm_m : float
        The series resistance times the length, ohm m.
    dark_a_per_m3 : float
        k in I = k W^2 L, A/m^3.
    quantum_efficiency : float, default 1

    Examples
    --------
    The imec diode of Chen et al. 2016 (14.2 um, 0.5 um of germanium, 6.8 fF at -1 V, 103 ohm, 0.93 A/W and 44 GHz at 1310 nm,
    2.4 nA):

    >>> d = SiContactedGePin.from_measured(length_m=14.2e-6, width_m=0.5e-6, c_f=6.8e-15, r_s_ohm=103.0,
    ...                                    responsivity_a_per_w=0.93, bandwidth_hz=44e9, dark_current_a=2.4e-9,
    ...                                    wavelength_m=1310e-9, c_contact_per_m=0.04e-9)
    >>> round(d.c_pd_f * 1e15, 3), round(d.responsivity_a_per_w, 3), round(d.bandwidth_hz() / 1e9, 3)
    (6.8, 0.93, 44.0)
    >>> round(d.realize({"length_m": 28.4e-6}).c_pd_f * 1e15, 3), round(d.absorption_per_m / GE_ABSORPTION_1310_PER_M, 3)
    (13.6, 0.181)
    """

    length_m: float
    width_m: float
    c_per_m: float
    c_contact_per_m: float
    wavelength_m: float
    absorption_per_m: float
    transit_f3db_hz: float
    r_s_ohm_m: float
    dark_a_per_m3: float
    quantum_efficiency: float = 1.0

    #: the free geometry and its own bounds where none are given: the length, the cross-section the measured device's
    _GEOMETRY = (("length_m", (5e-6, 40e-6), "the waveguide diodes of the literature (Chen et al. 2016: 14.2 um)"),)
    _DOMAIN = ("width_m",)

    def __post_init__(self):
        for name in ("length_m", "width_m", "c_per_m", "wavelength_m", "absorption_per_m", "transit_f3db_hz"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a waveguide photodiode's {name} is finite and above 0, not {v!r}")
        for name in ("c_contact_per_m", "r_s_ohm_m", "dark_a_per_m3"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"a waveguide photodiode's {name} is finite and 0 or more, not {v!r}")
        if float(self.c_contact_per_m) > float(self.c_per_m):
            raise ValueError(f"the contacts' {self.c_contact_per_m!r} F/m is more than the device's {self.c_per_m!r} F/m")
        if not (0 < float(self.quantum_efficiency) <= 1):
            raise ValueError(f"a quantum efficiency is in (0, 1], not {self.quantum_efficiency!r}")

    @property
    def c_junction_f(self) -> float:
        """The junction's and its depletion's, (c_per_m - c_contact_per_m) L, F."""
        return (float(self.c_per_m) - float(self.c_contact_per_m)) * float(self.length_m)

    @property
    def c_contact_f(self) -> float:
        """The contact rails', c_contact_per_m L, F."""
        return float(self.c_contact_per_m) * float(self.length_m)

    @property
    def drift_m(self) -> float:
        """The germanium's width, the drift across the strip, m."""
        return float(self.width_m)

    @property
    def junction_area_m2(self) -> float:
        """W L, m^2 (the strip's footprint)."""
        return float(self.width_m) * float(self.length_m)

    def transit(self, f_hz) -> np.ndarray:
        """The uniform form at the measured device's -3 dB point, 1 at DC."""
        return transit_response(np.asarray(f_hz, dtype=float), form="uniform", transit_hz=float(self.transit_f3db_hz))

    @property
    def transit_hz(self) -> float:
        """The transit term's -3 dB point, the measured device's, Hz."""
        return float(self.transit_f3db_hz)

    @property
    def r_s_ohm(self) -> float:
        """r_s_ohm_m / L, ohm."""
        return float(self.r_s_ohm_m) / float(self.length_m)

    @property
    def dark_current_a(self) -> float:
        """k W^2 L, A."""
        return float(self.dark_a_per_m3) * float(self.width_m) ** 2 * float(self.length_m)

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``: the geometry and what follows from it, the per-length figures it scales by."""
        return super().figures() + (("c_per_m", float(self.c_per_m), "F/m"), ("c_contact_per_m", float(self.c_contact_per_m), "F/m"),
                                    ("absorption_per_m", float(self.absorption_per_m), "1/m"))

    @classmethod
    def from_measured(cls, *, length_m: float, width_m: float, c_f: float, r_s_ohm: float, responsivity_a_per_w: float,
                      bandwidth_hz: float, dark_current_a: float, wavelength_m: float, c_contact_per_m: float = 0.0,
                      quantum_efficiency: float = 1.0, load_ohm: float = 50.0) -> "SiContactedGePin":
        """The device anchored on a measured one at its bias: its capacitance with its pads apart (``c_f``), its series resistance,
        its responsivity, its bandwidth into ``load_ohm`` (with its own capacitance and resistance, no pad: transit-limited, so the
        transit term is the one that gives it), its dark current, at ``length_m`` and ``width_m``.

        Raises
        ------
        UnrealizableResponse
            A responsivity at or above what the diode gives absorbing every photon; a bandwidth its own RC alone does not reach.
        """
        from scipy.optimize import brentq

        length = float(length_m)
        if not (length > 0 and float(c_f) > 0 and float(bandwidth_hz) > 0):
            raise UnrealizableResponse(f"a measured device's length, capacitance and bandwidth are above 0, not {length_m!r}, "
                                       f"{c_f!r} and {bandwidth_hz!r}")
        r_max = float(quantum_responsivity_a_per_w(float(quantum_efficiency), float(wavelength_m)))
        if not 0 < float(responsivity_a_per_w) < r_max:
            raise UnrealizableResponse(f"a responsivity of {responsivity_a_per_w!r} A/W is not below the {r_max:.6g} A/W the diode "
                                       "gives when it absorbs every photon (eta q lambda / h c)")
        alpha = -math.log1p(-float(responsivity_a_per_w) / r_max) / length
        rc = rc_response(np.array([float(bandwidth_hz)]), c_pd_f=float(c_f), r_sh_ohm=math.inf, r_pd_ohm=float(r_s_ohm),
                         load_ohm=float(load_ohm))
        if abs(rc[0]) <= 2 ** -0.5:
            raise UnrealizableResponse(f"the device's own RC ({float(r_s_ohm):g} ohm and {float(c_f):g} F into {float(load_ohm):g} "
                                       f"ohm) falls 3 dB below its {float(bandwidth_hz):g} Hz: no transit term gives it")
        f0 = np.array([float(bandwidth_hz)])

        def g(t):
            h = transit_response(f0, form="uniform", transit_hz=t) * rc
            return float(abs(h[0])) - 2 ** -0.5

        hi = 2 * float(bandwidth_hz)
        while g(hi) < 0:
            hi *= 2
        t = float(brentq(g, float(bandwidth_hz), hi, xtol=1e-6, rtol=1e-15))
        w = float(width_m)
        return cls(length, w, float(c_f) / length, float(c_contact_per_m), float(wavelength_m), alpha, t,
                   float(r_s_ohm) * length, float(dark_current_a) / (w * w * length), float(quantum_efficiency))
