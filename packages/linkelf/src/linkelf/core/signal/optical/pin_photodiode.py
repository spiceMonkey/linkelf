"""A surface-illuminated p-i-n photodiode as a device: its layers and its diameter give its responsivity, capacitance, transit response
and dark current. The sibling for light along a waveguide is :mod:`linkelf.core.signal.optical.waveguide_photodiode`.

Light crosses the absorber once (or twice, where the far contact reflects it), so the absorber's thickness d sets the light it takes,
the distance its carriers drift and, with the diameter, its capacitance: the three pull against each other, and that trade is the
device. :class:`SurfacePin` holds the geometry and these laws:

- **Responsivity.** R = eta (q lambda / h c) (1 - R_s) (1 - exp(-alpha d)) (1 + R_b exp(-alpha d)): R_s the reflectance of the lit
  surface, R_b of the far contact (0: one pass; 1: two, the last factors then 1 - exp(-2 alpha d)). The powers of the two passes add:
  a cavity's interference is not modelled.
- **Capacitance.** The depleted layers in series under the mesa's disc, C = eps_0 A / sum(d_k / eps_k), with Kirchhoff's edge term for
  a disc over a plane (the lower contact layer runs on past the mesa), its field in the medium around it (:func:`disc_edge_factor`). Below punch-through the depletion is
  W = sqrt(2 eps (V + V_bi) / (q N)), one-sided, and the capacitance follows it (:meth:`SurfacePin.junction_capacitance_f`). Contacts
  beside the junction are ``c_contact_f``; pads and bumps belong to the package's crossing and are counted there.
- **Transit.** Each photon leaves an electron and a hole where it is absorbed. Each drifts to its side at its saturated velocity and
  induces q v / D in the contacts while it moves (Ramo's theorem), D the depleted thickness. With g(x) the share of the light absorbed
  at x from the p side, the current per unit of photocurrent is

  .. code-block:: text

      H(f) = Int g(x) [ (D - x) / D E(j w (D - x) / v_e) + x / D E(j w x / v_h) ] dx,     E(z) = (1 - exp(-z)) / z

  exactly 1 at DC. g is the exponential of the light's side and passes, and the integral is taken in closed form
  (:meth:`SurfacePin.transit`). Its limit for weak absorption and one velocity is the uniform form of
  :func:`~linkelf.core.signal.optical.photodetector.transit_response`. The textbook's estimate 0.45 v / d
  (:attr:`SurfacePin.transit_estimate_hz`) is given beside it as a check.
- **Dark current** from a density and the area.

**Layers.** ``p_spacer_m`` and ``n_spacer_m`` are depleted layers that absorb nothing, on the absorber's p and n sides (a wide-gap
collector): they lower the capacitance and lengthen the drift. The light enters from the ``"n"`` side (through the substrate, as a
flipped device is lit) or the ``"p"`` side. Entering from p, most electrons cross the whole layer and most holes little: faster where
the electrons are the faster carrier.

**What a bandwidth asks for.** For a load and a spot, :meth:`SurfacePin.from_response` takes the smallest diameter that catches the
spot and the thickest absorber that still meets the bandwidth, so the most light, or refuses with the best the geometry can do.
:meth:`SurfacePin.from_figures` reads a published device back: from its junction capacitance and its bandwidth into a load, the
thickness and the diameter it must have. :meth:`SurfacePin.photodetector` gives the block.

**Holds where** the layers are depleted and the field is high enough for the velocities given (``saturation_field_v_per_m``, a
material's: 54 kV/cm for the hole velocity here in InGaAs; saturation values for GaAs are quoted above 100); :meth:`SurfacePin.check` says when either fails, and the transit response of a device not depleted is refused: light absorbed
outside the field arrives by diffusion, which is not modelled. Nor are carriers trapped at the layers' interfaces, the screening of
the field at high photocurrent, a doped absorber (a uni-travelling-carrier diode), resonance, or the velocity's change along the layers.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass

import numpy as np

from linkelf.core.signal.analog.circuit_contract import FreeVariable, UnrealizableResponse, check_values
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C
from linkelf.core.signal.optical.photodetector import UNIFORM_TRANSIT_F3DB_TAU, quantum_responsivity_a_per_w, rc_response
from linkelf.core.signal.optical.waveguide_photodiode import EPSILON_0

__all__ = ["SurfacePin", "disc_edge_factor", "spot_capture", "INGAAS_RELATIVE_PERMITTIVITY", "INGAAS_ELECTRON_SATURATION_M_PER_S",
           "INGAAS_HOLE_SATURATION_M_PER_S", "INGAAS_ABSORPTION_1060_PER_M", "INGAAS_SATURATION_FIELD_V_PER_M"]

#: relative permittivity of the InGaAs that matches InP (Ioffe Institute, semiconductor data: 13.9)
INGAAS_RELATIVE_PERMITTIVITY = 13.9
#: its saturated electron velocity, m/s: the value its p-i-n diodes are commonly computed with; 6.0e4 is used too (Sensors 23, 4599 (2023))
INGAAS_ELECTRON_SATURATION_M_PER_S = 6.5e4
#: its hole velocity, m/s, constant within 0.2e4 from 54 to 108 kV/cm ("Measurement of hole velocity in n-type InGaAs", Electron. Lett., 1987)
INGAAS_HOLE_SATURATION_M_PER_S = 4.8e4
#: its absorption at 1060 nm, 1/m: 4 pi k / lambda from the tabulated k (S. Adachi, J. Appl. Phys. 66, 6030 (1989), 48 % GaAs)
INGAAS_ABSORPTION_1060_PER_M = 1.559e6
#: the lowest field that hole velocity was measured at, V/m: below it holes in InGaAs are not known to be saturated
INGAAS_SATURATION_FIELD_V_PER_M = 5.4e6


def disc_edge_factor(diameter_m: float, gap_m: float) -> float:
    """Kirchhoff's edge factor of a disc ``gap_m`` above a wider plane, 1 + (2 t / (pi a)) (ln(pi a / (2 t)) + 1.7726), a the radius: the
    plate law times it is their capacitance in one medium, for a gap well below the radius (the edge term is held at 0 or more). The
    disc and its image are a pair 2 t apart, whose factor is 1 + (2 t / (pi a)) (ln(8 pi a / t) - 1), the same number. Against an exact
    solve it is 1 % low at t / a = 0.05, 2 % at 0.1 and 6 % at 0.2.

    Examples
    --------
    >>> round(disc_edge_factor(20e-6, 1e-6), 4)
    1.2882
    """
    a, t = float(diameter_m) / 2, float(gap_m)
    if not (a > 0 and t > 0 and math.isfinite(a) and math.isfinite(t)):
        raise ValueError(f"a disc's diameter and gap are finite and above 0, not {diameter_m!r} and {gap_m!r}")
    return 1.0 + max(0.0, 2 * t / (math.pi * a) * (math.log(math.pi * a / (2 * t)) + 1.7726))


def spot_capture(diameter_m: float, spot_m: float) -> float:
    """The share of a centred Gaussian spot's power inside a disc, 1 - exp(-2 (D / D_s)^2), D_s the spot's 1/e^2 diameter.

    Examples
    --------
    >>> round(spot_capture(20e-6, 14e-6), 4)
    0.9831
    """
    return -math.expm1(-2 * (float(diameter_m) / float(spot_m)) ** 2)


def _e(z) -> np.ndarray:
    """(1 - exp(-z)) / z, 1 at 0; a series where z is small."""
    z = np.asarray(z, dtype=complex)
    small = np.abs(z) < 1e-4
    safe = np.where(small, 1.0, z)
    return np.where(small, 1.0 - z / 2 + z * z / 6, -np.expm1(-safe) / safe)


def _drift(alpha: float, d: float, near: float, far: float, w_over_v: np.ndarray, sign: int) -> np.ndarray:
    """One carrier's share of the current from the generation alpha' exp(-alpha u) over u in 0 to d (alpha' its norm, the integral 1),
    a carrier born at u with ``near + u`` (``sign`` 1) or ``far + d - u`` (``sign`` -1) to go: the integral of
    g(u) l(u) E(j w l(u) / v) du = Int g(u) (1 - exp(-j w l / v)) du / (j w / v). ``alpha`` may be negative (the light coming back)."""
    k = 1j * w_over_v
    norm = _e(np.array(alpha * d))                                   # Int exp(-alpha u) du / d
    if sign > 0:
        l0, turned = near, _e((alpha + k) * d) / norm                # the mean of exp(-k u)
        mean_l = near + _mean(alpha, d)
    else:
        l0, turned = far, np.exp(-k * d) * _e((alpha - k) * d) / norm            # the mean of exp(-k (d - u))
        mean_l = far + d - _mean(alpha, d)
    small = np.abs(k) * (l0 + d) < 1e-6
    safe = np.where(small, 1.0, k)
    return np.where(small, mean_l, (1.0 - np.exp(-k * l0) * turned) / safe)


def _mean(alpha: float, d: float) -> float:
    """The mean depth u of the generation exp(-alpha u) over 0 to d."""
    x = alpha * d
    if abs(x) < 1e-3:
        return d * (0.5 - x / 12)
    return 1.0 / alpha - (0.0 if x > 700 else d / math.expm1(x))


@dataclass(frozen=True)
class SurfacePin:
    """A surface-illuminated p-i-n photodiode (module notes).

    Parameters
    ----------
    absorber_m : float
        d, the absorber's thickness, m.
    diameter_m : float
        The junction's diameter, m.
    wavelength_m : float, default 1060e-9
    absorption_per_m : float
        alpha at the wavelength, 1/m. Default :data:`INGAAS_ABSORPTION_1060_PER_M`: state it with any other wavelength or alloy.
    p_spacer_m, n_spacer_m : float, default 0
        Depleted layers that do not absorb, on the absorber's p and n sides, m.
    light_side : {"n", "p"}, default "n"
        The side the light enters.
    surface_reflectance : float, default 0
        R_s, the lit surface's: 0 with an antireflection coating, about 0.31 bare.
    back_reflectance : float, default 0
        R_b, the far contact's: 0 one pass, 1 two.
    quantum_efficiency : float, default 1
        eta, carriers collected per photon absorbed.
    eps_r, spacer_eps_r : float
        The absorber's relative permittivity (default InGaAs) and the spacers' (default None: the absorber's).
    v_e_m_per_s, v_h_m_per_s : float
        The carriers' saturated velocities (default InGaAs).
    saturation_field_v_per_m : float, default 5.4e6
        The field those velocities hold above (default InGaAs): :meth:`check` says where the mean field is lower. Nothing is computed from it.
    bias_v, built_in_v : float, default 3 and 0.7
        The reverse bias and the junction's own voltage.
    background_per_m3 : float, default 1e21
        N, the residual doping of the undoped layers (1e15 per cm^3, assumed).
    surround_eps_r : float, default 2.7
        The medium around the mesa, where the edge's field runs (a polymer, assumed); a planar device's is its semiconductor's.
    c_contact_f : float, default 0
        The contacts' and local metal's capacitance beside the junction, F; pads and bumps are the package's.
    r_s_ohm : float, default 0
        The series resistance of the contacts and doped layers, ohm.
    dark_a_per_m2 : float, default 0
        The dark current per area, A/m^2.

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    >>> d = SurfacePin(0.7e-6, 20e-6)
    >>> round(d.responsivity_a_per_w, 3), round(d.c_junction_f * 1e15, 1), round(d.transit_hz / 1e9, 1)
    (0.568, 57.6, 40.0)
    """

    absorber_m: float
    diameter_m: float
    wavelength_m: float = 1060e-9
    absorption_per_m: float = INGAAS_ABSORPTION_1060_PER_M
    p_spacer_m: float = 0.0
    n_spacer_m: float = 0.0
    light_side: str = "n"
    surface_reflectance: float = 0.0
    back_reflectance: float = 0.0
    quantum_efficiency: float = 1.0
    eps_r: float = INGAAS_RELATIVE_PERMITTIVITY
    spacer_eps_r: float | None = None
    v_e_m_per_s: float = INGAAS_ELECTRON_SATURATION_M_PER_S
    v_h_m_per_s: float = INGAAS_HOLE_SATURATION_M_PER_S
    bias_v: float = 3.0
    built_in_v: float = 0.7
    background_per_m3: float = 1e21
    surround_eps_r: float = 2.7
    c_contact_f: float = 0.0
    r_s_ohm: float = 0.0
    dark_a_per_m2: float = 0.0
    saturation_field_v_per_m: float = INGAAS_SATURATION_FIELD_V_PER_M

    #: the free geometry and its own bounds where none are given
    _GEOMETRY = (("absorber_m", (0.2e-6, 3.0e-6), "surface-illuminated diodes of 10 to 60 GHz"),
                 ("diameter_m", (8e-6, 60e-6), "surface-illuminated diodes of 10 to 60 GHz"))

    def __post_init__(self):
        for name in ("absorber_m", "diameter_m", "wavelength_m", "absorption_per_m", "eps_r", "v_e_m_per_s", "v_h_m_per_s",
                     "background_per_m3", "surround_eps_r") + (() if self.spacer_eps_r is None else ("spacer_eps_r",)):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a surface-illuminated photodiode's {name} is finite and above 0, not {v!r}")
        for name in ("p_spacer_m", "n_spacer_m", "bias_v", "built_in_v", "c_contact_f", "r_s_ohm", "dark_a_per_m2", "saturation_field_v_per_m"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"a surface-illuminated photodiode's {name} is finite and 0 or more, not {v!r}")
        for name in ("surface_reflectance", "back_reflectance"):
            if not 0 <= float(getattr(self, name)) <= 1:
                raise ValueError(f"a reflectance is in [0, 1], not {name} = {getattr(self, name)!r}")
        if not 0 < float(self.quantum_efficiency) <= 1:
            raise ValueError(f"a quantum efficiency is in (0, 1], not {self.quantum_efficiency!r}")
        if self.light_side not in ("n", "p"):
            raise ValueError(f"the light enters the 'n' or the 'p' side, not {self.light_side!r}")

    # ------------------------------------------------------------------ the light

    @property
    def absorbed_fraction(self) -> float:
        """(1 - R_s) (1 - exp(-alpha d)) (1 + R_b exp(-alpha d)), of the light on the surface."""
        x = float(self.absorption_per_m) * float(self.absorber_m)
        return (1 - float(self.surface_reflectance)) * -math.expm1(-x) * (1 + float(self.back_reflectance) * math.exp(-x))

    @property
    def responsivity_a_per_w(self) -> float:
        """eta (q lambda / h c) times :attr:`absorbed_fraction`, A/W; light that misses the disc is :func:`spot_capture`'s."""
        return float(quantum_responsivity_a_per_w(float(self.quantum_efficiency), float(self.wavelength_m))) * self.absorbed_fraction

    # ------------------------------------------------------------------ the junction

    @property
    def area_m2(self) -> float:
        """The junction's, m^2."""
        return math.pi * float(self.diameter_m) ** 2 / 4

    @property
    def drift_m(self) -> float:
        """D, the undoped layers' thickness, spacers and absorber, m."""
        return float(self.p_spacer_m) + float(self.absorber_m) + float(self.n_spacer_m)

    @property
    def eps_mean(self) -> float:
        """The layers' relative permittivity in series, D / sum(d_k / eps_k)."""
        s = float(self.eps_r if self.spacer_eps_r is None else self.spacer_eps_r)
        return self.drift_m / (float(self.absorber_m) / float(self.eps_r) + (float(self.p_spacer_m) + float(self.n_spacer_m)) / s)

    @property
    def punch_through_v(self) -> float:
        """The reverse bias that depletes the undoped layers, q N D^2 / (2 eps) - V_bi, V; 0 where the junction's own voltage does."""
        return max(0.0, self._depletion_total_v() - float(self.built_in_v))

    def _depletion_total_v(self) -> float:
        """q N D^2 / (2 eps), the whole voltage that depletes the undoped layers."""
        return ELEMENTARY_CHARGE_C * float(self.background_per_m3) * self.drift_m ** 2 / (2 * EPSILON_0 * self.eps_mean)

    @property
    def depleted(self) -> bool:
        """Whether the bias depletes the undoped layers."""
        return float(self.bias_v) >= self.punch_through_v

    def depletion_m(self, bias_v: float | None = None) -> float:
        """The depleted width at a bias (default the device's), at most D, m."""
        v = float(self.bias_v if bias_v is None else bias_v) + float(self.built_in_v)
        if v <= 0:
            raise ValueError("a reverse bias with the built-in voltage is above 0: the junction is forward biased")
        return min(self.drift_m, math.sqrt(2 * EPSILON_0 * self.eps_mean * v
                                           / (ELEMENTARY_CHARGE_C * float(self.background_per_m3))))

    def junction_capacitance_f(self, bias_v: float | None = None) -> float:
        """The junction's capacitance at a bias (default the device's): the plate over the depleted width with the edge's, F."""
        w = self.depletion_m(bias_v)
        return EPSILON_0 * self.area_m2 / w * (self.eps_mean + float(self.surround_eps_r) * (disc_edge_factor(self.diameter_m, w) - 1))

    @property
    def c_junction_f(self) -> float:
        """:meth:`junction_capacitance_f` at the device's bias, F."""
        return self.junction_capacitance_f()

    @property
    def c_pd_f(self) -> float:
        """The junction's and the contacts', F; no pad."""
        return self.c_junction_f + float(self.c_contact_f)

    @property
    def field_v_per_m(self) -> float:
        """The mean field across the depleted layers, (V + V_bi) / W, V/m."""
        return (float(self.bias_v) + float(self.built_in_v)) / self.depletion_m()

    @property
    def dark_current_a(self) -> float:
        """The density times the area, A."""
        return float(self.dark_a_per_m2) * self.area_m2

    # ------------------------------------------------------------------ the carriers

    def transit(self, f_hz) -> np.ndarray:
        """The carriers' transit response (module notes), complex, 1 at DC.

        Raises
        ------
        UnrealizableResponse
            Layers the bias does not deplete.
        """
        if not self.depleted:
            raise UnrealizableResponse(f"{float(self.bias_v):g} V does not deplete {self.drift_m * 1e6:.3g} um at "
                                       f"{float(self.background_per_m3) * 1e-6:.3g} per cm^3 (it takes {self.punch_through_v:.3g} V): light "
                                       "absorbed outside the field arrives by diffusion, which is not modelled")
        w = 2 * np.pi * np.asarray(f_hz, dtype=float)
        d, alpha = float(self.absorber_m), float(self.absorption_per_m)
        lit, other = ("p", "n") if self.light_side == "p" else ("n", "p")
        spacer = {"p": float(self.p_spacer_m), "n": float(self.n_spacer_m)}
        velocity = {"p": float(self.v_h_m_per_s), "n": float(self.v_e_m_per_s)}         # the carrier each side collects
        back = float(self.back_reflectance) * math.exp(-alpha * d)       # the returning light's share of what is absorbed
        out = np.zeros(w.shape, dtype=complex)
        for a, share in ((alpha, 1 / (1 + back)), (-alpha, back / (1 + back))):
            if share > 1e-300:                                       # an opaque absorber sends nothing back
                out = out + share * (_drift(a, d, spacer[lit], spacer[other], w / velocity[lit], 1)
                                     + _drift(a, d, spacer[lit], spacer[other], w / velocity[other], -1))
        return out / self.drift_m

    @property
    def transit_hz(self) -> float:
        """The transit response's -3 dB point, Hz."""
        return _f3db(self.transit, UNIFORM_TRANSIT_F3DB_TAU * max(float(self.v_e_m_per_s), float(self.v_h_m_per_s)) / self.drift_m)

    @property
    def transit_estimate_hz(self) -> float:
        """The textbook's estimate 0.45 v / D, v the carriers' harmonic mean velocity, Hz; for comparison only."""
        v = 2 / (1 / float(self.v_e_m_per_s) + 1 / float(self.v_h_m_per_s))
        return 0.45 * v / self.drift_m

    @property
    def transit_time_s(self) -> float:
        """The transit time whose uniform form has :attr:`transit_hz` (what the block takes), s."""
        return UNIFORM_TRANSIT_F3DB_TAU / self.transit_hz

    def response(self, f_hz, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> np.ndarray:
        """The transit response times the output circuit's into ``load_ohm`` with ``c_extra_f`` (a pad) beside the diode
        (:func:`~linkelf.core.signal.optical.photodetector.rc_response`), 1 at DC."""
        f = np.asarray(f_hz, dtype=float)
        return self.transit(f) * rc_response(f, c_pd_f=self.c_pd_f + float(c_extra_f), r_sh_ohm=r_sh_ohm, r_pd_ohm=float(self.r_s_ohm),
                                             load_ohm=load_ohm)

    def bandwidth_hz(self, *, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> float:
        """The -3 dB point of :meth:`response`, Hz."""
        return _f3db(lambda f: self.response(f, load_ohm=load_ohm, c_extra_f=c_extra_f, r_sh_ohm=r_sh_ohm), 2 * self.transit_hz)

    def trade(self, absorbers_m, *, load_ohm: float = 50.0, c_extra_f: float = 0.0) -> tuple:
        """What the absorber's thickness buys and costs: ``((d, responsivity, junction capacitance, transit -3 dB, bandwidth into the
        load), ...)``, the rest held."""
        out = []
        for d in absorbers_m:
            v = dataclasses.replace(self, absorber_m=float(d))
            out.append((float(d), v.responsivity_a_per_w, v.c_junction_f, v.transit_hz, v.bandwidth_hz(load_ohm=load_ohm, c_extra_f=c_extra_f)))
        return tuple(out)

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``: the geometry and what follows from it."""
        return (("absorber_m", float(self.absorber_m), "m"), ("diameter_m", float(self.diameter_m), "m"), ("drift_m", self.drift_m, "m"),
                ("c_junction_f", self.c_junction_f, "F"), ("c_contact_f", float(self.c_contact_f), "F"), ("c_pd_f", self.c_pd_f, "F"),
                ("responsivity_a_per_w", self.responsivity_a_per_w, "A/W"), ("transit_hz", self.transit_hz, "Hz"),
                ("r_s_ohm", float(self.r_s_ohm), "ohm"), ("dark_current_a", self.dark_current_a, "A"), ("area_m2", self.area_m2, "m^2"),
                ("punch_through_v", self.punch_through_v, "V"), ("field_v_per_m", self.field_v_per_m, "V/m"))

    # ------------------------------------------------------------------ the contract below the system level

    def free_variables(self, bounds=None) -> tuple:
        """The free geometry, seeded at this diode's, bounded by ``bounds`` (name to ``(low, high[, source])``) or the class's own."""
        b = dict(bounds or {})
        out = []
        for name, default, src in self._GEOMETRY:
            lo, hi, *rest = tuple(b.get(name, default)) + (src,)
            out.append(FreeVariable(name, float(getattr(self, name)), float(lo), float(hi), "m", str(rest[0])))
        return tuple(out)

    def realize(self, values=None) -> "SurfacePin":
        """The diode with its free geometry at ``values``, every other value held; with none, itself."""
        v = check_values(self.free_variables({n: (0.0, math.inf) for n, _, _ in self._GEOMETRY}), values)
        return dataclasses.replace(self, **v) if v else self

    def evaluate(self, values, f_hz) -> tuple:
        """``(responsivity, transit response, output admittance)`` of :meth:`realize` at ``values`` on ``f_hz``."""
        d = self.realize(values)
        f = np.asarray(f_hz, dtype=float)
        return d.responsivity_a_per_w, d.transit(f), 2j * np.pi * f * d.c_pd_f

    def check(self, *, bandwidth_hz: float | None = None, load_ohm: float = 50.0, c_extra_f: float = 0.0, r_sh_ohm: float = math.inf) -> tuple:
        """What the diode misses, each a reason, empty where nothing: layers not depleted; a mean field below
        ``saturation_field_v_per_m``; with ``bandwidth_hz``, a bandwidth into ``load_ohm`` below it."""
        if not self.depleted:
            return (f"{float(self.bias_v):g} V does not deplete the undoped layers, which take {self.punch_through_v:.3g} V",)
        out = []
        if self.field_v_per_m < float(self.saturation_field_v_per_m):
            out.append(f"the mean field is {self.field_v_per_m * 1e-5:.3g} kV/cm, below the {float(self.saturation_field_v_per_m) * 1e-5:.0f} its "
                       "carriers' velocities are given above: holes are slower there, electrons may be faster")
        if bandwidth_hz is not None:
            bw = self.bandwidth_hz(load_ohm=load_ohm, c_extra_f=c_extra_f, r_sh_ohm=r_sh_ohm)
            if bw < float(bandwidth_hz) * (1 - 1e-9):
                out.append(f"the photodiode's bandwidth into {load_ohm:g} ohm is {bw:.6g} Hz, below its {float(bandwidth_hz):.6g} Hz")
        return tuple(out)

    def photodetector(self, name: str, timebase, *, r_sh_ohm: float, shot_noise: bool = True):
        """The :class:`~linkelf.blocks.optical.detection.Photodetector` of this diode: its responsivity, dark current, capacitance,
        series resistance and a uniform transit term of :attr:`transit_time_s`, with ``r_sh_ohm`` across it. The uniform form has the
        device's -3 dB point; below it the two differ by at most a few hundredths of the response (the tests hold the number)."""
        from linkelf.blocks.optical.detection import Photodetector

        return Photodetector(name, timebase, responsivity_a_per_w=self.responsivity_a_per_w, dark_current_a=self.dark_current_a,
                             shot_noise=shot_noise, c_pd_f=self.c_pd_f, r_sh_ohm=float(r_sh_ohm), r_pd_ohm=float(self.r_s_ohm),
                             transit_time_s=self.transit_time_s, transit_form="uniform")

    @classmethod
    def from_response(cls, *, bandwidth_hz: float, spot_m: float, load_ohm: float = 50.0, c_extra_f: float = 0.0,
                      responsivity_a_per_w: float | None = None, capture: float = 0.99, absorber_range_m=(0.05e-6, 5e-6),
                      **rest) -> "SurfacePin":
        """The geometry a bandwidth into a load asks for: the smallest diameter that catches ``capture`` of a Gaussian spot of
        1/e^2 diameter ``spot_m``, so the least capacitance, and the thickest absorber that still meets ``bandwidth_hz`` into ``load_ohm``
        with ``c_extra_f`` beside it, so the most light. ``rest``: the class's other fields.

        Raises
        ------
        UnrealizableResponse
            A bandwidth above the best any thickness gives at that diameter (thinner is slowed by its capacitance, thicker by its
            transit); a ``responsivity_a_per_w`` the thickness that meets the bandwidth does not reach; layers the bias cannot deplete.
        """
        from scipy.optimize import brentq, minimize_scalar

        if not (float(bandwidth_hz) > 0 and float(spot_m) > 0 and 0 < float(capture) < 1):
            raise UnrealizableResponse(f"a bandwidth and a spot are above 0 and a captured share is in (0, 1), not {bandwidth_hz!r}, "
                                       f"{spot_m!r} and {capture!r}")
        diameter = float(spot_m) * math.sqrt(-math.log1p(-float(capture)) / 2)
        lo, hi = (float(x) for x in absorber_range_m)

        def at(d):
            return cls(absorber_m=float(d), diameter_m=diameter, **rest)

        if not at(lo).depleted:
            raise UnrealizableResponse(f"the bias does not deplete even an absorber of {lo * 1e6:.3g} um with its spacers")
        if not at(hi).depleted:
            hi = brentq(lambda d: at(d)._depletion_total_v() - float(at(d).bias_v) - float(at(d).built_in_v), lo, hi, xtol=1e-15)
            hi *= 1 - 1e-9                                               # just inside the depleted side

        def bw(d):
            return at(d).bandwidth_hz(load_ohm=load_ohm, c_extra_f=c_extra_f)

        grid = np.geomspace(lo, hi, 41)
        k = int(np.argmax([bw(d) for d in grid]))
        best = float(np.exp(minimize_scalar(lambda u: -bw(math.exp(u)), method="bounded", options={"xatol": 1e-6},
                                            bounds=(math.log(grid[max(k - 1, 0)]), math.log(grid[min(k + 1, 40)]))).x))
        peak = max((best, float(grid[k])), key=bw)
        if bw(peak) < float(bandwidth_hz):
            raise UnrealizableResponse(f"no absorber gives {float(bandwidth_hz) * 1e-9:.4g} GHz into {float(load_ohm):g} ohm at the "
                                       f"{diameter * 1e6:.3g} um that catch the spot: the best is {bw(peak) * 1e-9:.4g} GHz at {peak * 1e6:.3g} um, "
                                       "thinner being slowed by its capacitance and thicker by its transit; a smaller spot, load or pad raises it")
        d = hi if bw(hi) >= float(bandwidth_hz) else float(brentq(lambda x: bw(x) - float(bandwidth_hz), peak, hi, xtol=1e-14, rtol=1e-12))
        out = at(d)
        if responsivity_a_per_w is not None and out.responsivity_a_per_w < float(responsivity_a_per_w) * (1 - 1e-9):
            raise UnrealizableResponse(f"{float(bandwidth_hz) * 1e-9:.4g} GHz leaves an absorber of {d * 1e6:.3g} um at most, which gives "
                                       f"{out.responsivity_a_per_w:.3g} A/W, below {float(responsivity_a_per_w):g}; a reflecting far contact "
                                       "(back_reflectance) or a smaller load would let it")
        return out

    @classmethod
    def from_figures(cls, *, junction_capacitance_f: float, bandwidth_hz: float, load_ohm: float = 50.0, c_extra_f: float = 0.0,
                     **rest) -> "SurfacePin":
        """The geometry a published device must have, from its junction capacitance and its bandwidth into ``load_ohm`` with ``c_extra_f``
        beside it: the output circuit's share of the roll-off taken out, the absorber whose transit gives the rest, then the diameter
        that gives the capacitance. ``rest``: the class's other fields, the spacers among them.

        Raises
        ------
        UnrealizableResponse
            A bandwidth the capacitance alone does not reach, or that asks for layers thinner than the spacers or not depleted.
        """
        from scipy.optimize import brentq

        c, f = float(junction_capacitance_f), float(bandwidth_hz)
        if not (c > 0 and f > 0):
            raise UnrealizableResponse(f"a capacitance and a bandwidth are above 0, not {junction_capacitance_f!r} and {bandwidth_hz!r}")
        probe = cls(absorber_m=1e-6, diameter_m=1e-5, **rest)
        g = float(abs(rc_response(np.array([f]), c_pd_f=c + float(probe.c_contact_f) + float(c_extra_f), r_pd_ohm=float(probe.r_s_ohm),
                                  load_ohm=float(load_ohm))[0]))
        need = 2 ** -0.5 / g
        if need >= 1:
            raise UnrealizableResponse(f"{c * 1e15:.4g} fF into {float(load_ohm):g} ohm is already 3 dB down below {f * 1e-9:.4g} GHz: no transit "
                                       "response gives it")

        def short(d):                                                    # the bias is not asked of a trial thickness
            v = dataclasses.replace(probe, absorber_m=float(d), background_per_m3=1.0)
            return float(abs(v.transit(np.array([f]))[0])) - need

        lo, hi = 1e-9, 1e-6
        if short(lo) <= 0:
            raise UnrealizableResponse(f"the spacers alone are too thick for {f * 1e-9:.4g} GHz")
        while short(hi) > 0:
            hi *= 2
        d = float(brentq(short, lo, hi, xtol=1e-16, rtol=1e-13))

        def over(dia):
            return dataclasses.replace(probe, absorber_m=d, diameter_m=float(dia)).junction_capacitance_f() - c

        a, b = 1e-7, 1e-5
        while over(b) < 0:
            b *= 2
        out = dataclasses.replace(probe, absorber_m=d, diameter_m=float(brentq(over, a, b, xtol=1e-16, rtol=1e-13)))
        if not out.depleted:
            raise UnrealizableResponse(f"the {out.drift_m * 1e6:.3g} um the bandwidth asks for take {out.punch_through_v:.3g} V to deplete, more than "
                                       f"the {float(out.bias_v):g} V of bias")
        return out


def _f3db(fn, hi: float) -> float:
    """The first -3 dB point of a response ``fn(f)``, 1 at DC: a grid finds the first crossing, bisection the point."""
    from scipy.optimize import brentq

    def g(f):
        return float(abs(fn(np.array([f]))[0])) - 2 ** -0.5

    for _ in range(60):
        grid = np.linspace(0.0, hi, 65)
        below = np.flatnonzero(np.abs(fn(grid)) < 2 ** -0.5)
        if below.size:
            return float(brentq(g, grid[below[0] - 1], grid[below[0]], xtol=1e-3, rtol=1e-14))
        hi *= 2
    raise UnrealizableResponse("the response never falls 3 dB")
