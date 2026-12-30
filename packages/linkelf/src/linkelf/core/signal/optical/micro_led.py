"""Micro light-emitting diode (micro-LED): one pool of carriers behind a series resistance, still, small-signal and in time.

A light-emitting diode turns its carriers into light by themselves, with no threshold and no resonance. Its speed is that of the carriers' own recombination, which rises with their
density, and of the charge the junction takes to move them: at a low current density the second is as large as the first, and what drives the diode decides how fast it is.

**The carriers.** A drive puts n carriers per volume into the wells. They recombine without light in proportion to n and to n^3, and with light in proportion to n^2 and, through N_0, to n:

.. code-block:: text

    R(n) = A n + B n (n + N_0) + C n^3,     1 / tau(n) = dR/dn = A + B N_0 + 2 B n + 3 C n^2,     light = extraction (h c / lambda) V_w B n (n + N_0),

V_w the wells' volume, A what is lost in proportion to the carriers without light, and C n^3 Auger's process with whatever else grows as fast. The dynamics see A + B N_0 as one number; only the light tells its parts apart. With N_0 = 0 a wafer whose loss is linear
gives light as the current squared; with a large one, light as the current.

**N_0 is a fitted term, not a measured density.** It is written as holes that are in the wells before the drive, with which an electron would give light and which would fill their band beside the drive's own, since that is the simplest law with a linear light; a published light curve asks for such a term and says nothing of its cause.
If it were such holes, C n^3 could not be Auger's process alone: that would act on them too, and the C and N_0 fitted here would then give a linear loss C N_0^2 of four times the whole linear rate. The light falls behind the current at a high density as C n^3 takes over (the droop). ``extraction`` is the share of the wells' photons that leaves the
device, with the share of the current that reaches the wells in it: no paper here separates the two.

**The junction.** The carriers hold the junction's voltage, by the filling of one two-dimensional band each for the electrons and the holes, whose densities of states per area
N_c and N_v follow from their masses (N = m k T / (pi hbar^2)):

.. code-block:: text

    V_j(n) = V_0 + s (k T / q) [ ln(exp(n d / N_c) - 1) + ln(exp((n + N_0) d / N_v) - 1) ],

d a well's thickness, V_0 the well's transition, h c / (q lambda) unless given, s 1 but for a barrier's extra drop. So the junction's capacitance has two parts: the depletion layer's, and
the carriers' own q d n / V_j(n). Ahead of them stands the series resistance, all of it given per area, and across the terminals a fixed pad:

.. code-block:: text

    I = (V - V_j) / R_s,        I = C_dep dV_j/dt + q V_w (dn/dt + R(n)).

**The bandwidth's three regimes.** About a bias the junction is one pole, of the resistance R_s + R_source beside the carriers' own r = V_j'(n) tau / (q V_w), and of
C_dep + tau / r. At a high density r is small, the current is all that matters and the pole is the carriers' lifetime. At a low one r is large, the source holds the voltage
and the pole is that of (R_s + R_source) C_dep. Between them it has a **least** value. A diode measured from a 50 ohm analyzer therefore speeds up again as its current falls, which a lifetime alone, longest where the
carriers are few, cannot do; R_s C_dep does not depend on the diode's size, and the source's part grows with its area.

**Light that comes at once.** A published diode rolls off more slowly than one pole: some of its light follows the current well past the carriers' own rate. ``prompt_share`` is that share, s below: the light the present current would
give in the steady state, P_ss. The rest keeps the equations above, so

.. code-block:: text

    light(t) = (1 - s) P(n(t)) + s P_ss(I_w(t)),        I_w = q V_w (dn/dt + R(n)),

the same steady light, and about a bias a zero at 1 / (2 pi s tau). It is a description, not a mechanism: 0 unless a device's measured response asks for it.

**In time** (:func:`micro_led_new`, :func:`micro_led_read`). The drive is held over each sample and the light read at its middle, as the laser's is
(:mod:`~linkelf.core.signal.optical.vcsel`, whose :class:`~linkelf.core.signal.optical.vcsel.VcselPort` says what drives it). The port, its package and the pad are linear and stepped exactly for a junction's
voltage that is a straight line over the step; the junction's charge takes the trapezoidal rule with it, one unknown, solved to rounding. So a fast node asks for no finer step. The number of substeps is
set once, from the fastest rate up to four times the bias, and a sample's step reads nothing but the state before it: a record read in pieces is the record read at once, to the last bit.

**Its light has no phase.** It is spontaneous, some 20 nm wide in very many modes: a power, not a field. Its own noise is that of thermal light of so many modes (:meth:`MicroLedLaw.excess_rin`), some tens of dB
below the photodiode's shot noise, which is all a run draws.

Not modelled: heat (the figures hold at one temperature; the light's fall with the ambient is a measured table where a device has one, ``light_vs_ambient``), carriers that take time to reach the wells,
fill several unevenly or leave them again over the barriers (which would shorten a lifetime as a linear loss does), the wells' field and its screening, by which B and C move with n, current crowding, sidewall recombination, aging.

Published devices it is held against (:mod:`linkelf.profiles.micro_led`): B. Pezeshki et al., paper F3A.1, OFC 2021; B. Pezeshki, CS MANTECH 2022; one slide of a workshop at Hot Interconnects, 2025.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from linkelf.core import constants
from linkelf.core.noise.optical.thermal_light import light_modes, thermal_light_rin
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.vcsel import VcselPort

__all__ = ["MicroLedLaw", "MicroLedSteady", "MicroLedStream", "micro_led_new", "micro_led_read"]

_Q = ELEMENTARY_CHARGE_C
_H = constants.PLANCK_J_S
_HBAR = _H / (2 * math.pi)
_K = constants.BOLTZMANN_J_PER_K
_M0 = constants.ELECTRON_MASS_KG
_ZERO_C = 273.15


class MicroLedSteady(NamedTuple):
    """A steady state (:meth:`MicroLedLaw.steady`): scalars, or one array each over the currents asked for."""

    current_a: object
    voltage_v: object              # at the terminals
    power_w: object
    carriers_m3: object
    lifetime_s: object             # tau = dn / dR, what a small change of the carriers decays by
    junction_v: object
    efficiency: object             # photons out per electron in, the external quantum efficiency


@dataclass(frozen=True)
class MicroLedLaw:
    """A micro-LED (module notes): its size, its recombination, its junction and its light. Published devices': :func:`linkelf.profiles.micro_led.micro_led_law`.

    Parameters
    ----------
    diameter_m : float
        Of its round mesa.
    linear_per_s, radiative_m3_per_s, auger_m6_per_s : float
        A, what is lost without light in proportion to the carriers, B and C. 1e-10 cm^3/s is 1e-16 m^3/s, and 1e-30 cm^6/s is 1e-42 m^6/s.
    series_ohm_m2 : float
        The series resistance times the area: 1e-4 ohm cm^2 is 1e-8 ohm m^2.
    depletion_f_per_m2 : float
        The depletion layer's capacitance per area, constant: 1 fF/um^2 is 1e-3 F/m^2.
    extraction : float
        The share of the wells' photons that leaves, the injection's efficiency in it; above 0 and at most 1.
    wavelength_m, width_m : float
        The spectrum's centre and full width at half its height.
    well_m : float, default 3e-9
        A well's thickness.
    wells : int, default 1
        The wells the carriers share alike.
    pad_f : float, default 0
        A fixed capacitance across the terminals.
    turn_on_v : float, optional
        V_0; None: the photon's energy, h c / (q lambda).
    ideality : float, default 1
        s of the module notes.
    electron_mass, hole_mass : float, default 0.2 and 1.6
        In the wells' plane, over the free electron's.
    ambient_c : float, default 25
        The temperature the figures hold at, Celsius.
    background_per_m3 : float, default 0
        N_0, the light's part in proportion to the carriers, as a density: 1e19 per cm^3 is 1e25 per m^3. Fitted, not measured (module notes).
    prompt_share : float, default 0
        The share of the light that follows the current at once; 0 or more and below 1.
    light_vs_ambient : tuple of (float, float), default ()
        ``(Celsius, light over that at ambient_c)`` pairs, the ambient rising: a measured table, read between its points by a straight line.

    Raises
    ------
    ValueError
        A value out of its range.

    Examples
    --------
    >>> led = MicroLedLaw(10e-6, 2.7e9, 9e-17, 6e-42, 1.3e-8, 6.4e-3, 0.3, 420e-9, 20e-9)
    >>> s = led.steady(1e-3)
    >>> round(s.voltage_v, 2), round(s.power_w * 1e6)                       # V, uW
    (3.08, 157)
    >>> [round(led.bandwidth_hz(i, port=VcselPort(r_ohm=50.0)) / 1e9, 2) for i in (1e-5, 4e-4, 5e-3)]        # least between the two regimes
    [1.34, 0.73, 2.04]
    """

    diameter_m: float
    linear_per_s: float
    radiative_m3_per_s: float
    auger_m6_per_s: float
    series_ohm_m2: float
    depletion_f_per_m2: float
    extraction: float
    wavelength_m: float
    width_m: float
    well_m: float = 3e-9
    wells: int = 1
    pad_f: float = 0.0
    turn_on_v: float | None = None
    ideality: float = 1.0
    electron_mass: float = 0.2
    hole_mass: float = 1.6
    ambient_c: float = 25.0
    background_per_m3: float = 0.0
    prompt_share: float = 0.0
    light_vs_ambient: tuple = ()

    def __post_init__(self):
        above = ("diameter_m", "radiative_m3_per_s", "series_ohm_m2", "depletion_f_per_m2", "extraction", "wavelength_m", "width_m", "well_m", "ideality", "electron_mass", "hole_mass")
        for name in above + (() if self.turn_on_v is None else ("turn_on_v",)):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a micro-LED's {name} is finite and above 0, not {v!r}")
        for name in ("linear_per_s", "auger_m6_per_s", "pad_f", "background_per_m3"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"a micro-LED's {name} is finite and 0 or more, not {v!r}")
        if self.extraction > 1:
            raise ValueError(f"extraction is a share, at most 1, not {self.extraction!r}")
        if not 0 <= self.prompt_share < 1:
            raise ValueError(f"prompt_share is a share, 0 or more and below 1, not {self.prompt_share!r}")
        if int(self.wells) != self.wells or self.wells < 1:
            raise ValueError(f"wells is a whole number of 1 or more, not {self.wells!r}")
        if not self.ambient_c > -_ZERO_C:
            raise ValueError(f"ambient_c is a temperature in Celsius, not {self.ambient_c!r}")
        table = tuple((float(t), float(x)) for t, x in self.light_vs_ambient)
        if table:
            t = [r[0] for r in table]
            if len(t) < 2 or any(b <= a for a, b in zip(t, t[1:])) or min(x for _, x in table) <= 0 or not t[0] <= self.ambient_c <= t[-1]:
                raise ValueError("light_vs_ambient takes two or more pairs, the ambient rising past ambient_c and the light above 0")
            if abs(float(np.interp(self.ambient_c, t, [r[1] for r in table])) - 1) > 1e-6:
                raise ValueError("light_vs_ambient is over the light at ambient_c, and so 1 there")
        object.__setattr__(self, "light_vs_ambient", table)

    # ------------------------------------------------------------------ what follows from the geometry

    @property
    def area_m2(self) -> float:
        return math.pi * self.diameter_m ** 2 / 4

    @property
    def series_ohm(self) -> float:
        return self.series_ohm_m2 / self.area_m2

    @property
    def depletion_f(self) -> float:
        return self.depletion_f_per_m2 * self.area_m2

    @property
    def transition_v(self) -> float:
        """V_0, V."""
        return _H * SPEED_OF_LIGHT_M_S / (_Q * self.wavelength_m) if self.turn_on_v is None else float(self.turn_on_v)

    @property
    def _charge(self) -> float:
        """q V_w, C m^3: a density's charge."""
        return _Q * self.area_m2 * self.well_m * self.wells

    @property
    def _filling(self) -> tuple:
        """(s k T / q, N_c / d, N_v / d), V and 1/m^3."""
        kt = _K * (self.ambient_c + _ZERO_C)
        states = kt * _M0 / (math.pi * _HBAR ** 2) / self.well_m
        return self.ideality * kt / _Q, self.electron_mass * states, self.hole_mass * states

    @property
    def watts_per_n2(self) -> float:
        """The light over n (n + N_0) at ``ambient_c``, W m^6."""
        return self.extraction * _H * SPEED_OF_LIGHT_M_S / self.wavelength_m * self.area_m2 * self.well_m * self.wells * self.radiative_m3_per_s

    @property
    def _linear_rate(self) -> float:
        """A + B N_0, 1/s."""
        return self.linear_per_s + self.radiative_m3_per_s * self.background_per_m3

    def recombination(self, n):
        """R(n), 1/(m^3 s)."""
        return ((self.auger_m6_per_s * n + self.radiative_m3_per_s) * n + self._linear_rate) * n

    def light(self, n):
        """The light n carriers give in the steady state, W, at ``ambient_c``."""
        return self.watts_per_n2 * n * (n + self.background_per_m3)

    def recombination_rate(self, n):
        """dR/dn = 1 / tau, 1/s."""
        return (3 * self.auger_m6_per_s * n + 2 * self.radiative_m3_per_s) * n + self._linear_rate

    def junction_voltage(self, n):
        """V_j(n), V."""
        v, c, h = self._filling
        n = np.asarray(n, dtype=float)
        return self.transition_v + v * (np.log(np.expm1(n / c)) + np.log(np.expm1((n + self.background_per_m3) / h)))

    def junction_slope(self, n):
        """dV_j/dn, V m^3."""
        v, c, h = self._filling
        n = np.asarray(n, dtype=float)
        return v * ((1 + 1 / np.expm1(n / c)) / c + (1 + 1 / np.expm1((n + self.background_per_m3) / h)) / h)

    def light_factor(self, ambient_c: float | None = None) -> float:
        """The light at an ambient over that at the law's own, from ``light_vs_ambient``.

        Raises
        ------
        ValueError
            An ambient the law has no figure for.
        """
        if ambient_c is None or float(ambient_c) == self.ambient_c:
            return 1.0
        t = [r[0] for r in self.light_vs_ambient]
        if not t or not t[0] <= ambient_c <= t[-1]:
            raise ValueError(f"this micro-LED's figures hold at {self.ambient_c:g} C" + (f", and its light is known from {t[0]:g} to {t[-1]:g} C" if t else "") + f": nothing says what it does at {float(ambient_c):g} C")
        return float(np.interp(ambient_c, t, [r[1] for r in self.light_vs_ambient]))

    # ------------------------------------------------------------------ still

    def carriers(self, current_a: float) -> float:
        """n where the recombination takes a current, 1/m^3."""
        i = float(current_a)
        if not (math.isfinite(i) and i > 0):
            raise ValueError("a micro-LED's steady state takes finite currents above 0")
        r = i / self._charge
        n = min(r / self._linear_rate if self._linear_rate else math.inf, math.sqrt(r / self.radiative_m3_per_s))          # above the root: Newton comes down to it, as R is convex
        for _ in range(200):
            step = (self.recombination(n) - r) / self.recombination_rate(n)
            n -= step
            if abs(step) <= 4e-16 * n:
                break
        return n

    def steady(self, current_a, ambient_c: float | None = None) -> MicroLedSteady:
        """The steady state at a current above 0, or at each of an array of them.

        Raises
        ------
        ValueError
            A current not above 0, or an ambient the law has no figure for.
        """
        i = np.asarray(current_a, dtype=float)
        n = np.array([self.carriers(x) for x in i.ravel()]).reshape(i.shape)
        vj, p = self.junction_voltage(n), self.light_factor(ambient_c) * self.light(n)
        out = (i, vj + self.series_ohm * i, p, n, 1 / self.recombination_rate(n), vj, p / i * _Q * self.wavelength_m / (_H * SPEED_OF_LIGHT_M_S))
        return MicroLedSteady(*(x if i.ndim else float(x) for x in out))

    def current_density(self, current_a: float) -> float:
        """J, A/m^2; 1 kA/cm^2 is 1e7."""
        return float(current_a) / self.area_m2

    # ------------------------------------------------------------------ about a bias

    def _linear(self, current_a: float, port: VcselPort):
        """The equations about a bias: (A, dx/dt per ampere of the source, dP/dx, the prompt light's zero in s), the junction's voltage last."""
        n = self.carriers(current_a)
        slope, rate = float(self.junction_slope(n)), self.recombination_rate(n)
        whole = self.depletion_f + self._charge / slope
        leak, rs, g = self._charge * rate / slope, self.series_ohm, port.conductance()
        net = _network(port, self.pad_f)
        if net is None:
            share = 1 / (1 + g * rs)
            a, b = np.array([[-(leak + g * share) / whole]]), np.array([share / whole])
        else:
            m, drive, draw = net
            k = len(drive)
            a, b = np.zeros((k + 1, k + 1)), np.append(drive, 0.0)
            a[:k, :k] = m
            a[:k, k - 1] += draw / rs
            a[:k, k] = -draw / rs
            a[k, k - 1], a[k, k] = 1 / (rs * whole), -(1 / rs + leak) / whole
        out = np.zeros(len(b))
        out[-1] = self.watts_per_n2 * (2 * n + self.background_per_m3) / slope
        return a, b, out, self.prompt_share / rate

    def small_signal(self, f_hz, current_a: float, ambient_c: float | None = None, *, port: VcselPort = VcselPort(), thermal: bool = False) -> np.ndarray:
        """The light's response to the drive about a bias, W per A of the port's source current; for a source of open-circuit voltage v behind R, divide by R for W/V.

        ``thermal`` is taken for the laser's sake and changes nothing: no heat is modelled.
        """
        a, b, out, zero_s = self._linear(current_a, port)
        f = np.asarray(f_hz, dtype=float)
        s = 2j * np.pi * f.reshape(-1, 1, 1) * np.eye(len(b)) - a
        slow = (np.linalg.solve(s, np.broadcast_to(b, (f.size, len(b)))[..., None])[..., 0] @ out).reshape(f.shape)
        return self.light_factor(ambient_c) * slow * (1 + 2j * np.pi * f * zero_s)

    def impedance(self, f_hz, current_a: float, ambient_c: float | None = None, *, thermal: bool = False) -> np.ndarray:
        """Its impedance at its terminals about a bias, ohm."""
        n, w = self.carriers(current_a), 2j * np.pi * np.asarray(f_hz, dtype=float)
        slope = float(self.junction_slope(n))
        z = self.series_ohm + 1 / (self._charge * self.recombination_rate(n) / slope + w * (self.depletion_f + self._charge / slope))
        return z / (1 + w * self.pad_f * z)

    def bandwidth_hz(self, current_a: float, ambient_c: float | None = None, *, port: VcselPort = VcselPort(), drop_db: float = 3.0, electrical: bool = True) -> float:
        """Where the response has fallen by ``drop_db`` from its value at low frequency; ``electrical`` as :meth:`~linkelf.core.signal.optical.vcsel.VcselLaw.bandwidth_hz`'s:
        True reads 20 log10 of the light's response, as a network analyzer behind a photodiode shows it, False 10 log10; inf where it never falls so far."""
        from scipy.optimize import brentq

        h0 = abs(complex(self.small_signal(np.array([0.0]), current_a, port=port)[0]))
        level = h0 * 10 ** (-drop_db / (20.0 if electrical else 10.0))

        def over(f):
            return abs(complex(self.small_signal(np.array([f]), current_a, port=port)[0])) - level

        hi = 1e6
        while over(hi) > 0:
            hi *= 1.5
            if hi > 1e13:                                                   # light that comes at once never falls so far
                return math.inf
        return float(brentq(over, hi / 1.5, hi, rtol=1e-12))

    def with_bandwidth(self, bandwidth_hz: float, current_a: float, *, port: VcselPort = VcselPort(r_ohm=50.0), least_m: float = 2e-6, most_m: float = 100e-6) -> "MicroLedLaw":
        """This device made in the largest diameter that gives a bandwidth at a current from a source: how a link's rate sets the size. The smaller the diode, the denser its current.

        Raises
        ------
        UnrealizableResponse
            No diameter between ``least_m`` and ``most_m`` gives it, with the most any gives.
        """
        from scipy.optimize import brentq

        def over(log_d):
            return dataclasses.replace(self, diameter_m=math.exp(log_d)).bandwidth_hz(current_a, port=port) - bandwidth_hz

        grid = np.linspace(math.log(most_m), math.log(least_m), 41)
        got = [over(x) for x in grid]
        for k, x in enumerate(got):
            if x >= 0:
                d = grid[0] if k == 0 else brentq(over, grid[k], grid[k - 1], xtol=1e-12)
                return dataclasses.replace(self, diameter_m=math.exp(d))
        best = int(np.argmax(got))
        raise UnrealizableResponse(f"at {current_a * 1e3:.4g} mA no diameter from {least_m * 1e6:g} to {most_m * 1e6:g} um gives {bandwidth_hz / 1e9:.4g} GHz: the most is "
                                   f"{(got[best] + bandwidth_hz) / 1e9:.4g} GHz, at {math.exp(grid[best]) * 1e6:.3g} um")

    def excess_rin(self, numerical_aperture: float = 1.0) -> float:
        """Its light's own intensity noise in a cone, 1/Hz one-sided, above shot noise (:func:`~linkelf.core.noise.optical.thermal_light.thermal_light_rin`): the fewer modes a link takes, the more."""
        return thermal_light_rin(self.width_m, self.wavelength_m, light_modes(self.area_m2, numerical_aperture, self.wavelength_m))

    def figures(self, current_a: float, *, port: VcselPort = VcselPort(r_ohm=50.0)) -> tuple:
        """``((name, value, unit), ...)`` at a current."""
        s = self.steady(current_a)
        slope = float(self.junction_slope(s.carriers_m3))
        return (("current_density", self.current_density(current_a), "A/m^2"), ("carriers", s.carriers_m3, "1/m^3"), ("voltage", s.voltage_v, "V"), ("power", s.power_w, "W"),
                ("efficiency", s.efficiency, ""), ("lifetime", s.lifetime_s, "s"), ("series_resistance", self.series_ohm, "ohm"),
                ("junction_resistance", slope * s.lifetime_s / self._charge, "ohm"), ("depletion_capacitance", self.depletion_f, "F"), ("carriers_capacitance", self._charge / slope, "F"),
                ("bandwidth", self.bandwidth_hz(current_a, port=port), "Hz"), ("excess_rin", self.excess_rin(), "1/Hz"))


def _network(port: VcselPort, pad_f: float):
    """The port up to the diode's terminals as (A, drive, draw), its states about the bias and the terminals' voltage last; None where no charge is stored there."""
    port.conductance()
    net = port.network(pad_f)
    if net is not None:
        return net.a, net.drive, net.draw
    c = port.shunt_f(pad_f)
    if not c > 0:
        return None
    return np.array([[-port.conductance() / c]]), np.array([1 / c]), np.array([-1 / c])


# ------------------------------------------------------------------ in time


class _Plan(NamedTuple):
    law: MicroLedLaw
    bias_a: float
    n_b: float
    vj_b: float
    light: float                   # the ambient's share of the light
    substeps: int
    h_s: float
    g: float                       # the port's conductance, where no charge is stored
    steps: tuple | None            # the port's exact step: rows of the state's matrix, the drive's column, the junction's two; then the same of the terminals' mean over the step


class MicroLedStream(NamedTuple):
    """A micro-LED between reads (:func:`micro_led_new`, :func:`micro_led_read`): data, so reading it does not change it."""

    plan: object
    carriers_m3: float
    port: tuple                    # the port's states about the bias, the terminals' voltage last; () where it stores nothing
    count: int                     # samples read

    @property
    def substeps(self) -> int:
        """Substeps per sample."""
        return self.plan.substeps


def micro_led_new(law: MicroLedLaw, fs_hz: float, bias_a: float, *, ambient_c: float | None = None, port: VcselPort = VcselPort(), substeps: int | None = None) -> MicroLedStream:
    """A micro-LED at rest at its bias, ready to be driven by :func:`micro_led_read`.

    Parameters
    ----------
    law : MicroLedLaw
    fs_hz : float
        Sample rate.
    bias_a : float
        The bias current, above 0.
    ambient_c : float, optional
        None: the law's.
    port : VcselPort
        What drives it (default: an ideal current source).
    substeps : int, optional
        Per sample, even; None: each a twentieth of the junction's time constant at four times the bias, or less.

    Raises
    ------
    ValueError
        A rate or a bias not above 0, a port :class:`~linkelf.core.signal.optical.vcsel.VcselPort` refuses, substeps that are not an even number of 2 or more, an ambient the law has no figure for.

    Examples
    --------
    >>> led = MicroLedLaw(10e-6, 2.7e9, 9e-17, 6e-42, 1.3e-8, 6.4e-3, 0.3, 420e-9, 20e-9)
    >>> s = micro_led_new(led, 128e9, 1e-3)
    >>> p, s = micro_led_read(s, np.repeat([-0.5e-3, 0.5e-3], 2000))
    >>> np.allclose(p[[1999, 3999]], led.steady([0.5e-3, 1.5e-3]).power_w, rtol=1e-9)                   # settled
    True
    """
    if not (math.isfinite(fs_hz) and fs_hz > 0 and math.isfinite(bias_a) and bias_a > 0):
        raise ValueError("a micro-LED's stream takes a sample rate and a bias current above 0")
    if substeps is not None and not (int(substeps) == substeps and substeps >= 2 and substeps % 2 == 0):
        raise ValueError(f"substeps is an even number of 2 or more, not {substeps!r}")
    n_b, g, net = law.carriers(bias_a), port.conductance(), _network(port, law.pad_f)
    if substeps is None:
        n = law.carriers(4 * bias_a)
        slope = float(law.junction_slope(n))
        rate = (1 / law.series_ohm + law._charge * law.recombination_rate(n) / slope) / (law.depletion_f + law._charge / slope)
        substeps = 2 * max(1, math.ceil(10 * rate / fs_hz))
    h, steps = 1 / (fs_hz * substeps), None
    if net is not None:
        m, drive, draw = net[0].copy(), net[1], net[2] / law.series_ohm
        m[:, -1] += draw
        p1, p2, p3 = _phis(h * m)
        steps = (tuple(map(tuple, (np.eye(len(drive)) + h * m @ p1).tolist())), *(tuple((h * x).tolist()) for x in (p1 @ drive, (p2 - p1) @ draw, -p2 @ draw)),
                 tuple(p1[-1].tolist()), *(float(h * x[-1]) for x in (p2 @ drive, (p3 - p2) @ draw, -p3 @ draw)))
    vj_b = float(law.junction_voltage(n_b))
    plan = _Plan(law, float(bias_a), n_b, vj_b, law.light_factor(ambient_c), int(substeps), h, g, steps)
    return MicroLedStream(plan, n_b, () if net is None else (0.0,) * len(net[1]), 0)


def _phis(m: np.ndarray) -> tuple:
    """phi_1, phi_2 and phi_3 of a matrix, phi_k(M) = Int_0^1 e^((1 - t) M) t^(k - 1) / (k - 1)! dt, from one exponential of a block matrix."""
    from scipy.linalg import expm

    n = m.shape[0]
    block = np.zeros((4 * n, 4 * n))
    block[:n, :n] = m
    block[np.arange(3 * n), np.arange(n, 4 * n)] = 1.0
    e = expm(block)
    return e[:n, n:2 * n], e[:n, 2 * n:3 * n], e[:n, 3 * n:]


def micro_led_read(stream: MicroLedStream, drive_a) -> tuple[np.ndarray, MicroLedStream]:
    """Drive a micro-LED with a record of its port's source current, about the bias, each value held over its sample.

    Returns
    -------
    (numpy.ndarray, MicroLedStream)
        The light in W at each sample's middle, and the stream after the record. An ideal current source cannot pull the current below 0; it is held there.

    Raises
    ------
    ValueError
        A drive that is not finite.
    """
    x = np.asarray(drive_a, dtype=float).ravel()
    if x.size == 0:
        return np.empty(0), stream
    if not np.all(np.isfinite(x)):
        raise ValueError("a micro-LED's drive is finite")
    plan, log, expm1 = stream.plan, math.log, math.expm1
    law, i_b, vj_b, h, g, steps, nsub = plan.law, plan.bias_a, plan.vj_b, plan.h_s, plan.g, plan.steps, plan.substeps
    a, b, c, n0 = law._linear_rate, law.radiative_m3_per_s, law.auger_m6_per_s, law.background_per_m3
    b2, c3, half = 2 * b, 3 * c, 0.5 * h
    v_t, nc, nv = law._filling
    v_0, q, cd, rs = law.transition_v - vj_b, law._charge, law.depletion_f, law.series_ohm
    grs = 1.0 / rs
    n, y = stream.carriers_m3, stream.port
    mid, seen, before, after = nsub // 2, [], [], []
    share = 1.0 / (1.0 + g * rs)
    ideal = steps is None and g == 0.0
    if steps is not None:
        rows, f, e0, e1, mean, mf, m0, m1 = steps
        k1 = (2.0 * m1 - 1.0) * grs                                         # the current's mean over the step is (i + k0 + k1 u) / 2, u the junction's voltage at its end
        i = i_b
    else:
        k1 = -g * share
    u = v_0 + v_t * (log(expm1(n / nc)) + log(expm1((n + n0) / nv)))          # the junction's voltage about the bias
    charge, spent = cd * u + q * n, q * ((c * n + b) * n + a) * n
    for d in x.tolist():
        move = 0.0                                                            # the guess starts anew: a sample reads nothing but the state
        if ideal:
            i = i_b + d if i_b + d > 0.0 else 0.0
            k0 = i
        elif steps is None:
            k0 = i_b + d * share
            i = k0 + k1 * u
        for k in range(nsub):
            if k == mid:
                seen.append(n)
                before.append(last)
            last = n
            if steps is not None:
                k0 = i_b + (2.0 * (sum(map(_times, mean, y)) + d * mf + u * m0) - u) * grs
                y = [sum(map(_times, row, y)) + d * w + u * z for row, w, z in zip(rows, f, e0)]               # but for the junction's end
            want = charge + half * (i + k0 - spent)
            m = n + move
            if m <= 0.2 * n:
                m = 0.2 * n
            for _ in range(60):
                full_c, full_v = expm1(m / nc), expm1((m + n0) / nv)
                u = v_0 + v_t * (log(full_c) + log(full_v))
                slope = v_t * ((1.0 + 1.0 / full_c) / nc + (1.0 + 1.0 / full_v) / nv)
                spent = q * ((c * m + b) * m + a) * m
                step = (cd * u + q * m + half * (spent - k1 * u) - want) / (cd * slope + q + half * (q * ((c3 * m + b2) * m + a) - k1 * slope))
                m = m - step if step < 0.8 * m else 0.2 * m
                if abs(step) < 1e-7 * m:                                     # the step squared is past rounding
                    break
            move, n = m - n, m
            if k == mid:
                after.append(n)
            u = v_0 + v_t * (log(expm1(n / nc)) + log(expm1((n + n0) / nv)))
            charge, spent = cd * u + q * n, q * ((c * n + b) * n + a) * n
            if steps is None:
                i = k0 + k1 * u
            else:
                y = [w + z * u for w, z in zip(y, e1)]
    n_mid = np.array(seen)
    light = law.light(n_mid)
    if law.prompt_share:                                                    # the wells' current about the sample's middle, by the steps to either side
        into = q * ((np.array(after) - np.array(before)) / (2 * h) + law.recombination(n_mid))
        light = (1 - law.prompt_share) * light + law.prompt_share * _still_light(law, into)
    return light * plan.light, stream._replace(carriers_m3=n, port=tuple(y), count=stream.count + x.size)


def _still_light(law: MicroLedLaw, current_a: np.ndarray) -> np.ndarray:
    """The steady light of currents into the wells, W: 0 where they are 0 or below. Newton's steps on the whole record, from above, as :meth:`MicroLedLaw.carriers`."""
    r = np.maximum(current_a, 0.0) / law._charge
    n = np.sqrt(r / law.radiative_m3_per_s)
    if law._linear_rate:
        n = np.minimum(n, r / law._linear_rate)
    for _ in range(200):
        step = (law.recombination(n) - r) / np.maximum(law.recombination_rate(n), 1e-300)
        n = n - step
        if np.all(np.abs(step) <= 1e-12 * n):
            break
    return law.light(n)


def _times(a, b):
    return a * b
