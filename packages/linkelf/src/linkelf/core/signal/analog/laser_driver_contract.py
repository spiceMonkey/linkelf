"""A laser driver's topology contract: what a :class:`~linkelf.blocks.analog.LaserDriver` asks of any circuit it
holds, and the response, the loading and the package that go with it.

A directly modulated laser is a load of its own kind: it carries its bias all the time, it takes its modulation as a current, and its voltage follows a
curve. So neither a driver that assumes a matched line nor one that charges a capacitance fits it.

**The system level** (:class:`LaserDriverResponse`): the modulation current peak to peak in the laser at its settled levels, its bias, the bit rate and, if
one is asked, the slowest edge. **The loading** (:class:`LaserLoad`): the laser's law, whatever its equations
(:class:`~linkelf.core.signal.optical.vcsel.VcselLaw`), read for V(I) at the two levels and the bias, dV/dI and its capacitance; and the package
between the two (:class:`LaserPackage`): the pad at the driver's end, a series resistance and inductance, the capacitance at the laser's end.

**One small circuit, whichever the topology.** The driver is a port, a current i behind R (a peaking coil L_p in series with it) with C across it; the package
follows; the laser is R_d = dV/dI with C_d across it. With C_1 = C + the pad at the driver, C_2 = C_d + the capacitance at the laser, r and L the package's, the step of the
laser's current has the first moment

    m_1 = C_1 (R || (r + R_d)) + C_2 (R_d || (r + R)) + L / (R + r + R_d) - L_p (r + R_d) / (R (R + r + R_d)),

and with the poles before the port, tau = m_1 + their time constants. Its 20 to 80 % edge is ln 4 tau for one pole, the closed form a circuit is derived from; the exact
edge of the linear network is beside it (:meth:`LaserDriverCircuit.edge_exact_s`), as where the coils ring the two part. The levels are exact, from V(I); a run solves
the port, the package and the laser's own equations together (:class:`~linkelf.blocks.optical.Vcsel`).

**What may already be in the laser's figures.** A laser's published response is measured at its own pads, so the capacitance fitted to it holds the pad and the mesa. A package
adds what lies beyond: its landing, its bump or wire, the driver's pad.

**The bias** is a current a slow loop holds. The loop's own dynamics are not modelled. :meth:`LaserLoad.bias_move_a` says why there is one: how far the current would move over a range of
ambient temperatures at a fixed voltage.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import CircuitFigures, Figure
from linkelf.core.signal.analog.driver_contract import LN4, crossing_time, time_in_band

__all__ = ["LaserPackage", "LaserLoad", "LaserDriverResponse", "LaserDriverFigures", "LaserDriverCircuit"]


class LaserPackage(NamedTuple):
    """What joins a driver to its laser: a flip-chip bump, a bond wire. Published and assumed values: :func:`linkelf.profiles.vcsel.laser_package`.

    Attributes
    ----------
    r_ohm, l_h : float, default 0
        In series, the return path's with them.
    c_laser_f : float, default 0
        The capacitance at its laser end beyond the laser's own.
    c_driver_f : float, default 0
        The capacitance at its driver end, the driver's pad, beyond the driver's devices.
    name : str
    """

    r_ohm: float = 0.0
    l_h: float = 0.0
    c_laser_f: float = 0.0
    c_driver_f: float = 0.0
    name: str = ""

    def check(self) -> "LaserPackage":
        """Itself.

        Raises
        ------
        ValueError
            A value that is not finite and 0 or more, or a series resistance with no inductance.
        """
        if not all(math.isfinite(x) and x >= 0 for x in self[:4]):
            raise ValueError(f"a laser's package takes a finite resistance, inductance and capacitances of 0 or more, not {self}")
        if self.r_ohm > 0 and not self.l_h > 0:
            raise ValueError("a package's resistance comes with its inductance: give both, or put the resistance in the driver")
        return self


class LaserDriverResponse(NamedTuple):
    """A laser driver's system level.

    Attributes
    ----------
    swing_a : float
        The laser's modulation current at its settled levels, peak to peak, A.
    bias_a : float
        Its mean, A: the levels lie half the swing on either side.
    f_b_hz : float
        The bit rate, Hz, which its power is at.
    edge_s : float, optional
        Asked of a circuit: the slowest 20 to 80 % edge of the laser's current it may have (None: any). Given by one: its own, by the closed form.
    """

    swing_a: float
    bias_a: float
    f_b_hz: float
    edge_s: float | None = None

    @property
    def levels_a(self) -> tuple:
        """(low, high), A."""
        return self.bias_a - self.swing_a / 2, self.bias_a + self.swing_a / 2

    def check(self) -> "LaserDriverResponse":
        """Itself.

        Raises
        ------
        ValueError
            A value not above 0, or a low level at or below 0: the laser would be cut off.
        """
        values = [self.swing_a, self.bias_a, self.f_b_hz, *([] if self.edge_s is None else [self.edge_s])]
        if not all(math.isfinite(x) and x > 0 for x in values):
            raise ValueError(f"a laser driver's response has a swing, a bias, a bit rate and, if any, an edge above 0, not {self}")
        if not self.levels_a[0] > 0:
            raise ValueError(f"a swing of {self.swing_a * 1e3:.4g} mA about {self.bias_a * 1e3:.4g} mA cuts the laser off in its low level")
        return self


class LaserLoad(NamedTuple):
    """What a laser driver drives: a laser's law and the package before it.

    Attributes
    ----------
    law : VcselLaw
        The laser's own; through the tool server a published device's name will do. Any law with ``steady(current_a, ambient_c)`` and ``impedance(f_hz, current_a, ambient_c, thermal=False)``.
    package : LaserPackage
        What joins the two: a series resistance and inductance and the capacitance at either end; through the tool server ``"flip_chip_bump"`` or ``"wirebond"`` will do.
    ambient_c : float, optional
        The ambient temperature, Celsius; None: the law's.

    Examples
    --------
    >>> from linkelf.profiles.vcsel import laser_package, vcsel_law
    >>> load = LaserLoad(vcsel_law("micro_1060nm_3um"), laser_package("flip_chip_bump"))
    >>> round(load.voltage_v(5e-3), 2), round(load.slope_ohm(5e-3)), round(load.capacitance_f(5e-3) * 1e15, 1)
    (3.16, 312, 40.0)
    """

    law: object
    package: LaserPackage = LaserPackage()
    ambient_c: float | None = None

    def voltage_v(self, current_a: float, ambient_c: float | None = None) -> float:
        """V(I) across the laser, its own heat settled."""
        return float(self.law.steady(float(current_a), self.ambient_c if ambient_c is None else ambient_c).voltage_v)

    def current_a(self, voltage_v: float) -> float:
        """I at a voltage across the laser, A: 0 where it is below what a nanoampere takes."""
        from scipy.optimize import brentq

        lo, hi = 1e-9, 1e-4
        if self.voltage_v(lo) >= voltage_v:
            return 0.0
        while self.voltage_v(hi) < voltage_v:
            lo, hi = hi, 1.5 * hi
        return float(brentq(lambda i: self.voltage_v(i) - voltage_v, lo, hi, xtol=1e-12))

    def slope_ohm(self, current_a: float) -> float:
        """dV/dI at a current, ohm, at the speed of data: the temperature held."""
        return float(1.0 / (1.0 / self._impedance(1e6, current_a)).real)

    def capacitance_f(self, current_a: float) -> float:
        """The laser's own capacitance at its terminals, F: the slope of its admittance at low frequency."""
        f = 1e8
        return max(float((1.0 / self._impedance(f, current_a)).imag / (2 * math.pi * f)), 0.0)

    def _impedance(self, f_hz, current_a) -> complex:
        return complex(self.law.impedance(np.array([f_hz]), float(current_a), self.ambient_c, thermal=False)[0])

    def bias_move_a(self, current_a: float, ambient_c: tuple, series_ohm: float = 0.0) -> float:
        """How far the laser's current moves between two ambient temperatures at a fixed voltage behind ``series_ohm``, A: the voltage that gives ``current_a`` at the first. nan where the law's V(I) does
        not follow the temperature: such a law says nothing about it, which is not the same as no move."""
        from scipy.optimize import brentq

        cold, hot = (float(t) for t in ambient_c)
        at_cold, at_hot = self.voltage_v(current_a, cold), self.voltage_v(current_a, hot)
        if at_cold == at_hot:
            return math.nan
        held = at_cold + series_ohm * current_a

        def excess(i):
            return self.voltage_v(i, hot) + series_ohm * i - held

        lo, hi = current_a, current_a
        while excess(lo) > 0:
            lo *= 0.8
        while excess(hi) < 0:
            hi *= 1.25
        return float(brentq(excess, lo, hi, xtol=1e-12)) - current_a


class LaserDriverFigures(CircuitFigures):
    """A laser driver's figures (:meth:`LaserDriverCircuit.figures`): its swing, levels, supply, port, edges, noise and power by part
    (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class LaserDriverCircuit(ABC):
    """The interface every laser driver topology meets (module notes). The block reads a topology only through these members.

    Subclasses hold ``response`` and ``loading`` (as built) and give :meth:`from_response`, :attr:`kind`, :attr:`r_port_ohm`, :attr:`c_port_f`, :attr:`source_levels`,
    :attr:`supply_v`, :meth:`noise_a2_per_hz`, :meth:`power_w` and :meth:`values`; the rest follows here.
    """

    #: what its output is to the laser: ``"norton"``, a current across its resistance, or ``"thevenin"``, a voltage behind it
    kind: str = "norton"
    #: a shunt-peaking coil in series with its port's resistance, H
    peaking_h: float = 0.0
    #: the time constants before the port that a run takes as one pole, s
    tau_before_s: float = 0.0
    temperature_k: float = 300.0

    @classmethod
    @abstractmethod
    def from_response(cls, response: LaserDriverResponse, loading: LaserLoad, **device) -> "LaserDriverCircuit":
        """The circuit of this topology whose laser swings by ``response`` on ``loading``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives it: the binding limit named, with its number.
        """

    @abstractmethod
    def with_response(self, response: LaserDriverResponse, loading: LaserLoad | None = None) -> "LaserDriverCircuit":
        """The same topology and devices for another response, on ``loading`` (None: its own)."""

    @property
    @abstractmethod
    def r_port_ohm(self) -> float:
        """The resistance across (or behind) its output, ohm."""

    @property
    @abstractmethod
    def c_port_f(self) -> float:
        """Its devices' capacitance at its output, F; the pad is the package's."""

    @property
    @abstractmethod
    def source_levels(self) -> tuple:
        """Its source's (low, high) levels about the bias: A for a Norton port, open-circuit V for a Thevenin one, high for more light."""

    @property
    @abstractmethod
    def supply_v(self) -> float:
        """The voltage at the laser's far terminal, or at the top of its bias source, V."""

    @abstractmethod
    def noise_a2_per_hz(self) -> dict:
        """Its own noise as a current at its port by source, one-sided A^2/Hz: each source's ``(low, high)``, at the two levels."""

    @abstractmethod
    def power_w(self) -> dict:
        """Its power on random data by part, W, the laser's own with it, and ``"total"``."""

    @abstractmethod
    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``."""

    def given(self) -> tuple:
        """The names of :meth:`values` that were given rather than derived: none here."""
        return ()

    # ---- what follows for every topology

    @property
    def response_given(self) -> LaserDriverResponse:
        """The response it gives, computed from its source, its port and the laser's V(I), its own edge with it."""
        lo, hi = (self.settled_a(x) for x in self.source_levels)
        return LaserDriverResponse(hi - lo, (hi + lo) / 2, self.response.f_b_hz, self.edge_s)

    def settled_a(self, source: float) -> float:
        """The laser's current where its source, about the bias, is held at ``source``, A."""
        from scipy.optimize import brentq

        r, load, i_b = self.r_port_ohm, self.loading, self.response.bias_a
        current, v_b = (source / r if self.kind == "thevenin" else source), load.voltage_v(i_b)

        def left(i):
            return i_b + current - i - (load.voltage_v(i) - v_b + load.package.r_ohm * (i - i_b)) / r

        lo, hi = 1e-9, i_b
        if left(lo) <= 0:
            return 0.0
        while left(hi) > 0:
            lo, hi = hi, 1.5 * hi
        return float(brentq(left, lo, hi, xtol=1e-14, rtol=1e-14))

    def _elements(self) -> tuple:
        """(R, C_1, L_p, r, L, C_2, R_d) of the module notes."""
        p, i = self.loading.package, self.response.bias_a
        return (self.r_port_ohm, self.c_port_f + p.c_driver_f, self.peaking_h, p.r_ohm, p.l_h, self.loading.capacitance_f(i) + p.c_laser_f, self.loading.slope_ohm(i))

    @property
    def tau_s(self) -> float:
        """The first moment of the laser's current after a step at its input, s (module notes)."""
        return self.tau_before_s + _first_moment(*self._elements())

    @property
    def edge_s(self) -> float:
        """The 20 to 80 % edge of the laser's current by the closed form, ln 4 tau, s."""
        return LN4 * self.tau_s

    def step(self, t_s) -> np.ndarray:
        """The laser's current after a unit step at the input, over its final value: the linear network of the module notes about the bias, exact."""
        from scipy.linalg import expm

        from linkelf.core.signal.optical.vcsel import VcselPort

        r, c1, l_p, r_s, l, c2, r_d = self._elements()
        port = VcselPort(r, c1, l_p, r_s, l, c2)
        net = port.network()
        if net is None:
            a, b = np.array([[-(1 / r + 1 / r_d) / port.shunt_f()]]), np.array([1 / port.shunt_f()])
        else:
            a, b = net.a.copy(), net.drive
            a[:, -1] += net.draw / r_d
        n, tau = len(b), self.tau_before_s
        whole = np.zeros((n + 2, n + 2))                             # the network, the pole before it, the held source
        whole[:n, :n] = a
        whole[:n, n if tau > 0 else n + 1] = b
        if tau > 0:
            whole[n, n], whole[n, n + 1] = -1 / tau, 1 / tau
        t = np.asarray(t_s, dtype=float)
        final = np.linalg.solve(a, -b)[-1]
        dt = float(t[1] - t[0]) if t.size > 1 else 0.0
        if t.size > 2 and t[0] == 0 and np.allclose(np.diff(t), dt, rtol=1e-9):
            one, x, out = expm(whole * dt), np.eye(n + 2)[:, -1], np.empty(t.size)
            for k in range(t.size):
                out[k] = x[n - 1]
                x = one @ x
            return out / final
        return np.array([expm(whole * x)[n - 1, -1] for x in t]) / final

    def edge_exact_s(self) -> float:
        """The 20 to 80 % edge of :meth:`step`, the time it spends between the two, s."""
        t = np.linspace(0.0, 14.0 * max(self.tau_s, _first_moment(*self._elements()[:2], 0.0, *self._elements()[3:])), 4001)
        return time_in_band(t, self.step(t))

    def overshoot(self) -> float:
        """How far :meth:`step` rises past its final value, as a share of it."""
        t = np.linspace(0.0, 14.0 * max(self.tau_s, _first_moment(*self._elements()[:2], 0.0, *self._elements()[3:])), 4001)
        return max(float(np.max(self.step(t))) - 1.0, 0.0)

    @property
    def latency_s(self) -> float:
        """The 50 % point of :meth:`step`, s."""
        t = np.linspace(0.0, 14.0 * max(self.tau_s, _first_moment(*self._elements()[:2], 0.0, *self._elements()[3:])), 4001)
        return crossing_time(t, self.step(t), 0.5)

    @property
    def has_noise(self) -> bool:
        return self.temperature_k > 0

    def rin_added(self, f_hz) -> dict:
        """What its noise adds to the light's relative intensity noise at the laser's bias, 1/Hz one-sided, by source and level: each source's ``(low, high)`` arrays, over the mean light."""
        from linkelf.core.signal.optical.vcsel import VcselPort

        r, c1, l_p, r_s, l, c2, _ = self._elements()
        load, i_b = self.loading, self.response.bias_a
        port = VcselPort(r, c1, l_p, r_s, l, load.package.c_laser_f)
        h = np.abs(load.law.small_signal(f_hz, i_b, load.ambient_c, port=port)) / load.law.steady(i_b, load.ambient_c).power_w
        return {k: tuple(s * h ** 2 for s in v) for k, v in self.noise_a2_per_hz().items()}

    def figures(self) -> LaserDriverFigures:
        """Its figures, each given or derived."""
        got, noise, power = self.response_given, self.noise_a2_per_hz(), self.power_w()
        given = set(self.given())
        lo, hi = (math.sqrt(sum(v[k] for v in noise.values())) for k in (0, 1))
        out = [Figure("swing_a", self.response.swing_a, "A", "given"), Figure("bias_a", self.response.bias_a, "A", "given"), Figure("f_b_hz", self.response.f_b_hz, "Hz", "given"),
               Figure("swing_given_a", got.swing_a, "A", "derived"), Figure("supply_v", self.supply_v, "V", "derived"),
               Figure("r_port_ohm", self.r_port_ohm, "ohm", "derived"), Figure("c_port_f", self.c_port_f, "F", "derived"),
               Figure("tau_before_s", self.tau_before_s, "s", "derived"), Figure("edge_s", self.edge_s, "s", "derived"), Figure("edge_exact_s", self.edge_exact_s(), "s", "derived"),
               Figure("overshoot_pct", 100 * self.overshoot(), "%", "derived"), Figure("latency_s", self.latency_s, "s", "derived"),
               *(Figure(n, v, u, "given" if n in given else "derived") for n, v, u in self.values()),
               Figure("noise_low_a_per_rthz", lo, "A/rtHz", "derived"), Figure("noise_high_a_per_rthz", hi, "A/rtHz", "derived"),
               *(Figure(f"{k}_power_w", v, "W", "derived") for k, v in power.items()),
               Figure("energy_j_per_bit", power["total"] / self.response.f_b_hz, "J", "derived")]
        return LaserDriverFigures(out)


def _first_moment(r, c1, l_p, r_s, l, c2, r_d) -> float:
    """m_1 of the module notes, s."""
    whole = r + r_s + r_d
    return c1 * r * (r_s + r_d) / whole + c2 * r_d * (r_s + r) / whole + l / whole - l_p * (r_s + r_d) / (r * whole)

