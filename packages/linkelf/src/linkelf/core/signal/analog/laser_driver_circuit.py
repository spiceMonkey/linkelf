"""The circuits that drive a directly modulated laser: a current-steering stage and a voltage-mode push-pull stage, over the contract
:class:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit`.

The laser takes I_b +- I_m / 2. Its voltages at the two levels, V_lo and V_hi, come from its own V(I), and the package's resistance r adds to them; D = V_hi - V_lo + r I_m is
the swing they ask at the driver's output. Everything below is closed form in these.

**Current steering** (:class:`CurrentSteeringLaserDriver`). A pair steers a tail I_T: one leg takes it through the laser, the other through a dummy load. A separate source brings the rest
of the bias. A share of the tail is lost in whatever conductance G lies across the output, a back termination R_bt and the devices' own, so

    I_T = I_m + D G,        bias source = I_b - I_T / 2   (I_b + I_T / 2 where the pair shunts the laser from its anode).

With no termination the whole tail reaches a laser of any resistance, but the laser's own R_d then discharges the node, and it is slow. A termination makes the node fast and costs tail. It returns to the
output's own mean level (a supply set there, or a capacitor whose low corner is not modelled) and carries no direct current, until the tail passes 2 I_b: the laser and the bias source then have no more to give, and the
termination must feed the rest, I_T / 2 - I_b, from a supply that stands R_bt times that above the mean. With ``feeds`` it carries half the tail from the start and the bias source the whole bias, as a load resistor on a supply does.

*Headroom.* In the bright level the laser drops the most and the output is at its lowest; under it stand the tail source (its V*), the steered device at the whole tail (sqrt(2) V*) and the cascodes,
together the floor V_f. So the supply is at least V_hi + r I_hi + V_f. *Rating.* The output swings by D. With one cascode, its gate a fixed bias at the edge of saturation, its source rises no higher than V_f when its
leg is off, and it holds all of D. With two (``split``) the upper one's gate is a full gate drive above its own source: bright, it is a switch in triode with a small drop, ``cascode_drop_v``; dim, its source rises until it is cut off,
and the two share D. So a swing past one core device needs no slower class. The upper one's width comes from its current at that drop. *Start-up.* Before the laser conducts, the output stands at the supply, less what the laser holds;
the laser must hold what is past the devices' rating before the supply is up, and the current it takes for that is a figure (``hold_a``), a condition on the order the supplies come up; with ``startup_a`` given it is checked.
Each cascode sits in its own well. Of the stacks that hold their voltages the one of least power is taken, and of two alike the faster.

*The dummy leg* needs no more than the floor V_f, its default supply.

*Its port* is a Norton source, G across it and the drains of the pair's leg and of the bias source, or of their cascodes, on it. *Noise*: the tail's channel noise 4 k T gamma 2 I_T / V* reaches
the laser only while the tail does; the bias source's always; the termination's 4 k T / R_bt always. The steered device adds none, as a cascode on the tail.

**Push-pull** (:class:`PushPullLaserDriver`). A CMOS stage, an inverter or a switch and a cascode a half, stands between the laser's cathode and ground, and its own rail V_sw; the anode is on a lifted supply that
a slow loop holds where the mean current is I_b. The laser's whole current goes through the stage in both levels: bright, the pull-down sinks I_hi with the output at V_x; dim, I_lo flows *into* the rail, so the output stands V_y above it. Then

    lifted supply = V_hi + r I_hi + V_x,        V_sw = V_x + D - V_y,

and the two widths are what carries those currents at those voltages by the devices' own law (:class:`SwitchLaw`: triode, saturation, velocity saturation, channel length), W_n = I_hi / j(V_x), W_p = I_lo / j(V_y). V_x and V_y are free:
a smaller V_x saves supply and asks for a wider pull-down, whose gates cost energy. The least power is taken, over the ones whose pull-down can give ``reserve`` times the bright current with the output still at the dim level, as without
that reserve an edge waits for the current. The output's dim level, D + V_x, is what the devices must hold, each against its own rail: past it, or where a given width cannot carry a level, the refusal says what it can.

*Its port* is a Thevenin source behind one resistance, the mean of what the two halves show at their own levels, with sources that settle the laser exactly; the output devices' drains across it. The noise is each half's 4 k T over its own resistance.

**How good one resistance is.** A run solves a linear port with the laser, and a transistor is not one. Against a transistor-level transient (the record's tool) the port's light is within 2 to 8 % rms of its swing for both
stages, and its eye opening from 7 points below to 4 above. A push-pull stage with less than twice the bright current in reserve is flattered more.

**The rail** takes the dim level's current and must sink it, and the upper half's pre-driver runs between it and a second, low rail a gate drive below it.

**Power** counts all of it on random data: the laser's V I, what the stage, the package and the bias source drop, the dummy leg, and each pre-driver's switched energy, a chain tapered from an input
of ``c0_f``. The parts add to what the supplies give.

**Left out.** The bias loop; references and regulators; mismatch; the supply's noise; crowbar current, a few femtojoules a bit; square-law sizing of the current sources at one V* a device class. Three things a designer would add are not
modelled: a pulse of one unit interval at each edge, an active termination, and a pull-up beside the steering pair.
"""

from __future__ import annotations

import functools
import itertools
import math
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.devices import laser_driver_noise_a2_per_hz
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.driver_circuit import predriver_chain_f, predriver_stage_count, predriver_tau_s
from linkelf.core.signal.analog.driver_contract import DeviceClass
from linkelf.core.signal.analog.laser_driver_contract import LaserDriverCircuit, LaserDriverResponse, LaserLoad

__all__ = ["SwitchLaw", "SteeringDevice", "CurrentSteeringLaserDriver", "PushPullLaserDriver", "LASER_DRIVER_TOPOLOGIES"]

#: the most a push-pull output may stand above its rail before the pull-up's body diode conducts, V: assumed
_DIODE_V = 0.5
#: how finely a termination that meets an edge is searched for before the root find
_GRID = 48


class SwitchLaw(NamedTuple):
    """A device's current per width, A/m, from the figures of a device table: its triode resistance, its switching resistance and its intrinsic gain.

    j = k (ov - v / 2) v / (1 + v / e) (1 + clm V_DS), with ov = V_GS - V_th and v = V_DS up to where velocity saturation holds it, 2 ov / (1 + sqrt(1 + 2 ov / e)). k is what gives ``r_on_w`` near V_DS = 0 at the supply, clm = 2 / (a_v0 V*)
    what gives the gain, and e what gives the saturated current (3/4) v_dd / r_sw_w at (3/4) v_dd.

    Examples
    --------
    The example table's core device carries its 125 uA/um at V* within 4 %, a figure the law was not given:

    >>> law = SwitchLaw.from_figures(r_on_w=0.34e-3, r_sw_w=0.6e-3, v_dd=0.8, v_th=0.25, clm_per_v=2 / (15 * 0.2))
    >>> round(law.density(0.25 + 0.2, 0.4)), round(law.density(0.8, 0.6))                      # A/m, or uA/um
    (129, 1000)
    """

    k: float
    v_th: float
    clm_per_v: float
    e_v: float

    @classmethod
    def from_figures(cls, *, r_on_w: float, r_sw_w: float, v_dd: float, v_th: float, clm_per_v: float = 0.0) -> "SwitchLaw":
        """The law of a device class's figures; with no velocity saturation where the square law already stays below the switching figure's current."""
        from scipy.optimize import brentq

        bare = cls(1.0 / (r_on_w * (v_dd - v_th)), float(v_th), float(clm_per_v), math.inf)
        at, wanted = 0.75 * v_dd, 0.75 * v_dd / r_sw_w
        if bare.density(v_dd, at) <= wanted:
            return bare
        return bare._replace(e_v=float(brentq(lambda e: bare._replace(e_v=e).density(v_dd, at) - wanted, 1e-3, 1e4)))

    def density(self, v_gs: float, v_ds: float) -> float:
        """The current per width, A/m; 0 where it is off."""
        ov = v_gs - self.v_th
        if ov <= 0 or v_ds <= 0:
            return 0.0
        v = min(v_ds, 2 * ov / (1 + math.sqrt(1 + 2 * ov / self.e_v)))
        return self.k * (ov - v / 2) * v / (1 + v / self.e_v) * (1 + self.clm_per_v * v_ds)

    def series_density(self, v_gate: float, v_bias: float, v_out: float) -> float:
        """Of a switch, its gate at ``v_gate`` over its rail, under a cascode of the same width, its gate at ``v_bias``, with ``v_out`` across the two."""
        from scipy.optimize import brentq

        if v_out <= 0 or v_gate <= self.v_th or v_bias <= self.v_th:
            return 0.0
        top = min(v_out, v_bias - self.v_th)
        between = brentq(lambda x: self.density(v_gate, x) - self.density(v_bias - x, v_out - x), 0.0, top, xtol=1e-15, rtol=1e-14)
        return self.density(v_gate, between)


class SteeringDevice(NamedTuple):
    """A device class as a source, a steering pair or a cascode uses it: plain numbers by the vocabulary of device figures (:mod:`linkelf.devices`), read at its ``v_star``."""

    name: str
    omega_T: float
    rho_dd: float
    rho_gd: float
    rho_ss: float
    gamma_n: float
    a_v0: float
    v_star: float
    v_th: float
    v_max: float
    v_dd: float = math.nan
    r_on_w: float = math.nan
    r_sw_w: float = math.nan
    g_m_per_w: float = math.nan

    @property
    def law(self) -> SwitchLaw | None:
        """Its large-signal law; None without the figures for it, as a device given by its small-signal ones alone."""
        if any(math.isnan(x) for x in self[-4:]):
            return None
        return SwitchLaw.from_figures(r_on_w=self.r_on_w, r_sw_w=self.r_sw_w, v_dd=self.v_dd, v_th=self.v_th, clm_per_v=2 / (self.a_v0 * self.v_star))

    @classmethod
    def from_table(cls, table, device_class: str) -> "SteeringDevice":
        """The class ``device_class`` of a device table.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> SteeringDevice.from_table(load_device_table("example_finfet"), "thick").v_max
        1.98
        """
        return cls(device_class, *(float(table.value(device_class, f)) for f in cls._fields[1:]))


@dataclass(frozen=True)
class CurrentSteeringLaserDriver(LaserDriverCircuit):
    """A pair that steers a tail through the laser or a dummy, and a bias source (module notes).

    Built by :meth:`from_response`; given by its values it is the circuit of those values, and :attr:`response_given` says what it does.

    Parameters
    ----------
    response : LaserDriverResponse
    loading : LaserLoad
    tail_a : float
    r_bt_ohm : float
        The back termination; inf: none.
    pair : SteeringDevice
        The steering pair, the tail source and the bias source.
    cascode : SteeringDevice or None
    switch : DeviceClass
        The pre-driver's.
    split : bool
        Whether the cascode is two of that class, the swing between them.
    supply_at_v, dummy_at_v : float
        The laser's supply and the dummy leg's.
    laser_end : {"cathode", "anode"}
        Which terminal of the laser the pair is at: ``"cathode"``, it draws the laser's current; ``"anode"``, a source from the supply feeds the laser and the pair shunts it, for lasers
        that share a grounded cathode.
    feeds : bool
        Whether the termination carries half the tail.

    Examples
    --------
    3.4 mA peak to peak into a 1060 nm micro-VCSEL of 312 ohm at 5 mA, through a flip-chip bump:

    >>> from linkelf.devices import load_device_table
    >>> from linkelf.profiles.vcsel import laser_package, vcsel_law
    >>> dev = CurrentSteeringLaserDriver.device_from_table(load_device_table("example_finfet"))
    >>> load = LaserLoad(vcsel_law("micro_1060nm_3um"), laser_package("flip_chip_bump"))
    >>> d = CurrentSteeringLaserDriver.from_response(LaserDriverResponse(3.4e-3, 5e-3, 32e9), load, **dev)
    >>> round(d.supply_v, 2), d.cascode.name, d.split, round(d.response_given.swing_a * 1e3, 6)
    (4.47, 'core', True, 3.4)
    """

    response: LaserDriverResponse
    loading: LaserLoad
    tail_a: float
    r_bt_ohm: float
    pair: SteeringDevice
    cascode: SteeringDevice | None
    switch: DeviceClass
    supply_at_v: float
    dummy_at_v: float
    laser_end: str = "cathode"
    feeds: bool = False
    split: bool = False
    cascode_drop_v: float = 0.1
    peaking_h: float = 0.0
    fanout: float = 4.0
    c0_f: float = 2e-15
    temperature_k: float = 300.0
    #: what :meth:`from_response` was given beyond the response, so that another response keeps it
    options: tuple = ()

    kind = "norton"
    topology = "current steering"

    @classmethod
    def device_from_table(cls, table, *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table: the pair and the pre-driver of its ``core`` class, cascodes of its ``core`` and, where it has one, ``thick`` class.

        Raises
        ------
        MissingFigureError
            A figure a class lacks.
        """
        cascodes = tuple(SteeringDevice.from_table(table, c) for c in ("core", "thick") if c in table.classes)
        return {"pair": SteeringDevice.from_table(table, "core"), "cascodes": cascodes, "switch": DeviceClass.from_table(table, "core"), "temperature_k": float(temperature_k)}

    @classmethod
    def from_response(cls, response, loading, *, pair: SteeringDevice, switch: DeviceClass, cascodes: tuple | None = None, r_bt_ohm: float | None = None, feeds: bool = False, peaking_h: float = 0.0,
                      laser_end: str = "cathode", supply_v: float | None = None, dummy_supply_v: float | None = None, startup_a: float | None = None, fanout: float = 4.0,
                      c0_f: float = 2e-15, temperature_k: float = 300.0, split: bool | None = None, cascode_drop_v: float = 0.1) -> "CurrentSteeringLaserDriver":
        """The circuit whose laser swings by ``response`` on ``loading`` (module notes).

        Parameters
        ----------
        response : LaserDriverResponse
            With an ``edge_s`` and no ``r_bt_ohm``: the largest back termination whose closed-form edge is no slower, none if none is needed.
        loading : LaserLoad
        pair : SteeringDevice
            The device class of the steering pair, the tail and the bias source.
        switch : DeviceClass
            The device class of the pre-driver's switches.
        cascodes : tuple of SteeringDevice, optional
            The classes a cascode may be of, one of a class or two (module notes). None: no cascode.
        r_bt_ohm : float, optional
            A back termination; inf: none, whatever the edge.
        feeds : bool, default False
            The termination on a supply that feeds half the tail; False: only what the bias cannot. At the cathode only.
        peaking_h : float, default 0
            A coil in series with the termination.
        laser_end : {"cathode", "anode"}
            The laser's terminal the pair is at: ``"cathode"``, it draws the laser's current; ``"anode"``, it shunts it.
        supply_v : float, optional
            The laser's supply; None: the least the headroom asks.
        dummy_supply_v : float, optional
            The dummy leg's supply; None: the least its devices take, the floor.
        startup_a : float, optional
            The least current the laser is sure to carry before its supply is up; None: not checked, and ``hold_a`` says what it must be.
        fanout, c0_f : float
            The pre-driver's taper and the input capacitance it starts from.
        temperature_k : float
            The devices' temperature, K, which their noise is at.
        split : bool, optional
            True: two cascodes only; False: never two; None: what takes the least power.
        cascode_drop_v : float, default 0.1
            The upper of two cascodes' drop in the bright level: less saves supply and asks for a wider device.

        Raises
        ------
        UnrealizableResponse
            A tail past twice the bias with no termination to feed it; no cascode that holds the swing; a supply below the headroom; an edge no termination reaches; a start-up current too small; a pair its pre-driver cannot steer. The
            message gives the numbers.
        ValueError
            A value out of its range.
        """
        response, loading, cascodes = response.check(), loading._replace(package=loading.package.check()), () if cascodes is None else tuple(cascodes)
        if laser_end not in ("cathode", "anode"):
            raise ValueError(f'laser_end is "cathode" or "anode", not {laser_end!r}')
        if r_bt_ohm is not None and not r_bt_ohm > 0:
            raise ValueError(f"r_bt_ohm is above 0 (inf: no termination), not {r_bt_ohm!r}")
        if feeds and laser_end != "cathode":
            raise ValueError("a termination feeds the tail where the pair draws the laser's current, at its cathode")
        if not (math.isfinite(peaking_h) and peaking_h >= 0):
            raise ValueError(f"peaking_h is finite and 0 or more, not {peaking_h!r}")
        if not (fanout > 1 and c0_f > 0 and temperature_k >= 0):
            raise ValueError("a pre-driver's fanout is above 1, its input load c0_f above 0, and temperature_k 0 or more")
        if not 0 < cascode_drop_v < switch.v_dd:
            raise ValueError(f"cascode_drop_v lies above 0 and below the supply, not {cascode_drop_v!r}")
        options = dict(split=split, cascode_drop_v=float(cascode_drop_v), cascodes=cascodes, r_bt_ohm=r_bt_ohm, supply_v=supply_v, dummy_supply_v=dummy_supply_v, startup_a=startup_a, feeds=bool(feeds), peaking_h=float(peaking_h))
        room = switch.v_dd - pair.v_th - math.sqrt(2.0) * pair.v_star
        if room < pair.v_star * (1 - 1e-12):
            raise UnrealizableResponse(f"the pre-driver cannot steer the pair: with a gate at its {switch.v_dd:.3g} V the tail source is left {room:.3g} V, and needs {pair.v_star:.3g} V")

        why, held, slow = [], [], []
        for cascode, two in ((None, False), *itertools.product(cascodes, (False, True))):
            if two and cascode.law is None or split is not None and two != split and cascode is not None:
                continue
            try:
                at = cls._at(response, loading, pair, cascode, two, switch, laser_end, bool(feeds), supply_v, dummy_supply_v, peaking_h, fanout, c0_f, temperature_k, options)
            except UnrealizableResponse as e:                        # a supply given that this stack's headroom passes
                slow.append(e)
                continue
            problem = at(0.0)._voltage_problem()
            if problem is not None:
                why.append(problem)
                continue
            try:
                held.append(cls._terminated(at, response, r_bt_ohm))
            except UnrealizableResponse as e:
                slow.append(e)
        if not held:
            raise slow[-1] if slow else UnrealizableResponse("no current-steering stage holds the voltages: " + "; ".join(why))
        least = min(x.power_w()["total"] for x in held)
        c = min((x for x in held if x.power_w()["total"] <= 1.005 * least), key=lambda x: x.edge_s)
        if startup_a is not None and c.hold_a > startup_a:
            raise UnrealizableResponse(f"before the laser conducts, its driver holds more than its devices' rating: the laser must carry {c.hold_a * 1e3:.3g} mA before its {c.supply_v:.3g} V supply is up, "
                                       f"and startup_a is {startup_a * 1e3:.3g} mA")
        return c

    @classmethod
    def _at(cls, response, loading, pair, cascode, split, switch, end, feeds, supply_v, dummy_v, peaking_h, fanout, c0_f, temperature_k, options):
        """The circuit as a function of its termination's conductance, everything else set."""
        lo, hi = response.levels_a
        r = loading.package.r_ohm
        v_lo, v_hi = loading.voltage_v(lo) + r * lo, loading.voltage_v(hi) + r * hi
        floor, top = cls._stack_v(pair, cascode, split, options["cascode_drop_v"])
        least = v_hi + (floor if end == "cathode" else top)
        supply = least if supply_v is None else float(supply_v)
        if supply < least * (1 - 1e-12):
            stage = "the tail, the pair and the cascode" if end == "cathode" else "the source above it"
            raise UnrealizableResponse(f"the supply is too low: {supply:.4g} V, and the laser takes {v_hi:.4g} V at {hi * 1e3:.4g} mA and {stage} {least - v_hi:.4g} V: at least {least:.4g} V")
        dummy = floor if dummy_v is None else float(dummy_v)
        leg, source = cls._conductance_per_a(pair, cascode)

        def circuit(g_bt: float):
            swing, feeding = v_hi - v_lo, feeds and g_bt > 0

            def tail_with(of_bias, of_tail):                         # the devices' own conductance follows what they carry
                return (response.swing_a + swing * (g_bt + of_bias * response.bias_a)) / (1.0 - swing * of_tail / 2)

            tail = tail_with(source, leg if feeding else leg - source if end == "cathode" else leg + source)
            if end == "cathode" and not feeding and tail / 2 > response.bias_a and g_bt > 0:
                tail = tail_with(0.0, leg)                           # no bias source is left
            return cls(response, loading, tail, 1.0 / g_bt if g_bt > 0 else math.inf, pair, cascode, switch, supply, dummy, end, feeding, bool(split), options["cascode_drop_v"], peaking_h if g_bt > 0 else 0.0, float(fanout), float(c0_f),
                       float(temperature_k), tuple(options.items()))

        return circuit

    @classmethod
    def _terminated(cls, circuit, response, r_bt_ohm):
        """The circuit with the termination given, or the least that meets the edge asked."""
        from scipy.optimize import brentq

        if r_bt_ohm is not None:
            c = circuit(1.0 / r_bt_ohm)
            c._check_tail()
            if response.edge_s is not None and c.edge_s > response.edge_s * (1 + 1e-9):
                raise UnrealizableResponse(f"too slow: with a back termination of {r_bt_ohm:.4g} ohm the edge is {c.edge_s * 1e12:.4g} ps (20 to 80 %), and {response.edge_s * 1e12:.4g} ps is asked")
            return c
        bare = circuit(0.0)
        bare._check_tail()
        if response.edge_s is None or bare.edge_s <= response.edge_s * (1 + 1e-9):
            return bare
        grid = np.linspace(0.0, 20.0 / bare._elements()[6], _GRID)[1:]               # down to a twentieth of the laser's resistance
        edges = [circuit(g).edge_s for g in grid]
        meets = [k for k, e in enumerate(edges) if e <= response.edge_s]
        if not meets:
            k = int(np.argmin(edges))
            raise UnrealizableResponse(f"no back termination gives a {response.edge_s * 1e12:.4g} ps edge (20 to 80 %) on this load: the fastest is {edges[k] * 1e12:.4g} ps, at {1 / grid[k]:.4g} ohm "
                                       f"and a tail of {circuit(grid[k]).tail_a * 1e3:.4g} mA; {bare.edge_s * 1e12:.4g} ps with none")
        k = meets[0]
        g = brentq(lambda x: circuit(x).edge_s - response.edge_s, grid[k - 1] if k else 0.0, grid[k], xtol=1e-16, rtol=1e-14)
        return circuit(g)

    def _check_tail(self):
        if self.bias_source_a < -1e-15:
            lost = self.tail_a - self.response.swing_a
            raise UnrealizableResponse(f"the tail is {self.tail_a * 1e3:.4g} mA, past twice the {self.response.bias_a * 1e3:.4g} mA bias, so the bias source would have to give less than nothing: "
                                       f"{lost * 1e3:.4g} mA of it is lost in the {self.r_port_ohm:.4g} ohm of its own devices across the output, and there is no termination to feed it. A smaller swing or a larger bias")

    def with_response(self, response, loading=None):
        kept = dict(self.options)
        kept = {k: v for k, v in kept.items() if k not in ("feeds", "peaking_h")}         # these two are said below
        return type(self).from_response(response, self.loading if loading is None else loading, pair=self.pair, switch=self.switch, feeds=dict(self.options).get("feeds", False), peaking_h=dict(self.options).get("peaking_h", 0.0), laser_end=self.laser_end, fanout=self.fanout,
                                        c0_f=self.c0_f, temperature_k=self.temperature_k, **kept)

    # ---- the closed forms

    @staticmethod
    def _stack_v(pair, cascode, split: bool = False, drop_v: float = 0.0) -> tuple:
        """The voltage the tail, the pair and the cascodes take, V_f, and the voltage a source and its cascodes take."""
        over = 0.0 if cascode is None else cascode.v_star + (drop_v if split else 0.0)
        return (1.0 + math.sqrt(2.0)) * pair.v_star + over, pair.v_star + over

    @property
    def floor_v(self) -> float:
        """V_f, V."""
        return self._stack_v(self.pair, self.cascode, self.split, self.cascode_drop_v)[0]

    @property
    def upper_gate_v(self) -> float:
        """The upper of two cascodes' gate over its source in the bright level, V: a full gate drive where its rating allows it dim, else what that asks, at most its rating."""
        c, swing = self.cascode, max(self.output_v) - min(self.output_v)
        return min(max(self.switch.v_dd, swing + self.cascode_drop_v + c.v_th - c.v_max), c.v_max)

    @property
    def off_v(self) -> tuple:
        """What each cascode holds from drain to source with its leg off, V, the output's last."""
        high = max(self.output_v)
        if self.cascode is None:
            return (high,)
        if not self.split:
            return (high - self.floor_v,)
        lower = self.upper_gate_v - self.cascode.v_th
        return lower, high - (self.floor_v - self.cascode_drop_v) - lower

    @property
    def widths_m(self) -> tuple:
        """Each device of the steered leg from the pair up, m: nan where the device has no figures for it."""
        out = [self.tail_a / (self.pair.g_m_per_w * self.pair.v_star)]
        if self.cascode is not None:
            c = self.cascode
            out.append(2 * self.tail_a / (c.g_m_per_w * c.v_star))
            if self.split:
                out.append(self.tail_a / c.law.density(self.upper_gate_v, self.cascode_drop_v))
        return tuple(out)

    @staticmethod
    def _conductance_per_a(pair, cascode) -> tuple:
        """The output conductance of a steered leg and of a source, S per A they carry: each device's r_o is a_v0 / g_m, g_m = 2 I / V_ov, and a device stacked on r gives r (1 + a_v0) + r_o."""
        source = pair.a_v0 * pair.v_star / 2
        leg = source * (1 + pair.a_v0) + math.sqrt(2.0) * source
        if cascode is not None:
            own = cascode.a_v0 * cascode.v_star / 2
            leg, source = (r * (1 + cascode.a_v0) + own for r in (leg, source))
        return 1.0 / leg, 1.0 / source

    @functools.cached_property
    def _laser_v(self) -> tuple:
        """What the laser and the package hold at the low level, the bias and the high level, V."""
        lo, hi = self.response.levels_a
        r = self.loading.package.r_ohm
        return tuple(self.loading.voltage_v(i) + r * i for i in (lo, self.response.bias_a, hi))

    @property
    def _unfed_a(self) -> float:
        """What the bias source gives if the termination feeds nothing, A."""
        half = self.tail_a / 2
        return self.response.bias_a + (-half if self.laser_end == "cathode" else half)

    @property
    def termination_a(self) -> float:
        """What the termination feeds the tail, A: half of it with ``feeds``, else what the bias cannot."""
        if math.isinf(self.r_bt_ohm):
            return 0.0
        return self.tail_a / 2 if self.feeds else max(-self._unfed_a, 0.0)

    @property
    def termination_v(self) -> float:
        """The supply the termination returns to, V: the output's mean level and what it feeds times itself."""
        return sum(self.output_v) / 2 + (self.termination_a * self.r_bt_ohm if self.termination_a else 0.0)

    @property
    def bias_source_a(self) -> float:
        """The bias source's current with the output at its mean level, A."""
        return self._unfed_a + self.termination_a

    @property
    def conductance_s(self) -> float:
        """G: the termination's and the devices' own, S, the steered leg's over the half of the time it conducts."""
        leg, source = self._conductance_per_a(self.pair, self.cascode)
        half = self.tail_a / 2
        steady = self.response.bias_a + (0.0 if self.feeds else -half if self.laser_end == "cathode" else half)
        return 1.0 / self.r_bt_ohm + leg * half + source * max(steady, 0.0)

    @property
    def r_port_ohm(self) -> float:
        return 1.0 / self.conductance_s

    @property
    def g_m_pair_s(self) -> float:
        """Each of the pair's devices at balance, S, sized for the whole tail: I_T / V*."""
        return self.tail_a / self.pair.v_star

    @property
    def c_port_f(self) -> float:
        p, c = self.pair, self.cascode
        source = max(self.bias_source_a, 0.0)
        if c is None:
            return p.rho_dd / p.omega_T * (self.g_m_pair_s + 2 * source / p.v_star)
        if self.split:                                               # the steered leg's upper drain, and the bias source's with the node under it, which it always conducts to
            _, lower, upper = self.widths_m
            drain = c.rho_dd * c.g_m_per_w / c.omega_T
            return drain * upper + (drain * (upper + lower) + c.rho_ss * c.g_m_per_w / c.omega_T * upper) * source / self.tail_a
        return c.rho_dd / c.omega_T * 2 * (self.tail_a + source) / c.v_star

    @property
    def tau_inner_s(self) -> float:
        """The node between the pair and its cascode, s: 0 with none."""
        p, c = self.pair, self.cascode
        if c is None:
            return 0.0
        g_c = 2 * self.tail_a / c.v_star
        return (p.rho_dd * self.g_m_pair_s / p.omega_T + c.rho_ss * g_c / c.omega_T) / g_c

    @property
    def tau_before_s(self) -> float:
        """The pre-driver's last stage and the node under the cascode, s."""
        return predriver_tau_s(self.switch, self.switch.v_dd, self.fanout) + self.tau_inner_s

    @property
    def source_levels(self) -> tuple:
        lo, mid, hi = self._laser_v                                  # its currents are nominal at the output's mean level, and the port is taken about the bias's
        shift = self.conductance_s * ((lo + hi) / 2 - mid)
        return shift - self.tail_a / 2, shift + self.tail_a / 2

    @property
    def supply_v(self) -> float:
        return self.supply_at_v

    @property
    def output_v(self) -> tuple:
        """Its output's voltage at the laser's low and high level, V."""
        lo, _, hi = self._laser_v
        return (self.supply_at_v - lo, self.supply_at_v - hi) if self.laser_end == "cathode" else (lo, hi)

    def _voltage_problem(self) -> str | None:
        """Why its devices do not hold its voltages, or None."""
        floor, top = self._stack_v(self.pair, self.cascode, self.split, self.cascode_drop_v)
        name = "no cascode" if self.cascode is None else f"two {self.cascode.name} cascodes" if self.split else f"a {self.cascode.name} cascode"
        low, high = min(self.output_v), max(self.output_v)
        rated = (self.pair if self.cascode is None else self.cascode).v_max
        if self.laser_end == "anode" and low < floor * (1 - 1e-12):
            return f"{name}: the output falls to {low:.3g} V and the tail, the pair and the cascode need {floor:.3g} V"
        limit = high - self.off_v[-1] + rated
        if max(self.off_v) > rated * (1 + 1e-12):
            return f"{name}: the off leg holds {max(self.off_v):.3g} V across a device and is rated {rated:.3g} V"
        if self.laser_end == "anode" and self.supply_at_v - low > (rated if self.cascode is None else top + rated) * (1 + 1e-12):
            return f"{name}: the source above the laser holds {self.supply_at_v - low:.3g} V and is rated {rated:.3g} V"
        if self.dummy_at_v < floor * (1 - 1e-12) or self.dummy_at_v > limit * (1 + 1e-12):
            return f"{name}: a dummy leg on {self.dummy_at_v:.3g} V, where it needs {floor:.3g} V and may hold {limit:.3g} V"
        return None

    @property
    def hold_v(self) -> float:
        """What the laser must hold before its supply is up, V: 0 or less, nothing."""
        top = self._stack_v(self.pair, self.cascode, self.split, self.cascode_drop_v)[1]
        rated = (self.pair if self.cascode is None else self.cascode).v_max
        stands = 0.0 if self.cascode is None else max(self.output_v) - self.off_v[-1] if self.laser_end == "cathode" else top
        return self.supply_at_v - stands - rated

    @property
    def hold_a(self) -> float:
        """And the current it takes for that, A."""
        return self.loading.current_a(self.hold_v) if self.hold_v > 0 else 0.0

    def noise_a2_per_hz(self) -> dict:
        """The tail's while it goes through the laser's node, the bias source's, the termination's (:func:`~linkelf.core.noise.devices.laser_driver_noise_a2_per_hz`)."""
        n = laser_driver_noise_a2_per_hz(temperature_k=self.temperature_k, tail_a=self.tail_a, source_a=max(self.bias_source_a, 0.0), v_star_v=self.pair.v_star, gamma=self.pair.gamma_n, r_ohm=self.r_bt_ohm)
        tail = n.pop("tail")
        return {"tail": (0.0, tail) if self.laser_end == "cathode" else (tail, 0.0), **{k: (v, v) for k, v in n.items()}}

    @property
    def gate_c_f(self) -> float:
        """What each of the pre-driver's two chains drives, F: one gate, its drain part by the charge the drain's own swing asks."""
        lo, hi = self.output_v
        swing = abs(hi - lo) if self.cascode is None else self.cascode.v_star
        return self.g_m_pair_s / self.pair.omega_T * (1.0 + self.pair.rho_gd * swing / self.switch.v_dd)

    def power_w(self) -> dict:
        """``laser``, ``package``, ``stage`` (the tail, the pair and its cascode while they carry the laser's current, and the termination), ``bias_source``, ``dummy`` leg, ``predriver``; ``total``."""
        lo, hi = self.response.levels_a
        r, i_b = self.loading.package.r_ohm, self.response.bias_a
        v_lo, _, v_hi = self._laser_v
        package = r * (lo * lo + hi * hi) / 2
        laser = (v_lo * lo + v_hi * hi) / 2 - package
        out, source = sum(self.output_v) / 2, self.bias_source_a
        if self.laser_end == "cathode":
            bias, drawn = source * out, self.supply_at_v * i_b + self.termination_v * self.termination_a
        else:
            bias, drawn = source * (self.supply_at_v - out), self.supply_at_v * source
        d = self.switch
        chain = predriver_chain_f(self.gate_c_f, d, self.fanout, predriver_stage_count(self.gate_c_f, self.c0_f, self.fanout))
        parts = {"laser": laser, "package": package, "stage": drawn - laser - package - bias, "bias_source": bias, "dummy": self.dummy_at_v * self.tail_a / 2,
                 "predriver": 2 * 0.25 * chain * d.v_dd ** 2 * self.response.f_b_hz}
        return {**parts, "total": sum(parts.values())}

    def given(self) -> tuple:
        kept = dict(self.options)
        return tuple(n for n, k in (("r_bt_ohm", "r_bt_ohm"), ("dummy_supply_v", "dummy_supply_v")) if kept.get(k) is not None) + ("peaking_h",)

    def values(self) -> tuple:
        lo, hi = self.output_v
        return (("tail_a", self.tail_a, "A"), ("bias_source_a", self.bias_source_a, "A"), ("r_bt_ohm", self.r_bt_ohm, "ohm"), ("termination_a", self.termination_a, "A"), ("termination_v", self.termination_v, "V"), ("peaking_h", self.peaking_h, "H"),
                ("r_devices_ohm", 1.0 / (self.conductance_s - 1.0 / self.r_bt_ohm), "ohm"), ("g_m_pair_s", self.g_m_pair_s, "S"), ("cascode", "none" if self.cascode is None else self.cascode.name, ""), ("split", self.split, ""),
                *((f"width_{n}_m", w, "m") for n, w in zip(("pair", "cascode", "upper"), self.widths_m)), ("largest_off_v", max(self.off_v), "V"), ("floor_v", self.floor_v, "V"), ("output_low_light_v", lo, "V"), ("output_high_light_v", hi, "V"), ("dummy_supply_v", self.dummy_at_v, "V"),
                ("hold_v", max(self.hold_v, 0.0), "V"), ("hold_a", self.hold_a, "A"), ("gate_c_f", self.gate_c_f, "F"))


@dataclass(frozen=True)
class PushPullLaserDriver(LaserDriverCircuit):
    """A CMOS stage at the laser's cathode, the anode on a lifted supply a slow loop holds (module notes).

    Built by :meth:`from_response`.

    Parameters
    ----------
    response : LaserDriverResponse
    loading : LaserLoad
    bright_v : float
        V_x, the output in the bright level, over ground.
    above_rail_v : float
        V_y, the output in the dim level, over the rail.
    pull_down_m, pull_up_m : float
        The devices' widths, a stack's switch and cascode alike.
    stacked : bool
        A switch and a cascode a half, or an inverter.
    switch : DeviceClass
    law : SwitchLaw

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> from linkelf.profiles.vcsel import laser_package, vcsel_law
    >>> dev = PushPullLaserDriver.device_from_table(load_device_table("example_finfet"))
    >>> load = LaserLoad(vcsel_law("micro_1060nm_3um"), laser_package("flip_chip_bump"))
    >>> d = PushPullLaserDriver.from_response(LaserDriverResponse(3.4e-3, 5e-3, 32e9), load, **dev)
    >>> d.stacked, round(d.supply_v, 2), round(d.law.series_density(0.8, 0.9, d.bright_v) * d.pull_down_m * 1e3, 6)       # the bright level's 6.7 mA
    (True, 3.81, 6.7)
    """

    response: LaserDriverResponse
    loading: LaserLoad
    bright_v: float
    above_rail_v: float
    pull_down_m: float
    pull_up_m: float
    stacked: bool
    switch: DeviceClass
    law: SwitchLaw
    fanout: float = 4.0
    c0_f: float = 2e-15
    temperature_k: float = 300.0
    options: tuple = ()

    kind = "thevenin"
    topology = "push-pull"

    @classmethod
    def device_from_table(cls, table, device_class: str = "core", *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table's class.

        Raises
        ------
        MissingFigureError
            A figure the class lacks.
        """
        figure = lambda name: float(table.value(device_class, name))                                                    # noqa: E731
        return {"switch": DeviceClass.from_table(table, device_class), "r_on_w": figure("r_on_w"), "clm_per_v": 2 / (figure("a_v0") * figure("v_star")), "temperature_k": float(temperature_k)}

    @classmethod
    def from_response(cls, response, loading, *, switch: DeviceClass, r_on_w: float, rail_v: float | None = None, stage: str | None = None, fanout: float = 4.0, c0_f: float = 2e-15,
                      temperature_k: float = 300.0, clm_per_v: float = 0.0, bright_v: float | None = None, reserve: float = 2.0, pull_down_m: float | None = None) -> "PushPullLaserDriver":
        """The circuit whose laser swings by ``response`` on ``loading`` (module notes): of those that hold their voltages and meet the edge asked, the one of least power.

        Parameters
        ----------
        response : LaserDriverResponse
        loading : LaserLoad
        switch : DeviceClass
            The device class of the stage's and the pre-driver's switches.
        r_on_w : float
            A switch's triode resistance times its width at the class's ``v_dd``, ohm m; ``switch.r_sw_w`` gives its saturated current.
        rail_v : float, optional
            V_sw; None: chosen.
        stage : {"inverter", "stack"}, optional
            None: the one of less power.
        fanout, c0_f : float
            The pre-driver's taper and the input capacitance it starts from.
        temperature_k : float
            The devices' temperature, K, which their noise is at.
        clm_per_v : float, default 0
            The rise of a saturated device's current with its drain voltage, 1/V: 2 / (a_v0 V*).
        bright_v : float, optional
            V_x, the output in the bright level; None: chosen.
        reserve : float, default 2
            The least the pull-down can give at the edge's start, over the bright level's current.
        pull_down_m : float, optional
            The pull-down's width, in place of ``bright_v``.

        Raises
        ------
        UnrealizableResponse
            A swing past what the devices hold; a rail or a width that cannot carry a level, with the current it can; an edge no stage reaches. The message gives the numbers.
        ValueError
            A value out of its range.
        """
        response, loading = response.check(), loading._replace(package=loading.package.check())
        if stage not in (None, "inverter", "stack"):
            raise ValueError(f'stage is "inverter", "stack" or None, not {stage!r}')
        if not (r_on_w > 0 and fanout > 1 and c0_f > 0 and temperature_k >= 0 and clm_per_v >= 0 and reserve >= 0) or any(x is not None and not x > 0 for x in (rail_v, bright_v, pull_down_m)):
            raise ValueError("a push-pull stage takes r_on_w, c0_f, rail_v, bright_v and pull_down_m above 0, a fanout above 1, and a temperature_k, a clm_per_v and a reserve of 0 or more")
        if bright_v is not None and pull_down_m is not None:
            raise ValueError("bright_v and pull_down_m say the same thing: give one")
        d = switch
        law = SwitchLaw.from_figures(r_on_w=r_on_w, r_sw_w=d.r_sw_w, v_dd=d.v_dd, v_th=d.v_th, clm_per_v=clm_per_v)
        lo, hi = response.levels_a
        swing = loading.voltage_v(hi) - loading.voltage_v(lo) + loading.package.r_ohm * response.swing_a
        options = tuple(dict(r_on_w=float(r_on_w), rail_v=rail_v, stage=stage, clm_per_v=float(clm_per_v), bright_v=bright_v, reserve=float(reserve), pull_down_m=pull_down_m).items())
        why, held = [], []
        for stacked in (False, True) if stage is None else (stage == "stack",):
            name = "a stack" if stacked else "an inverter"
            holds = 2 * float(d.v_max) - float(d.v_th) if stacked else float(d.v_max)
            room = holds - swing
            if not room > 0:
                why.append(f"{name}: the laser alone asks for a {swing:.4g} V swing and the devices hold {holds:.4g} V")
                continue
            sinks = lambda v: law.series_density(d.v_dd, d.v_max, v) if stacked else law.density(d.v_dd, v)              # noqa: E731
            if pull_down_m is not None:
                most = pull_down_m * sinks(room)
                if most < hi:
                    why.append(f"{name}: a pull-down of {pull_down_m * 1e6:.4g} um carries {most * 1e3:.4g} mA with the {room:.3g} V the rating leaves it, and the bright level is {hi * 1e3:.4g} mA")
                    continue
                xs = [_root(lambda v: pull_down_m * sinks(v) - hi, 1e-9, room)]
            elif bright_v is not None:
                if bright_v > room * (1 + 1e-12):
                    why.append(f"{name}: with the output at {bright_v:.4g} V in the bright level it is at {bright_v + swing:.4g} V in the dim one, and the devices hold {holds:.4g} V")
                    continue
                xs = [float(bright_v)]
            else:
                xs = np.geomspace(0.02, 1.0, _GRID) * room
            tried = {}

            def built(x, y):
                key = float(x), float(y)
                if key not in tried:
                    tried[key] = cls._of(response, loading, *key, swing, stacked, d, law, float(fanout), float(c0_f), float(temperature_k), options)
                return tried[key]

            # the rail: a gate drive or more for a stack, whose upper pre-driver hangs from it; and no diode's drop below the output
            least_rail = float(d.v_dd) if stacked else 1e-3
            pairs = []
            for x in xs:
                top = min(_DIODE_V, x + swing - least_rail)
                if rail_v is not None:
                    pairs += [(x, x + swing - rail_v)] if 0 < x + swing - rail_v <= top * (1 + 1e-12) else []
                elif top > 0:
                    pairs += [(x, y) for y in np.linspace(0.1, 1.0, 10) * top]
            if not pairs:
                span = (min(xs) + swing, max(xs) + swing)
                why.append(f"{name}: the output's dim level is {span[0]:.4g} to {span[1]:.4g} V, and it stands above a rail of {'%.4g' % rail_v if rail_v is not None else 'at least %.4g' % least_rail} V by none or by more than {_DIODE_V:g} V")
                continue
            every = [c for c in (built(*p) for p in pairs) if c is not None]
            every, over = [c for c in every if c.largest_device_v() <= float(d.v_max) * (1 + 1e-9)], every
            if over and not every:
                worst = min(over, key=lambda c: c.largest_device_v())
                why.append(f"{name}: a {max(worst.device_voltages(), key=lambda r: r[1])[0]} holds {worst.largest_device_v():.4g} V and is rated {float(d.v_max):.4g} V")
                continue
            able = [c for c in every if c.reserve >= reserve * (1 - 1e-9)]
            if not able:
                best = max(every, key=lambda c: c.reserve, default=None)
                why.append(f"{name}: " + ("no pull-up carries the dim level into this rail" if best is None else f"the pull-down gives at most {best.reserve * hi * 1e3:.4g} mA as the edge starts, {best.reserve:.3g} times the bright "
                                          f"level's, and {reserve:.3g} is asked"))
                continue
            quick = able if response.edge_s is None else [c for c in able if c.edge_s <= response.edge_s * (1 + 1e-9)]
            if not quick:
                best = min(able, key=lambda c: c.edge_s)
                why.append(f"{name}: no sizing gives a {response.edge_s * 1e12:.4g} ps edge (20 to 80 %) on this load: the fastest is {best.edge_s * 1e12:.4g} ps")
                continue
            held.append(min(quick, key=lambda c: c.power_w()["total"]))
        if not held:
            raise UnrealizableResponse("no push-pull stage gives this swing. " + ". ".join(why))
        return min(held, key=lambda c: c.power_w()["total"])

    @classmethod
    def _of(cls, response, loading, bright, above, swing, stacked, d, law, fanout, c0_f, temperature_k, options):
        """The stage whose devices carry both levels at these voltages; None where the pull-up conducts none."""
        lo, hi = response.levels_a
        probe = cls(response, loading, bright, above, 1.0, 1.0, stacked, d, law, fanout, c0_f, temperature_k, options)
        dim = bright + swing
        down, up = probe._sinks(bright), probe._sources(dim)
        if not (down > 0 and up > 0):
            return None
        return cls(response, loading, bright, above, hi / down, lo / up, stacked, d, law, fanout, c0_f, temperature_k, options)

    def with_response(self, response, loading=None):
        return type(self).from_response(response, self.loading if loading is None else loading, switch=self.switch, fanout=self.fanout, c0_f=self.c0_f, temperature_k=self.temperature_k, **dict(self.options))

    # ---- its devices

    @functools.cached_property
    def _laser_v(self) -> tuple:
        lo, hi = self.response.levels_a
        r = self.loading.package.r_ohm
        return tuple(self.loading.voltage_v(i) + r * i for i in (lo, self.response.bias_a, hi))

    @property
    def output_v(self) -> tuple:
        """Its output's voltage at the laser's low and high level, V."""
        return self.bright_v + self._laser_v[2] - self._laser_v[0], self.bright_v

    @property
    def rail_v(self) -> float:
        """V_sw, the stage's own supply, V: it takes the dim level's current."""
        return self.output_v[0] - self.above_rail_v

    @property
    def supply_v(self) -> float:
        """The lifted supply, V."""
        return self._laser_v[2] + self.bright_v

    @property
    def bias_v(self) -> tuple:
        """A stack's two cascodes' gates, V over ground: the pull-down's at the rating over it, the pull-up's the rating below the output's dim level; nan for an inverter."""
        return (float(self.switch.v_max), max(self.output_v[0] - float(self.switch.v_max), 0.0)) if self.stacked else (math.nan, math.nan)

    def _sinks(self, out: float) -> float:
        """The pull-down's current with the output at ``out``, its gate up, A."""
        d = self.switch
        return self.pull_down_m * (self.law.series_density(d.v_dd, d.v_max, out) if self.stacked else self.law.density(d.v_dd, out))

    def _sources(self, out: float) -> float:
        """What the pull-up takes from the output into the rail, its gate down, A: its source is its higher end, the output."""
        above, rail = out - self.rail_v, self.rail_v
        if above <= 0:
            return 0.0
        if not self.stacked:
            return self.pull_up_m * self.law.density(out, above)
        between = self._between(out)
        return self.pull_up_m * self.law.density(between - rail + float(self.switch.v_dd), between - rail)

    def _between(self, out: float) -> float:
        """A stack's node between its pull-up's cascode and switch as the two take the dim level's current into the rail, V."""
        gate, bias, rail = self.rail_v - float(self.switch.v_dd), self.bias_v[1], self.rail_v
        return _root(lambda m: self.law.density(out - bias, out - m) - self.law.density(m - gate, m - rail), rail, out)

    @property
    def reserve(self) -> float:
        """What the pull-down can give with the output still at the dim level, over the bright level's current."""
        return self._sinks(self.output_v[0]) / self.response.levels_a[1]

    @functools.cached_property
    def r_levels_ohm(self) -> tuple:
        """What each half shows at its own level, dV/dI, ohm: the pull-up's in the dim one, the pull-down's in the bright one."""
        dim, bright = self.output_v
        h = 1e-4 * min(self.above_rail_v, bright)
        return 2 * h / (self._sources(dim + h) - self._sources(dim - h)), 2 * h / (self._sinks(bright + h) - self._sinks(bright - h))

    @property
    def r_out_ohm(self) -> float:
        """The port's one resistance, the mean of :attr:`r_levels_ohm`, ohm."""
        return sum(self.r_levels_ohm) / 2

    @property
    def r_port_ohm(self) -> float:
        return self.r_out_ohm

    @property
    def c_port_f(self) -> float:
        return float(self.switch.c_d_per_w) * (self.pull_down_m + self.pull_up_m)

    @property
    def tau_before_s(self) -> float:
        """The pre-driver's last stage, s."""
        return predriver_tau_s(self.switch, self.switch.v_dd, self.fanout)

    def device_voltages(self) -> tuple:
        """The most each device holds at the two levels, |V_GS|, |V_GD| or |V_DS|, V, each half against its own rail: rows ``(device, volts)``. A cut-off cascode's source is where it cuts off, and the pull-up's switch is held by what the cascode over
        it leaves it while the dim level's current goes into the rail."""
        d, (dim, bright), rail = self.switch, self.output_v, self.rail_v
        v_dd, v_th = float(d.v_dd), float(d.v_th)
        if not self.stacked:
            return ("pull-down", max(v_dd, dim)), ("pull-up", max(dim, abs(rail - bright), abs(rail - v_dd), v_dd - bright))
        down, up = self.bias_v
        off_down, off_up = down - v_th, up + v_th
        return (("pull-down switch", max(v_dd, off_down)), ("pull-down cascode", max(down, dim - off_down, abs(dim - down))),
                ("pull-up switch", max(v_dd + self._between(dim) - rail, rail - off_up)), ("pull-up cascode", max(dim - up, off_up - bright, abs(up - bright))))

    def largest_device_v(self) -> float:
        """The most any device holds at the two levels, V."""
        return max(v for _, v in self.device_voltages())

    @property
    def source_levels(self) -> tuple:
        lo, mid, hi = self._laser_v
        half = self.r_out_ohm * self.response.swing_a / 2
        return lo - mid - half, hi - mid + half

    def noise_a2_per_hz(self) -> dict:
        """Each half's in its own level, as a current at the port: 4 k T over its resistance (:func:`~linkelf.core.noise.devices.laser_driver_noise_a2_per_hz`)."""
        return {"stage": tuple(laser_driver_noise_a2_per_hz(temperature_k=self.temperature_k, r_ohm=r)["termination"] for r in self.r_levels_ohm)}

    def power_w(self) -> dict:
        """``laser``, ``package``, ``stage`` (what its two halves drop), ``rail`` (the dim level's current into the stage's own rail), ``switched`` (the output's and a stack's inner nodes' charge), ``predriver``; ``total``."""
        lo, hi = self.response.levels_a
        r, f_b, d = self.loading.package.r_ohm, self.response.f_b_hz, self.switch
        v_lo, _, v_hi = self._laser_v
        square = (lo * lo + hi * hi) / 2
        dim, bright = self.output_v
        rail, v_dd = self.rail_v, float(d.v_dd)
        charge = (self.c_port_f + self.loading.package.c_driver_f) * (dim - bright)
        if self.stacked:
            down, up = self.bias_v
            charge += 2 * float(d.c_d_per_w) * (self.pull_down_m * (down - float(d.v_th)) + self.pull_up_m * (rail - up - float(d.v_th)))
        chains = [predriver_chain_f(g, d, self.fanout, predriver_stage_count(g, self.c0_f, self.fanout)) for g in self.gates_f]
        pre = 0.25 * v_dd * (chains[0] * v_dd + chains[1] * (rail if self.stacked else v_dd))
        parts = {"laser": (v_lo * lo + v_hi * hi) / 2 - r * square, "package": r * square, "stage": (self.above_rail_v * lo + bright * hi) / 2, "rail": rail * lo / 2,
                 "switched": 0.25 * charge * rail * f_b, "predriver": pre * f_b}
        return {**parts, "total": sum(parts.values())}

    @property
    def gates_f(self) -> tuple:
        """The pull-down's and the pull-up's gates, F."""
        return tuple(float(self.switch.c_g_per_w) * w for w in (self.pull_down_m, self.pull_up_m))

    def given(self) -> tuple:
        kept = dict(self.options)
        return tuple(n for n in ("rail_v", "bright_v", "pull_down_m") if kept.get(n) is not None)

    def values(self) -> tuple:
        dim, bright = self.output_v
        return (("stage", "stack" if self.stacked else "inverter", ""), ("rail_v", self.rail_v, "V"), ("bright_v", bright, "V"), ("above_rail_v", self.above_rail_v, "V"), ("output_low_light_v", dim, "V"),
                ("pull_down_m", self.pull_down_m, "m"), ("pull_up_m", self.pull_up_m, "m"), ("r_dim_ohm", self.r_levels_ohm[0], "ohm"), ("r_bright_ohm", self.r_levels_ohm[1], "ohm"),
                ("reserve", self.reserve, ""), ("largest_device_v", self.largest_device_v(), "V"), ("gate_c_f", sum(self.gates_f), "F"))


def _root(f, lo, hi):
    from scipy.optimize import brentq

    return float(brentq(f, lo, hi, xtol=1e-15, rtol=1e-14))


#: the topologies by name
LASER_DRIVER_TOPOLOGIES = {"current steering": CurrentSteeringLaserDriver, "push-pull": PushPullLaserDriver}
