"""A transmitter's driver as a circuit: what its figures were quoted into, and the switching drivers of a
ring modulator.

A driver's data sheet quotes its bandwidth, gain and swing into a stated load, usually 50 ohm per leg, measured with or without the
stage's own output capacitance C_out on its pad. :class:`QuotedLoad` states that load, the twin of a TIA's quoted source
(:class:`~linkelf.core.signal.analog.tia_circuit.QuotedSource`): a response quoted with C_out on the pad already holds
C_out's pole, so a capacitance beside it, on the driver's output port or on the first shunt element after it (a package's die pad),
counts C_out twice, and a link warns (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`); so does a port of another
resistance than the quote's, where the response is taken at another load.

**The switching drivers of a ring modulator**, over the topology contract
:class:`~linkelf.core.signal.analog.driver_contract.DriverCircuit`, each a class with its own refusals:

- :class:`CmosInverterDriver`, one inverter whose supply is the swing: refused past its device's rating;
- :class:`StackedCmosDriver`, a cascode stack: each half a switch at its rail, its gate driven over the core supply by
  its own pre-driver chain, and a cascode between it and the output whose gate sits at a fixed bias, so the output swings past one
  device's rating with every device's |V_GS|, |V_GD|, |V_DS| and |V_GB| within it in both DC states; it holds up to
  2 v_max - v_th and is refused past it, naming the rating (a cascode whose gate moves with the output, a dynamic bias, would hold
  more and is not built).
- :class:`ThickOxideInverterDriver`, one inverter of thick-oxide devices, whose rating is higher and whose switches are slower;
- :class:`PushPullRingDriver`, the ring's two terminals driven in antiphase by two drivers of half the swing (each one of the
  above), so the junction sees the difference: two drivers, two pads and two bumps or bonds, the cathode's in a lifted supply domain
  (a deep n-well) that carries the junction's reverse bias as the two drivers' mid-levels apart.

Each is built from the system level and the loading in closed form (:meth:`~linkelf.core.signal.analog.driver_contract.DriverCircuit.
from_response`): the stage voltage, the devices' width, the pre-driver's taper and stages, and the figures that follow
(:meth:`~linkelf.core.signal.analog.driver_contract.DriverCircuit.figures`). The Elmore delay at the junction is, for an inverter,
``tau_pre + 2 tau_d + R_on C_L + tau_load`` (its two drains on the output), and for the cascode
``tau_pre + R_sw s C_x + (R_sw + R_c)(C_x (1 + s) + C_L) + tau_load``: the pre-driver's last stage, the switch R_sw into the node it
shares with the cascode (C_x = 2 c_d W, at the share s = dv / V_sw of the swing it takes, dv = V_b - v_th from its rail), the switch
and the cascode R_c into the pin (the two output drains and the off half's shared node at the same share) and the load, and the
load's own RC behind the pin; ``tau_d = r_sw_w k c_d_per_w``, ``R = r_sw_w k / W`` with ``k`` the overdrive's ratio at the
device's gate drive, the core supply for a switch and the bias for a cascode
(:meth:`~linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio`). Set to the edge's single-pole time constant it
gives the width; a remainder at or below 0 is refused with the largest term named.

What the run takes from the circuit as built: the rise-fall skew of the exact ladder, its two halves' 50 % times
apart(the
closed form beside it as a figure: 1.304 ps against the exact 0.741 ps on the micro-ring design's 2.5D crossing), and the latency,
the exact 50 % time with the pre-driver's earlier stages
by their single poles. Each node's energy is C dV V from the rail that charges it, a stack's shared nodes
swinging dv. The supply sensitivity is a reported figure by the circuit's own resistance law,
R as 1 / (V - V_th), not the square law.

The other driver topologies of train E's Part 2, a differential pair and a source-series-terminated (SST) stage, drive a terminated
line and are not built here: a ring's junction is a capacitance, with no DC current to terminate.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass

from linkelf.core.signal.analog.circuit_contract import Figure, UnrealizableResponse
import numpy as np
from scipy.optimize import brentq

from linkelf.core.signal.analog.driver_contract import (LN4, DeviceClass, DriveLoad, DriverCircuit, DriverFigures, DriverLargeSignal,
                                                        DriverResponse, edge_20_80, step_shape)

__all__ = ["QuotedLoad", "CmosInverterDriver", "StackedCmosDriver", "ThickOxideInverterDriver", "PushPullRingDriver",
           "DRIVER_TOPOLOGIES", "SIZINGS", "predriver_tau_s", "predriver_stage_count", "predriver_chain_f"]

LN2 = math.log(2.0)
#: the two sizings (module notes): the closed form's width, and the width whose exact edge is the response's
SIZINGS = ("closed form", "exact")
#: the exact sizing's search: the widths between these output resistances, log-spaced, and the exact edge's grid while it searches
_EXACT_R_OUT_OHM = (1e4, 0.05)
_EXACT_GRID = 61
_EXACT_POINTS = 8001
#: the exact sizing's check after its root find: the edge at the width found within this share of the response's
_EXACT_TOLERANCE = 0.01


@dataclass(frozen=True)
class QuotedLoad:
    """The load a driver's figures were quoted into (the twin of a TIA's quoted source).

    Parameters
    ----------
    r_ohm : float, default 50
        The load's resistance per leg, ohm: a data sheet's usual 50 ohm.
    holds_c_out : bool, default True
        True: the quoted figures were measured at the stage's pad with its own output capacitance C_out on it, so its response holds
        C_out's pole, and C_out belongs nowhere else in a link (no ``c_f`` on its port). False: the stage's response without C_out
        (de-embedded, or a die-level figure), so C_out sits on its port (``TxPort(c_f=...)``) once.
    note : str, default ""
        Where it comes from: stated by the data sheet, or the design's assumption.

    Raises
    ------
    ValueError
        A resistance that is not above 0.

    Examples
    --------
    >>> QuotedLoad().r_ohm, QuotedLoad().holds_c_out
    (50.0, True)
    >>> QuotedLoad(0.0)
    Traceback (most recent call last):
    ValueError: a quoted load's resistance is above 0, not 0.0
    """

    r_ohm: float = 50.0
    holds_c_out: bool = True
    note: str = ""

    def __post_init__(self):
        if not self.r_ohm > 0:
            raise ValueError(f"a quoted load's resistance is above 0, not {self.r_ohm!r}")


# ------------------------------------------------------------------ a tapered pre-driver, for any driver whose gates one drives

def predriver_tau_s(device: DeviceClass, v_stage: float, fanout: float) -> float:
    """A pre-driver chain's last stage, s, its supply ``v_stage``: r_sw_w k (2 c_d + 2 f c_g) per width, whatever its width (its load ``fanout`` times its input)."""
    k = device.overdrive_ratio(v_stage)
    return float(device.r_sw_w) * k * (2.0 * float(device.c_d_per_w) + 2.0 * float(fanout) * float(device.c_g_per_w))


def predriver_stage_count(gate_c_f: float, c0_f: float, fanout: float) -> int:
    """Stages of a chain tapered by ``fanout`` from an input of ``c0_f`` up to a load of ``gate_c_f``: at least one."""
    return max(1, math.ceil(math.log(max(gate_c_f / c0_f, 1.0)) / math.log(fanout)))


def predriver_chain_f(gate_c_f: float, device: DeviceClass, fanout: float, stages: int) -> float:
    """The capacitance a chain switches, F: its load, and each stage's gates and drains before it."""
    ratio = float(device.c_d_per_w) / (float(device.c_g_per_w) * fanout)
    return gate_c_f * sum(fanout ** (-j) for j in range(stages)) * (1.0 + ratio)


# ------------------------------------------------------------------ the switching drivers of a ring modulator

@dataclass(frozen=True)
class _Stack(DriverCircuit):
    """The single-ended topologies' shared sizing and figures (module notes): an inverter (``n`` 1, its one switch's gate driven
    over ``v_stage_v``, its supply) or a stack (``n`` 2, each half a switch whose gate the pre-driver drives over ``v_stage_v`` and a
    cascode at the fixed bias ``v_bias_v``)."""

    response: DriverResponse
    load: DriveLoad
    device: DeviceClass
    n: int
    v_stage_v: float
    width_m: float
    fanout: float = 4.0
    c0_f: float = 2e-15
    pn_mismatch: float = 0.0
    stated_r_out_ohm: float | None = None
    sizing: str = "closed form"
    width_closed_form_m: float | None = None
    #: the devices' temperature, K: the junction's thermal noise in :meth:`figures` (the design's or its device
    #: table's, 300 K where neither states one)
    temperature_k: float = 300.0
    #: a stack's cascode gate bias, V (the pull-down's; the pull-up's the swing less it): None for an inverter
    v_bias_v: float | None = None

    topology = "stack"
    #: the device class of a device table its switches are read from: the thin-oxide core device
    DEVICE_CLASS = "core"

    @classmethod
    def device_class_of(cls, side: str | None = None) -> str:
        """The device class this topology reads from a device table, :attr:`DEVICE_CLASS`; ``side`` is a push-pull
        driver's and is not read here."""
        return cls.DEVICE_CLASS

    # -- the conducting half as a ladder, shared

    @staticmethod
    def _inner_dv(device: DeviceClass, v_bias: float, swing: float) -> float:
        """A stack's inner node's swing, V: from its rail to its off level, its cascode's bias less its threshold (the source of an
        off cascode rises until it holds its threshold), at most the swing."""
        return min(float(v_bias) - float(device.v_th), float(swing))

    @classmethod
    def _series(cls, device: DeviceClass, n: int, v_stage: float, *, v_bias: float | None = None, swing: float | None = None
                ) -> tuple:
        """``(a, b, b_pin)`` of the conducting half (module notes): each series device's resistance times its width from the rail to
        the pin, ohm m; each inner node's capacitance per width at its charge's share of the swing, F/m; the pin's, F/m. An inverter:
        its switch at ``v_stage``, its two drains at the pin. A stack: its switch at ``v_stage`` and its cascode at ``v_bias``,
        their shared node 2 c_d W at dv / V_sw (it swings dv, :meth:`_inner_dv`, not the swing), and at the pin the two cascodes'
        drains and the off half's inner node at the same share (it follows the output through its cascode over dv of the swing)."""
        r, cd = float(device.r_sw_w), float(device.c_d_per_w)
        if v_bias is None:
            if int(n) != 1:
                raise ValueError("a stack's ladder takes its cascode's bias (v_bias): its devices are a switch and a cascode")
            k = device.overdrive_ratio(v_stage)
            return (r * k,) * int(n), (2.0 * cd,) * (int(n) - 1), 2.0 * cd
        share = cls._inner_dv(device, v_bias, swing) / float(swing)
        return (r * device.overdrive_ratio(v_stage), r * device.overdrive_ratio(v_bias)), (2.0 * cd * share,), 2.0 * cd * (1.0 + share)

    @staticmethod
    def _tau_pre(device: DeviceClass, v_stage: float, fanout: float) -> float:
        """The pre-driver's last stage, s (:attr:`tau_pre_s`)."""
        return predriver_tau_s(device, v_stage, fanout)

    @classmethod
    def _terms(cls, response: DriverResponse, load: DriveLoad, device: DeviceClass, n: int, v_stage: float, fanout: float, *,
               v_bias: float | None = None) -> dict:
        """The Elmore terms that do not depend on the width, s, and the width's coefficient."""
        if v_bias is None and int(n) != 1:
            raise ValueError("a stack's terms take its cascode's bias (v_bias): its devices are a switch and a cascode")
        k = device.overdrive_ratio(v_stage)
        tau_d = float(device.r_sw_w) * k * float(device.c_d_per_w)
        tau_pre = float(device.r_sw_w) * k * (2.0 * float(device.c_d_per_w) + 2.0 * float(fanout) * float(device.c_g_per_w))
        if v_bias is None:
            own, coef = n * (n + 1) * tau_d, n * float(device.r_sw_w) * k * load.total_c_f
        else:
            a, b, b_pin = cls._series(device, n, v_stage, v_bias=v_bias, swing=float(response.swing_v))
            own = sum(bj * sum(a[:j + 1]) for j, bj in enumerate(b)) + b_pin * sum(a)
            coef = sum(a) * load.total_c_f
        return {"k": k, "tau_d": tau_d, "tau_pre": tau_pre, "self": own, "load": load.internal_elmore_s(),
                "target": float(response.edge_s) / LN4, "coef": coef}

    @classmethod
    def _size(cls, response, load, device, n, v_stage, fanout, *, v_bias=None) -> float:
        t = cls._terms(response, load, device, n, v_stage, fanout, v_bias=v_bias)
        spare = t["target"] - t["tau_pre"] - t["self"] - t["load"]
        if not spare > 0:
            own = (f"the stack's own drains, n (n + 1) tau_d at n = {n}" if v_bias is None else
                   "the stack's own nodes (its inner node and the pin's drains)")
            parts = {"the pre-driver's last stage": t["tau_pre"], own: t["self"], "the load's own RC behind the pin": t["load"]}
            worst = max(parts, key=parts.get)
            fastest = LN4 * (t["tau_pre"] + t["self"] + t["load"])
            raise UnrealizableResponse(
                f"{cls.__name__}: no width gives a {response.edge_s * 1e12:.3g} ps edge (20 to 80 %) at the junction on this load: "
                f"the edge's time constant {t['target'] * 1e12:.3g} ps is spent before the switches' resistance enters "
                f"(pre-driver {t['tau_pre'] * 1e12:.3g} ps, the stack's own nodes {t['self'] * 1e12:.3g} ps, the load's own "
                f"{t['load'] * 1e12:.3g} ps; the largest: {worst}); the fastest edge it reaches is {fastest * 1e12:.3g} ps")
        return t["coef"] / spare

    @classmethod
    def _stack_ladder(cls, load: DriveLoad, device: DeviceClass, n: int, v_stage: float, w: float, r_scale: float = 1.0, *,
                      v_bias: float | None = None, swing: float | None = None) -> tuple:
        """``(ladder, r_switch)``: the conducting half as the exact ladder sees it (:meth:`_series`), its first switch the source and
        its other devices and inner nodes the ladder's first rungs before the load, the pin's own capacitance added to the load's
        first node, each device ``r_scale`` times its resistance (a half's strength apart)."""
        a, b, b_pin = cls._series(device, n, v_stage, v_bias=v_bias, swing=swing)
        rs = [ai / w * float(r_scale) for ai in a]
        lad = load.check()
        c0 = float(lad.c_f[0]) + b_pin * w
        m = len(rs) - 1
        c = tuple(bj * w for bj in b) + (c0,) + tuple(lad.c_f[1:])
        r = tuple(rs[1:]) + tuple(lad.r_ohm)
        l = (0.0,) * m + tuple(lad.l_h)
        skin = (0.0,) * m + tuple(lad.skin_hz)
        tan = (0.0,) * m + (lad.tan_delta[0] * lad.c_f[0] / c0,) + tuple(lad.tan_delta[1:])
        tcoils = (None,) * m + tuple(lad.tcoils) if lad.tcoils else ()      # a T-coil branch of the load
        return DriveLoad(c, r, l, lad.name, skin, tan, tcoils), rs[0]

    @classmethod
    def _exact_edge(cls, load, device, n, v_stage, fanout, w, *, r_scale: float = 1.0, points: int = 40001, v_bias=None,
                    swing=None) -> tuple:
        """``(t_20_80, t_50)`` at the junction of the switch-level ladder at width ``w`` (:meth:`_stack_ladder`), the pre-driver's
        last stage a pole before it."""
        lad, r_on = cls._stack_ladder(load, device, n, v_stage, w, r_scale, v_bias=v_bias, swing=swing)
        tau_pre = cls._tau_pre(device, v_stage, fanout)
        return edge_20_80(lad, r_on, tau_in_s=tau_pre, points=points)

    @classmethod
    def _exact_shape(cls, load, device, n, v_stage, fanout, w, *, points: int = 40001, v_bias=None, swing=None) -> tuple:
        """``(overshoot, settle_s)`` at the junction of the switch-level ladder at width ``w`` (:func:`step_shape`): its peak over its
        final value and its settling to 5 % from its 50 % crossing, the pre-driver's last stage a pole before it."""
        lad, r_on = cls._stack_ladder(load, device, n, v_stage, w, v_bias=v_bias, swing=swing)
        tau_pre = cls._tau_pre(device, v_stage, fanout)
        return step_shape(lad, r_on, tau_in_s=tau_pre, points=points)

    @classmethod
    def _unit_r(cls, device, n, v_stage, *, v_bias=None, swing=None) -> float:
        """The half's output resistance times the width, ohm m."""
        if v_bias is None:
            return n * float(device.r_sw_w) * device.overdrive_ratio(v_stage)
        return float(sum(cls._series(device, n, v_stage, v_bias=v_bias, swing=swing)[0]))

    @classmethod
    def _exact_scan(cls, load, device, n, v_stage, fanout, *, v_bias=None, swing=None) -> tuple:
        """The exact edge on a log grid of widths (output resistances from 10 kohm to 0.05 ohm): ``(widths, edges)``."""
        unit = cls._unit_r(device, n, v_stage, v_bias=v_bias, swing=swing)
        widths = np.geomspace(unit / _EXACT_R_OUT_OHM[0], unit / _EXACT_R_OUT_OHM[1], _EXACT_GRID)
        edges = np.array([cls._exact_edge(load, device, n, v_stage, fanout, w, points=_EXACT_POINTS, v_bias=v_bias, swing=swing)[0]
                          for w in widths])
        return widths, edges

    @classmethod
    def _size_exact(cls, response, load, device, n, v_stage, fanout, *, v_bias=None) -> float:
        """The narrowest width whose exact edge at the junction is the response's (module notes): a log grid of widths from narrow to
        wide, the first that reaches the edge, then a root find between it and the one before; refused where none reaches it, and
        where the edge at the root is more than 1 % from the response's (a jump the root find stopped on; the edge, the time the
        step spends between 20 and 80 % (:func:`~linkelf.core.signal.analog.driver_contract.time_in_band`), moves continuously
        with the width, so this holds unless the grid misses a turn)."""
        target = float(response.edge_s)
        sp = {"v_bias": v_bias, "swing": float(response.swing_v)}
        widths, edges = cls._exact_scan(load, device, n, v_stage, fanout, **sp)
        ok = np.flatnonzero(edges <= target)
        if ok.size == 0 or ok[0] == 0:
            if ok.size == 0:
                best = int(np.argmin(edges))
                raise UnrealizableResponse(
                    f"{cls.__name__}: no width gives a {target * 1e12:.3g} ps edge (20 to 80 %) at the junction on this load, by the "
                    f"exact ladder: the fastest it reaches is {edges[best] * 1e12:.3g} ps, at {widths[best] * 1e6:.4g} um (an output "
                    f"resistance of {cls._unit_r(device, n, v_stage, **sp) / widths[best]:.3g} ohm)")
            return float(widths[0])
        i = int(ok[0])
        f = lambda lw: cls._exact_edge(load, device, n, v_stage, fanout, math.exp(lw), points=_EXACT_POINTS, **sp)[0] - target  # noqa: E731
        w = float(math.exp(brentq(f, math.log(widths[i - 1]), math.log(widths[i]), xtol=1e-9, rtol=1e-12)))
        got = cls._exact_edge(load, device, n, v_stage, fanout, w, **sp)[0]
        if not abs(got - target) <= _EXACT_TOLERANCE * target:
            raise UnrealizableResponse(
                f"{cls.__name__}: the exact sizing's root at {w * 1e6:.4g} um gives a {got * 1e12:.4g} ps edge, not the response's "
                f"{target * 1e12:.4g} ps within {100 * _EXACT_TOLERANCE:g} %: the edge jumps across it there")
        return w

    @classmethod
    def _build(cls, response, load, device, n, v_stage, *, fanout=4.0, c0_f=2e-15, pn_mismatch=0.0, stated_r_out_ohm=None,
               sizing="closed form", v_bias=None, **extra):
        load = load.check()
        if not (float(response.swing_v) > 0 and float(response.edge_s) > 0 and float(response.f_b_hz) > 0):
            raise ValueError("a driver's response has a swing, an edge and a bit rate above 0")
        if not float(fanout) > 1:
            raise ValueError(f"the pre-driver's fanout is above 1, not {fanout!r}")
        if not 0.0 <= float(pn_mismatch) < 2.0:
            raise ValueError(f"pn_mismatch, the pull-up's and the pull-down's resistances apart over their mean, is in [0, 2), not "
                             f"{pn_mismatch!r}")
        if sizing not in SIZINGS:
            raise ValueError(f"a driver's sizing is one of {SIZINGS}, not {sizing!r}")
        try:
            w_cf = cls._size(response, load, device, n, v_stage, fanout, v_bias=v_bias)
        except UnrealizableResponse:
            if sizing == "closed form":
                raise
            w_cf = None
        w = w_cf if sizing == "closed form" else cls._size_exact(response, load, device, n, v_stage, fanout, v_bias=v_bias)
        return cls(response, load, device, int(n), float(v_stage), float(w), float(fanout), float(c0_f), float(pn_mismatch),
                   stated_r_out_ohm, sizing, w_cf, v_bias_v=None if v_bias is None else float(v_bias), **extra)

    # -- the circuit's values

    def _spec(self) -> dict:
        return {"v_bias": self.v_bias_v, "swing": self.swing_v}

    def _half(self) -> tuple:
        return self._series(self.device, self.n, self.v_stage_v, **self._spec())

    @property
    def _k(self) -> float:
        return self.device.overdrive_ratio(self.v_stage_v)

    @property
    def r_on_ohm(self) -> float:
        """The switch's on-resistance at its gate drive, ohm (an inverter's one device; a stack's switch at the rail)."""
        return float(self.device.r_sw_w) * self._k / self.width_m

    @property
    def r_cascode_ohm(self) -> float:
        """A stack's cascode's on-resistance at its bias, its source at the rail, ohm; 0 for an inverter."""
        if self.v_bias_v is None:
            return 0.0
        return float(self.device.r_sw_w) * self.device.overdrive_ratio(self.v_bias_v) / self.width_m

    @property
    def swing_v(self) -> float:
        if self.v_bias_v is None:
            return self.n * self.v_stage_v
        return float(self.response.swing_v)

    @property
    def r_out_ohm(self) -> float:
        if self.v_bias_v is None:
            return self.n * self.r_on_ohm
        return self.r_on_ohm + self.r_cascode_ohm

    @property
    def c_out_f(self) -> float:
        """The driver's own capacitance at its pin, F: the two output devices' drains, 2 c_d W; a stack's off half's inner node beside
        them at its charge's share (:meth:`_series`)."""
        if self.v_bias_v is None:
            return 2.0 * float(self.device.c_d_per_w) * self.width_m
        return self._half()[2] * self.width_m

    @property
    def tau_d_s(self) -> float:
        return float(self.device.r_sw_w) * self._k * float(self.device.c_d_per_w)

    @property
    def tau_pre_s(self) -> float:
        """The pre-driver's last stage, s: r_sw_w k (2 c_d + 2 f c_g) per width, whatever its width (its load f times its input), k
        at its domain's ``v_stage_v``."""
        d = self.device
        return float(d.r_sw_w) * self._k * (2.0 * float(d.c_d_per_w) + 2.0 * self.fanout * float(d.c_g_per_w))

    @property
    def tau_inner_s(self) -> float:
        """The inner nodes' share of the Elmore delay, s: 0 for an inverter; a stack's inner node at its charge's share through its
        switch."""
        if self.v_bias_v is None:
            return self.n * (self.n - 1) * self.tau_d_s
        a, b, _ = self._half()
        return sum(bj * sum(a[:j + 1]) for j, bj in enumerate(b))

    @property
    def gate_c_f(self) -> float:
        """Each pre-driver chain's load, F: both gates of an inverter (2 c_g W), a stack's switch's gate (c_g W)."""
        return (2.0 if self.n == 1 else 1.0) * float(self.device.c_g_per_w) * self.width_m

    @property
    def chains(self) -> int:
        """Pre-driver chains: one for an inverter, one per half for a stack (its cascodes' gates are fixed biases)."""
        return 1 if self.n == 1 else 2

    @property
    def predriver_stages(self) -> int:
        """Stages of each chain, tapered by ``fanout`` from ``c0_f``: at least one."""
        return predriver_stage_count(self.gate_c_f, self.c0_f, self.fanout)

    def elmore_s(self) -> float:
        """The Elmore delay at the junction, s (module notes): the response's time constant by construction, closed-form sizing."""
        return self.tau_pre_s + self.tau_inner_s + self.load.elmore_s(self.r_out_ohm, self.c_out_f)

    def _exact_args(self) -> tuple:
        return self.load, self.device, self.n, self.v_stage_v, self.fanout, self.width_m

    @functools.cached_property
    def _edges(self) -> dict:
        m = self.pn_mismatch
        args, sp = self._exact_args(), self._spec()
        r_rise, t50_rise = self._exact_edge(*args, r_scale=1.0 + m / 2.0, **sp)
        r_fall, t50_fall = self._exact_edge(*args, r_scale=1.0 - m / 2.0, **sp)
        mean, t50_mean = self._exact_edge(*args, **sp)
        overshoot, settle = self._exact_shape(*args, **sp)
        return {"rise_20_80_s": r_rise, "fall_20_80_s": r_fall, "edge_20_80_s": mean, "skew_s": t50_rise - t50_fall,
                "t50_s": t50_mean, "overshoot": overshoot, "settle_5pct_s": settle}

    def edges_s(self) -> dict:
        """The exact edges (:func:`~linkelf.core.signal.analog.driver_contract.edge_20_80`) of the switch-level ladder, the
        conducting half's devices and inner node before the load (:meth:`_stack_ladder`), the pre-driver's last stage a pole before
        it: 20 to 80 % and 50 % times of the rising and the falling junction, each through its own half's resistance; their 50 %
        times apart, the rise-fall skew the block runs (:attr:`skew_s`)."""
        return dict(self._edges)

    def drive_ladder(self) -> tuple:
        """``(r_source_ohm, c_first_f, pieces)``: the conducting half's switch and the node after it, the section's source port, then
        its further devices and nodes as ``(r_ohm, c_f)`` rungs, the last node the output pin with :attr:`c_out_f` (:meth:`_series`);
        an inverter's, ``(R_out, C_out, ())``."""
        a, b, b_pin = self._half()
        w = self.width_m
        rs = [ai / w for ai in a]
        nodes = [bj * w for bj in b] + [b_pin * w]
        return rs[0], nodes[0], tuple(zip(rs[1:], nodes[1:]))

    def _r_halves(self) -> tuple:
        m = self.pn_mismatch
        return self.r_out_ohm * (1.0 + m / 2.0), self.r_out_ohm * (1.0 - m / 2.0)

    @property
    def skew_s(self) -> float:
        """The rise-fall skew, s: the exact ladder's 50 % times of the rising and the falling junction apart (:meth:`edges_s`), each
        through its own half's resistance; what the block runs (:meth:`large_signal`)."""
        return float(self._edges["skew_s"])

    @property
    def skew_closed_form_s(self) -> float:
        """The rise-fall skew in closed form, s: ln 2 times the Elmore delays' difference of the two halves, whose terms through the
        switches scale with their resistance (the inner nodes' and the switches' into the pin and the load), so m times them; the
        rising junction's later for a weaker pull-up. Reported beside the exact :attr:`skew_s`."""
        through = self.tau_inner_s + self.r_out_ohm * (self.c_out_f + self.load.total_c_f)
        return LN2 * self.pn_mismatch * through

    @property
    def skew_random_sigma_s(self) -> float:
        """The rise-fall skew's random part, one sigma, s: each device's threshold drawn with a_vt / sqrt(W L) (Pelgrom), its
        resistance moved by that over its own overdrive, the devices of a half in series, the two halves independent; each through
        the capacitance after it (its Elmore weight)."""
        d = self.device
        sigma_vt = float(d.a_vt) / math.sqrt(self.width_m * float(d.l_ch))
        if self.v_bias_v is None:
            rel = sigma_vt / (self.v_stage_v - float(d.v_th)) / math.sqrt(self.n)
            return LN2 * self.r_out_ohm * rel * math.sqrt(2.0) * (self.c_out_f + self.load.total_c_f)
        after_pin = self.c_out_f + self.load.total_c_f
        c_x = self.tau_inner_s / self.r_on_ohm
        d_sw = self.r_on_ohm * sigma_vt / (self.v_stage_v - float(d.v_th)) * (c_x + after_pin)
        d_c = self.r_cascode_ohm * sigma_vt / (self.v_bias_v - float(d.v_th)) * after_pin
        return LN2 * math.sqrt(2.0) * math.sqrt(d_sw ** 2 + d_c ** 2)

    def latency_closed_form_s(self) -> float:
        """The pre-driver's stages and the output's 50 % delay by single poles, ln 2 times each, s: reported beside :meth:`latency_s`."""
        return LN2 * (self.predriver_stages * self.tau_pre_s + self.tau_inner_s + self.load.elmore_s(self.r_out_ohm, self.c_out_f))

    def latency_s(self) -> float:
        """The stage's latency, s: the pre-driver's stages before its last by single poles, ln 2 tau_pre each, then the exact ladder's
        50 % time at the junction (its last stage the pole before it; :meth:`edges_s`), the circuit as built."""
        return LN2 * (self.predriver_stages - 1) * self.tau_pre_s + float(self._edges["t50_s"])

    def _delay_supply_scaled(self, s: float) -> float:
        """The latency with the resistances the supply sets scaled by ``s``: the pre-driver's stages and the switch (a stack's cascode
        sits at a fixed bias)."""
        lad, r_sw = self._stack_ladder(self.load, self.device, self.n, self.v_stage_v, self.width_m, **self._spec())
        _, t50 = edge_20_80(lad, r_sw * s, tau_in_s=self.tau_pre_s * s)
        return LN2 * (self.predriver_stages - 1) * self.tau_pre_s * s + t50

    @functools.cached_property
    def supply_sensitivity_s_per_v(self) -> float:
        """The delay's change per volt of the supply that drives the switches' gates (the pre-driver's domain), s/V, a reported
        figure (the supply's tone is not modelled while the clock path has no circuit). The circuit's own law: a
        device's resistance goes as 1 / (V - V_th) (:meth:`~linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio`),
        so the delay through the resistances the supply sets, the pre-driver's stages and the switch (a stack's cascode at its fixed
        bias), moves by its derivative in their common scale s over (V - V_th): d(latency)/ds / (V - V_th), the derivative by a
        central difference of the exact latency (:meth:`latency_s`) at s = 1 +- 1e-3."""
        h = 1e-3
        return (self._delay_supply_scaled(1.0 + h) - self._delay_supply_scaled(1.0 - h)) / (2.0 * h) / (
            self.v_stage_v - float(self.device.v_th))

    def device_voltages(self) -> tuple:
        """Each device's worst terminal voltages in each DC state (the output low, the output high), V: rows ``{half, device, state,
        v_gs, v_gd, v_ds, v_gb}`` of magnitudes, the bodies at their half's rail. A stack's off cascode's source anywhere from its
        bias less its threshold to its bias (module notes), the worst of the two taken; every other node at its rail."""
        d, v_sw, g = self.device, self.swing_v, self.v_stage_v
        rows = []

        def row(half, dev, state, nodes):
            gs = max(abs(gg - ss) for gg, ss, dd, bb in nodes)
            gd = max(abs(gg - dd) for gg, ss, dd, bb in nodes)
            ds = max(abs(dd - ss) for gg, ss, dd, bb in nodes)
            gb = max(abs(gg - bb) for gg, ss, dd, bb in nodes)
            rows.append({"half": half, "device": dev, "state": state, "v_gs": gs, "v_gd": gd, "v_ds": ds, "v_gb": gb})

        if self.v_bias_v is None:
            # the inverter: gate, source, drain, body
            row("pull-down", "switch", "output low", [(g, 0.0, 0.0, 0.0)])
            row("pull-down", "switch", "output high", [(0.0, 0.0, v_sw, 0.0)])
            row("pull-up", "switch", "output high", [(v_sw - g, v_sw, v_sw, v_sw)])
            row("pull-up", "switch", "output low", [(v_sw, v_sw, 0.0, v_sw)])
            return tuple(rows)
        vb = float(self.v_bias_v)
        x_off = (min(vb - float(d.v_th), v_sw), min(vb, v_sw))                  # the pull-down's inner node, its half off
        y_off = (v_sw - x_off[0], v_sw - x_off[1])                               # the pull-up's, mirrored
        # output low: the pull-down on (its nodes at 0), the pull-up off
        row("pull-down", "switch", "output low", [(g, 0.0, 0.0, 0.0)])
        row("pull-down", "cascode", "output low", [(vb, 0.0, 0.0, 0.0)])
        row("pull-up", "switch", "output low", [(v_sw, v_sw, y, v_sw) for y in y_off])
        row("pull-up", "cascode", "output low", [(v_sw - vb, y, 0.0, v_sw) for y in y_off])
        # output high: the pull-up on (its nodes at v_sw), the pull-down off
        row("pull-up", "switch", "output high", [(v_sw - g, v_sw, v_sw, v_sw)])
        row("pull-up", "cascode", "output high", [(v_sw - vb, v_sw, v_sw, v_sw)])
        row("pull-down", "switch", "output high", [(0.0, 0.0, x, 0.0) for x in x_off])
        row("pull-down", "cascode", "output high", [(vb, x, v_sw, 0.0) for x in x_off])
        return tuple(rows)

    def largest_device_v(self) -> float:
        """The largest terminal voltage any device holds in a DC state, V (:meth:`device_voltages`)."""
        return max(max(r["v_gs"], r["v_gd"], r["v_ds"], r["v_gb"]) for r in self.device_voltages())

    def inner_nodes(self) -> tuple:
        """A stack's inner nodes, one per half: rows ``{half, c_f, v_on_v, v_off_v, dv_v, rail_v}``, the node's capacitance (its
        switch's drain and its cascode's source, 2 c_d W), its voltage with its half on and off (:meth:`_inner_dv`), its swing and
        the rail that charges it (the top rail: the pull-up's node through its switch, the pull-down's through its cascode from the
        output as the output rises). None for an inverter."""
        if self.v_bias_v is None:
            return ()
        c = 2.0 * float(self.device.c_d_per_w) * self.width_m
        dv = self._inner_dv(self.device, self.v_bias_v, self.swing_v)
        v = self.swing_v
        return ({"half": "pull-down", "c_f": c, "v_on_v": 0.0, "v_off_v": dv, "dv_v": dv, "rail_v": v},
                {"half": "pull-up", "c_f": c, "v_on_v": v, "v_off_v": v - dv, "dv_v": dv, "rail_v": v})

    def energy_j_per_bit(self) -> dict:
        """The energy per bit, J, and its parts, for random data (a rising transition a quarter of the bits; each node charged once a
        rising transition by its swing dV from the rail that charges it, C dV V): ``load`` (1/4) C_L V_sw^2; ``own`` the output
        node's drains, (1/4) 2 c_d W V_sw^2; ``inner`` a stack's inner nodes (:meth:`inner_nodes`), (1/4) C dV V_sw each;
        ``predriver`` every chain's nodes at its domain's swing, an inverter's from its own supply, a stack's pull-down chain over
        [0, v_stage] from its own and its pull-up chain over [V_sw - v_stage, V_sw] from the top rail (C v_stage V_sw: the charge
        passes into the domain's lower rail, its regulator's); ``crowbar`` both halves on during the gate's ramp (Veendrick's
        form, an upper estimate, the current's charge from the top rail, none where v_stage < 2 V_th); ``total``."""
        d = self.device
        v_sw, v = self.swing_v, self.v_stage_v
        load = 0.25 * self.load.total_c_f * v_sw ** 2
        own = 0.25 * (2.0 * float(d.c_d_per_w) * self.width_m) * v_sw ** 2
        inner = sum(0.25 * x["c_f"] * x["dv_v"] * x["rail_v"] for x in self.inner_nodes())
        chain = predriver_chain_f(self.gate_c_f, d, self.fanout, self.predriver_stages)
        pre = 0.25 * self.chains * chain * v ** 2 if self.v_bias_v is None else 0.25 * chain * (v * v + v * v_sw)
        beta = 1.0 / (self.r_on_ohm * (v - float(d.v_th)))
        ramp = 2.2 * self.tau_pre_s / 0.8
        share = self.n if self.v_bias_v is None else v_sw / v
        crow = 0.5 * share * beta / 24.0 * max(v - 2.0 * float(d.v_th), 0.0) ** 3 * ramp
        total = load + own + inner + pre + crow
        return {"load": load, "own": own, "inner": inner, "predriver": pre, "crowbar": crow, "total": total}

    def large_signal(self) -> DriverLargeSignal:
        """The pre-driver's last stage as the pole, the exact rise-fall skew (:attr:`skew_s`) and the latency as built; a stack's inner
        node is a rung of the section (:meth:`drive_ladder`)."""
        return DriverLargeSignal(self.swing_v, self.tau_pre_s, self.skew_s, self.latency_s())

    def figures(self) -> DriverFigures:
        e = self.energy_j_per_bit()
        x = self.edges_s()
        given = [Figure("swing_v", float(self.response.swing_v), "V", "given"), Figure("edge_s", float(self.response.edge_s), "s", "given"),
                 Figure("f_b_hz", float(self.response.f_b_hz), "Hz", "given"), Figure("pn_mismatch", self.pn_mismatch, "", "given"),
                 Figure("sizing", self.sizing, "", "given")]
        derived = [Figure("n", self.n, "", "derived"), Figure("v_stage_v", self.v_stage_v, "V", "derived"),
                   Figure("v_bias_v", math.nan if self.v_bias_v is None else self.v_bias_v, "V", "derived"),
                   Figure("width_m", self.width_m, "m", "derived"),
                   Figure("width_closed_form_m", math.nan if self.width_closed_form_m is None else self.width_closed_form_m, "m",
                          "derived"),
                   Figure("r_on_ohm", self.r_on_ohm, "ohm", "derived"), Figure("r_cascode_ohm", self.r_cascode_ohm, "ohm", "derived"),
                   Figure("r_out_ohm", self.r_out_ohm, "ohm", "derived"), Figure("c_out_f", self.c_out_f, "F", "derived"),
                   Figure("gate_c_f", self.gate_c_f, "F", "derived"), Figure("chains", self.chains, "", "derived"),
                   Figure("predriver_stages", self.predriver_stages, "", "derived"),
                   Figure("tau_pre_s", self.tau_pre_s, "s", "derived"), Figure("tau_inner_s", self.tau_inner_s, "s", "derived"),
                   Figure("largest_swing_v", self.largest_swing_v(self.device, **self._largest_options()), "V", "derived"),
                   Figure("largest_device_v", self.largest_device_v(), "V", "derived"),
                   Figure("elmore_s", self.elmore_s(), "s", "derived"),
                   Figure("edge_closed_form_s", LN4 * self.elmore_s(), "s", "derived"),
                   Figure("edge_20_80_s", x["edge_20_80_s"], "s", "derived"),
                   Figure("rise_20_80_s", x["rise_20_80_s"], "s", "derived"), Figure("fall_20_80_s", x["fall_20_80_s"], "s", "derived"),
                   Figure("rise_10_90_s", x["edge_20_80_s"] * math.log(9.0) / LN4, "s", "derived"),
                   Figure("overshoot_pct", 100.0 * x["overshoot"], "%", "derived"),
                   Figure("settle_5pct_s", x["settle_5pct_s"], "s", "derived"),
                   Figure("skew_s", self.skew_s, "s", "derived"), Figure("skew_exact_s", x["skew_s"], "s", "derived"),
                   Figure("skew_closed_form_s", self.skew_closed_form_s, "s", "derived"),
                   Figure("skew_random_sigma_s", self.skew_random_sigma_s, "s", "derived"),
                   Figure("supply_sensitivity_s_per_v", self.supply_sensitivity_s_per_v, "s/V", "derived"),
                   Figure("latency_s", self.latency_s(), "s", "derived"),
                   Figure("latency_closed_form_s", self.latency_closed_form_s(), "s", "derived"),
                   *(Figure(f"energy_{k}_j_per_bit", v, "J", "derived") for k, v in e.items()),
                   Figure("noise_v_rms", self.noise_v_rms(), "V", "derived")]
        stated = [Figure("r_out_ohm", float(self.stated_r_out_ohm), "ohm", "stated", "the system level's driver_ohm")] \
            if self.stated_r_out_ohm is not None else []
        return DriverFigures(given + derived, stated)

    def _largest_options(self) -> dict:
        return {}

    def _fastest_edge_s(self) -> float:
        """The fastest edge its topology reaches at its devices' drives on this load, s: ln 4 times the Elmore terms that do not
        fall with the width (the width without bound)."""
        t = self._terms(self.response, self.load, self.device, self.n, self.v_stage_v, self.fanout, v_bias=self.v_bias_v)
        return LN4 * (t["tau_pre"] + t["self"] + t["load"])

    def _fastest_exact_edge_s(self) -> float:
        """The fastest exact edge on its width grid (:meth:`_exact_scan`), s."""
        return float(np.min(self._exact_scan(self.load, self.device, self.n, self.v_stage_v, self.fanout, **self._spec())[1]))

    @classmethod
    def fastest_edge_s(cls, response: DriverResponse, load: DriveLoad, device: DeviceClass, *, sizing: str = "closed form",
                       **options) -> float:
        """The fastest 20 to 80 % edge the topology reaches on ``load`` at ``response``'s swing, s: by its single-pole equivalent
        (ln 4 times the Elmore delay, the width without bound) for ``sizing`` ``"closed form"``, by the exact ladder over its width
        grid for ``"exact"``; what an edge refused for speed may be relaxed to. Refused as :meth:`from_response` is for the swing (a
        rating)."""
        probe = cls.from_response(DriverResponse(float(response.swing_v), 1.0, float(response.f_b_hz)), load, device, **options)
        return probe._fastest_exact_edge_s() if sizing == "exact" else probe._fastest_edge_s()


class CmosInverterDriver(_Stack):
    """One CMOS inverter whose supply is the swing (module notes): its devices hold the whole swing, so the swing is at most their
    rating; its width from the edge on the load.

    Examples
    --------
    >>> from linkelf.core.signal.analog.driver_contract import DeviceClass, DriveLoad, DriverResponse
    >>> core = DeviceClass("core", "thin", 0.8, 0.88, 0.25, 600e-6, 1.0e-9, 0.8e-9, 1.1e-9, 18e-9)
    >>> d = CmosInverterDriver.from_response(DriverResponse(0.8, 13e-12, 53.125e9), DriveLoad((50e-15, 15e-15), (60.0,)), core)
    >>> d.n, round(d.r_out_ohm, 3), round(d.elmore_s() * 1e12, 6) == round(13 / math.log(4), 6)
    (1, 27.039, True)
    """

    topology = "inverter"

    @classmethod
    def from_response(cls, response, load, device, **options):
        if device.oxide != "thin" and cls is CmosInverterDriver:
            raise UnrealizableResponse(f"a CMOS inverter on the core supply takes a thin-oxide device, not {device.name!r} "
                                       f"({device.oxide}): the thick-oxide inverter is ThickOxideInverterDriver")
        v = float(response.swing_v)
        if v > float(device.v_max):
            raise UnrealizableResponse(f"{cls.__name__}: its supply is the swing, {v:g} V, past the {device.name} device's rating "
                                       f"{float(device.v_max):g} V (|V_GS| and |V_DS|)")
        return cls._build(response, load, device, 1, v, **options)

    @classmethod
    def largest_swing_v(cls, device, **options):
        return float(device.v_max)


class ThickOxideInverterDriver(CmosInverterDriver):
    """One inverter of thick-oxide devices (module notes): a higher rating, slower switches.

    Raises
    ------
    UnrealizableResponse
        A device class that is not thick-oxide, or a swing past its rating, or an edge its switches cannot reach.
    """

    topology = "thick inverter"
    DEVICE_CLASS = "thick"

    @classmethod
    def from_response(cls, response, load, device, **options):
        if device.oxide != "thick":
            raise UnrealizableResponse(f"a thick-oxide inverter takes a thick-oxide device, not {device.name!r} ({device.oxide})")
        return super().from_response(response, load, device, **options)


@dataclass(frozen=True)
class StackedCmosDriver(_Stack):
    """A cascode stack (module notes): each half a thin-oxide switch at its rail, its gate driven by the pre-driver over
    the core supply (``v_stage_v``, v_dd), and a thin-oxide cascode between it and the output, its gate at a fixed bias
    (``v_bias_v`` for the pull-down, the swing less it for the pull-up), so the output swings past one device's rating with every
    device's |V_GS|, |V_GD|, |V_DS| and |V_GB| within it in both DC states (:meth:`device_voltages`); refused past it.

    Its cascode holds its bias as V_GS with the output at its half's rail (every node of the half there), and the swing less its
    source's off level as V_DS with the output at the other rail; that source rises until the cascode holds its threshold, and leakage
    can take it to the bias, so it is checked anywhere from V_b - v_th to V_b. So V_sw - v_max + v_th <= V_b <= v_max, which holds
    only for V_sw <= 2 v_max - v_th (:meth:`largest_swing_v`); V_b is the core supply v_dd where that window holds it, else the
    window's nearer end. More devices at fixed biases do not raise it: the output's own device holds the same two voltages, so the
    stack is two devices a half (``n`` 2, at most ``n_max``); a swing past it takes a cascode whose gate moves with the output (a
    dynamic bias), which is not built. The earlier form, n devices each gated over its own domain of V_sw / n, put device
    k's gate k V_sw / n above its source with its half on: past its rating, a defect, not a second topology.

    Examples
    --------
    >>> from linkelf.core.signal.analog.driver_contract import DeviceClass, DriveLoad, DriverResponse
    >>> core = DeviceClass("core", "thin", 0.8, 0.88, 0.25, 600e-6, 1.0e-9, 0.8e-9, 1.1e-9, 18e-9)
    >>> d = StackedCmosDriver.from_response(DriverResponse(1.4, 20e-12, 53.125e9), DriveLoad((50e-15, 15e-15), (60.0,)), core)
    >>> d.n, d.v_stage_v, d.v_bias_v, round(d.largest_device_v(), 6) <= core.v_max
    (2, 0.8, 0.8, True)
    >>> StackedCmosDriver.from_response(DriverResponse(2.0, 20e-12, 53.125e9), DriveLoad((50e-15, 15e-15), (60.0,)), core)
    Traceback (most recent call last):
    linkelf.core.signal.analog.circuit_contract.UnrealizableResponse: StackedCmosDriver: 2 V is past what a switch and a cascode at a fixed bias hold within the core device's rating (0.88 V on |V_GS|, |V_GD|, |V_DS| and |V_GB|): at most 2 v_max - v_th = 1.51 V. Its cascode holds its bias V_b as V_GS with the output at its half's rail and V_sw - V_b + v_th as V_DS with the output at the other (its source no higher than V_b - v_th), so the bias needs 1.37 V <= V_b <= 0.88 V; more devices at fixed biases hold the same, and a swing past it takes a cascode whose gate moves with the output (a dynamic bias), not built
    """

    n_max: int = 4
    topology = "stack"

    @staticmethod
    def bias_window(device: DeviceClass, swing: float) -> tuple:
        """``(low, high)``: the cascode's gate biases (the pull-down's, V) that hold every device within the rating at ``swing``
        (class notes): swing - v_max + v_th to v_max, above v_th; empty (low > high) past :meth:`largest_swing_v`."""
        return max(float(swing) - float(device.v_max) + float(device.v_th), float(device.v_th)), float(device.v_max)

    @classmethod
    def from_response(cls, response, load, device, *, n_max: int = 4, **options):
        if device.oxide != "thin":
            raise UnrealizableResponse(f"a stacked CMOS driver takes thin-oxide devices, not {device.name!r} ({device.oxide})")
        if int(n_max) < 2:
            raise UnrealizableResponse(f"{cls.__name__}: a stack is a switch and a cascode a half, two devices; n_max {int(n_max)} "
                                       "allows fewer")
        v = float(response.swing_v)
        low, high = cls.bias_window(device, v)
        if not low <= high:
            raise UnrealizableResponse(
                f"{cls.__name__}: {v:g} V is past what a switch and a cascode at a fixed bias hold within the {device.name} device's "
                f"rating ({float(device.v_max):g} V on |V_GS|, |V_GD|, |V_DS| and |V_GB|): at most 2 v_max - v_th = "
                f"{cls.largest_swing_v(device):.4g} V. Its cascode holds its bias V_b as V_GS with the output at its half's rail and "
                f"V_sw - V_b + v_th as V_DS with the output at the other (its source no higher than V_b - v_th), so the bias needs "
                f"{low:.4g} V <= V_b <= {high:.4g} V; more devices at fixed biases hold the same, and a swing past it takes a cascode "
                f"whose gate moves with the output (a dynamic bias), not built")
        v_drive = min(float(device.v_dd), float(device.v_max))
        v_bias = min(max(v_drive, low), high)
        out = cls._build(response, load, device, 2, v_drive, v_bias=v_bias, n_max=int(n_max), **options)
        if not out.largest_device_v() <= float(device.v_max) * (1 + 1e-12):
            raise UnrealizableResponse(f"{cls.__name__}: a device holds {out.largest_device_v():.4g} V past the {device.name} "
                                       f"device's rating {float(device.v_max):g} V")
        return out

    @classmethod
    def largest_swing_v(cls, device, *, n_max: int = 4, **options):
        """2 v_max - v_th (class notes); 0 where ``n_max`` allows fewer than two devices."""
        return 2.0 * float(device.v_max) - float(device.v_th) if int(n_max) >= 2 else 0.0

    def _largest_options(self) -> dict:
        return {"n_max": self.n_max}


_SIDES = {"inverter": CmosInverterDriver, "stack": StackedCmosDriver, "thick inverter": ThickOxideInverterDriver}


@dataclass(frozen=True)
class PushPullRingDriver(DriverCircuit):
    """The ring's anode and cathode driven in antiphase, each by a driver of half the swing (module notes): the junction sees
    their difference, V_sw, and each side's devices half of it.

    The circuit is one side's (``side_circuit``), built on the side's half-circuit load: its crossing and half the junction, R_j / 2
    in series with 2 C_j to the junction's midpoint, which the antiphase holds still. So a section with per-leg values (the side's
    crossing, a junction of R_j / 2 and 2 C_j) driven by the differential open-circuit swing V_sw is the push-pull link exactly; its
    source resistance and pin capacitance per leg are the side's.

    Every junction transition is one side's pull-up and the other's pull-down, the rising and the falling alike, so their
    strengths apart move both by the same and the rise-fall skew cancels exactly (the mirror). The two sides' energies add; each
    side's crossing swings half the swing, so its energy is half the single-ended crossing's; the junction's is the same.

    Attributes
    ----------
    side_circuit : DriverCircuit
        One side's circuit (an inverter, a stack or a thick-oxide inverter) at V_sw / 2.
    side : str
    """

    response: DriverResponse
    load: DriveLoad
    side_circuit: _Stack
    side: str = "stack"
    #: as a single-ended circuit's
    temperature_k: float = 300.0

    topology = "push-pull"

    @classmethod
    def device_class_of(cls, side: str = "stack") -> str:
        """The device class a push-pull driver of ``side`` sides reads from a device table: its sides'."""
        if side not in _SIDES:
            raise ValueError(f"a push-pull driver's side is one of {tuple(_SIDES)}, not {side!r}")
        return _SIDES[side].DEVICE_CLASS

    @classmethod
    def from_response(cls, response, load, device, *, side: str = "stack", **options):
        """``load`` is one side's half-circuit (its crossing, then R_j / 2 and 2 C_j); ``side`` one of ``"inverter"``,
        ``"stack"``, ``"thick inverter"``."""
        if side not in _SIDES:
            raise ValueError(f"a push-pull driver's side is one of {tuple(_SIDES)}, not {side!r}")
        half = DriverResponse(0.5 * float(response.swing_v), float(response.edge_s), float(response.f_b_hz))
        if side != "stack":
            options = {k: v for k, v in options.items() if k != "n_max"}
        try:
            circuit = _SIDES[side].from_response(half, load, device, **options)
        except UnrealizableResponse as e:
            raise UnrealizableResponse(f"{cls.__name__} with {side} sides: {e}") from None
        return cls(response, load.check(), circuit, side)

    @classmethod
    def largest_swing_v(cls, device, *, side: str = "stack", **options):
        if side != "stack":
            options = {k: v for k, v in options.items() if k != "n_max"}
        return 2.0 * _SIDES[side].largest_swing_v(device, **options)

    @classmethod
    def fastest_edge_s(cls, response, load, device, *, side: str = "stack", sizing: str = "closed form", **options) -> float:
        """Its side's fastest edge on the half-circuit load (:meth:`_Stack.fastest_edge_s`)."""
        probe = cls.from_response(DriverResponse(float(response.swing_v), 1.0, float(response.f_b_hz)), load, device, side=side,
                                  **options)
        s = probe.side_circuit
        return s._fastest_exact_edge_s() if sizing == "exact" else s._fastest_edge_s()

    def drive_ladder(self) -> tuple:
        """Its side's (:meth:`_Stack.drive_ladder`), per leg."""
        return self.side_circuit.drive_ladder()

    def device_voltages(self) -> tuple:
        """Its side's (:meth:`_Stack.device_voltages`), each side's on its own rails (the cathode's lifted)."""
        return self.side_circuit.device_voltages()

    def largest_device_v(self) -> float:
        return self.side_circuit.largest_device_v()

    def inner_nodes(self) -> tuple:
        """Both sides' inner nodes (:meth:`_Stack.inner_nodes`), each side's on its own rails."""
        return self.side_circuit.inner_nodes() * 2

    @property
    def swing_v(self) -> float:
        return 2.0 * self.side_circuit.swing_v

    @property
    def r_out_ohm(self) -> float:
        return self.side_circuit.r_out_ohm

    @property
    def c_out_f(self) -> float:
        return self.side_circuit.c_out_f

    @property
    def skew_s(self) -> float:
        return 0.0

    @property
    def supply_sensitivity_s_per_v(self) -> float:
        """Each side's (both sides' supplies moved together: the two sides' delays move alike and the junction's edge with them)."""
        return self.side_circuit.supply_sensitivity_s_per_v

    def energy_j_per_bit(self) -> dict:
        return {k: 2.0 * v for k, v in self.side_circuit.energy_j_per_bit().items()}

    def large_signal(self) -> DriverLargeSignal:
        s = self.side_circuit
        return DriverLargeSignal(self.swing_v, s.tau_pre_s, 0.0, s.latency_s())

    def noise_v_rms(self, temperature_k: float | None = None) -> float:
        """The junction's own capacitance is half the half-circuit's 2 C_j (module notes of the base)."""
        from linkelf.core.noise.devices import driver_junction_noise_v2

        t = self.temperature_k if temperature_k is None else temperature_k
        return math.sqrt(driver_junction_noise_v2(0.5 * float(self.load.c_f[-1]), t))

    def figures(self) -> DriverFigures:
        f = self.side_circuit.figures()
        e = self.energy_j_per_bit()
        keep = [x for x in f.figures if not (x.name.startswith("energy_") or x.name in ("swing_v", "skew_s", "skew_exact_s",
                                                                                         "skew_closed_form_s", "skew_random_sigma_s",
                                                                                         "noise_v_rms", "largest_swing_v",
                                                                                         "largest_device_v"))]
        side = [Figure(f"side_{x.name}" if x.origin == "derived" else x.name, x.value, x.unit, x.origin) for x in keep
                if x.name != "edge_s"]
        out = [Figure("swing_v", float(self.response.swing_v), "V", "given"), Figure("edge_s", float(self.response.edge_s), "s", "given"),
               *side, Figure("width_m", self.side_circuit.width_m, "m", "derived"),
               Figure("width_closed_form_m", f["width_closed_form_m"].value, "m", "derived"),
               Figure("r_out_ohm", self.r_out_ohm, "ohm", "derived"),
               Figure("c_out_f", self.c_out_f, "F", "derived"),
               Figure("elmore_s", f["elmore_s"].value, "s", "derived"),
               Figure("edge_closed_form_s", f["edge_closed_form_s"].value, "s", "derived"),
               Figure("edge_20_80_s", f["edge_20_80_s"].value, "s", "derived"),
               Figure("rise_20_80_s", f["edge_20_80_s"].value, "s", "derived"),
               Figure("fall_20_80_s", f["edge_20_80_s"].value, "s", "derived"),
               Figure("rise_10_90_s", f["rise_10_90_s"].value, "s", "derived"),
               Figure("overshoot_pct", f["overshoot_pct"].value, "%", "derived"),
               Figure("settle_5pct_s", f["settle_5pct_s"].value, "s", "derived"),
               Figure("largest_swing_v", self.largest_swing_v(self.side_circuit.device, side=self.side,
                                                              **self.side_circuit._largest_options()), "V", "derived"),
               Figure("largest_device_v", f["largest_device_v"].value, "V", "derived"),
               Figure("skew_s", 0.0, "s", "derived"), Figure("skew_exact_s", 0.0, "s", "derived"),
               Figure("skew_closed_form_s", 0.0, "s", "derived"),
               Figure("skew_random_sigma_s", self.side_circuit.skew_random_sigma_s / math.sqrt(2.0), "s", "derived"),
               Figure("supply_sensitivity_s_per_v", self.supply_sensitivity_s_per_v, "s/V", "derived"),
               *(Figure(f"energy_{k}_j_per_bit", v, "J", "derived") for k, v in e.items()),
               Figure("noise_v_rms", self.noise_v_rms(), "V", "derived")]
        return DriverFigures(out, f.stated)


#: the topologies by name, as a profile names them
DRIVER_TOPOLOGIES = {"inverter": CmosInverterDriver, "stack": StackedCmosDriver, "thick inverter": ThickOxideInverterDriver,
                     "push-pull": PushPullRingDriver}
