"""The clocked circuits of a receiver's decisions and their power: the comparator, the clocks' level converter, their tree and their buffer.

An equalizer's summer and an interpolator's core are a small part of what a receiver's decisions cost: every comparator is recharged each
cycle of its clock, every phase of that clock is brought to the rails and driven to them, and each is sized by a noise, a time or a jitter.
Each circuit here is derived from those and gives its power; nothing here runs in an engine.

References, cited as [T], [S] and [V] below:

- [T] UC Berkeley technical report UCB/EECS-2016-178 (2016): a stage from its gain, its bandwidth and its load, its own drains included
  (Eqs. 4.2 to 4.6 and 4.8, pp. 63-64); a decision feedback equalizer's power measured part by part (Figure 3.33 and Table 3.1, p. 59).
- [S] B. Razavi, "The StrongARM Latch", IEEE Solid-State Circuits Magazine 7(2), 2015, through the circuit model library's entry
  ``latch.strongarm``, whose relations are used here as they stand.
- [V] A tapered chain of inverters: each stage ``fanout`` times the one before it.

**The comparator** (:class:`StrongArmSlicer`): the StrongARM latch of at most ``noise_rms_v`` of input noise, which takes an input of
``decide_v`` to a decision within ``decision_time_s`` on its load. Three of its choices are free, how long its input pair integrates, how
fast its inverters regenerate and how much larger C_P is than its noise needs (a larger one is quieter and hands on more); they are taken where its energy a cycle, its clock's gates' included, is least, the first no shorter than an
inverter's fan-out-of-four delay (its clock's edge is no faster), and only where the entry's clock-to-Q holds. C_P is never below what its own
devices put there. Its clock drives the tail, which
passes the pair's current at ``tail_drop_v``, and four switches that recharge its nodes within ``reset_taus`` time constants of ``reset_share``
of half a cycle.

**The level converter** (:class:`ClockConverter`): a clock of a small swing brought to the rails by two legs of self-biased inverters, stages of
low-frequency gain a with their pole at ``bandwidth_ratio`` r times the clock, so a clock's gain a' = a / sqrt(1 + 1 / r^2). Stage k's node C_k
holds 2 k T (1 + gamma a) / C_k of differential noise on a clock of the amplitude A_k = min(a'^k V_in, V_DD), and so adds

    sigma_k^2 = q_k / C_k,         q_k = 2 k T (1 + gamma a) / (A_k w)^2,         w = 2 pi f.

The nodes that give the jitter asked for the least capacitance, and so the least current, are C_k = sqrt(q_k) sum_j sqrt(q_j) / sigma^2; none is below
``node_min_f``, nor below the next stage's gate or the load. Each stage has g_m = a w_p C / (1 - rho_dd a w_p / w_T) ([T], Eq. 4.4, w_p = r w) and a
leg's current g_m V* / 4, its n and p devices sharing it. A jitter halved costs four times the power.

**The tree** (:class:`ClockTree`): a phase's gates and wire driven rail to rail by a chain of inverters from a first gate of ``c_in_f``, each at most
``fanout`` times the one before it, their number n the least that allows and f = (C / c_in)^(1/n) their common step. A cycle takes
V_DD^2 C (1 + c_d / (c_g f)) sum_j f^-j, and ``crowbar_share`` of it more for the current through both devices of a switching stage.

**The buffer** (:class:`ClockBuffer`): a current-mode pair that holds an amplitude V on each side's C at the clock's rate with its pole there,
w R C = 1: I = sqrt(2) V w C, its own drains in C. A slower pole takes less current, V w C at the least, and more headroom and jitter.

**Left out**: the tree's own jitter; the comparator's offset trimming; a duty-cycle or quadrature corrector; the wires' resistance and the devices'
layout parasitics.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.constants import BOLTZMANN_J_PER_K as BOLTZMANN
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.circuit_model_library.latch import STRONGARM

__all__ = ["ClockedDevice", "StrongArmSlicer", "ClockConverter", "ClockTree", "ClockBuffer"]

#: the figures of a device table's class :meth:`ClockedDevice.from_table` reads, by field
_FIGURES = {"omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "rho_gd": "rho_gd", "gamma": "gamma_n", "g_m_per_w": "g_m_per_w", "v_th_v": "v_th",
            "a_vt_v_m": "a_vt", "l_ch_m": "l_ch", "r_sw_w": "r_sw_w", "r_on_w": "r_on_w", "c_g_per_w": "c_g_per_w", "c_d_per_w": "c_d_per_w", "v_dd_v": "v_dd"}
#: the comparator's search: points an axis, rounds, the slowest regeneration over its own devices' limit and the largest C_P over what it needs
_POINTS, _ROUNDS, _SLOWEST, _QUIETEST = 28, 7, 40.0, 32.0


def _above(name: str, v, *, zero: bool = False) -> float:
    x = float(v)
    if not math.isfinite(x) or x < 0 or (x == 0 and not zero):
        raise ValueError(f"{name} is finite and {'not negative' if zero else 'above 0'}, not {v!r}")
    return x


@dataclass(frozen=True)
class ClockedDevice:
    """The device figures the clocked circuits read, SI units, with the names a :class:`~linkelf.devices.DeviceTable`'s class gives them.

    ``v_dd_v`` is the supply the circuits run at, which a design may set apart from the table's.

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
    >>> d.v_dd_v, round(d.omega_t_rad_per_s / 6.283185e9)
    (0.8, 250)
    """

    omega_t_rad_per_s: float
    rho_dd: float
    rho_gd: float
    gamma: float
    g_m_per_w: float
    v_th_v: float
    a_vt_v_m: float
    l_ch_m: float
    r_sw_w: float
    r_on_w: float
    c_g_per_w: float
    c_d_per_w: float
    v_dd_v: float
    v_star_v: float = 0.2
    temperature_k: float = 300.0

    def __post_init__(self):
        for k in self.__dataclass_fields__:
            object.__setattr__(self, k, _above(k, getattr(self, k)))

    @classmethod
    def from_table(cls, table, device_class: str = "core", **over) -> "ClockedDevice":
        """The class's figures, ``over`` in their place where given (``v_dd_v``, ``v_star_v``, ``temperature_k``, or any other)."""
        return cls(**{k: table.value(device_class, f) for k, f in _FIGURES.items() if k not in over}, **over)

    @property
    def fanout_4_delay_s(self) -> float:
        """An inverter's delay into four of its like, s: ln 2 r_sw (2 c_d + 8 c_g), n and p of one width. The fastest edge its clocks come with."""
        return math.log(2) * self.r_sw_w * (2 * self.c_d_per_w + 8 * self.c_g_per_w)

    def library(self) -> dict:
        """The same figures by the circuit model library's names."""
        return {"k_B": BOLTZMANN, "T": self.temperature_k, "omega_T": self.omega_t_rad_per_s, "rho_dd": self.rho_dd, "rho_gd": self.rho_gd,
                "gamma_n": self.gamma, "g_m_per_w": self.g_m_per_w, "v_th": self.v_th_v, "V_tp": self.v_th_v, "a_vt": self.a_vt_v_m,
                "l_ch": self.l_ch_m, "v_dd": self.v_dd_v, "v_star": self.v_star_v}


@dataclass(frozen=True)
class StrongArmSlicer:
    """A StrongARM comparator from its noise, its decision time and its load (module notes).

    Built by :meth:`from_response`.

    Attributes
    ----------
    values : dict
        Every quantity of the library's entry ``latch.strongarm``, SI units, by its key there.
    f_clk_hz : float
    decision_time_s : float
        From the clock's edge to the decision at ``decide_v``.
    c_in_f, c_clk_f : float
        Each input's capacitance, and what its clock drives, F.
    offset_rms_v : float
        Its input pair's offset before trimming.
    """

    device: ClockedDevice
    f_clk_hz: float
    decide_v: float
    values: dict = field(repr=False)
    c_clk_f: float

    @classmethod
    def from_response(cls, noise_rms_v: float, decision_time_s: float, load_c_f: float, f_clk_hz: float, device: ClockedDevice, *, decide_v: float = 20e-3,
                      decision_v: float | None = None, c_in_max_f: float = math.inf, tail_drop_v: float = 0.1, reset_share: float = 0.8, reset_taus: float = 5.0) -> "StrongArmSlicer":
        """The comparator of the least energy that meets the noise, the time and, where given, the input capacitance.

        ``decision_v`` is the differential output that ends the decision (default the supply): a tap's pair is switched by less.

        Raises
        ------
        UnrealizableResponse
            No comparator of these devices decides in the time on the load within the input capacitance: the fastest one's time is given.
        ValueError
            A value out of its range.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
        >>> s = StrongArmSlicer.from_response(1e-3, 15e-12, 3e-15, 13.28125e9, d)
        >>> round(s.decision_time_s * 1e12, 1), round(s.c_in_f * 1e15, 1), round(s.power_w * 1e3, 2)
        (15.0, 5.9, 0.33)
        """
        want, cl = _above("decision_time_s", decision_time_s), _above("load_c_f", load_c_f)
        f, most, sigma = _above("f_clk_hz", f_clk_hz), float(c_in_max_f), _above("noise_rms_v", noise_rms_v)
        if device.v_dd_v <= 2 * device.v_th_v:
            raise UnrealizableResponse(f"a StrongARM's inverters need a supply above both thresholds, {2 * device.v_th_v:.4g} V, not {device.v_dd_v:.4g} V")
        edge = device.fanout_4_delay_s
        base = {**device.library(), "C_L": cl, "V_in": _above("decide_v", decide_v), "V_d": device.v_dd_v if decision_v is None else _above("decision_v", decision_v), "f_clk": f}
        window = _above("reset_share", reset_share) * 0.5 / f / _above("reset_taus", reset_taus)
        reset_w = 2 * device.r_sw_w / window                                     # a reset switch's width per farad, p-channel
        w_t, own = device.omega_t_rad_per_s, (1 + device.rho_dd + 2 * device.rho_gd) / device.omega_t_rad_per_s
        kt = BOLTZMANN * device.temperature_k / sigma ** 2                       # the entry's own form of the noise's C_P
        c_noise = kt * (2 * device.gamma * device.v_star_v / device.v_th_v + device.v_star_v ** 2 / (2 * device.v_th_v ** 2))
        lo, hi = np.log([edge, 1.01 * own, 1.0]), np.log([max(want, 1.001 * edge), _SLOWEST * own, _QUIETEST])
        best = fastest = None
        for _ in range(_ROUNDS):
            ta, tr, more = (np.exp(g).ravel() for g in np.meshgrid(*(np.linspace(a, b, _POINTS) for a, b in zip(lo, hi)), indexing="ij"))
            kx = device.c_d_per_w * reset_w * tr / (tr - own)                           # the switches' drains on X and Y, in proportion to what they recharge
            cl_x = np.where(kx < 1, cl / np.where(kx < 1, 1 - kx, 1.0), np.nan)
            g_mr = cl_x / (tr - own)
            grows = device.rho_dd * 2 * device.v_th_v / (ta * device.v_star_v * w_t) + device.c_d_per_w * reset_w       # its own share of C_P: the pair's drains, the switches'
            c_p = np.where(grows < 1, more * np.maximum(c_noise, (1 + device.rho_dd) * 0.5 * g_mr / w_t / np.where(grows < 1, 1 - grows, 1.0)), np.nan)
            v = {**base, "C_L": cl_x, "t_amp": ta, "tau_reg": tr, "sigma_n": sigma * np.sqrt(c_noise / c_p)}                          # a larger C_P than the noise asks: less noise
            v["more"] = more
            v = STRONGARM.evaluate(v)
            v["T_dq"] = v["t_amp"] + v["t_x"] + np.maximum(v["T_4"], 0.0)               # decided before the last phase: the entry's form reads long there, not short
            clk = device.c_g_per_w * (v["I_T"] * device.r_on_w / _above("tail_drop_v", tail_drop_v) + 2 * reset_w * (v["C_P"] + v["C_X"]))
            with np.errstate(invalid="ignore"):
                fit = (v["C_in"] <= most) & np.isfinite(v["T_dq"])                                                   # where the entry's clock-to-Q holds
                fit &= v["I_T"] * v["C_X"] / (g_mr * (v["C_X"] + v["C_P"])) < device.v_dd_v - 2 * device.v_th_v
            cost = v["P"] / f + clk * device.v_dd_v ** 2
            at = lambda i: ({k: float(x[i]) if np.ndim(x) else float(x) for k, x in v.items()}, float(clk[i]), float(cost[i]))            # noqa: E731
            if np.any(fit):
                q = at(int(np.argmin(np.where(fit, v["T_dq"], np.inf))))
                fastest = q if fastest is None or q[0]["T_dq"] < fastest[0]["T_dq"] else fastest
            ok = fit & (v["T_dq"] <= want)
            if np.any(ok):
                q = at(int(np.argmin(np.where(ok, cost, np.inf))))
                best = q if best is None or q[2] < best[2] else best
            seen = best if best is not None else fastest
            if seen is None:
                break
            c, half = np.log([seen[0]["t_amp"], seen[0]["tau_reg"], seen[0]["more"]]), (hi - lo) / 5
            lo, hi = np.maximum(c - half, np.log([edge, 1.0001 * own, 1.0])), c + half
        if best is None:
            said = "" if fastest is None else f"; the fastest takes {fastest[0]['T_dq'] * 1e12:.3g} ps"
            within = "" if math.isinf(most) else f" with {most * 1e15:.3g} fF at each input at most"
            raise UnrealizableResponse(f"no StrongARM comparator of {sigma * 1e3:.3g} mV of noise takes {base['V_in'] * 1e3:.3g} mV to a decision in "
                                       f"{want * 1e12:.3g} ps on {cl * 1e15:.3g} fF{within}{said}: more time, more noise, a larger input or faster devices")
        return cls(device, f, base["V_in"], best[0], best[1])

    @property
    def decision_time_s(self) -> float:
        return self.values["T_dq"]

    @property
    def c_in_f(self) -> float:
        return self.values["C_in"]

    @property
    def noise_rms_v(self) -> float:
        return float(STRONGARM.relation("input_noise").evaluate(self.values))

    @property
    def offset_rms_v(self) -> float:
        return self.values["sigma_os"]

    @property
    def power_w(self) -> float:
        """Its nodes' recharging, W; its clock's gates are the tree's load (:class:`ClockTree`)."""
        return self.values["P"]


@dataclass(frozen=True)
class ClockConverter:
    """A small-swing clock brought to the rails (module notes): two legs of self-biased inverters, sized by the jitter they may add.

    Parameters
    ----------
    f_clk_hz : float
    jitter_rms_s : float
        What it adds, all its stages together, s RMS.
    amplitude_v : float
        The clock's differential amplitude at its input, V.
    load_c_f : float
        Each leg's load, the tree's first gate, F.
    device : ClockedDevice
    stage_gain : float, default 3
    bandwidth_ratio : float, default 2
        Each stage's bandwidth over the clock's frequency.
    node_min_f : float, default 1 fF
        The least a node holds, a device and its wire, F.

    Raises
    ------
    UnrealizableResponse
        A stage whose own drains take its bandwidth.

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
    >>> a, b = (ClockConverter(13.28125e9, j, 0.1, 2e-15, d) for j in (50e-15, 100e-15))
    >>> round(a.stage_c_f[0] * 1e15, 1), round(a.stage_c_f[0] / b.stage_c_f[0], 6), round(a.power_w * 1e3, 2)
    (45.2, 4.0, 3.68)
    """

    f_clk_hz: float
    jitter_rms_s: float
    amplitude_v: float
    load_c_f: float
    device: ClockedDevice
    stage_gain: float = 3.0
    bandwidth_ratio: float = 2.0
    node_min_f: float = 1e-15

    def __post_init__(self):
        for k in ("f_clk_hz", "jitter_rms_s", "amplitude_v", "load_c_f", "bandwidth_ratio", "node_min_f"):
            object.__setattr__(self, k, _above(k, getattr(self, k)))
        if not (math.isfinite(float(self.stage_gain)) and self.clock_gain > 1):
            raise ValueError(f"stage_gain is above {math.sqrt(1 + self.bandwidth_ratio ** -2):.4g}, what its own pole takes at the clock, not {self.stage_gain!r}")
        d = self.device
        own = d.rho_dd * self.stage_gain * self.bandwidth_ratio * 2 * math.pi * self.f_clk_hz / d.omega_t_rad_per_s
        if own >= 1:
            raise UnrealizableResponse(f"a stage of gain {self.stage_gain:g} at {self.bandwidth_ratio:g} times {self.f_clk_hz / 1e9:.4g} GHz is past its devices' own drains: "
                                       "a lower gain, a lower bandwidth, or faster devices")

    @property
    def clock_gain(self) -> float:
        """A stage's gain at the clock, its pole's loss in."""
        return self.stage_gain / math.sqrt(1 + self.bandwidth_ratio ** -2)

    @property
    def stages(self) -> int:
        """The stages that bring the input's amplitude to the supply."""
        return max(1, math.ceil(math.log(max(self.device.v_dd_v / self.amplitude_v, 1.0)) / math.log(self.clock_gain) - 1e-12))

    def _q(self) -> list:
        """Each stage's jitter squared times its node, s^2 F (module notes)."""
        d, w = self.device, 2 * math.pi * self.f_clk_hz
        amp = [min(self.amplitude_v * self.clock_gain ** (k + 1), d.v_dd_v) for k in range(self.stages)]
        return [2 * BOLTZMANN * d.temperature_k * (1 + d.gamma * self.stage_gain) / (a * w) ** 2 for a in amp]

    @property
    def stage_c_f(self) -> tuple:
        """Each stage's node a leg, its own drains apart, F (module notes)."""
        root = [math.sqrt(q) for q in self._q()]
        c, after = [], self.load_c_f
        for r in reversed(root):                                                  # back from the load: a node holds the next stage's gate at least
            c.insert(0, max(r * sum(root) / self.jitter_rms_s ** 2, after, self.node_min_f))
            after = self._g_m_s(c[0]) / self.device.omega_t_rad_per_s
        return tuple(c)

    @property
    def stage_jitter_s(self) -> tuple:
        """What each stage adds, s RMS: together ``jitter_rms_s`` or less."""
        return tuple(math.sqrt(q / c) for q, c in zip(self._q(), self.stage_c_f))

    def _g_m_s(self, c_f: float) -> float:
        """A leg's transconductance, n and p together, for a node of ``c_f`` ([T], Eq. 4.4)."""
        aw = self.stage_gain * self.bandwidth_ratio * 2 * math.pi * self.f_clk_hz
        return aw * c_f / (1 - self.device.rho_dd * aw / self.device.omega_t_rad_per_s)

    @property
    def power_w(self) -> float:
        """Both legs' static current at the supply, W."""
        return 2 * sum(self._g_m_s(c) * self.device.v_star_v / 4 for c in self.stage_c_f) * self.device.v_dd_v

    @property
    def c_in_f(self) -> float:
        """Each input leg's gate, F."""
        return self._g_m_s(self.stage_c_f[0]) / self.device.omega_t_rad_per_s


@dataclass(frozen=True)
class ClockTree:
    """One phase's tapered chain of inverters and the load it drives rail to rail (module notes).

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
    >>> t = ClockTree(13.28125e9, 32e-15, d)
    >>> t.stages, round(t.step, 6), round(t.power_w * 1e3, 3)
    (2, 4.0, 0.416)
    """

    f_clk_hz: float
    load_c_f: float
    device: ClockedDevice
    fanout: float = 5.0
    c_in_f: float = 2e-15
    crowbar_share: float = 0.1

    def __post_init__(self):
        for k in ("f_clk_hz", "load_c_f", "c_in_f"):
            object.__setattr__(self, k, _above(k, getattr(self, k)))
        object.__setattr__(self, "crowbar_share", _above("crowbar_share", self.crowbar_share, zero=True))
        if not float(self.fanout) > 1:
            raise ValueError(f"fanout is above 1, not {self.fanout!r}")

    @property
    def stages(self) -> int:
        return max(1, math.ceil(math.log(max(self.load_c_f / self.c_in_f, 1.0)) / math.log(self.fanout) - 1e-9))

    @property
    def step(self) -> float:
        """Each stage's size over the one before it: ``fanout`` at most, and 1 at least."""
        return max(self.load_c_f / self.c_in_f, 1.0) ** (1.0 / self.stages)

    @property
    def switched_c_f(self) -> float:
        """What it charges a cycle: the load, each stage's gate after the first's and every stage's drains, F."""
        f = self.step
        return self.load_c_f * (1 + self.device.c_d_per_w / (self.device.c_g_per_w * f)) * sum(f ** -j for j in range(self.stages))

    @property
    def power_w(self) -> float:
        return self.f_clk_hz * self.switched_c_f * self.device.v_dd_v ** 2 * (1 + self.crowbar_share)


@dataclass(frozen=True)
class ClockBuffer:
    """A current-mode buffer that holds a clock's differential amplitude ``amplitude_v`` on ``load_c_f`` a side (module notes).

    Raises
    ------
    UnrealizableResponse
        Its pair's own drains load it past what any current gives.

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
    >>> round(ClockBuffer(13.28125e9, 0.2, 30e-15, d).current_a * 1e3, 3)
    0.736
    """

    f_clk_hz: float
    amplitude_v: float
    load_c_f: float
    device: ClockedDevice

    def __post_init__(self):
        for k in ("f_clk_hz", "amplitude_v", "load_c_f"):
            object.__setattr__(self, k, _above(k, getattr(self, k)))
        if self._own() >= 1:
            raise UnrealizableResponse(f"a buffer of {self.amplitude_v:.4g} V at {self.f_clk_hz / 1e9:.4g} GHz is loaded by its own drains past any current: a smaller swing, "
                                       "a larger V*, or faster devices")

    def _own(self) -> float:
        """The share of its load that is its own drains, per unit current: rho_dd I / (V* w_T) a side."""
        return math.sqrt(2) * self.amplitude_v * 2 * math.pi * self.f_clk_hz * self.device.rho_dd / (self.device.v_star_v * self.device.omega_t_rad_per_s)

    @property
    def current_a(self) -> float:
        """Its tail, A."""
        return math.sqrt(2) * self.amplitude_v * 2 * math.pi * self.f_clk_hz * self.load_c_f / (1 - self._own())

    @property
    def power_w(self) -> float:
        return self.current_a * self.device.v_dd_v
