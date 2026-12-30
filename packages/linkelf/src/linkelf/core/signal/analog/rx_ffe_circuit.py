"""An analog receive FFE from its circuit: a tapped delay line, of coils or of buffers, and the summer that weights its taps.

Its noise is :mod:`linkelf.core.noise.devices`'s (:func:`~linkelf.core.noise.devices.loaded_pairs_noise_v2_per_hz`). What the taps do to the
waveform is the system level's, :mod:`linkelf.core.signal.ams.analog_ffe`; this module adds what the delays, the weights and the summer's
settling cost.

References, cited as [T], [L] and [Z] below (paraphrased, never copied; PDF pages):

- [T] C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189 (2014),
  chapter 4: a receive FFE needs analog delays, of coils with buffers or of active cells in continuous time, or of samplers (pp. 69-70); its
  weights as slices of a transconductor or as one pair of a variable tail (pp. 83-85); a node's self-loading limit (Eqs. 2.2 and 2.11, pp.
  31-32).
- [L] "Energy-Efficient Equalization Circuits for High-Speed Wireline Links", UC Berkeley technical report UCB/EECS-2016-178 (2016): a stage
  from its response and its load, its own drains included (Eqs. 4.2 to 4.4, p. 81).
- [Z] The constant-k ladder is the classical image-parameter filter (O. J. Zobel, "Theory and Design of Uniform and Composite Electric
  Wave-Filters", Bell System Technical Journal 2(1), 1923).

**The summer** (both topologies). A differential pair per tap on one pair of loads R_D, the pair's outputs crossed for a negative weight. Tap
i's pair is sized for its largest weight B_i, g_i = B_i / R_D, and at a weight c gives g = abs(c) / R_D. Each side holds C_L and one drain of
every pair, so with tau_s the summer's time constant

    tau_s = R_D C_L + (rho_dd / w_T) sum_i B_i,        R_D = (tau_s - t_self) / C_L,

t_self the second term, the self-loading wall. The weight is set by ``weighting``:

- ``"sliced"``: equal slices of pair and tail switched in, V* unchanged: the tail goes as c, I = abs(c) V* / R_D;
- ``"tail"``: one pair of fixed width, its tail turned down ([T]'s choice): by the square law g goes as the root of the tail, so I = (c / B)^2 B
  V* / R_D and the pair's V* is V* abs(c) / B: less current, and a small weight that compresses at a small signal. It holds while the pair is in
  strong inversion: a device's V* does not fall below some 70 mV, so at a weight under about a third of its range (V* 0.2 V) a real pair takes
  more current than this and compresses later ([T] p. 83 has its cells there at low gain).

Every pair sees the whole signal, so each compresses it by its own law before the sum.

**A line of coils** (:class:`LcLineFfe`). Each cell is n constant-k sections, a series coil L and a shunt C, the line ended in Z0:

    L = Z0 D / n,    C = D / (Z0 n),

which, with coils that lose nothing, delay toward DC by L / Z0 each, D a cell, and stop at 1 / (pi sqrt(L C)) = n / (pi D): the sections a cell needs follow from the bandwidth
asked. The pairs' gates are part of the shunt capacitance where the taps are, half a section's at either end; one larger than that cannot be
absorbed, which bounds Z0 from above and is refused. The line takes no current. It asks the stage before it to drive Z0, from Z0: the input here
is the wave that stage sends into its match, half its open-circuit voltage, and tap 0 reads what the line's end makes of it. (Held by a stiff
voltage instead, the line would ring at its stop frequency, where neither end absorbs.) A coil of a quality
factor Q at f_Q loses R = 2 pi f_Q L / Q in series: the cells' loss, and near DC, where R is not small against the coil's reactance, a delay of
its own on a long line (in the signal's band the cells keep D). A cell's bandwidth is read against its value toward DC, which that loss lowers. Coils
of no loss ring at the stop frequency, the longer the more of them: five taps or more want their ``coil_q``.

**A line of buffers** (:class:`BufferLineFfe`). Each cell is m equal resistively loaded pairs of gain a = g^(1/m), one pole each, tau_b = D / m,
so the cell's delay is its poles' own and its bandwidth sqrt(2^(1/m) - 1) m / (2 pi D), which grows only as the root of m. A cell's last stage
drives its tap's gate and the next cell's first, X; the others are padded to the same. With every stage's own drain,

    g_m = X / (tau_b / a - rho_dd / w_T),              refused at tau_b <= a (rho_dd + 1 + rho_gd a) / w_T

(m above 1), where a stage cannot drive its like at that delay whatever its current. So the bandwidth a cell can have at a delay is bounded by
the devices: for one UI on the example table its -3 dB point comes down to half the baud rate near 60 GBd, at the most stages and their power and
noise, which is why such delays are made of coils or of samplers.

**Headroom.** Every tail on one side takes a node down from the supply: sum_i B_i V* at the summer, a V* at a buffer. The least must leave a tail
its V* and the pair's steered device over it sqrt(2) V*, or the circuit is refused.

**Noise.** Each pair and load at balance, 8 k T (R + gamma g R^2) at a node ahead of its pole, a tail's being common to both sides; a coil's
resistance and the line's end 4 k T R in each leg. A line's noise reaches every tap after it, delayed, so its parts are carried to the summer's
output through the weights together, not added in power. The stage before the line stands as a match Z0 with no noise here: its own is its own.

**Left out.** The devices' weak inversion (a pair turned down by its tail, above); their output resistance; the noise away from balance; the change of a pair's gates as it steers; the coils' own capacitance
and their coupling; the mismatch of cells and weights (``cell_delay_error_ui``, the tap DAC's step are the system level's); the tuning that holds
the delay; a line of samplers ([T]'s own design), whose taps are each read at their own clock edge: that is a sampled filter, not this
continuous-time line.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise.devices import loaded_pairs_noise_v2_per_hz
from linkelf.core.constants import BOLTZMANN_J_PER_K as BOLTZMANN
from linkelf.core.operators.filters import allpole_zpk, sos_chunk
from linkelf.core.operators.sampled_filters import discretize_zpk
from linkelf.core.operators.transfer_curves import PAIR_LAWS, DifferentialPairLaw
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.rx_ffe_contract import RxFfeCircuit, RxFfeLoading, RxFfeResponse

__all__ = ["LcLineFfe", "BufferLineFfe", "WEIGHTINGS"]

#: how a tap's pair is weighted (module notes)
WEIGHTINGS = ("sliced", "tail")
#: the most sections or stages of a cell a search tries
_MOST = 64
#: a line's FIR is cut past the last sample above this share of its peak
_FIR_FLOOR = 1e-9
#: the most samples a line's FIR may take
_LONGEST = 1 << 16


def _above(name: str, v, *, zero: bool = False, inf: bool = False) -> float:
    x = float(v)
    if math.isnan(x) or x < 0 or (x == 0 and not zero) or (math.isinf(x) and not inf):
        raise ValueError(f"{name} is {'0 or more' if zero else 'above 0'}, not {v!r}")
    return x


def _count(name: str, v) -> int:
    if isinstance(v, bool) or int(v) != v or not 1 <= int(v) <= _MOST:
        raise ValueError(f"{name} is a whole number from 1 to {_MOST}, not {v!r}")
    return int(v)


@dataclass(frozen=True)
class _TapLaw:
    """A tap's pair's law in volts at the summer's settled output, sign included (picklable)."""

    pair: DifferentialPairLaw
    volts_per_amp: float

    def __call__(self, x) -> np.ndarray:
        return self.volts_per_amp * self.pair(x)


@dataclass(frozen=True)
class _WeightedSum(RxFfeCircuit):
    """What the two topologies share: the taps' pairs on one resistive load (module notes)."""

    cell_delay_s: tuple
    tap_full_scale: tuple
    r_d_ohm: float
    c_l_f: float
    v_dd_v: float
    v_star_v: float = field(default=0.2, kw_only=True)
    tail_v_star_v: float = field(default=0.2, kw_only=True)
    weighting: str = field(default="sliced", kw_only=True)
    law: str = field(default="square", kw_only=True)
    omega_t_rad_per_s: float = field(default=math.inf, kw_only=True)
    rho_dd: float = field(default=1.0, kw_only=True)
    rho_gd: float = field(default=0.0, kw_only=True)
    gamma: float = field(default=2.0 / 3.0, kw_only=True)
    temperature_k: float = field(default=300.0, kw_only=True)
    #: the names of the values :meth:`from_response` derived; set by it alone
    derived: tuple = field(default=(), init=False, compare=False, repr=False, metadata={"spec": True})

    #: the device class of a device table (:class:`~linkelf.devices.DeviceTable`) its devices are read from
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword each gives
    TABLE_FIGURES = {"v_dd_v": "v_dd", "omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "rho_gd": "rho_gd", "gamma": "gamma_n"}
    #: the device keywords the two topologies share
    _SHARED = ("v_dd_v", "v_star_v", "tail_v_star_v", "weighting", "law", "omega_t_rad_per_s", "rho_dd", "rho_gd", "gamma", "temperature_k")

    def _put(self, k, v):
        object.__setattr__(self, k, v)

    def _check_shared(self):
        self._put("cell_delay_s", tuple(_above("a cell's delay", v) for v in np.atleast_1d(np.asarray(self.cell_delay_s, dtype=float))))
        self._put("tap_full_scale", tuple(_above("a tap's full scale", v, zero=True) for v in np.atleast_1d(np.asarray(self.tap_full_scale, dtype=float))))
        if len(self.tap_full_scale) != len(self.cell_delay_s) + 1:
            raise ValueError(f"a delay line of {len(self.cell_delay_s)} cells has {len(self.cell_delay_s) + 1} taps, not {len(self.tap_full_scale)}")
        if len(self.tap_full_scale) < 2:
            raise ValueError("a delay line has two taps or more: one tap alone has no line to build")
        if not any(self.tap_full_scale):
            raise ValueError("every tap's full scale is 0: there is nothing to build")
        for k in ("r_d_ohm", "c_l_f", "v_dd_v", "v_star_v", "tail_v_star_v", "rho_dd", "gamma"):
            self._put(k, _above(k, getattr(self, k)))
        self._put("omega_t_rad_per_s", _above("omega_t_rad_per_s", self.omega_t_rad_per_s, inf=True))
        for k in ("rho_gd", "temperature_k"):
            self._put(k, _above(k, getattr(self, k), zero=True))
        for k, takes in (("weighting", WEIGHTINGS), ("law", PAIR_LAWS)):
            if getattr(self, k) not in takes:
                raise ValueError(f"{k} is one of {takes}, not {getattr(self, k)!r}")
        self._check_headroom("summer", sum(self.tap_full_scale), "smaller weights")

    def _check_headroom(self, what: str, gain: float, or_else: str):
        low, need = self.v_dd_v - gain * self.v_star_v, self.tail_v_star_v + math.sqrt(2) * self.v_star_v
        if low < need:
            raise UnrealizableResponse(
                f"the {what} has no headroom: its tails on one side take it {gain * self.v_star_v:.4g} V below the {self.v_dd_v:.4g} V supply, to "
                f"{low:.4g} V, and a tail with the pair over it needs {need:.4g} V: {or_else}, a smaller V*, or a higher supply")

    def _from(self, *derived):
        self._put("derived", derived)
        return self

    @classmethod
    def device_from_table(cls, table, device_class: str | None = None, *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table: the figures :attr:`TABLE_FIGURES` names. The biases are
        the design's choice, not the table's.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.
        """
        name = cls.DEVICE_CLASS if device_class is None else device_class
        return {k: table.value(name, f) for k, f in cls.TABLE_FIGURES.items()} | {"temperature_k": float(temperature_k)}

    @classmethod
    def _summer(cls, response: RxFfeResponse, loading, device: dict) -> float:
        """R_D (module notes), or the self-loading refusal."""
        if response.summer_tau_s is None:
            raise ValueError("the summer's time constant sets its load: give it (summer_bandwidth_hz)")
        tau, c_l = _above("summer_tau_s", response.summer_tau_s), _above("c_l_f", getattr(loading, "c_l_f", loading))
        w_t = _above("omega_t_rad_per_s", device.get("omega_t_rad_per_s", math.inf), inf=True)
        t_self = _above("rho_dd", device.get("rho_dd", 1.0)) / w_t * sum(float(b) for b in response.tap_full_scale)
        if t_self >= tau:
            raise UnrealizableResponse(
                f"the summer's own pairs settle in {t_self * 1e12:.4g} ps on their drains, at or past the {tau * 1e12:.4g} ps asked: no current gives "
                "it (self-loading): smaller weights, a slower summer, or faster devices")
        return (tau - t_self) / c_l

    @property
    def loading(self) -> RxFfeLoading:
        return RxFfeLoading(self.c_l_f)

    # ------------------------------------------------------------------ the summer

    @property
    def tap_g_m_s(self) -> tuple:
        """Each tap's pair's transconductance a device at its largest weight, S."""
        return tuple(b / self.r_d_ohm for b in self.tap_full_scale)

    @property
    def tap_gate_f(self) -> tuple:
        """Each side of each tap's pair's gate, F: C_gg (1 + rho_gd B), its gate-drain part seen through its gain."""
        return tuple(g / self.omega_t_rad_per_s * (1.0 + self.rho_gd * b) for g, b in zip(self.tap_g_m_s, self.tap_full_scale))

    @property
    def summer_c_f(self) -> float:
        """Each side of the summer, F: the load and one drain of every tap's pair."""
        return self.c_l_f + self.rho_dd * sum(self.tap_g_m_s) / self.omega_t_rad_per_s

    @property
    def summer_tau_s(self) -> float:
        """The summer's time constant, s."""
        return self.r_d_ohm * self.summer_c_f

    def _weights(self, taps) -> np.ndarray:
        c = np.asarray(taps, dtype=float).ravel()
        full = np.asarray(self.tap_full_scale)
        if c.size != full.size:
            raise ValueError(f"the circuit has {full.size} taps, not {c.size}")
        if np.any(np.abs(c) > full * (1 + 1e-9)):
            i = int(np.argmax(np.abs(c) - full))
            raise ValueError(f"tap {i} asks a weight of {c[i]:.4g} of a pair sized for {full[i]:.4g}")
        return c

    def tap_currents_a(self, taps) -> np.ndarray:
        """Each tap's tail at the weights ``taps``, A (module notes).

        Raises
        ------
        ValueError
            Weights not one per tap, or one past its full scale.
        """
        c, full = np.abs(self._weights(taps)), np.asarray(self.tap_full_scale)
        share = np.divide(c, full, out=np.zeros(c.size), where=full > 0)
        if self.weighting == "tail" and self.law == "square":
            share = share ** 2
        return share * full * self.v_star_v / self.r_d_ohm

    def tap_laws(self, taps) -> list:
        """Each tap's law, or None for a weight of 0; see :meth:`RxFfeCircuit.tap_laws`."""
        c, i = self._weights(taps), self.tap_currents_a(taps)
        return [None if not c[k] else _TapLaw(DifferentialPairLaw(abs(c[k]) / self.r_d_ohm, float(i[k]), self.law), math.copysign(self.r_d_ohm, c[k]))
                for k in range(c.size)]

    # ------------------------------------------------------------------ noise and power

    @property
    def has_noise(self) -> bool:
        return self.temperature_k > 0

    def _line_noise(self, f_hz, taps) -> np.ndarray:
        raise NotImplementedError

    def noise_v2_per_hz(self, f_hz, taps) -> dict:
        f, c = np.atleast_1d(np.asarray(f_hz, dtype=float)), self._weights(taps)
        own = loaded_pairs_noise_v2_per_hz(self.r_d_ohm, float(np.sum(np.abs(c))) / self.r_d_ohm, gamma=self.gamma, temperature_k=self.temperature_k)
        return {"line": self._line_noise(f, c), "summer": np.full(f.size, own)}

    def _line_power(self) -> float:
        return 0.0

    def power_w(self, taps) -> dict:
        return {"summer": self.v_dd_v * float(np.sum(self.tap_currents_a(taps))), "line": self._line_power()}

    # ------------------------------------------------------------------ the line

    def cell_bandwidths_hz(self) -> np.ndarray:
        """Each cell's -3 dB bandwidth, Hz: from its tap's signal to the next's, over its value toward DC."""
        raise NotImplementedError

    def cell_gains(self) -> tuple:
        """Each cell's gain toward DC."""
        h = np.abs(self.line_response([0.0])[:, 0])
        return tuple(float(x) for x in h[1:] / h[:-1])

    @property
    def response(self) -> RxFfeResponse:
        return RxFfeResponse(self.cell_delay_s, self.tap_full_scale, self.summer_tau_s, self.cell_gains(), float(np.min(self.cell_bandwidths_hz())))

    def _device(self) -> dict:
        return {k: getattr(self, k) for k in self._SHARED}

    def _values(self) -> tuple:
        return ()

    def values(self) -> tuple:
        out = [("r_d_ohm", self.r_d_ohm, "ohm"), ("c_l_f", self.c_l_f, "F"), ("summer_c_f", self.summer_c_f, "F")]
        out += [(f"tap{i}_g_m_s", g, "S") for i, g in enumerate(self.tap_g_m_s)] + [(f"tap{i}_gate_f", c, "F") for i, c in enumerate(self.tap_gate_f)]
        return (*out, *self._values())

    def given(self) -> tuple:
        if not self.derived:
            return tuple(n for n, _, _ in self.values())
        return tuple(n for n, _, _ in self.values() if n in ("c_l_f", "z0_ohm", "coil_q", "coil_q_f_hz") or n in ("sections", "stages") and n not in self.derived)


def _enough(what: str, make, asked: float | None, given: int | None):
    """The circuit with ``given`` parts a cell, or with the least whose cells reach ``asked``."""
    if given is not None:
        c = make(_count(what, given))
        if asked is not None and np.min(c.cell_bandwidths_hz()) < asked * (1 - 1e-9):
            raise UnrealizableResponse(f"{given} {what} a cell reach {np.min(c.cell_bandwidths_hz()) / 1e9:.4g} GHz, below the {asked / 1e9:.4g} GHz asked: "
                                       "more of them, or leave the number out")
        return c
    if asked is None:
        raise ValueError(f"the {what} of a cell follow from the bandwidth asked of it: give cell_bandwidth_hz, or {what}")
    c, first, why = None, None, None
    for n in range(1, _MOST + 1):
        try:
            c = make(n)
        except UnrealizableResponse as e:                                          # fewer may lack headroom that more have, so the search goes on
            first = first or e
            why = why or (None if c is None else (n, e))
            continue
        if np.min(c.cell_bandwidths_hz()) >= asked * (1 - 1e-9):
            return c
    if c is None:
        raise first
    if why is not None:
        raise UnrealizableResponse(f"a cell of {asked / 1e9:.4g} GHz needs more than {why[0] - 1} {what}, which reach "
                                   f"{np.min(c.cell_bandwidths_hz()) / 1e9:.4g} GHz, and {why[0]} have no circuit: {why[1]}") from None
    raise UnrealizableResponse(f"{_MOST} {what} a cell reach {np.min(c.cell_bandwidths_hz()) / 1e9:.4g} GHz, below the {asked / 1e9:.4g} GHz asked")


# ---------------------------------------------------------------------------------------------------------- the line of coils

@dataclass(frozen=True)
class LcLineFfe(_WeightedSum):
    """A receive FFE on a line of coils (module notes): constant-k sections a cell, ended in their impedance, the taps' gates absorbed.

    Parameters
    ----------
    cell_delay_s : tuple of float
        Each cell's delay toward DC, s.
    tap_full_scale : tuple of float
        Each tap's largest weight, one more than the cells.
    r_d_ohm : float
        R_D, each side's load of the summer, ohm.
    c_l_f : float
        C_L, each side's load that is not the summer's own, F.
    v_dd_v : float
        The supply, V.
    z0_ohm : float, default 50
        The line's impedance a side, and its end's (keyword, as all that follow).
    sections : int, default 4
        The constant-k sections of a cell.
    coil_q : float, default infinite
        The coils' quality factor at ``coil_q_f_hz``: a series resistance. Without a loss the line rings, and one of five taps or more is refused on
        a run's grid.
    coil_q_f_hz : float, optional
        The frequency ``coil_q`` is stated at, Hz.
    v_star_v : float, default 0.2
        The pairs' V* = I / g_m at balance, at their largest weight, V.
    tail_v_star_v : float, default 0.2
        The V* a tail source needs to stay in saturation, V.
    weighting : {"sliced", "tail"}, default "sliced"
        How a tap's weight is set: slices of pair and tail, or one pair's tail turned down.
    law : {"square", "tanh"}, default "square"
        The pairs' large-signal law.
    omega_t_rad_per_s : float, default infinite
        The devices' transit frequency, rad/s.
    rho_dd, rho_gd : float, default 1 and 0
        C_dd / C_gg and C_gd / C_gg of the devices.
    gamma : float, default 2/3
        The devices' channel-noise coefficient.
    temperature_k : float, default 300
        The temperature its noise is at, K; 0: none.

    Raises
    ------
    ValueError
        A value out of its range, a Q without its frequency.
    UnrealizableResponse
        A tap's gate larger than the line's capacitance there, or no headroom.

    Examples
    --------
    Three taps a UI apart at 53.125 GBd, cells of 40 GHz, on example devices:

    >>> from linkelf.devices import load_device_table
    >>> dev = LcLineFfe.device_from_table(load_device_table("example_finfet"))
    >>> ui = 1 / 53.125e9
    >>> c = LcLineFfe.from_response(RxFfeResponse((ui, ui), (0.2, 1.0, 0.3), 3e-12, cell_bandwidth_hz=40e9), RxFfeLoading(10e-15), **dev)
    >>> c.sections, round(c.coil_h[0] * 1e12, 1), round(c.r_d_ohm, 1), round(sum(c.power_w((-0.1, 1.0, -0.2)).values()) * 1e3, 2)
    (4, 235.3, 252.3, 0.82)
    """

    z0_ohm: float = field(default=50.0, kw_only=True)
    sections: int = field(default=4, kw_only=True)
    coil_q: float = field(default=math.inf, kw_only=True)
    coil_q_f_hz: float | None = field(default=None, kw_only=True)

    def __post_init__(self):
        self._check_shared()
        self._put("z0_ohm", _above("z0_ohm", self.z0_ohm))
        self._put("sections", _count("sections", self.sections))
        self._put("coil_q", _above("coil_q", self.coil_q, inf=True))
        if math.isfinite(self.coil_q) and self.coil_q_f_hz is None:
            raise ValueError("a coil's Q is stated at a frequency: give coil_q_f_hz")
        if self.coil_q_f_hz is not None:
            self._put("coil_q_f_hz", _above("coil_q_f_hz", self.coil_q_f_hz))
        room = self._node_c_f()[:: self.sections]
        for i, (gate, c) in enumerate(zip(self.tap_gate_f, room)):
            if gate > c * (1 + 1e-12):
                raise UnrealizableResponse(
                    f"tap {i}'s gate is {gate * 1e15:.4g} fF and the line's capacitance there {c * 1e15:.4g} fF, a section's at {self.z0_ohm:.4g} ohm: the "
                    "line cannot absorb it: a lower z0_ohm, fewer sections, a smaller weight, or a slower summer")

    @classmethod
    def from_response(cls, response: RxFfeResponse, loading: RxFfeLoading, *, v_dd_v: float, sections: int | None = None, **device) -> "LcLineFfe":
        """The circuit whose cells have ``response``'s delays and at least its bandwidth, and whose summer has its time constant on ``loading``.

        Parameters
        ----------
        sections : int, optional
            A cell's sections; None: the least whose cells reach ``response.cell_bandwidth_hz``.

        Raises
        ------
        UnrealizableResponse
            A summer at or past its self-loading, a gate the line cannot absorb, no headroom, a bandwidth no number of sections reaches, or
            cells whose coils lose more than ``response.cell_gain`` allows.
        ValueError
            Neither a bandwidth nor ``sections``, or a value out of its range.
        """
        r_d = cls._summer(response, loading, device)
        c_l = float(getattr(loading, "c_l_f", loading))

        def make(n):
            return cls(response.cell_delay_s, response.tap_full_scale, r_d, c_l, v_dd_v, sections=n, **device)
        out = _enough("sections", make, response.cell_bandwidth_hz, sections)
        if response.cell_gain is not None:
            for k, (has, asked) in enumerate(zip(out.cell_gains(), response.cell_gain)):
                if asked > 1 + 1e-12:
                    raise UnrealizableResponse(f"cell {k + 1} is asked a gain of {asked:.4g}: a line of coils has none")
                if asked < 1 - 1e-12 and has < asked * (1 - 1e-9):
                    raise UnrealizableResponse(f"cell {k + 1}'s coils lose {-20 * math.log10(has):.4g} dB, more than the {-20 * math.log10(asked):.4g} dB asked: a "
                                               "higher coil_q")
        return out._from("r_d_ohm", *(() if sections is not None else ("sections",)))

    def with_response(self, response: RxFfeResponse, loading: RxFfeLoading | None = None) -> "LcLineFfe":
        if not self.derived:
            return super().with_response(response, loading)
        n = None if "sections" in self.derived and response.cell_bandwidth_hz is not None else self.sections
        return type(self).from_response(response, self.loading if loading is None else loading, sections=n, z0_ohm=self.z0_ohm, coil_q=self.coil_q,
                                        coil_q_f_hz=self.coil_q_f_hz, **self._device())

    # ------------------------------------------------------------------ the ladder

    @property
    def coil_h(self) -> tuple:
        """Each cell's section's coil, H."""
        return tuple(self.z0_ohm * d / self.sections for d in self.cell_delay_s)

    @property
    def coil_r_ohm(self) -> tuple:
        """Each cell's section's coil's series resistance, ohm."""
        return tuple(0.0 if math.isinf(self.coil_q) else 2 * math.pi * self.coil_q_f_hz * h / self.coil_q for h in self.coil_h)

    @property
    def section_c_f(self) -> tuple:
        """Each cell's section's shunt capacitance, F, the taps' gates in it."""
        return tuple(d / (self.z0_ohm * self.sections) for d in self.cell_delay_s)

    @property
    def stop_hz(self) -> float:
        """The lowest frequency a cell's sections stop, n / (pi D), Hz."""
        return self.sections / (math.pi * max(self.cell_delay_s))

    def _node_c_f(self) -> np.ndarray:
        """Every node's shunt capacitance, F, from the line's input on: half of each section beside it."""
        half = 0.5 * np.repeat(self.section_c_f, self.sections)
        return np.r_[half, 0.0] + np.r_[0.0, half]

    def _branches(self, f: np.ndarray) -> np.ndarray:
        z = np.array([r + 2j * np.pi * f * h for r, h in zip(self.coil_r_ohm, self.coil_h)])
        return np.repeat(z, self.sections, axis=0)

    def line_response(self, f_hz) -> np.ndarray:
        f = np.atleast_1d(np.asarray(f_hz, dtype=float))
        z, c = self._branches(f), self._node_c_f()
        v = np.empty((c.size, f.size), dtype=complex)
        v[-1] = 1.0
        i = 1.0 / self.z0_ohm + 2j * np.pi * f * c[-1]                                  # from the end back, a volt there
        for j in range(c.size - 2, -1, -1):
            v[j] = v[j + 1] + z[j] * i
            i = i + 2j * np.pi * f * c[j] * v[j]
        return (2 * v / (v[0] + self.z0_ohm * i))[:: self.sections]                    # over half what the stage before it gives open

    def cell_bandwidths_hz(self) -> np.ndarray:
        f = np.linspace(0.0, 2.0 * self.sections / (math.pi * min(self.cell_delay_s)), 4001)
        h = np.abs(self.line_response(f))
        out = []
        for a, b in zip(h[:-1], h[1:]):
            g = b / a
            g = g / g[0]
            k = int(np.argmax(g < math.sqrt(0.5)))
            out.append(float(f[k - 1] + (f[k] - f[k - 1]) * (g[k - 1] - math.sqrt(0.5)) / (g[k - 1] - g[k])) if k else math.inf)
        return np.array(out)

    def line_firs(self, samples_per_ui: int, ui_s: float) -> list:
        """:meth:`line_response` on the grid, the ladder's own state equations by the bilinear transform, as every rational block's."""
        fs = samples_per_ui / ui_s
        if self.stop_hz > fs / 12:                                                      # there the transform puts a pulse some 1 % off
            raise ValueError(f"the line stops at {self.stop_hz / 1e9:.4g} GHz, and the grid's {fs / 1e9:.4g} GHz samples run a line that stops below "
                             f"{fs / 12e9:.4g} GHz, a twelfth of it: more samples per UI")
        c, n = self._node_c_f(), self.sections * len(self.cell_delay_s)
        h, r = np.repeat(self.coil_h, self.sections), np.repeat(self.coil_r_ohm, self.sections)
        a, b = np.zeros((2 * n + 1, 2 * n + 1)), np.zeros(2 * n + 1)                    # the nodes' voltages, then the coils' currents times Z0
        z, k = self.z0_ohm, np.arange(n)
        a[k, n + 1 + k], a[k + 1, n + 1 + k] = -1 / (z * c[:-1]), 1 / (z * c[1:])
        a[n + 1 + k, k], a[n + 1 + k, k + 1], a[n + 1 + k, n + 1 + k] = z / h, -z / h, -r / h
        a[0, 0] -= 1 / (z * c[0])
        a[n, n] -= 1 / (z * c[-1])
        b[0] = 2 / (z * c[0])
        eye = np.eye(2 * n + 1)
        left = np.linalg.inv(eye - 0.5 / fs * a)
        step, drive = left @ (eye + 0.5 / fs * a), left @ b / fs
        at = np.arange(0, n + 1, self.sections)
        out, x, settle = [0.5 * drive[at]], drive, int(math.ceil(4 * sum(self.cell_delay_s) * fs))             # (z + 1) / 2 about the state's step
        while True:
            for _ in range(settle):
                y = x[at]
                x = step @ x
                out.append(0.5 * (y + x[at]))
            got = np.array(out)
            peak = np.max(np.abs(got), axis=0)
            if np.all(np.abs(got[-settle:]) < _FIR_FLOOR * peak):
                break
            if len(out) > _LONGEST:
                raise ValueError(f"the line still rings after {len(out)} samples: its coils lose too little at the stop frequency: give their coil_q")
        return [y[: int(np.flatnonzero(np.abs(y) > _FIR_FLOOR * np.max(np.abs(y)))[-1]) + 1] for y in got.T]

    def _line_noise(self, f, taps) -> np.ndarray:
        """The coils' resistances and the end's 4 k T R a leg, the stage before the line a noiseless Z0 (module notes)."""
        z, c = self._branches(f), self._node_c_f()
        n = c.size
        y = np.zeros((f.size, n, n), dtype=complex)
        d = np.arange(n)
        y[:, d, d] = (2j * np.pi * f)[:, None] * c
        y[:, 0, 0] += 1.0 / self.z0_ohm
        y[:, -1, -1] += 1.0 / self.z0_ohm
        kt4 = 4 * BOLTZMANN * self.temperature_k
        with np.errstate(divide="ignore"):
            g = np.where(z == 0, 1e9, 1.0 / np.where(z == 0, 1.0, z)).T                    # a lossless coil at DC: a short
        j = np.arange(n - 1)
        y[:, j, j] += g
        y[:, j + 1, j + 1] += g
        y[:, j, j + 1] -= g
        y[:, j + 1, j] -= g
        sel = np.zeros((n, 1), dtype=complex)
        sel[:: self.sections, 0] = taps
        to = np.linalg.solve(np.transpose(y, (0, 2, 1)), np.broadcast_to(sel, (f.size, n, 1)))[:, :, 0]    # an ampere at each node, at the sum
        out = kt4 / self.z0_ohm * np.abs(to[:, -1]) ** 2
        r = np.repeat(self.coil_r_ohm, self.sections)
        out = out + np.sum(kt4 * r * np.abs(g * (to[:, :-1] - to[:, 1:])) ** 2, axis=1)
        return 2.0 * out                                                              # two legs

    @property
    def input_ohm(self) -> float:
        """What each side of the line asks the stage before it to drive toward DC, ohm: its end and its coils' resistance."""
        return self.z0_ohm + self.sections * sum(self.coil_r_ohm)

    def _values(self) -> tuple:
        out = [("z0_ohm", self.z0_ohm, "ohm"), ("sections", self.sections, "")]
        out += [(f"cell{k + 1}_coil_h", h, "H") for k, h in enumerate(self.coil_h)] + [(f"cell{k + 1}_section_c_f", c, "F") for k, c in enumerate(self.section_c_f)]
        out += [("coil_q", self.coil_q, ""), ("stop_hz", self.stop_hz, "Hz"), ("input_ohm", self.input_ohm, "ohm")]
        return tuple(out)


# -------------------------------------------------------------------------------------------------------- the line of buffers

@dataclass(frozen=True)
class BufferLineFfe(_WeightedSum):
    """A receive FFE on a line of buffers (module notes): equal resistively loaded pairs a cell, their poles its delay.

    Parameters
    ----------
    cell_delay_s, tap_full_scale, r_d_ohm, c_l_f, v_dd_v
        As :class:`LcLineFfe`'s.
    stages : int, default 4
        m, the buffers of a cell (keyword, as all that follow).
    cell_gain : tuple of float, optional
        Each cell's gain toward DC; None: 1 each.
    v_star_v, tail_v_star_v, weighting, law, omega_t_rad_per_s, rho_dd, rho_gd, gamma, temperature_k
        As :class:`LcLineFfe`'s; the buffers' pairs have the same V* and law.

    Raises
    ------
    ValueError
        A value out of its range.
    UnrealizableResponse
        A stage that cannot drive its like at its delay (self-loading), or no headroom.

    Examples
    --------
    At 53.125 GBd a UI's delay with a bandwidth of 25 GHz takes 13 buffers a cell of example devices, and 40 GHz has no circuit:

    >>> from linkelf.devices import load_device_table
    >>> dev = BufferLineFfe.device_from_table(load_device_table("example_finfet"))
    >>> ui, load = 1 / 53.125e9, RxFfeLoading(10e-15)
    >>> c = BufferLineFfe.from_response(RxFfeResponse((ui, ui), (0.2, 1.0, 0.3), 3e-12, cell_bandwidth_hz=25e9), load, **dev)
    >>> c.stages, round(c.power_w((-0.1, 1.0, -0.2))["line"] * 1e3, 1)
    (13, 8.7)
    """

    stages: int = field(default=4, kw_only=True)
    cell_gain: tuple | None = field(default=None, kw_only=True)

    def __post_init__(self):
        self._check_shared()
        self._put("stages", _count("stages", self.stages))
        if math.isinf(self.omega_t_rad_per_s):
            raise ValueError("a line of buffers is sized by the gates it drives: give omega_t_rad_per_s")
        n = len(self.cell_delay_s)
        gain = (1.0,) * n if self.cell_gain is None else tuple(_above("a cell's gain", g) for g in np.atleast_1d(np.asarray(self.cell_gain, dtype=float)))
        if len(gain) != n:
            raise ValueError(f"one gain a cell: {n} cells, {len(gain)} gains")
        self._put("cell_gain", gain)
        for k in range(n):
            a, tau, w = self.stage_gain[k], self.stage_tau_s[k], self.omega_t_rad_per_s
            wall = a * (self.rho_dd + (1.0 + self.rho_gd * a if self.stages > 1 else 0.0)) / w
            if tau <= wall:
                raise UnrealizableResponse(
                    f"cell {k + 1}'s {self.stages} stages have {tau * 1e12:.4g} ps each, and a stage of these devices takes {wall * 1e12:.4g} ps to drive its "
                    "like whatever its current (self-loading): fewer stages, a longer delay, or faster devices")
            self._check_headroom(f"line's cell {k + 1}", a, "a smaller gain")

    @classmethod
    def from_response(cls, response: RxFfeResponse, loading: RxFfeLoading, *, v_dd_v: float, stages: int | None = None, **device) -> "BufferLineFfe":
        """The circuit whose cells have ``response``'s delays and gains and at least its bandwidth, and whose summer has its time constant on
        ``loading``.

        Parameters
        ----------
        stages : int, optional
            A cell's buffers; None: the least whose cells reach ``response.cell_bandwidth_hz``.

        Raises
        ------
        UnrealizableResponse
            A summer or a stage at or past its self-loading, no headroom, or a bandwidth no number of stages reaches.
        ValueError
            Neither a bandwidth nor ``stages``, or a value out of its range.
        """
        r_d = cls._summer(response, loading, device)
        c_l = float(getattr(loading, "c_l_f", loading))

        def make(n):
            return cls(response.cell_delay_s, response.tap_full_scale, r_d, c_l, v_dd_v, stages=n, cell_gain=response.cell_gain, **device)
        return _enough("stages", make, response.cell_bandwidth_hz, stages)._from("r_d_ohm", *(() if stages is not None else ("stages",)))

    def with_response(self, response: RxFfeResponse, loading: RxFfeLoading | None = None) -> "BufferLineFfe":
        if not self.derived:
            return super().with_response(response, loading)
        n = None if "stages" in self.derived and response.cell_bandwidth_hz is not None else self.stages
        return type(self).from_response(response, self.loading if loading is None else loading, stages=n, **self._device())

    @property
    def stage_gain(self) -> tuple:
        """Each cell's stages' gain a, V/V."""
        return tuple(g ** (1.0 / self.stages) for g in self.cell_gain)

    @property
    def stage_tau_s(self) -> tuple:
        """Each cell's stages' time constant, s."""
        return tuple(d / self.stages for d in self.cell_delay_s)

    @functools.cached_property
    def stage_g_m_s(self) -> tuple:
        """Each cell's stages' transconductance a device, S (module notes), from the last cell back; 0 for a cell with no tap in use at its end or
        after, which is not built."""
        w, after, out = self.omega_t_rad_per_s, 0.0, []
        for k in range(len(self.cell_delay_s) - 1, -1, -1):
            a, x = self.stage_gain[k], self.tap_gate_f[k + 1] + after
            g = x / (self.stage_tau_s[k] / a - self.rho_dd / w)
            out.append(g)
            after = g / w * (1.0 + self.rho_gd * a)
        return tuple(out[::-1])

    @property
    def stage_r_ohm(self) -> tuple:
        """Each cell's stages' load a side, ohm; infinite for a cell that is not built."""
        return tuple(math.inf if not g else a / g for a, g in zip(self.stage_gain, self.stage_g_m_s))

    @property
    def input_load_f(self) -> float:
        """Each side of the line's input, F: the first stage's gate and tap 0's."""
        return self.tap_gate_f[0] + self.stage_g_m_s[0] / self.omega_t_rad_per_s * (1.0 + self.rho_gd * self.stage_gain[0])

    def cell_gains(self) -> tuple:
        return self.cell_gain

    def cell_bandwidths_hz(self) -> np.ndarray:
        return math.sqrt(2.0 ** (1.0 / self.stages) - 1.0) / (2 * math.pi * np.asarray(self.stage_tau_s))

    def line_response(self, f_hz) -> np.ndarray:
        f = np.atleast_1d(np.asarray(f_hz, dtype=float))
        h = [np.ones(f.size, dtype=complex)]
        for g, tau in zip(self.cell_gain, self.stage_tau_s):
            h.append(h[-1] * g / (1 + 2j * np.pi * f * tau) ** self.stages)
        return np.array(h)

    def line_firs(self, samples_per_ui: int, ui_s: float) -> list:
        fs = samples_per_ui / ui_s
        n = int(math.ceil((sum(self.cell_delay_s) + 60 * sum(self.stage_tau_s)) * fs)) + 64
        x = np.zeros(n)
        x[0] = 1.0
        out = [np.ones(1)]
        for g, tau in zip(self.cell_gain, self.stage_tau_s):
            f_p = 1 / (2 * math.pi * tau)
            if f_p >= 0.5 * fs:
                raise ValueError(f"a stage's pole, {f_p / 1e9:.4g} GHz, is past the grid's half rate, {0.5 * fs / 1e9:.4g} GHz: more samples per UI")
            sos = discretize_zpk(allpole_zpk((1.0, 1.0), f_p), fs, "bilinear")
            for _ in range(self.stages):
                x = sos_chunk(sos, x).y
            x = g * x
            out.append(x[: int(np.flatnonzero(np.abs(x) > _FIR_FLOOR * np.max(np.abs(x)))[-1]) + 1])
        return out

    def stage_laws(self) -> list:
        out = []
        for k, (g, a, tau) in enumerate(zip(self.stage_g_m_s, self.stage_gain, self.stage_tau_s)):
            law = _TapLaw(DifferentialPairLaw(a, a * self.v_star_v, self.law), 1.0)                  # its current times its load
            out += [(law, tau, k + 1 if m == self.stages - 1 else None) for m in range(self.stages)]
        return out

    def _line_noise(self, f, taps) -> np.ndarray:
        s = 2j * np.pi * f
        after = np.zeros(f.size, dtype=complex)                                    # what a volt at a cell's last node makes at the sum, its tap in it
        out = np.zeros(f.size)
        for k in range(len(self.cell_delay_s) - 1, -1, -1):
            a, tau, r, g = self.stage_gain[k], self.stage_tau_s[k], self.stage_r_ohm[k], self.stage_g_m_s[k]
            if not g:                                                                 # not built: no tap at its end or after it is in use
                continue
            here = taps[k + 1] + after
            own = loaded_pairs_noise_v2_per_hz(r, g, gamma=self.gamma, temperature_k=self.temperature_k)
            to = here
            for _ in range(self.stages):                                              # from the last stage back
                out += own * np.abs(to / (1 + s * tau)) ** 2
                to = to * a / (1 + s * tau)
            after = to
        return out

    def _line_power(self) -> float:
        return self.v_dd_v * self.stages * sum(self.stage_g_m_s) * self.v_star_v

    def _values(self) -> tuple:
        out = [("stages", self.stages, "")]
        out += [(f"cell{k + 1}_stage_g_m_s", g, "S") for k, g in enumerate(self.stage_g_m_s)]
        out += [(f"cell{k + 1}_stage_r_ohm", r, "ohm") for k, r in enumerate(self.stage_r_ohm)]
        return (*out, ("input_load_f", self.input_load_f, "F"))
