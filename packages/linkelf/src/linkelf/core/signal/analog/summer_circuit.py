"""A DFE's summer from its circuit: the resistively loaded current summer and the current-integrating summer.

Its noise is :func:`linkelf.core.noise.devices.summer_circuit_noise_v2` (a circuit's transfer in
:mod:`linkelf.core.signal`, its noise in :mod:`linkelf.core.noise`). The cursor pair's large-signal law is
:class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`. What a summer's settling does to a DFE's taps is the system
level's, :mod:`linkelf.core.signal.ams.analog_dfe`; this module adds what the settling costs.

References, cited as [T] and [L] below (paraphrased, never copied; PDF pages):

- [T] C. Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley technical report UCB/EECS-2014-189
  (2014): the resistively loaded summer's time constant with its taps' self-loading (Eq. 2.2, p. 31) and the self-loading limit that
  follows (Eq. 2.11, p. 32), the current-integrating summer's gain and node capacitance (Eqs. 3.8 to 3.16, pp. 58-59).
- [L] "Energy-Efficient Equalization Circuits for High-Speed Wireline Links", UC Berkeley technical report UCB/EECS-2016-178 (2016):
  a stage from its response and its load with the devices' own drain capacitance (Eqs. 4.2 to 4.4, p. 81), the DFE's summer as such a
  stage (p. 83), a feedback pair's bias, V* about 0.2 V (p. 57).

**The circuit.** A differential cursor pair of transconductance g_mc each, tail I_T, drives the two sides of the summing node. Each tap j
is a differential pair steered hard by the latched decision, its tail I_j set by the tap DAC, its drains on the same two sides. So a tap
moves the differential node by +-I_j times what one ampere gives there, and a cursor signal v by g_mc v times the same. Each side
holds C = C_L + C_dd,c + sum_j C_dd,j (times 1 + k_reset for the integrating form), the load and one drain of every pair, C_dd = rho_dd
g_m / w_T for each device (rho_dd = C_dd / C_gg, [L] Eq. 4.3). A tap's pair is sized at its full-scale current at V*_tap, g_m,j = I_j / V*_tap,
whatever tap it then applies. **V*_tap is read at balance**, each device carrying I_j / 2, as [L] states its feedback pair's (0.2 V, fully
steered at sqrt(2) times that). [T] reads it on the device that carries the whole tail, g_m,j = 2 I_j / V* (Eqs. 2.5 and 2.10): for the same
number, twice the tap's capacitance. To give a figure in [T]'s sense, halve it.

**Resistively loaded** (:class:`ResistiveSummer`). R_D a side: one ampere gives R_D, the node settles with tau = R_D C. With B_j the
tap's full scale at the node, I_j = B_j / R_D, and with the gain G = g_mc R_D,

    tau = R_D C_L + (rho_dd / w_T) (G + sum_j B_j / V*_tap),    so    R_D = (tau - t_self) / C_L,

t_self the second term: the summer's own capacitance has a time constant that no current removes, since more current means larger
devices in proportion. A tau at or below it is refused: the limit of [T] Eq. 2.11, written for the settling time and with V*_tap at
balance.

**Current-integrating** (:class:`IntegratingSummer`). No load resistor: the node is reset to the supply, then the pairs' currents
integrate on it over a window W. One ampere gives W / C, so G = g_mc W / C and I_j = B_j C / W, and

    C = (1 + k_reset) C_L / (1 - (1 + k_reset) (rho_dd / (w_T W)) (G + sum_j B_j / V*_tap)),

refused where the denominator is 0 or less. k_reset is the reset switches' capacitance over the rest of the node's ([T] Eq. 3.8).

**What the taps cost.** The cursor pair's tail is I_T = g_mc V*, so its share of the node's swing is G V*. Every current on one side takes
that side down by G V* + sum_j B_j from the supply. With a supply given (and V*, which the check needs), a circuit whose lowest output would fall below the tail
sources' own V*_tail is refused: no tail current source stays in saturation there. It is the necessary condition only; a design
leaves room for the pair above its tail as well.

**The large-signal law.** The feedback is subtracted after the cursor pair, so the pair sees the whole signal, the ISI the DFE will
remove included, and compresses it first. The input is a held sample and the pair has no memory, so the law is y = r F(x), F the
pair's and r what one ampere gives (R_D, or W / C). The taps' pairs are switches: their currents do not compress.

**Left out.** The devices' output resistance; the cursor pair's noise away from balance, where its tail's noise starts to reach the output
as its devices' own falls (4 % more noise power at a signal of V* and 14 % at 1.2 V*, by the square law with V* 0.35 V and a tail's 0.25 V);
an integrating summer's reset time (a window of 1 UI leaves none, so it takes interleaved summers, of which one's power and load are
counted here); the change of a pair's capacitance as it steers (read at balance); the latch and the tap
DAC, whose delay is the system level's ``feedback_delay_ui``; mismatch (the comparators' offsets are the slicer's); a
cascode between the taps and the load ([T] Fig. 2.5), whose two poles both topologies refuse.
"""

from __future__ import annotations

import math
from abc import abstractmethod
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise.devices import summer_circuit_noise_v2
from linkelf.core.operators.transfer_curves import PAIR_LAWS, DifferentialPairLaw
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.summer_contract import SummerCircuit, SummerLoading, SummerResponse, _taps_v

__all__ = ["ResistiveSummer", "IntegratingSummer"]

#: the device keywords every topology here takes, with their defaults
_DEVICE = {"gamma": 2.0 / 3.0, "omega_t_rad_per_s": math.inf, "rho_dd": 1.0, "rho_gd": 0.0, "v_star_v": None, "tap_v_star_v": 0.2,
           "tail_v_star_v": 0.2, "temperature_k": 300.0, "law": "square", "supply_v": None}


def _above(name: str, v, *, zero: bool = False, inf: bool = False) -> float:
    x = float(v)
    if math.isnan(x) or x < 0 or (x == 0 and not zero) or (math.isinf(x) and not inf):
        raise ValueError(f"{name} is {'0 or more' if zero else 'above 0'}, not {v!r}")
    return x


@dataclass(frozen=True)
class _CurrentSummer(SummerCircuit):
    """What the two topologies share: the cursor pair and the taps' pairs on one node (module notes). A subclass says what one ampere
    into the node gives at the decision."""

    g_m_s: float
    c_l_f: float
    tap_full_scale_a: tuple = ()
    gamma: float = _DEVICE["gamma"]
    omega_t_rad_per_s: float = _DEVICE["omega_t_rad_per_s"]
    rho_dd: float = _DEVICE["rho_dd"]
    rho_gd: float = _DEVICE["rho_gd"]
    v_star_v: float | None = _DEVICE["v_star_v"]
    tap_v_star_v: float = _DEVICE["tap_v_star_v"]
    tail_v_star_v: float = _DEVICE["tail_v_star_v"]
    temperature_k: float = _DEVICE["temperature_k"]
    law: str = _DEVICE["law"]
    supply_v: float | None = _DEVICE["supply_v"]
    #: the names of the values :meth:`from_response` derived (not given); read by the block's figures, not compared
    #: set by :meth:`from_response` alone, so a copy with a value edited (``dataclasses.replace``) is a circuit given by its values
    derived: tuple = field(default=(), init=False, compare=False, repr=False, metadata={"spec": True})

    #: the device class of a device table (:class:`~linkelf.devices.DeviceTable`) its devices are read from
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword of :meth:`from_response` each gives
    TABLE_FIGURES = {"gamma": "gamma_n", "omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "rho_gd": "rho_gd"}

    def __post_init__(self):
        put = lambda k, v: object.__setattr__(self, k, v)                                                      # noqa: E731
        put("g_m_s", _above("g_m_s", self.g_m_s))
        put("c_l_f", _above("c_l_f", self.c_l_f))
        put("tap_full_scale_a", tuple(_above("tap_full_scale_a", v, zero=True) for v in np.atleast_1d(np.asarray(self.tap_full_scale_a, dtype=float))))
        put("gamma", _above("gamma", self.gamma))
        put("omega_t_rad_per_s", _above("omega_t_rad_per_s", self.omega_t_rad_per_s, inf=True))
        put("rho_dd", _above("rho_dd", self.rho_dd))
        put("rho_gd", _above("rho_gd", self.rho_gd, zero=True))
        for k in ("tap_v_star_v", "tail_v_star_v"):
            put(k, _above(k, getattr(self, k)))
        for k in ("v_star_v", "supply_v"):
            if getattr(self, k) is not None:
                put(k, _above(k, getattr(self, k)))
        put("temperature_k", _above("temperature_k", self.temperature_k, zero=True))
        if self.law not in PAIR_LAWS:
            raise ValueError(f"law is one of {PAIR_LAWS}, not {self.law!r}")
        if self.supply_v is not None and self.v_star_v is None:
            raise ValueError("the headroom under a supply (supply_v) needs the cursor pair's bias: give v_star_v")

    def _check_headroom(self):
        if self.supply_v is None:
            return
        swing = self.volts_per_amp * (self.g_m_s * self.v_star_v + sum(self.tap_full_scale_a))
        low = self.supply_v - swing
        if low < self.tail_v_star_v:
            raise UnrealizableResponse(
                f"the summer has no headroom: every current on one side takes it {swing:.4g} V (the gain times V*, and the taps' full scales) "
                f"below the {self.supply_v:.4g} V supply, to {low:.4g} V, and its tail sources need {self.tail_v_star_v:.4g} V to stay in "
                "saturation: lower the taps' full scale, the cursor pair's V* or the gain, or raise the supply")

    def _from(self, *derived):
        """This circuit marked as derived from a response, ``derived`` its derived values."""
        object.__setattr__(self, "derived", derived)
        return self

    # ------------------------------------------------------------------ from the response

    @classmethod
    def device_from_table(cls, table, device_class: str | None = None, *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table: ``gamma_n``, ``omega_T``, ``rho_dd`` and
        ``rho_gd`` of ``device_class`` (default :attr:`DEVICE_CLASS`), with ``temperature_k``. The biases (``v_star_v``,
        ``tap_v_star_v``, ``tail_v_star_v``) are the design's choice, not the table's: pass them beside.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> sorted(ResistiveSummer.device_from_table(load_device_table("example_finfet")))
        ['gamma', 'omega_t_rad_per_s', 'rho_dd', 'rho_gd', 'temperature_k']
        """
        name = cls.DEVICE_CLASS if device_class is None else device_class
        return {k: table.value(name, f) for k, f in cls.TABLE_FIGURES.items()} | {"temperature_k": float(temperature_k)}

    @staticmethod
    def _asked(response: SummerResponse, loading, device: dict) -> tuple:
        """``(gain, full scales, C_L, device, G + sum_j B_j / V*_tap)``, checked."""
        unknown = sorted(set(device) - set(_DEVICE) - {"k_reset"})
        if unknown:
            raise TypeError(f"a summer's circuit takes no device value {unknown[0]!r}")
        d = _DEVICE | device
        full = tuple(_above("tap_full_scale_v", v, zero=True) for v in response.tap_full_scale_v)
        gain = _above("gain", response.gain)
        c_l = _above("c_l_f", getattr(loading, "c_l_f", loading))
        for k in ("omega_t_rad_per_s", "rho_dd", "tap_v_star_v"):
            _above(k, d[k], inf=k == "omega_t_rad_per_s")
        return gain, full, c_l, d, gain + sum(full) / float(d["tap_v_star_v"])

    @property
    def loading(self) -> SummerLoading:
        return SummerLoading(self.c_l_f)

    def with_response(self, response: SummerResponse, loading: SummerLoading | None = None):
        if not self.derived:
            return super().with_response(response, loading)
        return type(self).from_response(response, self.loading if loading is None else loading, **self._device())

    def _device(self) -> dict:
        return {k: getattr(self, k) for k in _DEVICE}

    # ------------------------------------------------------------------ the node

    @property
    @abstractmethod
    def volts_per_amp(self) -> float:
        """What one ampere of differential current gives at the decision, settled or integrated over the whole window, V/A."""

    @property
    def tap_g_m_s(self) -> tuple:
        """Each tap's pair's transconductance at balance, S: its full-scale current over V*_tap."""
        return tuple(i / self.tap_v_star_v for i in self.tap_full_scale_a)

    @property
    def self_load_f(self) -> float:
        """The summer's own drains at each side of the node, F: one of the cursor pair's and one of every tap's."""
        return self.rho_dd * (self.g_m_s + sum(self.tap_g_m_s)) / self.omega_t_rad_per_s

    @property
    def gain(self) -> float:
        """The cursor path's gain, V/V."""
        return self.g_m_s * self.volts_per_amp

    @property
    def input_load_f(self) -> float:
        """Each side of the cursor pair's gate, F: C_gg (1 + rho_gd G), its gate-drain part seen through the gain; 0 with no transit
        frequency given."""
        return self.g_m_s / self.omega_t_rad_per_s * (1.0 + self.rho_gd * self.gain)

    def tap_currents_a(self, taps_v) -> np.ndarray:
        """Each tap's tail current for a feedback of ``taps_v`` at the node, A.

        Raises
        ------
        ValueError
            Taps not one per tap of the circuit, or one past its full scale.
        """
        i = _taps_v(taps_v) / self.volts_per_amp
        full = np.asarray(self.tap_full_scale_a)
        if i.size != full.size:
            raise ValueError(f"the summer has {full.size} taps, not {i.size}")
        if np.any(i > full * (1 + 1e-9)):
            j = int(np.argmax(i - full))
            raise ValueError(f"tap {j + 1} asks {i[j]:.4g} A of a pair sized for {full[j]:.4g} A")
        return i

    # ------------------------------------------------------------------ noise, law, power

    @property
    def has_noise(self) -> bool:
        return self.temperature_k > 0

    def _noise(self, taps_v) -> dict:
        raise NotImplementedError

    def noise_sources_v2(self, taps_v=None) -> dict:
        """Each source's variance at the slicer, V^2 differential, by name, with ``taps_v`` applied (None: every tap at its full scale)
        (:func:`~linkelf.core.noise.devices.summer_circuit_noise_v2`)."""
        return self._noise([i * self.volts_per_amp for i in self.tap_full_scale_a] if taps_v is None else taps_v)

    def noise_rms_v(self, taps_v=None) -> float:
        """Its own noise at the slicer, V RMS differential, with ``taps_v`` applied (None: every tap at its full scale)."""
        return math.sqrt(sum(self.noise_sources_v2(taps_v).values()))

    def cursor_law(self):
        """The cursor pair's law at the node, y = r F(x) (module notes); None with no V* (a small-signal circuit)."""
        return None if self.v_star_v is None else _CursorLaw(DifferentialPairLaw(self.g_m_s, self.g_m_s * self.v_star_v, self.law), self.volts_per_amp)

    def power_w(self, supply_v: float, taps_v=None) -> float:
        """(I_T + the taps' currents) times the supply, W, each current taken as always on.

        Raises
        ------
        ValueError
            No V* for the cursor pair, so no tail current.
        """
        if self.v_star_v is None:
            raise ValueError("the summer's power needs its cursor pair's bias: give v_star_v")
        taps = sum(self.tap_full_scale_a) if taps_v is None else float(np.sum(self.tap_currents_a(taps_v)))
        return float(supply_v) * (self.g_m_s * self.v_star_v + taps)

    def _own_values(self) -> tuple:
        return ()

    def values(self) -> tuple:
        out = [("g_m_s", self.g_m_s, "S"), *self._own_values(), ("c_l_f", self.c_l_f, "F")]
        out += [(f"tap{j + 1}_full_scale_a", i, "A") for j, i in enumerate(self.tap_full_scale_a)]
        out.append(("self_load_f", self.self_load_f, "F"))
        if self.v_star_v is not None:
            out.append(("i_tail_a", self.g_m_s * self.v_star_v, "A"))
        out += [("input_load_f", self.input_load_f, "F")]
        return tuple(out)

    def given(self) -> tuple:
        always = {"self_load_f", "i_tail_a", "input_load_f"}                          # computed from the rest, however it was built
        return tuple(n for n, _, _ in self.values() if n not in always and n not in self.derived
                     and not (n.startswith("tap") and "tap_full_scale_a" in self.derived))


@dataclass(frozen=True)
class _CursorLaw:
    """The cursor pair's law in volts: ``r F(x)`` (picklable, spawn-safe)."""

    pair: DifferentialPairLaw
    volts_per_amp: float

    def __call__(self, x) -> np.ndarray:
        return self.volts_per_amp * self.pair(x)


@dataclass(frozen=True)
class ResistiveSummer(_CurrentSummer):
    """The resistively loaded current summer (module notes): the cursor pair and the taps' steered pairs on one resistive load a side.

    Parameters
    ----------
    g_m_s : float
        Each cursor device's transconductance, S.
    c_l_f : float
        C_L, each side's load that is not the summer's own, F.
    tap_full_scale_a : sequence of float, default ()
        Each tap's full-scale tail current, A, which sizes its pair; 0 for a loop-unrolled tap.
    gamma : float, default 2/3
        The devices' channel-noise coefficient, 4 k T gamma g_m.
    omega_t_rad_per_s : float, default ``math.inf``
        The devices' transit frequency; infinite: no capacitance of their own.
    rho_dd, rho_gd : float, default 1 and 0
        C_dd / C_gg and C_gd / C_gg of the devices.
    v_star_v : float, optional
        The cursor pair's V* = I_T / g_m. None: no tail current, so no large-signal law and no power.
    tap_v_star_v, tail_v_star_v : float, default 0.2
        V* of the taps' pairs at balance, which sizes them (0.2 V is [L]'s, p. 57), and of every tap's tail current source, which sets its
        noise (an assumed 0.2 V).
    temperature_k : float, default 300
    law : {"square", "tanh"}, default "square"
    supply_v : float, optional
        The supply, for the headroom check; it needs ``v_star_v``.
    r_d_ohm : float
        R_D, each side's load, ohm (keyword).

    Raises
    ------
    ValueError
        A value out of its range, or a supply with no ``v_star_v``.
    UnrealizableResponse
        With ``supply_v``, no headroom (module notes).

    Examples
    --------
    A sixth of a UI at 53.125 GBd on 20 fF, one tap of 0.1 V full scale, 300 GHz devices: 137 ohm, 7.3 mS for unit
    gain, and 0.85 mV of noise:

    >>> s = ResistiveSummer.from_response(SummerResponse(tau_s=1 / 53.125e9 / 6, tap_full_scale_v=(0.1,)), SummerLoading(20e-15),
    ...                                   omega_t_rad_per_s=2 * math.pi * 300e9, rho_dd=0.5)
    >>> round(s.r_d_ohm, 1), round(s.g_m_s * 1e3, 2), round(s.tap_full_scale_a[0] * 1e3, 3), round(s.noise_rms_v() * 1e3, 3)
    (137.0, 7.3, 0.73, 0.85)
    >>> round(s.response.tau_s * 53.125e9, 12)                       # the circuit gives the settling back
    0.166666666667
    """

    r_d_ohm: float = field(kw_only=True)

    def __post_init__(self):
        super().__post_init__()
        object.__setattr__(self, "r_d_ohm", _above("r_d_ohm", self.r_d_ohm))
        self._check_headroom()

    @classmethod
    def from_response(cls, response: SummerResponse, loading: SummerLoading, **device) -> "ResistiveSummer":
        """The summer that settles with ``response.tau_s`` on ``loading`` and gives its gain and each tap's full scale (module notes).

        Raises
        ------
        UnrealizableResponse
            A summer that integrates or has two poles or settles at once; a time constant at or below its own devices'
            (self-loading); with ``supply_v``, no headroom.
        ValueError
            A value out of its range.
        """
        if response.window_s > 0:
            raise UnrealizableResponse("a resistively loaded summer settles, it does not integrate over a window: an IntegratingSummer does")
        if int(response.poles) != 1:
            raise UnrealizableResponse("a resistively loaded summer has one pole; two are a cascode summer's, which no topology here builds")
        if not response.tau_s > 0:
            raise UnrealizableResponse("a summer that settles at once needs infinite current: give its time constant (summer_tau_ui)")
        gain, full, c_l, d, units = cls._asked(response, loading, device)
        if "k_reset" in device:
            raise TypeError("a resistively loaded summer takes no device value 'k_reset': it has no reset")
        t_self = float(d["rho_dd"]) * units / float(d["omega_t_rad_per_s"])
        if t_self >= response.tau_s:
            raise UnrealizableResponse(
                f"the summer's own devices settle in {t_self * 1e12:.4g} ps (rho_dd / w_T times the gain and the taps' full scales over their "
                f"V*), at or past the {response.tau_s * 1e12:.4g} ps asked: no current gives it (self-loading, as in "
                "UCB/EECS-2014-189, Eq. 2.11, p. 32). Fewer or smaller taps, a loop-unrolled first tap, or faster devices")
        r = (float(response.tau_s) - t_self) / c_l
        return cls(gain / r, c_l, tuple(v / r for v in full), **d, r_d_ohm=r)._from("g_m_s", "r_d_ohm", "tap_full_scale_a")

    @property
    def volts_per_amp(self) -> float:
        return self.r_d_ohm

    @property
    def node_c_f(self) -> float:
        """Each side's whole capacitance, F: the load and the summer's own drains."""
        return self.c_l_f + self.self_load_f

    @property
    def response(self) -> SummerResponse:
        return SummerResponse(self.r_d_ohm * self.node_c_f, 1, 0.0, tuple(i * self.r_d_ohm for i in self.tap_full_scale_a), self.gain)

    def _noise(self, taps_v) -> dict:
        return summer_circuit_noise_v2(self.g_m_s, self.tap_currents_a(taps_v), self.node_c_f, r_d_ohm=self.r_d_ohm, gamma=self.gamma,
                                       tail_v_star_v=self.tail_v_star_v, temperature_k=self.temperature_k)

    def _own_values(self) -> tuple:
        return (("r_d_ohm", self.r_d_ohm, "ohm"),)


@dataclass(frozen=True)
class IntegratingSummer(_CurrentSummer):
    """The current-integrating summer (module notes): the same pairs on a capacitive node, reset, then integrated over a window.

    Parameters
    ----------
    g_m_s, c_l_f, tap_full_scale_a, gamma, omega_t_rad_per_s, rho_dd, rho_gd, v_star_v, tap_v_star_v, tail_v_star_v, temperature_k, law, supply_v
        As :class:`ResistiveSummer`'s.
    window_s : float
        W, the window it integrates over, s (keyword).
    k_reset : float, default 0.1
        The reset switches' capacitance over the rest of the node's, 0 or more ([T] p. 61 takes 0.1) (keyword).

    Raises
    ------
    ValueError
        A value out of its range, or a supply with no ``v_star_v``.
    UnrealizableResponse
        With ``supply_v``, no headroom (module notes).

    Examples
    --------
    Half a UI at 53.125 GBd, on the same load: a third of the current the resistive summer needs to settle three time constants in it:

    >>> s = IntegratingSummer.from_response(SummerResponse(window_s=0.5 / 53.125e9, tap_full_scale_v=(0.1,)), SummerLoading(20e-15),
    ...                                     omega_t_rad_per_s=2 * math.pi * 300e9, rho_dd=0.5)
    >>> round(s.g_m_s * 1e3, 2), round(s.response.window_s * 53.125e9, 12), round(s.gain, 12)
    (2.45, 0.5, 1.0)
    """

    window_s: float = field(kw_only=True)
    k_reset: float = field(default=0.1, kw_only=True)

    def __post_init__(self):
        super().__post_init__()
        object.__setattr__(self, "window_s", _above("window_s", self.window_s))
        object.__setattr__(self, "k_reset", _above("k_reset", self.k_reset, zero=True))
        self._check_headroom()

    @classmethod
    def from_response(cls, response: SummerResponse, loading: SummerLoading, **device) -> "IntegratingSummer":
        """The summer that integrates over ``response.window_s`` on ``loading`` and gives its gain and each tap's full scale (module
        notes).

        Raises
        ------
        UnrealizableResponse
            A summer with a time constant or no window; a window at or below what its own devices need (self-loading); with
            ``supply_v``, no headroom.
        ValueError
            A value out of its range.
        """
        if response.tau_s > 0:
            raise UnrealizableResponse("a current-integrating summer has no time constant: a ResistiveSummer does")
        if not response.window_s > 0:
            raise UnrealizableResponse("a current-integrating summer needs its window (summer_window_ui)")
        gain, full, c_l, d, units = cls._asked(response, loading, device)
        k = _above("k_reset", device.get("k_reset", 0.1), zero=True)
        d.pop("k_reset", None)
        t_self = (1 + k) * float(d["rho_dd"]) * units / float(d["omega_t_rad_per_s"])
        w = float(response.window_s)
        if t_self >= w:
            raise UnrealizableResponse(
                f"the summer's own devices need a window of {t_self * 1e12:.4g} ps to give the gain and the taps' full scales on their own "
                f"capacitance, at or past the {w * 1e12:.4g} ps there is: no current gives it (self-loading, as in UCB/EECS-2014-189, "
                "Eq. 3.14, p. 59). Fewer or smaller taps, a loop-unrolled first tap, or faster devices")
        c = (1 + k) * c_l / (1 - t_self / w)
        r = w / c
        return cls(gain / r, c_l, tuple(v / r for v in full), **d, window_s=w, k_reset=k)._from("g_m_s", "tap_full_scale_a")

    def _device(self) -> dict:
        return super()._device() | {"k_reset": self.k_reset}

    @property
    def node_c_f(self) -> float:
        """Each side's whole capacitance, F: the load, the summer's own drains and the reset switch."""
        return (1 + self.k_reset) * (self.c_l_f + self.self_load_f)

    @property
    def volts_per_amp(self) -> float:
        return self.window_s / self.node_c_f

    @property
    def response(self) -> SummerResponse:
        r = self.volts_per_amp
        return SummerResponse(0.0, 1, self.window_s, tuple(i * r for i in self.tap_full_scale_a), self.gain)

    def _noise(self, taps_v) -> dict:
        return summer_circuit_noise_v2(self.g_m_s, self.tap_currents_a(taps_v), self.node_c_f, window_s=self.window_s, gamma=self.gamma,
                                       tail_v_star_v=self.tail_v_star_v, temperature_k=self.temperature_k)

    def _own_values(self) -> tuple:
        return (("node_c_f", self.node_c_f, "F"),)

    def given(self) -> tuple:
        return tuple(n for n in super().given() if n != "node_c_f")
