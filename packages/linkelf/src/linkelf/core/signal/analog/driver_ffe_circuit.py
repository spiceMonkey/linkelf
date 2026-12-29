"""A Tx FFE in its driver from its circuit: the segmented voltage-mode driver, the shunt-branch voltage-mode driver and the current-mode
driver.

Their noise is :func:`linkelf.core.noise.devices.driver_ffe_noise_v2_per_hz` (a circuit's transfer in
:mod:`linkelf.core.signal`, its noise in :mod:`linkelf.core.noise`). What the taps do to the waveform is the system level's,
:mod:`linkelf.core.signal.ams.driver_ffe`; this module adds what the swing, the termination and the taps cost.

Reference, cited as [L] below (paraphrased, never copied; PDF pages): "Energy-Efficient Equalization Circuits for High-Speed Wireline
Links", UC Berkeley technical report UCB/EECS-2016-178 (2016), chapter 2 and appendix A: current-mode against voltage-mode signalling
(Eqs. 2.1 to 2.5, pp. 26-28), the conventional segmented driver (Eqs. 2.6, 2.9 to 2.12), the shunt-branch driver (Eqs. 2.22 to 2.24), the
pre-drivers' switched capacitance (Eq. 2.21, p. 34), their derivations (pp. 105-107).

**The output.** Differential, each output matched to its line R_t, the far end R_t a side. V_sig is the differential amplitude at the
receiver with the whole driver driving one way. With the weights c_k, sum abs(c_k) = 1, and symbols a in [-1, 1], the output is v(n) =
V_sig s(n), s(n) = sum_k c_k a(n - k): the system level's FIR. Every topology here keeps its output resistance at R_t whatever the taps.

**Segmented, voltage-mode** (:class:`SegmentedVoltageDriver`; [L]'s conventional driver). Each output is N segments in parallel, each an
inverter from a regulated supply V_drv in series with a resistor; each segment drives its own tap's data. A segment pulls up or down, so
a share (1 + s) / 2 of the output's conductance goes to V_drv and the rest to ground, their sum always 1 / R_t. Then

    V_drv = 2 V_sig,    I(s) = (V_drv / R_t) (1/2 - s^2 / 4),

[L] Eq. 2.6 with V_out / V_drv = s / 2: the segments that fight each other draw current, so de-emphasis costs power.

**Shunt-branch, voltage-mode** (:class:`ShuntBranchDriver`; [L]'s proposed driver). The segments whose taps cancel are taken off both
rails and put across the line instead: a share abs(s) of the conductance drives, the rest shunts the two outputs, again 1 / R_t in all:

    V_drv = 2 V_sig,    I(s) = (V_drv / (2 R_t)) abs(s) (1 - abs(s) / 2),

[L] Eq. 2.24: the current falls with the output. A third switch per segment loads the output and the pre-drivers.

The match is differential. The segmented driver's holds for each output on its own as well; the shunt's middle floats, so to a common-mode
signal the shunt-branch driver shows only the segments on the rails, R_t / abs(s), and what returns in common mode is not absorbed.

**A segment's switches.** Of an output's R_t a share x_s is resistor and 1 - x_s is switch, in triode, so each kind of switch has a width
W = (r_on W) / ((1 - x_s) R_t) an output, all segments together, whatever N. Every kind (pull-up, pull-down and, shunt-branch, the shunt,
one switch a side in series across the line, their middle a virtual ground) hangs its drain on the node between switch and resistor. With n_sw kinds the output's first moment is

    tau = R_t C_pad / 2 + n_sw (r_on W) (c_d / W) (1 + x_s) / 2,

R_t / 2 the match and the line in parallel; the pole is 1 / (2 pi tau). Neither N nor the width moves it: a pole asked past it is
refused.

**The power.** Static: V_DD times the mean of I(s) over the data, V_drv from a linear regulator off V_DD. Switched: (N C_logic + every
driver switch's gate) V_DD^2 f_b / 4, a node of random data charging once in four bits ([L] Eq. 2.21; its example, 31 segments of 10 fF at
10 Gb/s and 1.2 V, is 1.1 mW). C_logic, a segment's multiplexers and buffers, is given. A shunt's gate moves only in a segment whose taps
come to cancel: together the shunts' gates count as the share 2 E abs(abs(s_n) - abs(s_(n-1))) of theirs, which for two taps of NRZ is 2
abs(c_2), the cancelling segments, and 0 for an undivided driver.

**Current-mode** (:class:`CurrentModeFfeDriver`). A differential pair per tap steers its tail, I_k = abs(c_k) I_T, between two loads R_D =
R_t: I_T = 2 V_sig / R_t, constant whatever the taps and the data, so P = V_DD I_T, 2 V_DD V_sig / R_t ([L] Eq. 2.2), four times the
undivided voltage-mode driver's. Its pairs' gates swing by about sqrt(2) V* rather than the rail, and what drives them is not counted
(their load is a figure): compare the drivers' switching powers with that in mind. The main tap's pair is sized for I_T and each other tap's for ``tap_range`` of it, at V* read at
balance (g_m = I / V*), each hanging one drain C_dd = rho_dd g_m / w_T on each output:

    tau = (R_t / 2) (C_pad + (rho_dd / w_T) (I_T / V*) (1 + (n - 1) tap_range)).

**Headroom.** The voltage-mode drivers need V_drv at or below V_DD, and at or below the switches' rating where one is given. A steered
current-mode output falls to V_DD - 1.5 V_sig (its common mode I_T R_t / 2 = V_sig below the supply on an AC-coupled or differential
termination, and half the differential amplitude more); it must leave the tail its V* and the steered device, at the whole of its tail, its
sqrt(2) V* (the square law), or the pair leaves saturation and stops isolating the output: the driver is refused.

**The switches' figure.** One (r_on W) stands for every switch, at the gate drive the device table states it at (V_DD). A pull-up has less:
a PMOS between a low V_drv and ground only V_drv of it, an NMOS V_DD less its source's voltage. Give the figure at the drive the design
has; a larger one widens every switch, and with it the gates' power most of all.

**Left out.** The switches' nonlinearity over the output's swing and their mismatch (the termination's spread, in the library's entry); the
regulator's own current, noise and droop; the impedance-calibration loops; crowbar current; a fan-out chain before the driver's gates; the
transitions' edges (the transmitter's edge and each tap's skew and jitter stay the system level's). A PAM-4 driver splits its segments by
weight as well: its levels enter the mean current here, the split's extra segments do not.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise.devices import driver_ffe_noise_v2_per_hz
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.driver_ffe_contract import DriverFfeCircuit, DriverFfeLoading, DriverFfeResponse

__all__ = ["SegmentedVoltageDriver", "ShuntBranchDriver", "CurrentModeFfeDriver"]

#: the most combinations of symbols a mean over the data is taken over
_MAX_COMBINATIONS = 1 << 20


def _number(name: str, v, *, zero: bool = False, inf: bool = False) -> float:
    x = float(v)
    if math.isnan(x) or x < 0 or (x == 0 and not zero) or (math.isinf(x) and not inf):
        raise ValueError(f"{name} is {'0 or more' if zero else 'above 0'}, not {v!r}")
    return x


def _outputs(weights, levels) -> np.ndarray:
    """s = sum_k c_k a_k over every combination of independent symbols."""
    c = np.asarray(weights, dtype=float).ravel()
    c = c[c != 0]
    a = np.asarray(levels, dtype=float).ravel()
    if a.size ** c.size > _MAX_COMBINATIONS:
        raise ValueError(f"the mean over the data of {c.size} taps and {a.size} levels takes {a.size ** c.size} combinations, past "
                         f"{_MAX_COMBINATIONS}")
    return np.array([sum(x) for x in itertools.product(*(ck * a for ck in c))])


@dataclass(frozen=True)
class _DriverFfe(DriverFfeCircuit):
    """What the topologies share: a matched differential output and how a circuit is derived."""

    c_pad_f: float
    r_t_ohm: float
    v_dd_v: float
    n_taps: int = 1
    segments: int | None = None
    c_logic_f: float = 0.0
    temperature_k: float = 300.0
    #: set by :meth:`from_response` alone, so a copy with a value edited (``dataclasses.replace``) is a circuit given by its values
    derived: tuple = field(default=(), init=False, compare=False, repr=False, metadata={"spec": True})

    #: the device class of a device table (:class:`~linkelf.devices.DeviceTable`) its devices are read from
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword of :meth:`from_response` each gives
    TABLE_FIGURES = {}

    def __post_init__(self):
        put = lambda k, v: object.__setattr__(self, k, v)                                                      # noqa: E731
        put("c_pad_f", _number("c_pad_f", self.c_pad_f, zero=True))
        for k in ("r_t_ohm", "v_dd_v"):
            put(k, _number(k, getattr(self, k)))
        put("c_logic_f", _number("c_logic_f", self.c_logic_f, zero=True))
        put("temperature_k", _number("temperature_k", self.temperature_k, zero=True))
        for k in ("n_taps", "segments"):
            v = getattr(self, k)
            if k == "segments" and v is None:
                continue
            if isinstance(v, bool) or int(v) != v or int(v) < 1:
                raise ValueError(f"{k} is a whole number of 1 or more, not {v!r}")
            put(k, int(v))
        if self.c_logic_f and self.segments is None:
            raise ValueError("a segment's logic (c_logic_f) needs the number of segments")

    @classmethod
    def device_from_table(cls, table, device_class: str | None = None, *, temperature_k: float = 300.0) -> dict:
        """:meth:`from_response`'s device keywords from a device table: the figures :attr:`TABLE_FIGURES` names, of
        ``device_class`` (default :attr:`DEVICE_CLASS`), with ``temperature_k``.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> sorted(SegmentedVoltageDriver.device_from_table(load_device_table("example_finfet")))
        ['c_d_per_w', 'c_g_per_w', 'r_on_w', 'temperature_k', 'v_dd_v', 'v_max_v']
        """
        name = cls.DEVICE_CLASS if device_class is None else device_class
        return {k: table.value(name, f) for k, f in cls.TABLE_FIGURES.items()} | {"temperature_k": float(temperature_k)}

    @staticmethod
    def _asked(response: DriverFfeResponse, loading) -> tuple:
        if not isinstance(loading, DriverFfeLoading):
            raise ValueError(f"loading is a DriverFfeLoading, not {loading!r}")
        return _number("swing_v", response.swing_v), dict(c_pad_f=loading.c_pad_f, r_t_ohm=loading.r_t_ohm, n_taps=response.n_taps,
                                                          segments=response.segments)

    def _from(self, asked: DriverFfeResponse, *derived):
        """This circuit marked as derived from a response, ``derived`` its derived values; refused where its pole is below the one asked."""
        need = asked.pole_hz
        if need is not None and self.pole_hz < _number("pole_hz", need) * (1 - 1e-12):
            own = self._own_tau_s()
            raise UnrealizableResponse(
                f"the output is too slow: its pole is {self.pole_hz / 1e9:.4g} GHz, below the {float(need) / 1e9:.4g} GHz asked. The termination "
                f"fixes its resistance, so {(1 / (2 * math.pi * self.pole_hz) - own) * 1e12:.4g} ps is the pad's {self.c_pad_f * 1e15:.4g} fF and "
                f"{own * 1e12:.4g} ps the driver's own devices, which more current does not shorten: a smaller pad, or faster devices")
        object.__setattr__(self, "derived", derived)
        return self

    @property
    def loading(self) -> DriverFfeLoading:
        return DriverFfeLoading(self.c_pad_f, self.r_t_ohm)

    def with_response(self, response: DriverFfeResponse, loading: DriverFfeLoading | None = None):
        if not self.derived:
            return super().with_response(response, loading)
        return type(self).from_response(response, self.loading if loading is None else loading, **self._device())

    def _device(self) -> dict:
        raise NotImplementedError

    def _own_tau_s(self) -> float:
        raise NotImplementedError

    @property
    def swing_v(self) -> float:
        raise NotImplementedError

    @property
    def response(self) -> DriverFfeResponse:
        return DriverFfeResponse(self.swing_v, self.n_taps, self.segments, self.pole_hz)

    @property
    def pole_hz(self) -> float:
        """Its output node's pole, Hz: 1 / (2 pi tau), tau the first moment (module notes)."""
        return 1.0 / (2.0 * math.pi * (self.r_t_ohm * self.c_pad_f / 2.0 + self._own_tau_s()))

    @property
    def output_ohm(self) -> float:
        return self.r_t_ohm

    def check_weights(self, weights) -> None:
        """Refuse weights whose sizes do not add to 1: every segment, or the whole tail, drives (module notes).

        Raises
        ------
        ValueError
        """
        total = float(np.sum(np.abs(np.asarray(weights, dtype=float))))
        if not math.isclose(total, 1.0, rel_tol=1e-9):
            raise ValueError(f"the weights' sizes add to {total:.6g}, and a driver's circuit drives with all of it: normalize them to the peak "
                             "(normalize_peak=True, or segments)")

    @property
    def has_noise(self) -> bool:
        return self.temperature_k > 0

    def current_a(self, s) -> np.ndarray:
        """The current it draws from its supply while its output is ``s`` of its swing, A."""
        raise NotImplementedError

    def _gates_f(self, weights=(1.0,), levels=(-1.0, 1.0)) -> float:
        """Its switches' gates driven rail to rail, both outputs, F, each weighted by how often it moves against random data's."""
        return 0.0

    def power_w(self, weights=(1.0,), *, levels=(-1.0, 1.0), f_b_hz: float) -> dict:
        """``{"signal": ..., "switching": ...}``, W (module notes): V_DD times the mean current over the data, and the logic's and the
        driver's gates' charge (left out where the circuit counts neither).

        Raises
        ------
        ValueError
            Weights that do not fill the driver, or more combinations of symbols than a mean is taken over.
        """
        self.check_weights(weights)
        mean = float(np.mean(self.current_a(_outputs(weights, levels))))
        c = (self.segments or 0) * self.c_logic_f + self._gates_f(weights, levels)
        f_b = _number("f_b_hz", f_b_hz)
        return {"signal": self.v_dd_v * mean} | ({"switching": c * self.v_dd_v ** 2 * f_b / 4.0} if c else {})

    def given(self) -> tuple:
        return tuple(n for n, _, _ in self.values() if n not in self._computed and n not in self.derived)

    _computed = ("width_m", "c_own_f")


@dataclass(frozen=True)
class SegmentedVoltageDriver(_DriverFfe):
    """The segmented voltage-mode driver, a source-series-terminated one (module notes): every segment pulls its output up or down on its
    own tap's data.

    Parameters
    ----------
    c_pad_f : float
        Each output's pad, clamp and wiring, F.
    r_t_ohm : float
        The line and far-end termination a side, ohm.
    v_dd_v : float
        The supply V_drv's regulator, the logic and the pre-drivers run from, V.
    n_taps : int, default 1
    segments : int, optional
    c_logic_f : float, default 0
        A segment's logic and buffers, both outputs, F; it needs ``segments``.
    temperature_k : float, default 300
    v_drv_v : float
        V_drv, the segments' regulated supply, V (keyword, as all that follow).
    r_on_ohm, r_s_ohm : float
        Each output's switches' and resistors' resistance, all segments in parallel, ohm: they add to R_t.
    r_on_w : float
        A switch's triode resistance times its width, ohm m.
    c_d_per_w, c_g_per_w : float
        A switch's drain and gate capacitance per width, F/m.
    v_max_v : float, optional
        The switches' rated voltage.

    Raises
    ------
    ValueError
        A value out of its range, or resistances that do not match the line.
    UnrealizableResponse
        V_drv above the supply or the rating.

    Examples
    --------
    200 mV on 50 ohm and 100 fF, 15 segments, example devices: V_drv 0.4 V, a 58 GHz pole, 13.6 um of each
    switch an output, and 1.6 mW undivided (V_DD V_sig / (2 R_t)):

    >>> from linkelf.devices import load_device_table
    >>> dev = SegmentedVoltageDriver.device_from_table(load_device_table("example_finfet"))
    >>> d = SegmentedVoltageDriver.from_response(DriverFfeResponse(0.2, 2, 15), DriverFfeLoading(100e-15), **dev)
    >>> d.v_drv_v, round(d.pole_hz / 1e9, 1), round(d.width_m * 1e6, 2), round(d.power_w((1.0, 0.0), f_b_hz=10e9)["signal"] * 1e3, 3)
    (0.4, 58.3, 13.6, 1.6)
    """

    v_drv_v: float = field(kw_only=True)
    r_on_ohm: float = field(kw_only=True)
    r_s_ohm: float = field(kw_only=True)
    r_on_w: float = field(kw_only=True)
    c_d_per_w: float = field(kw_only=True)
    c_g_per_w: float = field(kw_only=True)
    v_max_v: float | None = field(default=None, kw_only=True)

    TABLE_FIGURES = {"v_dd_v": "v_dd", "r_on_w": "r_on_w", "c_d_per_w": "c_d_per_w", "c_g_per_w": "c_g_per_w", "v_max_v": "v_max"}
    #: the kinds of switch on each segment's inner node: the pull-up and the pull-down
    SWITCHES = 2

    def __post_init__(self):
        super().__post_init__()
        for k in ("v_drv_v", "r_on_ohm", "r_on_w"):
            object.__setattr__(self, k, _number(k, getattr(self, k)))
        for k in ("r_s_ohm", "c_d_per_w", "c_g_per_w"):
            object.__setattr__(self, k, _number(k, getattr(self, k), zero=True))
        if not math.isclose(self.r_on_ohm + self.r_s_ohm, self.r_t_ohm, rel_tol=1e-9):
            raise ValueError(f"the driver's {self.r_on_ohm + self.r_s_ohm:.6g} ohm an output does not match the line's {self.r_t_ohm:.6g} ohm")
        if self.v_drv_v > self.v_dd_v * (1 + 1e-12):
            raise UnrealizableResponse(f"the segments' supply V_drv = {self.v_drv_v:.4g} V, twice the matched amplitude, is above the "
                                       f"{self.v_dd_v:.4g} V supply it is regulated from: a smaller swing, or a higher supply")
        if self.v_max_v is not None and self.v_drv_v > _number("v_max_v", self.v_max_v) * (1 + 1e-12):
            raise UnrealizableResponse(f"the segments' supply V_drv = {self.v_drv_v:.4g} V is above the switches' rated {self.v_max_v:.4g} V")

    @classmethod
    def from_response(cls, response: DriverFfeResponse, loading: DriverFfeLoading, *, v_dd_v: float, r_on_w: float, c_d_per_w: float,
                      c_g_per_w: float, x_s: float = 0.5, v_max_v: float | None = None, c_logic_f: float = 0.0,
                      temperature_k: float = 300.0):
        """The matched driver that gives ``response.swing_v`` on ``loading`` (module notes).

        Parameters
        ----------
        response : DriverFfeResponse
        loading : DriverFfeLoading
        v_dd_v, r_on_w, c_d_per_w, c_g_per_w, v_max_v, c_logic_f, temperature_k
            As the class's.
        x_s : float, default 0.5
            The resistor's share of the termination, 0 to below 1: a larger one holds the termination better over the swing and the corners
            and needs wider switches.

        Raises
        ------
        UnrealizableResponse
            V_drv above the supply or the rating, or an output node slower than ``response.pole_hz``.
        ValueError
            A value out of its range.
        """
        swing, common = cls._asked(response, loading)
        x = float(x_s)
        if not 0.0 <= x < 1.0:
            raise ValueError(f"x_s, the resistor's share of the termination, is 0 to below 1, not {x_s!r}")
        r_t = _number("r_t_ohm", loading.r_t_ohm)
        return cls(**common, v_dd_v=v_dd_v, c_logic_f=c_logic_f, temperature_k=temperature_k, v_drv_v=2.0 * swing, r_on_ohm=(1 - x) * r_t,
                   r_s_ohm=x * r_t, r_on_w=r_on_w, c_d_per_w=c_d_per_w, c_g_per_w=c_g_per_w, v_max_v=v_max_v)._from(
                       response, "v_drv_v", "r_on_ohm", "r_s_ohm")

    def _device(self) -> dict:
        return {k: getattr(self, k) for k in ("v_dd_v", "r_on_w", "c_d_per_w", "c_g_per_w", "v_max_v", "c_logic_f", "temperature_k")} | {
            "x_s": self.r_s_ohm / self.r_t_ohm}

    @property
    def width_m(self) -> float:
        """Each kind of switch's width an output, all segments together, m."""
        return self.r_on_w / self.r_on_ohm

    @property
    def c_own_f(self) -> float:
        """Its switches' drains an output, F, between the switches and the resistors."""
        return self.SWITCHES * self.c_d_per_w * self.width_m

    def _own_tau_s(self) -> float:
        return self.c_own_f * self.r_on_ohm * (self.r_s_ohm + self.r_t_ohm) / (2.0 * self.r_t_ohm)

    def _gates_f(self, weights=(1.0,), levels=(-1.0, 1.0)) -> float:
        return 4 * self.c_g_per_w * self.width_m

    @property
    def swing_v(self) -> float:
        """The differential amplitude at the matched receiver, V: V_drv / 2."""
        return self.v_drv_v / 2.0

    def current_a(self, s) -> np.ndarray:
        """(V_drv / R_t) (1/2 - s^2 / 4), A ([L] Eq. 2.6)."""
        return self.v_drv_v / self.r_t_ohm * (0.5 - np.asarray(s, dtype=float) ** 2 / 4.0)

    def noise_v2_per_hz(self, weights=(1.0,)) -> float:
        """2 k T R_t: its termination's thermal noise through the match, whatever the weights
        (:func:`~linkelf.core.noise.devices.driver_ffe_noise_v2_per_hz`)."""
        return sum(driver_ffe_noise_v2_per_hz(self.r_t_ohm, temperature_k=self.temperature_k).values())

    def values(self) -> tuple:
        return (("v_drv_v", self.v_drv_v, "V"), ("r_on_ohm", self.r_on_ohm, "ohm"), ("r_s_ohm", self.r_s_ohm, "ohm"),
                ("width_m", self.width_m, "m"), ("c_own_f", self.c_own_f, "F"), ("c_pad_f", self.c_pad_f, "F"))


@dataclass(frozen=True)
class ShuntBranchDriver(SegmentedVoltageDriver):
    """The shunt-branch voltage-mode driver (module notes): the segments whose taps cancel are put across the line, not on the rails.

    Parameters
    ----------
    c_pad_f, r_t_ohm, v_dd_v, n_taps, segments, c_logic_f, temperature_k, v_drv_v, r_on_ohm, r_s_ohm, r_on_w, c_d_per_w, c_g_per_w, v_max_v
        As :class:`SegmentedVoltageDriver`'s.

    Raises
    ------
    ValueError
        As :class:`SegmentedVoltageDriver`'s.

    Examples
    --------
    A third of de-emphasis on random data: the shunt-branch driver draws about half the segmented driver's current:

    >>> from linkelf.devices import load_device_table
    >>> dev = ShuntBranchDriver.device_from_table(load_device_table("example_finfet"))
    >>> ask = DriverFfeResponse(0.2, 2, 15), DriverFfeLoading(100e-15)
    >>> [round(t.from_response(*ask, **dev).power_w((10 / 15, -5 / 15), f_b_hz=10e9)["signal"] * 1e3, 3)
    ...  for t in (SegmentedVoltageDriver, ShuntBranchDriver)]
    [2.311, 1.244]
    """

    #: the pull-up, the pull-down and the shunt
    SWITCHES = 3

    def _gates_f(self, weights=(1.0,), levels=(-1.0, 1.0)) -> float:
        a = np.asarray(levels, dtype=float).ravel()
        c = np.asarray(weights, dtype=float).ravel()
        if a.size ** (c.size + 1) > _MAX_COMBINATIONS:
            raise ValueError(f"the shunts' activity over {c.size} taps and {a.size} levels takes more than {_MAX_COMBINATIONS} combinations")
        x = np.array(list(itertools.product(a, repeat=c.size + 1)))                # a_n, a_(n-1), ..., one symbol past the taps
        moves = 2.0 * float(np.mean(np.abs(np.abs(x[:, :-1] @ c) - np.abs(x[:, 1:] @ c))))
        return super()._gates_f() + 2 * self.c_g_per_w * self.width_m * moves

    def current_a(self, s) -> np.ndarray:
        """(V_drv / (2 R_t)) abs(s) (1 - abs(s) / 2), A ([L] Eq. 2.24)."""
        u = np.abs(np.asarray(s, dtype=float))
        return self.v_drv_v / (2.0 * self.r_t_ohm) * u * (1.0 - u / 2.0)


@dataclass(frozen=True)
class CurrentModeFfeDriver(_DriverFfe):
    """The current-mode driver with a pair and a tail per tap (module notes).

    Parameters
    ----------
    c_pad_f, r_t_ohm, v_dd_v, n_taps, segments, c_logic_f, temperature_k
        As :class:`SegmentedVoltageDriver`'s.
    i_tail_a : float
        I_T, the taps' tails together, A (keyword, as all that follow).
    omega_t_rad_per_s : float, default ``math.inf``
        The pairs' transit frequency; infinite: no capacitance of their own.
    rho_dd, rho_gd : float, default 1 and 0
        C_dd / C_gg and C_gd / C_gg of the pairs' devices.
    gamma : float, default 2/3
        The tails' channel-noise coefficient, 4 k T gamma g_m.
    v_star_v, tail_v_star_v : float, default 0.2
        V* of the pairs at balance, which sizes them, and of the tail sources, which sets their noise.
    tap_range : float, default 0.5
        The largest weight a tap other than the main may take, which sizes its pair.

    Raises
    ------
    ValueError
        A value out of its range.
    UnrealizableResponse
        No headroom for the tails and the pairs (module notes).

    Examples
    --------
    200 mV on 50 ohm takes 8 mA whatever the taps:

    >>> d = CurrentModeFfeDriver.from_response(DriverFfeResponse(0.2, 2), DriverFfeLoading(100e-15), v_dd_v=0.8,
    ...                                        omega_t_rad_per_s=2 * math.pi * 250e9, rho_dd=0.5)
    >>> round(d.i_tail_a * 1e3, 9), round(d.power_w((0.75, -0.25), f_b_hz=10e9)["signal"] * 1e3, 9), round(d.pole_hz / 1e9, 1)
    (8.0, 6.4, 53.5)
    """

    i_tail_a: float = field(kw_only=True)
    omega_t_rad_per_s: float = field(default=math.inf, kw_only=True)
    rho_dd: float = field(default=1.0, kw_only=True)
    rho_gd: float = field(default=0.0, kw_only=True)
    gamma: float = field(default=2.0 / 3.0, kw_only=True)
    v_star_v: float = field(default=0.2, kw_only=True)
    tail_v_star_v: float = field(default=0.2, kw_only=True)
    tap_range: float = field(default=0.5, kw_only=True)

    TABLE_FIGURES = {"v_dd_v": "v_dd", "omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "rho_gd": "rho_gd", "gamma": "gamma_n"}
    _computed = ("g_m_main_s", "c_own_f", "input_load_f")

    def __post_init__(self):
        super().__post_init__()
        for k in ("i_tail_a", "rho_dd", "gamma", "v_star_v", "tail_v_star_v"):
            object.__setattr__(self, k, _number(k, getattr(self, k)))
        object.__setattr__(self, "omega_t_rad_per_s", _number("omega_t_rad_per_s", self.omega_t_rad_per_s, inf=True))
        object.__setattr__(self, "rho_gd", _number("rho_gd", self.rho_gd, zero=True))
        if not 0.0 < float(self.tap_range) <= 1.0:
            raise ValueError(f"tap_range is above 0 and at most 1, not {self.tap_range!r}")
        low, need = self.v_dd_v - 1.5 * self.swing_v, self.tail_v_star_v + math.sqrt(2.0) * self.v_star_v
        if low < need * (1 - 1e-12):
            raise UnrealizableResponse(
                f"the driver has no headroom: its steered output falls to {low:.4g} V, 1.5 times the {self.swing_v:.4g} V amplitude below the "
                f"{self.v_dd_v:.4g} V supply, and its tail and the steered device over it need {need:.4g} V to stay in saturation: a smaller swing or "
                "V*, or a higher supply")

    @classmethod
    def from_response(cls, response: DriverFfeResponse, loading: DriverFfeLoading, *, v_dd_v: float, c_logic_f: float = 0.0,
                      temperature_k: float = 300.0, **device) -> "CurrentModeFfeDriver":
        """The matched driver that gives ``response.swing_v`` on ``loading`` (module notes), ``device`` the class's other values.

        Raises
        ------
        UnrealizableResponse
            No headroom, or an output node slower than ``response.pole_hz``.
        ValueError
            A value out of its range.
        """
        swing, common = cls._asked(response, loading)
        if "i_tail_a" in device:
            raise TypeError("the tail current follows from the swing and the termination: give no i_tail_a")
        return cls(**common, v_dd_v=v_dd_v, c_logic_f=c_logic_f, temperature_k=temperature_k,
                   i_tail_a=2.0 * swing / _number("r_t_ohm", loading.r_t_ohm), **device)._from(response, "i_tail_a")

    def _device(self) -> dict:
        return {k: getattr(self, k) for k in ("v_dd_v", "c_logic_f", "temperature_k", "omega_t_rad_per_s", "rho_dd", "rho_gd", "gamma",
                                              "v_star_v", "tail_v_star_v", "tap_range")}

    @property
    def g_m_main_s(self) -> float:
        """The main tap's pair's transconductance at balance, S, sized for the whole tail."""
        return self.i_tail_a / self.v_star_v

    @property
    def c_own_f(self) -> float:
        """The taps' pairs' drains an output, F."""
        return self.rho_dd * self.g_m_main_s / self.omega_t_rad_per_s * (1.0 + (self.n_taps - 1) * self.tap_range)

    @property
    def input_load_f(self) -> float:
        """The main tap's pair's gate a side at balance, F, its gate-drain part seen through its gain."""
        return self.g_m_main_s / self.omega_t_rad_per_s * (1.0 + self.rho_gd * self.g_m_main_s * self.r_t_ohm / 2.0)

    def _own_tau_s(self) -> float:
        return self.r_t_ohm / 2.0 * self.c_own_f

    @property
    def swing_v(self) -> float:
        """The differential amplitude at the matched receiver, V: I_T R_t / 2."""
        return self.i_tail_a * self.r_t_ohm / 2.0

    def check_weights(self, weights) -> None:
        """As the voltage-mode drivers', and no tap but the main past ``tap_range``.

        Raises
        ------
        ValueError
        """
        super().check_weights(weights)
        others = np.sort(np.abs(np.asarray(weights, dtype=float)).ravel())[:-1]
        if others.size and others[-1] > self.tap_range * (1 + 1e-9):
            raise ValueError(f"a tap of {others[-1]:.4g} is past the {self.tap_range:.4g} of the tail its pair is sized for (tap_range)")

    def current_a(self, s) -> np.ndarray:
        """I_T, whatever the data, A."""
        return np.full(np.shape(np.asarray(s, dtype=float)), self.i_tail_a)

    def noise_v2_per_hz(self, weights=(1.0,)) -> float:
        """The loads' thermal noise and the steered tails' channel noise into R_t / 2
        (:func:`~linkelf.core.noise.devices.driver_ffe_noise_v2_per_hz`); the tails' sum is the whole tail's whatever the weights."""
        return sum(driver_ffe_noise_v2_per_hz(self.r_t_ohm, temperature_k=self.temperature_k, tail_a=self.i_tail_a, gamma=self.gamma,
                                              tail_v_star_v=self.tail_v_star_v).values())

    def values(self) -> tuple:
        return (("i_tail_a", self.i_tail_a, "A"), ("r_d_ohm", self.r_t_ohm, "ohm"), ("g_m_main_s", self.g_m_main_s, "S"),
                ("c_own_f", self.c_own_f, "F"), ("input_load_f", self.input_load_f, "F"), ("c_pad_f", self.c_pad_f, "F"))
