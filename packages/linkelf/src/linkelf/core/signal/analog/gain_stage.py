"""Gain stages from the receiver die's device figures, each topology by its own small-signal model.

The die's figures are plain numbers (:class:`DeviceFigures`; no process node), read from a device table's class by
:meth:`DeviceFigures.from_table` (:mod:`linkelf.devices`, the vocabulary's names): the devices' transit frequency
omega_T = g_m / C_gg, their drain-to-gate capacitance ratio gamma_cap = C_dd / C_gg, the share of the gate's capacitance that is
gate-to-drain, C_gd / C_gg (the Miller part), the channel noise coefficient gamma_noise, the intrinsic gain A_v0 = g_m r_o, V* =
2 I_D / g_m and the supply. A stage's system level is its gain A and pole omega_p driving the capacitance C_L of what follows it; its
devices follow in closed form by the method of a thesis on link design (UCB/EECS-2016-178, ch. 4, pp. 80-82),
applied to each topology's own small-signal model:

- :class:`CmlStage`, a resistively loaded differential pair, the thesis's Eqs. 4.2 to 4.8, each derived again: A omega_p = g_m /
  (C_L + C_dd), so g_m = A omega_p C_L / (1 - gamma_cap A omega_p / omega_T) (Eq. 4.4), refused at the exact limit gamma_cap A
  omega_p >= omega_T (a gain-bandwidth at or past omega_T / gamma_cap; the text's "exceeds omega_T" is looser); R_L from A = g_m
  (R_L || r_o) exactly, (A / g_m) / (1 - A / A_v0), refused at A >= A_v0 (Eq. 4.5's (A / g_m)(1 + A / A_v0) is its first order, 9 %
  apart at A / A_v0 = 0.3); P = g_m V* V_dd, its tail I_B = 2 I_D = g_m V* (Eq. 4.6); the input-referred noise (8 k T / g_m)
  (gamma_noise + 1 / A - 1 / A_v0) (Eq. 4.8: both halves referred differentially, 1 / (g_m R_L) = 1 / A - 1 / A_v0 exactly); its
  input per side C_gs + (1 + A) C_gd (the thesis writes C_gg, leaving out the Miller part A C_gd, 18 % of C_gg at A = 2 and
  C_gd / C_gg = 0.3; reported beside as ``c_in_thesis_f``). The thesis names the drain-to-gate ratio gamma and the noise coefficient alpha; here they are ``gamma_cap`` and
  ``gamma_noise``.
- :class:`InverterStage`, a self-biased CMOS inverter with no load resistor (the shunt-feedback core's; Patel et al., IEEE JSSC 2022,
  section II: an inverter gives twice the g_m for its current and self-biases at mid-rail in the loop): single-ended, g_m = g_mn +
  g_mp, its DC gain the devices' A_v0 (not free), so its pole is GBW / A_v0 with GBW = g_m / (C_L + C_dd) and the same g_m and refusal
  as Eq. 4.4; its input C_gs + (1 + A) C_gd (Miller), its output C_dd; both devices' channel noise, e_n^2 = 4 k T gamma_noise /
  g_m; one current through both devices, I = g_m V* / 4 at equal V*, so P = g_m V* V_dd / 4 (current reuse: a quarter of the pair's).
- :class:`LoadedInverterStage`, an inverter whose gain a load sets, A = g_m (r_o || R_L) below A_v0 (the transconductor of Patel et
  al.'s stages 2 and 3 into a shunt-feedback load, the Cherry-Hooper form): g_m by Eq. 4.4, R_L = (A / g_m) / (1 - A / A_v0) (the
  parallel form exactly), e_n^2 = (4 k T / g_m)(gamma_noise + 1 / A - 1 / A_v0) (Eq. 4.8 single-ended: the device's and the load's),
  P = g_m V* V_dd / 4, input and output as the inverter's.

Each stage gives its :class:`~linkelf.core.signal.analog.tia_circuit.OutputBuffer` (its gain, pole and noise) for a chain after a
TIA's loop. The compact forms leave out what the small-signal circuit adds beyond them: C_gd's feedforward zero (at g_m / C_gd,
beyond f_T) and, in a stage, the next stage's Miller capacitance as its gain moves; the block-level tests measure both against a
nodal solve of the device-level circuit.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from linkelf.core import constants
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse

__all__ = ["DeviceFigures", "GainStage", "InverterStage", "LoadedInverterStage", "CmlStage", "STAGE_TOPOLOGIES"]

@dataclass(frozen=True)
class DeviceFigures:
    """The receiver die's device figures (device parameters "extracted from process technology [...] as also a high
    level input to help us estimate the circuit noise").

    Parameters
    ----------
    f_t_hz : float
        omega_T / 2 pi, Hz.
    gamma_cap : float, default 0.5
        C_dd / C_gg, C_dd the drain's whole capacitance, C_gd within it (the g_m / I_D tables' convention, the thesis's Table 4.1:
        C_gg = C_gs + C_gd, C_dd = C_db + C_gd); at least ``c_gd_ratio``.
    c_gd_ratio : float, default 0.3
        C_gd / C_gg, the gate's capacitance to the drain (the Miller part).
    gamma_noise : float, default 1
        The channel noise coefficient.
    a_v0 : float, default 20
        g_m r_o.
    v_star_v : float, default 0.2
        V* = 2 I_D / g_m, V.
    vdd_v : float, default 0.9
    temperature_k : float, default 300

    Examples
    --------
    >>> d = DeviceFigures(300e9)
    >>> round(d.c_gg_f(30e-3) * 1e15, 4), round(d.c_gd_f(30e-3) * 1e15, 4), round(d.c_dd_f(30e-3) * 1e15, 4)
    (15.9155, 4.7746, 7.9577)
    """

    f_t_hz: float
    gamma_cap: float = 0.5
    c_gd_ratio: float = 0.3
    gamma_noise: float = 1.0
    a_v0: float = 20.0
    v_star_v: float = 0.2
    vdd_v: float = 0.9
    temperature_k: float = 300.0

    #: each field a device table gives, by the vocabulary's figure (:data:`~linkelf.devices.DEVICE_FIGURES`):
    #: ``f_t_hz`` is ``omega_T`` / 2 pi; V*, the supply and the temperature are the design's choices, not the table's
    TABLE_FIGURES = {"f_t_hz": "omega_T", "gamma_cap": "rho_dd", "c_gd_ratio": "rho_gd", "gamma_noise": "gamma_n", "a_v0": "a_v0"}

    @classmethod
    def from_table(cls, table, device_class: str = "core", *, v_star_v: float, vdd_v: float,
                   temperature_k: float = 300.0) -> "DeviceFigures":
        """A die's figures from a device table's class: ``omega_T`` (f_t_hz = omega_T / 2 pi), ``rho_dd``
        (gamma_cap), ``rho_gd`` (c_gd_ratio), ``gamma_n`` (gamma_noise) and ``a_v0`` (:attr:`TABLE_FIGURES`), at the design's bias
        ``v_star_v``, its chosen supply ``vdd_v`` and ``temperature_k``.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks, named with the table and the class.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> d = DeviceFigures.from_table(load_device_table("example_finfet"), v_star_v=0.2, vdd_v=0.9)
        >>> round(d.f_t_hz / 1e9, 6), d.gamma_cap, d.c_gd_ratio, d.gamma_noise, d.a_v0
        (250.0, 0.5, 0.3, 1.0, 15.0)
        """
        v = {k: table.value(device_class, f) for k, f in cls.TABLE_FIGURES.items()}
        return cls(v["f_t_hz"] / (2 * math.pi), gamma_cap=v["gamma_cap"], c_gd_ratio=v["c_gd_ratio"], gamma_noise=v["gamma_noise"],
                   a_v0=v["a_v0"], v_star_v=float(v_star_v), vdd_v=float(vdd_v), temperature_k=float(temperature_k))

    def __post_init__(self):
        for name in ("f_t_hz", "gamma_noise", "a_v0", "v_star_v", "vdd_v"):
            v = float(getattr(self, name))
            if not (math.isfinite(v) and v > 0):
                raise ValueError(f"a die's {name} is finite and above 0, not {v!r}")
        if not (float(self.gamma_cap) >= 0 and 0 <= float(self.c_gd_ratio) < 1 and float(self.temperature_k) >= 0):
            raise ValueError("a die's gamma_cap and temperature are 0 or more, its c_gd_ratio in [0, 1)")
        if float(self.gamma_cap) < float(self.c_gd_ratio):
            raise ValueError(f"a die's C_dd holds its C_gd, so gamma_cap = C_dd / C_gg is at least c_gd_ratio = C_gd / C_gg: "
                             f"{self.gamma_cap!r} < {self.c_gd_ratio!r}")

    @property
    def omega_t(self) -> float:
        return 2 * math.pi * float(self.f_t_hz)

    def c_gg_f(self, g_m_s: float) -> float:
        """C_gg = g_m / omega_T, F."""
        return float(g_m_s) / self.omega_t

    def c_gd_f(self, g_m_s: float) -> float:
        """C_gd = c_gd_ratio C_gg, F."""
        return float(self.c_gd_ratio) * self.c_gg_f(g_m_s)

    def c_gs_f(self, g_m_s: float) -> float:
        """C_gs = C_gg - C_gd, F."""
        return self.c_gg_f(g_m_s) - self.c_gd_f(g_m_s)

    def c_db_f(self, g_m_s: float) -> float:
        """C_dd - C_gd, the drain's capacitance to ground, F."""
        return self.c_dd_f(g_m_s) - self.c_gd_f(g_m_s)

    def c_dd_f(self, g_m_s: float) -> float:
        """C_dd = gamma_cap C_gg, F (Eq. 4.3)."""
        return float(self.gamma_cap) * self.c_gg_f(g_m_s)

    def g_m_for_gbw(self, gbw_hz: float, c_load_f: float) -> float:
        """g_m = 2 pi GBW C_L / (1 - gamma_cap GBW / f_T), S (Eq. 4.4 with GBW = A f_p).

        Raises
        ------
        UnrealizableResponse
            gamma_cap GBW at or past f_T.
        """
        x = float(self.gamma_cap) * float(gbw_hz) / float(self.f_t_hz)
        if x >= 1.0:
            raise UnrealizableResponse(f"a gain-bandwidth of {float(gbw_hz):.6g} Hz is at or past f_T / gamma_cap = "
                                       f"{float(self.f_t_hz) / max(float(self.gamma_cap), 1e-300):.6g} Hz: no device of the die gives "
                                       "it (Eq. 4.4)")
        return 2 * math.pi * float(gbw_hz) * float(c_load_f) / (1.0 - x)

    def gbw_hz(self, g_m_s: float, c_load_f: float) -> float:
        """g_m / (2 pi (C_L + C_dd)), Hz: what a device of ``g_m_s`` gives into ``c_load_f`` (Eq. 4.2)."""
        return float(g_m_s) / (2 * math.pi * (float(c_load_f) + self.c_dd_f(g_m_s)))

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``."""
        return tuple((n, float(getattr(self, n)), u) for n, u in (
            ("f_t_hz", "Hz"), ("gamma_cap", ""), ("c_gd_ratio", ""), ("gamma_noise", ""), ("a_v0", "V/V"), ("v_star_v", "V"),
            ("vdd_v", "V"), ("temperature_k", "K")))


@dataclass(frozen=True)
class GainStage:
    """A gain stage's system level and its devices from the die (module notes): built by :meth:`from_response`.

    Attributes
    ----------
    die : DeviceFigures
    gain : float
    pole_hz : float
    c_load_f : float
        What it drives, F.
    g_m_s : float
        Its transconductance, S (derived).
    """

    die: DeviceFigures
    gain: float
    pole_hz: float
    c_load_f: float
    g_m_s: float

    #: the noise's factor (8 k T for a pair referred differentially, 4 k T single-ended) and the current's share of g_m V*
    NOISE_FACTOR = 4.0
    CURRENT_SHARE = 0.25
    #: the device class of a device table its devices are read from: a stage on the core supply
    DEVICE_CLASS = "core"

    @classmethod
    def _check(cls, die, gain, pole_hz, c_load_f):
        if not isinstance(die, DeviceFigures):
            raise TypeError(f"a stage's die is a DeviceFigures, not {type(die).__name__}")
        if not (float(pole_hz) > 0 and float(c_load_f) > 0 and math.isfinite(float(pole_hz))):
            raise ValueError(f"a stage's pole and load are finite and above 0, not {pole_hz!r} and {c_load_f!r}")
        if not 0 < float(gain) < float(die.a_v0):
            raise UnrealizableResponse(f"a {cls.__name__}'s gain is above 0 and below A_v0 = {die.a_v0!r}, not {gain!r}")

    @classmethod
    def from_response(cls, die: DeviceFigures, gain: float, pole_hz: float, c_load_f: float) -> "GainStage":
        """The stage whose gain is ``gain`` and pole ``pole_hz`` into ``c_load_f``: g_m by Eq. 4.4.

        Raises
        ------
        UnrealizableResponse
            Its gain-bandwidth at or past f_T / gamma_cap, or a gain the topology cannot give.
        """
        cls._check(die, gain, pole_hz, c_load_f)
        return cls(die, float(gain), float(pole_hz), float(c_load_f), die.g_m_for_gbw(float(gain) * float(pole_hz), c_load_f))

    @property
    def gbw_hz(self) -> float:
        return float(self.gain) * float(self.pole_hz)

    @property
    def c_gg_f(self) -> float:
        return self.die.c_gg_f(self.g_m_s)

    @property
    def c_in_f(self) -> float:
        """The input's capacitance: C_gs + (1 + A) C_gd (Miller), F."""
        return self.die.c_gs_f(self.g_m_s) + (1.0 + float(self.gain)) * self.die.c_gd_f(self.g_m_s)

    @property
    def c_out_f(self) -> float:
        """C_dd, the drain's whole capacitance (C_gd within it): what the stage puts at its own output, F."""
        return self.die.c_dd_f(self.g_m_s)

    @property
    def r_out_ohm(self) -> float:
        """The output's resistance, A / g_m, ohm."""
        return float(self.gain) / self.g_m_s

    @property
    def r_load_ohm(self) -> float | None:
        """The load resistor, ohm; None with none."""
        return None

    @property
    def e_n_v_per_rthz(self) -> float:
        """sqrt((N k T / g_m)(gamma_noise + 1 / A - 1 / A_v0)), V/sqrt(Hz)."""
        d = self.die
        return math.sqrt(self.NOISE_FACTOR * constants.BOLTZMANN_J_PER_K * float(d.temperature_k) / self.g_m_s
                         * (float(d.gamma_noise) + 1.0 / float(self.gain) - 1.0 / float(d.a_v0)))

    @property
    def current_a(self) -> float:
        """The supply current, the topology's share of g_m V*, A."""
        return self.CURRENT_SHARE * self.g_m_s * float(self.die.v_star_v)

    @property
    def power_w(self) -> float:
        """I V_dd, W."""
        return self.current_a * float(self.die.vdd_v)

    def figures(self) -> tuple:
        """``((name, value, unit), ...)``."""
        out = [("gain", float(self.gain), "V/V"), ("pole_hz", float(self.pole_hz), "Hz"), ("c_load_f", float(self.c_load_f), "F"),
               ("g_m_s", self.g_m_s, "S"), ("c_in_f", self.c_in_f, "F"), ("c_out_f", self.c_out_f, "F"),
               ("e_n_v_per_rthz", self.e_n_v_per_rthz, "V/rtHz"), ("power_w", self.power_w, "W")]
        if self.r_load_ohm is not None:
            out.append(("r_load_ohm", self.r_load_ohm, "ohm"))
        return tuple(out)


@dataclass(frozen=True)
class InverterStage(GainStage):
    """A self-biased CMOS inverter, no load resistor (module notes): its gain the devices' A_v0, so it is built from its pole (or
    its gain-bandwidth) and its load alone.

    Examples
    --------
    >>> d = DeviceFigures(300e9, gamma_cap=0.5, c_gd_ratio=0.3, a_v0=20.0)
    >>> s = InverterStage.from_pole(d, 5e9, 10e-15)               # GBW 100 GHz: g_m = 2 pi 100 GHz 10 fF / (1 - 0.5 / 3)
    >>> round(s.g_m_s * 1e3, 4), s.gain, round(s.c_in_f * 1e15, 3), round(s.power_w * 1e3, 4)
    (7.5398, 20.0, 28.0, 0.3393)
    """

    @classmethod
    def from_pole(cls, die: DeviceFigures, pole_hz: float, c_load_f: float) -> "InverterStage":
        """The inverter of pole ``pole_hz`` into ``c_load_f``: its gain A_v0, g_m by Eq. 4.4 at GBW = A_v0 f_p."""
        if not (float(pole_hz) > 0 and float(c_load_f) > 0):
            raise ValueError("a stage's pole and load are above 0")
        a = float(die.a_v0)
        return cls(die, a, float(pole_hz), float(c_load_f), die.g_m_for_gbw(a * float(pole_hz), c_load_f))

    @classmethod
    def from_gm(cls, die: DeviceFigures, g_m_s: float, c_load_f: float) -> "InverterStage":
        """The inverter of ``g_m_s`` into ``c_load_f``: its pole g_m / (2 pi A_v0 (C_L + C_dd))."""
        return cls(die, float(die.a_v0), die.gbw_hz(g_m_s, c_load_f) / float(die.a_v0), float(c_load_f), float(g_m_s))

    @classmethod
    def from_response(cls, die, gain, pole_hz, c_load_f):
        """An inverter's gain is A_v0: ``gain`` must be it.

        Raises
        ------
        UnrealizableResponse
            Any other gain (a loaded inverter or a cascade gives it).
        """
        if not math.isclose(float(gain), float(die.a_v0), rel_tol=1e-9):
            raise UnrealizableResponse(f"an inverter with no load resistor has the devices' gain A_v0 = {die.a_v0!r}, not {gain!r}: "
                                       "a LoadedInverterStage sets a lower gain, a cascade a higher one")
        return cls.from_pole(die, pole_hz, c_load_f)


@dataclass(frozen=True)
class LoadedInverterStage(GainStage):
    """An inverter whose gain its load sets, A = g_m (r_o || R_L) (module notes).

    Examples
    --------
    >>> d = DeviceFigures(300e9, gamma_cap=0.5, c_gd_ratio=0.3, a_v0=20.0)
    >>> s = LoadedInverterStage.from_response(d, 2.0, 80e9, 20e-15)
    >>> round(s.g_m_s * 1e3, 4), round(s.r_load_ohm, 3), round(s.e_n_v_per_rthz * 1e9, 4)
    (27.4175, 81.051, 0.9361)
    """

    @property
    def r_load_ohm(self) -> float:
        """(A / g_m) / (1 - A / A_v0), ohm: A = g_m (r_o || R_L) exactly."""
        return float(self.gain) / self.g_m_s / (1.0 - float(self.gain) / float(self.die.a_v0))


@dataclass(frozen=True)
class CmlStage(GainStage):
    """A resistively loaded differential pair, the thesis's Eqs. 4.2 to 4.8 as written (module notes).

    Examples
    --------
    >>> d = DeviceFigures(300e9, gamma_cap=0.5, a_v0=20.0, v_star_v=0.2, vdd_v=0.9)
    >>> s = CmlStage.from_response(d, 2.0, 80e9, 20e-15)
    >>> round(s.r_load_ohm, 3), round(s.r_load_eq45_ohm, 3), round(s.power_w * 1e3, 4), round(s.e_n_v_per_rthz * 1e9, 4)
    (81.051, 80.241, 4.9352, 1.3238)
    """

    NOISE_FACTOR = 8.0
    CURRENT_SHARE = 1.0

    @property
    def c_in_thesis_f(self) -> float:
        """C_gg, the input as the thesis writes it, F: :attr:`c_in_f` adds the Miller part A C_gd that a nodal solve of the pair's
        half circuit shows (each output drives one gate, so this is per side)."""
        return self.c_gg_f

    @property
    def r_load_ohm(self) -> float:
        """(A / g_m) / (1 - A / A_v0), ohm: A = g_m (R_L || r_o) exactly. The thesis's Eq. 4.5, (A / g_m)(1 + A / A_v0), is its first
        order (9 % apart at A / A_v0 = 0.3, 25 % at 0.5); Eq. 4.8's noise, 1 / (g_m R_L) = 1 / A - 1 / A_v0, holds exactly with this
        one."""
        return float(self.gain) / self.g_m_s / (1.0 - float(self.gain) / float(self.die.a_v0))

    @property
    def r_load_eq45_ohm(self) -> float:
        """The thesis's Eq. 4.5 as printed, (A / g_m)(1 + A / A_v0), ohm: reported beside :attr:`r_load_ohm`."""
        return float(self.gain) / self.g_m_s * (1.0 + float(self.gain) / float(self.die.a_v0))


#: the stages a TIA's chain after its loop may take, by name
STAGE_TOPOLOGIES = {"loaded_inverter": LoadedInverterStage, "cml": CmlStage}
