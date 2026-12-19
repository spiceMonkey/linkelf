"""ESD networks from their pad's specification (the contract
:class:`~linkelf.core.signal.analog.esd_contract.EsdCircuit`): the clamp alone, a series coil, a bridged T-coil and a distributed
clamp, each its circuit in closed form from the specification and the response target, its two-port exact.

Each circuit is one leg's, port 1 the pad's side and port 2 the core's terminal (the contract's notes).

- :class:`LumpedEsd`: the clamp and the pad as one capacitance at the pad's node, c_esd + c_pad, no coil. Its two-port is computed as
  :class:`~linkelf.blocks.network.ShuntAdmittance` computes a capacitance per leg, so it is that part to the bit.
- :class:`SeriesPeakingEsd`: the clamp and the pad at the pad's node, a coil in series to the core's terminal. With a current into the
  pad and the termination R at the far end, the current into R is 1 / (1 + s R C_A + s^2 L C_A), C_A = c_esd + c_pad, a second-order
  response of damping zeta = (R / 2) sqrt(C_A / L): L = R^2 C_A / (4 zeta^2). Its bandwidth is 2 zeta x(zeta) / (R C_A), x(zeta) the
  -3 dB frequency of a second-order low pass over its natural frequency (1.36 times the clamp's own at zeta = sqrt(3) / 2, 1.41 at
  1 / sqrt(2)).
- :class:`BridgedTCoilEsd`: two coupled coils L1 and L2 (coupling k, mutual inductance M = k sqrt(L1 L2)) from the pad (A) to the
  core's terminal (B), the clamp at their centre tap (X), a bridging capacitance C_B from A to B. With C_L at X and R at B, the
  input impedance at A is R at every frequency when L1 = L2 = (C_L R^2 / 4)(1 + 1 / (4 zeta^2)), k = (4 zeta^2 - 1) / (4 zeta^2 + 1)
  and C_B = C_L / (16 zeta^2), zeta the damping of V_X / I_in = R / ((R C_L)^2 s^2 / (16 zeta^2) + R C_L s / 2 + 1) (S. Galal and
  B. Razavi, "Broadband ESD protection circuits in CMOS technology", IEEE JSSC 38(12), 2003, Equations (2) to (4) and (8); B. Razavi,
  "The bridged T-coil", IEEE Solid-State Circuits Magazine, Fall 2015). Its bandwidth is 4 zeta x(zeta) / (R C_L): 2.72 times the
  clamp's own at zeta = sqrt(3) / 2 (k = 1/2, a uniform group delay), 2.83 at 1 / sqrt(2). The total inductance L1 + L2 + 2 M is
  R^2 C_L. C_L is the clamp's capacitance with the core's (the core sits at the centre tap in Galal and Razavi's input and output
  circuits); the network itself holds the clamp at X and the pad at A, the core keeping its own. The pad's capacitance at A is not
  compensated (Galal and Razavi place their pads in series with the coils; an asymmetric T-coil that absorbs a capacitance at A or B,
  M. Kossel et al., IEEE JSSC 43(12), 2008, has no closed form and is not built).
- :class:`DistributedEsd`: the clamp split into N equal parts along a line of N series coils, each section a coil L_n then a shunt
  c_n = c_esd / N, the pad at the start; L_n = R^2 c_n, so each section's image impedance is R at low frequency (B. Kleveland et
  al., "Distributed ESD protection for high-speed integrated circuits", IEEE EDL 21(8), 2000), its delay R c_esd and its Bragg
  frequency N / (pi R c_esd).

**The coils' loss.** A coil's series resistance follows from a quality factor Q at a frequency f_Q given as device values:
R = 2 pi f_Q L / Q, held at every frequency. Galal and Razavi show that equal resistances in L1 and L2 leave the midband signal at
the centre tap unchanged with a source of R. Q = inf (the default) is lossless.

**What is not modelled**: a coil's capacitance between its turns (taken in C_B, which a layout realizes with its turns' own), its
self-resonance and skin effect, a clamp's series resistance and its nonlinearity, and the clamp's own conduction (the networks are
small-signal, the clamp off).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.signal.analog.circuit_contract import FreeVariable, UnrealizableResponse, check_values
from linkelf.core.signal.analog.esd_contract import (EsdCircuit, EsdLoading, EsdResponse, _check_loading)
from linkelf.core.signal.analog.network import parallel_rlc_admittance
from linkelf.core.signal.analog.sparams import S2p, shunt_admittance_s2p

__all__ = ["LumpedEsd", "SeriesPeakingEsd", "BridgedTCoilEsd", "DistributedEsd", "ESD_TOPOLOGIES", "low_pass_bandwidth_ratio",
           "bridged_t_abcd"]


def low_pass_bandwidth_ratio(damping: float) -> float:
    """x(zeta): a second-order low pass's -3 dB frequency over its natural frequency, sqrt(1 - 2 zeta^2 + sqrt((1 - 2 zeta^2)^2 + 1)).

    Examples
    --------
    >>> round(low_pass_bandwidth_ratio(2 ** -0.5), 12), round(low_pass_bandwidth_ratio(3 ** 0.5 / 2), 4)
    (1.0, 0.7862)
    """
    u = 1.0 - 2.0 * float(damping) ** 2
    return math.sqrt(u + math.sqrt(u * u + 1.0))


def _scaled(x, k) -> np.ndarray:
    """``k`` times a complex array, by parts (as :class:`~linkelf.blocks.network.ShuntAdmittance` scales a leg's admittance)."""
    return k * x.real + 1j * (k * x.imag)


def _coil_r(l_h: float, q: float, f_q_hz: float | None) -> float:
    """A coil's series resistance from its Q at f_Q, 2 pi f_Q L / Q; 0 for Q = inf."""
    if math.isinf(q):
        return 0.0
    return 2 * math.pi * float(f_q_hz) * float(l_h) / float(q)


def _check_coil(device: dict, name: str) -> tuple:
    """``(coil_q, coil_q_f_hz)`` of ``device``, checked; the device values a coil-bearing topology takes are these two only."""
    extra = sorted(set(device) - {"coil_q", "coil_q_f_hz"})
    if extra:
        raise TypeError(f"a {name} takes the device values coil_q and coil_q_f_hz, not {', '.join(extra)}")
    q = float(device.get("coil_q", math.inf))
    f_q = device.get("coil_q_f_hz")
    if not q > 0:
        raise UnrealizableResponse(f"a {name}'s coil Q is above 0 (inf: lossless), not {q!r}")
    if not math.isinf(q) and (f_q is None or not 0 < float(f_q) < math.inf):
        raise UnrealizableResponse(f"a {name}'s coil Q is stated at a frequency: give coil_q_f_hz above 0 with coil_q {q!r}")
    return q, (None if f_q is None else float(f_q))


def _bound(bounds, name: str, low: float, high: float, source: str) -> tuple:
    """``(low, high, source)`` of ``name`` from ``bounds`` (a mapping of name to ``(low, high)`` or ``(low, high, source)``), else the
    defaults given."""
    b = (bounds or {}).get(name)
    if b is None:
        return float(low), float(high), source
    return float(b[0]), float(b[1]), (str(b[2]) if len(b) > 2 else "given")


def _coil_reasons(name: str, l_total_h: float, limits) -> tuple:
    l_max = (limits or {}).get("coil_l_max_h")
    if l_max is not None and l_total_h > float(l_max) * (1 + 1e-12):
        return (f"the {name}'s coils total {l_total_h * 1e12:.6g} pH, above the {float(l_max) * 1e12:.6g} pH a coil of its area "
                "gives",)
    return ()


#: the damping's default bounds, a T-coil's coupling from 0.18 to 0.6 (Galal and Razavi 2003 design at k = 0.5)
DAMPING_BOUNDS = (0.6, 1.0)


def _mul(x, y) -> tuple:
    """The product of two ABCD matrices, each ``(A, B, C, D)``."""
    a1, b1, c1, d1 = x
    a2, b2, c2, d2 = y
    return a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2


def _shunt(y) -> tuple:
    ones, zeros = np.ones_like(y), np.zeros_like(y)
    return ones, zeros, y, ones


def _series(z) -> tuple:
    ones, zeros = np.ones_like(z), np.zeros_like(z)
    return ones, z, zeros, ones


def bridged_t_abcd(f_hz, l1_h: float, l2_h: float, k: float, c_b_f: float, c_x_f: float, r1_ohm: float = 0.0,
                   r2_ohm: float = 0.0) -> tuple:
    """A bridged T-coil's ABCD, port 1 at the coil L1's end (A), port 2 at L2's (B), ``c_x_f`` from the centre tap (X) to ground, the
    bridge ``c_b_f`` from A to B: ``(A, B, C, D)``, finite at DC.

    The coupled coils are their equivalent T, L1 + M from A, L2 + M from B and -M in the centre branch with C_X (M = k sqrt(L1 L2),
    the coils aiding from A to B); the T's chain matrix is A_T = 1 + Z_a Y_c, B_T = Z_a + Z_b + Z_a Z_b Y_c, C_T = Y_c,
    D_T = 1 + Z_b Y_c with Z_a = R1 + s (L1 + M), Z_b = R2 + s (L2 + M), Y_c = s C_X / (1 - s^2 M C_X); the bridge's admittance y_b in
    parallel adds y_b [[1, -1], [-1, 1]] to its Y matrix, which in chain form is, with n = 1 + y_b B_T, A = (A_T + y_b B_T) / n,
    B = B_T / n, C = (C_T + y_b (A_T + D_T - 2)) / n, D = (D_T + y_b B_T) / n.

    Examples
    --------
    At DC the coils are a short, the capacitances open: a through, the coils' resistance in series.

    >>> a, b, c, d = bridged_t_abcd(np.array([0.0]), 1e-9, 1e-9, 0.5, 1e-13, 1.2e-12, 2.0, 3.0)
    >>> complex(a[0]), complex(b[0]), complex(c[0]), complex(d[0])
    ((1+0j), (5+0j), 0j, (1+0j))
    """
    s = 2j * np.pi * np.asarray(f_hz, dtype=float)
    m = float(k) * math.sqrt(float(l1_h) * float(l2_h))
    za = float(r1_ohm) + s * (float(l1_h) + m)
    zb = float(r2_ohm) + s * (float(l2_h) + m)
    yc = s * float(c_x_f) / (1.0 - s * s * m * float(c_x_f))
    a_t, b_t, c_t, d_t = 1.0 + za * yc, za + zb + za * zb * yc, yc, 1.0 + zb * yc
    yb = s * float(c_b_f)
    n = 1.0 + yb * b_t
    return (a_t + yb * b_t) / n, b_t / n, (c_t + yb * (a_t + d_t - 2.0)) / n, (d_t + yb * b_t) / n


# ---------------------------------------------------------------------------------------------------------------------- the clamp


@dataclass(frozen=True)
class LumpedEsd(EsdCircuit):
    """The clamp and the pad as one capacitance at the pad's node, c_esd + c_pad (module notes): no coil, nothing to design.

    Examples
    --------
    >>> from linkelf.core.signal.analog.esd_contract import EsdLoading, EsdResponse
    >>> c = LumpedEsd.from_response(EsdResponse(), EsdLoading(40e-15, 50.0, c_pad_f=10e-15))
    >>> round(c.c_f * 1e15, 6), c.bandwidth_extension()
    (50.0, 1.0)
    """

    loading: EsdLoading
    response: EsdResponse = EsdResponse()

    @classmethod
    def from_response(cls, response: EsdResponse, loading: EsdLoading, **device) -> "LumpedEsd":
        if device:
            raise TypeError(f"a lumped clamp takes no device values, not {', '.join(sorted(device))}")
        _check_loading(loading, "lumped clamp")
        return cls(EsdLoading(*loading), EsdResponse(*response))

    @property
    def c_f(self) -> float:
        """c_esd + c_pad, F."""
        return float(self.loading.c_esd_f) + float(self.loading.c_pad_f)

    @property
    def shunt_capacitance_f(self) -> float:
        return self.c_f

    @property
    def lumped_capacitance_f(self) -> float:
        return self.c_f

    def abcd(self, f_hz) -> tuple:
        return _shunt(2j * np.pi * np.asarray(f_hz, dtype=float) * self.c_f)

    def two_port(self, f_hz, z0_ohm: float) -> S2p:
        """As :class:`~linkelf.blocks.network.ShuntAdmittance` gives a capacitance per leg, to the bit (module notes)."""
        f = np.asarray(f_hz, dtype=float)
        return shunt_admittance_s2p(_scaled(parallel_rlc_admittance(f, np.inf, np.inf, self.c_f), 0.5), 2 * float(z0_ohm))

    def values(self) -> tuple:
        return (("c_f", self.c_f, "F"),)

    def bandwidth_extension(self) -> float:
        return 1.0


# ---------------------------------------------------------------------------------------------------------------------- the series coil


@dataclass(frozen=True)
class SeriesPeakingEsd(EsdCircuit):
    """The clamp and the pad at the pad's node, a coil in series to the core's terminal (module notes): L = R^2 C_A / (4 zeta^2).

    Examples
    --------
    >>> from linkelf.core.signal.analog.esd_contract import EsdLoading, EsdResponse
    >>> c = SeriesPeakingEsd.from_response(EsdResponse(), EsdLoading(40e-15, 50.0, c_pad_f=10e-15))
    >>> round(c.l_h * 1e12, 6), round(c.bandwidth_extension(), 4)
    (41.666667, 1.3617)
    """

    loading: EsdLoading
    response: EsdResponse
    l_h: float
    r_ohm: float = 0.0
    coil_q: float = math.inf
    coil_q_f_hz: float | None = None

    @classmethod
    def from_response(cls, response: EsdResponse, loading: EsdLoading, **device) -> "SeriesPeakingEsd":
        name = "series coil"
        _check_loading(loading, name)
        q, f_q = _check_coil(device, name)
        zeta = float(response.damping)
        if not 0.0 < zeta < math.inf:
            raise UnrealizableResponse(f"a {name}'s damping is above 0 and finite, not {zeta!r}")
        c_a = float(loading.c_esd_f) + float(loading.c_pad_f)
        if not c_a > 0:
            raise UnrealizableResponse(f"a {name} peaks the capacitance at the pad's node, the clamp's and the pad's: above 0, not "
                                       f"{c_a!r} F")
        r = float(loading.termination_ohm)
        l_h = r * r * c_a / (4.0 * zeta * zeta)
        return cls(EsdLoading(*loading), EsdResponse(*response), l_h, _coil_r(l_h, q, f_q), q, f_q)

    @property
    def c_a_f(self) -> float:
        """C_A = c_esd + c_pad, the pad's node, F."""
        return float(self.loading.c_esd_f) + float(self.loading.c_pad_f)

    @property
    def shunt_capacitance_f(self) -> float:
        return self.c_a_f

    def abcd(self, f_hz) -> tuple:
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        return _mul(_shunt(s * self.c_a_f), _series(self.r_ohm + s * self.l_h))

    def values(self) -> tuple:
        return (("l_h", self.l_h, "H"), ("r_ohm", self.r_ohm, "ohm"), ("c_a_f", self.c_a_f, "F"), ("coil_q", self.coil_q, ""),
                ("coil_q_f_hz", math.nan if self.coil_q_f_hz is None else self.coil_q_f_hz, "Hz"))

    def derived(self) -> tuple:
        return ("l_h", "r_ohm", "c_a_f")

    def bandwidth_extension(self) -> float:
        zeta = float(self.response.damping)
        return 2.0 * zeta * low_pass_bandwidth_ratio(zeta)

    def free_variables(self, bounds=None) -> tuple:
        lo, hi, src = _bound(bounds, "damping", 0.35, 1.2, "the series coil's own range (its L from 0.17 to 2 times R^2 C_A)")
        return (FreeVariable("damping", float(self.response.damping), lo, hi, "", src),)

    def realize(self, values=None) -> "SeriesPeakingEsd":
        v = check_values(self.free_variables({"damping": (0.0, math.inf)}), values)
        if not v:
            return self
        return type(self).from_response(self.response._replace(damping=v["damping"]), self.loading, coil_q=self.coil_q,
                                        **({} if self.coil_q_f_hz is None else {"coil_q_f_hz": self.coil_q_f_hz}))

    def check(self, limits=None) -> tuple:
        return _coil_reasons("series coil", self.l_h, limits)


# ---------------------------------------------------------------------------------------------------------------------- the bridged T-coil


@dataclass(frozen=True)
class BridgedTCoilEsd(EsdCircuit):
    """A symmetric bridged T-coil, the clamp at its centre tap (module notes): L1 = L2 = (C_L R^2 / 4)(1 + 1 / (4 zeta^2)),
    k = (4 zeta^2 - 1) / (4 zeta^2 + 1), C_B = C_L / (16 zeta^2), C_L = c_esd + c_core.

    Z_in = R at every frequency holds with the whole C_L at the centre tap and R alone at port 2. Where the core is at port 2,
    with its capacitance beside R there, Z_in departs from R. A design against an amplifier's input takes R and C_L as design
    inputs (:meth:`free_variables`), not as the amplifier's R_in and C_in. For example, the micro-ring design's receive T-coils at
    their co-designed sizes depart by 12 % (2.5D) and 33 % (3D) up to 60 GHz with the core's capacitance at port 2, and their
    r_design is 27.2 and 392.5 ohm against the TIA's 22.7 and 90.4 ohm. The group's solve picks R and C_L for the least noise,
    which compensates.

    Examples
    --------
    Galal and Razavi's example (C_L 1.2 pF, R 50 ohm, a uniform group delay): 1 nH each, k = 1/2, C_B 100 fF, and an input that is
    50 ohm at every frequency:

    >>> from linkelf.core.signal.analog.esd_contract import EsdLoading, EsdResponse
    >>> c = BridgedTCoilEsd.from_response(EsdResponse(), EsdLoading(1.2e-12, 50.0))
    >>> round(c.l1_h * 1e9, 9), round(c.k, 12), round(c.c_b_f * 1e15, 9), round(c.bandwidth_extension(), 3)
    (1.0, 0.5, 100.0, 2.723)
    >>> z = c.input_impedance(np.array([1e9, 10e9, 50e9]))
    >>> bool(np.allclose(z, 50.0, rtol=1e-12))
    True
    """

    loading: EsdLoading
    response: EsdResponse
    l1_h: float
    l2_h: float
    k: float
    c_b_f: float
    r1_ohm: float = 0.0
    r2_ohm: float = 0.0
    coil_q: float = math.inf
    coil_q_f_hz: float | None = None

    @classmethod
    def from_response(cls, response: EsdResponse, loading: EsdLoading, **device) -> "BridgedTCoilEsd":
        name = "bridged T-coil"
        _check_loading(loading, name)
        q, f_q = _check_coil(device, name)
        zeta = float(response.damping)
        if not 0.5 < zeta < math.inf:
            raise UnrealizableResponse(f"a {name}'s coupling k = (4 zeta^2 - 1) / (4 zeta^2 + 1) is above 0 only for a damping above "
                                       f"1/2, not {zeta!r} (coupled coils that oppose give no constant resistance)")
        c_l = float(loading.c_esd_f) + float(loading.c_core_f)
        if not c_l > 0:
            raise UnrealizableResponse(f"a {name} compensates the capacitance at its centre tap, the clamp's with the core's: above "
                                       f"0, not {c_l!r} F")
        r = float(loading.termination_ohm)
        z2 = 4.0 * zeta * zeta
        l_h = c_l * r * r / 4.0 * (1.0 + 1.0 / z2)
        k = (z2 - 1.0) / (z2 + 1.0)
        c_b = c_l / (4.0 * z2)
        r_coil = _coil_r(l_h, q, f_q)
        return cls(EsdLoading(*loading), EsdResponse(*response), l_h, l_h, k, c_b, r_coil, r_coil, q, f_q)

    @property
    def m_h(self) -> float:
        """M = k sqrt(L1 L2), H."""
        return float(self.k) * math.sqrt(float(self.l1_h) * float(self.l2_h))

    @property
    def c_x_f(self) -> float:
        """The clamp at the centre tap, F (the core keeps its own)."""
        return float(self.loading.c_esd_f)

    @property
    def shunt_capacitance_f(self) -> float:
        return float(self.loading.c_esd_f) + float(self.loading.c_pad_f)

    def abcd(self, f_hz) -> tuple:
        f = np.asarray(f_hz, dtype=float)
        t = bridged_t_abcd(f, self.l1_h, self.l2_h, self.k, self.c_b_f, self.c_x_f, self.r1_ohm, self.r2_ohm)
        if float(self.loading.c_pad_f) == 0.0:
            return t
        return _mul(_shunt(2j * np.pi * f * float(self.loading.c_pad_f)), t)

    def values(self) -> tuple:
        return (("l1_h", float(self.l1_h), "H"), ("l2_h", float(self.l2_h), "H"), ("k", float(self.k), ""), ("m_h", self.m_h, "H"),
                ("c_b_f", float(self.c_b_f), "F"), ("l_total_h", float(self.l1_h) + float(self.l2_h) + 2 * self.m_h, "H"),
                ("r1_ohm", float(self.r1_ohm), "ohm"), ("r2_ohm", float(self.r2_ohm), "ohm"), ("c_x_f", self.c_x_f, "F"),
                ("coil_q", float(self.coil_q), ""), ("coil_q_f_hz", math.nan if self.coil_q_f_hz is None else self.coil_q_f_hz, "Hz"))

    def derived(self) -> tuple:
        return ("l1_h", "l2_h", "k", "m_h", "c_b_f", "l_total_h", "r1_ohm", "r2_ohm", "c_x_f")

    def bandwidth_extension(self) -> float:
        zeta = float(self.response.damping)
        return 4.0 * zeta * low_pass_bandwidth_ratio(zeta)

    @property
    def c_design_f(self) -> float:
        """The capacitance the closed form compensates, C_L = c_esd + c_core, F."""
        return float(self.loading.c_esd_f) + float(self.loading.c_core_f)

    def free_variables(self, bounds=None) -> tuple:
        """The closed form's three design inputs: its damping, the capacitance it compensates and the resistance it
        is designed against, which fix L1 = L2, k and C_B; the clamp at its centre tap is the specification's, never free. The
        last two are the closed form's inputs, not the core's R_in and C_in (the class's notes)."""
        c_esd, r = float(self.loading.c_esd_f), float(self.loading.termination_ohm)
        z = _bound(bounds, "damping", *DAMPING_BOUNDS, "Galal and Razavi 2003: k from 0.18 to 0.6")
        c = _bound(bounds, "c_design_f", c_esd, c_esd + 2.0 * max(float(self.loading.c_core_f), c_esd),
                   "the clamp alone to the clamp with twice the core's capacitance")
        rr = _bound(bounds, "r_design_ohm", r / 4.0, 4.0 * r, "a quarter to four times the termination")
        return (FreeVariable("damping", float(self.response.damping), z[0], z[1], "", z[2]),
                FreeVariable("c_design_f", self.c_design_f, c[0], c[1], "F", c[2]),
                FreeVariable("r_design_ohm", r, rr[0], rr[1], "ohm", rr[2]))

    def realize(self, values=None) -> "BridgedTCoilEsd":
        v = check_values(self.free_variables({k: (0.0, math.inf) for k in ("damping", "c_design_f", "r_design_ohm")}), values)
        if not v:
            return self
        c_esd = float(self.loading.c_esd_f)
        c_l = v.get("c_design_f", self.c_design_f)
        if c_l < c_esd * (1 - 1e-12):
            raise UnrealizableResponse(f"a bridged T-coil compensates its clamp at least: c_design_f {c_l!r} F below the clamp's "
                                       f"{c_esd!r} F")
        loading = self.loading._replace(termination_ohm=v.get("r_design_ohm", float(self.loading.termination_ohm)),
                                        c_core_f=max(c_l - c_esd, 0.0))
        out = type(self).from_response(self.response._replace(damping=v.get("damping", float(self.response.damping))), loading,
                                       coil_q=self.coil_q, **({} if self.coil_q_f_hz is None else {"coil_q_f_hz": self.coil_q_f_hz}))
        return out

    def check(self, limits=None) -> tuple:
        return _coil_reasons("bridged T-coil", float(self.l1_h) + float(self.l2_h) + 2 * self.m_h, limits)

    def centre_tap_transfer(self, f_hz) -> np.ndarray:
        """V_X / I_in of the closed form, R / ((R C_L)^2 s^2 / (16 zeta^2) + R C_L s / 2 + 1), ohm: the design's response (Galal and
        Razavi's Equation (8)), with C_L at X and R at B."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        r = float(self.loading.termination_ohm)
        rc = r * (float(self.loading.c_esd_f) + float(self.loading.c_core_f))
        zeta = float(self.response.damping)
        return r / (rc * rc * s * s / (16.0 * zeta * zeta) + rc * s / 2.0 + 1.0)


# ---------------------------------------------------------------------------------------------------------------------- distributed


@dataclass(frozen=True)
class DistributedEsd(EsdCircuit):
    """The clamp split into N parts along N series coils (module notes): each section L_n then c_n = c_esd / N, L_n = R^2 c_n.

    Examples
    --------
    >>> from linkelf.core.signal.analog.esd_contract import EsdLoading, EsdResponse
    >>> c = DistributedEsd.from_response(EsdResponse(sections=4), EsdLoading(40e-15, 50.0))
    >>> round(c.l_section_h * 1e12, 6), round(c.bragg_hz / 1e9, 3), round(c.delay_s * 1e12, 6)
    (25.0, 636.62, 2.0)
    """

    loading: EsdLoading
    response: EsdResponse
    sections: int
    l_section_h: float
    r_section_ohm: float = 0.0
    coil_q: float = math.inf
    coil_q_f_hz: float | None = None

    @classmethod
    def from_response(cls, response: EsdResponse, loading: EsdLoading, **device) -> "DistributedEsd":
        name = "distributed clamp"
        _check_loading(loading, name)
        q, f_q = _check_coil(device, name)
        n = response.sections
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 1:
            raise UnrealizableResponse(f"a {name} has a whole number of sections, 1 or more, not {n!r}")
        c_n = float(loading.c_esd_f) / int(n)
        if not c_n > 0:
            raise UnrealizableResponse(f"a {name} splits the clamp's capacitance: above 0, not {float(loading.c_esd_f)!r} F")
        r = float(loading.termination_ohm)
        l_n = r * r * c_n
        return cls(EsdLoading(*loading), EsdResponse(*response), int(n), l_n, _coil_r(l_n, q, f_q), q, f_q)

    @property
    def c_section_f(self) -> float:
        """c_n = c_esd / N, F."""
        return float(self.loading.c_esd_f) / int(self.sections)

    @property
    def bragg_hz(self) -> float:
        """The sections' cutoff, 1 / (pi sqrt(L_n c_n)), Hz."""
        return 1.0 / (math.pi * math.sqrt(self.l_section_h * self.c_section_f))

    @property
    def delay_s(self) -> float:
        """N sqrt(L_n c_n), s."""
        return int(self.sections) * math.sqrt(self.l_section_h * self.c_section_f)

    @property
    def shunt_capacitance_f(self) -> float:
        return float(self.loading.c_esd_f) + float(self.loading.c_pad_f)

    def abcd(self, f_hz) -> tuple:
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        one = _mul(_series(self.r_section_ohm + s * self.l_section_h), _shunt(s * self.c_section_f))
        out = _shunt(s * float(self.loading.c_pad_f))
        for _ in range(int(self.sections)):
            out = _mul(out, one)
        return out

    def values(self) -> tuple:
        return (("sections", float(self.sections), ""), ("l_section_h", self.l_section_h, "H"), ("c_section_f", self.c_section_f, "F"),
                ("r_section_ohm", self.r_section_ohm, "ohm"), ("bragg_hz", self.bragg_hz, "Hz"), ("delay_s", self.delay_s, "s"),
                ("coil_q", float(self.coil_q), ""), ("coil_q_f_hz", math.nan if self.coil_q_f_hz is None else self.coil_q_f_hz, "Hz"))

    def derived(self) -> tuple:
        return ("l_section_h", "c_section_f", "r_section_ohm", "bragg_hz", "delay_s")

    def free_variables(self, bounds=None) -> tuple:
        n = _bound(bounds, "sections", 2, 8, "Kleveland et al. 2000: a few sections")
        r = float(self.loading.termination_ohm)
        rr = _bound(bounds, "r_design_ohm", r / 4.0, 4.0 * r, "a quarter to four times the termination")
        return (FreeVariable("sections", float(self.sections), n[0], n[1], "", n[2], integer=True),
                FreeVariable("r_design_ohm", r, rr[0], rr[1], "ohm", rr[2]))

    def realize(self, values=None) -> "DistributedEsd":
        v = check_values(self.free_variables({"sections": (1, 10 ** 6), "r_design_ohm": (0.0, math.inf)}), values)
        if not v:
            return self
        return type(self).from_response(self.response._replace(sections=v.get("sections", self.sections)),
                                        self.loading._replace(termination_ohm=v.get("r_design_ohm", float(self.loading.termination_ohm))),
                                        coil_q=self.coil_q, **({} if self.coil_q_f_hz is None else {"coil_q_f_hz": self.coil_q_f_hz}))

    def check(self, limits=None) -> tuple:
        return _coil_reasons("distributed clamp", self.sections * self.l_section_h, limits)


#: the topologies by the name a profile gives them
ESD_TOPOLOGIES = {"lumped": LumpedEsd, "peaking": SeriesPeakingEsd, "tcoil": BridgedTCoilEsd, "distributed": DistributedEsd}
