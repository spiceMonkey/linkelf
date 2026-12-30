"""A shunt-feedback transimpedance amplifier from its circuit: the circuit and its transfer.

Its noise, each source through its own transfer, is :func:`linkelf.core.noise.devices.tia_noise` (a circuit's transfer
in :mod:`linkelf.core.signal`, its noise in :mod:`linkelf.core.noise`, as the VGA's is split).

References, cited as [P] and [T] below (paraphrased, never copied):

- [P] S. Palermo, "Transimpedance Amplifiers (TIAs)", lecture 5 of ECEN 689, Optical Interconnects Circuits and Systems, Texas A&M
  University (2022): slides 15 to 18 (the feedback TIA with an ideal and with a finite-bandwidth amplifier, the transimpedance limit)
  and 21 to 28 (the input-referred noise current, which :func:`~linkelf.core.noise.devices.tia_noise` takes).
- [T] X. Ramus, "Transimpedance Considerations for High-Speed Amplifiers", Texas Instruments application report SBOA122 (2009):
  Figure 1 and Equations (1) to (12) (the single-pole amplifier, the closed loop as a second-order response, its natural frequency
  and Q, the Butterworth design), section 5 (a worked example; its noise, Equation (13), in
  :func:`~linkelf.core.noise.devices.tia_noise`).

**The circuit.** A voltage amplifier of DC gain A0 and one pole, A(s) = A0 / (1 + s / w_A), w_A = 2 pi f_A, with its non-inverting
input at ground; a feedback resistor R_F from its output to its inverting input, the summing node, with an optional capacitor C_F
across it, so the feedback admittance is Y_F = 1 / R_F + s C_F; and at the summing node the total capacitance C_T = C_pd + C_in,
the photodiode's and the amplifier's input (with its pad, protection and layout, [T]'s C_CM and C_DIFF). The circuit holds for a
high-impedance current source at the summing node with every capacitance there in C_T: the photodiode at the TIA's pin with nothing
between, as both references draw it. A source admittance (a package between them, or an electrical source with its termination) changes
the transfer and the noise gains, and is the form. The photocurrent is taken
as drawn from the summing node, so the output rises with the light and Z_T is positive at DC: the inverting amplifier's sign is in
the current's direction, as the references plot |Z_T|.

**The transfer.** Current balance at the summing node with the output at -A(s) times its voltage gives

    Z_T(s) = A0 / ((1 + s / w_A) (Y_F + s C_T) + A0 Y_F) = A0 / (d2 s^2 + d1 s + d0),

    d2 = (C_T + C_F) / w_A,    d1 = C_T + (A0 + 1) C_F + 1 / (R_F w_A),    d0 = (A0 + 1) / R_F,

a second-order low-pass, Z_T(s) = R_T w0^2 / (s^2 + s w0 / Q + w0^2), with

    R_T = R_F A0 / (A0 + 1),    w0^2 = (A0 + 1) w_A / (R_F (C_T + C_F)),
    Q = sqrt((A0 + 1) w_A R_F (C_T + C_F)) / (1 + w_A R_F (C_T + (A0 + 1) C_F)),

[T] Equations (5) to (7) with [T]'s source capacitance C_S read as C_T, and [P] slide 16 with C_F = 0. Q > 1 / sqrt(2) peaks.
Limits: with no amplifier pole (w_A to infinity) it is first order, R_T / (1 + s R_F (C_T + (A0 + 1) C_F) / (A0 + 1)): the
input pole (A0 + 1) / (2 pi R_F C_T) of [P] slide 15 when C_F = 0; with A0 and w_A both large it is R_F / (1 + s R_F C_F). A
Butterworth response (Q = 1 / sqrt(2)) puts the -3 dB frequency at f0, and with C_F = 0 its transimpedance is
R_T = A0 f_A / (2 pi C_T f_3dB^2), the limit of [P] slide 18, the design equation of [T] Equation (12) (GBP = A0 f_A).

**The noise sources** are the circuit's values (R_F's temperature, e_n with its 1/f corner, i_n, a gate or bias current, an output
stage's e_o); :func:`~linkelf.core.noise.devices.tia_noise` takes each through its own transfer to the output.

**Referred to its pin**. With anything between the photodiode and the pin (a bond wire, a pad, a
package, the photodiode's own C_PD and R_sh as a source port), the circuit is split at its pin: the pin's input impedance

    Z_in(s) = 1 / (s C_in + Y_F (1 + A(s))),

the impedance a network section ends in (:meth:`ShuntFeedbackTia.input_impedance`), and the transimpedance from the current into
the pin, Z_T,pin = V_out / I_pin = A Z_in (:meth:`ShuntFeedbackTia.pin_transimpedance`), the circuit with C_pd = 0. The section
carries the photocurrent to the pin with every reflection, so the whole is exact: the current a section gives its load Z_in times
Z_T,pin is the nodal solution of the circuit, to 1e-10 (Part 0's check). The form,
the photodiode's C_pd at the summing node, is the special case with no section: Z_T = Z_T,pin Z_s / (Z_s + Z_in) with Z_s = 1 /
(s C_pd). The noise with what the pin sees, its source impedance Z_s(f), is
:func:`~linkelf.core.noise.devices.tia_pin_noise`.

**An output buffer**: a stage after the loop, of gain G and one pole, with its own input voltage noise
(:class:`OutputBuffer`), so the circuit's output noise is band-limited as a real TIA's is, and the loop's R_T times G is the
TIA's whole transimpedance.

**From its response and its loading** (:meth:`ShuntFeedbackTia.from_response`). A transfer is unchanged when every
impedance is scaled, but the noise is not, so a circuit is built from its system-level response, R_T, f0 (or the -3 dB bandwidth)
and Q (or the peaking), together with its loading, the summing node's C_T, and its internal values follow in closed form. With
s = w0 R_F (C_T + C_F), the three relations above reduce to one quadratic,

    s^2 - B s + 1 = 0,    B = R_T w0 C_T + 1 / Q,

whatever C_F is. With C_F stated (0 by default), G = R_T w0 (C_T + C_F): A0 + 1 = s / (s - G), R_F = s / (w0 (C_T + C_F)) and
w_A R_F (C_T + C_F) = s (s - G); with A0 stated instead, R_F = R_T (A0 + 1) / A0 and C_F = s / (w0 R_F) - C_T. Of the two roots the
larger is taken (the product of the roots is 1, so the smaller, below 1, is valid only where the larger is too, on the branch with
the amplifier's pole below the input node's). Both roots give the same R_T, f0, Q and A0 f_A; the larger has the larger R_F, the
lower A0 and the higher f_A. The smaller is a circuit only where s exceeds G (A0 above 0): with C_F = 0, exactly where R_T w0 C_T
is below Q, 0.707 for a Butterworth loop, which needs a summing node faster than the loop (a co-design on a
network keeps the quieter of the two where both are circuits, :meth:`MultiStageTia.realize`). The amplifier's gain-bandwidth product it needs is then exactly
A0 f_A = 2 pi R_T (C_T + C_F) f0^2, so an amplifier of product GBP gives at most R_T = GBP / (2 pi (C_T + C_F) f0^2), the
transimpedance limit ([P] slide 18, [T] Equation (12) for a Butterworth response, whose f0 is its -3 dB frequency). Refused, each
with its reason: B below 2 (no real root: the input node too fast for the Q, Q above 1/2 needing R_T w0 C_T at least 2 - 1/Q); a
stated C_F that alone holds Q below the response's; a stated A0 too small for C_F of 0 or more; and a response above the limit of a
stated GBP.

**Under an output buffer's pole**. A TIA's output stage band-limits it: the whole response is the loop's times
1 / (1 + j f / f_b), the pole at 1.5 times the quoted bandwidth by default (:meth:`~linkelf.blocks.analog.Tia.from_response`).
The quoted figures are the whole TIA's, so the loop is solved under the pole (:func:`loop_under_pole`): with Q given (the loop's
own), the whole's -3 dB point at the bandwidth gives the loop's f0 in closed form, a quadratic in (BW / f0)^2; with the peaking
given (the whole's), Q is solved with it. The loop's natural frequency rises (by 1.27 for a Butterworth loop under a pole at
1.5 BW), and the closed forms above then give its circuit. Refused: a pole at or below the bandwidth, and a peaking no loop
reaches.

Not modelled: a second amplifier pole inside the loop, the amplifier's output resistance, an inductor (series or shunt peaking), a
differential or pseudo-differential stage ([P] slides 33 to 37), and any nonlinearity.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from linkelf.core import constants
from linkelf.core.operators.filters import Zpk
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.tia_contract import TiaCircuit, TiaLoading, TiaResponse
from linkelf.warn import LinkElfWarning

__all__ = ["ShuntFeedbackTia", "feedback_capacitance_for_q", "OutputBuffer", "QuotedSource", "natural_frequency_for_bandwidth",
           "q_for_peaking", "loop_under_pole", "whole_response_figures", "GainStages", "NortonSource", "NetworkFit", "loop_for_post",
           "gain_stages", "StageChain", "CORE_TOPOLOGIES", "MultiStageTia", "TiaRealization",
           "AmplifierBeyondProcessWarning"]

@dataclass(frozen=True)
class ShuntFeedbackTia(TiaCircuit):
    """A shunt-feedback TIA from its circuit (module notes): its transfer. The noise values are the
    circuit's; its noise is :func:`~linkelf.core.noise.devices.tia_noise`. A topology of the TIA's contract
    (:class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`).

    Parameters
    ----------
    r_f_ohm : float
        R_F, above 0.
    a0 : float
        The voltage amplifier's DC gain A0, V/V, above 0.
    f_a_hz : float
        Its pole f_A, Hz, above 0; ``math.inf``: no pole. Its gain-bandwidth product is A0 f_A.
    c_pd_f : float
        The photodiode's capacitance C_pd, F, at least 0, with the photodiode at the TIA's pin and no package between (no bond wire,
        pad or trace): the special case where the photodiode's capacitance is at the summing node. It is part of C_T, so the
        photodiode's own pole should not hold it (:class:`~linkelf.blocks.analog.Tia`, "the source a circuit holds for"). The circuit
        holds only for a high-impedance current source at the summing node with every capacitance in C_T; a package or another
        source admittance between the source and the pin is the form, not a C_pd of 0 with the capacitance
        elsewhere.
    c_in_f : float, default 0
        The amplifier's input capacitance with its pad and layout, F.
    c_f_f : float, default 0
        C_F across R_F, F.
    e_n_v_per_rthz : float, default 0
        The amplifier's input voltage noise e_n, white, V/sqrt(Hz).
    e_n_corner_hz : float, default 0
        Its 1/f corner f_c, Hz: e_n^2 (1 + f_c / f).
    i_n_a_per_rthz : float, default 0
        The amplifier's input current noise i_n, white, A/sqrt(Hz).
    i_gate_a : float, default 0
        A gate or bias current I_G whose shot noise 2 q I_G adds to i_n^2, A. A data sheet's i_n often holds that shot noise
        already: give it in one of the two, not both.
    e_out_v_per_rthz : float, default 0
        An output-stage voltage noise e_o at the amplifier's output, inside the loop, V/sqrt(Hz). A buffer after the loop is not
        this: give its noise as the block's output-referred spectrum (:class:`~linkelf.blocks.analog.Tia`, form 3).
    temperature_k : float, default 300
        R_F's temperature, K.

    Raises
    ------
    ValueError
        R_F or A0 not above 0, f_A not above 0, a capacitance, a noise or the temperature below 0, or C_T + C_F = 0 with a pole
        (no summing-node capacitance and no amplifier pole is a flat transimpedance, which is allowed).

    Examples
    --------
    [T]'s section 5 with its OPA657 (GBP 1.65 GHz, e_n 4.8 nV/sqrt(Hz), i_n 1.3 fA/sqrt(Hz), 5.2 pF of input capacitance): R_F
    310 kOhm and a 200 pF photodiode, C_F for a Butterworth response, A0 10^4 an assumption (the report states the product):

    >>> c_f = feedback_capacitance_for_q(2 ** -0.5, r_f_ohm=310e3, a0=1e4, f_a_hz=1.65e9 / 1e4, c_t_f=205.2e-12)
    >>> tia = ShuntFeedbackTia(310e3, 1e4, 1.65e9 / 1e4, c_pd_f=200e-12, c_in_f=5.2e-12, c_f_f=c_f, e_n_v_per_rthz=4.8e-9,
    ...                        i_n_a_per_rthz=1.3e-15, temperature_k=290.0)
    >>> round(tia.q, 9), round(tia.bandwidth_hz / 1e6, 3), round(tia.dc_transimpedance_ohm, 1)
    (0.707106781, 2.03, 309969.0)
    """

    r_f_ohm: float
    a0: float
    f_a_hz: float
    c_pd_f: float
    c_in_f: float = 0.0
    c_f_f: float = 0.0
    e_n_v_per_rthz: float = 0.0
    e_n_corner_hz: float = 0.0
    i_n_a_per_rthz: float = 0.0
    i_gate_a: float = 0.0
    e_out_v_per_rthz: float = 0.0
    temperature_k: float = 300.0
    derived: tuple = field(default=(), compare=False, repr=False)

    def __post_init__(self):
        object.__setattr__(self, "derived", tuple(self.derived))
        if not self.r_f_ohm > 0 or not self.a0 > 0:
            raise ValueError(f"R_F and A0 are above 0, not {self.r_f_ohm!r} and {self.a0!r}")
        if not self.f_a_hz > 0:
            raise ValueError(f"the amplifier's pole f_A is above 0 (math.inf: none), not {self.f_a_hz!r}")
        for name in ("c_pd_f", "c_in_f", "c_f_f", "e_n_v_per_rthz", "e_n_corner_hz", "i_n_a_per_rthz", "i_gate_a", "e_out_v_per_rthz",
                     "temperature_k"):
            if not getattr(self, name) >= 0:
                raise ValueError(f"{name} is 0 or more, not {getattr(self, name)!r}")
        if math.isfinite(self.f_a_hz) and not self.c_t_f + self.c_f_f > 0:
            raise ValueError("with an amplifier pole the summing node needs a capacitance: C_T + C_F above 0")

    # ------------------------------------------------------------------ the transfer

    @property
    def c_t_f(self) -> float:
        """C_T = C_pd + C_in, the summing node's capacitance, F."""
        return float(self.c_pd_f) + float(self.c_in_f)

    @property
    def denominator(self) -> tuple[float, float, float]:
        """(d2, d1, d0) of Z_T(s) = A0 / (d2 s^2 + d1 s + d0) (module notes); d2 = 0 with no amplifier pole."""
        w_a = 2 * math.pi * float(self.f_a_hz)
        r, c = float(self.r_f_ohm), self.c_t_f + float(self.c_f_f)
        d2 = c / w_a if math.isfinite(w_a) else 0.0
        d1 = self.c_t_f + (self.a0 + 1.0) * self.c_f_f + (1.0 / (r * w_a) if math.isfinite(w_a) else 0.0)
        return d2, d1, (self.a0 + 1.0) / r

    @property
    def dc_transimpedance_ohm(self) -> float:
        """R_T = R_F A0 / (A0 + 1), V/A."""
        return float(self.a0) / self.denominator[2]

    @property
    def input_resistance_ohm(self) -> float:
        """The summing node's resistance at DC, R_F / (A0 + 1), ohm ([P] slide 15)."""
        return float(self.r_f_ohm) / (self.a0 + 1.0)

    @property
    def natural_frequency_hz(self) -> float:
        """f0 = w0 / (2 pi), w0^2 = d0 / d2; ``math.inf`` when first order (no amplifier pole)."""
        d2, _, d0 = self.denominator
        return math.sqrt(d0 / d2) / (2 * math.pi) if d2 > 0 else math.inf

    @property
    def q(self) -> float:
        """Q = sqrt(d0 d2) / d1 ([T] Equation (7)); 0 when not second order (no amplifier pole: first order, or flat with no
        capacitance either)."""
        d2, d1, d0 = self.denominator
        return math.sqrt(d0 * d2) / d1 if d2 > 0 else 0.0

    @property
    def bandwidth_hz(self) -> float:
        """The -3 dB frequency of |Z_T|, exact: the root x = w^2 of d2^2 x^2 + (d1^2 - 2 d0 d2) x - d0^2 = 0; ``math.inf`` when flat."""
        d2, d1, d0 = self.denominator
        if d2 > 0:
            b = d1 * d1 - 2 * d0 * d2
            x = (-b + math.sqrt(b * b + 4 * d2 * d2 * d0 * d0)) / (2 * d2 * d2)
        elif d1 > 0:
            x = (d0 / d1) ** 2
        else:
            return math.inf
        return math.sqrt(x) / (2 * math.pi)

    @property
    def peaking_db(self) -> float:
        """The largest |Z_T| over its value at DC, dB; 0 when Q <= 1 / sqrt(2)."""
        d2, d1, d0 = self.denominator
        if not 2 * d0 * d2 > d1 * d1:
            return 0.0
        x = (2 * d0 * d2 - d1 * d1) / (2 * d2 * d2)
        least = (d0 - d2 * x) ** 2 + d1 * d1 * x
        return float(10 * math.log10(d0 * d0 / least))

    def zpk(self) -> Zpk:
        """Z_T(s) as zeros, poles (rad/s) and gain, the analog response a block discretizes."""
        d2, d1, d0 = self.denominator
        den = [x for x in (d2, d1, d0)]
        while den and den[0] == 0.0:
            den.pop(0)
        return Zpk(np.zeros(0), np.roots(den) if len(den) > 1 else np.zeros(0), float(self.a0) / den[0])

    def z_t(self, f_hz) -> np.ndarray:
        """Z_T(j 2 pi f), V/A, the analog response."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        d2, d1, d0 = self.denominator
        return float(self.a0) / ((d2 * s + d1) * s + d0)

    def amplifier_gain(self, f_hz) -> np.ndarray:
        """A(j 2 pi f) = A0 / (1 + j f / f_A)."""
        f = np.asarray(f_hz, dtype=float)
        return float(self.a0) / (1.0 + 1j * f / float(self.f_a_hz))

    def input_impedance(self, f_hz) -> np.ndarray:
        """Z_in(j 2 pi f) = 1 / (j w C_in + Y_F (1 + A)), ohm: what the pin presents to what drives it (module notes, "referred to its
        pin"). C_pd is the source's, not the pin's, so it is not in it; R_F / (A0 + 1) at DC.

        Examples
        --------
        >>> t = ShuntFeedbackTia(450.0, 8.0, 53.2e9, c_pd_f=0.0, c_in_f=65.9e-15)
        >>> round(float(t.input_impedance(np.array([0.0]))[0].real), 9)
        50.0
        """
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        y_f = 1.0 / float(self.r_f_ohm) + s * float(self.c_f_f)
        return 1.0 / (s * float(self.c_in_f) + y_f * (1.0 + self.amplifier_gain(f_hz)))

    def pin_transimpedance(self, f_hz) -> np.ndarray:
        """Z_T,pin = V_out / I_pin = A Z_in, V/A: the transimpedance from the current into the pin, the circuit with C_pd = 0 (module
        notes). With C_pd = 0 it is :meth:`z_t`.

        Examples
        --------
        >>> t = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=0.0, c_in_f=40e-15, c_f_f=2e-15)
        >>> f = np.array([1e9, 40e9])
        >>> bool(np.allclose(t.pin_transimpedance(f), t.z_t(f), rtol=1e-13))
        True
        """
        return self.amplifier_gain(f_hz) * self.input_impedance(f_hz)

    def at_pin(self) -> "ShuntFeedbackTia":
        """The same circuit with C_pd = 0: its own Z_T is then Z_T,pin."""
        return dataclasses.replace(self, c_pd_f=0.0)

    def network_transimpedance(self, f_hz, norton) -> np.ndarray:
        """Z(f) = V_out / I_ph = A H / (Y_s + Y_in), V/A: the transimpedance from a source's current through the network before the pin,
        that network given as its Norton equivalent at the pin (``norton``, a
        :class:`~linkelf.core.signal.analog.network.Norton` on ``f_hz``: Y_s(f) and H(f)), Y_in = s C_in + Y_F (1 + A)
        the pin's own admittance. The circuit is referred to its pin (``c_pd_f`` 0). With Y_s = s C_pd and H = 1 it is :meth:`z_t` of
        the circuit holding C_pd.

        Examples
        --------
        >>> from linkelf.core.signal.analog.network import Norton
        >>> t = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=0.0, c_in_f=40e-15)
        >>> f = np.array([1e9, 40e9])
        >>> z = t.network_transimpedance(f, Norton(2j * np.pi * f * 60e-15, np.ones(2)))
        >>> bool(np.allclose(z, dataclasses.replace(t, c_pd_f=60e-15).z_t(f), rtol=1e-12))
        True
        """
        if float(self.c_pd_f) > 0:
            raise ValueError("a circuit that holds its photodiode's capacitance takes no network before its pin: refer it to its pin")
        f = np.asarray(f_hz, dtype=float)
        s = 2j * np.pi * f
        a = self.amplifier_gain(f)
        y_in = s * float(self.c_in_f) + (1.0 / float(self.r_f_ohm) + s * float(self.c_f_f)) * (1.0 + a)
        return a * np.asarray(norton.h) / (np.asarray(norton.y_s) + y_in)

    @property
    def gain_bandwidth_hz(self) -> float:
        """The amplifier's gain-bandwidth product A0 f_A, Hz (``math.inf`` with no pole)."""
        return float(self.a0) * float(self.f_a_hz)

    @classmethod
    def from_response(cls, r_t_ohm, loading=None, *, c_t_f: float | None = None, bandwidth_hz: float | None = None, f0_hz: float | None = None,
                      q: float | None = None, peaking_db: float | None = None, c_pd_f: float = 0.0, c_f_f: float | None = None,
                      a0: float | None = None, gbp_hz: float | None = None, e_n_v_per_rthz: float | None = None,
                      g_m_s: float | None = None, gamma: float = 2.0 / 3.0, e_n_corner_hz: float = 0.0, i_n_a_per_rthz: float = 0.0,
                      i_gate_a: float = 0.0, e_out_v_per_rthz: float = 0.0, temperature_k: float = 300.0,
                      buffer_bandwidth_hz: float | None = None) -> "ShuntFeedbackTia":
        """The circuit from its response and its loading (module notes, "From its response and its loading"): R_F, A0
        and f_A (and C_F where A0 is stated) in closed form, so its noise follows from the circuit; with an output buffer's pole, the
        loop under it (module notes, "Under an output buffer's pole").

        Two forms. The contract's (:meth:`TiaCircuit.from_response <linkelf.core.signal.analog.tia_contract.TiaCircuit.from_response>`): ``from_response(TiaResponse(r_t_ohm, bandwidth_hz, q=..., peaking_db=...), TiaLoading(c_t_f, c_pd_f), **device)``,
        where a response of one pole (neither Q nor the peaking) is refused, since no circuit of this topology gives a single exact
        pole. The values': R_T and the response's figures as keywords, as before.

        Parameters
        ----------
        r_t_ohm : float or TiaResponse
            The DC transimpedance R_T = R_F A0 / (A0 + 1), ohm, above 0; or the whole response.
        loading : TiaLoading, optional
            With a :class:`~linkelf.core.signal.analog.tia_contract.TiaResponse`: C_T and its photodiode part (then leave
            ``c_t_f`` and ``c_pd_f`` out).
        c_t_f : float
            The loading: C_T, every capacitance at the summing node (the photodiode's, the amplifier's input with its pad), F, above
            0. Required: a transfer does not fix the impedance level, the noise needs it.
        bandwidth_hz, f0_hz : float
            The response's -3 dB frequency or its natural frequency f0: give one.
        q, peaking_db : float
            Its Q, or its peaking in dB (above 0; :func:`q_for_peaking`): give one.
        c_pd_f : float, default 0
            The part of ``c_t_f`` that is the photodiode's (the circuit's ``c_pd_f``; the rest is ``c_in_f``). In the pin form it is
            the link's source's (:meth:`at_pin`).
        c_f_f : float, optional
            C_F across R_F, stated; default 0 (with ``a0`` not given).
        a0 : float, optional
            The amplifier's DC gain stated instead of C_F: C_F is then solved.
        gbp_hz : float, optional
            The largest gain-bandwidth product the amplifier's technology gives, Hz: a response that needs more (above the
            transimpedance limit) is refused.
        e_n_v_per_rthz, g_m_s : float, optional
            The amplifier's input voltage noise as a data sheet states it, or from its input device's transconductance:
            e_n^2 = 4 k T gamma / g_m (:func:`~linkelf.core.noise.devices.channel_noise_v_per_rthz`). At most one; neither: none.
        gamma : float, default 2/3
            The input device's channel-noise factor (the long-channel value, as the CTLE's circuit takes it).
        e_n_corner_hz, i_n_a_per_rthz, i_gate_a, e_out_v_per_rthz, temperature_k
            As :class:`ShuntFeedbackTia` takes them.
        buffer_bandwidth_hz : float, optional
            The pole f_b of an output buffer after the loop (:class:`OutputBuffer`), Hz: the loop is solved so that the
            loop times 1 / (1 + j f / f_b) is the response, its -3 dB frequency ``bandwidth_hz`` and, with ``peaking_db``, its
            peaking (a data sheet's figures are the whole TIA's); a ``q`` given stays the loop's own (the circuit's). The circuit
            returned is the loop; the buffer with this pole goes after it. None, the default: no pole, the loop alone the response
            (the earlier form, unchanged).

        Returns
        -------
        ShuntFeedbackTia
            Whose ``dc_transimpedance_ohm``, ``natural_frequency_hz`` (or ``bandwidth_hz``) and ``q`` are the response's; with
            ``buffer_bandwidth_hz``, whose response times the pole's is.

        Raises
        ------
        UnrealizableResponse
            A response no circuit of this topology gives, with the reason (a :class:`ValueError`): R_T w0 C_T + 1 / Q below 2, a
            stated C_F that alone holds Q below the response's, a stated A0 too small for C_F of 0 or more, a response above the
            transimpedance limit of ``gbp_hz``, a peaking no loop reaches under a buffer's pole, or, in the contract's form, a response
            of one pole.
        ValueError
            A response or loading out of range, not exactly one of each pair, ``c_f_f`` with ``a0``, ``e_n_v_per_rthz`` with
            ``g_m_s``. With ``buffer_bandwidth_hz``: ``f0_hz`` (the loop alone's natural frequency; a response with a pole has none),
            or a pole at or below the bandwidth (alone it takes the response to -3 dB at its own frequency).

        Examples
        --------
        The 100G pluggable's loop: 400 ohm, 40 GHz Butterworth, with 40 fF of photodiode and 65.9 fF of amplifier input:

        >>> t = ShuntFeedbackTia.from_response(400.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5)
        >>> round(t.r_f_ohm, 2), round(t.a0, 3), round(t.f_a_hz / 1e9, 2), round(t.input_resistance_ohm, 2)
        (450.0, 8.0, 53.23, 50.0)
        >>> round(t.dc_transimpedance_ohm, 9), round(t.bandwidth_hz / 1e9, 9), round(t.q, 12)
        (400.0, 40.0, 0.707106781187)

        Under a buffer's pole at 1.5 times the bandwidth, the loop keeps its Q and rises so the whole is 40 GHz:

        >>> u = ShuntFeedbackTia.from_response(400.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5,
        ...                                    buffer_bandwidth_hz=60e9)
        >>> b = OutputBuffer(1.0, 60e9)
        >>> f3 = 40e9 * np.array([1.0])
        >>> round(u.natural_frequency_hz / 1e9, 4), round(u.q, 12), round(float(abs(u.z_t(f3) * b.response(f3))[0]) / 400.0, 12)
        (50.7929, 0.707106781187, 0.707106781187)

        The contract's form, and a one-pole response refused:

        >>> v = ShuntFeedbackTia.from_response(TiaResponse(400.0, 40e9, q=2 ** -0.5), TiaLoading(105.9e-15, 40e-15))
        >>> v == t
        True
        >>> ShuntFeedbackTia.from_response(TiaResponse(400.0, 40e9), TiaLoading(105.9e-15))
        Traceback (most recent call last):
        ...
        linkelf.core.signal.analog.circuit_contract.UnrealizableResponse: a shunt-feedback TIA's response is second order: ...
        """
        if isinstance(r_t_ohm, TiaResponse):
            response = r_t_ohm
            if not isinstance(loading, TiaLoading):
                raise ValueError(f"a response is given with its loading, a TiaLoading, not {loading!r}")
            if c_t_f is not None:
                raise ValueError("the loading is given: leave c_t_f out (and c_pd_f 0)")
            if response.q is None and response.peaking_db is None:
                raise UnrealizableResponse(
                    "a shunt-feedback TIA's response is second order: its loop's two poles cannot give a single exact pole; give "
                    "the response's q or peaking_db, or keep the one-pole TIA at the system level")
            r_t_ohm, c_t_f, c_pd_f = response.z_t_ohm, loading.c_t_f, loading.c_pd_f
            bandwidth_hz, q, peaking_db = response.bandwidth_hz, response.q, response.peaking_db
        elif loading is not None:
            raise ValueError("a loading is given with a TiaResponse; with R_T as a number give c_t_f")
        for name, v in (("r_t_ohm", r_t_ohm), ("c_t_f", c_t_f)):
            if not (v is not None and v > 0 and math.isfinite(v)):
                raise ValueError(f"{name} is above 0 and finite, not {v!r}: a response needs its loading")
        if not 0.0 <= c_pd_f <= c_t_f:
            raise ValueError(f"c_pd_f is part of c_t_f: 0 to {c_t_f!r}, not {c_pd_f!r}")
        if (bandwidth_hz is None) == (f0_hz is None):
            raise ValueError("give the response's bandwidth_hz or its f0_hz, one of them")
        if (q is None) == (peaking_db is None):
            raise ValueError("give the response's q or its peaking_db, one of them")
        if c_f_f is not None and a0 is not None:
            raise ValueError("give c_f_f or a0, not both: with the response and the loading, one of them fixes the other")
        if e_n_v_per_rthz is not None and g_m_s is not None:
            raise ValueError("give the amplifier's e_n as stated or its g_m, not both")
        if buffer_bandwidth_hz is None:
            q = q_for_peaking(peaking_db) if q is None else float(q)
            if not q > 0:
                raise ValueError(f"Q is above 0, not {q!r}")
            f0 = natural_frequency_for_bandwidth(bandwidth_hz, q) if f0_hz is None else float(f0_hz)
            if not (f0 > 0 and math.isfinite(f0)):
                raise ValueError(f"the response's frequency is above 0 and finite, not {f0!r}")
        else:
            if f0_hz is not None:
                raise ValueError("f0_hz is the loop alone's natural frequency; the response under a buffer's pole "
                                 "(buffer_bandwidth_hz) has none: give its bandwidth_hz")
            f0, q = loop_under_pole(bandwidth_hz, buffer_bandwidth_hz, q=q, peaking_db=peaking_db)
        w0, r_t, c_t = 2.0 * math.pi * f0, float(r_t_ohm), float(c_t_f)
        g_t = r_t * w0 * c_t
        b = g_t + 1.0 / q
        if b < 2.0:
            raise UnrealizableResponse(f"no shunt-feedback circuit with a one-pole amplifier gives Q = {q:.6g} at f0 = {f0:.6g} Hz with R_T = "
                             f"{r_t:.6g} ohm on C_T = {c_t:.6g} F: R_T w0 C_T is {g_t:.6g}, and Q above 1/2 needs it at least 2 - 1/Q = "
                             f"{2.0 - 1.0 / q:.6g} (the summing node's own pole lies too far above f0); lower Q, or more R_T or C_T")
        s = 0.5 * (b + math.sqrt(b * b - 4.0))
        if a0 is None:
            c_f = 0.0 if c_f_f is None else float(c_f_f)
            if not c_f >= 0:
                raise ValueError(f"c_f_f is 0 or more, not {c_f_f!r}")
            c = c_t + c_f
            g = r_t * w0 * c
            if not s > g:
                raise UnrealizableResponse(f"C_F = {c_f:.6g} F alone holds Q below {q:.6g} for this response on C_T = {c_t:.6g} F: no amplifier "
                                 "gain or pole reaches it; give a smaller C_F")
            k = s / (s - g)
            r_f = s / (w0 * c)
            w_a = s * (s - g) / (r_f * c)
        else:
            if not a0 > 0:
                raise ValueError(f"a0 is above 0, not {a0!r}")
            k = float(a0) + 1.0
            r_f = r_t * k / float(a0)
            c = s / (w0 * r_f)
            c_f = c - c_t
            if c_f < -1e-12 * c_t:
                at_zero = cls.from_response(r_t, c_t_f=c_t, f0_hz=f0, q=q)
                raise UnrealizableResponse(f"A0 = {a0:.6g} is too small for this response with C_F of 0 or more (C_F would be {c_f:.6g} F): "
                                 f"with C_F = 0 it needs A0 = {at_zero.a0:.6g}, and a larger A0 with C_F")
            c_f = max(c_f, 0.0)
            w_a = s * s / k / (r_f * c)
        f_a = w_a / (2.0 * math.pi)
        if gbp_hz is not None and (k - 1.0) * f_a > float(gbp_hz) * (1.0 + 1e-12):
            limit = float(gbp_hz) / (2.0 * math.pi * c * f0 * f0)
            raise UnrealizableResponse(f"above the transimpedance limit: an amplifier of gain-bandwidth product {gbp_hz:.6g} Hz gives at most R_T "
                             f"= GBP / (2 pi (C_T + C_F) f0^2) = {limit:.6g} ohm at f0 = {f0:.6g} Hz on {c:.6g} F; this response "
                             f"({r_t:.6g} ohm) needs A0 f_A = {(k - 1.0) * f_a:.6g} Hz")
        if g_m_s is not None:
            from linkelf.core.noise.devices import channel_noise_v_per_rthz

            e_n_v_per_rthz = channel_noise_v_per_rthz(g_m_s, gamma=gamma, temperature_k=temperature_k)
        derived = ("r_f_ohm", "a0", "f_a_hz") + (("c_f_f",) if a0 is not None else ()) + (("e_n_v_per_rthz",) if g_m_s is not None else ())
        return cls(r_f, k - 1.0, f_a, c_pd_f=float(c_pd_f), c_in_f=c_t - float(c_pd_f), c_f_f=c_f,
                   e_n_v_per_rthz=0.0 if e_n_v_per_rthz is None else float(e_n_v_per_rthz), e_n_corner_hz=e_n_corner_hz,
                   i_n_a_per_rthz=i_n_a_per_rthz, i_gate_a=i_gate_a, e_out_v_per_rthz=e_out_v_per_rthz, temperature_k=temperature_k,
                   derived=derived)

    @classmethod
    def from_network(cls, r_t_ohm: float, source, *, c_in_f: float, bandwidth_hz: float, q: float | None = None,
                     peaking_db: float | None = None, post=None, c_f_f: float = 0.0, e_n_v_per_rthz: float = 0.0,
                     e_n_corner_hz: float = 0.0, i_n_a_per_rthz: float = 0.0, i_gate_a: float = 0.0, e_out_v_per_rthz: float = 0.0,
                     temperature_k: float = 300.0, a0_range: tuple = (1.01, 1e4), gbp_hz: float | None = None,
                     closed_form: bool = True, points: int = 128, a0: float | None = None,
                     basins: bool = False) -> "NetworkFit | tuple":
        """The circuit referred to its pin whose transimpedance through the network before it meets the response: the
        network as its exact Norton equivalent at the pin per frequency (``source``, a :class:`NortonSource`), not a capacitance.

        The response is the one :meth:`from_response` targets: the loop's DC transimpedance ``r_t_ohm``, a second-order loop of Q
        ``q`` (or a whole peaking) times ``post`` (the stages after the loop, :class:`OutputBuffer` or :class:`GainStages`; None:
        none), its -3 dB frequency ``bandwidth_hz`` (:func:`loop_for_post`). The chain Z(f) P(f), Z the
        :meth:`network_transimpedance`, has more poles than the loop's two where the network is not a capacitance, so its circuit
        is solved numerically, with C_F stated (0 by default): for each A0, R_F from the DC transimpedance exactly,
        (A0 + 1) / R_F = A0 H(0) / R_T - Y_s(0); f_A that puts the chain's -3 dB point at the bandwidth exactly (a scan,
        then Brent's method; where several do, the one whose shape is closest); and A0 the one whose chain is closest to the target's shape, the RMS of the dB difference on ``points``
        frequencies up to twice the bandwidth (a scan of ``a0_range``, then a bounded Brent search). The fit's residual is returned
        beside the circuit. Where ``source`` is a capacitance (its ``capacitance_f``) and ``closed_form`` is True, the circuit is
        :meth:`from_response`'s closed form on it, to the bit, and the residual 0.

        The design's two roots. On a capacitance the response's three relations are one quadratic in
        s = w0 R_F (C_T + C_F) whose roots multiply to 1 (module notes, "From its response and its loading"); both give the same
        R_T, f0, Q and A0 f_A, the larger root the larger R_F, the lower A0 and so the higher f_A, the smaller the smaller R_F, the
        higher A0 and the lower f_A. The smaller root is a circuit only where it exceeds G = R_T w0 (C_T + C_F) (A0 + 1 = s / (s -
        G) above 0); with C_F = 0, exactly where R_T w0 C_T is below Q (0.707 for a Butterworth loop), above 2 - 1 / Q (0.586)
        where the roots meet: a summing node faster than the loop. On a network the two roots are two basins of the shape's
        residual over A0; the scan covers both, and ``basins`` returns each.

        Parameters
        ----------
        r_t_ohm : float
            The loop's DC transimpedance, ohm (the whole's over ``post``'s gain).
        source : NortonSource
        c_in_f : float
            The amplifier's input capacitance with its pad, F, 0 or more.
        bandwidth_hz : float
            The whole chain's -3 dB frequency, Hz.
        q, peaking_db : float
            The loop's Q, or the whole chain's peaking, dB: give one.
        post : OutputBuffer or GainStages, optional
        c_f_f, e_n_v_per_rthz, e_n_corner_hz, i_n_a_per_rthz, i_gate_a, e_out_v_per_rthz, temperature_k
            As :class:`ShuntFeedbackTia` takes them.
        a0_range : tuple of float, default (1.01, 1e4)
            The amplifier's DC gains searched.
        gbp_hz : float, optional
            The largest gain-bandwidth product the amplifier gives: a circuit that needs more is not taken.
        closed_form : bool, default True
            False: solve numerically on a capacitance too (the check of the solve).
        points : int, default 128
        a0 : float, optional
            The amplifier's DC gain held (a realization's free variable): R_F and f_A solved for it, the residual
            whatever it is; None: the A0 of the closest shape.
        basins : bool, default False
            True: a tuple of fits, one per basin of the shape's residual over ``a0_range`` (each a local least of the scan, refined
            as the closest is), the closest shape first; one where ``a0`` is held or the closed form is taken.

        Returns
        -------
        NetworkFit
            Or, with ``basins``, a tuple of them.

        Raises
        ------
        UnrealizableResponse
            No A0 in ``a0_range`` (within ``gbp_hz``) reaches the bandwidth on the network, or a DC transimpedance the network's own
            conductance takes (A0 H(0) / R_T at or below Y_s(0) for every A0), each with the reason; what :meth:`from_response`
            refuses on a capacitance.
        ValueError
            Values out of range, not one of ``q`` and ``peaking_db``.

        Examples
        --------
        On a capacitance the numerical solve finds the closed form's circuit:

        >>> from linkelf.core.signal.analog.network import Norton
        >>> src = NortonSource(lambda f: Norton(2j * np.pi * np.asarray(f) * 60e-15, np.ones(np.shape(f))), capacitance_f=60e-15)
        >>> exact = ShuntFeedbackTia.from_network(400.0, src, c_in_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5)
        >>> num = ShuntFeedbackTia.from_network(400.0, src, c_in_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5, closed_form=False)
        >>> exact.closed_form, round(exact.circuit.r_f_ohm, 3), round(num.circuit.r_f_ohm, 3), num.residual_rms_db < 1e-6
        (True, 452.773, 452.773, True)
        """
        from scipy.optimize import brentq, minimize_scalar

        r_t, c_in, bw = float(r_t_ohm), float(c_in_f), float(bandwidth_hz)
        for name, v in (("r_t_ohm", r_t), ("bandwidth_hz", bw)):
            if not (v > 0 and math.isfinite(v)):
                raise ValueError(f"{name} is above 0 and finite, not {v!r}")
        if not (c_in >= 0 and math.isfinite(c_in)):
            raise ValueError(f"c_in_f is 0 or more, not {c_in!r}")
        if (q is None) == (peaking_db is None):
            raise ValueError("give the loop's q or the whole response's peaking_db, one of them")
        noise = dict(e_n_v_per_rthz=float(e_n_v_per_rthz), e_n_corner_hz=e_n_corner_hz, i_n_a_per_rthz=i_n_a_per_rthz,
                     i_gate_a=i_gate_a, e_out_v_per_rthz=e_out_v_per_rthz, temperature_k=temperature_k)
        f0, qq = loop_for_post(bw, post, q=q, peaking_db=peaking_db)
        one_pole = post is None or isinstance(post, OutputBuffer)
        c_s = getattr(source, "capacitance_f", None)
        if closed_form and c_s is not None and one_pole:
            c_s = float(c_s)
            pole = None if post is None else post.bandwidth_hz
            c = cls.from_response(r_t, c_t_f=c_s + c_in, c_pd_f=c_s, bandwidth_hz=bw, q=q, peaking_db=peaking_db,
                                  c_f_f=float(c_f_f), buffer_bandwidth_hz=pole, **noise).at_pin()
            got = NetworkFit(c, 0.0, 0.0, f0, qq, True, float(c.input_resistance_ohm))
            return (got,) if basins else got
        n = int(points)
        f_shape = 2.0 * bw * np.arange(1, n + 1) / n
        f = np.concatenate([[0.0, bw], f_shape])
        nt = source.norton(f)
        y_s, h = np.asarray(nt.y_s, dtype=complex), np.asarray(nt.h, dtype=complex)
        p = np.ones(f.shape, dtype=complex) if post is None else np.asarray(post.response(f), dtype=complex)
        pn = np.abs(p) / abs(p[0])
        x = f / f0
        target_db = 20 * np.log10(np.abs(1.0 / (1.0 - x * x + 1j * x / qq)) * pn)
        s = 2j * np.pi * f
        h0, y0 = float(h[0].real), float(y_s[0].real)
        c_f = float(c_f_f)

        def chain(r_f, a0, f_a, idx=slice(None)):
            a = a0 / (1.0 + 1j * f[idx] / f_a)
            y_in = s[idx] * c_in + (1.0 / r_f + s[idx] * c_f) * (1.0 + a)
            return np.abs(a * h[idx] / (y_s[idx] + y_in) * p[idx])

        def r_f_of(a0):
            den = a0 * h0 / r_t - y0
            return (1.0 + a0) / den if den > 0 else math.nan

        def f_a_roots(a0, r_f):
            dc = chain(r_f, a0, math.inf, slice(0, 1))[0]

            def g(fa):
                return chain(r_f, a0, fa, slice(1, 2))[0] / dc - 2 ** -0.5

            grid = bw * np.geomspace(1e-3, 1e5, 161)
            vals = np.array([g(x_) for x_ in grid])
            cross = np.flatnonzero(np.sign(vals[:-1]) != np.sign(vals[1:]))
            return [float(brentq(g, grid[k], grid[k + 1], xtol=1e-12 * grid[k + 1], rtol=1e-15, maxiter=300)) for k in cross]

        def fit(log_a0):
            a0 = math.exp(log_a0)
            r_f = r_f_of(a0)
            if not math.isfinite(r_f):
                return math.inf, None
            best = (math.inf, None)
            for f_a in f_a_roots(a0, r_f):        # every f_A that puts the -3 dB point at the bandwidth; the closest shape kept
                if gbp_hz is not None and a0 * f_a > float(gbp_hz) * (1 + 1e-12):
                    continue
                z = chain(r_f, a0, f_a, slice(2, None))
                err = 20 * np.log10(z / r_t / abs(p[0])) - target_db[2:]
                rms = float(np.sqrt(np.mean(err * err)))
                if rms < best[0]:
                    best = (rms, (r_f, a0, f_a, float(np.max(np.abs(err)))))
            return best

        if a0 is not None:
            err, vals = fit(math.log(float(a0)))
            if vals is None:
                raise UnrealizableResponse(f"no shunt-feedback circuit with A0 = {float(a0):.6g}"
                                           + ("" if gbp_hz is None else f" and A0 f_A up to {float(gbp_hz):.6g} Hz")
                                           + f" gives R_T = {r_t:.6g} ohm with a bandwidth of {bw:.6g} Hz through this network")
            r_f, a0_, f_a, worst = vals
            c = cls(r_f, a0_, f_a, c_pd_f=0.0, c_in_f=c_in, c_f_f=c_f, derived=("r_f_ohm", "f_a_hz"), **noise)
            got = NetworkFit(c, err, worst, f0, qq, False, float(c.input_resistance_ohm))
            return (got,) if basins else got
        lo, hi = (math.log(float(a0_range[0])), math.log(float(a0_range[1])))
        scan = np.linspace(lo, hi, 33)
        scored = [fit(v)[0] for v in scan]
        best = int(np.argmin(scored))
        if not math.isfinite(scored[best]):
            why = ("the network's own conductance takes the DC transimpedance" if all(not math.isfinite(r_f_of(math.exp(v)))
                                                                                     for v in scan) else
                   "no amplifier pole puts the chain's -3 dB point at the bandwidth")
            raise UnrealizableResponse(f"no shunt-feedback circuit with A0 in {tuple(a0_range)}"
                                       + ("" if gbp_hz is None else f" and A0 f_A up to {float(gbp_hz):.6g} Hz")
                                       + f" gives R_T = {r_t:.6g} ohm with a bandwidth of {bw:.6g} Hz through this network: {why}")

        def refine(i):
            a, b = scan[max(i - 1, 0)], scan[min(i + 1, len(scan) - 1)]
            res = minimize_scalar(lambda v: min(fit(v)[0], 1e9), bounds=(a, b), method="bounded", options={"xatol": 1e-10})
            v = res.x if res.fun <= scored[i] else scan[i]
            err, vals = fit(v)
            r_f, a0, f_a, worst = vals
            c = cls(r_f, a0, f_a, c_pd_f=0.0, c_in_f=c_in, c_f_f=c_f, derived=("r_f_ohm", "a0", "f_a_hz"), **noise)
            return NetworkFit(c, err, worst, f0, qq, False, float(c.input_resistance_ohm))

        if not basins:
            return refine(best)
        # each basin, the closest shape's first
        return tuple(refine(i) for i in [best] + [i for i in _scan_basins(scored) if i != best])

    # ------------------------------------------------------------------ the contract

    def sections(self) -> tuple:
        """Its loop's Z_T(s), one section (:meth:`zpk`)."""
        return (self.zpk(),)

    def transfer(self, f_hz) -> np.ndarray:
        """Its loop's Z_T on ``f_hz``, ohm (:meth:`z_t`)."""
        return self.z_t(f_hz)

    @property
    def source_capacitance_f(self) -> float:
        """C_pd, the photodiode capacitance it holds at its summing node, F."""
        return float(self.c_pd_f)

    @property
    def has_noise(self) -> bool:
        """Whether any of its sources is on (:func:`~linkelf.core.noise.devices.tia_has_noise`): R_F's always is above 0 K."""
        from linkelf.core.noise.devices import tia_has_noise

        return tia_has_noise(self)

    def input_density(self, f_hz) -> np.ndarray:
        """Its equivalent input-referred spectrum, A^2/Hz (:func:`~linkelf.core.noise.devices.tia_input_density`)."""
        from linkelf.core.noise.devices import tia_input_density

        return tia_input_density(self, f_hz)

    def pin_noise(self, f_hz, z_source_ohm=None, *, front_end_a2_per_hz=None):
        """Its noise at its pin with the source impedance its pin sees (:func:`~linkelf.core.noise.devices.tia_pin_noise`)."""
        from linkelf.core.noise.devices import tia_pin_noise

        return tia_pin_noise(self, f_hz, z_source_ohm, front_end_a2_per_hz=front_end_a2_per_hz)

    def calibrate_noise(self, averaged_a_per_rthz: float, source=None, *, buffer=None) -> "ShuntFeedbackTia":
        """The same circuit with its amplifier's e_n set so its averaged input noise is ``averaged_a_per_rthz``
        (:func:`~linkelf.core.noise.devices.tia_e_n_for_averaged_noise`): with ``source`` its quoted source, with
        ``buffer`` through its pole and noise."""
        from linkelf.core.noise.devices import tia_e_n_for_averaged_noise

        e_n = (tia_e_n_for_averaged_noise(self, float(averaged_a_per_rthz), source) if buffer is None else
               tia_e_n_for_averaged_noise(self, float(averaged_a_per_rthz), source, buffer=buffer))
        return dataclasses.replace(self, e_n_v_per_rthz=e_n)

    def averaged_noise(self, source=None, *, buffer=None) -> float:
        """Its input-referred noise averaged as a data sheet quotes it, A/sqrt(Hz)
        (:func:`~linkelf.core.noise.devices.tia_averaged_noise`)."""
        from linkelf.core.noise.devices import tia_averaged_noise

        got = tia_averaged_noise(self, source) if buffer is None else tia_averaged_noise(self, source, buffer=buffer)
        return float(got.averaged_a_per_rthz)

    def without_noise(self) -> "ShuntFeedbackTia":
        """R_F at 0 K, for a stated figure that is the whole TIA's noise, R_F's included.

        Raises
        ------
        ValueError
            An amplifier noise given (e_n, i_n, a gate current, an output stage's): beside the stated figure it would count it twice.
        """
        others = [k for k, v in (("e_n_v_per_rthz", self.e_n_v_per_rthz), ("i_n_a_per_rthz", self.i_n_a_per_rthz),
                                 ("i_gate_a", self.i_gate_a), ("e_out_v_per_rthz", self.e_out_v_per_rthz)) if v]
        if others:
            raise ValueError(f"{', '.join(others)} given beside it would count it twice")
        return dataclasses.replace(self, temperature_k=0.0)

    def noise_double_count(self) -> str:
        """Both an input current noise i_n and a gate current's shot noise: a data sheet's i_n often holds that shot noise already."""
        if self.i_n_a_per_rthz > 0 and self.i_gate_a > 0:
            return ("its circuit has both an input current noise i_n and a gate current's shot noise (i_gate_a); a data sheet's i_n "
                    "often holds that shot noise already, so it may be counted twice: give it in one")
        return ""

    def values(self) -> tuple:
        """Its values, ``((name, value, unit), ...)``: R_F, A0, f_A, C_pd, C_in, C_F, and its noise values."""
        units = (("r_f_ohm", "ohm"), ("a0", "V/V"), ("f_a_hz", "Hz"), ("c_pd_f", "F"), ("c_in_f", "F"), ("c_f_f", "F"),
                 ("e_n_v_per_rthz", "V/rtHz"), ("e_n_corner_hz", "Hz"), ("i_n_a_per_rthz", "A/rtHz"), ("i_gate_a", "A"),
                 ("e_out_v_per_rthz", "V/rtHz"), ("temperature_k", "K"))
        return tuple((n, float(getattr(self, n)), u) for n, u in units)

    def response_figures(self) -> tuple:
        """R_T, the bandwidth, f0, Q, the peaking, the input resistance and the gain-bandwidth product, from the circuit."""
        return (("z_t_ohm", self.dc_transimpedance_ohm, "ohm"), ("bandwidth_hz", self.bandwidth_hz, "Hz"),
                ("f0_hz", self.natural_frequency_hz, "Hz"), ("q", self.q, ""), ("peaking_db", self.peaking_db, "dB"),
                ("input_resistance_ohm", self.input_resistance_ohm, "ohm"), ("gain_bandwidth_hz", self.gain_bandwidth_hz, "Hz"))

    def given(self) -> tuple:
        """The names of :meth:`values` given, not derived by :meth:`from_response`."""
        return tuple(n for n, _, _ in self.values() if n not in self.derived)


@dataclass(frozen=True)
class OutputBuffer:
    """A TIA's output stage after its loop: a gain G and one pole, with its own input voltage noise.

    Parameters
    ----------
    gain : float, default 1
        G, V/V, above 0: the TIA's whole transimpedance is the loop's R_T times G.
    bandwidth_hz : float, optional
        Its pole's -3 dB frequency; None: none (a flat gain).
    e_n_v_per_rthz : float, default 0
        Its input voltage noise, white, V/sqrt(Hz): at the output e_n^2 abs(G H_b(f))^2, band-limited by its pole.

    Examples
    --------
    >>> b = OutputBuffer(2.5, 100e9)
    >>> round(float(abs(b.response(np.array([100e9]))[0])) ** 2, 12), b.zpk().gain > 0
    (3.125, True)
    """

    gain: float = 1.0
    bandwidth_hz: float | None = None
    e_n_v_per_rthz: float = 0.0

    def __post_init__(self):
        if not self.gain > 0 or not self.e_n_v_per_rthz >= 0 or (self.bandwidth_hz is not None and not self.bandwidth_hz > 0):
            raise ValueError("an output buffer's gain and pole are above 0 and its noise 0 or more")

    def zpk(self) -> Zpk:
        """G / (1 + s / w_b) as zeros, poles (rad/s) and gain; G alone with no pole."""
        if self.bandwidth_hz is None:
            return Zpk(np.zeros(0), np.zeros(0), float(self.gain))
        w = 2 * math.pi * float(self.bandwidth_hz)
        return Zpk(np.zeros(0), np.array([-w]), float(self.gain) * w)

    def response(self, f_hz) -> np.ndarray:
        """G H_b(j 2 pi f), the analog response."""
        f = np.asarray(f_hz, dtype=float)
        return float(self.gain) / (1.0 + (0.0 if self.bandwidth_hz is None else 1j * f / float(self.bandwidth_hz)))

    def noise_parts(self) -> tuple:
        """``((e_n^2, zpk), ...)``: its own noise at its output is e_n^2 abs(that zpk)^2; empty with none (as :class:`GainStages`
        gives each stage's)."""
        return ((float(self.e_n_v_per_rthz) ** 2, self.zpk()),) if float(self.e_n_v_per_rthz) > 0 else ()


@dataclass(frozen=True)
class QuotedSource:
    """The source a TIA's figures were quoted with: a data sheet's bandwidth, transimpedance and input-referred noise
    are front-end figures, measured with a stated photodiode capacitance at the pin and sometimes a bond. The photocurrent flows
    beside the capacitance, so with a bond it reaches the pin through 1 / (1 + s^2 L C_pd): its
    response is a link's section of the same parts, the photodiode's port with C_pd and the bond per leg.

    Parameters
    ----------
    c_pd_f : float
        The photodiode's capacitance at the pin, F.
    l_bond_h : float, default 0
        A bond wire's inductance between them, per leg, H; 0: none stated.
    note : str, default ""
        Where it comes from: stated by the data sheet, or the design's assumption.

    Examples
    --------
    >>> QuotedSource(40e-15, note="assumed").l_bond_h
    0.0
    """

    c_pd_f: float
    l_bond_h: float = 0.0
    note: str = ""

    def __post_init__(self):
        if not (self.c_pd_f >= 0 and self.l_bond_h >= 0):
            raise ValueError("a quoted source's capacitance and inductance are 0 or more")


def natural_frequency_for_bandwidth(bandwidth_hz: float, q: float) -> float:
    """f0 of a second-order low-pass whose -3 dB frequency is ``bandwidth_hz`` at Q: f_3dB = f0 sqrt(u + sqrt(u^2 + 1)),
    u = 1 - 1 / (2 Q^2), so f0 = f_3dB for a Butterworth response (Q = 1 / sqrt(2)).

    Examples
    --------
    >>> round(natural_frequency_for_bandwidth(40e9, 2 ** -0.5) / 1e9, 12)
    40.0
    """
    if not (bandwidth_hz > 0 and q > 0):
        raise ValueError(f"the bandwidth and Q are above 0, not {bandwidth_hz!r} and {q!r}")
    u = 1.0 - 1.0 / (2.0 * float(q) ** 2)
    return float(bandwidth_hz) / math.sqrt(u + math.sqrt(u * u + 1.0))


def q_for_peaking(peaking_db: float) -> float:
    """The Q of a second-order low-pass whose largest gain over its DC gain is ``peaking_db``: M = Q / sqrt(1 - 1 / (4 Q^2)) for
    Q above 1 / sqrt(2), so Q^2 = (M^2 + M sqrt(M^2 - 1)) / 2.

    Raises
    ------
    ValueError
        A peaking of 0 dB or less: every Q at or below 1 / sqrt(2) has none, so it names no Q (give Q).

    Examples
    --------
    >>> t = ShuntFeedbackTia(400.0, 8.0, 20e9, c_pd_f=100e-15)
    >>> round(t.peaking_db, 4), abs(q_for_peaking(t.peaking_db) - t.q) < 1e-12
    (1.9267, True)
    """
    if not peaking_db > 0:
        raise ValueError(f"a peaking of {peaking_db!r} dB names no Q (every Q at or below 1/sqrt(2) has none): give Q")
    m = 10.0 ** (float(peaking_db) / 20.0)
    return math.sqrt((m * m + m * math.sqrt(m * m - 1.0)) / 2.0)


def _whole_polynomial(y: float, q: float, r2: float) -> np.ndarray:
    """g(v) = 1 / abs(H(f))^2 of a second-order low-pass times one pole, in v = (f / BW)^2, its coefficients highest first: the loop's
    (1 - y v)^2 + y v / Q^2, y = (BW / f0)^2, times the pole's 1 + r2 v, r2 = (BW / f_b)^2."""
    b = y / (q * q) - 2.0 * y
    return np.array([y * y * r2, y * y + b * r2, b + r2, 1.0])


def whole_response_figures(f0_hz: float, q: float, pole_hz: float | None) -> tuple[float, float]:
    """The -3 dB frequency and the peaking, dB, of a second-order low-pass (natural frequency ``f0_hz``, ``q``) times one pole at
    ``pole_hz`` (None: none), in closed form: with v = f^2, 1 / abs(H)^2 is a cubic in v, its first root where it reaches 2 the
    -3 dB point and its least value over v above 0 (at a root of its derivative, a quadratic) the peaking (0 where it has none).

    Examples
    --------
    >>> f3, pk = whole_response_figures(40e9, 2 ** -0.5, None)
    >>> round(f3 / 1e9, 9), pk
    (40.0, 0.0)
    >>> f3, pk = whole_response_figures(40e9, 2.0, None)
    >>> abs(pk - 20 * math.log10(2.0 / math.sqrt(1 - 1 / 16))) < 1e-9
    True
    """
    f0 = float(f0_hz)
    poly = _whole_polynomial(1.0, float(q), 0.0 if pole_hz is None else (f0 / float(pole_hz)) ** 2)    # v = (f / f0)^2 here
    roots = np.roots(poly - np.array([0.0, 0.0, 0.0, 2.0]))         # np.roots drops a leading 0 (no pole: a quadratic)
    v1 = min(float(r.real) for r in roots if abs(r.imag) <= 1e-9 * max(1.0, abs(r)) and r.real > 0)
    d = np.polyder(poly)
    while d.size > 1 and d[0] == 0:
        d = d[1:]
    crit = [float(r.real) for r in np.roots(d) if abs(r.imag) <= 1e-12 * max(1.0, abs(r)) and r.real > 0]
    g_min = min([1.0] + [float(np.polyval(poly, v)) for v in crit])
    return f0 * math.sqrt(v1), 0.0 if g_min >= 1.0 else -10.0 * math.log10(g_min)


def loop_under_pole(bandwidth_hz: float, pole_hz: float, *, q: float | None = None,
                    peaking_db: float | None = None) -> tuple[float, float]:
    """The second-order loop ``(f0, Q)`` whose response times one pole at ``pole_hz`` is a response of -3 dB frequency
    ``bandwidth_hz`` (a TIA's output buffer pole, the quoted figures the whole TIA's).

    With Q given, it stays the loop's own and f0 is in closed form: abs(H)^2 is 1/2 at the bandwidth where
    ((1 - y)^2 + y / Q^2) (1 + (BW / f_b)^2) = 2, y = (BW / f0)^2, a quadratic in y whose one positive root is taken (the pole
    above the bandwidth makes the product of its roots negative). That root, y above k = 2 - 1 / Q^2, makes the bandwidth the
    response's first -3 dB point: 1 / abs(H)^2 - 2, a cubic in (f / BW)^2 below 0 at DC, could cross 0 three times only with its
    v^2 coefficient y^2 + k' y r2 below 0 (k' = 1 / Q^2 - 2, r2 = (BW / f_b)^2), so y below k r2, under k. With the peaking given,
    it is the whole response's, and Q is solved so it holds (bisection on Q, each Q's f0 in that closed form, the peaking in closed
    form by :func:`whole_response_figures`). With no pole the loop is the response (:func:`natural_frequency_for_bandwidth`,
    :func:`q_for_peaking`).

    Parameters
    ----------
    bandwidth_hz, pole_hz : float
        The response's -3 dB frequency and the pole's, Hz, the pole above the bandwidth.
    q, peaking_db : float
        The loop's Q, or the whole response's peaking in dB (above 0): give one.

    Returns
    -------
    tuple of float
        f0 (Hz) and Q of the loop.

    Raises
    ------
    ValueError
        Not one of ``q`` and ``peaking_db``, a value out of range, a pole at or below the bandwidth, or a peaking no loop reaches
        with Q up to 1e4, each with the reason.

    Examples
    --------
    A Butterworth loop under a pole at 1.5 times the bandwidth: its f0 rises by 1 / sqrt(y), y^2 = 2 / (1 + 1 / 1.5^2) - 1:

    >>> f0, q = loop_under_pole(40e9, 60e9, q=2 ** -0.5)
    >>> round(f0 / 1e9, 4), round(f0 / 40e9 - (2 / (1 + 1 / 2.25) - 1) ** -0.25, 12)
    (50.7929, 0.0)
    """
    from scipy.optimize import brentq

    if (q is None) == (peaking_db is None):
        raise ValueError("give the loop's q or the response's peaking_db, one of them")
    bw = None if bandwidth_hz is None else float(bandwidth_hz)
    fb = float(pole_hz)
    if bw is None or not (bw > 0 and math.isfinite(bw)):
        raise ValueError(f"the response's bandwidth_hz is above 0 and finite, not {bandwidth_hz!r}: a buffer's pole is placed "
                         "against it")
    if not (fb > 0 and math.isfinite(fb)):
        raise ValueError(f"the buffer's pole is above 0 and finite, not {pole_hz!r}")
    if not fb > bw:
        raise ValueError(f"a buffer's pole at {fb:.6g} Hz, at or below the response's bandwidth {bw:.6g} Hz, alone takes the "
                         "response to -3 dB at its own frequency: no loop holds the bandwidth without peaking over it; place the pole "
                         "above the bandwidth (1.5 times)")
    c = 2.0 / (1.0 + (bw / fb) ** 2)

    def f0_of(qq: float) -> float:
        b = 2.0 - 1.0 / (qq * qq)
        y = 0.5 * (b + math.sqrt(b * b + 4.0 * (c - 1.0)))
        return bw / math.sqrt(y)

    if q is not None:
        q = float(q)
        if not (q > 0 and math.isfinite(q)):
            raise ValueError(f"Q is above 0 and finite, not {q!r}")
    else:
        if not peaking_db > 0:
            raise ValueError(f"a peaking of {peaking_db!r} dB names no response (every loop of Q at or below 1/sqrt(2) under a "
                             "pole has none): give the loop's Q")
        want = float(peaking_db)
        lo, hi = 2 ** -0.5, 1.0
        while whole_response_figures(f0_of(hi), hi, fb)[1] < want:
            lo, hi = hi, 2.0 * hi
            if hi > 1e4:
                raise UnrealizableResponse(f"no loop of Q up to 1e4 gives a peaking of {want:.6g} dB under a pole at {fb:.6g} Hz")
        q = float(brentq(lambda x: whole_response_figures(f0_of(x), x, fb)[1] - want, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=500))
    return f0_of(q), q


def feedback_capacitance_for_q(q: float, *, r_f_ohm: float, a0: float, f_a_hz: float, c_t_f: float) -> float:
    """The C_F that gives a shunt-feedback TIA the response's Q, on the branch where more C_F lowers Q ([T] section 3's design).

    Q(C_F)^2 d1^2 = d0 d2 (module notes) is a quadratic in C_F; of its two roots this is the larger, where Q falls as C_F grows.

    Parameters
    ----------
    q : float
        The Q wanted, above 0: 1 / sqrt(2) for a Butterworth response, 1 / sqrt(3) for a Bessel one ([P] slide 17).
    r_f_ohm, a0, f_a_hz, c_t_f : float
        As :class:`ShuntFeedbackTia` takes them (f_a_hz finite).

    Returns
    -------
    float
        C_F, F, at least 0.

    Raises
    ------
    ValueError
        No C_F of 0 or more gives ``q`` on that branch: Q at C_F = 0 is already below it, or the quadratic has no real root.

    Examples
    --------
    >>> c_f = feedback_capacitance_for_q(2 ** -0.5, r_f_ohm=310e3, a0=1e4, f_a_hz=175e3, c_t_f=203.8e-12)
    >>> round(c_f * 1e15, 1), round(ShuntFeedbackTia(310e3, 1e4, 175e3, c_pd_f=203.8e-12, c_f_f=c_f).q, 12)
    (325.4, 0.707106781187)
    """
    if not q > 0 or not math.isfinite(f_a_hz):
        raise ValueError("Q is above 0 and the amplifier has a pole (a finite f_a_hz)")
    w_a = 2 * math.pi * float(f_a_hz)
    a = float(a0) + 1.0
    b = float(c_t_f) + 1.0 / (float(r_f_ohm) * w_a)
    k = a / float(r_f_ohm) / w_a
    q2 = float(q) ** 2
    disc = k * k - 4 * q2 * a * k * (b - a * float(c_t_f))
    if disc < 0:
        raise ValueError(f"no C_F gives Q = {q:g}: the quadratic has no real root")
    x = ((k - 2 * q2 * a * b) + math.sqrt(disc)) / (2 * q2 * a * a)
    if x < 0:
        raise ValueError(f"no C_F of 0 or more gives Q = {q:g} where Q falls with C_F: Q at C_F = 0 is "
                         f"{ShuntFeedbackTia(r_f_ohm, a0, f_a_hz, c_pd_f=c_t_f).q:.6g}")
    return float(x)


@dataclass(frozen=True)
class GainStages:
    """A TIA's gain stages after its loop, in signal order: each an :class:`OutputBuffer`, its gain, pole and own input
    voltage noise. The whole transimpedance is the loop's R_T times their gains. One stage is that :class:`OutputBuffer` itself (use
    :func:`gain_stages`, which gives it), so the one-stage TIA is the one before the decision, to the bit.

    Parameters
    ----------
    stages : tuple of OutputBuffer
        Two or more.

    Examples
    --------
    >>> g = GainStages((OutputBuffer(2.0, 80e9, 1e-9), OutputBuffer(2.0, 80e9, 1e-9)))
    >>> g.gain, round(float(abs(g.response(np.array([80e9]))[0])), 6), g.bandwidth_hz
    (4.0, 2.0, 80000000000.0)
    """

    stages: tuple

    def __post_init__(self):
        object.__setattr__(self, "stages", tuple(self.stages))
        if len(self.stages) < 2 or not all(isinstance(b, OutputBuffer) for b in self.stages):
            raise ValueError("gain stages are two or more OutputBuffers (one stage is the OutputBuffer itself)")

    @property
    def gain(self) -> float:
        """The stages' gains' product."""
        return float(np.prod([float(b.gain) for b in self.stages]))

    @property
    def bandwidth_hz(self) -> float | None:
        """The lowest of the stages' poles, Hz; None with none."""
        poles = [float(b.bandwidth_hz) for b in self.stages if b.bandwidth_hz is not None]
        return min(poles) if poles else None

    @property
    def poles_hz(self) -> tuple:
        """Each stage's pole that it has, Hz."""
        return tuple(float(b.bandwidth_hz) for b in self.stages if b.bandwidth_hz is not None)

    @property
    def e_n_v_per_rthz(self) -> float:
        """The stages' own noise referred to the first stage's input at DC, sqrt(sum e_k^2 / (G_1 ... G_(k-1))^2), V/sqrt(Hz)."""
        total, g = 0.0, 1.0
        for b in self.stages:
            total += float(b.e_n_v_per_rthz) ** 2 / (g * g)
            g *= float(b.gain)
        return math.sqrt(total)

    def zpk(self) -> Zpk:
        """The stages' product as zeros, poles (rad/s) and gain."""
        poles, gain = [], 1.0
        for b in self.stages:
            z = b.zpk()
            poles.extend(z.poles_rad_s)
            gain *= z.gain
        return Zpk(np.zeros(0), np.array(poles), gain)

    def response(self, f_hz) -> np.ndarray:
        """The stages' product, G_1 H_1 ... G_n H_n."""
        out = np.ones(np.shape(f_hz), dtype=complex)
        for b in self.stages:
            out = out * b.response(f_hz)
        return out

    def noise_parts(self) -> tuple:
        """``((e_k^2, zpk of stages k to n), ...)`` for each stage with noise: its own noise at the output is e_k^2 abs(that)^2."""
        out = []
        for k, b in enumerate(self.stages):
            if float(b.e_n_v_per_rthz) > 0:
                rest = self.stages[k:]
                z = rest[0].zpk() if len(rest) == 1 else GainStages(rest).zpk()
                out.append((float(b.e_n_v_per_rthz) ** 2, z))
        return tuple(out)

    def noise_density(self, f_hz) -> np.ndarray:
        """The stages' own noise at the output, sum e_k^2 abs(G_k H_k ... G_n H_n)^2, V^2/Hz."""
        f = np.asarray(f_hz, dtype=float)
        out = np.zeros(f.shape)
        for k, b in enumerate(self.stages):
            if float(b.e_n_v_per_rthz) > 0:
                tail = np.ones(f.shape, dtype=complex)
                for c in self.stages[k:]:
                    tail = tail * c.response(f)
                out += float(b.e_n_v_per_rthz) ** 2 * np.abs(tail) ** 2
        return out

    def own_noise_v2(self) -> float:
        """The integral of :meth:`noise_density` over every frequency, V^2 (adaptive quadrature; each stage with noise needs a pole
        after it, else the integral has no bound)."""
        from scipy.integrate import quad

        for k, b in enumerate(self.stages):
            if float(b.e_n_v_per_rthz) > 0 and all(c.bandwidth_hz is None for c in self.stages[k:]):
                raise ValueError("a stage with noise of its own and no pole after it has no bounded output noise: give it a pole")
        if not any(float(b.e_n_v_per_rthz) > 0 for b in self.stages):
            return 0.0
        knee = 50.0 * max(self.poles_hz)
        lo = quad(lambda x: float(self.noise_density(np.array([x]))[0]), 0.0, knee, epsabs=0.0, epsrel=1e-12, limit=2000,
                  points=self.poles_hz)[0]
        hi = quad(lambda x: float(self.noise_density(np.array([knee / x]))[0]) * knee / x ** 2 if x > 0 else 0.0, 0.0, 1.0,
                  epsabs=0.0, epsrel=1e-12, limit=2000)[0]
        return lo + hi


def gain_stages(stages):
    """The stages after a loop as one object: None for none, the :class:`OutputBuffer` itself for one, :class:`GainStages` for more.

    Examples
    --------
    >>> b = OutputBuffer(4.0, 52.5e9)
    >>> gain_stages([b]) is b, gain_stages([]) is None
    (True, True)
    """
    stages = tuple(stages)
    if not stages:
        return None
    return stages[0] if len(stages) == 1 else GainStages(stages)


@dataclass(frozen=True)
class NortonSource:
    """The network before a TIA's pin as its Norton equivalent there: ``norton(f_hz)`` gives a
    :class:`~linkelf.core.signal.analog.network.Norton` on ``f_hz``, Y_s(f) and H(f), exact per frequency (from the chain matrices
    of the source's port and every piece, :func:`~linkelf.core.signal.analog.network.norton_at_port`). ``capacitance_f``, where the
    whole network is one capacitance (every piece and the source a capacitance to ground), is their sum: the closed form's loading.

    Parameters
    ----------
    norton : callable
        ``norton(f_hz)`` to a Norton.
    capacitance_f : float, optional
    note : str, default ""

    Examples
    --------
    >>> from linkelf.core.signal.analog.network import Norton
    >>> src = NortonSource(lambda f: Norton(2j * np.pi * np.asarray(f) * 60e-15, np.ones(np.shape(f))), capacitance_f=60e-15)
    >>> complex(src.norton(np.array([0.0])).h[0])
    (1+0j)
    """

    norton: object
    capacitance_f: float | None = None
    note: str = ""


def _scan_basins(scored) -> list:
    """The basins of a scan's scores: each run of equal finite scores below the scores either side of it, by the
    run's first index, in order. An end of the scan counts as higher.

    >>> _scan_basins([math.inf, 1.0, 2.0, 0.5, 0.5, 3.0, 1.0])
    [1, 3, 6]
    """
    v = [float(x) for x in scored]
    out, i, n = [], 0, len(v)
    while i < n:
        j = i
        while j + 1 < n and v[j + 1] == v[i]:
            j += 1
        if math.isfinite(v[i]) and (i == 0 or v[i] < v[i - 1]) and (j == n - 1 or v[i] < v[j + 1]):
            out.append(i)
        i = j + 1
    return out


class NetworkFit(NamedTuple):
    """What :meth:`ShuntFeedbackTia.from_network` gives: the circuit and how close its chain is to the response.

    Attributes
    ----------
    circuit : ShuntFeedbackTia
        Referred to its pin.
    residual_rms_db, residual_max_db : float
        The RMS and the largest abs of the dB difference between the chain and the target response up to twice the bandwidth.
    f0_hz, q : float
        The target loop's natural frequency and Q (:func:`loop_for_post`).
    closed_form : bool
        True where the source is a capacitance and the closed form gave the circuit.
    input_resistance_ohm : float
        The circuit's R_F / (A0 + 1).
    """

    circuit: object
    residual_rms_db: float
    residual_max_db: float
    f0_hz: float
    q: float
    closed_form: bool
    input_resistance_ohm: float


def loop_for_post(bandwidth_hz: float, post=None, *, q: float | None = None, peaking_db: float | None = None) -> tuple:
    """The second-order loop ``(f0, Q)`` whose response times the stages after it (``post``) has its -3 dB point at ``bandwidth_hz``:
    no stages, the loop alone (:func:`natural_frequency_for_bandwidth`, :func:`q_for_peaking`); one stage
    with a pole, :func:`loop_under_pole`; several, f0 solved for the loop's Q (Brent's method), or Q for the whole peaking
    (bisection), as :func:`loop_under_pole` does for one.

    Examples
    --------
    >>> f0, q = loop_for_post(40e9, OutputBuffer(1.0, 60e9), q=2 ** -0.5)
    >>> (f0, q) == loop_under_pole(40e9, 60e9, q=2 ** -0.5)
    True
    >>> f0, q = loop_for_post(40e9, GainStages((OutputBuffer(2.0, 120e9), OutputBuffer(2.0, 120e9))), q=2 ** -0.5)
    >>> round(f0 / 1e9, 3)
    45.078
    """
    from scipy.optimize import brentq

    if (q is None) == (peaking_db is None):
        raise ValueError("give the loop's q or the response's peaking_db, one of them")
    bw = float(bandwidth_hz)
    if post is None or post.bandwidth_hz is None:
        qq = q_for_peaking(peaking_db) if q is None else float(q)
        return natural_frequency_for_bandwidth(bw, qq), qq
    if isinstance(post, OutputBuffer):
        return loop_under_pole(bw, post.bandwidth_hz, q=q, peaking_db=peaking_db)
    if not post.bandwidth_hz > bw:
        raise ValueError(f"a stage's pole at {post.bandwidth_hz:.6g} Hz, at or below the bandwidth {bw:.6g} Hz: place every pole "
                         "above it")
    p0 = abs(post.response(np.array([0.0]))[0])
    pb = abs(post.response(np.array([bw]))[0]) / p0

    def mag(f0, qq, f):
        x = f / f0
        return abs(1.0 / (1.0 - x * x + 1j * x / qq))

    def f0_of(qq):
        return float(brentq(lambda f0: mag(f0, qq, bw) * pb - 2 ** -0.5, bw * 1e-3, bw * 1e4, xtol=1e-6, rtol=1e-15, maxiter=500))

    if q is not None:
        qq = float(q)
        if not (qq > 0 and math.isfinite(qq)):
            raise ValueError(f"Q is above 0 and finite, not {qq!r}")
        return f0_of(qq), qq
    want = float(peaking_db)

    def peaking(qq):
        f0 = f0_of(qq)
        f = bw * np.linspace(0.0, 3.0, 3001)
        m = np.array([mag(f0, qq, x) for x in f]) * np.abs(post.response(f)) / p0
        return 20 * math.log10(m.max())

    lo, hi = 2 ** -0.5, 1.0
    while peaking(hi) < want:
        lo, hi = hi, 2.0 * hi
        if hi > 1e4:
            raise UnrealizableResponse(f"no loop of Q up to 1e4 gives a peaking of {want:.6g} dB under these stages")
    qq = float(brentq(lambda x: peaking(x) - want, lo, hi, xtol=1e-12, maxiter=300))
    return f0_of(qq), qq



# ------------------------------------------------------------------ devices from the process

class AmplifierBeyondProcessWarning(LinkElfWarning):
    """A TIA's core amplifier asks for a gain-bandwidth product A0 f_A above what one stage of the process gives, alpha f_T:
    a one-pole core beyond the process is not a circuit. Warned, not refused, where the TIA is built from its response
    alone."""


class StageChain(NamedTuple):
    """Gain stages sized from the die, from the last back (:meth:`MultiStageTia.chain`).

    Attributes
    ----------
    post : OutputBuffer, GainStages or None
        The stages (one an OutputBuffer), None with none.
    g_m_s : tuple
        Each stage's transconductance, S.
    c_in_f : float
        The first stage's input, F: the load it puts on the stage before it.
    stages : tuple
        The :class:`~linkelf.core.signal.analog.gain_stage.GainStage` of each.
    """

    post: object
    g_m_s: tuple
    c_in_f: float
    stages: tuple = ()


class TiaRealization(NamedTuple):
    """A :class:`MultiStageTia` realized on a network.

    Attributes
    ----------
    circuit : ShuntFeedbackTia
        The front end.
    post : OutputBuffer, GainStages or None
        The stages after it.
    fit : NetworkFit
        The front end's solve on the network.
    values : dict
        The free variables it was realized at (``a0`` the solve's where not given).
    figures : dict
        Derived: ``g_m_s`` (the core's input device), ``e_n_v_per_rthz``, ``c_in_f``, ``core_gbw_hz`` (what the process gives it),
        ``core_gbp_hz`` (A0 f_A, what it takes), ``stage_g_m_s``, ``stage_gains``, ``power_w``, ``r_f_ohm``, ``a0``, ``f_a_hz``.
    """

    circuit: object
    post: object
    fit: object
    values: dict
    figures: dict


#: the TIA's core in its loop (the topologies)
CORE_TOPOLOGIES = ("loaded_inverter", "inverter")


@dataclass(frozen=True)
class MultiStageTia:
    """A TIA's system level over its circuit, its devices from the die.

    The whole DC transimpedance ``r_t_ohm``, the bandwidth and the loop's Q are the system level's. Below it a shunt-feedback front
    end and ``stages`` gain stages after it, the topology of each from the literature (Patel et al., IEEE JSSC 2022, a three-stage
    inverter TIA: a self-biased inverter in the loop, the single-stage core chosen there for its noise, then inverter
    transconductors into shunt-feedback loads):

    - the core, by ``core_topology``: ``"inverter"`` a self-biased inverter, its DC gain the devices' A_v0, its noise both devices'
      channel noise, 4 k T gamma_noise / g_m; ``"loaded_inverter"`` (the default) the same inverter with a load resistor that sets
      its gain below A_v0, the A0 whose loop is closest to the target's shape (a bare inverter's A0 fixes the loop's Q, and at the
      micro-ring design's capacitances no 35 GHz Butterworth loop has A0 = 20), its load G_L = g_m / A0 - g_m / A_v0 - 1 / R_F
      (R_F loads the core's output beside r_o: a nodal solve of the device-level core puts the loop's DC transimpedance 12 % high
      without it and 1.7 % with it, R_F's feedforward the rest), its load's noise 4 k T G_L / g_m^2 added (Eq. 4.8
      single-ended, R_F's own counted as the loop's); a bare inverter's A0 is g_m / (g_m / A_v0 + 1 / R_F), found with R_F as a
      fixed point; either way its gate's C_gs at the pin beside ``c_fixed_f``, its C_gd across R_F (the loop's C_F), A0 f_A at most
      what its g_m gives into its load, g_m / (2 pi (C_L + C_dd)) (Eq. 4.2; a slower core is the same device with more load), C_L
      the first stage's input, the node's wiring and R_F's parasitic. The loop's model (an amplifier of no output impedance, C_F
      and R_F not loading it) reads the response near the bandwidth above the device-level circuit's (10 % at 35 GHz in the
      block tests' case): C_gd's and R_F's feedforward, which the nodal solve holds. The noise's conversion to the input sees
      C_D + C_fixed + C_gs + C_gd, not the Miller (1 + A) C_gd (the block tests' nodal solve with the channel
      noise as a drain current confirms it for a single-stage core and shows a cascaded core's first C_gd Miller-multiplied by
      that stage's gain alone);
    - the stages, each of gain ``post_gain ** (1 / stages)`` and pole ``stage_pole_ratio`` times the bandwidth, by
      ``stage_topology`` (``"loaded_inverter"`` by default, :data:`~linkelf.core.signal.analog.gain_stage.STAGE_TOPOLOGIES`), sized
      from the last back (the last drives ``c_out_f``; each earlier one the next one's input), their response the product of their
      poles.

    Free for a realization: the TIA's input capacitance (its noise falls as its gate adds to the pin's capacitance: the
    capacitive-matching trade, the optimum near C_in = C_D at a fixed f_T), the stages' gain ``post_gain`` (the front end's R_T is ``r_t_ohm / post_gain``) and, where allowed, their number and
    pole ratio. R_F, A0 and f_A follow on the exact network before the pin (:meth:`ShuntFeedbackTia.from_network`).

    Parameters
    ----------
    r_t_ohm, bandwidth_hz, q : float
        The system level.
    die : DeviceFigures
    c_fixed_f : float
        The TIA's input capacitance its core's size does not move (its own pad and input wiring), F.
    c_in_f : float
        The TIA's input capacitance the solve starts from, F (above ``c_fixed_f``).
    noise_excess : float, default 3.75
        The core's channel noise over the die's ideal, ``X`` in e_n^2 = X 4 k T gamma_noise / (omega_T C_in) with C_in the TIA's
        whole input capacitance (its gate and ``c_fixed_f``), omega_T and gamma_noise the die's: a calibration to published TIAs,
        stated as one factor. 3.75 puts f_T / (gamma_noise X) at 80 GHz on a die of f_T 300 GHz and gamma_noise 1 (published
        CMOS front ends' f_T,eff / gamma over the whole input).
    stages : int, default 2
    post_gain : float, default 4
        The stages' gain the solve starts from.
    stage_pole_ratio : float, default 2.5
        Each stage's pole over the bandwidth.
    stage_topology : str, default "loaded_inverter"
    core_topology : {"loaded_inverter", "inverter"}, default "loaded_inverter"
    c_out_f, c_wire_f, c_rf_par_f : float
        What the last stage drives; each internal node's wiring; R_F's parasitic at the core's output, F.
    i_n_a_per_rthz : float, default 0
    c_in_range : tuple, default (12e-15, 60e-15)
        The TIA's input capacitance's bounds, F.
    post_gain_max : float, default 16
    stages_max : int, default 0
        Above 1, the number of stages is free from 1 to it (gain per stage falls as stages are added, and with it each stage's
        Miller load on the one before: the chain's input shrinks backwards where its gain per stage is low).
    pole_ratio_range : tuple, default ()
        ``(low, high)``: the stages' pole ratio free between them.
    power_max_w : float, default inf
        The bound on the devices' supply power.
    shape_tolerance_db : float, default inf
        The RMS dB difference from the target's shape up to twice the bandwidth a realization may keep.

    Examples
    --------
    >>> from linkelf.core.signal.analog.network import Norton
    >>> from linkelf.core.signal.analog.gain_stage import DeviceFigures
    >>> src = NortonSource(lambda f: Norton(2j * np.pi * np.asarray(f) * 30e-15, np.ones(np.shape(f))), capacitance_f=30e-15)
    >>> t = MultiStageTia(1000.0, 35e9, 2 ** -0.5, DeviceFigures(300e9), c_fixed_f=10e-15, c_in_f=40e-15, c_out_f=20e-15,
    ...                   shape_tolerance_db=1.0)
    >>> r = t.realize({}, src)
    >>> round(r.figures["g_m_s"] * 1e3, 4), round(r.figures["c_in_f"] * 1e15, 3), round(r.figures["c_f_f"] * 1e15, 3)
    (56.5487, 31.0, 9.0)
    >>> round(r.figures["e_n_v_per_rthz"] * 1e9, 4)    # sqrt(4 k T / (2 pi 80 GHz 40 fF)) = 0.9078, its load adding
    0.9117
    """

    r_t_ohm: float
    bandwidth_hz: float
    q: float
    die: object
    c_fixed_f: float
    c_in_f: float
    noise_excess: float = 3.75
    stages: int = 2
    post_gain: float = 4.0
    stage_pole_ratio: float = 2.5
    stage_topology: str = "loaded_inverter"
    core_topology: str = "loaded_inverter"
    c_out_f: float = 20e-15
    c_wire_f: float = 0.0
    c_rf_par_f: float = 0.0
    i_n_a_per_rthz: float = 0.0
    c_in_range: tuple = (12e-15, 60e-15)
    post_gain_max: float = 16.0
    power_max_w: float = math.inf
    shape_tolerance_db: float = math.inf
    stages_max: int = 0
    pole_ratio_range: tuple = ()

    def __post_init__(self):
        from linkelf.core.signal.analog.gain_stage import STAGE_TOPOLOGIES, DeviceFigures

        if not isinstance(self.die, DeviceFigures):
            raise TypeError(f"a TIA's die is a DeviceFigures, not {type(self.die).__name__}")
        if isinstance(self.stages, bool) or int(self.stages) != self.stages or self.stages < 0:
            raise ValueError(f"stages is a whole number, 0 or more, not {self.stages!r}")
        if self.stages == 0 and self.post_gain != 1.0:
            raise ValueError("a TIA with no stages has no gain after its loop: post_gain 1")
        if self.stage_topology not in STAGE_TOPOLOGIES:
            raise ValueError(f"a stage's topology is one of {sorted(STAGE_TOPOLOGIES)}, not {self.stage_topology!r}")
        if self.core_topology not in CORE_TOPOLOGIES:
            raise ValueError(f"the core's topology is one of {CORE_TOPOLOGIES}, not {self.core_topology!r}")
        if not (self.r_t_ohm > 0 and self.bandwidth_hz > 0 and self.c_fixed_f >= 0 and self.c_in_f > self.c_fixed_f
                and self.stage_pole_ratio > 0 and self.noise_excess > 0):
            raise ValueError("a TIA's r_t_ohm, bandwidth, noise_excess and stage pole ratio are above 0, c_fixed_f 0 or more and "
                             "c_in_f above it")

    @property
    def f_t_eff_hz(self) -> float:
        """f_T,eff = f_T / (gamma_noise X), Hz: the frequency at which the core's channel noise over its whole input capacitance,
        e_n^2 C_in = 4 k T / (2 pi f_T,eff), is the die's with its excess (``noise_excess``)."""
        return float(self.die.f_t_hz) / (float(self.die.gamma_noise) * float(self.noise_excess))

    def chain(self, post_gain: float | None = None, stages: int | None = None, pole_ratio: float | None = None) -> StageChain:
        """The stages at ``post_gain`` (each its N-th root), ``stages`` of them at ``pole_ratio`` times the bandwidth (each absent,
        this TIA's), sized from the last back."""
        from linkelf.core.signal.analog.gain_stage import STAGE_TOPOLOGIES

        n = int(self.stages if stages is None else stages)
        if n == 0:
            return StageChain(None, (), 0.0, ())
        g = float(self.post_gain if post_gain is None else post_gain) ** (1.0 / n)
        pole = float(self.stage_pole_ratio if pole_ratio is None else pole_ratio) * float(self.bandwidth_hz)
        kind = STAGE_TOPOLOGIES[self.stage_topology]
        built = []
        load = float(self.c_out_f) + float(self.c_wire_f)
        for _ in range(n):
            st = kind.from_response(self.die, g, pole, load)
            built.append(st)
            load = st.c_in_f + float(self.c_wire_f)
        built.reverse()
        return StageChain(gain_stages([OutputBuffer(float(b.gain), float(b.pole_hz), b.e_n_v_per_rthz) for b in built]), tuple(b.g_m_s for b in built), float(built[0].c_in_f),
                          tuple(built))

    def core_load_f(self, chain: StageChain) -> float:
        """The core's load other than its own drain: the first stage's input (or the output's load with none), the wiring and R_F's
        parasitic, F."""
        first = chain.c_in_f if chain.stages else float(self.c_out_f)
        return first + float(self.c_wire_f) + float(self.c_rf_par_f)

    def free_variables(self, bounds=None) -> tuple:
        """``g_m`` (S) and, with stages, ``post_gain``; ``stages`` (a whole number from 1) where ``stages_max`` is above
        ``stages``'s floor of 1; ``stage_pole_ratio`` where ``pole_ratio_range`` is given; each bounded by ``bounds`` (name to
        ``(low, high[, source])``) or the system level's."""
        from linkelf.core.signal.analog.circuit_contract import FreeVariable

        b = dict(bounds or {})
        lo, hi = b.get("c_in_f", self.c_in_range)[:2]
        out = [FreeVariable("c_in_f", float(self.c_in_f), float(lo), float(hi), "F",
                            "the TIA's input capacitance: its core's size (capacitive matching)")]
        if self.stages > 0:
            lo, hi = b.get("post_gain", (1.0, self.post_gain_max))[:2]
            out.append(FreeVariable("post_gain", float(self.post_gain), float(lo), float(hi), "V/V", "the stages' gain"))
            if int(self.stages_max) > 1:
                lo, hi = b.get("stages", (1, int(self.stages_max)))[:2]
                out.append(FreeVariable("stages", int(self.stages), int(lo), int(hi), "", "the gain stages after the loop", True))
            if self.pole_ratio_range:
                lo, hi = b.get("stage_pole_ratio", tuple(self.pole_ratio_range))[:2]
                out.append(FreeVariable("stage_pole_ratio", float(self.stage_pole_ratio), float(lo), float(hi), "",
                                        "each stage's pole over the bandwidth"))
        return tuple(out)

    def realize(self, values, source, *, points: int = 128) -> TiaRealization:
        """The circuit on ``source`` (a :class:`NortonSource`) at ``values`` (``g_m``, ``post_gain``; each absent its seed): of the
        design's roots (:meth:`realize_roots`) the quieter of those that meet the system level and the bounds
        (:meth:`violations`: the shape, A0 f_A within the core's g_m, the core's load, the power), its noise at its input on
        ``source`` through the whole front end (:func:`~linkelf.core.noise.devices.front_end_noise`); where none meets them, the
        closest shape. Where the solve finds one root, as on every node of the micro-ring design (its smaller root needs R_T w0
        C_T below Q, there about 13 at 2.5D), it is that one.

        Raises
        ------
        UnrealizableResponse
            No f_A puts the front end's -3 dB point at the bandwidth within what the core's g_m gives; a stage past the die.
        """
        roots = self.realize_roots(values, source, points=points)
        if len(roots) == 1:
            return roots[0]
        from linkelf.core.noise.devices import front_end_noise

        ok = [r for r in roots if not self.violations(r)]
        if not ok:
            return roots[0]
        return min(ok, key=lambda r: front_end_noise(r.circuit, r.post, source, bandwidth_hz=self.bandwidth_hz).input_rms_a)

    def realize_roots(self, values, source, *, points: int = 128) -> tuple:
        """Each root of the design on ``source`` at ``values``: one realization per basin of the loop's shape
        over A0 (:meth:`ShuntFeedbackTia.from_network` with ``basins``), the closest shape first, each with its own load resistor
        and noise; its figures' ``basin`` its place and ``basins`` their number. A bare inverter's A0 is its devices', one root.

        Raises
        ------
        UnrealizableResponse
            As :meth:`realize`.
        """
        v = dict(values or {})
        c_tia = float(v.get("c_in_f", self.c_in_f))
        c_gg = c_tia - float(self.c_fixed_f)
        if not c_gg > 0:
            raise UnrealizableResponse(f"a TIA input of {c_tia:.6g} F leaves its core no gate beside its fixed {self.c_fixed_f:.6g} F")
        die = self.die
        g_m = die.omega_t * c_gg
        n_st = int(v.get("stages", self.stages))
        ratio = float(v.get("stage_pole_ratio", self.stage_pole_ratio))
        chain = self.chain(v.get("post_gain"), n_st, ratio)
        gain = 1.0 if chain.post is None else float(chain.post.gain)
        die = self.die
        gbw = die.gbw_hz(g_m, self.core_load_f(chain))
        c_in = float(self.c_fixed_f) + die.c_gs_f(g_m)
        c_f = die.c_gd_f(g_m)
        bare = self.core_topology == "inverter"
        a0 = float(die.a_v0)

        def solve(a_fixed, basins=False):
            return ShuntFeedbackTia.from_network(float(self.r_t_ohm) / gain, source, c_in_f=c_in, c_f_f=c_f,
                                                 bandwidth_hz=self.bandwidth_hz, q=self.q, post=chain.post,
                                                 i_n_a_per_rthz=self.i_n_a_per_rthz, temperature_k=die.temperature_k,
                                                 a0_range=(1.01, a0 * (1 - 1e-6)), gbp_hz=gbw, closed_form=False, points=points,
                                                 a0=a_fixed, basins=basins)

        if bare:              # the loop's A0 is the inverter's g_m over its r_o and R_F together: a fixed point in R_F
            a_try = a0
            for _ in range(12):
                fit = solve(a_try)
                a_new = g_m / (g_m / a0 + 1.0 / float(fit.circuit.r_f_ohm))
                if abs(a_new - a_try) <= 1e-9 * a_try:
                    break
                a_try = a_new
            fits = (fit,)
        else:
            fits = solve(v.get("a0"), basins=True)
        return tuple(self._realization(fit, v, chain, g_m, gbw, c_in, c_tia, c_gg, c_f, gain, n_st, ratio, bare, i, len(fits))
                     for i, fit in enumerate(fits))

    def _realization(self, fit, v, chain, g_m, gbw, c_in, c_tia, c_gg, c_f, gain, n_st, ratio, bare, basin, basins):
        """One root's realization: its load resistor, its core's noise, its figures (:meth:`realize_roots`)."""
        die, a0 = self.die, float(self.die.a_v0)
        a_core, r_f = float(fit.circuit.a0), float(fit.circuit.r_f_ohm)
        # the load resistor: the loop's A0 = g_m / (g_ds + G_L + 1 / R_F), R_F loading the core's output as much as its own r_o
        g_l = 0.0 if bare else g_m / a_core - g_m / a0 - 1.0 / r_f
        kt4 = 4 * constants.BOLTZMANN_J_PER_K * float(die.temperature_k)
        # the core's channel noise from the die over its whole input, e_n^2 = X 4 k T gamma_noise / (omega_T C_in) (X the excess,
        # noise_excess), written as 4 k T / (2 pi f_T,eff C_in) with f_T,eff = f_T / (gamma_noise X); and its load's,
        # 4 k T G_L / g_m^2 (Eq. 4.8 single-ended; R_F's own is the loop's)
        f_t_eff = self.f_t_eff_hz
        channel = kt4 / (2 * math.pi * f_t_eff * c_tia)
        e_n = math.sqrt(channel + kt4 * max(g_l, 0.0) / g_m ** 2)
        c = dataclasses.replace(fit.circuit, e_n_v_per_rthz=e_n)
        fit = fit._replace(circuit=c)
        core_power = 0.25 * g_m * float(die.v_star_v) * float(die.vdd_v)
        figures = {"g_m_s": g_m, "e_n_v_per_rthz": e_n, "c_in_f": c_in, "c_tia_f": c_tia, "c_gg_f": c_gg, "c_f_f": c_f,
                   "f_t_eff_hz": f_t_eff, "noise_excess": float(self.noise_excess),
                   "e_n_channel_v_per_rthz": math.sqrt(channel),
                   "core_gbw_hz": gbw, "core_gbp_hz": float(c.a0) * float(c.f_a_hz), "core_load_f": self.core_load_f(chain),
                   "core_power_w": core_power, "stage_topology": self.stage_topology, "stage_g_m_s": chain.g_m_s,
                   "stage_gains": tuple(float(b.gain) for b in chain.stages),
                   "stage_poles_hz": tuple(float(b.pole_hz) for b in chain.stages),
                   "stage_e_n_v_per_rthz": tuple(float(b.e_n_v_per_rthz) for b in chain.stages),
                   "stage_r_load_ohm": tuple(b.r_load_ohm for b in chain.stages),
                   "power_w": core_power + sum(b.power_w for b in chain.stages), "r_f_ohm": float(c.r_f_ohm), "a0": float(c.a0),
                   "f_a_hz": float(c.f_a_hz), "front_r_t_ohm": float(self.r_t_ohm) / gain, "post_gain": gain,
                   "core_topology": self.core_topology, "stages": n_st, "stage_pole_ratio": ratio,
                   "core_r_load_ohm": (1.0 / g_l if g_l > 0 else math.inf) if not bare else None,
                   "core_g_load_s": g_l, "basin": basin, "basins": basins}
        return TiaRealization(c, chain.post, fit, {**v, "c_in_f": c_tia, "post_gain": gain, "stages": n_st,
                                                   "stage_pole_ratio": ratio},
                              figures)

    def violations(self, r: TiaRealization) -> tuple:
        """``((reason, amount), ...)``: what a realization misses of the system level and the bounds, each with a measure of how far,
        for a solver's penalty."""
        out = []
        f = r.figures
        if r.fit.residual_rms_db > self.shape_tolerance_db:
            out.append((f"its shape is {r.fit.residual_rms_db:.4g} dB RMS from the target's, above {self.shape_tolerance_db:.4g} dB",
                        (r.fit.residual_rms_db - self.shape_tolerance_db) / max(self.shape_tolerance_db, 1e-3)))
        if f["core_gbp_hz"] > f["core_gbw_hz"] * (1 + 1e-9):
            out.append((f"A0 f_A {f['core_gbp_hz']:.6g} Hz above the {f['core_gbw_hz']:.6g} Hz its g_m gives into its load (Eq. 4.2)",
                        f["core_gbp_hz"] / f["core_gbw_hz"] - 1))
        if f["core_topology"] != "inverter" and f["core_g_load_s"] < 0:
            out.append((f"its R_F loads the core's output below the loop's A0 = {f['a0']:.6g} with no load resistor",
                        -f["core_g_load_s"] / f["g_m_s"] * f["a0"]))
        if f["power_w"] > self.power_max_w * (1 + 1e-12):
            out.append((f"its devices draw {f['power_w'] * 1e3:.6g} mW, above {self.power_max_w * 1e3:.6g} mW",
                        f["power_w"] / self.power_max_w - 1))
        return tuple(out)

    def check(self, r: TiaRealization) -> tuple:
        """What a realization misses (:meth:`violations`), each a reason; empty where it meets them."""
        return tuple(x for x, _ in self.violations(r))
