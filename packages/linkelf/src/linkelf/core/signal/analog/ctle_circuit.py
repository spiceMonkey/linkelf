"""A CTLE from its circuit: the source-degenerated differential pair and the passive RC equalizer, their transfer, their settings as
tables of circuit values, a cascade of pairs, and the pair's large-signal current.

Its noise, each source through its own transfer, is :func:`linkelf.core.noise.devices.ctle_noise` (a circuit's transfer
in :mod:`linkelf.core.signal`, its noise in :mod:`linkelf.core.noise`, as the VGA's and the TIA's are split). The pair's large-signal
law is :class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`.

References, cited as [P] and [J] below (paraphrased, never copied):

- [P] S. Palermo, "RX FIR & CTLE Equalization", lecture 18 of ECEN 689, High-Speed Links Circuits and Systems, Texas A&M University
  (2010): slides 11 to 15, the passive RC CTLE (its transfer, DC gain, high-frequency gain and peaking) and the active CTLE, a
  differential pair with RC source degeneration (its zero, two poles, DC gain, ideal peak gain and ideal peaking, after Gondi and
  Razavi, JSSC 2007), tuned by R_S and C_S.
- [J] K. Jung, Y. Lu and E. Alon, "Power Analysis and Optimization for High-Speed I/O Transceivers", 54th IEEE International Midwest
  Symposium on Circuits and Systems (MWSCAS), 2011, doi 10.1109/MWSCAS.2011.6026623, section III: the
  source-degenerated CTLE in circuit terms with its two poles set equal, its peak gain, zero and pole, its power from the current
  efficiency V* = 2 I_D / g_m, and the integrated thermal noise at its output in closed form, with its limit for a large boost.

**The active circuit** (:class:`SourceDegeneratedCtle`). Two input devices of transconductance g_m each; their sources joined by R_S in
parallel with C_S; each source fed by its own tail current source, I_T / 2 each; each drain loaded by R_D and a capacitance C_L to
ground. R_S and C_S are the **total** values between the two sources (the convention of [P]): the differential half circuit sees R_S / 2
and 2 C_S from its source to the virtual ground. [J] writes the half circuit's values, its R_S being R_S / 2 here and its C_S 2 C_S
here; its 1 + g_m R_S is 1 + g_m R_S / 2 here. R_D and C_L are each side's. Optionally each device has an output resistance r_o.

**The transfer, by a nodal solve of the half circuit.** With the input v_id / 2 on the gate, the drain current g_m (v_g - v_s) + (v_d -
v_s) / r_o, the source node's admittance Y_S = (2 / R_S) (1 + s R_S C_S) and the drain's Y_L = 1 / R_D + s C_L, current balance at the
source and the drain gives the differential gain (its inverting sign dropped, as the output pair is read the other way round)

    H(s) = g_m Y_S / (Y_L (Y_S + g_m + g_o) + g_o Y_S),    g_o = 1 / r_o.

With r_o infinite the denominator factors, Y_L (Y_S + g_m), and H is exactly the form of [P] slide 13:

    H(s) = A_DC (1 + s / w_z) / ((1 + s / w_p1) (1 + s / w_p2)),    A_DC = g_m R_D / (1 + g_m R_S / 2),
    w_z = 1 / (R_S C_S),    w_p1 = (1 + g_m R_S / 2) / (R_S C_S),    w_p2 = 1 / (R_D C_L).

The zero is the degeneration's own corner, where C_S starts to short R_S; the first pole is that corner raised by the loop gain
g_m R_S / 2 of the degeneration's feedback; the second is the output node's. Between the poles, when they are far apart, the gain
reaches g_m R_D, the ideal peak gain, and the ideal peaking is w_p1 / w_z = 1 + g_m R_S / 2: the boost the degeneration's feedback
takes away at DC and gives back where C_S bypasses it. The real peak is lower by however much the second pole has already cut
(:attr:`SourceDegeneratedCtle.peaking_db`, from the exact response). Where the approximations hold: the textbook form needs only an
infinite r_o (no device capacitance is modelled, and C_L holds the output node's); with a finite r_o the zero stays where it is, the
DC gain is g_m R_D / (1 + (g_m + g_o) R_S / 2 + g_o R_D), and the poles move by terms of order R_D / r_o and R_S / r_o.

**Settings.** A CTLE is tuned by its circuit values, chiefly R_S and C_S ([P] slide 15): each field of a circuit is a value or a table
with one value per setting, a one-value field holding for every setting, as :class:`~linkelf.blocks.analog.CtleStage`'s are; ``at(i)``
gives setting ``i``.

**A cascade** (:class:`CtleCascade`). Pairs in cascade, each driving the next one's gates. Each stage's C_L is its own output node's
capacitance without the next stage; the next stage's input capacitance, its ``c_in_f``, is added to that node by the cascade, once.
The last stage's C_L holds whatever the CTLE drives, and the first stage's input capacitance belongs to what drives the CTLE (an
:class:`~linkelf.blocks.network.RxPort`'s ``c_f``), so a first stage refuses one: every capacitance is counted in one place.
The gates draw nothing but that capacitance's current, so the cascade's transfer is the stages' product.

**From the system's response** (:meth:`SourceDegeneratedCtle.from_response`). With r_o infinite the pair's transfer
is the family's form (g + s / w_z) / ((1 + s / w_p1)(1 + s / w_p2)) of IEEE 802.3 Eq. (93A-22) when 1 / (R_D C_L) = w_p2, g_m R_D =
f_p1 / f_z, 1 + g_m R_S / 2 = f_p1 / (g f_z) and R_S C_S = 1 / (g w_z): given C_L the four values follow, R_S and C_S per setting.

**The passive circuit** (:class:`PassiveRcCtle`). In each leg R1 in parallel with C1 in series, and R2 in parallel with C2 from the
output to ground (a shunt across the two outputs is R2 / 2 and 2 C2 per leg in these terms), driven by a voltage. H(s) = Z2 / (Z1 +
Z2) = R2 (1 + s R1 C1) / ((R1 + R2) + s R1 R2 (C1 + C2)): its DC gain R2 / (R1 + R2), its high-frequency gain C1 / (C1 + C2), its zero
1 / (R1 C1), its pole (R1 + R2) / (R1 R2 (C1 + C2)) and its peaking the high-frequency gain over the DC gain ([P] slide 12). C2 holds
the load's capacitance once. It gains nothing at Nyquist: it only takes the low frequencies down.

**The pair's large-signal current**. The tail current limits the differential current to +-I_T,
so the output swing to +-I_T R_D at DC; the device law is :class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`, F(x)
of the gate-source drive x = v_id - v_SD, where v_SD is the voltage across the degeneration. The degeneration closes a loop around the
law: C_S dv_SD/dt + v_SD / R_S = F(v_id - v_SD) / 2. At low frequencies its loop gain g_m R_S / 2 linearizes the current; where C_S
bypasses R_S, v_SD stops following and the pair sees v_id itself, so the high-frequency path compresses at an input about 1 + g_m R_S / 2
smaller. The load, C_L dv_od/dt + v_od / R_D = i_od, is linear. So the law sits on the pair's current, inside the degeneration's loop
and before the load's filter (:func:`pair_output`); a static curve on the small-signal current before the load, either the
degenerated DC curve or the bare pair's, is wrong by up to 7.4 % of the output's RMS at the three frequencies and amplitudes of the
record, where this form is within the grid's discretization of a transient
solve of the same half circuit. It needs r_o infinite.

**Under the topology contract**. Each class here meets
:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`, the interface a :class:`~linkelf.blocks.analog.Ctle` reads its circuit
through: its settings, its loads (``input_load_f``, ``with_output_load``), its sections and transfer, its noise sources, its
large-signal path (:class:`PairPath` for a pair with a tail current, none otherwise) and its figures. A cascade takes any topologies of
the contract. :func:`ctle_circuit_stages` is kept for the code that calls it; the block does not.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field, fields, replace
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.devices import cascade_noise_sources, pair_noise_sources, passive_noise_sources
from linkelf.core.operators.filters import Zpk, sos_chunk
from linkelf.core.operators.sampled_filters import discretize_zpk
from linkelf.core.operators.transfer_curves import PAIR_LAWS, DifferentialPairLaw
from linkelf.core.signal.analog.circuit_contract import ChainPath, LargeSignalPath, LinearPath, PathLaw, SampleGrid, UnrealizableResponse
from linkelf.core.signal.analog.ctle_contract import CtleCircuit
from linkelf.warn import _warn_outside, LinkElfWarning

__all__ = ["SourceDegeneratedCtle", "PassiveRcCtle", "CtleCascade", "TextbookCtle", "PairSections", "pair_sections", "pair_output",
           "PairPath", "PAIR_TOLERANCE", "PAIR_MAX_ITERATIONS", "ctle_circuit_stages", "CtleDegenerationCapacitanceWarning"]

#: a fixed-point solve of the pair's loop stops when no sample's v_SD moves by more than this many times the larger of V* and the
#: input's peak (:func:`pair_output`)
PAIR_TOLERANCE = 1e-13
#: and refuses to go on past this many passes, every evaluation of the loop counted (a plain pass contracts by at most
#: (g_m R_S / 2) / (1 + g_m R_S / 2); with the Newton steps a pair at g_m R_S / 2 up to 20 driven by a square wave to twice its
#: full switching settles in about a dozen, and a drive that changes level every UI, at g_m R_S / 2 of 20 to 2,000, in 12 to 91)
PAIR_MAX_ITERATIONS = 20000
#: a Newton step that does not shrink the largest move is halved up to this many times before a plain pass takes its place
_PAIR_HALVINGS = 8
#: :meth:`SourceDegeneratedCtle.from_response` takes a setting whose peaking f_p1 / (g f_z) lies within this many dB of 0 dB as 0 dB
_PEAKING_SNAP_DB = 1e-5
#: and warns (:class:`CtleDegenerationCapacitanceWarning`) of a setting whose derived C_S is more than this many times C_L
_C_S_OVER_C_L_LIMIT = 100.0
#: the package's own files, skipped when a warning names the line that called it
_SKIP_FRAMES = (os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))), ""),)


class CtleDegenerationCapacitanceWarning(LinkElfWarning):
    """A setting of :meth:`SourceDegeneratedCtle.from_response` whose derived C_S is more than 100 times C_L.

    C_S holds the zero at g f_z against an R_S that the setting's peaking sets: C_S = 1 / (2 pi g f_z R_S) with g_m R_S / 2 = B - 1,
    B = f_p1 / (g f_z), so C_S = g_m / (4 pi g f_z (B - 1)), which grows without bound as the setting's peaking goes to 0 dB (on the
    100G pluggable's pair, 59.917 fF: 1.10 pF at g_DC -1 dB, 104 pF at -0.01 dB, 52 nF at -2e-5 dB). Such a setting is a degeneration
    that hardly acts (its boost is 20 log10 B dB) built from a capacitor too large to be one: a capacitor of 100 C_L carries a parasitic
    to the substrate at each plate of a few percent of its value, several times C_L, which the circuit leaves out, and it takes the
    area of many devices. The derived circuit's transfer is still the family's; its values, and so its noise, are not a buildable
    circuit's. Give such a setting f_p1 = g f_z (no degeneration; within 1e-5 dB it is taken so), or the circuit's own values. A
    warning only; nothing is refused and no value changes."""


def _table(value, name: str):
    """A field's value: a float, or a tuple of floats with one per setting (a table of one is its value)."""
    a = np.atleast_1d(np.asarray(value, dtype=float))
    if a.ndim != 1 or a.size == 0:
        raise ValueError(f"{name} is a value or a table of values, not {value!r}")
    return float(a[0]) if a.size == 1 else tuple(float(v) for v in a)


def _n_settings(obj, names) -> int:
    sizes = {len(v) for v in (getattr(obj, n) for n in names) if isinstance(v, tuple)}
    if len(sizes) > 1:
        raise ValueError(f"the tables of a circuit's settings have one length; got {sorted(sizes)}")
    return sizes.pop() if sizes else 1


def _at(obj, names, i: int):
    n = obj.n_settings
    if not 0 <= int(i) < n:
        raise ValueError(f"setting index {i} is outside 0 .. {n - 1}")
    return {k: (v[int(i)] if isinstance(v, tuple) else v) for k, v in ((k, getattr(obj, k)) for k in names)}


def _scalar(obj, name: str) -> float:
    v = getattr(obj, name)
    if isinstance(v, tuple):
        raise ValueError(f"{name} is a table of {len(v)} settings: take one with at(index)")
    return v


def _poly_zpk(num, den) -> Zpk:
    """Zeros, poles and gain of num(s) / den(s), coefficients highest power first, leading zeros dropped."""
    num, den = list(num), list(den)
    while len(num) > 1 and num[0] == 0.0:
        num.pop(0)
    while len(den) > 1 and den[0] == 0.0:
        den.pop(0)
    zeros = np.roots(num) if len(num) > 1 else np.zeros(0)
    poles = np.roots(den) if len(den) > 1 else np.zeros(0)
    return Zpk(np.real_if_close(zeros), np.real_if_close(poles), float(num[0]) / float(den[0]))


class TextbookCtle(NamedTuple):
    """A source-degenerated pair's figures by [P] slide 13's expressions (r_o infinite): exact for the circuit when r_o is.

    Attributes
    ----------
    f_zero_hz : float
        1 / (2 pi R_S C_S); ``math.inf`` with no C_S.
    f_pole1_hz : float
        (1 + g_m R_S / 2) / (2 pi R_S C_S).
    f_pole2_hz : float
        1 / (2 pi R_D C_L), C_L the node's (with a next stage's input in a cascade).
    dc_gain : float
        g_m R_D / (1 + g_m R_S / 2), V/V.
    peak_gain : float
        g_m R_D, the ideal peak gain, V/V.
    ideal_peaking : float
        1 + g_m R_S / 2, the ratio of the two, V/V.
    """

    f_zero_hz: float
    f_pole1_hz: float
    f_pole2_hz: float
    dc_gain: float
    peak_gain: float
    ideal_peaking: float


_PAIR_TABLES = ("g_m_s", "r_s_ohm", "c_s_f", "r_d_ohm", "c_l_f", "r_o_ohm", "c_in_f", "i_tail_a")


@dataclass(frozen=True)
class SourceDegeneratedCtle(CtleCircuit):
    """One source-degenerated differential pair, from its circuit (module notes): its transfer, and the values its noise
    (:func:`~linkelf.core.noise.devices.ctle_noise`) and its large-signal current (:func:`pair_output`) are computed from.

    Each of the circuit's values (``g_m_s`` to ``i_tail_a``) is a value or a table with one value per setting; :meth:`at` gives one
    setting. The noise values hold for every setting.

    Parameters
    ----------
    g_m_s : float or sequence
        g_m of each input device at its bias, S, above 0.
    r_s_ohm : float or sequence
        R_S, the total resistance between the two sources, ohm, 0 or more and finite: 0 ties the sources (no degeneration).
    c_s_f : float or sequence
        C_S, the total capacitance between the two sources, F, 0 or more: 0 is a resistive degeneration with no peaking.
    r_d_ohm : float or sequence
        R_D, each side's load resistor, ohm, above 0.
    c_l_f : float or sequence
        C_L, each output node's capacitance to ground, F, 0 or more: the pair's own drain, the load's and the wiring's, and, for a
        lone stage or a cascade's last, the input of whatever it drives, once. In a cascade the next stage's input is that stage's
        ``c_in_f``, which the cascade adds: leave it out of C_L there. A capacitance C_dd between the two drains counts as 2 C_dd on
        each side (the half circuit's virtual ground sits midway).
    r_o_ohm : float or sequence, default ``math.inf``
        Each device's output resistance, ohm, above 0.
    c_in_f : float or sequence, default 0
        Each input device's capacitance as a load on the node that drives it, F, 0 or more, taken to ground: read only by a
        :class:`CtleCascade`, which adds it to the stage before. A first stage refuses one (module notes). A gate's C_gs to a degenerated
        source is partly bootstrapped by the source's following, so its load on the node before is less than C_gs; give the load it
        presents, as a capacitance to ground.
    gamma : float, default 2/3
        The devices' channel-noise factor gamma, 4 k T gamma g_m each: 2/3 for a long-channel device in saturation, more for a short
        one. Above 0.
    flicker_corner_hz : float, default 0
        The input devices' 1/f corner f_c: their channel noise 4 k T gamma g_m (1 + f_c / f).
    g_m_tail_s : float, default 0
        Each tail current source's transconductance, S, 0 or more: its channel noise 4 k T gamma g_m_tail is injected at its source
        node. 0: an ideal, noiseless tail.
    temperature_k : float, default 300
        The devices' and resistors' temperature, K, 0 or more.
    i_tail_a : float or sequence, optional
        I_T, the whole tail current (the two sources together), A, above 0: the pair's large-signal law then limits its differential
        current to +-I_T (:func:`pair_output`). None: a small-signal circuit, linear.
    law : {"square", "tanh"}, default "square"
        The large-signal law (:class:`~linkelf.core.operators.transfer_curves.DifferentialPairLaw`), with ``i_tail_a``.

    Raises
    ------
    ValueError
        A value out of its range, tables of different lengths, a law not known, or ``i_tail_a`` with a finite ``r_o_ohm`` (the
        large-signal law holds the load linear, which an output resistance would not leave it).

    Examples
    --------
    20 mS, 200 ohm and 159 fF between the sources, 250 ohm and 15.9 fF a side: the zero at 5 GHz, the first pole three times higher, the
    second at 40 GHz, DC gain 5/3 and 9.5 dB of ideal peaking, of which the second pole leaves 7.0 dB:

    >>> c = SourceDegeneratedCtle(20e-3, 200.0, 159.15494e-15, 250.0, 15.915494e-15)
    >>> t = c.textbook()
    >>> round(t.f_zero_hz / 1e9, 4), round(t.f_pole1_hz / 1e9, 4), round(t.f_pole2_hz / 1e9, 4), round(t.dc_gain, 6), t.ideal_peaking
    (5.0, 15.0, 40.0, 1.666667, 3.0)
    >>> round(float(abs(c.h(0.0))), 6), round(c.peaking_db, 3)
    (1.666667, 6.963)

    Tuned by its degeneration, a table of R_S with C_S keeping the zero:

    >>> tuned = SourceDegeneratedCtle(20e-3, (100.0, 200.0, 300.0), (318.31e-15, 159.155e-15, 106.103e-15), 250.0, 15.9e-15)
    >>> tuned.n_settings, [round(tuned.at(i).textbook().dc_gain, 4) for i in range(3)]
    (3, [2.5, 1.6667, 1.25])
    """

    g_m_s: object
    r_s_ohm: object
    c_s_f: object
    r_d_ohm: object
    c_l_f: object
    r_o_ohm: object = math.inf
    c_in_f: object = 0.0
    gamma: float = 2.0 / 3.0
    flicker_corner_hz: float = 0.0
    g_m_tail_s: float = 0.0
    temperature_k: float = 300.0
    i_tail_a: object = None
    law: str = "square"
    #: the names of the values :meth:`from_response` derived (not given); read by the block's figures, not compared
    derived: tuple = field(default=(), compare=False, repr=False)

    #: the device class of a device table (:class:`~linkelf.devices.DeviceTable`) its input devices are read from:
    #: a pair on the core supply
    DEVICE_CLASS = "core"
    #: the device table's figures :meth:`device_from_table` reads, by the keyword of :meth:`from_response` each gives
    TABLE_FIGURES = {"gamma": "gamma_n", "omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "flicker_corner_hz": "f_flicker"}

    def __post_init__(self):
        object.__setattr__(self, "derived", tuple(self.derived))
        for name in _PAIR_TABLES:
            v = getattr(self, name)
            if v is not None:
                object.__setattr__(self, name, _table(v, name))
        _n_settings(self, _PAIR_TABLES)
        checks = (("g_m_s", lambda x: x > 0, "above 0"), ("r_s_ohm", lambda x: 0 <= x < math.inf, "0 or more and finite"),
                  ("c_s_f", lambda x: 0 <= x < math.inf, "0 or more"), ("r_d_ohm", lambda x: 0 < x < math.inf, "above 0 and finite"),
                  ("c_l_f", lambda x: 0 <= x < math.inf, "0 or more"), ("r_o_ohm", lambda x: x > 0, "above 0"),
                  ("c_in_f", lambda x: 0 <= x < math.inf, "0 or more"), ("i_tail_a", lambda x: 0 < x < math.inf, "above 0"))
        for name, ok, what in checks:
            v = getattr(self, name)
            if v is None:
                continue
            for x in (v if isinstance(v, tuple) else (v,)):
                if not ok(x):
                    raise ValueError(f"{name} is {what}, not {x!r}")
        for name in ("flicker_corner_hz", "g_m_tail_s", "temperature_k"):
            if not float(getattr(self, name)) >= 0:
                raise ValueError(f"{name} is 0 or more, not {getattr(self, name)!r}")
            object.__setattr__(self, name, float(getattr(self, name)))
        if not float(self.gamma) > 0:
            raise ValueError(f"gamma is above 0, not {self.gamma!r}")
        object.__setattr__(self, "gamma", float(self.gamma))
        if self.law not in PAIR_LAWS:
            raise ValueError(f"law is one of {PAIR_LAWS}, not {self.law!r}")
        if self.i_tail_a is not None:
            r_o = self.r_o_ohm if isinstance(self.r_o_ohm, tuple) else (self.r_o_ohm,)
            if any(math.isfinite(x) for x in r_o):
                raise ValueError("a pair's large-signal law (i_tail_a) holds its load linear, which an output resistance r_o_ohm would "
                                 "not leave it: give r_o_ohm math.inf with i_tail_a")

    @classmethod
    def from_response(cls, response=None, loading=None, *, f_zero_hz=None, f_pole1_hz=None, f_pole2_hz=None, dc_gain_db=None,
                      c_l_f: float | None = None, gamma: float = 2.0 / 3.0, flicker_corner_hz: float = 0.0, g_m_tail_s: float = 0.0,
                      temperature_k: float = 300.0, i_tail_a=None, law: str = "square", v_star_v: float | None = None,
                      omega_t_rad_per_s: float | None = None, rho_dd: float = 1.0) -> "SourceDegeneratedCtle":
        """The pair whose transfer is a CTLE family's setting, H = (g + j f / f_z) / ((1 + j f / f_p1) (1 + j f / f_p2)), g =
        10^(g_DC / 20) (IEEE 802.3 Eq. (93A-22)'s stage, :func:`~linkelf.core.signal.analog.filters.ctle_zpk`), from the load
        capacitance C_L (the system's figures given, the circuit's values derived, so that its noise can be computed).

        With r_o infinite the pair's transfer is exactly that form (module notes) when its DC gain is g, its zero at g f_z and its two
        poles f_p1 and f_p2. In closed form:

            R_D = 1 / (2 pi f_p2 C_L),    g_m = (f_p1 / f_z) / R_D,    R_S = 2 (f_p1 / (g f_z) - 1) / g_m,
            C_S = 1 / (2 pi g f_z R_S).

        So g_m R_D = f_p1 / f_z, the ideal peak gain, and 1 + g_m R_S / 2 = f_p1 / (g f_z), the ideal peaking.

        **The devices' limit**: with the input devices' transit frequency w_T given, each device's own drain capacitance
        C_dd = rho_dd g_m / w_T joins the stated load C_L at the output node (rho_dd = C_dd / C_gg, the device table's figure; 1 by
        default, the earlier form), so with A = f_p1 / f_z and w_p2 = 2 pi f_p2,

            g_m = A w_p2 C_L / (1 - rho_dd A w_p2 / w_T),    C_node = C_L + rho_dd g_m / w_T,    R_D = 1 / (w_p2 C_node),

        and a response whose gain-bandwidth A f_p2 reaches f_T / rho_dd, where the denominator is 0 or below, is refused: no g_m above 0
        gives it. Without w_T, C_node is C_L, as before.

        **Its tail current**: ``i_tail_a`` as given; else, with the devices' V* = I_T / g_m given (``v_star_v``), I_T = g_m V*; else
        none (a small-signal circuit). The values derived are named in ``derived``.

        Called as the contract's ``from_response(response, loading, **device)`` (a
        :class:`~linkelf.blocks.analog.CtleStage` or any object with its four fields, a
        :class:`~linkelf.core.signal.analog.ctle_contract.CtleLoading`), or with the four values and ``c_l_f`` by keyword, the earlier form. A setting whose first
        pole is the zero, f_p1 = g f_z, has no degeneration (R_S and C_S 0); a g_DC within 1e-5 dB of that, 20 log10(f_p1 / (g f_z))
        between -1e-5 and 1e-5 dB, is taken as it (a gain written to four decimals, 6.0206 dB for f_p1 = 2 f_z, would otherwise ask for
        an R_S a hair below 0, and 6.020595 dB an R_S of 0.1 milliohm with a C_S of 0.14 microfarad).

        Parameters
        ----------
        f_zero_hz, f_pole1_hz, f_pole2_hz : float or sequence
            f_z, f_p1 and f_p2, Hz, above 0 and finite: one value, or a table whose values are all one (a CTLE family's table as
            :class:`~linkelf.blocks.analog.CtleStage` holds it), as long as ``dc_gain_db``'s. They set g_m and R_D, which every
            setting shares.
        dc_gain_db : float or sequence
            g_DC, dB: one value or a table, one per setting. A table moves R_S and C_S per setting and keeps g_m, R_D and C_L.
        c_l_f : float
            C_L, each output node's capacitance, F, above 0: what the stage drives with its own drain and wiring, once.
        gamma, flicker_corner_hz, g_m_tail_s, temperature_k, i_tail_a, law
            As the class takes them: the noise values (gamma 2/3 and an ideal tail by default) and the large-signal law.
        response : CtleStage, optional
            The contract's form: the four values from it, in place of the four keywords.
        loading : CtleLoading or float, optional
            The contract's form: C_L from it, in place of ``c_l_f``.
        v_star_v : float, optional
            The input devices' V* = I_T / g_m, V, above 0: I_T = g_m V* when ``i_tail_a`` is not given (an explicit tail current
            wins).
        omega_t_rad_per_s : float, optional
            The input devices' transit frequency w_T = g_m / C_gg, rad/s, above 0 (above).
        rho_dd : float, default 1
            The input devices' C_dd / C_gg (above), above 0: read with ``omega_t_rad_per_s`` only. A device table gives both
            (:meth:`device_from_table`).

        Returns
        -------
        SourceDegeneratedCtle
            r_o infinite; its transfer at each setting is the family's, to rounding.

        Raises
        ------
        UnrealizableResponse
            A setting whose first pole lies below its zero by more than 1e-5 dB, f_p1 < g f_z, which no degeneration gives (it needs
            R_S below 0), named with its g_DC; a gain-bandwidth at or past the transit frequency (above). A
            :class:`ValueError`.
        ValueError
            A frequency not above 0 or not finite; a table of f_z, f_p1 or f_p2 whose values differ (the pair's g_m and R_D are one for
            every setting), or whose length is not ``dc_gain_db``'s; a C_L not above 0; a response and its values both, or neither; a
            V* or w_T not above 0.

        Warns
        -----
        CtleDegenerationCapacitanceWarning
            A setting whose derived C_S is more than 100 times C_L: its peaking is so near 0 dB that C_S, which grows as 1 / (B - 1)
            to hold the zero at g f_z, is no capacitor the circuit can be built with (the class's notes). The values are derived all
            the same.

        Examples
        --------
        The 100G pluggable's CTLE (f_z = f_p1 = f_b / 4, f_p2 = f_b at 53.125 GBd) on 59.917 fF, the load that makes R_D 50.000 ohm:
        R_D 50 ohm and g_m 20 mS for every
        setting; at g_DC -11 dB, R_S 255 ohm and C_S 167 fF:

        >>> c = SourceDegeneratedCtle.from_response(f_zero_hz=13.28125e9, f_pole1_hz=13.28125e9, f_pole2_hz=53.125e9,
        ...                                         dc_gain_db=(-12.0, -11.0, 0.0), c_l_f=59.917e-15)
        >>> round(c.r_d_ohm, 3), round(c.g_m_s * 1e3, 4), round(c.at(1).r_s_ohm, 1), round(c.at(1).c_s_f * 1e15, 1), c.at(2).r_s_ohm
        (50.0, 19.9999, 254.8, 166.9, 0.0)
        """
        if response is not None:
            if any(v is not None for v in (f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db)):
                raise ValueError("give the response (response) or its values (f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db), not both")
            f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db = tuple(response)          # a CtleStage, or its four values in order
        if loading is not None:
            if c_l_f is not None:
                raise ValueError("give the loading (loading) or c_l_f, not both")
            c_l_f = getattr(loading, "c_l_f", loading)
        missing = [k for k, v in (("f_zero_hz", f_zero_hz), ("f_pole1_hz", f_pole1_hz), ("f_pole2_hz", f_pole2_hz),
                                  ("dc_gain_db", dc_gain_db), ("c_l_f", c_l_f)) if v is None]
        if missing:
            raise ValueError(f"a pair from its response needs {', '.join(missing)} (or the response and its loading)")
        for name, v in (("v_star_v", v_star_v), ("omega_t_rad_per_s", omega_t_rad_per_s), ("rho_dd", rho_dd)):
            if v is not None and not (math.isfinite(float(v)) and float(v) > 0):
                raise ValueError(f"{name} is above 0 and finite, not {v!r}")

        def one(name, value):
            a = np.atleast_1d(np.asarray(value, dtype=float))
            if a.size == 0 or not np.all(np.isfinite(a)) or not np.all(a > 0):
                raise ValueError(f"{name} is above 0 and finite, not {value!r}")
            if np.ptp(a) != 0.0:
                raise ValueError(f"{name} is one value for every setting (the pair's g_m and R_D are), not {a.tolist()}: a table of "
                                 "settings moves R_S and C_S only")
            return float(a[0]), a.size
        (f_z, n_z), (f_p1, n_p1), (f_p2, n_p2) = (one("f_zero_hz", f_zero_hz), one("f_pole1_hz", f_pole1_hz),
                                                  one("f_pole2_hz", f_pole2_hz))
        if not (math.isfinite(float(c_l_f)) and float(c_l_f) > 0):
            raise ValueError(f"c_l_f is above 0, not {c_l_f!r}")
        g_db = np.atleast_1d(np.asarray(dc_gain_db, dtype=float))
        if g_db.size == 0 or not np.all(np.isfinite(g_db)):
            raise ValueError(f"dc_gain_db is a finite value or table, not {dc_gain_db!r}")
        uneven = [(name, n) for name, n in (("f_zero_hz", n_z), ("f_pole1_hz", n_p1), ("f_pole2_hz", n_p2)) if n not in (1, g_db.size)]
        if uneven:
            raise ValueError(f"{uneven[0][0]} is a table of {uneven[0][1]} and dc_gain_db one of {g_db.size}: a table has one value per "
                             "setting, so the tables are one length")
        if omega_t_rad_per_s is None:
            r_d = 1.0 / (2 * math.pi * f_p2 * float(c_l_f))
            g_m = (f_p1 / f_z) / r_d
            c_node = float(c_l_f)
        else:
            w_t, w_p2, peak, rho = float(omega_t_rad_per_s), 2 * math.pi * f_p2, f_p1 / f_z, float(rho_dd)
            den = 1.0 - rho * peak * w_p2 / w_t                            # rho 1: the earlier form, to the bit
            if not den > 0:
                raise UnrealizableResponse(
                    f"the response asks for a gain-bandwidth f_p1 / f_z x f_p2 = {peak * f_p2 / 1e9:.6g} GHz, at or past the devices' "
                    f"transit frequency over their C_dd / C_gg, f_T / rho_dd = {w_t / (2 * math.pi) / rho / 1e9:.6g} GHz: with each "
                    f"device's own drain capacitance rho_dd g_m / w_T at the output node, g_m = A w_p2 C_L / (1 - rho_dd A w_p2 / w_T) "
                    f"needs a g_m below 0 (the denominator is {den:.4g})")
            g_m = peak * w_p2 * float(c_l_f) / den
            c_node = float(c_l_f) + rho * g_m / w_t
            r_d = 1.0 / (w_p2 * c_node)
        g = 10.0 ** (g_db / 20.0)
        peaking = f_p1 / (g * f_z)                                         # 1 + g_m R_S / 2
        peaking = np.where(np.abs(20.0 * np.log10(peaking)) <= _PEAKING_SNAP_DB, 1.0, peaking)   # within 1e-5 dB: no degeneration
        low = np.flatnonzero(peaking < 1.0)
        if low.size:
            bad = float(g_db[low[0]])
            raise UnrealizableResponse(f"g_DC {bad:g} dB puts the zero, g f_z = {10 ** (bad / 20) * f_z / 1e9:.6g} GHz, above the first pole, "
                             f"f_p1 = {f_p1 / 1e9:.6g} GHz: a source-degenerated pair's zero lies below its first pole by 1 + g_m R_S / 2, "
                             "which no degeneration makes less than 1 (it needs R_S below 0)")
        r_s = np.where(peaking > 1.0, 2.0 * (peaking - 1.0) / g_m, 0.0)
        c_s = np.where(r_s > 0, 1.0 / (2 * math.pi * g * f_z * np.where(r_s > 0, r_s, 1.0)), 0.0)
        big = np.flatnonzero(c_s > _C_S_OVER_C_L_LIMIT * c_node)
        if big.size:
            k = int(big[np.argmax(c_s[big])])
            _warn_outside(f"the setting{'s' if big.size > 1 else ''} at g_DC {', '.join(f'{float(g_db[i]):g}' for i in big)} dB "
                          f"derive{'' if big.size > 1 else 's'} a C_S above {_C_S_OVER_C_L_LIMIT:g} C_L, up to "
                          f"{c_s[k] * 1e12:.3g} pF ({c_s[k] / c_node:.3g} C_L) at {float(g_db[k]):g} dB: a peaking of "
                          f"{20 * math.log10(float(peaking[k])):.3g} dB needs g_m R_S / 2 = {float(peaking[k]) - 1:.3g}, so C_S, which holds "
                          "the zero at g f_z, grows as 1 / (B - 1); a capacitor that large is not one the circuit can be built with (its "
                          "plates' parasitics are left out). Give such a setting f_p1 = g f_z, no degeneration, or the circuit's own values",
                          CtleDegenerationCapacitanceWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
        table = (lambda a: float(a[0])) if g_db.size == 1 else (lambda a: tuple(float(x) for x in a))
        derived = ("g_m_s", "r_s_ohm", "c_s_f", "r_d_ohm") + (("c_l_f",) if omega_t_rad_per_s is not None else ())   # C_L the loading
        if i_tail_a is None and v_star_v is not None:
            i_tail_a, derived = g_m * float(v_star_v), derived + ("i_tail_a",)
        return cls(g_m, table(r_s), table(c_s), r_d, c_node, gamma=gamma, flicker_corner_hz=flicker_corner_hz,
                   g_m_tail_s=g_m_tail_s, temperature_k=temperature_k, i_tail_a=i_tail_a, law=law, derived=derived)

    @classmethod
    def device_from_table(cls, table, device_class: str | None = None, *, temperature_k: float = 300.0,
                          optional: tuple = ()) -> dict:
        """:meth:`from_response`'s device keywords from a device table: the input devices' channel noise coefficient
        ``gamma_n`` as ``gamma``, their transit frequency ``omega_T`` as ``omega_t_rad_per_s``, their C_dd / C_gg ``rho_dd`` and
        their 1/f corner ``f_flicker`` as ``flicker_corner_hz``, each from ``device_class`` (default :attr:`DEVICE_CLASS`), with
        ``temperature_k``. The bias, V*, is the design's choice, not the table's: pass ``v_star_v`` beside them.

        Parameters
        ----------
        table : DeviceTable
        device_class : str, optional
        temperature_k : float, default 300
        optional : tuple of str, default ()
            Figures (of :attr:`TABLE_FIGURES`' values) left out of the keywords where the table lacks them, not refused: a design's
            own rows whose ``ctle_f_t_hz`` None states no device limit.

        Raises
        ------
        MissingFigureError
            A figure the table's class lacks (not ``optional``), named with the table and the class.

        Examples
        --------
        >>> from linkelf.devices import load_device_table
        >>> d = SourceDegeneratedCtle.device_from_table(load_device_table("example_finfet"))
        >>> d["gamma"], d["rho_dd"], round(d["omega_t_rad_per_s"] / 6.283185307179586e9), d["flicker_corner_hz"]
        (1.0, 0.5, 250, 60000000.0)
        """
        name = cls.DEVICE_CLASS if device_class is None else device_class
        figs = table.figures(name)
        out = {k: table.value(name, f) for k, f in cls.TABLE_FIGURES.items() if f in figs or f not in optional}
        return out | {"temperature_k": float(temperature_k)}

    # ------------------------------------------------------------------ settings

    @property
    def n_settings(self) -> int:
        """The settings its tables hold; 1 with none."""
        return _n_settings(self, _PAIR_TABLES)

    def at(self, index: int) -> "SourceDegeneratedCtle":
        """Setting ``index``, every table read there.

        Raises
        ------
        ValueError
            An index outside 0 .. ``n_settings`` - 1.
        """
        return SourceDegeneratedCtle(**{**{f.name: getattr(self, f.name) for f in fields(self)}, **_at(self, _PAIR_TABLES, index)})

    @property
    def compresses(self) -> bool:
        """Whether its large-signal law is on: a tail current given."""
        return self.i_tail_a is not None

    def pair_law(self) -> DifferentialPairLaw:
        """Its large-signal law (one setting).

        Raises
        ------
        ValueError
            No ``i_tail_a``.
        """
        if self.i_tail_a is None:
            raise ValueError("a small-signal pair has no large-signal law: give i_tail_a")
        return DifferentialPairLaw(_scalar(self, "g_m_s"), _scalar(self, "i_tail_a"), self.law)

    # ------------------------------------------------------------------ the transfer (one setting)

    def _values(self, c_next_f: float = 0.0):
        g = _scalar(self, "g_m_s")
        r_s, c_s = _scalar(self, "r_s_ohm"), _scalar(self, "c_s_f")
        r_d, c_l = _scalar(self, "r_d_ohm"), _scalar(self, "c_l_f") + float(c_next_f)
        r_o = _scalar(self, "r_o_ohm")
        g_o = 0.0 if math.isinf(r_o) else 1.0 / r_o
        return g, r_s, c_s, r_d, c_l, g_o

    def polynomials(self, c_next_f: float = 0.0) -> tuple:
        """(numerator, denominator) of H(s), highest power first, both scaled by R_S / 2 so that R_S = 0 stays finite: N(s) = g_m (1 +
        s R_S C_S), D(s) = Y_L(s) (1 + s R_S C_S + (g_m + g_o) R_S / 2) + g_o (1 + s R_S C_S), Y_L = 1 / R_D + s C_node, with C_node =
        C_L + ``c_next_f`` (module notes)."""
        g, r_s, c_s, r_d, c_l, g_o = self._values(c_next_f)
        tau, k = r_s * c_s, (g + g_o) * r_s / 2.0
        l0, l1 = 1.0 / r_d, c_l
        num = (g * tau, g)
        den = (l1 * tau, l1 * (1.0 + k) + l0 * tau + g_o * tau, l0 * (1.0 + k) + g_o)
        return num, den

    def h(self, f_hz, c_next_f: float = 0.0) -> np.ndarray:
        """H(j 2 pi f), the differential voltage gain, exact for the circuit (module notes); ``c_next_f`` a load added to C_L."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        num, den = self.polynomials(c_next_f)
        return (num[0] * s + num[1]) / ((den[0] * s + den[1]) * s + den[2])

    def zpk(self, c_next_f: float = 0.0) -> Zpk:
        """H(s) as zeros and poles (rad/s) and a gain, the analog response a block discretizes."""
        return _poly_zpk(*self.polynomials(c_next_f))

    @property
    def dc_gain(self) -> float:
        """H(0) = g_m R_D / (1 + (g_m + g_o) R_S / 2 + g_o R_D), V/V, exact."""
        num, den = self.polynomials()
        return num[1] / den[2]

    def textbook(self, c_next_f: float = 0.0) -> TextbookCtle:
        """[P] slide 13's zero, poles, DC gain, ideal peak gain and ideal peaking (module notes): exact when r_o is infinite, the
        textbook's approximations otherwise."""
        g, r_s, c_s, r_d, c_l, _ = self._values(c_next_f)
        tau = r_s * c_s
        one = 1.0 + g * r_s / 2.0
        f_z = 1.0 / (2 * math.pi * tau) if tau > 0 else math.inf
        f_p1 = one / (2 * math.pi * tau) if tau > 0 else math.inf
        f_p2 = 1.0 / (2 * math.pi * r_d * c_l) if c_l > 0 else math.inf
        return TextbookCtle(f_z, f_p1, f_p2, g * r_d / one, g * r_d, one)

    @property
    def peaking_db(self) -> float:
        """The largest abs(H) over abs(H(0)), dB, from the exact response (0 when it never rises): the circuit's own peaking, over
        every frequency, searched from 1/100 of its lowest corner to 100 times its highest. The block's
        :attr:`~linkelf.blocks.analog.Ctle.peaking_db` reads the same response over the link's band only, 0 to f_baud, the figure a
        setting is named by; the two agree where the peak lies below f_baud, and the block's is lower where the response still rises
        at f_baud."""
        return _peaking_db(self.h, self.zpk())

    def power_w(self, supply_v: float) -> float:
        """The pair's power I_T V_DD, W: its two tail sources from the supply (the form of [J] Equation (12), 2 I_D V_DD with I_D a
        device's current, I_T / 2). Read only when a tail current is given.

        Raises
        ------
        ValueError
            No ``i_tail_a``, or a supply not above 0.
        """
        if self.i_tail_a is None or not supply_v > 0:
            raise ValueError("the power needs the tail current i_tail_a and a supply above 0")
        return _scalar(self, "i_tail_a") * float(supply_v)

    # ------------------------------------------------------------------ the contract

    @property
    def input_load_f(self) -> float:
        """Its input devices' capacitance ``c_in_f`` as a load on what drives it, F (one setting)."""
        return _scalar(self, "c_in_f")

    def with_output_load(self, c_f: float) -> "SourceDegeneratedCtle":
        """The same pair with ``c_f`` more on C_L (one setting); itself when ``c_f`` is 0."""
        if not c_f:
            return self
        return replace(self, c_l_f=_scalar(self, "c_l_f") + float(c_f))

    def sections(self) -> tuple:
        """``(zpk(),)``: its one section."""
        return (self.zpk(),)

    def transfer(self, f_hz) -> np.ndarray:
        """:meth:`h`."""
        return self.h(f_hz)

    @property
    def has_noise(self) -> bool:
        """Above 0 K its resistors and devices make noise."""
        return bool(self.temperature_k > 0)

    def noise_sources(self, f_hz) -> dict:
        """:func:`~linkelf.core.noise.devices.pair_noise_sources`."""
        return pair_noise_sources(self, f_hz)

    def large_signal(self, grid: SampleGrid):
        """With a tail current, its :class:`PairPath` on ``grid`` (:func:`pair_sections`); None without one, a small-signal circuit."""
        if self.i_tail_a is None:
            return None
        return PairPath(pair_sections(self, grid.fs_hz, method=grid.method, f_match_hz=grid.f_match_hz))

    @property
    def output_swing_v(self) -> float | None:
        """+-I_T R_D, its differential output's limit at DC, V (one setting; module notes); None with no tail current."""
        if self.i_tail_a is None:
            return None
        return _scalar(self, "i_tail_a") * _scalar(self, "r_d_ohm")

    def values(self) -> tuple:
        """Its values at one setting, ``((name, value, unit), ...)``: g_m, R_S, C_S, R_D, C_L (the output node's whole capacitance, the
        devices' own in it where :meth:`from_response` took a transit frequency), r_o, C_in and, given, I_T; then its noise values."""
        units = {"g_m_s": "S", "r_s_ohm": "ohm", "c_s_f": "F", "r_d_ohm": "ohm", "c_l_f": "F", "r_o_ohm": "ohm", "c_in_f": "F",
                 "i_tail_a": "A"}
        tables = tuple((n, _scalar(self, n), units[n]) for n in _PAIR_TABLES if n != "i_tail_a" or self.i_tail_a is not None)
        return tables + tuple((n, float(getattr(self, n)), u) for n, u in (("gamma", ""), ("flicker_corner_hz", "Hz"),
                                                                           ("g_m_tail_s", "S"), ("temperature_k", "K")))

    def given(self) -> tuple:
        """The names of its values that were given, not derived by :meth:`from_response`."""
        return tuple(n for n in _PAIR_TABLES + ("gamma", "flicker_corner_hz", "g_m_tail_s", "temperature_k", "law")
                     if n not in self.derived and (n != "i_tail_a" or self.i_tail_a is not None))


def _peaking_db(h, zpk: Zpk) -> float:
    """The largest abs(h) over abs(h(0)) in dB, on a dense grid around the zpk's corners refined by a golden search."""
    corners = np.abs(np.r_[zpk.zeros_rad_s, zpk.poles_rad_s]) / (2 * np.pi)
    corners = corners[(corners > 0) & np.isfinite(corners)]
    if corners.size == 0:
        return 0.0
    f = np.geomspace(corners.min() / 100.0, corners.max() * 100.0, 4001)
    m = np.abs(h(f))
    i = int(np.argmax(m))
    dc = abs(complex(h(0.0)))
    if m[i] <= dc:
        return 0.0
    lo, hi = f[max(i - 1, 0)], f[min(i + 1, f.size - 1)]
    r = (math.sqrt(5) - 1) / 2
    for _ in range(100):
        a, b = hi - r * (hi - lo), lo + r * (hi - lo)
        if abs(complex(h(a))) > abs(complex(h(b))):
            hi = b
        else:
            lo = a
    top = max(abs(complex(h(0.5 * (lo + hi)))), float(m[i]))
    return float(20 * math.log10(top / dc))


_PASSIVE_TABLES = ("r1_ohm", "c1_f", "r2_ohm", "c2_f")


@dataclass(frozen=True)
class PassiveRcCtle(CtleCircuit):
    """The passive RC CTLE from its circuit (module notes; [P] slide 12): R1 in parallel with C1 in series, R2 in parallel with C2 in
    shunt, in each leg, driven by a voltage.

    Each value is a value or a table with one per setting.

    Parameters
    ----------
    r1_ohm, c1_f, r2_ohm, c2_f : float or sequence
        R1 (above 0), C1 (0 or more), R2 (above 0) and C2 (0 or more), each leg's; C2 holds the load's capacitance, once.
    temperature_k : float, default 300
        The resistors' temperature, K: their noise (:func:`~linkelf.core.noise.devices.ctle_noise`).

    Raises
    ------
    ValueError
        A value out of range, or tables of different lengths.

    Examples
    --------
    >>> p = PassiveRcCtle(1000.0, 100e-15, 500.0, 100e-15)
    >>> round(p.dc_gain, 6), round(p.hf_gain, 6), round(p.ideal_peaking_db, 4), round(p.zero_hz / 1e9, 4), round(p.pole_hz / 1e9, 4)
    (0.333333, 0.5, 3.5218, 1.5915, 2.3873)
    """

    r1_ohm: object
    c1_f: object
    r2_ohm: object
    c2_f: object
    temperature_k: float = 300.0

    def __post_init__(self):
        for name in _PASSIVE_TABLES:
            object.__setattr__(self, name, _table(getattr(self, name), name))
        _n_settings(self, _PASSIVE_TABLES)
        for name, ok, what in (("r1_ohm", lambda x: 0 < x < math.inf, "above 0"), ("r2_ohm", lambda x: 0 < x < math.inf, "above 0"),
                               ("c1_f", lambda x: 0 <= x < math.inf, "0 or more"), ("c2_f", lambda x: 0 <= x < math.inf, "0 or more")):
            v = getattr(self, name)
            for x in (v if isinstance(v, tuple) else (v,)):
                if not ok(x):
                    raise ValueError(f"{name} is {what}, not {x!r}")
        if not float(self.temperature_k) >= 0:
            raise ValueError(f"temperature_k is 0 or more, not {self.temperature_k!r}")
        object.__setattr__(self, "temperature_k", float(self.temperature_k))

    @property
    def n_settings(self) -> int:
        """The settings its tables hold; 1 with none."""
        return _n_settings(self, _PASSIVE_TABLES)

    def at(self, index: int) -> "PassiveRcCtle":
        """Setting ``index``."""
        return PassiveRcCtle(**{**{f.name: getattr(self, f.name) for f in fields(self)}, **_at(self, _PASSIVE_TABLES, index)})

    @property
    def compresses(self) -> bool:
        """False: a passive network is linear."""
        return False

    def _values(self):
        return tuple(_scalar(self, n) for n in _PASSIVE_TABLES)

    def polynomials(self) -> tuple:
        """(numerator, denominator) of H(s): R2 (1 + s R1 C1) over (R1 + R2) + s R1 R2 (C1 + C2)."""
        r1, c1, r2, c2 = self._values()
        return (r2 * r1 * c1, r2), (r1 * r2 * (c1 + c2), r1 + r2)

    def h(self, f_hz) -> np.ndarray:
        """H(j 2 pi f) = Z2 / (Z1 + Z2)."""
        s = 2j * np.pi * np.asarray(f_hz, dtype=float)
        num, den = self.polynomials()
        return (num[0] * s + num[1]) / (den[0] * s + den[1])

    def zpk(self) -> Zpk:
        return _poly_zpk(*self.polynomials())

    @property
    def dc_gain(self) -> float:
        """R2 / (R1 + R2)."""
        r1, _, r2, _ = self._values()
        return r2 / (r1 + r2)

    @property
    def hf_gain(self) -> float:
        """C1 / (C1 + C2), the gain far above the pole: 0 with C1 = 0 and C2 above 0; the DC gain with neither capacitor."""
        _, c1, _, c2 = self._values()
        return c1 / (c1 + c2) if c1 + c2 > 0 else self.dc_gain

    @property
    def zero_hz(self) -> float:
        """1 / (2 pi R1 C1); ``math.inf`` with no C1."""
        r1, c1, _, _ = self._values()
        return 1.0 / (2 * math.pi * r1 * c1) if c1 > 0 else math.inf

    @property
    def pole_hz(self) -> float:
        """(R1 + R2) / (2 pi R1 R2 (C1 + C2)); ``math.inf`` with neither capacitor."""
        r1, c1, r2, c2 = self._values()
        return (r1 + r2) / (2 * math.pi * r1 * r2 * (c1 + c2)) if c1 + c2 > 0 else math.inf

    @property
    def ideal_peaking_db(self) -> float:
        """The high-frequency gain over the DC gain, dB: the response's whole rise, which it approaches above the pole (it has no second
        pole to stop it); 0 or less when it does not rise."""
        return float(20 * math.log10(self.hf_gain / self.dc_gain))

    @property
    def peaking_db(self) -> float:
        """The largest abs(H) over abs(H(0)) up to far above the pole, dB: the ideal peaking when it rises, 0 otherwise. The network
        has no second pole, so it approaches this only far above its pole: the block's :attr:`~linkelf.blocks.analog.Ctle.peaking_db`,
        which reads the response up to f_baud only, is lower (the example's network at 53.125 GBd: 3.517 dB there, 3.522 dB here)."""
        return max(self.ideal_peaking_db, 0.0)

    # ------------------------------------------------------------------ the contract

    def values(self) -> tuple:
        """Its values at one setting, ``((name, value, unit), ...)``: R1, C1, R2, C2, all given."""
        return tuple((n, _scalar(self, n), u) for n, u in (("r1_ohm", "ohm"), ("c1_f", "F"), ("r2_ohm", "ohm"), ("c2_f", "F")))

    def with_output_load(self, c_f: float) -> "PassiveRcCtle":
        """The same network with ``c_f`` more on C2 (one setting); itself when ``c_f`` is 0."""
        if not c_f:
            return self
        return replace(self, c2_f=_scalar(self, "c2_f") + float(c_f))

    def sections(self) -> tuple:
        return (self.zpk(),)

    def transfer(self, f_hz) -> np.ndarray:
        """:meth:`h`."""
        return self.h(f_hz)

    @property
    def has_noise(self) -> bool:
        """Above 0 K its resistors make noise."""
        return bool(self.temperature_k > 0)

    def noise_sources(self, f_hz) -> dict:
        """:func:`~linkelf.core.noise.devices.passive_noise_sources`."""
        return passive_noise_sources(self, f_hz)


@dataclass(frozen=True)
class CtleCascade(CtleCircuit):
    """CTLE circuits in cascade, each driving the next one's input (module notes): source-degenerated pairs, or any topologies of the
    contract (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`).

    Stage k's output node holds its own load and stage k + 1's input capacitance (its ``input_load_f``, a pair's ``c_in_f``), added
    here once (:meth:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit.with_output_load`); the last stage's load holds what the
    CTLE drives. A setting index selects every stage's tables at once: each stage's tables have the cascade's number of settings, or
    one value. Its noise is each stage's through every later stage; its large-signal path runs each compressing stage's own loop, in
    order, and the others' linear sections between them.

    Parameters
    ----------
    stages : sequence of CtleCircuit
        At least one; the first with no input capacitance.

    Raises
    ------
    ValueError
        No stage, a stage that is not a topology of the contract, a first stage with an input capacitance, or stages whose tables
        differ in length.

    Examples
    --------
    The second stage's 6 fF of input join the first stage's 10 fF at its output, once:

    >>> first = SourceDegeneratedCtle(20e-3, 200.0, 159.15e-15, 250.0, 10e-15)
    >>> second = SourceDegeneratedCtle(20e-3, 200.0, 159.15e-15, 250.0, 15.9e-15, c_in_f=6e-15)
    >>> two = CtleCascade((first, second))
    >>> two.node_loads, round(first.textbook(two.node_loads[0]).f_pole2_hz / 1e9, 3)
    ((6e-15, 0.0), 39.789)
    """

    stages: tuple

    def __post_init__(self):
        st = tuple(self.stages)
        if not st or not all(isinstance(s, CtleCircuit) for s in st):
            raise ValueError("a cascade is one or more CTLE circuits, each a topology of the contract (CtleCircuit: a "
                             "SourceDegeneratedCtle, a PassiveRcCtle, a CtleCascade or another)")
        if any(st[0].at(i).input_load_f > 0 for i in range(st[0].n_settings)):
            raise ValueError("the first stage's input capacitance (c_in_f) loads what drives the CTLE: give it to the RxPort that closes "
                             "the section before it (its c_f), once, and c_in_f 0 here")
        sizes = {s.n_settings for s in st} - {1}
        if len(sizes) > 1:
            raise ValueError(f"the stages' tables have one length; got {sorted(sizes)}")
        object.__setattr__(self, "stages", st)

    @property
    def n_settings(self) -> int:
        sizes = {s.n_settings for s in self.stages} - {1}
        return sizes.pop() if sizes else 1

    def at(self, index: int) -> "CtleCascade":
        """Setting ``index`` of every stage (a stage of one setting keeps it)."""
        n = self.n_settings
        if not 0 <= int(index) < n:
            raise ValueError(f"setting index {index} is outside 0 .. {n - 1}")
        return CtleCascade(tuple(s.at(int(index)) if s.n_settings > 1 else s for s in self.stages))

    @property
    def node_loads(self) -> tuple:
        """The capacitance each stage's output node takes from the next stage, F: stage k + 1's input load (a pair's ``c_in_f``), 0
        after the last."""
        return tuple(s.input_load_f for s in self.stages[1:]) + (0.0,)

    def members(self) -> tuple:
        """Each stage with its output node's load added (one setting), in order."""
        return tuple(s.with_output_load(c) for s, c in zip(self.stages, self.node_loads))

    @property
    def compresses(self) -> bool:
        return any(getattr(s, "compresses", False) for s in self.stages)

    def h(self, f_hz) -> np.ndarray:
        """The product of the stages' H, each with its node's load: :meth:`transfer`."""
        return self.transfer(f_hz)

    def transfer(self, f_hz) -> np.ndarray:
        """The product of the stages' H, each with its node's load."""
        out = np.ones(np.shape(f_hz), dtype=complex)
        for m in self.members():
            out = out * m.transfer(f_hz)
        return out

    def zpk(self) -> tuple:
        """Each stage's zpk with its node's load, in order."""
        return tuple(z for m in self.members() for z in m.sections())

    def sections(self) -> tuple:
        """:meth:`zpk`."""
        return self.zpk()

    def with_output_load(self, c_f: float) -> "CtleCascade":
        """The same cascade with ``c_f`` more on its last stage's output node; itself when ``c_f`` is 0."""
        if not c_f:
            return self
        return CtleCascade(self.stages[:-1] + (self.stages[-1].with_output_load(c_f),))

    @property
    def has_noise(self) -> bool:
        return any(s.has_noise for s in self.stages)

    def noise_sources(self, f_hz) -> dict:
        """:func:`~linkelf.core.noise.devices.cascade_noise_sources` of its loaded stages."""
        return cascade_noise_sources(self.members(), f_hz)

    def large_signal(self, grid: SampleGrid):
        """Each stage's large-signal path in order, a stage that has none by its linear sections on ``grid``; None when no stage has
        one."""
        members = self.members()
        paths = [m.large_signal(grid) for m in members]
        if all(p is None for p in paths):
            return None
        return ChainPath(p if p is not None else LinearPath(_discretized(m.sections(), grid)) for m, p in zip(members, paths))

    def power_w(self, supply_v: float) -> float:
        """The sum of the stages' power that model one, W.

        Raises
        ------
        ValueError
            No stage models a power.
        """
        got = []
        for s in self.stages:
            try:
                got.append(s.power_w(supply_v))
            except ValueError:
                pass
        if not got:
            raise ValueError("no stage of the cascade models a power (a pair needs its tail current)")
        return float(sum(got))

    @property
    def dc_gain(self) -> float:
        return float(np.prod([s.dc_gain for s in self.stages]))

    @property
    def peaking_db(self) -> float:
        """The cascade's own peaking over every frequency, dB, as :attr:`SourceDegeneratedCtle.peaking_db` reads a pair's; the block's
        :attr:`~linkelf.blocks.analog.Ctle.peaking_db` reads the link's band, 0 to f_baud, only."""
        zs = self.zpk()
        return _peaking_db(self.h, Zpk(np.concatenate([z.zeros_rad_s for z in zs]), np.concatenate([z.poles_rad_s for z in zs]), 1.0))


def _discretized(sections, grid: SampleGrid) -> np.ndarray:
    """A linear stage's sections on the grid, by the grid's rule."""
    sos = [discretize_zpk(z, grid.fs_hz, grid.method, f_match_hz=grid.f_match_hz) for z in sections]
    return sos[0] if len(sos) == 1 else np.vstack(sos)


def ctle_circuit_stages(circuit) -> tuple:
    """A circuit as ``(stage, c_next_f)`` pairs in signal order: a lone pair or a passive network is one, with no load added. Kept for
    the code that calls it; a block reads a circuit through the contract, not through this.

    Raises
    ------
    ValueError
        Not a :class:`SourceDegeneratedCtle`, :class:`PassiveRcCtle` or :class:`CtleCascade`; or a lone pair with an input capacitance
        (it belongs to what drives the CTLE).
    """
    if isinstance(circuit, CtleCascade):
        return tuple(zip(circuit.stages, circuit.node_loads))
    if isinstance(circuit, SourceDegeneratedCtle):
        CtleCascade((circuit,))                                           # checks the input capacitance
        return ((circuit, 0.0),)
    if isinstance(circuit, PassiveRcCtle):
        return ((circuit, 0.0),)
    raise ValueError(f"a CTLE's circuit is a SourceDegeneratedCtle, a PassiveRcCtle or a CtleCascade, not {type(circuit).__name__}")


# ------------------------------------------------------------------ the pair's large-signal current

class PairSections(NamedTuple):
    """One compressing stage on a grid (:func:`pair_sections`).

    Attributes
    ----------
    law : DifferentialPairLaw
    split_s : float
        The slope g the law is split at, F(x) = g x - N(x): the pair's g_m.
    loop : numpy.ndarray, float or None
        Sections of L(s) = (1 / 2) / (C_S s + 1 / R_S + g / 2), the degeneration's loop filter; a number with no C_S (the loop is
        algebraic); None with R_S = 0 (no loop: v_SD = 0).
    load : numpy.ndarray
        Sections of the load, R_D / (1 + s R_D C_node), from the differential current to the output voltage.
    """

    law: DifferentialPairLaw
    split_s: float
    loop: object
    load: np.ndarray


def _sections(zpk: Zpk, fs_hz: float, method: str, f_match_hz) -> np.ndarray:
    if zpk.poles_rad_s.size == 0 and zpk.zeros_rad_s.size == 0:
        return np.array([[float(zpk.gain), 0.0, 0.0, 1.0, 0.0, 0.0]])
    return discretize_zpk(zpk, fs_hz, method, f_match_hz=f_match_hz)


def pair_sections(stage: SourceDegeneratedCtle, fs_hz: float, *, method: str = "bilinear", f_match_hz=None,
                  c_next_f: float = 0.0) -> PairSections:
    """A compressing pair's loop and load as discrete sections at ``fs_hz``, by the rule ``method`` (and ``f_match_hz``) of
    :func:`~linkelf.core.operators.sampled_filters.discretize_zpk`: the same rule as the stage's small-signal filter, so that a small
    drive gives that filter's output (module notes).

    Raises
    ------
    ValueError
        A stage with no tail current, or whose degeneration loop's pole, (1 + g_m R_S / 2) / (R_S C_S), is too fast for the grid: above
        about fs / pi, where the trapezoid rule's loop filter rings from sample to sample and the fixed point is not a contraction.
    """
    law = stage.pair_law()
    g, r_s, c_s, r_d, c_l, _ = stage._values(c_next_f)
    if c_l > 0:
        load = Zpk(np.zeros(0), np.array([-1.0 / (r_d * c_l)]), 1.0 / c_l)
    else:
        load = Zpk(np.zeros(0), np.zeros(0), r_d)
    if r_s == 0:
        loop = None
    elif c_s == 0:
        loop = 0.5 / (1.0 / r_s + g / 2.0)
    else:
        pole = (1.0 / r_s + g / 2.0) / c_s
        loop = _sections(Zpk(np.zeros(0), np.array([-pole]), 0.5 / c_s), fs_hz, method, f_match_hz)
        if not loop[0, 4] <= 0.0:                           # a1 = -a: the discrete pole a = -a1 rings when negative
            raise ValueError(f"the pair's degeneration loop has its pole at {pole / (2 * math.pi) / 1e9:.4g} GHz, too fast for a grid at "
                             f"{fs_hz / 1e9:.4g} GS/s (above about fs / pi): run more samples per UI")
    return PairSections(law, g, loop, _sections(load, fs_hz, method, f_match_hz))


def _affine_scan(alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """x[n] = alpha[n] x[n - 1] + beta[n] from x[-1] = 0, by a scan of the affine maps in log2(n) vector steps (each step composes
    every map with the one ``step`` before it), with no division, so that a small alpha only forgets."""
    a, b = alpha.copy(), beta.copy()
    step = 1
    while step < a.size:
        b[step:] = a[step:] * b[:-step] + b[step:]
        a[step:] = a[step:] * a[:-step]
        step *= 2
    return b


def pair_output(sections: PairSections, u, state=None, *, tolerance: float = PAIR_TOLERANCE,
                max_iterations: int = PAIR_MAX_ITERATIONS) -> tuple:
    """A compressing pair's output voltage for the differential input ``u`` on its grid, one chunk (module notes).

    The degeneration's equation C_S dv/dt + v / R_S = F(u - v) / 2, discretized by the sections' rule (the trapezoid rule), is implicit
    in each sample. With F(x) = g x - N(x) it reads v = T(v) = L[g v + F(u - v)], a fixed point over the whole chunk, each T one filter
    pass from the chunk's starting state. It is solved from v = L[g u], the small-signal solution, by Newton steps on v - T(v) = 0:
    the step d solves d = L0[k d] + (T(v) - v), k = g - F'(u - v) and L0 the loop filter from rest, which for the loop's one section is
    a first-order recursion with coefficients that vary per sample, solved by a scan in log2(n) vector steps (the plain passes v = T(v) contract by at most (g_m R_S / 2) / (1 + g_m R_S / 2) each, so a heavily degenerated pair driven hard
    into its limit took hundreds of passes, 423 at g_m R_S / 2 = 20). Every evaluation of T counts as a pass. A step that does not
    shrink the largest move is halved, each half tried by one more pass, until one does, up to 8 times; the first that does is taken
    and the Newton steps go on from it. If none does, the solve goes back to the last point it took and makes a plain pass from there,
    v = T(v) at that point, which always contracts, and the Newton steps start again from the result (a drive
    that changes every UI on a heavily degenerated pair took up to 394 passes with the plain pass from the step that failed, and 91
    with the halving). It stops when no sample's T(v) - v exceeds ``tolerance`` times the larger of V* and the input's peak, the plain
    passes' test, and takes T(v) there, so the answer is the plain passes' to within that tolerance. Then i = F(u - v) through the
    load's sections. With no C_S the loop is algebraic and each sample's Newton step is its own. A loop of more than one section, or
    of a higher order, takes plain passes only.

    Parameters
    ----------
    sections : PairSections
    u : array_like
        The differential input, V.
    state : tuple, optional
        ``(loop, load)`` filter states from the previous chunk; None starts from rest.
    tolerance : float, default :data:`PAIR_TOLERANCE`
    max_iterations : int, default :data:`PAIR_MAX_ITERATIONS`
        Passes (every evaluation of the loop: Newton steps, halved steps and plain passes) before it gives up; at least 1.

    Returns
    -------
    tuple
        ``(y, state, passes)``: the output, V; the states for the next chunk; the passes the loop took (0 with no loop).

    Raises
    ------
    RuntimeError
        The passes did not settle within ``max_iterations``, or ``max_iterations`` below 1 on a pair with a loop.
    """
    u = np.asarray(u, dtype=float)
    loop_state, load_state = (None, None) if state is None else state
    law, g, loop = sections.law, sections.split_s, sections.loop
    passes = 0
    if loop is None:
        v = np.zeros(u.shape)
    else:
        if int(max_iterations) < 1:
            raise RuntimeError(f"the pair's degeneration loop needs at least one pass, not max_iterations={max_iterations}")
        algebraic = isinstance(loop, float)
        if not algebraic:
            b0, b1, b2, _, a1, a2 = (float(c) for c in loop[0])
            first_order = loop.shape[0] == 1 and b2 == 0.0 and a2 == 0.0

        def run(rhs):
            if algebraic:
                return loop * rhs, loop_state
            return sos_chunk(loop, rhs, loop_state)

        def t_of(v):                                        # T(v) = L[g v + F(u - v)], its move T(v) - v and the largest
            tv, st = run(g * v + law(u - v))
            res = tv - v
            return tv, st, res, float(np.max(np.abs(res), initial=0.0))
        v = run(g * u)[0]
        tol = float(tolerance) * max(law.v_star_v, float(np.max(np.abs(u), initial=0.0)))
        newton = algebraic or first_order
        best, last, moved = math.inf, None, math.inf                # the last accepted point: its largest move, (v, T(v))
        while True:
            if passes >= int(max_iterations):
                raise RuntimeError(f"the pair's degeneration loop did not settle in {max_iterations} passes (last move {moved:.3g} V)")
            passes += 1
            tv, out_state, res, moved = t_of(v)
            if moved <= tol:
                v = tv
                break
            if not newton:
                v = tv                                              # a plain pass, which contracts
                continue
            if moved >= best and last is not None:                  # the step did not shrink the largest move: halve it
                v0, tv0 = last
                d, took = v - v0, False
                for _ in range(_PAIR_HALVINGS):
                    if passes >= int(max_iterations):
                        break
                    d = 0.5 * d
                    passes += 1
                    tv, out_state, res, moved = t_of(v0 + d)
                    if moved < best:
                        v, took = v0 + d, True
                        break
                if not took:
                    v, best, last = tv0, math.inf, None             # no half did: a plain pass from the last accepted point
                    continue
                if moved <= tol:
                    v = tv
                    break
            best, last = moved, (v, tv)
            k = g - law.slope(u - v)                        # d(rhs)/dv = g - F'(u - v), from 0 to g
            if algebraic:
                v = v + res / (1.0 - loop * k)
                continue
            den = 1.0 - b0 * k                              # above 0: b0 g < 1 for the trapezoid rule's loop section
            alpha = np.empty(u.shape)
            beta = np.empty(u.shape)
            if u.size:
                alpha[0], beta[0] = 0.0, res[0] / den[0]
                alpha[1:] = (b1 * k[:-1] - a1) / den[1:]
                beta[1:] = (res[1:] + a1 * res[:-1]) / den[1:]
            v = v + _affine_scan(alpha, beta)
        loop_state = out_state
    y, load_state = sos_chunk(sections.load, law(u - v), load_state)
    return y, (loop_state, load_state), passes


class PairPath(LargeSignalPath):
    """A compressing pair's large-signal path
    (:class:`~linkelf.core.signal.analog.circuit_contract.LargeSignalPath`): its law in its degeneration's loop, then its
    load (:func:`pair_output` on :func:`pair_sections`), one chunk at a time from the state the last chunk left. A Live setting is not
    supported: the loop's state across a change of its sections is not built.

    Parameters
    ----------
    sections : PairSections
    """

    level = "circuit"
    supports_live_setting = False

    def __init__(self, sections: PairSections):
        self.sections = sections

    def laws(self) -> tuple:
        return (PathLaw("differential pair", self.sections.law, "gate-source drive, V", "differential current, A"),)

    def process(self, x, state) -> tuple:
        y, nxt, _ = pair_output(self.sections, x, state)
        return y, nxt
