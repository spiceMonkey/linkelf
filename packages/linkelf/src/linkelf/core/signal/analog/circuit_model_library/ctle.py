"""The circuit model library's CTLE entries: the source-degenerated pair, the passive RC equalizer and a cascade of stages,
each built (:mod:`linkelf.core.signal.analog.ctle_circuit`), its equations derived here and checked against an independent nodal solve
and against the class.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.ctle_circuit import CtleCascade, PassiveRcCtle, SourceDegeneratedCtle

__all__ = ["ENTRIES", "SOURCE_DEGENERATED_PAIR", "PASSIVE_RC", "CASCADE", "draw_source_degenerated_pair", "draw_passive_rc",
           "draw_cascade"]


_PALERMO_CTLE = Reference("S. Palermo, \"RX FIR & CTLE Equalization\", ECEN 689 High-Speed Links Circuits and Systems, lecture 18, "
                          "Texas A&M University, 2010", "slides 11 to 15: the passive RC CTLE and the source-degenerated pair",
                          "palermo_l18_689_2010")
_JUNG = Reference("K. Jung, Y. Lu and E. Alon, \"Power Analysis and Optimization for High-Speed I/O Transceivers\", 54th IEEE "
                  "International Midwest Symposium on Circuits and Systems (MWSCAS), 2011, doi 10.1109/MWSCAS.2011.6026623",
                  "section III: the degenerated CTLE's power from V*, its integrated thermal noise", "jung_lu_alon_2011")
_THESIS = Reference("Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "chapter 4, Eqs. 4.1 to 4.15: g_m from the gain, the pole and the self-loading ratio",
                    "ucb_eecs_2016_178")


# ------------------------------------------------------------------ schematics

def draw_source_degenerated_pair(sd):
    """The source-degenerated pair: R_S and C_S between the two sources, a tail I_T / 2 under each, R_D and C_L at each drain."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(0, 0), gate_side="left", label="$g_m$")
    m2 = _draw.nmos(sd, d, drain=(6, 0), gate_side="right", label="$g_m$")
    for x, xc, xo, side in ((0, 1.5, 2.3, "right"), (6, 4.5, 3.7, "left")):
        _draw.wire(sd, d, (x, 0), (x, 0.5))
        _draw.two(sd, d, "Resistor", (x, 0.5), (x, 2.5), "$R_D$", loc="bottom" if x == 0 else "top")
        _draw.supply(sd, d, (x, 2.5), "$V_{DD}$")
        _draw.dot(sd, d, (x, 0.5))
        _draw.wire(sd, d, (x, 0.5), (xo, 0.5))
        _draw.dot(sd, d, (xc, 0.5))
        _draw.two(sd, d, "Capacitor", (xc, 0.5), (xc, -0.8), "$C_L$", loc="bottom" if x == 0 else "top")
        _draw.ground(sd, d, (xc, -0.8))
        _draw.port(sd, d, (xo, 0.5), "$v_{o-}$" if x == 0 else "$v_{o+}$", loc="top")
    for m, side, name in ((m1, -1, "$v_{in+}$"), (m2, 1, "$v_{in-}$")):
        g = m.gate
        _draw.wire(sd, d, g, (g[0] + side * 0.6, g[1]))
        _draw.port(sd, d, (g[0] + side * 0.6, g[1]), name, loc="left" if side < 0 else "right")
    _draw.wire(sd, d, m1.source, (0, -2.3))
    _draw.wire(sd, d, m2.source, (6, -2.3))
    _draw.dot(sd, d, (0, -2.3))
    _draw.dot(sd, d, (6, -2.3))
    _draw.two(sd, d, "Resistor", (0, -2.3), (6, -2.3), "$R_S$")
    _draw.wire(sd, d, (0, -2.3), (0, -3.4))
    _draw.wire(sd, d, (6, -2.3), (6, -3.4))
    _draw.two(sd, d, "Capacitor", (0, -3.4), (6, -3.4), "$C_S$", loc="bottom")
    for x in (0, 6):
        _draw.dot(sd, d, (x, -3.4))
        _draw.two(sd, d, "SourceI", (x, -3.4), (x, -5.4), "$I_T/2$", loc="bottom" if x == 0 else "top")
        _draw.ground(sd, d, (x, -5.4))
    return d


def draw_passive_rc(sd):
    """One leg of the passive RC CTLE: R1 parallel C1 in series, R2 parallel C2 to ground, driven by a voltage."""
    d = _draw.drawing(sd)
    _draw.port(sd, d, (0, 0), "$v_{in}$")
    _draw.wire(sd, d, (0, 0), (0.8, 0))
    _draw.dot(sd, d, (0.8, 0))
    _draw.two(sd, d, "Resistor", (0.8, 0), (3.2, 0), "$R_1$", loc="bottom")
    _draw.wire(sd, d, (0.8, 0), (0.8, 1.2))
    _draw.two(sd, d, "Capacitor", (0.8, 1.2), (3.2, 1.2), "$C_1$")
    _draw.wire(sd, d, (3.2, 1.2), (3.2, 0))
    _draw.dot(sd, d, (3.2, 0))
    _draw.wire(sd, d, (3.2, 0), (6.4, 0))
    for x, name, kind in ((4.0, "$R_2$", "Resistor"), (5.4, "$C_2$", "Capacitor")):
        _draw.dot(sd, d, (x, 0))
        _draw.two(sd, d, kind, (x, 0), (x, -2.0), name, loc="bottom")
        _draw.ground(sd, d, (x, -2.0))
    _draw.port(sd, d, (6.4, 0), "$v_{out}$", loc="right")
    return d


def draw_cascade(sd):
    """Stages in cascade: each node's capacitance its stage's own C_L and the next stage's input C_in, counted once."""
    d = _draw.drawing(sd)
    _draw.port(sd, d, (0, 0), "$v_{in}$")
    x = 0.0
    for k in (1, 2):
        _draw.wire(sd, d, (x, 0), (x + 0.8, 0))
        _draw.box(sd, d, (x + 0.8, -0.8), (x + 2.8, 0.8), f"stage {k}")
        x += 2.8
        _draw.wire(sd, d, (x, 0), (x + 1.6, 0))
        _draw.dot(sd, d, (x + 0.8, 0))
        lab = "$C_{L,1} + C_{in,2}$" if k == 1 else "$C_L$"
        _draw.two(sd, d, "Capacitor", (x + 0.8, 0), (x + 0.8, -2.0), lab, loc="bottom")
        _draw.ground(sd, d, (x + 0.8, -2.0))
        x += 1.6
    _draw.port(sd, d, (x, 0), "$v_{out}$", loc="right")
    return d


# ------------------------------------------------------------------ the source-degenerated pair

_PAIR_SYSTEM = (
    Quantity("f_z", r"f_z", "Hz", "the CTLE family's zero parameter: the response's zero lies at g f_z (IEEE 802.3 Eq. 93A-22's form)"),
    Quantity("f_p1", r"f_{p1}", "Hz", "the first pole"),
    Quantity("f_p2", r"f_{p2}", "Hz", "the second pole, the output node's"),
    Quantity("g", r"g", "V/V", "the DC gain, 10^(g_DC / 20)"),
    Quantity("C_L", r"C_L", "F", "the loading: each output node's capacitance without the pair's own devices (what it drives, its "
             "wiring)"),
)
_PAIR_CIRCUIT = (
    Quantity("g_m", r"g_m", "S", "each input device's transconductance"),
    Quantity("R_S", r"R_S", "ohm", "the total resistance between the two sources"),
    Quantity("C_S", r"C_S", "F", "the total capacitance between the two sources"),
    Quantity("R_D", r"R_D", "ohm", "each side's load resistor"),
    Quantity("C_node", r"C_{node}", "F", "each output node's whole capacitance: C_L and the devices' own drains (not drawn: C_L is, the drains with "
             "the devices)"),
    Quantity("I_T", r"I_T", "A", "the whole tail current, I_T / 2 in each source"),
    Quantity("g_mt", r"g_{m,t}", "S", "each tail source's transconductance (its channel noise); 0 for an ideal tail (not drawn)"),
)
_PAIR_DERIVED = (
    Quantity("A", r"A", "V/V", "the ideal peak gain g_m R_D, f_p1 / f_z"),
    Quantity("B", r"B", "", "the ideal peaking 1 + g_m R_S / 2, f_p1 / (g f_z): the degeneration's loop gain plus one"),
    Quantity("H", r"H(s)", "V/V", "the differential voltage gain v_od / v_id"),
    Quantity("C_in", r"C_{in}", "F", "each gate's capacitance as a load on what drives it, below the zero"),
    Quantity("P", r"P", "W", "the pair's power from its supply"),
    Quantity("V_swing", r"V_{swing}", "V", "the differential output's limit at DC, +-I_T R_D"),
    Quantity("V_in_max", r"V_{in,max}", "V", "the differential input at DC that steers the whole tail current into one side"),
    Quantity("S_pair", r"S_{pair}", "V^2/Hz", "the input pair's channel noise, referred to the differential input"),
    Quantity("S_degeneration", r"S_{R_S}", "V^2/Hz", "R_S's thermal noise, referred to the differential input"),
    Quantity("S_load", r"S_{R_D}", "V^2/Hz", "the two R_D's thermal noise, referred to the differential input"),
    Quantity("S_tail", r"S_{tail}", "V^2/Hz", "the two tail sources' channel noise, referred to the differential input"),
)

#: the circuit model library's entry ``ctle.source_degenerated_pair``; its page: :doc:`/circuits/ctle.source_degenerated_pair`
SOURCE_DEGENERATED_PAIR = CircuitEntry(
    key="ctle.source_degenerated_pair",
    name="Source-degenerated differential pair",
    family="ctle",
    status="built",
    implementation=SourceDegeneratedCtle,
    choose="The usual continuous-time equalizer: it gives gain and drives its load.",
    summary="The active CTLE: a differential pair whose sources are joined by R_S in parallel with C_S. Its zero is the degeneration's "
            "corner, its first pole that corner raised by the degeneration's loop gain, its second the output node's. Tuned per "
            "setting by R_S and C_S; g_m and R_D are shared by every setting.",
    schematic=draw_source_degenerated_pair,
    small_signal="Each half circuit: the input device as g_m from drain to source (r_o infinite), its source node loaded by Y_S = "
                 "(2 / R_S)(1 + s R_S C_S) (half the degeneration to the virtual ground), its drain by Y_L = 1 / R_D + s C_node. "
                 "With v_id / 2 on the gate, H = g_m Y_S / ((g_m + Y_S) Y_L). Device level for the loading and the noise: C_gs, C_gd, "
                 "C_dd and the channel noise 4 k T gamma_n g_m from drain to source; each tail a current source of g_m,t.",
    system_parameters=_PAIR_SYSTEM,
    circuit_parameters=_PAIR_CIRCUIT,
    derived=_PAIR_DERIVED,
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the input devices' V* and channel length", "M1, M2"),
        DeviceUse("rho_dd", "at the input devices' V* and channel length, the drain at its mid-swing voltage", "M1, M2"),
        DeviceUse("rho_gd", "at the input devices' V* and channel length, the drain at its mid-swing voltage", "M1, M2"),
        DeviceUse("gamma_n", "the white drain-current noise of the input devices in saturation at their V*", "M1, M2"),
        DeviceUse("f_flicker", "the input devices' 1/f corner at their bias and size", "M1, M2"),
        DeviceUse("v_star", "the input devices' bias, 2 I_D / g_m = I_T / g_m", "M1, M2"),
        DeviceUse("v_dd", "the CTLE's supply", ""),
    ),
    free_variables=(
        FreeChoice("v_star", "sets I_T = g_m V* for the g_m the response fixed: smaller for less power, larger for a wider linear "
                     "range and a higher f_T"),
        FreeChoice("omega_T", "the input devices' channel length and V* choose it: a higher f_T leaves less of the output node to the "
                     "devices' own drains, so a smaller g_m and less power"),
    ),
    relations=(
        Relation("peak_gain", "system_to_circuit", "A", "f_p1 / f_z", "the ideal peak gain g_m R_D the poles and zero ask for"),
        Relation("peaking", "system_to_circuit", "B", "f_p1 / (g * f_z)", "the ideal peaking 1 + g_m R_S / 2"),
        Relation("g_m_from_response", "system_to_circuit", "g_m",
                 "2 * pi * f_p2 * A * C_L / (1 - 2 * pi * f_p2 * rho_dd * A / omega_T)",
                 "g_m from the second pole on the load and the devices' own drains: g_m R_D = A with R_D = 1 / (w_p2 (C_L + rho_dd g_m "
                 "/ w_T)), solved for g_m",
                 "SourceDegeneratedCtle.from_response",
                 "With omega_T infinite (no device capacitance) g_m = A w_p2 C_L. The class takes rho_dd = 1 (finding 1)."),
        Relation("node_capacitance", "loading", "C_node", "C_L + rho_dd * g_m / omega_T",
                 "the output node's capacitance: the load and each device's own drain, C_dd = rho_dd C_gg = rho_dd g_m / w_T",
                 "SourceDegeneratedCtle.from_response"),
        Relation("r_d_from_response", "system_to_circuit", "R_D", "1 / (2 * pi * f_p2 * C_node)", "the load resistor from the second pole", "SourceDegeneratedCtle.from_response"),
        Relation("r_s_from_response", "system_to_circuit", "R_S", "2 * (B - 1) / g_m", "the degeneration resistor from the peaking", "SourceDegeneratedCtle.from_response"),
        Relation("c_s_from_response", "system_to_circuit", "C_S", "1 / (2 * pi * g * f_z * R_S)",
                 "the degeneration capacitor puts the zero at g f_z",
                 "SourceDegeneratedCtle.from_response", "R_S = 0 (B = 1) has no degeneration: C_S is then 0 in the class."),
        Relation("tail_current", "power", "I_T", "g_m * v_star", "the tail current from the devices' V*: I_D = I_T / 2 = g_m V* / 2", "SourceDegeneratedCtle.from_response"),
        Relation("transfer", "circuit_to_system", "H",
                 "g_m * R_D * (1 + s * R_S * C_S) / ((1 + g_m * R_S / 2 + s * R_S * C_S) * (1 + s * R_D * C_node))",
                 "the differential gain, exact with r_o infinite", "SourceDegeneratedCtle.h",
                 "A finite r_o adds terms of order R_D / r_o and R_S / r_o (the class's h takes it; this form does not)."),
        Relation("dc_gain", "circuit_to_system", "g", "g_m * R_D / (1 + g_m * R_S / 2)", "the DC gain", "SourceDegeneratedCtle.textbook"),
        Relation("zero_parameter", "circuit_to_system", "f_z", "1 / (2 * pi * g * R_S * C_S)",
                 "the family's f_z: the circuit's zero 1 / (2 pi R_S C_S) is g f_z", "SourceDegeneratedCtle.textbook"),
        Relation("first_pole", "circuit_to_system", "f_p1", "(1 + g_m * R_S / 2) / (2 * pi * R_S * C_S)",
                 "the first pole: the zero raised by the degeneration's loop gain", "SourceDegeneratedCtle.textbook"),
        Relation("second_pole", "circuit_to_system", "f_p2", "1 / (2 * pi * R_D * C_node)", "the output node's pole", "SourceDegeneratedCtle.textbook"),
        Relation("input_capacitance", "loading", "C_in",
                 "(1 - rho_gd) * g_m / (omega_T * (1 + g_m * R_S / 2)) + rho_gd * g_m * (1 + g_m * R_D / (1 + g_m * R_S / 2)) / omega_T",
                 "each gate's load below the zero: C_gs bootstrapped by the source's following, C_gd multiplied by the gain (Miller)", "",
                 "Below the zero only: where C_S bypasses R_S the source stops following and C_gs loads fully, and the Miller term "
                 "follows |H|. The class takes C_in as given (finding 2)."),
        Relation("noise_pair", "noise", "S_pair", "8 * k_B * T * gamma_n / g_m * (1 + f_flicker / f)",
                 "the two input devices' channel noise at the input: flat (each device's 4 k T gamma_n / g_m, two of them)", "linkelf.core.noise.devices.pair_noise_sources"),
        Relation("noise_degeneration", "noise", "S_degeneration", "4 * k_B * T * R_S / abs(1 + s * R_S * C_S) ** 2",
                 "R_S's 4 k T / R_S at the input: R_S's own voltage noise, shorted by C_S above the zero", "linkelf.core.noise.devices.pair_noise_sources"),
        Relation("noise_load", "noise", "S_load", "8 * k_B * T / (R_D * g_m ** 2) * abs(1 + g_m * R_S / (2 * (1 + s * R_S * C_S))) ** 2",
                 "the two R_D's 4 k T / R_D at the input, divided by the degenerated transconductance", "linkelf.core.noise.devices.pair_noise_sources"),
        Relation("noise_tail", "noise", "S_tail", "2 * k_B * T * gamma_n * g_mt * R_S ** 2 / abs(1 + s * R_S * C_S) ** 2",
                 "the two tails' channel noise at the input: their differential half through the source admittance", "linkelf.core.noise.devices.pair_noise_sources",
                 "An ideal, symmetric tail (g_m,t = 0) adds none; a common-mode part is rejected by the symmetric circuit."),
        Relation("power", "power", "P", "I_T * v_dd", "the two tail sources from the supply", "SourceDegeneratedCtle.power_w"),
        Relation("swing", "large_signal", "V_swing", "I_T * R_D", "the differential output's limit at DC: the whole tail in one R_D", "SourceDegeneratedCtle.output_swing_v"),
        Relation("input_range", "large_signal", "V_in_max", "sqrt(2) * v_star + I_T * R_S / 2",
                 "the input that steers the whole tail into one device at DC (square-law devices): the bare pair's sqrt(2) V* and the "
                 "drop of I_T / 2 across R_S", "",
                 "Square-law devices; where C_S bypasses R_S the high-frequency path steers fully at sqrt(2) V* alone."),
    ),
    limits=(
        Limit("zero_above_first_pole", "f_p1 < g * f_z", "the zero g f_z above the first pole: the peaking 1 + g_m R_S / 2 below 1 needs "
              "R_S below 0", "SourceDegeneratedCtle.from_response"),
        Limit("gain_bandwidth_past_f_t", "2 * pi * f_p2 * rho_dd * A / omega_T >= 1",
              "the gain-bandwidth A f_p2 at or past f_T / rho_dd: the devices' own drains alone set a pole below f_p2 at that gain", "SourceDegeneratedCtle.from_response"),
    ),
    approximations=(
        "r_o infinite in the closed forms; the class's transfer takes a finite r_o exactly.",
        "C_S, R_S total between the sources (the half circuit sees R_S / 2 and 2 C_S); the compact model in UCB/EECS-2016-178 writes the "
        "half circuit's values, its 1 + g_m R_S being 1 + g_m R_S / 2 here.",
        "The device capacitances other than the drains' are left out of the transfer; C_node holds the output node's.",
        "The noise is differential and white (with the input devices' 1/f corner); the halves are independent.",
    ),
    findings=(
        "from_response's transit-frequency form takes each device's drain capacitance as g_m / omega_T, that is rho_dd = 1. The general "
        "form has rho_dd (the self-loading ratio, gamma in UCB/EECS-2016-178 Eq. 4.3): with rho_dd below 1 the class over-estimates "
        "C_node and g_m, on the safe side. The class could take rho_dd as a device figure.",
        "The class takes the input capacitance c_in_f as given; this entry gives its form from the devices (C_gs bootstrapped by the "
        "degeneration, C_gd by the Miller gain), checked against a device-level solve. Deriving c_in_f in from_response would count the "
        "cascade's input loads from the devices.",
    ),
    references=(_PALERMO_CTLE, _JUNG, _THESIS),
)


# ------------------------------------------------------------------ the passive RC CTLE

#: the circuit model library's entry ``ctle.passive_rc``; its page: :doc:`/circuits/ctle.passive_rc`
PASSIVE_RC = CircuitEntry(
    key="ctle.passive_rc",
    name="Passive RC equalizer",
    family="ctle",
    status="built",
    implementation=PassiveRcCtle,
    summary="A passive CTLE: R1 in parallel with C1 in series with the signal, R2 in parallel with C2 to ground, in each leg. It takes "
            "the low frequencies down and gains nothing at Nyquist.",
    schematic=draw_passive_rc,
    small_signal="A divider of Z1 = R1 || 1 / (s C1) over Z2 = R2 || 1 / (s C2), driven by a voltage source of no impedance and loaded "
                 "by nothing but C2 (which holds the load's capacitance).",
    system_parameters=(
        Quantity("g", r"g", "V/V", "the DC gain R2 / (R1 + R2), between 0 and 1"),
        Quantity("f_zero", r"f_{zero}", "Hz", "the zero, 1 / (2 pi R1 C1)"),
        Quantity("f_pole", r"f_{pole}", "Hz", "the pole"),
        Quantity("C_2", r"C_2", "F", "the loading: the output node's capacitance to ground, the load's own included"),
    ),
    circuit_parameters=(
        Quantity("R_1", r"R_1", "ohm", "the series resistor"),
        Quantity("C_1", r"C_1", "F", "the series capacitor"),
        Quantity("R_2", r"R_2", "ohm", "the shunt resistor (a shunt across both outputs is 2 R_2)"),
    ),
    derived=(
        Quantity("g_hf", r"g_{HF}", "V/V", "the high-frequency gain C1 / (C1 + C2)"),
        Quantity("H", r"H(s)", "V/V", "the voltage gain"),
        Quantity("Z_out", r"Z_{out}", "ohm", "the output impedance, Z1 || Z2"),
        Quantity("Z_in", r"Z_{in}", "ohm", "the input impedance its driver sees, Z1 + Z2"),
        Quantity("S_out", r"S_{out}", "V^2/Hz", "the two legs' resistors' noise at the differential output"),
    ),
    relations=(
        Relation("hf_gain_from_response", "system_to_circuit", "g_hf", "g * f_pole / f_zero",
                 "the gain the pole leaves: g times the peaking f_pole / f_zero"),
        Relation("c1_from_response", "system_to_circuit", "C_1", "g_hf * C_2 / (1 - g_hf)", "C1 from the high-frequency divider"),
        Relation("r1_from_response", "system_to_circuit", "R_1", "1 / (2 * pi * f_zero * C_1)", "R1 puts the zero"),
        Relation("r2_from_response", "system_to_circuit", "R_2", "R_1 * g / (1 - g)", "R2 from the DC divider"),
        Relation("transfer", "circuit_to_system", "H", "R_2 * (1 + s * R_1 * C_1) / ((R_1 + R_2) + s * R_1 * R_2 * (C_1 + C_2))",
                 "the divider", "PassiveRcCtle.h"),
        Relation("dc_gain", "circuit_to_system", "g", "R_2 / (R_1 + R_2)", "the DC gain", "PassiveRcCtle.dc_gain"),
        Relation("zero", "circuit_to_system", "f_zero", "1 / (2 * pi * R_1 * C_1)", "the zero", "PassiveRcCtle.zero_hz"),
        Relation("pole", "circuit_to_system", "f_pole", "(R_1 + R_2) / (2 * pi * R_1 * R_2 * (C_1 + C_2))", "the pole", "PassiveRcCtle.pole_hz"),
        Relation("output_impedance", "loading", "Z_out", "1 / (1 / R_1 + s * C_1 + 1 / R_2 + s * C_2)",
                 "what the next stage sees"),
        Relation("input_impedance", "loading", "Z_in", "R_1 / (1 + s * R_1 * C_1) + R_2 / (1 + s * R_2 * C_2)",
                 "what the driver must drive: it falls to the capacitors' at high frequency", "",
                 "The class assumes a driver of no impedance; a driver's own resistance adds to R1 and moves the zero and the pole."),
        Relation("noise", "noise", "S_out", "8 * k_B * T * real(1 / (1 / R_1 + s * C_1 + 1 / R_2 + s * C_2))",
                 "the resistors' thermal noise at the differential output: 4 k T Re(Z_out) a leg, two legs (Nyquist's theorem)", "linkelf.core.noise.devices.passive_noise_sources"),
    ),
    limits=(
        Limit("gain_out_of_range", "(g <= 0) or (g >= 1)", "a passive divider's DC gain lies between 0 and 1"),
        Limit("hf_gain_past_unity", "g * f_pole / f_zero >= 1",
              "a high-frequency gain C1 / (C1 + C2) of 1 or more: no finite C1 on that C2 gives it"),
    ),
    approximations=("Driven by a voltage source of no impedance; the load is a capacitance held in C2.",
                    "A pole at or below the zero is a circuit too (a flat or falling shelf, no equalization): not refused."),
    findings=(
        "PassiveRcCtle has no from_response: the closed forms here, R1, C1 and R2 from g, the zero, the pole and "
        "the load C2, are checked by a round trip and the three refusals; the class could take them.",
    ),
    references=(_PALERMO_CTLE,),
)


# ------------------------------------------------------------------ a cascade

#: the circuit model library's entry ``ctle.cascade``; its page: :doc:`/circuits/ctle.cascade`
CASCADE = CircuitEntry(
    key="ctle.cascade",
    name="Cascade of CTLE stages",
    family="ctle",
    status="built",
    implementation=CtleCascade,
    summary="Stages of the CTLE contract in cascade, each driving the next one's gates. Each node's capacitance is its stage's own C_L "
            "and the next stage's input C_in, counted once; the gates draw no other current, so the transfer is the stages' product.",
    schematic=draw_cascade,
    small_signal="Each stage its own small-signal model, its output node loaded by the next stage's input capacitance; no other "
                 "interaction (the next stage's gate draws only that capacitance's current).",
    system_parameters=(Quantity("H_1", r"H_1(s)", "V/V", "the first stage's transfer on its own load plus the next stage's input"),
                       Quantity("H_2", r"H_2(s)", "V/V", "the second stage's transfer on its own load"),
                       Quantity("C_L", r"C_L", "F", "the loading: the last stage's output node's capacitance (what the CTLE drives)")),
    circuit_parameters=(Quantity("C_L1", r"C_{L,1}", "F", "the first stage's own output node capacitance"),
                        Quantity("C_in2", r"C_{in,2}", "F", "the second stage's input capacitance"),
                        Quantity("C_n1", r"C_{n,1}", "F", "the first output node's whole capacitance, C_L1 + C_in2 (not drawn: "
                                 "its two parts are)")),
    derived=(Quantity("H", r"H(s)", "V/V", "the cascade's transfer"),
             Quantity("S_1", r"S_1", "V^2/Hz", "the first stage's own noise at its output"),
             Quantity("S_2", r"S_2", "V^2/Hz", "the second stage's own noise at its output"),
             Quantity("S_out", r"S_{out}", "V^2/Hz", "the cascade's noise at its output")),
    relations=(
        Relation("node_capacitance", "loading", "C_n1", "C_L1 + C_in2", "each inner node's capacitance, each part counted once", "CtleCascade.node_loads"),
        Relation("transfer", "circuit_to_system", "H", "H_1 * H_2", "the stages' product", "CtleCascade.transfer"),
        Relation("noise", "noise", "S_out", "S_1 * abs(H_2) ** 2 + S_2",
                 "each stage's own noise through every later stage",
                 "linkelf.core.noise.devices.cascade_noise_sources"),
    ),
    approximations=("The next stage's input is a capacitance to ground; a gate's C_gs to a degenerated source is partly bootstrapped "
                    "(ctle.source_degenerated_pair's C_in).",),
    references=(_PALERMO_CTLE, _THESIS),
    composite=True,
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (SOURCE_DEGENERATED_PAIR, PASSIVE_RC, CASCADE)
