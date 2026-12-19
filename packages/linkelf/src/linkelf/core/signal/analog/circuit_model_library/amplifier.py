"""The circuit model library's amplifier stages: the source follower and the cascode stage, reference entries (no class
yet), each equation derived here and checked against an independent device-level nodal solve.

The inverter and CML gain stages and the multi-stage TIA are entries of their own.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity

__all__ = ["ENTRIES", "SOURCE_FOLLOWER", "CASCODE", "draw_source_follower", "draw_cascode"]


_THESIS = Reference("Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "chapter 4: a stage's g_m from its gain, its pole and its self-loading", "ucb_eecs_2016_178")
_RAZAVI_TIA = Reference("B. Razavi, \"The Design of a Transimpedance Amplifier\", IEEE Solid-State Circuits Magazine (The Analog Mind), "
                        "2023", "the follower and cascode stages around a TIA", "razavi2023_sscm_tia")
_PARK = Reference("S. M. Park and H.-J. Yoo, \"1.25-Gb/s Regulated Cascode CMOS Transimpedance Amplifier for Gigabit Ethernet "
                  "Applications\", IEEE J. Solid-State Circuits, vol. 39, no. 1, 2004",
                  "section III: the common-drain (follower) stages after the RGC input, their low-frequency gains",
                  "ecen721_2004_rgc_tia_park_jssc")
_PALERMO_TIA = Reference("S. Palermo, \"Transimpedance Amplifiers (TIAs)\", ECEN 689 High-Speed Links Circuits and Systems, lecture 5, "
                         "Texas A&M University", "the gain stages after a TIA input", "palermo_l5_689")


# ------------------------------------------------------------------ schematics

def draw_source_follower(sd):
    """The source follower: M1's drain at the supply, its source the output with a bias source I_D and C_L."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(2, 0), gate_side="left", label="$g_m$")
    _draw.wire(sd, d, m1.gate, (m1.gate[0] - 0.8, m1.gate[1]))
    _draw.port(sd, d, (m1.gate[0] - 0.8, m1.gate[1]), "$v_{in}$")
    _draw.wire(sd, d, (2, 0), (2, 0.6))
    _draw.supply(sd, d, (2, 0.6), "$V_{DD}$")
    _draw.wire(sd, d, m1.source, (2, -2.2))
    _draw.dot(sd, d, (2, -2.2))
    _draw.two(sd, d, "SourceI", (2, -2.2), (2, -4.2), "$I_D$", loc="bottom")
    _draw.ground(sd, d, (2, -4.2))
    _draw.wire(sd, d, (2, -2.2), (4.6, -2.2))
    _draw.dot(sd, d, (3.5, -2.2))
    _draw.two(sd, d, "Capacitor", (3.5, -2.2), (3.5, -4.2), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (3.5, -4.2))
    _draw.port(sd, d, (4.6, -2.2), "$v_{out}$", loc="right")
    return d


def draw_cascode(sd):
    """The cascode stage: M1 a common source, M2 a common gate on M1's drain, R_D and C_L at M2's drain."""
    d = _draw.drawing(sd)
    m2 = _draw.nmos(sd, d, drain=(2, 1.5), gate_side="left", label="$g_{m2}$")
    m1 = _draw.nmos(sd, d, drain=(2, -0.6), gate_side="left", label="$g_{m1}$")
    _draw.wire(sd, d, m2.source, m1.drain)
    _draw.ground(sd, d, m1.source)
    for m, name in ((m2, "$V_b$"), (m1, "$v_{in}$")):
        _draw.wire(sd, d, m.gate, (m.gate[0] - 0.8, m.gate[1]))
        _draw.port(sd, d, (m.gate[0] - 0.8, m.gate[1]), name)
    _draw.wire(sd, d, (2, 1.5), (2, 2.1))
    _draw.two(sd, d, "Resistor", (2, 2.1), (2, 4.1), "$R_D$", loc="bottom")
    _draw.supply(sd, d, (2, 4.1), "$V_{DD}$")
    _draw.dot(sd, d, (2, 2.1))
    _draw.wire(sd, d, (2, 2.1), (4.6, 2.1))
    _draw.dot(sd, d, (3.5, 2.1))
    _draw.two(sd, d, "Capacitor", (3.5, 2.1), (3.5, 0.1), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (3.5, 0.1))
    _draw.port(sd, d, (4.6, 2.1), "$v_{out}$", loc="right")
    return d


# ------------------------------------------------------------------ the source follower

_H_SF = "(g_m + s * (1 - rho_gd) * g_m / omega_T) / (g_m * (1 + eta_b + 1 / a_v0) + s * (C_L + rho_ss * g_m / omega_T))"
_GS_SF = "abs(g_m + s * (1 - rho_gd) * g_m / omega_T) ** 2"

#: the circuit model library's entry ``amplifier.source_follower``; its page: :doc:`/circuits/amplifier.source_follower`
SOURCE_FOLLOWER = CircuitEntry(
    key="amplifier.source_follower",
    name="Source follower",
    family="amplifier",
    status="reference",
    implementation=None,
    summary="A level shifter and buffer: the output follows the gate at a gain just below 1 (the body effect and r_o take it down), "
            "with an output resistance about 1 / g_m and an input capacitance mostly bootstrapped away. Used to drive a heavy load "
            "or to shift a TIA's level.",
    schematic=draw_source_follower,
    small_signal="M1 with its drain at AC ground and its gate driven by an ideal source: the channel g_m (v_g - v_s) - eta_b g_m v_s - "
                 "g_ds v_s into the source node, C_gs between gate and source, C_gd from the gate to the AC-ground drain, C_sb and "
                 "C_L at the source. H = (g_m + s C_gs) / (g_m (1 + eta_b) + g_ds + s (C_L + C_ss)), C_ss = C_gs + C_sb = rho_ss "
                 "C_gg. The bias source ideal, with its device's channel noise.",
    system_parameters=(
        Quantity("f_p", r"f_p", "Hz", "the output pole"),
        Quantity("C_L", r"C_L", "F", "the loading: the output node's capacitance without M1's own source (what it drives, the bias "
                 "device's drain)"),
    ),
    circuit_parameters=(
        Quantity("g_m", r"g_m", "S", "M1's transconductance"),
        Quantity("I_D", r"I_D", "A", "the bias current"),
        Quantity("V_ovB", r"V^{*}_B", "V", "the bias device's V* (not drawn)"),
        Quantity("g_mB", r"g_{mB}", "S", "the bias device's transconductance, 2 I_D / V*_B (not drawn)"),
    ),
    derived=(
        Quantity("A_v", r"A_v", "V/V", "the DC gain"),
        Quantity("H", r"H(s)", "V/V", "the voltage gain v_out / v_in"),
        Quantity("R_out", r"R_{out}", "ohm", "the output resistance at DC"),
        Quantity("C_in", r"C_{in}", "F", "the input capacitance at low frequency"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("SR", r"SR", "V/s", "the falling slew rate, the bias current on the output node"),
        Quantity("V_range", r"V_{range}", "V", "the output's DC range with both devices in saturation"),
        Quantity("S_M1", r"S_{M1}", "V^2/Hz", "M1's channel noise referred to the input"),
        Quantity("S_B", r"S_B", "V^2/Hz", "the bias device's channel noise referred to the input"),
        Quantity("S_in", r"S_{in}", "V^2/Hz", "the whole input-referred noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at M1's V* and channel length", "M1"),
        DeviceUse("rho_gd", "at M1's V*, its drain at the supply", "M1"),
        DeviceUse("rho_ss", "at M1's V*, its source at the output's DC voltage", "M1"),
        DeviceUse("eta_b", "at M1's V*, its source-body voltage the output's DC voltage", "M1"),
        DeviceUse("a_v0", "at M1's V*, channel length and drain-source voltage", "M1"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "M1, the bias device"),
        DeviceUse("v_star", "M1's bias, 2 I_D / g_m", "M1"),
        DeviceUse("v_dd", "the stage's supply", ""),
    ),
    free_variables=(
        FreeChoice("v_star", "sets I_D for the g_m the pole fixed: smaller for less power, larger for more slew rate per g_m"),
        FreeChoice("V_ovB", "the bias device's V*: larger lowers its noise but shrinks the output's range"),
    ),
    relations=(
        Relation("g_m_from_response", "system_to_circuit", "g_m",
                 "2 * pi * f_p * C_L / (1 + eta_b + 1 / a_v0 - 2 * pi * f_p * rho_ss / omega_T)",
                 "g_m from the output pole on C_L and M1's own source: g_m (1 + eta_b + 1 / A_v0) = w_p (C_L + rho_ss g_m / w_T)"),
        Relation("bias_current", "power", "I_D", "g_m * v_star / 2", "M1's current at its V*"),
        Relation("bias_device_g_m", "system_to_circuit", "g_mB", "2 * I_D / V_ovB", "the bias device's transconductance at its V*"),
        Relation("dc_gain", "circuit_to_system", "A_v", "1 / (1 + eta_b + 1 / a_v0)", "the DC gain: the body effect and r_o hold it "
                 "below 1"),
        Relation("transfer", "circuit_to_system", "H", _H_SF, "the voltage gain, exact for an ideal source at the gate: a zero at "
                 "-g_m / C_gs (C_gs feeds the input forward) and the output pole"),
        Relation("pole", "circuit_to_system", "f_p", "g_m * (1 + eta_b + 1 / a_v0) / (2 * pi * (C_L + rho_ss * g_m / omega_T))",
                 "the output pole"),
        Relation("output_resistance", "loading", "R_out", "1 / (g_m * (1 + eta_b + 1 / a_v0))", "the output resistance at DC"),
        Relation("input_capacitance", "loading", "C_in", "rho_gd * g_m / omega_T + (1 - rho_gd) * g_m * (1 - A_v) / omega_T",
                 "the load on the driver at low frequency: C_gd whole, C_gs bootstrapped by the following"),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m / " + _GS_SF,
                 "M1's channel noise at the input: 4 k T gamma_n / g_m, falling where C_gs feeds the input forward"),
        Relation("noise_bias", "noise", "S_B", "4 * k_B * T * gamma_n * g_mB / " + _GS_SF,
                 "the bias device's noise at the input: it adds at the source node as M1's does"),
        Relation("noise_total", "noise", "S_in", "S_M1 + S_B", "the sources are independent"),
        Relation("power", "power", "P", "I_D * v_dd", "the bias current from the supply"),
        Relation("slew_rate", "large_signal", "SR", "I_D / (C_L + rho_ss * g_m / omega_T)",
                 "a falling input cuts M1 off: the bias current alone discharges the output node"),
        Relation("output_range", "large_signal", "V_range", "v_dd - v_star - V_ovB",
                 "the output's DC range: above V*_B (the bias device saturated), below V_DD - V* (M1 saturated, its drain at V_DD)", note="Square-law saturation edges."),
    ),
    limits=(
        Limit("pole_past_f_t", "2 * pi * f_p * rho_ss / omega_T >= 1 + eta_b + 1 / a_v0",
              "the pole at or past f_T (1 + eta_b + 1 / A_v0) / rho_ss: M1's own source capacitance alone sets a lower pole"),
    ),
    approximations=(
        "An ideal source at the gate; a driver's own resistance R_s adds a second pole with C_gd and C_gs (and, for a large R_s and "
        "C_L, the follower's familiar inductive output and peaking).",
        "The bias source ideal (no output conductance), its drain capacitance in C_L.",
        "Square-law saturation edges in the output range; the slew rate takes M1 fully off.",
    ),
    references=(_RAZAVI_TIA, _PARK, _THESIS),
)


# ------------------------------------------------------------------ the cascode stage

_H_CAS = ("-(g_m1 - s * C_gd1) * (g_m2p + g_o2) / ((1 / R_D + s * C_out + g_o2) * (g_m2p + g_o1 + g_o2 + s * (C_X + C_gd1)) "
          "- g_o2 * (g_m2p + g_o2))")
_DEN_CAS = "abs(g_m2p * (g_m1 - s * C_gd1)) ** 2"

#: the circuit model library's entry ``amplifier.cascode``; its page: :doc:`/circuits/amplifier.cascode`
CASCODE = CircuitEntry(
    key="amplifier.cascode",
    name="Cascode stage",
    family="amplifier",
    status="reference",
    implementation=None,
    summary="A common-source device M1 under a common-gate device M2: M2 holds M1's drain nearly still, so M1's C_gd is multiplied by "
            "about 1 + g_m1 / g_m2 rather than by the stage's gain, and the output resistance rises by about g_m2 r_o2. Its cost is a "
            "second V* of headroom and a non-dominant pole at the middle node.",
    schematic=draw_cascode,
    small_signal="Nodes: the input (an ideal source), the middle node X (M1's drain, M2's source), the output (R_D, C_out). M1 as g_m1 "
                 "v_in and g_o1 from X to ground, C_gd1 between the input and X; M2 as g_m2 (1 + eta_b) v_X and g_o2 from the output "
                 "to X, its gate at AC ground; C_X = M1's drain junction and M2's C_ss at X; C_out = C_L and M2's C_dd at the output.",
    system_parameters=(
        Quantity("A0", r"A_0", "V/V", "the DC gain's magnitude (r_o infinite in the design)"),
        Quantity("f_p", r"f_p", "Hz", "the output (dominant) pole"),
        Quantity("C_L", r"C_L", "F", "the loading: the output node's capacitance without M2's own drain"),
    ),
    circuit_parameters=(
        Quantity("g_m1", r"g_{m1}", "S", "M1's transconductance"),
        Quantity("g_m2", r"g_{m2}", "S", "M2's transconductance"),
        Quantity("R_D", r"R_D", "ohm", "the load resistor"),
        Quantity("I_D", r"I_D", "A", "the stage's current, the same in both devices (not drawn)"),
        Quantity("V_ov2", r"V^{*}_2", "V", "M2's V* (not drawn)"),
        Quantity("C_X", r"C_X", "F", "the middle node's capacitance to ground (not drawn: the devices')"),
        Quantity("C_out", r"C_{out}", "F", "the output node's whole capacitance (not drawn: C_L is)"),
        Quantity("C_gd1", r"C_{gd1}", "F", "M1's gate-drain capacitance, from the input to X (not drawn: M1's)"),
    ),
    derived=(
        Quantity("g_m2p", r"g_{m2}'", "S", "the transconductance X sees, g_m2 (1 + eta_b)"),
        Quantity("g_o1", r"g_{o1}", "S", "M1's output conductance"),
        Quantity("g_o2", r"g_{o2}", "S", "M2's output conductance"),
        Quantity("R_up", r"R_{up}", "ohm", "the resistance looking into M2's drain at DC"),
        Quantity("R_out", r"R_{out}", "ohm", "the output resistance at DC"),
        Quantity("A_dc", r"A_{dc}", "V/V", "the DC gain's magnitude with both r_o"),
        Quantity("H", r"H(s)", "V/V", "the voltage gain v_out / v_in"),
        Quantity("f_X", r"f_X", "Hz", "the middle node's (non-dominant) pole"),
        Quantity("C_in", r"C_{in}", "F", "the input capacitance at low frequency"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("S_M1", r"S_{M1}", "V^2/Hz", "M1's channel noise referred to the input"),
        Quantity("S_M2", r"S_{M2}", "V^2/Hz", "M2's channel noise referred to the input"),
        Quantity("S_RD", r"S_{R_D}", "V^2/Hz", "R_D's noise referred to the input"),
        Quantity("S_in", r"S_{in}", "V^2/Hz", "the whole input-referred noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the devices' V* and channel length (one figure for M1 and M2)", "M1, M2"),
        DeviceUse("rho_gd", "at M1's V*, its drain at the middle node's DC voltage", "M1"),
        DeviceUse("rho_dd", "at each device's V*, its drain at its DC voltage", "M1, M2"),
        DeviceUse("rho_ss", "at M2's V*, its source at the middle node's DC voltage", "M2"),
        DeviceUse("eta_b", "at M2's V*, its source-body voltage the middle node's", "M2"),
        DeviceUse("a_v0", "at each device's V*, channel length and drain-source voltage", "M1, M2"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "M1, M2"),
        DeviceUse("v_star", "M1's bias, 2 I_D / g_m1", "M1"),
        DeviceUse("v_dd", "the stage's supply", ""),
    ),
    free_variables=(
        FreeChoice("V_ov2", "M2's V*: smaller raises g_m2 (a faster middle node, less Miller multiplication of C_gd1, less M2 "
                     "noise) and saves headroom, for a wider M2 and more C_X"),
        FreeChoice("v_star", "M1's V*: sets I_D for the g_m1 the gain and pole fixed"),
    ),
    relations=(
        Relation("g_m1_from_response", "system_to_circuit", "g_m1",
                 "2 * pi * f_p * A0 * C_L / (1 - 2 * pi * f_p * rho_dd * A0 * v_star / (V_ov2 * omega_T))",
                 "g_m1 from the gain and the output pole, M2's own drain on the output node: g_m1 R_D = A0, R_D = 1 / (w_p (C_L + "
                 "rho_dd g_m2 / w_T)), g_m2 = g_m1 V* / V*_2"),
        Relation("r_d_from_response", "system_to_circuit", "R_D", "A0 / g_m1", "the load from the gain"),
        Relation("bias_current", "power", "I_D", "g_m1 * v_star / 2", "the stage's current"),
        Relation("g_m2_from_current", "system_to_circuit", "g_m2", "2 * I_D / V_ov2", "M2 carries the same current at its own V*"),
        Relation("output_node", "loading", "C_out", "C_L + rho_dd * g_m2 / omega_T", "the output node's capacitance: M2's gate at AC "
                 "ground puts its C_gd in C_dd"),
        Relation("middle_node", "loading", "C_X", "(rho_dd - rho_gd) * g_m1 / omega_T + rho_ss * g_m2 / omega_T",
                 "the middle node's capacitance to ground: M1's drain junction and M2's source (C_gs2 to the AC-ground gate, C_sb2)"),
        Relation("bridging", "loading", "C_gd1", "rho_gd * g_m1 / omega_T", "M1's C_gd from the input to X"),
        Relation("g_m_seen", "circuit_to_system", "g_m2p", "g_m2 * (1 + eta_b)", "the body effect adds to what X sees"),
        Relation("output_conductance_1", "circuit_to_system", "g_o1", "g_m1 / a_v0", "M1's g_ds"),
        Relation("output_conductance_2", "circuit_to_system", "g_o2", "g_m2 / a_v0", "M2's g_ds"),
        Relation("transfer", "circuit_to_system", "H", _H_CAS, "the voltage gain, exact with both r_o for an ideal source at the input"),
        Relation("resistance_up", "loading", "R_up", "1 / g_o2 + (1 + g_m2p / g_o2) / g_o1",
                 "looking into M2's drain at DC: r_o2 + r_o1 (1 + g_m2' r_o2)"),
        Relation("output_resistance", "loading", "R_out", "par(R_D, R_up)", "the output resistance at DC"),
        Relation("dc_gain", "circuit_to_system", "A_dc", "g_m1 * (g_m2p + g_o2) / (g_m2p + g_o1 + g_o2) * R_out",
                 "the DC gain's magnitude: M1's current, a little of it lost to r_o1, into R_out"),
        Relation("gain_design", "circuit_to_system", "A0", "g_m1 * R_D", "the DC gain with r_o infinite"),
        Relation("output_pole", "circuit_to_system", "f_p", "1 / (2 * pi * R_D * C_out)", "the output pole (r_o infinite)"),
        Relation("middle_pole", "circuit_to_system", "f_X", "g_m2p / (2 * pi * (C_X + C_gd1))",
                 "the middle node's pole: M2's source looks like 1 / g_m2', C_gd1 to the (ideal) input counted to ground",
                 note="Exact with r_o infinite: the middle node then decouples from the output, whose current it sets."),
        Relation("input_capacitance", "loading", "C_in", "(1 - rho_gd) * g_m1 / omega_T + C_gd1 * (1 + g_m1 / g_m2p)",
                 "the load on the driver at low frequency: C_gs1 and C_gd1 multiplied by the input-to-X gain, about g_m1 / g_m2'", note="r_o infinite."),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m1 / abs(g_m1 - s * C_gd1) ** 2",
                 "M1's channel noise at the input", note="r_o infinite."),
        Relation("noise_m2", "noise", "S_M2", "4 * k_B * T * gamma_n * g_m2 * abs(s * (C_X + C_gd1)) ** 2 / " + _DEN_CAS,
                 "M2's channel noise: none at DC (it circulates in M2), rising through the middle node's capacitance", note="r_o infinite."),
        Relation("noise_load", "noise", "S_RD", "4 * k_B * T / R_D * abs(g_m2p + s * (C_X + C_gd1)) ** 2 / " + _DEN_CAS,
                 "R_D's noise at the input: 4 k T / (g_m1^2 R_D) at low frequency",
                 note="r_o infinite."),
        Relation("noise_total", "noise", "S_in", "S_M1 + S_M2 + S_RD", "the sources are independent"),
        Relation("power", "power", "P", "I_D * v_dd", "the stage's current from the supply"),
    ),
    limits=(
        Limit("gain_bandwidth_past_f_t", "2 * pi * f_p * rho_dd * A0 * v_star / (V_ov2 * omega_T) >= 1",
              "the gain-bandwidth A0 f_p at or past f_T V*_2 / (rho_dd V*): M2's own drain alone sets a lower output pole at that gain"),
        Limit("no_headroom", "v_dd - I_D * R_D < v_star + V_ov2",
              "the drop on R_D leaves less than V* for M1 and V*_2 for M2: one of them leaves saturation"),
    ),
    approximations=(
        "The design and the poles take r_o infinite; the transfer, R_out and the DC gain are exact with both r_o.",
        "An ideal source at the input (C_gs1 then draws current but does not shape H).",
        "One omega_T and rho figures for M1 and M2, read at one V*; with V*_2 apart from V* they differ.",
        "Square-law saturation edges in the headroom limit.",
    ),
    references=(_RAZAVI_TIA, _PALERMO_TIA, _THESIS),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (SOURCE_FOLLOWER, CASCODE)
