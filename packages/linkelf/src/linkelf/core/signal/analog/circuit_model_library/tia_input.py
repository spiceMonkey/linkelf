"""The circuit model library's TIA input stages: the common-gate input and the regulated-cascode (RGC) input, reference
entries (no class yet), each equation derived here and checked against an independent device-level nodal solve.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity

__all__ = ["ENTRIES", "COMMON_GATE_INPUT", "REGULATED_CASCODE_INPUT", "draw_common_gate_input", "draw_regulated_cascode_input"]


_PALERMO_TIA = Reference("S. Palermo, \"Transimpedance Amplifiers (TIAs)\", ECEN 689 High-Speed Links Circuits and Systems, lecture 5, "
                         "Texas A&M University", "the common-gate and regulated-cascode input stages", "palermo_l5_689")
_ECEN721_TIA = Reference("S. Palermo, \"Transimpedance Amplifiers\", ECEN 721 Optical Interconnects Circuits and Systems, lecture 5, "
                         "Texas A&M University", "the common-gate TIA's input resistance, bandwidth and noise",
                         "ecen721_lecture5_ee721_tias")
_PARK = Reference("S. M. Park and H.-J. Yoo, \"1.25-Gb/s Regulated Cascode CMOS Transimpedance Amplifier for Gigabit Ethernet "
                  "Applications\", IEEE J. Solid-State Circuits, vol. 39, no. 1, 2004",
                  "section II, Eq. (1): the input resistance divided by one plus the local feedback's gain; Eq. (5): the noise, its "
                  "high-frequency term divided by the booster's g_m", "ecen721_2004_rgc_tia_park_jssc")
_KROMER = Reference("C. Kromer, G. Sialm, T. Morf, M. L. Schmatz, F. Ellinger, D. Erni and H. Jaeckel, \"A Low-Power 20-GHz "
                    "52-dB-ohm Transimpedance Amplifier in 80-nm CMOS\", IEEE J. Solid-State Circuits, vol. 39, no. 6, 2004",
                    "the common-gate input with gain boosting", "ecen721_2004_tia_20ghz_kromer_jssc")
_RAZAVI_TIA = Reference("B. Razavi, \"The Design of a Transimpedance Amplifier\", IEEE Solid-State Circuits Magazine (The Analog Mind), "
                        "2023", "the TIA's noise-bandwidth trade and its input stage", "razavi2023_sscm_tia")


# ------------------------------------------------------------------ schematics

def draw_common_gate_input(sd):
    """The common-gate input: the photodiode's current into M1's source, a bias source I_D under it, R_D and C_L at the drain."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(2, 0), gate_side="left", label="$g_m$")
    _draw.wire(sd, d, m1.gate, (m1.gate[0] - 0.8, m1.gate[1]))
    _draw.port(sd, d, (m1.gate[0] - 0.8, m1.gate[1]), "$V_b$")
    _draw.wire(sd, d, (2, 0), (2, 0.6))
    _draw.two(sd, d, "Resistor", (2, 0.6), (2, 2.6), "$R_D$", loc="bottom")
    _draw.supply(sd, d, (2, 2.6), "$V_{DD}$")
    _draw.dot(sd, d, (2, 0.6))
    _draw.wire(sd, d, (2, 0.6), (4.6, 0.6))
    _draw.dot(sd, d, (3.6, 0.6))
    _draw.two(sd, d, "Capacitor", (3.6, 0.6), (3.6, -1.2), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (3.6, -1.2))
    _draw.port(sd, d, (4.6, 0.6), "$v_{out}$", loc="right")
    _draw.wire(sd, d, m1.source, (2, -2.4))
    _draw.dot(sd, d, (2, -2.4))
    _draw.two(sd, d, "SourceI", (2, -2.4), (2, -4.4), "$I_D$", loc="bottom")
    _draw.ground(sd, d, (2, -4.4))
    _draw.wire(sd, d, (2, -2.4), (-1.4, -2.4))
    _draw.dot(sd, d, (0.2, -2.4))
    _draw.two(sd, d, "Capacitor", (0.2, -2.4), (0.2, -4.4), "$C_{PD}$", loc="bottom")
    _draw.ground(sd, d, (0.2, -4.4))
    _draw.two(sd, d, "SourceI", (-1.4, -4.4), (-1.4, -2.4), "$i_{in}$")
    _draw.ground(sd, d, (-1.4, -4.4))
    return d


def draw_regulated_cascode_input(sd):
    """The regulated-cascode input: M1 a common gate whose gate the booster M_B drives from the input node, through R_B."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(2, 0), gate_side="left", label="$g_{m1}$")       # the devices first: a later element would
    mb = _draw.nmos(sd, d, drain=(-0.6, -2.4), gate_side="right", label="$g_{mB}$")  # turn them with the drawing's direction
    _draw.wire(sd, d, (2, 0), (2, 0.6))
    _draw.two(sd, d, "Resistor", (2, 0.6), (2, 2.6), "$R_D$", loc="bottom")
    _draw.supply(sd, d, (2, 2.6), "$V_{DD}$")
    _draw.dot(sd, d, (2, 0.6))
    _draw.wire(sd, d, (2, 0.6), (4.6, 0.6))
    _draw.dot(sd, d, (3.6, 0.6))
    _draw.two(sd, d, "Capacitor", (3.6, 0.6), (3.6, -1.2), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (3.6, -1.2))
    _draw.port(sd, d, (4.6, 0.6), "$v_{out}$", loc="right")
    g = m1.gate
    _draw.wire(sd, d, g, (-0.6, g[1]), (-0.6, -2.4))
    _draw.dot(sd, d, (-0.6, g[1]))
    _draw.two(sd, d, "Resistor", (-0.6, g[1]), (-0.6, g[1] + 2.6), "$R_B$", loc="bottom")
    _draw.supply(sd, d, (-0.6, g[1] + 2.6))
    _draw.ground(sd, d, mb.source)
    s_y = mb.gate[1]
    _draw.wire(sd, d, m1.source, (2, s_y))
    _draw.wire(sd, d, mb.gate, (2, s_y))
    _draw.dot(sd, d, (2, s_y))
    _draw.two(sd, d, "SourceI", (2, s_y), (2, s_y - 2.0), "$I_{D1}$", loc="bottom")
    _draw.ground(sd, d, (2, s_y - 2.0))
    _draw.wire(sd, d, (2, s_y), (5.0, s_y))
    _draw.dot(sd, d, (3.5, s_y))
    _draw.two(sd, d, "Capacitor", (3.5, s_y), (3.5, s_y - 2.0), "$C_{PD}$", loc="bottom")
    _draw.ground(sd, d, (3.5, s_y - 2.0))
    _draw.two(sd, d, "SourceI", (5.0, s_y - 2.0), (5.0, s_y), "$i_{in}$", loc="bottom")
    _draw.ground(sd, d, (5.0, s_y - 2.0))
    return d


# ------------------------------------------------------------------ the common-gate input

#: the circuit model library's entry ``tia.common_gate_input``; its page: :doc:`/circuits/tia.common_gate_input`
COMMON_GATE_INPUT = CircuitEntry(
    key="tia.common_gate_input",
    name="Common-gate TIA input",
    family="tia",
    status="reference",
    implementation=None,
    summary="An open-loop TIA input: the photodiode's current enters M1's source, whose low input resistance 1 / g_m isolates the "
            "photodiode's capacitance; the current flows on to R_D, which sets the transimpedance. Its noise at low frequencies is "
            "R_D's own, 4 k T / R_T, so the gain and the noise cannot be traded apart as in a feedback TIA.",
    schematic=draw_common_gate_input,
    small_signal="M1 with its gate at AC ground: the channel g_m (v_g - v_s) + g_mb (v_b - v_s) + g_ds (v_d - v_s) from drain to source, "
                 "its source node loaded by C_S (C_PD and M1's own C_ss = rho_ss C_gg), its drain by 1 / R_D + s C_D (C_L and M1's own "
                 "C_dd = rho_dd C_gg). The bias source an ideal current source with its device's channel noise. The input a current "
                 "into the source node.",
    system_parameters=(
        Quantity("R_T", r"R_T", "ohm", "the transimpedance at DC"),
        Quantity("f_in", r"f_{in}", "Hz", "the input node's pole"),
        Quantity("C_PD", r"C_{PD}", "F", "the loading at the input: the input node's capacitance without M1's own source (the "
                 "photodiode, its pad and ESD, the bias device's drain)"),
        Quantity("C_L", r"C_L", "F", "the loading at the output: what the stage drives"),
    ),
    circuit_parameters=(
        Quantity("g_m", r"g_m", "S", "M1's transconductance"),
        Quantity("R_D", r"R_D", "ohm", "the load resistor"),
        Quantity("I_D", r"I_D", "A", "M1's bias current, the bias source's"),
        Quantity("V_ovB", r"V^{*}_B", "V", "the bias device's V* (not drawn)"),
        Quantity("g_mB", r"g_{mB}", "S", "the bias device's transconductance, 2 I_D / V*_B (not drawn)"),
        Quantity("C_S", r"C_S", "F", "the input node's whole capacitance (not drawn: C_PD is, M1's source with the device)"),
        Quantity("C_D", r"C_D", "F", "the output node's whole capacitance (not drawn: C_L is, M1's drain with the device)"),
    ),
    derived=(
        Quantity("g_mp", r"g_m'", "S", "the transconductance the source node sees, g_m (1 + eta_b)"),
        Quantity("g_o", r"g_o", "S", "M1's output conductance g_m / A_v0"),
        Quantity("Z_T", r"Z_T(s)", "ohm", "the transimpedance v_out / i_in"),
        Quantity("R_in", r"R_{in}", "ohm", "the input resistance at DC the photodiode sees"),
        Quantity("R_out", r"R_{out}", "ohm", "the output resistance at DC the next stage sees"),
        Quantity("f_out", r"f_{out}", "Hz", "the output node's pole"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth of the two real poles"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("S_RD", r"S_{R_D}", "A^2/Hz", "R_D's thermal noise referred to the input current"),
        Quantity("S_M1", r"S_{M1}", "A^2/Hz", "M1's channel noise referred to the input current"),
        Quantity("S_B", r"S_{B}", "A^2/Hz", "the bias device's channel noise referred to the input current"),
        Quantity("S_in", r"S_{in}", "A^2/Hz", "the whole input-referred current noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at M1's V* and channel length", "M1"),
        DeviceUse("rho_ss", "at M1's V* and channel length, its source at the input node's DC voltage", "M1"),
        DeviceUse("rho_dd", "at M1's V* and channel length, its drain at the output's mid-swing voltage", "M1"),
        DeviceUse("eta_b", "at M1's V*, its source-body voltage the input node's DC voltage", "M1"),
        DeviceUse("a_v0", "at M1's V*, channel length and drain-source voltage", "M1"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "M1, the bias device"),
        DeviceUse("v_star", "M1's bias, 2 I_D / g_m", "M1"),
        DeviceUse("v_dd", "the TIA's supply", ""),
    ),
    free_variables=(
        FreeChoice("v_star", "sets I_D = g_m V* / 2 for the g_m the input pole fixed: smaller for less power and less drop on R_D"),
        FreeChoice("V_ovB", "the bias device's V*: larger lowers its noise 4 k T gamma_n 2 I_D / V*_B but takes headroom"),
        FreeChoice("omega_T", "M1's channel length and V* choose it: a higher f_T leaves less of the input node to M1's own source"),
    ),
    relations=(
        Relation("r_d_from_response", "system_to_circuit", "R_D", "R_T",
                 "every input current flows through M1 at DC (the bias source is ideal), so the DC transimpedance is R_D"),
        Relation("g_m_from_response", "system_to_circuit", "g_m",
                 "2 * pi * f_in * C_PD / (1 + eta_b - 2 * pi * f_in * rho_ss / omega_T)",
                 "g_m from the input pole on C_PD and M1's own source: g_m (1 + eta_b) = w_in (C_PD + rho_ss g_m / w_T)"),
        Relation("bias_current", "power", "I_D", "g_m * v_star / 2", "M1's current at its V*"),
        Relation("bias_device_g_m", "system_to_circuit", "g_mB", "2 * I_D / V_ovB", "the bias device's transconductance at its V*"),
        Relation("input_node", "loading", "C_S", "C_PD + rho_ss * g_m / omega_T", "the input node's whole capacitance"),
        Relation("output_node", "loading", "C_D", "C_L + rho_dd * g_m / omega_T", "the output node's whole capacitance (C_gd to the "
                 "grounded gate is in C_dd)"),
        Relation("g_m_seen", "circuit_to_system", "g_mp", "g_m * (1 + eta_b)", "the body effect adds to what the source node sees"),
        Relation("output_conductance", "circuit_to_system", "g_o", "g_m / a_v0", "M1's g_ds"),
        Relation("transimpedance", "circuit_to_system", "Z_T",
                 "(g_mp + g_o) / ((1 / R_D + s * C_D) * (g_mp + g_o) + s * C_S * (1 / R_D + s * C_D + g_o))",
                 "the transimpedance, exact with M1's r_o"),
        Relation("transimpedance_dc", "circuit_to_system", "R_T", "R_D", "the DC transimpedance"),
        Relation("input_pole", "circuit_to_system", "f_in", "g_mp / (2 * pi * C_S)", "the input node's pole",
                 note="r_o infinite: the poles of Z_T with g_o = 0 are exactly g_m' / C_S and 1 / (R_D C_D)."),
        Relation("output_pole", "circuit_to_system", "f_out", "1 / (2 * pi * R_D * C_D)", "the output node's pole", note="r_o infinite."),
        Relation("bandwidth", "circuit_to_system", "f_3dB",
                 "sqrt((sqrt((f_in ** 2 + f_out ** 2) ** 2 + 4 * f_in ** 2 * f_out ** 2) - f_in ** 2 - f_out ** 2) / 2)",
                 "the -3 dB frequency of two real poles: the root of (1 + f^2 / f_in^2)(1 + f^2 / f_out^2) = 2", note="r_o infinite."),
        Relation("input_resistance", "loading", "R_in", "(1 + g_o * R_D) / (g_mp + g_o)",
                 "the input resistance at DC: 1 / g_m' raised by the drain's load through r_o"),
        Relation("output_resistance", "loading", "R_out", "R_D",
                 "the output resistance at DC: the source node has no DC path but the ideal bias, so M1's drain looks infinite"),
        Relation("noise_load", "noise", "S_RD", "4 * k_B * T / R_D * abs(1 + s * C_S / g_mp) ** 2",
                 "R_D's 4 k T / R_D at the input: flat at 4 k T / R_T, rising past the input pole", note="r_o infinite."),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m * abs(s * C_S / g_mp) ** 2",
                 "M1's channel noise at the input: none at DC (it circulates in M1), rising as f^2 through C_S", note="r_o infinite."),
        Relation("noise_bias", "noise", "S_B", "4 * k_B * T * gamma_n * g_mB", "the bias device's noise, in parallel with the input"),
        Relation("noise_total", "noise", "S_in", "S_RD + S_M1 + S_B", "the sources are independent"),
        Relation("power", "power", "P", "I_D * v_dd", "the bias current from the supply"),
    ),
    limits=(
        Limit("input_pole_past_f_t", "2 * pi * f_in * rho_ss / omega_T >= 1 + eta_b",
              "the input pole at or past f_T (1 + eta_b) / rho_ss: M1's own source capacitance alone sets a lower pole at any g_m"),
        Limit("no_headroom", "v_dd - I_D * R_D < v_star + V_ovB",
              "the drop on R_D leaves less than V* for M1 and V*_B for the bias device: one of them leaves saturation"),
    ),
    approximations=(
        "The transimpedance and the input resistance are exact with M1's r_o; the poles, the bandwidth and the noise take r_o infinite.",
        "The bias source is ideal (no output conductance); its drain capacitance belongs to C_PD.",
        "The gate is at AC ground, so M1's C_gs and C_sb load the source (C_ss) and its C_gd and C_db the drain (C_dd) exactly.",
        "Saturation at V_DS = V* (a square-law edge) in the headroom limit.",
    ),
    references=(_PALERMO_TIA, _ECEN721_TIA, _KROMER, _RAZAVI_TIA),
)


# ------------------------------------------------------------------ the regulated-cascode input

_G_EFF = "g_m1 * (1 + eta_b + g_mB * R_B / (1 + s * R_B * C_G))"

#: the circuit model library's entry ``tia.regulated_cascode_input``; its page: :doc:`/circuits/tia.regulated_cascode_input`
REGULATED_CASCODE_INPUT = CircuitEntry(
    key="tia.regulated_cascode_input",
    name="Regulated-cascode (RGC) TIA input",
    family="tia",
    status="reference",
    implementation=None,
    summary="A common-gate input whose gate a local booster M_B drives from the input node: the input resistance falls by 1 + g_mB R_B "
            "for the same M1, so a small M1 isolates a large photodiode capacitance. The booster's own node makes the input section "
            "second order; its Q is set by the booster's time constant.",
    schematic=draw_regulated_cascode_input,
    small_signal="Nodes: the input S (C_S to ground), M1's gate G (R_B and C_G to ground, M_B's drain), the output D (R_D and C_D). M1 "
                 "as g_m1 (v_G - v_S) - eta_b g_m1 v_S from D to S, M_B as g_mB v_S from G to ground, r_o infinite. With v_G = -A_B(s) "
                 "v_S, A_B(s) = g_mB R_B / (1 + s R_B C_G), the source node sees G_eff = g_m1 (1 + eta_b + A_B(s)) and Z_T = R_D G_eff "
                 "/ ((G_eff + s C_S)(1 + s R_D C_D)). The devices' bridging capacitances (C_gs1 and C_gd,B between S and G, C_gd1 "
                 "between G and D) are lumped into C_S and C_G by their low-frequency Miller factors.",
    system_parameters=(
        Quantity("R_T", r"R_T", "ohm", "the transimpedance at DC"),
        Quantity("R_in", r"R_{in}", "ohm", "the input resistance at DC the response needs (the input pole on C_S)"),
        Quantity("Q", r"Q", "", "the input section's quality factor (1 / sqrt(2) for a maximally flat input section)"),
        Quantity("C_S", r"C_S", "F", "the loading at the input: the input node's whole capacitance, the photodiode's and the devices' "
                 "own (not drawn: C_PD is)"),
        Quantity("C_G", r"C_G", "F", "the booster node's whole capacitance (not drawn)"),
        Quantity("C_L", r"C_L", "F", "the loading at the output: what the stage drives"),
    ),
    circuit_parameters=(
        Quantity("g_m1", r"g_{m1}", "S", "M1's transconductance"),
        Quantity("g_mB", r"g_{mB}", "S", "the booster's transconductance"),
        Quantity("R_B", r"R_B", "ohm", "the booster's load resistor"),
        Quantity("A_B", r"A_B", "V/V", "the booster's DC gain g_mB R_B (not drawn)"),
        Quantity("R_D", r"R_D", "ohm", "M1's load resistor"),
        Quantity("I_D1", r"I_{D1}", "A", "M1's bias current, the bias source's"),
        Quantity("I_DB", r"I_{DB}", "A", "the booster's current, through R_B (not drawn)"),
        Quantity("V_ovB", r"V^{*}_B", "V", "the input bias device's V* (not drawn)"),
        Quantity("g_mI", r"g_{mI}", "S", "the input bias device's transconductance, 2 I_D1 / V*_B (not drawn)"),
        Quantity("C_D", r"C_D", "F", "the output node's whole capacitance (not drawn: C_L is)"),
        Quantity("C_PD", r"C_{PD}", "F", "the photodiode's share of C_S, with its pad (C_S less the devices' share)"),
    ),
    derived=(
        Quantity("tau_G", r"\tau_G", "s", "the booster node's time constant R_B C_G"),
        Quantity("G_eff", r"G_{eff}(s)", "S", "the transconductance the input node sees"),
        Quantity("Z_T", r"Z_T(s)", "ohm", "the transimpedance v_out / i_in"),
        Quantity("omega_n", r"\omega_n", "rad/s", "the input section's natural frequency"),
        Quantity("C_Sdev", r"C_{S,dev}", "F", "the devices' share of C_S at low frequency"),
        Quantity("C_Gdev", r"C_{G,dev}", "F", "the devices' share of C_G at low frequency"),
        Quantity("A_Bdc", r"A_{B,dc}", "V/V", "the booster gain the DC bias chain allows with every device at V*"),
        Quantity("R_out", r"R_{out}", "ohm", "the output resistance at DC"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("S_RD", r"S_{R_D}", "A^2/Hz", "R_D's noise referred to the input current"),
        Quantity("S_M1", r"S_{M1}", "A^2/Hz", "M1's channel noise referred to the input current"),
        Quantity("S_MB", r"S_{MB}", "A^2/Hz", "the booster's channel noise referred to the input current"),
        Quantity("S_RB", r"S_{R_B}", "A^2/Hz", "R_B's noise referred to the input current"),
        Quantity("S_I", r"S_{I}", "A^2/Hz", "the input bias device's noise"),
        Quantity("S_in", r"S_{in}", "A^2/Hz", "the whole input-referred current noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at each device's V* and channel length (one figure for M1 and M_B)", "M1, M_B"),
        DeviceUse("rho_gd", "at each device's V*, its drain at its DC voltage", "M1, M_B"),
        DeviceUse("rho_ss", "at M1's V*, its source at the input node's DC voltage", "M1"),
        DeviceUse("rho_dd", "at each device's V*, its drain at its DC voltage", "M1, M_B"),
        DeviceUse("eta_b", "at M1's V*, its source-body voltage the input node's DC voltage", "M1"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "M1, M_B, the bias device"),
        DeviceUse("v_star", "M1's and M_B's bias, 2 I_D / g_m", "M1, M_B"),
        DeviceUse("v_th", "M1's and M_B's threshold at their source-body voltages", "M1, M_B"),
        DeviceUse("v_dd", "the TIA's supply", ""),
    ),
    free_variables=(
        FreeChoice("A_B", "the booster's gain: larger divides the input resistance further for a smaller M1, but the DC bias chain "
                     "caps it (A_B,dc) and the booster's node must be faster to hold Q"),
        FreeChoice("v_star", "sets both devices' currents for their g_m and, through the DC chain, the booster gain the supply allows"),
        FreeChoice("V_ovB", "the input bias device's V*: larger lowers its noise but takes the input node's headroom"),
    ),
    relations=(
        Relation("r_d_from_response", "system_to_circuit", "R_D", "R_T", "the DC transimpedance is R_D, as in the common gate"),
        Relation("g_m1_from_response", "system_to_circuit", "g_m1", "1 / (R_in * (1 + eta_b + A_B))",
                 "M1 from the input resistance and the booster's gain"),
        Relation("tau_from_response", "system_to_circuit", "tau_G",
                 "smallest_positive_root(Q ** 2 * g_m1 ** 2 * (1 + eta_b) ** 2, (2 * Q ** 2 * (1 + eta_b) - (1 + eta_b + A_B)) * g_m1 "
                 "* C_S, Q ** 2 * C_S ** 2)",
                 "the booster node's time constant giving the input section its Q: Q^2 (C_S + g_m1 (1 + eta_b) tau)^2 = g_m1 (1 + "
                 "eta_b + A_B) C_S tau, its smaller root (the faster booster, the higher natural frequency)"),
        Relation("r_b_from_response", "system_to_circuit", "R_B", "tau_G / C_G", "R_B from the booster node's time constant"),
        Relation("g_mb_from_response", "system_to_circuit", "g_mB", "A_B / R_B", "the booster's g_m for its gain"),
        Relation("bias_m1", "power", "I_D1", "g_m1 * v_star / 2", "M1's current"),
        Relation("bias_booster", "power", "I_DB", "g_mB * v_star / 2", "the booster's current"),
        Relation("bias_device_g_m", "system_to_circuit", "g_mI", "2 * I_D1 / V_ovB", "the input bias device's transconductance"),
        Relation("output_node", "loading", "C_D", "C_L + rho_dd * g_m1 / omega_T", "the output node's capacitance, M1's C_gd counted "
                 "to ground"),
        Relation("input_node_devices", "loading", "C_Sdev",
                 "(rho_ss + (1 - rho_gd) * A_B) * g_m1 / omega_T + (1 + rho_gd * A_B) * g_mB / omega_T",
                 "the devices' share of C_S: M1's C_ss with its C_gs multiplied by A_B (its gate moves against its source), the "
                 "booster's C_gs and its C_gd multiplied by 1 + A_B (Miller)",
                 note="Low-frequency Miller factors: the gain G/S is A_B at DC."),
        Relation("photodiode_share", "loading", "C_PD", "C_S - C_Sdev", "what of C_S is left for the photodiode and its pad"),
        Relation("gate_node_devices", "loading", "C_Gdev",
                 "(1 - rho_gd) * (1 + 1 / A_B) * g_m1 / omega_T + rho_gd * (1 + R_D * g_m1 * (1 + eta_b + A_B) / A_B) * g_m1 / omega_T "
                 "+ (rho_dd - rho_gd + rho_gd * (1 + 1 / A_B)) * g_mB / omega_T",
                 "the devices' share of C_G: M1's C_gs by 1 + 1 / A_B, its C_gd by the gain from G to the output, R_T / (A_B R_in), "
                 "the booster's drain junction and its C_gd by 1 + 1 / A_B",
                 note="Low-frequency Miller factors. M1's C_gd is the largest term: G and the output move in phase opposition by "
                      "g_m1 R_D (1 + eta_b + A_B) / A_B."),
        Relation("g_eff", "circuit_to_system", "G_eff", _G_EFF, "the transconductance the input node sees, the booster's gain rolling "
                 "off with its node"),
        Relation("transimpedance", "circuit_to_system", "Z_T", "R_D * G_eff / ((G_eff + s * C_S) * (1 + s * R_D * C_D))",
                 "the transimpedance of the lumped model"),
        Relation("transimpedance_dc", "circuit_to_system", "R_T", "R_D", "the DC transimpedance, exact for the device-level circuit"),
        Relation("input_resistance", "circuit_to_system", "R_in", "1 / (g_m1 * (1 + eta_b + g_mB * R_B))",
                 "the input resistance at DC, divided by 1 + eta_b + A_B; exact for the device-level circuit (r_o infinite)"),
        Relation("natural_frequency", "circuit_to_system", "omega_n", "sqrt(g_m1 * (1 + eta_b + g_mB * R_B) / (C_S * R_B * C_G))",
                 "the input section's natural frequency"),
        Relation("quality_factor", "circuit_to_system", "Q",
                 "sqrt(g_m1 * (1 + eta_b + g_mB * R_B) * C_S * R_B * C_G) / (C_S + g_m1 * (1 + eta_b) * R_B * C_G)",
                 "the input section's Q"),
        Relation("output_resistance", "loading", "R_out", "R_D", "the output resistance at DC (r_o infinite)"),
        Relation("booster_gain_dc", "large_signal", "A_Bdc", "2 * (v_dd - 2 * v_th - 2 * v_star) / v_star",
                 "the booster gain the DC chain allows with both devices at V*: its gate on the input node, V_S = V_TH + V*, M1's gate "
                 "V_S + V_TH + V*, so the booster drops V_DD - 2 V_TH - 2 V* on R_B at I_DB = g_mB V* / 2", note="Square-law devices; another A_B moves the devices off that V*."),
        Relation("noise_load", "noise", "S_RD", "4 * k_B * T / R_D * abs(1 + s * C_S / G_eff) ** 2", "R_D's noise at the input"),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m1 * abs(s * C_S / G_eff) ** 2",
                 "M1's channel noise, divided by G_eff in place of the common gate's g_m"),
        Relation("noise_booster", "noise", "S_MB",
                 "4 * k_B * T * gamma_n * g_mB * abs(s * C_S * g_m1 * R_B / ((1 + s * R_B * C_G) * G_eff)) ** 2",
                 "the booster's channel noise moves M1's gate: about 4 k T gamma_n (w C_S)^2 / g_mB for a large A_B"),
        Relation("noise_booster_load", "noise", "S_RB",
                 "4 * k_B * T / R_B * abs(s * C_S * g_m1 * R_B / ((1 + s * R_B * C_G) * G_eff)) ** 2",
                 "R_B's noise, on the same path as the booster's"),
        Relation("noise_bias", "noise", "S_I", "4 * k_B * T * gamma_n * g_mI", "the input bias device's noise, in parallel with the input"),
        Relation("noise_total", "noise", "S_in", "S_RD + S_M1 + S_MB + S_RB + S_I", "the sources are independent"),
        Relation("power", "power", "P", "(I_D1 + I_DB) * v_dd", "both branches from the supply"),
    ),
    limits=(
        Limit("q_out_of_reach", "4 * Q ** 2 * (1 + eta_b) > 1 + eta_b + A_B",
              "the Q asked for is above the most any booster node gives at this gain, sqrt((1 + eta_b + A_B) / (4 (1 + eta_b))): "
              "no tau_G is real"),
        Limit("devices_exceed_input_node", "C_Sdev >= C_S",
              "the devices' own share of the input node already fills the C_S the response allows: nothing is left for the "
              "photodiode"),
        Limit("devices_exceed_gate_node", "C_Gdev >= C_G",
              "the devices' own share of the booster node (M1's gate with its Miller-multiplied C_gd, the booster's drain) already "
              "fills the C_G the design took: no R_B gives the booster node that time constant"),
        Limit("no_headroom", "v_dd - I_D1 * R_D < v_th + 2 * v_star",
              "the drop on R_D brings M1's drain below its gate less V_TH (V_S + V*): M1 leaves saturation"),
    ),
    approximations=(
        "r_o infinite throughout.",
        "The closed forms are the lumped model: every capacitance to ground at its node, the bridging ones by their low-frequency Miller "
        "factors (C_Sdev, C_Gdev). Against the device-level solve the lumped model's -3 dB bandwidth reads 3.5 to 10.3 % high at the "
        "three design points of the tests (asserted within 12 %), the more so the larger the devices' share of C_S (15, 29 and 49 % "
        "at the 3.5, 6.2 and 10.3 % points; their share of C_G, 67, 86 and 62 %, does not "
        "order them): near the band edge the bridging capacitances at the input node load it by other than their DC Miller factors. "
        "C_Sdev and C_Gdev themselves are exact at low frequency, checked against the device-level solve's capacitor currents.",
        "The design takes C_S and C_G as given, the devices' shares in them; C_Sdev and C_Gdev give those shares from the designed "
        "devices, so a design is checked (or iterated) rather than solved in one pass.",
        "One omega_T and rho figures for M1 and M_B (both read at one V*).",
        "The input section has a zero at -G_eff(0) / (g_m1 (1 + eta_b) tau_G) besides its two poles: Q alone does not fix its peaking.",
    ),
    references=(_PARK, _PALERMO_TIA, _ECEN721_TIA, _RAZAVI_TIA),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (COMMON_GATE_INPUT, REGULATED_CASCODE_INPUT)
