"""The circuit model library's peaking networks: shunt and series inductive peaking on a transconductor's output, reference
entries (no class yet), each equation derived here and checked against an independent device-level nodal solve.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity

__all__ = ["ENTRIES", "SHUNT_INDUCTIVE", "SERIES_INDUCTIVE", "draw_shunt_inductive", "draw_series_inductive"]


_MOHAN = Reference("S. S. Mohan, M. del Mar Hershenson, S. P. Boyd and T. H. Lee, \"Bandwidth Extension in CMOS with Optimized "
                   "On-Chip Inductors\", IEEE J. Solid-State Circuits, vol. 35, no. 3, 2000",
                   "section II: shunt peaking's m = R^2 C / L, its maximally flat amplitude, its best group delay and its bandwidth "
                   "extension; the spiral's series resistance", "ecen721_2000_tia_bw_ext_inductors_mohan_jssc")
_SHEKHAR = Reference("S. Shekhar, J. S. Walling and D. J. Allstot, \"Bandwidth Extension Techniques for CMOS Amplifiers\", IEEE J. "
                     "Solid-State Circuits, vol. 41, no. 11, 2006",
                     "sections II and III: shunt peaking's bandwidth extension (1.84 at most, with 1.5 dB of peaking; 1.72 maximally "
                     "flat) and series peaking, which splits the drain's capacitance from the load's (Table I)",
                     "ecen721_2006_passive_bw_extension_techniques_shekhar_jssc")
_THESIS = Reference("Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "chapter 4: a stage's g_m from its gain, its bandwidth and its self-loading",
                    "ucb_eecs_2016_178")


# ------------------------------------------------------------------ schematics

def draw_shunt_inductive(sd):
    """Shunt peaking: R in series with L from the output to the supply, C_L at the output, a transconductor driving it."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(2, 0), gate_side="left", label="$g_m$")
    _draw.wire(sd, d, m1.gate, (m1.gate[0] - 0.8, m1.gate[1]))
    _draw.port(sd, d, (m1.gate[0] - 0.8, m1.gate[1]), "$v_{in}$")
    _draw.ground(sd, d, m1.source)
    _draw.wire(sd, d, (2, 0), (2, 0.6))
    _draw.two(sd, d, "Resistor", (2, 0.6), (2, 2.4), "$R$", loc="bottom")
    _draw.two(sd, d, "Inductor", (2, 2.4), (2, 4.2), "$L$", loc="bottom")
    _draw.supply(sd, d, (2, 4.2), "$V_{DD}$")
    _draw.dot(sd, d, (2, 0.6))
    _draw.wire(sd, d, (2, 0.6), (4.6, 0.6))
    _draw.dot(sd, d, (3.5, 0.6))
    _draw.two(sd, d, "Capacitor", (3.5, 0.6), (3.5, -1.4), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (3.5, -1.4))
    _draw.port(sd, d, (4.6, 0.6), "$v_{out}$", loc="right")
    return d


def draw_series_inductive(sd):
    """Series peaking: R and the drain's C_1 at the transconductor, L in series to the load's C_2."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(2, 0), gate_side="left", label="$g_m$")
    _draw.wire(sd, d, m1.gate, (m1.gate[0] - 0.8, m1.gate[1]))
    _draw.port(sd, d, (m1.gate[0] - 0.8, m1.gate[1]), "$v_{in}$")
    _draw.ground(sd, d, m1.source)
    _draw.wire(sd, d, (2, 0), (2, 0.6))
    _draw.two(sd, d, "Resistor", (2, 0.6), (2, 2.6), "$R$", loc="bottom")
    _draw.supply(sd, d, (2, 2.6), "$V_{DD}$")
    _draw.dot(sd, d, (2, 0.6))
    _draw.wire(sd, d, (2, 0.6), (3.2, 0.6))
    _draw.dot(sd, d, (3.2, 0.6))
    _draw.two(sd, d, "Capacitor", (3.2, 0.6), (3.2, -1.4), "$C_1$", loc="bottom")
    _draw.ground(sd, d, (3.2, -1.4))
    _draw.two(sd, d, "Inductor", (3.2, 0.6), (5.6, 0.6), "$L$")
    _draw.dot(sd, d, (5.6, 0.6))
    _draw.two(sd, d, "Capacitor", (5.6, 0.6), (5.6, -1.4), "$C_2$", loc="bottom")
    _draw.ground(sd, d, (5.6, -1.4))
    _draw.wire(sd, d, (5.6, 0.6), (6.6, 0.6))
    _draw.port(sd, d, (6.6, 0.6), "$v_{out}$", loc="right")
    return d


# ------------------------------------------------------------------ shunt peaking

_B = "(1 - 2 / m - 2 / m ** 2)"
_GM_FF = "abs(g_m - s * C_gd) ** 2"

#: the circuit model library's entry ``peaking.shunt_inductive``; its page: :doc:`/circuits/peaking.shunt_inductive`
SHUNT_INDUCTIVE = CircuitEntry(
    key="peaking.shunt_inductive",
    name="Shunt inductive peaking",
    family="peaking",
    status="reference",
    implementation=None,
    summary="An inductor in series with a stage's load resistor: its rising impedance makes up for the falling impedance of the "
            "output node's capacitance, so the bandwidth for the same R and C grows by x(m), m = R^2 C / L, at the price of peaking "
            "for a small m. m = 1 + sqrt(2) gives a maximally flat amplitude (x = 1.72), m about 3.1 the flattest group delay.",
    schematic=draw_shunt_inductive,
    small_signal="The transconductor as g_m v_in from the output to ground with its own C_dd at the output (C_gd of it feeding the "
                 "input forward), r_o infinite; the load Z = (R + s L) || 1 / (s C), C = C_L + C_dd. The gain is -(g_m - s C_gd) Z.",
    system_parameters=(
        Quantity("A0", r"A_0", "V/V", "the DC gain's magnitude"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth of the output node's impedance"),
        Quantity("m", r"m", "", "the response's shape, R^2 C / L: 1 + sqrt(2) maximally flat amplitude, about 3.1 flattest delay"),
        Quantity("C_L", r"C_L", "F", "the loading: the output node's capacitance without the transconductor's own drain"),
    ),
    circuit_parameters=(
        Quantity("g_m", r"g_m", "S", "the transconductor's g_m"),
        Quantity("R", r"R", "ohm", "the branch's whole resistance: the resistor and the inductor's loss R_s"),
        Quantity("L", r"L", "H", "the peaking inductor"),
        Quantity("R_drawn", r"R_{drawn}", "ohm", "the resistor itself, R less the inductor's loss (not drawn: R stands for both)"),
        Quantity("I_D", r"I_D", "A", "the transconductor's current (not drawn)"),
        Quantity("C", r"C", "F", "the output node's whole capacitance (not drawn: C_L is, the drain with the device)"),
    ),
    derived=(
        Quantity("x_m", r"x(m)", "", "the bandwidth over the RC bandwidth 1 / (2 pi R C)"),
        Quantity("R_s", r"R_s", "ohm", "the inductor's series loss at the band edge"),
        Quantity("C_gd", r"C_{gd}", "F", "the transconductor's gate-drain capacitance, part of C"),
        Quantity("Z", r"Z(s)", "ohm", "the output node's impedance"),
        Quantity("H", r"H(s)", "V/V", "the voltage gain"),
        Quantity("tau_g0", r"\tau_{g}(0)", "s", "the group delay at DC"),
        Quantity("m_flat", r"m_{flat}", "", "the m of a maximally flat amplitude"),
        Quantity("m_delay", r"m_{delay}", "", "the m of a maximally flat group delay"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("S_M1", r"S_{M1}", "V^2/Hz", "the transconductor's channel noise referred to the input"),
        Quantity("S_R", r"S_R", "V^2/Hz", "the branch resistance's noise (the resistor and the inductor's loss) referred to the input"),
        Quantity("S_in", r"S_{in}", "V^2/Hz", "the whole input-referred noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the transconductor's V* and channel length", "M1"),
        DeviceUse("rho_dd", "at the transconductor's V*, its drain at the output's DC voltage", "M1"),
        DeviceUse("rho_gd", "at the transconductor's V*, its drain at the output's DC voltage", "M1"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at the transconductor's V*", "M1"),
        DeviceUse("v_star", "the transconductor's bias, 2 I_D / g_m", "M1"),
        DeviceUse("q_ind", "the peaking inductor as drawn, read at f_3dB", "L"),
        DeviceUse("v_dd", "the stage's supply", ""),
    ),
    free_variables=(
        FreeChoice("m", "smaller extends the bandwidth further, to 1.85 at m = sqrt(2) with 1.5 dB of peaking; 1 + sqrt(2) is the "
                     "widest flat amplitude (1.72), about 3.1 the flattest delay (1.57); larger tends to the plain RC stage"),
        FreeChoice("v_star", "sets I_D for the g_m the gain fixed"),
    ),
    relations=(
        Relation("extension", "system_to_circuit", "x_m",
                 "sqrt(m ** 2 / 2 * (sqrt(" + _B + " ** 2 + 4 / m ** 2) - " + _B + "))",
                 "the bandwidth extension: the positive root x^2 of (1 + x^2 / m^2) / ((1 - x^2 / m)^2 + x^2) = 1 / 2, x = w R C"),
        Relation("r_from_response", "system_to_circuit", "R", "(x_m - 2 * pi * f_3dB * rho_dd * A0 / omega_T) / (2 * pi * f_3dB * C_L)",
                 "R from the bandwidth on C_L and the transconductor's own drain: w R (C_L + rho_dd g_m / w_T) = x(m) with g_m = A0 / R"),
        Relation("g_m_from_response", "system_to_circuit", "g_m", "A0 / R", "the transconductor from the gain"),
        Relation("node_capacitance", "loading", "C", "C_L + rho_dd * g_m / omega_T", "the output node's whole capacitance"),
        Relation("bridging", "loading", "C_gd", "rho_gd * g_m / omega_T", "the part of C that feeds the input forward"),
        Relation("inductor_from_response", "system_to_circuit", "L", "R ** 2 * C / m", "L from the shape"),
        Relation("inductor_loss", "loading", "R_s", "2 * pi * f_3dB * L / q_ind", "the inductor's loss at the band edge, in the branch",
                 note="Held constant at its band-edge value; a spiral's loss rises with frequency (skin and proximity)."),
        Relation("resistor_to_draw", "system_to_circuit", "R_drawn", "R - R_s", "the resistor, the inductor's loss taken out of R"),
        Relation("bias_current", "power", "I_D", "g_m * v_star / 2", "the transconductor's current"),
        Relation("flat_amplitude", "system_to_circuit", "m_flat", "1 + sqrt(2)",
                 "|Z / R|^2's x^2 term is 1 / m^2 - 1 + 2 / m: zero at m = 1 + sqrt(2)"),
        Relation("flat_delay", "system_to_circuit", "m_delay", "1 / smallest_positive_root(1, 0, 3, -1)",
                 "the group delay's w^2 term is a^3 + 3 a - 1 (a = 1 / m, in units of R C): zero at m = 3.10"),
        Relation("shape", "circuit_to_system", "m", "R ** 2 * C / L", "the shape of a circuit"),
        Relation("impedance", "circuit_to_system", "Z", "(R + s * L) / (1 + s * R * C + s ** 2 * L * C)", "the output node's impedance"),
        Relation("gain", "circuit_to_system", "H", "-(g_m - s * C_gd) * Z", "the voltage gain, C_gd's feed-forward zero included"),
        Relation("dc_gain", "circuit_to_system", "A0", "g_m * R", "the DC gain"),
        Relation("bandwidth", "circuit_to_system", "f_3dB", "x_m / (2 * pi * R * C)", "Z's -3 dB bandwidth", note="Z's: the gain's own is a little higher, C_gd's zero lifting it."),
        Relation("group_delay", "circuit_to_system", "tau_g0", "R * C * (1 - 1 / m)", "the group delay at DC: R C less L / R"),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m / " + _GM_FF, "the transconductor's noise at the input"),
        Relation("noise_r", "noise", "S_R", "4 * k_B * T * R / (" + _GM_FF + " * abs(R + s * L) ** 2)",
                 "the branch's resistance at the input: its voltage noise divided by the gain through the branch"),
        Relation("noise_total", "noise", "S_in", "S_M1 + S_R", "the sources are independent"),
        Relation("power", "power", "P", "I_D * v_dd", "the transconductor's current from the supply"),
    ),
    limits=(
        Limit("gain_bandwidth_past_f_t", "2 * pi * f_3dB * rho_dd * A0 / omega_T >= x_m",
              "the gain-bandwidth A0 f_3dB at or past x(m) f_T / rho_dd: the transconductor's own drain alone sets a lower bandwidth"),
        Limit("inductor_too_lossy", "q_ind <= x_m / m",
              "the inductor's loss at the band edge, R x(m) / (m Q), takes all of R: no resistor is left to draw"),
    ),
    approximations=(
        "The transconductor's r_o infinite; an ideal source at its gate.",
        "The inductor's loss a constant resistance at its band-edge value; its own capacitance (its self-resonance) left out: Mohan "
        "et al. and Shekhar et al. treat it, and a bridging capacitor across L is a topology of its own.",
        "f_3dB is the output node's impedance's; the gain's bandwidth is a little higher by C_gd's feed-forward zero at g_m / C_gd.",
    ),
    references=(_MOHAN, _SHEKHAR, _THESIS),
)


# ------------------------------------------------------------------ series peaking

#: the circuit model library's entry ``peaking.series_inductive``; its page: :doc:`/circuits/peaking.series_inductive`
SERIES_INDUCTIVE = CircuitEntry(
    key="peaking.series_inductive",
    name="Series inductive peaking",
    family="peaking",
    status="reference",
    implementation=None,
    summary="An inductor in series between a stage's drain node (its load resistor R and the drain's own capacitance C_1) and the "
            "load's capacitance C_2: it splits the node's capacitance so each charges in turn. Designed maximally flat (L = R^2 C^2 / "
            "(2 C_2)), the bandwidth extension grows with the drain's share k = C_1 / C, to 2 at k = 1 / 4 (a third-order Butterworth).",
    schematic=draw_series_inductive,
    small_signal="The transconductor as g_m v_in from the drain node to ground with its own C_dd there (C_gd of it feeding the input "
                 "forward), r_o infinite; R and C_1 at the drain node, L from it to the output, C_2 at the output. The "
                 "transimpedance to the output is R / (1 + a_1 s + a_2 s^2 + a_3 s^3), a_1 = R C, a_2 = L C_2, a_3 = R L C_1 C_2.",
    system_parameters=(
        Quantity("A0", r"A_0", "V/V", "the DC gain's magnitude"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth to the output"),
        Quantity("C_1", r"C_1", "F", "the loading at the drain node: its whole capacitance, the transconductor's own drain and the pad"),
        Quantity("C_2", r"C_2", "F", "the loading at the output: the load's capacitance"),
    ),
    circuit_parameters=(
        Quantity("g_m", r"g_m", "S", "the transconductor's g_m"),
        Quantity("R", r"R", "ohm", "the load resistor at the drain node"),
        Quantity("L", r"L", "H", "the series inductor"),
        Quantity("I_D", r"I_D", "A", "the transconductor's current (not drawn)"),
    ),
    derived=(
        Quantity("k", r"k", "", "the drain node's share of the capacitance, C_1 / (C_1 + C_2)"),
        Quantity("x_k", r"x(k)", "", "the maximally flat design's bandwidth over 1 / (2 pi R (C_1 + C_2))"),
        Quantity("a_1", r"a_1", "s", "the denominator's first coefficient"),
        Quantity("a_2", r"a_2", "s^2", "the denominator's second coefficient"),
        Quantity("a_3", r"a_3", "s^3", "the denominator's third coefficient"),
        Quantity("Z", r"Z(s)", "ohm", "the transimpedance from the drain current to the output"),
        Quantity("C_dev", r"C_{dev}", "F", "the transconductor's own drain capacitance, part of C_1"),
        Quantity("C_1ext", r"C_{1,ext}", "F", "what of C_1 is left for the pad and the wiring"),
        Quantity("C_gd", r"C_{gd}", "F", "the transconductor's gate-drain capacitance, part of C_dev"),
        Quantity("P", r"P", "W", "the power from the supply"),
        Quantity("S_M1", r"S_{M1}", "V^2/Hz", "the transconductor's channel noise referred to the input"),
        Quantity("S_R", r"S_R", "V^2/Hz", "R's noise referred to the input"),
        Quantity("S_in", r"S_{in}", "V^2/Hz", "the whole input-referred noise"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the transconductor's V* and channel length", "M1"),
        DeviceUse("rho_dd", "at the transconductor's V*, its drain at the drain node's DC voltage", "M1"),
        DeviceUse("rho_gd", "at the transconductor's V*, its drain at the drain node's DC voltage", "M1"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at the transconductor's V*", "M1"),
        DeviceUse("v_star", "the transconductor's bias, 2 I_D / g_m", "M1"),
        DeviceUse("v_dd", "the stage's supply", ""),
    ),
    free_variables=(
        FreeChoice("L", "the maximally flat choice R^2 C^2 / (2 C_2) here; a larger L trades passband peaking for more bandwidth "
                     "(Shekhar et al., Table I)"),
        FreeChoice("v_star", "sets I_D for the g_m the gain fixed"),
    ),
    relations=(
        Relation("share", "system_to_circuit", "k", "C_1 / (C_1 + C_2)", "the drain node's share of the capacitance"),
        Relation("extension", "system_to_circuit", "x_k", "sqrt(smallest_positive_root(k ** 2 / 4, 1 / 4 - k, 0, -1))",
                 "the maximally flat design's -3 dB point: |D|^2 = 1 + (1/4 - k) x^4 + (k^2 / 4) x^6 = 2, x = w R C"),
        Relation("r_from_response", "system_to_circuit", "R", "x_k / (2 * pi * f_3dB * (C_1 + C_2))", "R from the bandwidth"),
        Relation("inductor_from_response", "system_to_circuit", "L", "R ** 2 * (C_1 + C_2) ** 2 / (2 * C_2)",
                 "the maximally flat L: a_2 = a_1^2 / 2 takes the w^2 term out of |D|^2"),
        Relation("g_m_from_response", "system_to_circuit", "g_m", "A0 / R", "the transconductor from the gain"),
        Relation("bias_current", "power", "I_D", "g_m * v_star / 2", "the transconductor's current"),
        Relation("device_drain", "loading", "C_dev", "rho_dd * g_m / omega_T", "the transconductor's own share of C_1"),
        Relation("pad_share", "loading", "C_1ext", "C_1 - C_dev", "what of C_1 is left for the pad"),
        Relation("bridging", "loading", "C_gd", "rho_gd * g_m / omega_T", "the part of C_dev that feeds the input forward"),
        Relation("coefficient_1", "circuit_to_system", "a_1", "R * (C_1 + C_2)", "the denominator's s term"),
        Relation("coefficient_2", "circuit_to_system", "a_2", "L * C_2", "the denominator's s^2 term"),
        Relation("coefficient_3", "circuit_to_system", "a_3", "R * L * C_1 * C_2", "the denominator's s^3 term"),
        Relation("transimpedance", "circuit_to_system", "Z", "R / (1 + a_1 * s + a_2 * s ** 2 + a_3 * s ** 3)",
                 "the drain current to the output"),
        Relation("dc_gain", "circuit_to_system", "A0", "g_m * R", "the DC gain"),
        Relation("bandwidth", "circuit_to_system", "f_3dB",
                 "sqrt(smallest_positive_root(a_3 ** 2, a_2 ** 2 - 2 * a_1 * a_3, a_1 ** 2 - 2 * a_2, -1)) / (2 * pi)",
                 "the -3 dB bandwidth of any L: the first w^2 where |D(j w)|^2 = 2"),
        Relation("noise_m1", "noise", "S_M1", "4 * k_B * T * gamma_n * g_m / abs(g_m - s * C_gd) ** 2",
                 "the transconductor's noise at the input"),
        Relation("noise_r", "noise", "S_R", "4 * k_B * T / (R * abs(g_m - s * C_gd) ** 2)",
                 "R's current noise enters where the signal current does"),
        Relation("noise_total", "noise", "S_in", "S_M1 + S_R", "the sources are independent"),
        Relation("power", "power", "P", "I_D * v_dd", "the transconductor's current from the supply"),
    ),
    limits=(
        Limit("device_exceeds_drain_node", "C_dev >= C_1",
              "the transconductor's own drain already fills the C_1 the design took: nothing is left for the pad, and the drain "
              "node is slower than the response needs"),
    ),
    approximations=(
        "The transconductor's r_o infinite; an ideal source at its gate.",
        "The inductor lossless and without its own capacitance; the drain node's C_1 given whole (the transconductor's own drain in "
        "it), so a design is checked by C_1,ext rather than solved with the device.",
        "The maximally flat design is flat for k at most 1 / 4; above, its x^4 term turns negative and the passband peaks.",
    ),
    references=(_SHEKHAR, _MOHAN),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (SHUNT_INDUCTIVE, SERIES_INDUCTIVE)
