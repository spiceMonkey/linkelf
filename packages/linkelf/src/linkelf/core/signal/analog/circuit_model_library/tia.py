"""The circuit model library's built TIA entries: the shunt-feedback TIA around a one-pole voltage amplifier
(:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`), with its output buffer's pole, its equations
derived here and checked against an independent nodal solve and against the class; and the multi-stage TIA over its die
(:class:`~linkelf.core.signal.analog.tia_circuit.MultiStageTia`; its entry new): an inverter core in the shunt-feedback loop and gain stages after it, every device sized from the die's
figures, its closed forms checked against the class. The TIA's input stages (common gate, regulated cascode) are in
:mod:`~linkelf.core.signal.analog.circuit_model_library.tia_input`.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.tia_circuit import MultiStageTia, ShuntFeedbackTia

__all__ = ["ENTRIES", "MULTI_STAGE", "SHUNT_FEEDBACK", "draw_multi_stage", "draw_shunt_feedback"]


_PALERMO_TIA = Reference("S. Palermo, \"Transimpedance Amplifiers (TIAs)\", ECEN 689 Optical Interconnects Circuits and Systems, "
                         "lecture 5, Texas A&M University", "slides 15 to 18 (the feedback TIA, the transimpedance limit), 21 to 28 "
                         "(its input-referred noise)", "palermo_l5_689")
_RAMUS = Reference("X. Ramus, \"Transimpedance Considerations for High-Speed Amplifiers\", Texas Instruments application report "
                   "SBOA122, 2009", "Figure 1, Equations (1) to (13)", "ti_sboa122")
_SACKINGER = Reference("ECEN 720/721 lecture 5, \"TIAs\", Texas A&M University", "the shunt-feedback TIA's noise and bandwidth",
                       "ecen721_lecture5_ee721_tias")


def draw_shunt_feedback(sd):
    """The shunt-feedback TIA: the photodiode's current and C_PD at the summing node with the amplifier's C_in, R_F parallel C_F
    across an inverting amplifier of gain A0 and pole f_A, a buffer of pole f_b after it."""
    d = _draw.drawing(sd)
    e = sd.elements
    amp = d.add(e.Opamp(leads=True).anchor("in1").at((5.4, 0.0)))
    x = (3.4, 0.0)
    _draw.wire(sd, d, amp.in1, x)
    _draw.dot(sd, d, x)
    _draw.wire(sd, d, amp.in2, (amp.in2[0] - 0.4, amp.in2[1]), (amp.in2[0] - 0.4, amp.in2[1] - 0.6))
    _draw.ground(sd, d, (amp.in2[0] - 0.4, amp.in2[1] - 0.6))
    _draw.text(sd, d, (amp.center[0] + 0.15, amp.center[1] - 1.5), "$A_0, f_A$")
    _draw.wire(sd, d, x, (0.0, 0.0))
    for xc, kind, label in ((0.0, "SourceI", "$i_{ph}$"), (1.7, "Capacitor", "$C_{PD}$"), (3.4, "Capacitor", "$C_{in}$")):
        _draw.dot(sd, d, (xc, 0.0))
        _draw.two(sd, d, kind, (xc, 0.0), (xc, -2.0), label, loc="bottom")
        _draw.ground(sd, d, (xc, -2.0))
    out = amp.out
    _draw.wire(sd, d, x, (3.4, 1.8))
    _draw.two(sd, d, "Resistor", (3.4, 1.8), (out[0] + 0.5, 1.8), "$R_F$")
    _draw.wire(sd, d, (3.4, 1.8), (3.4, 3.2))
    _draw.two(sd, d, "Capacitor", (3.4, 3.2), (out[0] + 0.5, 3.2), "$C_F$")
    _draw.wire(sd, d, (out[0] + 0.5, 3.2), (out[0] + 0.5, out[1]))
    _draw.wire(sd, d, out, (out[0] + 0.5, out[1]))
    _draw.dot(sd, d, (out[0] + 0.5, out[1]))
    _draw.wire(sd, d, (out[0] + 0.5, out[1]), (out[0] + 1.2, out[1]))
    _draw.box(sd, d, (out[0] + 1.2, out[1] - 0.7), (out[0] + 3.2, out[1] + 0.7), "$G_b, f_b$")
    _draw.wire(sd, d, (out[0] + 3.2, out[1]), (out[0] + 4.0, out[1]))
    _draw.port(sd, d, (out[0] + 4.0, out[1]), "$v_{out}$", loc="right")
    return d


_Y = "1 / R_F + s * (C_T + C_F)"          # the feedback admittance and the summing node's capacitance, as the noise gain sees them

#: the circuit model library's entry ``tia.shunt_feedback``; its page: :doc:`/circuits/tia.shunt_feedback`
SHUNT_FEEDBACK = CircuitEntry(
    key="tia.shunt_feedback",
    name="Shunt-feedback TIA",
    family="tia",
    status="built",
    implementation=ShuntFeedbackTia,
    choose="The usual low-noise receiver front end: its bandwidth and its noise come from one feedback resistor and the "
           "amplifier's gain-bandwidth product.",
    summary="A voltage amplifier of DC gain A0 and one pole f_A with R_F (and C_F) from its output to its inverting input, the summing "
            "node, where the photodiode's current and every capacitance (C_T = C_PD + C_in) meet. The closed loop is a second-order "
            "low-pass whose R_T, f0 and Q follow from the circuit; from the response and C_T, the circuit follows in closed form. An "
            "output buffer's pole after the loop band-limits the whole.",
    schematic=draw_shunt_feedback,
    small_signal="The amplifier as a voltage-controlled source -A(s) v_x, A(s) = A0 / (1 + s / w_A), of no output resistance and no "
                 "input current; the summing node x loaded by C_T to ground and Y_F = 1 / R_F + s C_F to the output. With the "
                 "photocurrent drawn from x, Z_T = A / (Y_F + s C_T + A Y_F). Noise: R_F's 4 k T / R_F across it, the amplifier's "
                 "input current noise at x, its input voltage noise e_n in series with its input, an output-stage noise e_o at its "
                 "output.",
    system_parameters=(
        Quantity("R_T", r"R_T", "ohm", "the DC transimpedance"),
        Quantity("f0", r"f_0", "Hz", "the loop's natural frequency"),
        Quantity("Q", r"Q", "", "the loop's quality factor"),
        Quantity("BW", r"BW", "Hz", "the -3 dB bandwidth (the loop's alone, or the whole with the buffer's pole)"),
        Quantity("M_pk", r"M_{pk}", "V/V", "the loop's peaking, its largest |Z_T| over R_T"),
        Quantity("C_T", r"C_T", "F", "the loading: every capacitance at the summing node, C_PD + C_in"),
        Quantity("C_PD", r"C_{PD}", "F", "the photodiode's part of C_T"),
        Quantity("f_b", r"f_b", "Hz", "the output buffer's pole"),
        Quantity("GBP", r"GBP", "Hz", "the largest gain-bandwidth product the amplifier's technology gives"),
    ),
    circuit_parameters=(
        Quantity("R_F", r"R_F", "ohm", "the feedback resistor"),
        Quantity("A0", r"A_0", "V/V", "the amplifier's DC gain"),
        Quantity("f_A", r"f_A", "Hz", "the amplifier's pole"),
        Quantity("C_F", r"C_F", "F", "the feedback capacitor across R_F"),
        Quantity("C_in", r"C_{in}", "F", "the amplifier's input capacitance with its pad and layout"),
        Quantity("e_n", r"e_n", "V/sqrt(Hz)", "the amplifier's input voltage noise, white (not drawn)"),
        Quantity("i_n", r"i_n", "A/sqrt(Hz)", "the amplifier's input current noise, white (not drawn)"),
        Quantity("I_G", r"I_G", "A", "a gate or bias current at the input, its shot noise 2 q I_G (not drawn)"),
        Quantity("e_o", r"e_o", "V/sqrt(Hz)", "an output-stage voltage noise inside the loop (not drawn)"),
        Quantity("g_m_in", r"g_{m,in}", "S", "the amplifier's input device's transconductance, its e_n (not drawn)"),
        Quantity("G_b", r"G_b", "V/V", "the output buffer's gain"),
    ),
    derived=(
        Quantity("u_q", r"u", "", "1 - 1 / (2 Q^2), the shape term of a second-order low-pass's -3 dB point"),
        Quantity("y_b", r"y_b", "", "(BW / f0)^2 of the loop under a buffer's pole"),
        Quantity("B_q", r"B", "", "R_T w0 C_T + 1 / Q, the sum of the design quadratic's roots"),
        Quantity("x_r", r"x", "", "w0 R_F (C_T + C_F), the design quadratic's larger root"),
        Quantity("x_s", r"x_s", "", "the design quadratic's smaller root, 1 / x: a second circuit where it exceeds G"),
        Quantity("G_c", r"G", "", "R_T w0 (C_T + C_F)"),
        Quantity("GBW", r"A_0 f_A", "Hz", "the gain-bandwidth product the response needs"),
        Quantity("Z_T", r"Z_T(s)", "ohm", "the loop's transimpedance"),
        Quantity("Z_whole", r"Z_{T,b}(s)", "ohm", "the whole TIA's transimpedance, the loop's and the buffer's"),
        Quantity("Z_in", r"Z_{in}(s)", "ohm", "the pin's input impedance, what a source or a package section ends in"),
        Quantity("R_in", r"R_{in}", "ohm", "the pin's input resistance at DC"),
        Quantity("S_RF", r"S_{R_F}", "A^2/Hz", "R_F's noise, referred to the input"),
        Quantity("S_i", r"S_{i_n}", "A^2/Hz", "the input current noise and the gate current's shot noise"),
        Quantity("S_en", r"S_{e_n}", "A^2/Hz", "the input voltage noise, referred to the input"),
        Quantity("S_eo", r"S_{e_o}", "A^2/Hz", "the output stage's noise, referred to the input"),
    ),
    device_figures=(
        DeviceUse("gamma_n", "the amplifier's input device in saturation at its V*, white drain-current noise", "the input device"),
        DeviceUse("f_flicker", "the amplifier's input device's 1/f corner at its bias and size: e_n's corner", "the input device"),
    ),
    free_variables=(
        FreeChoice("C_F", "stated (0 by default) it fixes A0; a larger C_F needs more A0 f_A for the same response and lowers the "
                     "noise gain's slope"),
        FreeChoice("g_m_in", "sets e_n through 4 k T gamma_n / g_m: more g_m, less e_n, more C_in and power (the amplifier's own "
                     "topology's)"),
    ),
    relations=(
        Relation("shape_term", "system_to_circuit", "u_q", "1 - 1 / (2 * Q ** 2)", "the shape term of the -3 dB point",
                 "natural_frequency_for_bandwidth"),
        Relation("f0_from_bandwidth", "system_to_circuit", "f0", "BW / sqrt(u_q + sqrt(u_q ** 2 + 1))",
                 "the loop's natural frequency from its -3 dB bandwidth, with no buffer pole", "natural_frequency_for_bandwidth"),
        Relation("q_from_peaking", "system_to_circuit", "Q", "sqrt((M_pk ** 2 + M_pk * sqrt(M_pk ** 2 - 1)) / 2)",
                 "Q from the peaking (above 0 dB): the inverse of M = Q / sqrt(1 - 1 / (4 Q^2))", "q_for_peaking"),
        Relation("loop_under_buffer", "system_to_circuit", "y_b",
                 "(2 - 1 / Q ** 2 + sqrt((2 - 1 / Q ** 2) ** 2 + 4 * (2 / (1 + (BW / f_b) ** 2) - 1))) / 2",
                 "the loop's (BW / f0)^2 so the loop times the buffer's pole is -3 dB at BW: ((1 - y)^2 + y / Q^2)(1 + (BW / f_b)^2) = 2", "loop_under_pole",
                 "Q given (the loop's own); with the whole's peaking given the class solves Q by bisection."),
        Relation("f0_under_buffer", "system_to_circuit", "f0", "BW / sqrt(y_b)", "the loop's natural frequency under the buffer's pole", "loop_under_pole"),
        Relation("quadratic_sum", "system_to_circuit", "B_q", "2 * pi * f0 * R_T * C_T + 1 / Q",
                 "the design quadratic x^2 - B x + 1 = 0 in x = w0 R_F (C_T + C_F), whatever C_F is", "ShuntFeedbackTia.from_response"),
        Relation("quadratic_root", "system_to_circuit", "x_r", "(B_q + sqrt(B_q ** 2 - 4)) / 2",
                 "its larger root, the one the closed form and the class take",
                 "ShuntFeedbackTia.from_response",
                 "The roots' product is 1. Either root in the three relations that follow gives a circuit of the same R_T, f0 and Q "
                 "where it exceeds G: the larger root the larger R_F, the smaller A0 and the faster core (finding 1)."),
        Relation("quadratic_root_smaller", "system_to_circuit", "x_s", "(B_q - sqrt(B_q ** 2 - 4)) / 2",
                 "its smaller root, 1 / x: with it in place of x the same three relations give the second circuit", "",
                 "A circuit where x_s > G, which with C_F = 0 is R_T w0 C_T < min(Q, 1 / Q): a low-gain loop. Where R_T w0 C_T is "
                 "well above 1 (10 to 60 in the tests' designs) x_s lies below G and its A0 is negative. A co-design solver may "
                 "take either root and keep the quieter."),
        Relation("loop_gain_term", "system_to_circuit", "G_c", "2 * pi * f0 * R_T * (C_T + C_F)", "R_T w0 (C_T + C_F)", "ShuntFeedbackTia.from_response"),
        Relation("a0_from_response", "system_to_circuit", "A0", "x_r / (x_r - G_c) - 1", "the amplifier's gain, C_F stated", "ShuntFeedbackTia.from_response"),
        Relation("r_f_from_response", "system_to_circuit", "R_F", "x_r / (2 * pi * f0 * (C_T + C_F))", "the feedback resistor", "ShuntFeedbackTia.from_response"),
        Relation("f_a_from_response", "system_to_circuit", "f_A", "x_r * (x_r - G_c) / (2 * pi * R_F * (C_T + C_F))",
                 "the amplifier's pole", "ShuntFeedbackTia.from_response"),
        Relation("input_capacitance_share", "loading", "C_in", "C_T - C_PD", "the amplifier's part of the summing node", "ShuntFeedbackTia.from_response"),
        Relation("gain_bandwidth", "system_to_circuit", "GBW", "2 * pi * R_T * (C_T + C_F) * f0 ** 2",
                 "the gain-bandwidth A0 f_A the response needs: the transimpedance limit read the other way", "ShuntFeedbackTia.gain_bandwidth_hz"),
        Relation("transimpedance", "circuit_to_system", "Z_T",
                 "A0 / ((1 + s / (2 * pi * f_A)) * (1 / R_F + s * C_F + s * C_T) + A0 * (1 / R_F + s * C_F))",
                 "the loop's transimpedance",
                 "ShuntFeedbackTia.z_t"),
        Relation("whole_transimpedance", "circuit_to_system", "Z_whole", "G_b * Z_T / (1 + s / (2 * pi * f_b))",
                 "the loop followed by the output buffer's gain and pole",
                 "OutputBuffer.response"),
        Relation("dc_transimpedance", "circuit_to_system", "R_T", "R_F * A0 / (A0 + 1)", "its DC value", "ShuntFeedbackTia.dc_transimpedance_ohm"),
        Relation("natural_frequency", "circuit_to_system", "f0", "sqrt((A0 + 1) * 2 * pi * f_A / (R_F * (C_T + C_F))) / (2 * pi)",
                 "its natural frequency", "ShuntFeedbackTia.natural_frequency_hz"),
        Relation("quality_factor", "circuit_to_system", "Q",
                 "sqrt((A0 + 1) * 2 * pi * f_A * R_F * (C_T + C_F)) / (1 + 2 * pi * f_A * R_F * (C_T + (A0 + 1) * C_F))",
                 "its Q", "ShuntFeedbackTia.q"),
        Relation("bandwidth", "circuit_to_system", "BW", "f0 * sqrt(u_q + sqrt(u_q ** 2 + 1))", "the loop's -3 dB bandwidth", "ShuntFeedbackTia.bandwidth_hz"),
        Relation("peaking", "circuit_to_system", "M_pk", "Q / sqrt(1 - 1 / (4 * Q ** 2))", "its peaking, for Q above 1 / sqrt(2)", "ShuntFeedbackTia.peaking_db"),
        Relation("input_impedance", "loading", "Z_in",
                 "1 / (s * C_in + (1 / R_F + s * C_F) * (1 + A0 / (1 + s / (2 * pi * f_A))))",
                 "what the pin presents to the photodiode or a package section (C_PD is the source's)", "ShuntFeedbackTia.input_impedance"),
        Relation("input_resistance", "loading", "R_in", "R_F / (A0 + 1)", "its value at DC", "ShuntFeedbackTia.input_resistance_ohm"),
        Relation("noise_feedback_resistor", "noise", "S_RF", "4 * k_B * T / R_F", "R_F's thermal noise, flat at the input",
                 "linkelf.core.noise.devices.tia_input_density"),
        Relation("noise_input_current", "noise", "S_i", "i_n ** 2 + 2 * q_e * I_G", "the input current noise, flat at the input",
                 "linkelf.core.noise.devices.tia_input_density"),
        Relation("noise_input_voltage", "noise", "S_en", "e_n ** 2 * (1 + f_flicker / f) * abs(" + _Y + ") ** 2",
                 "e_n through the noise gain: it rises as f^2 above 1 / (2 pi R_F (C_T + C_F))",
                 "linkelf.core.noise.devices.tia_input_density"),
        Relation("noise_output_stage", "noise", "S_eo",
                 "e_o ** 2 * abs(" + _Y + ") ** 2 * abs(1 + s / (2 * pi * f_A)) ** 2 / A0 ** 2",
                 "e_o, divided by the amplifier's gain",
                 "linkelf.core.noise.devices.tia_input_density"),
        Relation("e_n_from_g_m", "noise", "e_n", "sqrt(4 * k_B * T * gamma_n / g_m_in)",
                 "the amplifier's e_n from its input device: the channel noise 4 k T gamma_n g_m over g_m^2", "linkelf.core.noise.devices.channel_noise_v_per_rthz",
                 "One input device; a differential input doubles it, a second stage adds its own over the first's gain."),
    ),
    limits=(
        Limit("no_real_root", "B_q < 2", "R_T w0 C_T + 1 / Q below 2: the summing node's own pole lies too far above f0 for the Q", "ShuntFeedbackTia.from_response"),
        Limit("feedback_capacitor_too_large", "x_r <= G_c", "the stated C_F alone holds Q below the response's", "ShuntFeedbackTia.from_response"),
        Limit("past_the_transimpedance_limit", "2 * pi * R_T * (C_T + C_F) * f0 ** 2 > GBP",
              "the response needs more gain-bandwidth than the technology's GBP: R_T above GBP / (2 pi (C_T + C_F) f0^2)", "ShuntFeedbackTia.from_response"),
        Limit("buffer_pole_at_the_bandwidth", "f_b <= BW", "a buffer pole at or below the bandwidth takes the response to -3 dB alone", "loop_under_pole"),
    ),
    approximations=(
        "The amplifier has one pole, no output resistance and no input current but its noise; a second pole inside the loop is not "
        "modelled.",
        "The summing node holds every capacitance: the photodiode at the pin with nothing between (a package between them is the pin "
        "form, Z_in with the section's own transfer).",
        "Its power is the amplifier's own topology's (an inverter or a multi-stage amplifier); this entry has no supply.",
    ),
    findings=(
        "The design quadratic's two roots, x and 1 / x, are each a circuit where they exceed G = R_T w0 (C_T + C_F), with the same "
        "R_T, f0, Q and A0 f_A (checked on the nodal solve). The larger root has the larger R_F, the smaller A0 and the faster "
        "core: at Q 0.6 and R_T w0 C_T 0.4, R_F 51.5 ohm, A0 0.45 and f_A 17.9 GHz (the input node's pole 15.5 GHz) against the "
        "smaller root's 30.8 ohm, 1.07 and 7.5 GHz (25.9 GHz), the core's pole then below the input node's. Input-referred, by "
        "source, the smaller root has 1.67 times the R_F noise and 2.7 to 1.8 times the e_n noise (integrated to 0.25 to 1.5 f0), "
        "the same i_n noise, and less of the output stage's e_o: 0.54, 0.65 and 0.91 times to 0.25, 0.5 and 1 f0, 1.03 times to "
        "1.5 f0. Which is quieter depends on which source dominates. The closed form and the class take the larger root; a "
        "co-design solver may take either and keep the quieter.",
        "C_in and e_n are independent inputs of the class; through the amplifier's input device they are tied (C_in near g_m / "
        "omega_T, e_n^2 = 4 k T gamma_n / g_m), so they trade: the device-level amplifier.",
    ),
    references=(_PALERMO_TIA, _RAMUS, _SACKINGER),
)

def draw_multi_stage(sd):
    """The multi-stage TIA: the pin's fixed capacitance and the core's C_gs at the summing node, the core (an inverter of g_m) with
    R_F and its own C_gd as C_F across it, then N gain stages of gain A_s and pole f_p, the last into C_out."""
    d = _draw.drawing(sd)
    e = sd.elements
    amp = d.add(e.Opamp(leads=True).anchor("in1").at((5.4, 0.0)))
    x = (3.4, 0.0)
    _draw.wire(sd, d, amp.in1, x)
    _draw.dot(sd, d, x)
    _draw.wire(sd, d, amp.in2, (amp.in2[0] - 0.4, amp.in2[1]), (amp.in2[0] - 0.4, amp.in2[1] - 0.6))
    _draw.ground(sd, d, (amp.in2[0] - 0.4, amp.in2[1] - 0.6))
    _draw.text(sd, d, (amp.center[0] + 0.15, amp.center[1] - 1.5), "$g_m$")
    _draw.wire(sd, d, x, (0.0, 0.0))
    _draw.port(sd, d, (0.0, 0.0), "$i_{in}$", loc="left")
    for xc, label in ((1.7, "$C_{fix}$"), (3.4, "$C_{gs}$")):
        _draw.dot(sd, d, (xc, 0.0))
        _draw.two(sd, d, "Capacitor", (xc, 0.0), (xc, -2.0), label, loc="bottom")
        _draw.ground(sd, d, (xc, -2.0))
    out = amp.out
    _draw.wire(sd, d, x, (3.4, 1.8))
    _draw.two(sd, d, "Resistor", (3.4, 1.8), (out[0] + 0.5, 1.8), "$R_F$")
    _draw.wire(sd, d, (3.4, 1.8), (3.4, 3.2))
    _draw.two(sd, d, "Capacitor", (3.4, 3.2), (out[0] + 0.5, 3.2), "$C_F$")
    _draw.wire(sd, d, (out[0] + 0.5, 3.2), (out[0] + 0.5, out[1]))
    _draw.wire(sd, d, out, (out[0] + 0.5, out[1]))
    _draw.dot(sd, d, (out[0] + 0.5, out[1]))
    _draw.wire(sd, d, (out[0] + 0.5, out[1]), (out[0] + 1.2, out[1]))
    _draw.box(sd, d, (out[0] + 1.2, out[1] - 0.7), (out[0] + 4.2, out[1] + 0.7), "$N \\times A_s, f_p$")
    end = (out[0] + 5.2, out[1])
    _draw.wire(sd, d, (out[0] + 4.2, out[1]), end)
    _draw.dot(sd, d, end)
    _draw.two(sd, d, "Capacitor", end, (end[0], end[1] - 2.0), "$C_{out}$", loc="bottom")
    _draw.ground(sd, d, (end[0], end[1] - 2.0))
    _draw.port(sd, d, end, "$v_{out}$", loc="right")
    return d


_PATEL = Reference("D. Patel, A. Sharif-Bakhtiar and T. Chan Carusone, a 112 Gb/s 4-PAM linear TIA with co-packaged photodiodes, "
                   "IEEE Journal of Solid-State Circuits 58(3), 771-784, 2023, doi 10.1109/JSSC.2022.3218558", "the inverter TIA: a "
                   "self-biased inverter in the shunt-feedback loop, then inverter gain stages", "patel2023_jssc_tia")
_UCB = Reference("Equalization circuits' compact models built from the last stage backwards, UC Berkeley technical report "
                 "UCB/EECS-2016-178", "chapter 4, Eqs. 4.2 to 4.8: a stage's g_m from its gain-bandwidth, its capacitances and its "
                 "noise from the device's f_T, C_dd / C_gg and gamma", "ucb_eecs_2016_178")

#: the circuit model library's entry ``tia.multi_stage``; its page: :doc:`/circuits/tia.multi_stage`
MULTI_STAGE = CircuitEntry(
    key="tia.multi_stage",
    name="Multi-stage TIA over its die",
    family="tia",
    status="built",
    implementation=MultiStageTia,
    summary="A shunt-feedback loop around a self-biased inverter core, then N gain stages, every device sized from the die's figures "
            "(its f_T, its capacitance ratios, its noise coefficient and its intrinsic gain). The TIA's input capacitance sets the "
            "core's gate and so its g_m and its noise; the stages share the gain after the loop, each sized from the last back on "
            "the input of the one after it. The loop's R_F, A0 and f_A follow by a fit on the exact network before the pin (the "
            "shunt-feedback entry's closed form where the source is a capacitance).",
    schematic=draw_multi_stage,
    small_signal="The core an inverter of transconductance g_m = omega_T C_gg, its gate's C_gs at the pin beside the fixed C_fix, its "
                 "C_gd across R_F as the loop's C_F (no Miller multiplication at the pin: the loop holds the core's output), its load "
                 "the first stage's input, the wiring and R_F's parasitic. Each stage a voltage gain A_s with one pole f_p into its "
                 "load C_L: g_m from its gain-bandwidth by Eq. 4.4, its input C_gs + (1 + A_s) C_gd (Miller), its load resistor "
                 "setting A_s below A_v0. Noise: the core's channel noise over the TIA's whole input with the excess X of published TIAs, each "
                 "stage's channel and load noise, input-referred at its own input.",
    system_parameters=(
        Quantity("R_T", r"R_T", "ohm", "the whole DC transimpedance, the loop's and the stages'"),
        Quantity("BW", r"BW", "Hz", "the -3 dB bandwidth"),
        Quantity("Q", r"Q", "", "the loop's quality factor"),
        Quantity("C_tia", r"C_{TIA}", "F", "the TIA's whole input capacitance: its fixed part and its core's gate (a free variable)"),
        Quantity("C_fix", r"C_{fix}", "F", "the input capacitance the core's size does not move: its pad and input wiring"),
        Quantity("X", r"X", "", "the core's channel noise over the die's ideal: published TIAs' excess, one stated factor"),
        Quantity("N", r"N", "", "the number of gain stages"),
        Quantity("A_post", r"A_{post}", "V/V", "the stages' whole gain (a free variable)"),
        Quantity("r_p", r"r_p", "", "each stage's pole over the bandwidth"),
        Quantity("C_out", r"C_{out}", "F", "what the last stage drives"),
        Quantity("C_w", r"C_w", "F", "each internal node's wiring"),
        Quantity("C_rf", r"C_{RF}", "F", "R_F's parasitic at the core's output"),
        Quantity("V_st", r"V^*", "V", "the devices' bias, g_m / I by its usual share: the design's choice, not the table's"),
        Quantity("V_DD", r"V_{DD}", "V", "the die's chosen supply: the design's, checked against the table's class"),
    ),
    circuit_parameters=(
        Quantity("C_gg", r"C_{gg}", "F", "the core's gate capacitance, C_gs and C_gd (not drawn)"),
        Quantity("g_m", r"g_m", "S", "the core's transconductance"),
        Quantity("C_F", r"C_F", "F", "the core's C_gd, across R_F"),
        Quantity("C_gs", r"C_{gs}", "F", "the core's gate-source capacitance, at the pin"),
        Quantity("R_F", r"R_F", "ohm", "the loop's feedback resistor: by a fit on the exact network before the pin, not in closed form here"),
        Quantity("C_first", r"C_{first}", "F", "the first stage's input, or C_out with no stages: the core's load (not drawn)"),
        Quantity("A_s", r"A_s", "V/V", "each stage's gain"),
        Quantity("f_p", r"f_p", "Hz", "each stage's pole"),
        Quantity("C_next", r"C_{next}", "F", "what a stage drives beside the wiring: the next stage's input, the last's C_out (not drawn)"),
        Quantity("C_L", r"C_L", "F", "a stage's load (inside the stages' box, not drawn)"),
        Quantity("g_ms", r"g_{m,s}", "S", "a stage's transconductance (inside the stages' box, not drawn)"),
        Quantity("R_L", r"R_L", "ohm", "a stage's load resistor (inside the stages' box, not drawn)"),
    ),
    derived=(
        Quantity("R_T1", r"R_{T,1}", "ohm", "the loop's DC transimpedance, the whole's over the stages' gain"),
        Quantity("C_in", r"C_{in}", "F", "the pin's capacitance as the loop sees it: C_fix and the core's C_gs"),
        Quantity("C_ins", r"C_{in,s}", "F", "a stage's input capacitance"),
        Quantity("C_cl", r"C_{cl}", "F", "the core's load other than its own drain"),
        Quantity("GBW_c", r"GBW_c", "Hz", "the gain-bandwidth the core's g_m gives into its load: A0 f_A's bound"),
        Quantity("GBW_s", r"GBW_s", "Hz", "the gain-bandwidth a stage's g_m gives into its load"),
        Quantity("A_tot", r"A_{tot}", "V/V", "the stages' gain, their product"),
        Quantity("f_Teff", r"f_{T,eff}", "Hz", "f_T over gamma_n X: where the core's noise over its whole input is the die's with X"),
        Quantity("e_nc", r"e_{n,c}", "V/sqrt(Hz)", "the core's channel noise at its input"),
        Quantity("e_ns", r"e_{n,s}", "V/sqrt(Hz)", "a stage's noise at its input"),
        Quantity("P_c", r"P_c", "W", "the core's supply power"),
        Quantity("P_s", r"P_s", "W", "a stage's supply power"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the devices' V* and channel length: g_m / C_gg", "every device"),
        DeviceUse("rho_dd", "C_dd / C_gg at V*: a stage's own output capacitance in its pole (Eq. 4.3)", "every device"),
        DeviceUse("rho_gd", "C_gd / C_gg at V*: the core's C_F and a stage's Miller input", "every device"),
        DeviceUse("gamma_n", "white drain-current noise in saturation at V*", "every device"),
        DeviceUse("a_v0", "g_m r_o at V*: the ceiling on a stage's gain, its load resistor's share", "the stages"),
    ),
    free_variables=(
        FreeChoice("C_tia", "a larger core gate lowers the core's noise over the pin's whole capacitance (capacitive matching, the "
                            "optimum near C_tia at the source's capacitance at a fixed f_T) and adds to the pin's pole and the power"),
        FreeChoice("A_post", "more gain after the loop lowers the loop's R_T and its R_F noise referred to the input, and adds the "
                             "stages' noise, power and Miller loading"),
        FreeChoice("N", "more stages lower each stage's gain and its Miller load on the one before, and add their power"),
    ),
    relations=(
        Relation("core_gate", "system_to_circuit", "C_gg", "C_tia - C_fix", "the core's gate: the TIA's input beside its fixed part", "MultiStageTia.realize_roots"),
        Relation("core_g_m", "system_to_circuit", "g_m", "omega_T * C_gg", "the core's transconductance from its gate", "linkelf.core.signal.analog.gain_stage.DeviceFigures.c_gg_f"),
        Relation("core_c_f", "system_to_circuit", "C_F", "rho_gd * C_gg", "the core's C_gd, the loop's C_F", "linkelf.core.signal.analog.gain_stage.DeviceFigures.c_gd_f"),
        Relation("front_end_r_t", "system_to_circuit", "R_T1", "R_T / A_post", "the loop's share of the transimpedance", "MultiStageTia.realize_roots"),
        Relation("stage_gain", "system_to_circuit", "A_s", "A_post ** (1 / N)", "each stage's gain, the stages' N-th root", "MultiStageTia.chain"),
        Relation("stage_pole", "system_to_circuit", "f_p", "r_p * BW", "each stage's pole", "MultiStageTia.chain"),
        Relation("stage_load", "loading", "C_L", "C_next + C_w", "a stage's load: what it drives and its node's wiring", "MultiStageTia.chain"),
        Relation("stage_g_m", "system_to_circuit", "g_ms", "2 * pi * A_s * f_p * C_L / (1 - rho_dd * A_s * f_p * 2 * pi / omega_T)",
                 "a stage's g_m from its gain-bandwidth into its load, its own C_dd counted (UCB/EECS-2016-178, Eq. 4.4)", "linkelf.core.signal.analog.gain_stage.DeviceFigures.g_m_for_gbw"),
        Relation("stage_load_resistor", "system_to_circuit", "R_L", "A_s / g_ms / (1 - A_s / a_v0)",
                 "the load resistor that sets the gain below A_v0: A_s = g_m (r_o || R_L)", "linkelf.core.signal.analog.gain_stage.LoadedInverterStage.r_load_ohm"),
        Relation("stage_input", "loading", "C_ins", "g_ms / omega_T * (1 + A_s * rho_gd)",
                 "a stage's input: C_gs + (1 + A_s) C_gd, what the stage before it drives", "linkelf.core.signal.analog.gain_stage.GainStage.c_in_f"),
        Relation("stage_gbw", "circuit_to_system", "GBW_s", "g_ms / (2 * pi * (C_L + rho_dd * g_ms / omega_T))",
                 "the gain-bandwidth a stage's g_m gives into its load (Eq. 4.2): A_s f_p back", "linkelf.core.signal.analog.gain_stage.DeviceFigures.gbw_hz"),
        Relation("stage_noise", "noise", "e_ns", "sqrt(4 * k_B * T / g_ms * (gamma_n + 1 / A_s - 1 / a_v0))",
                 "a stage's noise at its input, its channel and its load resistor (Eq. 4.8 single-ended)", "linkelf.core.signal.analog.gain_stage.GainStage.e_n_v_per_rthz"),
        Relation("stage_power", "power", "P_s", "g_ms * V_st / 4 * V_DD", "a stage's supply power: a quarter of g_m V* at V_DD", "linkelf.core.signal.analog.gain_stage.GainStage.power_w"),
        Relation("stages_gain", "circuit_to_system", "A_tot", "A_s ** N", "the stages' gain back", "GainStages.gain"),
        Relation("core_c_gs", "loading", "C_gs", "(1 - rho_gd) * C_gg", "the core's gate less its C_gd: what the pin sees of it", "MultiStageTia.realize_roots"),
        Relation("pin_capacitance", "loading", "C_in", "C_fix + C_gs",
                 "the pin's capacitance as the loop sees it: C_gd is the loop's C_F, not the pin's", "MultiStageTia.realize_roots"),
        Relation("core_load", "loading", "C_cl", "C_first + C_w + C_rf", "the core's load beside its own drain", "MultiStageTia.core_load_f"),
        Relation("core_gbw", "circuit_to_system", "GBW_c", "g_m / (2 * pi * (C_cl + rho_dd * g_m / omega_T))",
                 "the gain-bandwidth the core gives into its load: the loop's A0 f_A is held within it (Eq. 4.2)", "linkelf.core.signal.analog.gain_stage.DeviceFigures.gbw_hz"),
        Relation("f_t_eff", "noise", "f_Teff", "omega_T / (2 * pi * gamma_n * X)", "f_T over gamma_n X", "MultiStageTia.f_t_eff_hz"),
        Relation("core_noise", "noise", "e_nc", "sqrt(4 * k_B * T / (2 * pi * f_Teff * C_tia))",
                 "the core's channel noise over the TIA's whole input: e_n^2 C_TIA = X 4 k T gamma_n / omega_T", "MultiStageTia.realize_roots"),
        Relation("core_power", "power", "P_c", "g_m * V_st / 4 * V_DD", "the core's supply power", "MultiStageTia.realize_roots"),
    ),
    limits=(
        Limit("no_core_gate", "C_tia <= C_fix", "the TIA's input leaves the core no gate beside its fixed part", "MultiStageTia.realize_roots"),
        Limit("stage_past_f_t", "rho_dd * A_s * f_p * 2 * pi / omega_T >= 1",
              "a stage's gain-bandwidth at or past f_T / rho_dd: its own drain alone holds its pole below f_p (Eq. 4.4)", "linkelf.core.signal.analog.gain_stage.DeviceFigures.g_m_for_gbw"),
        Limit("stage_gain_past_a_v0", "A_s >= a_v0", "a stage's gain at or past the devices' intrinsic gain: no load resistor gives it", "linkelf.core.signal.analog.gain_stage.GainStage.from_response"),
    ),
    approximations=(
        "The loop's R_F, A0 and f_A are not in closed form here: they follow by a fit on the exact network before the pin (the "
        "shunt-feedback entry's relations where the source is a capacitance alone), and the core's load resistor from the A0 found.",
        "Each stage one pole; the stages loaded by the next one's input and the wiring, their output resistance not loading the next.",
        "A device's capacitances in proportion to its g_m at the die's V* (C_gg = g_m / omega_T); its current a quarter of g_m V*.",
    ),
    findings=(
        "The pin sees C_fix and the core's C_gs; the core's C_gd sits across R_F as the loop's C_F, not Miller-multiplied at the pin "
        "(a nodal solve of the device-level core confirms it, the class's notes).",
    ),
    references=(_PATEL, _UCB),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (SHUNT_FEEDBACK, MULTI_STAGE)
