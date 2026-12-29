"""The circuit model library's phase interpolator entries: the current-summing quadrature interpolator and the CMOS
inverter interpolator, built as :class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator` and
:class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.interpolator_circuit import CmosInterpolator, CurrentSummingInterpolator

__all__ = ["ENTRIES", "CURRENT_SUMMING", "CMOS_INVERTERS", "draw_current_summing", "draw_cmos_inverters"]

_KREIENKAMP = Reference("R. Kreienkamp, U. Langmann, C. Zimmermann, T. Aoyama and H. Siedhoff, \"A 10-Gb/s CMOS Clock and Data Recovery Circuit With "
                        "an Analog Phase Interpolator\", IEEE Journal of Solid-State Circuits, vol. 40, no. 3, pp. 736-743, 2005",
                        "section III, Eqs. 1 to 3, Figs. 3 and 4: four pairs on one load, the circular and the triangular weights",
                        "kreienkamp2005_jssc")
_WEINLADER = Reference("D. K. Weinlader, \"Precision CMOS Receivers for VLSI Testing Applications\", PhD dissertation, Stanford University, 2001",
                       "section 3.1 and appendix A, Eq. 3.1, Figs. A.2 to A.6: two buffers on one node, their crossing and its linearity against "
                       "the spacing over the time constant", "weinlader_thesis")
_PALERMO = Reference("S. Palermo, \"CDRs\", lecture 18 of ECEN 689, High-Speed Links Circuits and Systems, Texas A&M University, 2011",
                     "slides 30 to 36: sinusoidal and linear weights, tail-current and voltage-mode summation", "")
_ARENAS = Reference("E. J. Arenas et al., \"A 128 Steps Phase Interpolator Implementation using Coarse and Fine Control Technique\", Research "
                    "Square preprint rs-4871170, 2024", "Eqs. 1 to 6, Table 1, Fig. 5: the linear code's nonlinearity at 128 codes and a "
                    "corrected code's", "arenas2024_rs")


# ------------------------------------------------------------------ schematics

def draw_current_summing(sd):
    """Two of the four pairs, on the clocks at 0 and 90 degrees, their tails the weights, on one R_D and C_L a side; the other two pairs
    take the same clocks reversed."""
    d = _draw.drawing(sd)
    rails = (1.0, 1.7)
    for x0, left, right, tail in ((0.0, "$v_{0}$", "$v_{180}$", r"$|a_I| \times I_T$"), (8.4, "$v_{90}$", "$v_{270}$", r"$|a_Q| \times I_T$")):
        x1 = x0 + 3.0
        m1 = _draw.nmos(sd, d, drain=(x0, 0), gate_side="left", label="$g_m$")
        m2 = _draw.nmos(sd, d, drain=(x1, 0), gate_side="right", label="$g_m$")
        for x, y in ((x0, rails[0]), (x1, rails[1])):
            _draw.wire(sd, d, (x, 0), (x, y))
            _draw.dot(sd, d, (x, y))
        for m, name, out in ((m1, left, -0.4), (m2, right, 0.4)):
            _draw.wire(sd, d, m.gate, (m.gate[0] + out, m.gate[1]))
            _draw.port(sd, d, (m.gate[0] + out, m.gate[1]), name, loc="bottom")
        mid = 0.5 * (x0 + x1)
        _draw.wire(sd, d, m1.source, (x0, -2.0), (x1, -2.0), m2.source)
        _draw.dot(sd, d, (mid, -2.0))
        _draw.two(sd, d, "SourceI", (mid, -2.0), (mid, -3.6), tail, loc="bottom")
        _draw.ground(sd, d, (mid, -3.6))
    for y, x, x_end, name in ((rails[0], -3.4, 8.4, "$v_{o-}$"), (rails[1], 14.8, 3.0, "$v_{o+}$")):
        left = x < 0
        _draw.wire(sd, d, (x, y), (x_end, y))
        _draw.port(sd, d, (x, y), name, loc="left" if left else "right")
        xl, xc = (x + 1.8, x + 0.7) if left else (x - 1.8, x - 0.7)
        _draw.dot(sd, d, (xl, y))
        _draw.wire(sd, d, (xl, y), (xl, 2.4))
        _draw.two(sd, d, "Resistor", (xl, 2.4), (xl, 4.4), "$R_D$", loc="bottom" if left else "top")
        _draw.supply(sd, d, (xl, 4.4), "$V_{DD}$")
        _draw.dot(sd, d, (xc, y))
        _draw.two(sd, d, "Capacitor", (xc, y), (xc, y - 1.6), "$C_L$", loc="bottom" if left else "top")
        _draw.ground(sd, d, (xc, y - 1.6))
    return d


def draw_cmos_inverters(sd):
    """The two groups of inverter segments, a share 1 - alpha on the earlier clock and alpha on the later, on one node and C_L."""
    d = _draw.drawing(sd)
    for y, vin, share in ((0.0, "$v_{A}$", ""), (-6.0, "$v_{B}$", r"$\alpha$")):
        p = _draw.pmos(sd, d, drain=(1.4, y + 0.4), gate_side="left", label="$W$")
        n = _draw.nmos(sd, d, drain=(1.4, y - 0.4), gate_side="left", label="$W$")
        _draw.wire(sd, d, p.drain, n.drain)
        _draw.supply(sd, d, p.source, "$V_{DD}$")
        _draw.ground(sd, d, n.source)
        gx = p.gate[0]
        _draw.wire(sd, d, p.gate, n.gate)
        _draw.dot(sd, d, (gx, y))
        _draw.wire(sd, d, (gx, y), (gx - 0.6, y))
        _draw.port(sd, d, (gx - 0.6, y), vin)
        if share:                                                        # the other side takes the rest, 1 - alpha
            _draw.text(sd, d, (2.6, y + 0.5), share)
        _draw.wire(sd, d, (1.4, y), (4.0, y))
    _draw.wire(sd, d, (4.0, 0.0), (4.0, -6.0))
    _draw.dot(sd, d, (4.0, -3.0))
    _draw.wire(sd, d, (4.0, -3.0), (6.6, -3.0))
    _draw.dot(sd, d, (5.8, -3.0))
    _draw.two(sd, d, "Capacitor", (5.8, -3.0), (5.8, -4.6), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (5.8, -4.6))
    _draw.port(sd, d, (6.6, -3.0), "$v_{out}$", loc="right")
    return d


# ------------------------------------------------------------------ the current-summing interpolator

#: the circuit model library's entry ``interpolator.current_summing``; its page: :doc:`/circuits/interpolator.current_summing`
CURRENT_SUMMING = CircuitEntry(
    key="interpolator.current_summing",
    name="Current-summing quadrature interpolator",
    family="interpolator",
    status="built",
    implementation=CurrentSummingInterpolator,
    choose="Clocks of a small swing and a static supply current; its linearity rests on the weights and on how hard the "
           "clocks drive the pairs, and it needs four quadrature phases and a buffer back to full swing.",
    summary="Four differential pairs on the clocks at 0, 90, 180 and 270 degrees share one load; their tails are the weights that set the output's "
            "phase. Linear weights are easy to make and miss the phase by up to 4.07 degrees of the clock; sinusoidal ones do not, and hold the "
            "amplitude.",
    schematic=draw_current_summing,
    small_signal="Pairs inside their linear range: each a transconductance in proportion to its tail, on the load R_D in parallel with C a side, C the "
                 "external load and one drain of every pair. The output is a_I times one clock and a_Q times the other, through one pole.",
    system_parameters=(
        Quantity("tau", r"\tau", "s", "the output's time constant"),
        Quantity("V_sw", r"V_{sw}", "V", "the output's differential amplitude with one clock at its full weight"),
        Quantity("f_clk", r"f_{clk}", "Hz", "the clocks' frequency"),
        Quantity("x_q", r"x", "", "the way through a quadrant, 0 to 1"),
        Quantity("C_L", r"C_L", "F", "the loading: each side's capacitance that is not the interpolator's own"),
    ),
    circuit_parameters=(
        Quantity("R_D", r"R_D", "ohm", "each side's load"),
        Quantity("I_T", r"I_T", "A", "a tail at its full weight, which sizes its pair"),
        Quantity("g_m", r"g_m", "S", "a pair's device's transconductance at its full tail"),
    ),
    derived=(
        Quantity("k_1", r"k_1", "", "the fundamental of a pair's current at its full tail over that tail"),
        Quantity("a_I", r"|a_I|", "", "the weight on the nearer clock"),
        Quantity("a_Q", r"|a_Q|", "", "the weight on the later clock"),
        Quantity("phi", r"\phi", "rad", "the output's phase past the nearer clock"),
        Quantity("A_o", r"A", "V", "the output's amplitude at the code"),
        Quantity("C", r"C", "F", "each side's whole capacitance"),
        Quantity("sigma_n", r"\sigma_n", "V", "the output's noise, differential rms, pairs inside their range"),
        Quantity("sigma_t", r"\sigma_t", "s", "the rms jitter that noise leaves at the crossing"),
        Quantity("P", r"P", "W", "the power with the two tails of the quadrant on"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the pairs' V* and channel length", "the pairs"),
        DeviceUse("rho_dd", "at the pairs' V*, the drain at the output's common mode", "the pairs"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "the pairs, the tails"),
        DeviceUse("v_star", "the pairs' bias at the full tail, I_T / g_m", "the pairs"),
        DeviceUse("v_dd", "the interpolator's supply", ""),
    ),
    free_variables=(FreeChoice("tau", "a slower output takes out more of the harmonics of pairs driven past V*, for more current at the same swing"),
                    FreeChoice("v_star", "a larger V* takes a larger clock before the pairs switch, smaller devices, and headroom")),
    relations=(
        Relation("linear_near", "circuit_to_system", "a_I", "1 - x_q", "linear weights: the nearer clock's (sinusoidal: cos(x pi / 2))",
                 "linkelf.core.signal.analog.interpolator_circuit.summing_weights"),
        Relation("linear_far", "circuit_to_system", "a_Q", "x_q", "linear weights: the later clock's (sinusoidal: sin(x pi / 2))",
                 "linkelf.core.signal.analog.interpolator_circuit.summing_weights"),
        Relation("phase", "circuit_to_system", "phi", "atan(a_Q / a_I)", "the angle of the two weights: x pi / 2 with sinusoidal ones; with linear ones off "
                 "by up to 4.07 degrees, at x = 0.24 and 0.76", "CurrentSummingInterpolator.phases_turn",
                 "Pairs inside their linear range. Driven past V* their currents carry harmonics and, by the square law, a weight that goes from "
                 "sqrt(I) to I with the drive: the class solves the waveform."),
        Relation("amplitude", "circuit_to_system", "A_o", "V_sw * sqrt(a_I ** 2 + a_Q ** 2)", "the amplitude: V_sw / sqrt(2) midway with linear weights",
                 "CurrentSummingInterpolator.amplitude_v"),
        Relation("tail", "system_to_circuit", "I_T", "V_sw * sqrt(1 + (2 * pi * f_clk * tau) ** 2) / (k_1 * R_D)",
                 "the tail whose fundamental gives the swing through the output's pole", "CurrentSummingInterpolator.from_response"),
        Relation("load", "system_to_circuit", "R_D",
                 "(tau - 4 * rho_dd / omega_T * V_sw * sqrt(1 + (2 * pi * f_clk * tau) ** 2) / (k_1 * v_star)) / C_L",
                 "what the time constant leaves after the four pairs' own drains, over the external load", "CurrentSummingInterpolator.from_response"),
        Relation("transconductance", "system_to_circuit", "g_m", "I_T / v_star", "each device at its full tail", "CurrentSummingInterpolator.node_c_f"),
        Relation("node_capacitance", "loading", "C", "C_L + 4 * rho_dd * g_m / omega_T", "the external load and one drain of each of the four pairs",
                 "CurrentSummingInterpolator.node_c_f"),
        Relation("settling", "circuit_to_system", "tau", "R_D * C", "the output's pole", "CurrentSummingInterpolator.tau_s"),
        Relation("noise", "noise", "sigma_n", "sqrt(2 * k_B * T / C * (1 + gamma_n * g_m * R_D * (a_I + a_Q)))",
                 "the loads and the two pairs at balance, through the pole", "CurrentSummingInterpolator.noise_rms_v",
                 "Pairs inside their range whose g_m goes as their tail. Steered, a pair's own noise falls and its tail's comes through: the class averages "
                 "both over the clock."),
        Relation("jitter", "noise", "sigma_t", "sigma_n / (2 * pi * f_clk * A_o)", "the noise over a sinusoid's slope at its crossing",
                 "CurrentSummingInterpolator.jitter_rms_s"),
        Relation("power", "power", "P", "v_dd * I_T * (a_I + a_Q)", "the two tails that are on; 2 I_T with all four always on",
                 "CurrentSummingInterpolator.power_w"),
    ),
    limits=(Limit("self_loading", "4 * rho_dd / omega_T * V_sw * sqrt(1 + (2 * pi * f_clk * tau) ** 2) / (k_1 * v_star) >= tau",
                  "the four pairs' own drains are slower than the time constant asked: more current brings larger pairs in proportion",
                  "CurrentSummingInterpolator.from_response"),),
    approximations=("The equations hold for pairs inside their linear range; the class solves any drive, period by period.",
                    "The class also refuses an output with no headroom: the most either side carries, read off the solved currents, against a tail's V* "
                    "and the pair's steered device over it.",
                    "The clocks are sinusoids a quarter period apart, with no error of their own.",
                    "The output's crossing alone is asked of the buffer after it, which limits the amplitude."),
    findings=("How hard the clocks drive the pairs matters as much as the weights. A pair of one width driven gently has a g_m that goes as the "
              "square root of its tail. With only the quadrant's two tails on, that bends the phase toward the quadrant's middle: sinusoidal weights "
              "then miss by up to 12.8 degrees, and near V*, on a node of 0.2 of a period, linear ones are the straighter (0.90 steps of 128 against "
              "1.84), their own error bending the other way. With all four pairs always on, a weight is a difference of two pairs, the bend is mostly "
              "gone and sinusoidal weights are the straighter (0.20 against 1.60), at twice the current. Well past V* the pairs switch and the clocks' "
              "harmonics bend either.",),
    references=(_KREIENKAMP, _PALERMO, _ARENAS),
)


# ------------------------------------------------------------------ the CMOS interpolator

#: the circuit model library's entry ``interpolator.cmos_inverter``; its page: :doc:`/circuits/interpolator.cmos_inverter`
CMOS_INVERTERS = CircuitEntry(
    key="interpolator.cmos_inverter",
    name="CMOS inverter interpolator",
    family="interpolator",
    status="built",
    implementation=CmosInterpolator,
    choose="Full-swing clocks in and out and no static bias, so its power goes with the rate; its linearity rests on closely spaced phases "
           "and slow edges, and its supply's noise reaches the phase (not modelled).",
    summary="Inverter segments of two neighbouring clock phases drive one node: the share on the later phase moves the crossing between them. Its "
            "linearity is set by the phases' spacing over the node's time constant and by the clocks' own edges.",
    schematic=draw_cmos_inverters,
    small_signal="A segment is a switch of resistance to a rail, so every code shows one resistance R and a source between the two clocks: tau dv/dt + "
                 "v = (1 - alpha) A(t) + alpha A(t - dt), tau = R C, C the external load and both sides' n and p drains.",
    system_parameters=(
        Quantity("tau", r"\tau", "s", "the output's time constant"),
        Quantity("dt_s", r"\Delta t", "s", "the spacing of the two clock phases"),
        Quantity("alpha", r"\alpha", "", "the share of the segments on the later phase, 0 to 1"),
        Quantity("f_clk", r"f_{clk}", "Hz", "the clocks' frequency"),
        Quantity("C_L", r"C_L", "F", "the loading: the output's capacitance that is not the interpolator's own"),
    ),
    circuit_parameters=(
        Quantity("R", r"R", "ohm", "the output's resistance, every segment that is on together (not drawn: the switches' own)"),
        Quantity("W", r"W", "m", "each switch's width, one side's segments together"),
    ),
    derived=(
        Quantity("t_x", r"t_x", "s", "the crossing of mid-rail after the earlier edge, both edges past"),
        Quantity("S_x", r"S_x", "V/s", "the slope at that crossing"),
        Quantity("C", r"C", "F", "the output's whole capacitance"),
        Quantity("C_in", r"C_{in}", "F", "one side's gates, all its segments on"),
        Quantity("sigma_n", r"\sigma_n", "V", "the output's rms noise"),
        Quantity("sigma_t", r"\sigma_t", "s", "the rms jitter that noise leaves at the crossing"),
        Quantity("P", r"P", "W", "the power at a code that takes one clock alone"),
    ),
    device_figures=(
        DeviceUse("r_sw_w", "the switches' switching resistance, the mean of V/I while one pulls the node to mid-rail, n and p averaged", "the segments"),
        DeviceUse("c_d_per_w", "the switches' drain junction and overlap at mid-swing", "the segments"),
        DeviceUse("c_g_per_w", "the switches' gates at the supply", "the segments"),
        DeviceUse("v_dd", "the interpolator's supply, its output's swing", ""),
    ),
    free_variables=(FreeChoice("tau", "a slower node blends the two edges into a straighter phase, and crosses with less slope, so more jitter; past half a "
                                      "period's worth it no longer settles"),
                    FreeChoice("dt_s", "a closer spacing is straighter and needs more clock phases")),
    relations=(
        Relation("crossing", "circuit_to_system", "t_x", "tau * log(2 * (1 - alpha + alpha * exp(dt_s / tau)))",
                 "the two exponentials' sum at mid-rail, for steps, from a settled rail", "CmosInterpolator.phases_turn",
                 "Where the crossing is past the later edge. Before it, t = -tau ln(1 - 1 / (2 (1 - alpha))). The class solves the periodic clocks, "
                 "ramped or not, exactly."),
        Relation("slope", "circuit_to_system", "S_x", "v_dd / (2 * tau)", "the node still half the supply from its rail, over tau",
                 "CmosInterpolator.slope_v_per_s", "Past both edges."),
        Relation("resistance", "system_to_circuit", "R", "(tau - 4 * r_sw_w * c_d_per_w) / C_L",
                 "what the time constant leaves after the switches' own drains, over the external load", "CmosInterpolator.from_response"),
        Relation("width", "system_to_circuit", "W", "r_sw_w / R", "each kind of switch on each side: either side can take every segment",
                 "CmosInterpolator.width_m"),
        Relation("node_capacitance", "loading", "C", "C_L + 4 * c_d_per_w * W", "the external load and both sides' n and p drains",
                 "CmosInterpolator.node_c_f"),
        Relation("input_capacitance", "loading", "C_in", "2 * c_g_per_w * W", "one side's n and p gates", "CmosInterpolator.input_load_f"),
        Relation("settling", "circuit_to_system", "tau", "R * C", "the output's pole", "CmosInterpolator.tau_s"),
        Relation("noise", "noise", "sigma_n", "sqrt(k_B * T / C)", "one resistance on the node", "CmosInterpolator.noise_rms_v"),
        Relation("jitter", "noise", "sigma_t", "sigma_n / S_x", "the noise over the slope at the crossing", "CmosInterpolator.jitter_rms_s"),
        Relation("power", "power", "P", "C * v_dd ** 2 * f_clk", "the node's charge once a period", "CmosInterpolator.power_w",
                 "A node that settles, alpha 0. Between, the two sides fight while they disagree: the class adds it."),
    ),
    limits=(Limit("self_loading", "4 * r_sw_w * c_d_per_w >= tau", "the switches' own drains are slower than the time constant asked, at any width",
                  "CmosInterpolator.from_response"),),
    approximations=("Switch level: a segment is one resistance to a rail over the whole swing, n and p alike.",
                    "The closed forms take steps and a node that settles in half a period; the class takes ramps and the last edge's memory.",
                    "The clocks are evenly spaced, with no error of their own."),
    findings=("Weinlader's Eq. 3.2, as printed, multiplies the current's ramp by the step's exponential; the node's response to a ramp is their "
              "convolution, (t - tau (1 - e^(-t / tau))) / t_r while it ramps, which the class uses. The conclusion drawn from it, that edges as slow as "
              "twice the spacing straighten the phase, holds.",),
    references=(_WEINLADER, _PALERMO),
)

#: the interpolator family's entries, read by the registry
ENTRIES = (CURRENT_SUMMING, CMOS_INVERTERS)
