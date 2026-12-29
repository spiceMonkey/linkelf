"""The circuit model library's receive FFE entries: the tapped line of coils and the tapped line of buffers, each with
the summer that weights its taps, built as :class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe` and
:class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.rx_ffe_circuit import BufferLineFfe, LcLineFfe

__all__ = ["ENTRIES", "LC_LINE", "BUFFER_LINE", "draw_lc_line", "draw_buffer_line"]

_THAKKAR = Reference("C. Thakkar, \"Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers\", UC Berkeley technical report "
                     "UCB/EECS-2014-189, 2014", "chapter 4 (pp. 69-70, 83-85): the analog delays of a receive FFE and its weights; Eqs. 2.2 and "
                     "2.11 (pp. 31-32), a node's self-loading", "thakkar2014")
_THESIS = Reference("Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "Eqs. 4.2 to 4.4 (p. 81): a stage built from its response, its load and its own drains", "ucb_eecs_2016_178")
_ZOBEL = Reference("O. J. Zobel, \"Theory and Design of Uniform and Composite Electric Wave-Filters\", Bell System Technical Journal, vol. 2, "
                   "no. 1, pp. 1-46, 1923", "the constant-k ladder: its impedance, its delay toward DC and its stop frequency", "")


# ------------------------------------------------------------------ schematics

def _summer(sd, d, taps):
    """Each tap's transconductor (one side drawn) from ``taps`` to the summing node, its load and its output."""
    y = -4.2
    for k, x in enumerate(taps):
        m = _draw.nmos(sd, d, drain=(x + 1.2, y + 1.4), gate_side="left", label="$g_m$" if k else None)
        _draw.wire(sd, d, (x, 0.0), (x, m.gate[1]), m.gate)
        _draw.dot(sd, d, (x, 0.0))
        _draw.wire(sd, d, m.source, (m.source[0], y - 0.4))
        _draw.two(sd, d, "SourceI", (m.source[0], y - 0.4), (m.source[0], y - 2.0), "$I_T$" if k else None, loc="bottom")
        _draw.ground(sd, d, (m.source[0], y - 2.0))
        _draw.wire(sd, d, (x + 1.2, y + 1.4), (x + 1.2, y + 1.8))
        _draw.dot(sd, d, (x + 1.2, y + 1.8))
    x1 = taps[-1] + 5.0
    _draw.wire(sd, d, (taps[0] + 1.2, y + 1.8), (x1, y + 1.8))
    _draw.port(sd, d, (x1, y + 1.8), "$v_{o}$", loc="right")
    r = taps[-1] + 2.6
    _draw.dot(sd, d, (r, y + 1.8))
    _draw.two(sd, d, "Resistor", (r, y + 1.8), (r, y + 3.6), "$R_D$", loc="bottom")
    _draw.supply(sd, d, (r, y + 3.6), "$V_{DD}$")
    _draw.dot(sd, d, (r + 1.2, y + 1.8))
    _draw.two(sd, d, "Capacitor", (r + 1.2, y + 1.8), (r + 1.2, y + 0.2), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (r + 1.2, y + 0.2))


def draw_lc_line(sd):
    """One side: a cell of two sections between taps 0 and 1, the line's end, the taps' pairs (one device of each) on the summer's load."""
    d = _draw.drawing(sd)
    _draw.port(sd, d, (-1.2, 0.0), "$v_{in}$")
    _draw.wire(sd, d, (-1.2, 0.0), (0.4, 0.0))
    for k, x in enumerate((0.4, 3.2)):
        _draw.two(sd, d, "Inductor2", (x, 0.0), (x + 2.8, 0.0), "$L$", loc="top")
    _draw.dot(sd, d, (3.2, 0.0))
    _draw.two(sd, d, "Capacitor", (3.2, 0.0), (3.2, -1.6), "$C$", loc="bottom")
    _draw.ground(sd, d, (3.2, -1.6))
    _draw.wire(sd, d, (6.0, 0.0), (8.6, 0.0))
    _draw.two(sd, d, "Resistor", (8.6, 0.0), (8.6, 1.9), "$Z_0$", loc="bottom")
    _draw.supply(sd, d, (8.6, 1.9), "$V_{DD}$")
    _summer(sd, d, (0.0, 6.4))
    return d


def draw_buffer_line(sd):
    """One side: a cell's first buffer of m between taps 0 and 1, the taps' pairs (one device of each) on the summer's load."""
    d = _draw.drawing(sd)
    _draw.port(sd, d, (-1.2, 0.0), "$v_{in}$")
    _draw.wire(sd, d, (-1.2, 0.0), (1.2, 0.0))
    m = _draw.nmos(sd, d, gate=(1.8, 0.0), gate_side="left", label="$g_b$")
    _draw.wire(sd, d, (1.2, 0.0), m.gate)
    _draw.wire(sd, d, m.source, (m.source[0], -1.0))
    _draw.ground(sd, d, (m.source[0], -1.0))
    top = m.drain[1] + 0.4
    _draw.wire(sd, d, m.drain, (m.drain[0], top))
    _draw.dot(sd, d, (m.drain[0], top))
    _draw.two(sd, d, "Resistor", (m.drain[0], top), (m.drain[0], top + 1.8), "$R_b$", loc="bottom")
    _draw.supply(sd, d, (m.drain[0], top + 1.8), "$V_{DD}$")
    _draw.wire(sd, d, (m.drain[0], top), (4.6, top), (4.6, 0.0))
    _draw.box(sd, d, (4.6, -0.6), (6.0, 0.6), "$m$")
    _draw.wire(sd, d, (6.0, 0.0), (6.4, 0.0))
    _summer(sd, d, (0.0, 6.4))
    return d


# ------------------------------------------------------------------ what the two share

_SYSTEM = (Quantity("D", r"D", "s", "a cell's delay toward DC, every cell alike here"),
           Quantity("tau_s", r"\tau_s", "s", "the summer's time constant"),
           Quantity("B", r"B", "", "the taps' largest weights, their sum"),
           Quantity("B_1", r"B_1", "", "the main tap's largest weight"),
           Quantity("b", r"b", "", "the weights applied, the sum of their sizes"),
           Quantity("C_L", r"C_L", "F", "the loading: each side's capacitance that is not the summer's own"))
_CIRCUIT = (Quantity("R_D", r"R_D", "ohm", "each side's load of the summer"),
            Quantity("g_m", r"g_m", "S", "the main tap's pair, each device at its largest weight"),
            Quantity("I_T", r"I_T", "A", "its tail there"))
_DERIVED = (Quantity("C_g", r"C_g", "F", "each side of the main tap's pair's gate"),
            Quantity("C_S", r"C_S", "F", "each side of the summer, its own drains in it"),
            Quantity("sigma_n", r"\sigma_n", "V", "the summer's own noise at its output, differential rms"),
            Quantity("P", r"P", "W", "the summer's power at the weights applied, by slices"),
            Quantity("Vs_tail", r"V^*_{tail}", "V", "the V* a tail source needs"))
_FIGURES = (DeviceUse("omega_T", "small-signal, at the pairs' V* and channel length", "every pair"),
            DeviceUse("rho_dd", "at the pairs' V*, the drain at the node's common mode", "every pair"),
            DeviceUse("rho_gd", "at the pairs' V*, the drain at the node's common mode", "every pair"),
            DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "every pair"),
            DeviceUse("v_star", "the pairs' bias, I / g_m at balance", "every pair"),
            DeviceUse("v_dd", "the supply", ""))
_FREE_VSTAR = FreeChoice("v_star", "a larger V* keeps every pair linear over the whole signal, which each sees before the sum, for more current and "
                                   "less headroom")


def _relations(cls: str) -> tuple:
    c = cls
    return (
        Relation("load", "system_to_circuit", "R_D", "(tau_s - rho_dd * B / omega_T) / C_L", "what the summer's settling leaves after its own drains, over the "
                 "load", f"{c}.from_response"),
        Relation("transconductance", "system_to_circuit", "g_m", "B_1 / R_D", "the main tap's pair at its largest weight", f"{c}.tap_g_m_s"),
        Relation("tail", "system_to_circuit", "I_T", "g_m * v_star", "its tail there", f"{c}.tap_currents_a"),
        Relation("tap_gate", "loading", "C_g", "g_m / omega_T * (1 + rho_gd * B_1)", "what the main tap asks of the line, its gate-drain part seen through its gain",
                 f"{c}.tap_gate_f"),
        Relation("summer_capacitance", "loading", "C_S", "C_L + rho_dd * B / (R_D * omega_T)", "the load and one drain of every pair", f"{c}.summer_c_f"),
        Relation("settling", "circuit_to_system", "tau_s", "R_D * C_S", "the summer's pole", f"{c}.summer_tau_s"),
        Relation("noise", "noise", "sigma_n", "sqrt(2 * k_B * T / C_S * (1 + gamma_n * b))", "the loads and every pair at balance, through the summer's pole; the "
                 "line's own noise is beside it", f"{c}.noise_v2_per_hz"),
        Relation("power", "power", "P", "v_dd * b * v_star / R_D", "every tail at the weights applied", f"{c}.power_w",
                 "By slices of pair and tail. A pair of fixed width with its tail turned down takes (c / B_i)^2 of its full tail at a weight c, and compresses "
                 "sooner; that holds in strong inversion, down to about a third of its range at a V* of 0.2 V."),
    )



def _limits(cls: str, *own) -> tuple:
    return (Limit("self_loading", "rho_dd * B / omega_T >= tau_s", "the summer's own drains are slower than the settling asked, whatever its current",
                  f"{cls}.from_response"), *own,
            Limit("no_headroom", "v_dd - B * v_star < Vs_tail + sqrt(2) * v_star", "every tail on one side leaves the output below a tail's V* and the steered "
                  "device over it", f"{cls}.from_response"))


_SHARED_NOTES = ("Every pair sees the whole signal and compresses it on its own tap, before the sum.",
                 "Every cell alike here; the class takes each cell's own delay.",
                 "The noise is at balance.")


# ------------------------------------------------------------------ the line of coils

#: the circuit model library's entry ``rx_ffe.lc_line``; its page: :doc:`/circuits/rx_ffe.lc_line`
LC_LINE = CircuitEntry(
    key="rx_ffe.lc_line",
    name="Receive FFE on a line of coils",
    family="rx_ffe",
    status="built",
    implementation=LcLineFfe,
    choose="The delays a high rate needs: its bandwidth grows with its sections and its line takes no current. For a coil a section on each side, "
           "their loss, a fixed rate, and a stage before it that drives the line's impedance.",
    summary="A tapped line of constant-k sections, series coils and shunt capacitances ended in the line's impedance, with a differential pair per "
            "tap on one resistive load: the pairs' gates are part of the line's capacitance, and their tails set the weights.",
    schematic=draw_lc_line,
    small_signal="A ladder of n sections a cell between two matches, the taps' voltages along it; each tap's pair a transconductance onto R_D in "
                 "parallel with C_S a side. One side of a differential circuit is drawn, one device of each pair.",
    system_parameters=_SYSTEM,
    circuit_parameters=(Quantity("Z_0", r"Z_0", "ohm", "the line's impedance a side and its end's, a design choice"),
                        Quantity("n", r"n", "", "the sections of a cell (not drawn as a value: two are drawn)"),
                        Quantity("L", r"L", "H", "each section's coil"), Quantity("C", r"C", "F", "each section's shunt capacitance, the taps' gates in it"), *_CIRCUIT),
    derived=(*_DERIVED, Quantity("f_c", r"f_c", "Hz", "the frequency the sections stop at")),
    device_figures=_FIGURES,
    free_variables=(FreeChoice("Z_0", "a lower impedance absorbs larger gates and asks more of the stage before the line"),
                    FreeChoice("n", "more sections raise the stop frequency, for more and smaller coils"), _FREE_VSTAR),
    relations=(
        Relation("coil", "system_to_circuit", "L", "Z_0 * D / n", "a section's share of the delay, at the line's impedance", "LcLineFfe.coil_h"),
        Relation("shunt", "system_to_circuit", "C", "D / (Z_0 * n)", "the same share, the other element", "LcLineFfe.section_c_f"),
        Relation("cell_delay", "circuit_to_system", "D", "n * sqrt(L * C)", "toward DC", "LcLineFfe.line_response"),
        Relation("stop", "circuit_to_system", "f_c", "1 / (pi * sqrt(L * C))", "n / (pi D): the delay bends before it and nothing passes after", "LcLineFfe.stop_hz"),
        *_relations("LcLineFfe"),
    ),
    limits=_limits("LcLineFfe", Limit("gate_past_the_line", "g_m / omega_T * (1 + rho_gd * B_1) > C", "the main tap's gate is more than a whole section's capacitance: "
                                 "the line cannot absorb it (at either end of the line the room is half a section's)", "LcLineFfe")),
    approximations=(*_SHARED_NOTES, "The coils are uncoupled, with a series resistance from their Q at one frequency, which near DC moves a long line's delay.",
                    "Coils of no loss ring at the stop frequency: a line of five taps or more wants their Q.",
                    "The line's end is a resistance, which matches toward DC and less toward the stop frequency, where the taps ring."),
    references=(_THAKKAR, _ZOBEL, _THESIS),
)


# ------------------------------------------------------------------ the line of buffers

#: the circuit model library's entry ``rx_ffe.buffer_line``; its page: :doc:`/circuits/rx_ffe.buffer_line`
BUFFER_LINE = CircuitEntry(
    key="rx_ffe.buffer_line",
    name="Receive FFE on a line of buffers",
    family="rx_ffe",
    status="built",
    implementation=BufferLineFfe,
    choose="No coil and a high-impedance input, where the delay is long against the devices' own: a low rate, or a fraction of a UI. Its "
           "bandwidth grows only as the root of its stages and stops at what the devices can drive; its power grows with them, its noise is a line "
           "of coils' several times over, and every stage compresses the signal again.",
    summary="A tapped line of resistively loaded differential pairs, m equal ones a cell, whose poles are the delay, with a differential pair per tap on "
            "one resistive load. What the devices can drive bounds the bandwidth a cell has at its delay: the entry's stage limit says where.",
    schematic=draw_buffer_line,
    small_signal="A cell is m equal poles of gain a; each stage a transconductance onto R_b and the node's capacitance; each tap's pair a "
                 "transconductance onto R_D in parallel with C_S a side. One side is drawn, one device of each pair.",
    system_parameters=(*_SYSTEM, Quantity("a", r"a", "V/V", "a stage's gain, the cell's to the power 1 / m")),
    circuit_parameters=(Quantity("m", r"m", "", "the stages of a cell (one drawn, the box the rest)"), Quantity("g_b", r"g_b", "S", "each device of the last cell's stages"),
                        Quantity("R_b", r"R_b", "ohm", "their load a side"), *_CIRCUIT),
    derived=(*_DERIVED, Quantity("tau_b", r"\tau_b", "s", "a stage's time constant"), Quantity("f_c", r"f_c", "Hz", "a cell's -3 dB bandwidth"),
             Quantity("C_b", r"C_b", "F", "each side of a stage's output"), Quantity("P_b", r"P_b", "W", "the last cell's power"),
             Quantity("sigma_b", r"\sigma_b", "V", "one stage's own noise at its output, differential rms")),
    device_figures=_FIGURES,
    free_variables=(FreeChoice("m", "more stages widen a cell as the root of their number, until each cannot drive its like"), _FREE_VSTAR),
    relations=(
        Relation("stage_delay", "system_to_circuit", "tau_b", "D / m", "a stage's share of the cell's delay: its pole", "BufferLineFfe.stage_tau_s"),
        Relation("stage", "system_to_circuit", "g_b", "C_g / (tau_b / a - rho_dd / omega_T)", "the last cell's: its tap's gate to drive, and its own drain",
                 "BufferLineFfe.stage_g_m_s", "The cells before it drive the next cell's first gate as well."),
        Relation("stage_load", "system_to_circuit", "R_b", "a / g_b", "its gain", "BufferLineFfe.stage_r_ohm"),
        Relation("stage_node", "loading", "C_b", "C_g + rho_dd * g_b / omega_T", "the tap's gate, or the next stage's padded to it, and a drain", "BufferLineFfe"),
        Relation("cell_bandwidth", "circuit_to_system", "f_c", "sqrt(2 ** (1 / m) - 1) * m / (2 * pi * D)", "m equal poles whose delays add to D",
                 "BufferLineFfe.cell_bandwidths_hz"),
        Relation("stage_noise", "noise", "sigma_b", "sqrt(2 * k_B * T / C_b * (1 + gamma_n * a))", "one stage's, before the stages and the weights after it", "BufferLineFfe"),
        Relation("line_power", "power", "P_b", "v_dd * m * g_b * v_star", "the last cell's tails", "BufferLineFfe.power_w"),
        *_relations("BufferLineFfe"),
    ),
    limits=_limits("BufferLineFfe", Limit("stage_self_loading", "tau_b <= a * (rho_dd + 1 + rho_gd * a) / omega_T", "a stage of these devices cannot drive its like in its share of "
                                 "the delay, whatever its current", "BufferLineFfe")),
    approximations=(*_SHARED_NOTES, "Every stage of a cell is alike, the inner ones padded to the last one's load.",
                    "The buffers have the taps' V* and law, and compress before them."),
    references=(_THAKKAR, _THESIS),
)

#: the receive FFE family's entries, read by the registry
ENTRIES = (LC_LINE, BUFFER_LINE)
