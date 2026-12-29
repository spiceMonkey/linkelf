"""The circuit model library's equalizer summer entries: the resistively loaded current summer and the
current-integrating summer of a DFE, built as :class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer` and
:class:`~linkelf.core.signal.analog.summer_circuit.IntegratingSummer`.
"""

from __future__ import annotations

import dataclasses

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.summer_circuit import IntegratingSummer, ResistiveSummer

__all__ = ["ENTRIES", "RESISTIVE_SUMMER", "INTEGRATING_SUMMER", "draw_resistive_summer", "draw_integrating_summer"]

_THAKKAR = Reference("C. Thakkar, \"Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers\", UC Berkeley technical report "
                     "UCB/EECS-2014-189, 2014", "Eqs. 2.1 to 2.12 (pp. 30-33), the resistively loaded summer and its self-loading limit; Eqs. "
                     "3.1 to 3.16 (pp. 51-60), the current-integrating summer", "thakkar2014")
_THESIS = Reference("Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "Eqs. 4.2 to 4.4 (p. 81) and p. 83: a DFE's summer as a stage built from its response, its load and "
                    "its own drains", "ucb_eecs_2016_178")


# ------------------------------------------------------------------ schematics

def _draw_summer(sd, integrating: bool):
    """The cursor pair and one tap's steered pair on the two sides of the summing node, the tap's crossed so that it subtracts; the loads
    R_D, or the reset switches."""
    d = _draw.drawing(sd)
    pairs = ((0.0, 3.0, "$g_m$", "$v_{in+}$", "$v_{in-}$", "$I_T$"), (8.4, 11.4, "", "$v_{d-}$", "$v_{d+}$", "$I_1$"))
    rails = (1.0, 1.7)                                                       # the two sides of the node
    for x0, x1, label, left, right, tail in pairs:
        m1 = _draw.nmos(sd, d, drain=(x0, 0), gate_side="left", label=label or None)
        m2 = _draw.nmos(sd, d, drain=(x1, 0), gate_side="right", label=label or None)
        _draw.wire(sd, d, (x0, 0), (x0, rails[0]))
        _draw.dot(sd, d, (x0, rails[0]))
        _draw.wire(sd, d, (x1, 0), (x1, rails[1]))
        _draw.dot(sd, d, (x1, rails[1]))
        for m, name, side in ((m1, left, "left"), (m2, right, "right")):
            out = -0.4 if side == "left" else 0.4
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
        if integrating:
            sw = _draw.pmos(sd, d, drain=(xl, 3.0), gate_side="left" if left else "right")
            _draw.wire(sd, d, (xl, y), (xl, 3.0))
            _draw.supply(sd, d, sw.source, "$V_{DD}$")
            g = (sw.gate[0] + (-0.3 if left else 0.3), sw.gate[1])
            _draw.wire(sd, d, sw.gate, g)
            _draw.port(sd, d, g, "clk", loc="top")
        else:
            _draw.wire(sd, d, (xl, y), (xl, 2.4))
            _draw.two(sd, d, "Resistor", (xl, 2.4), (xl, 4.4), "$R_D$", loc="bottom" if left else "top")
            _draw.supply(sd, d, (xl, 4.4), "$V_{DD}$")
        _draw.dot(sd, d, (xc, y))
        _draw.two(sd, d, "Capacitor", (xc, y), (xc, y - 1.6), "$C_L$", loc="bottom" if left else "top")
        _draw.ground(sd, d, (xc, y - 1.6))
    return d


def draw_resistive_summer(sd):
    """The resistively loaded summer: the cursor pair and tap 1's pair, steered by its decision, on one R_D and C_L a side."""
    return _draw_summer(sd, False)


def draw_integrating_summer(sd):
    """The current-integrating summer: the same pairs on capacitive sides that a clock resets to the supply."""
    return _draw_summer(sd, True)


# ------------------------------------------------------------------ what the two share

_GAIN = Quantity("G", r"G", "V/V", "the cursor path's gain, 1 in a DFE block")
_FULL = Quantity("B", r"B", "V", "the taps' full scales at the node, their sum, differential")
_APPLIED = Quantity("b", r"b", "V", "the taps as applied at the node, the sum of their sizes, differential")
_LOAD = Quantity("C_L", r"C_L", "F", "the loading: each side's capacitance that is not the summer's own (the samplers' inputs, the wiring)")
_CIRCUIT = (Quantity("g_m", r"g_m", "S", "each cursor device's transconductance at balance"),
            Quantity("I_T", r"I_T", "A", "the cursor pair's tail current"),
            Quantity("I_1", r"I_1", "A", "a tap's full-scale tail current, tap 1's drawn"))
_DERIVED = (Quantity("B_1", r"B_1", "V", "tap 1's full scale at the node, differential"),
            Quantity("Vs_tap", r"V^*_{tap}", "V", "the taps' pairs' V* at balance, half the full-scale current in each device, which sizes them"),
            Quantity("Vs_tail", r"V^*_{tail}", "V", "the taps' tail sources' V*"),
            Quantity("C", r"C", "F", "each side's whole capacitance"),
            Quantity("C_in", r"C_{in}", "F", "each cursor gate's load"),
            Quantity("sigma_n", r"\sigma_n", "V", "the noise at the slicer, differential rms"),
            Quantity("V_low", r"V_{low}", "V", "the lowest output, every current on one side"),
            Quantity("V_1dB", r"V_{1dB}", "V", "the input at which the cursor pair's gain is 1 dB down"),
            Quantity("P", r"P", "W", "the power with the taps applied"))
_FIGURES = (DeviceUse("omega_T", "small-signal, at the pairs' V* and channel length", "every pair"),
            DeviceUse("rho_dd", "at the pairs' V*, the drain at the node's common mode", "every pair"),
            DeviceUse("rho_gd", "at the cursor pair's V*, the drain at the node's common mode", "the cursor pair"),
            DeviceUse("gamma_n", "the white drain-current noise in saturation at each device's V*", "the cursor pair, the taps' tails"),
            DeviceUse("v_star", "the cursor pair's bias, I_T / g_m", "the cursor pair"),
            DeviceUse("v_dd", "the summer's supply", ""))
_FREE = (FreeChoice("v_star", "a larger V* keeps the cursor pair linear over the signal and the ISI not yet removed, for more current and less "
                              "headroom"),
         FreeChoice("Vs_tap", "a larger V* makes the taps' pairs smaller, so less self-loading, and asks a larger swing of the latch that "
                              "steers them"),
         FreeChoice("Vs_tail", "a larger V* lowers the taps' tail noise and takes headroom"))
_LAW = Relation("one_db", "large_signal", "V_1dB", "2 * v_star * sqrt(1 - 10 ** (-1 / 10))",
                "a square-law pair's gain, sqrt(1 - (x / V*)^2 / 4) of its small-signal gain, 1 dB down", "ResistiveSummer.cursor_law",
                "The pair sees the whole sample, the ISI the DFE removes after it included.")
_LOW = Relation("lowest_output", "large_signal", "V_low", "v_dd - G * v_star - B", "every current on one side, below the supply",
                "ResistiveSummer.from_response")
_HEADROOM = Limit("no_headroom", "v_dd - G * v_star - B < Vs_tail", "every current on one side takes the node below what the tail sources need to "
                  "stay in saturation", "ResistiveSummer.from_response")
_APPROX = ("The devices' output resistance is left out, and each pair's capacitance is read at balance, whatever it is steered to.",
           "The input is a held sample, settled when the slicer decides.",
           "The noise is drawn white from UI to UI: a resistive summer's is correlated by exp(-T / tau), 0.25 % at six time constants a UI.",
           "The cursor pair's noise is read at balance: 4 % more noise power at a signal of V*, by the square law.",
           "The latch that steers the taps, its clock-to-Q and its finite swing are not part of the entry (the latch entries).")


#: the circuit model library's entry ``summer.resistive``; its page: :doc:`/circuits/summer.resistive`
RESISTIVE_SUMMER = CircuitEntry(
    key="summer.resistive",
    name="Resistively loaded current summer",
    family="summer",
    status="built",
    implementation=ResistiveSummer,
    choose="The simple summer: it settles through its own time constant, so the feedback's residue and its noise follow from it, "
           "and it needs no clock.",
    summary="A DFE's summing node: a cursor pair and one hard-steered pair per tap share a resistive load a side. The time constant, the "
            "taps' full scale and the load set R_D and every current; the pairs' own drains set a time constant no current can beat.",
    schematic=draw_resistive_summer,
    small_signal="Each side of the node R_D in parallel with C = C_L + one drain of every pair. The cursor pair drives g_m v_in / 2 into each "
                 "side; a tap's pair, steered hard, passes its tail current to one side. Noise: each R_D, each cursor device's channel, and "
                 "each tap's tail source whole on the side it drives.",
    system_parameters=(Quantity("tau", r"\tau", "s", "the node's time constant, which settles the feedback"), _GAIN, _FULL, _APPLIED, _LOAD),
    circuit_parameters=(_CIRCUIT[0], Quantity("R_D", r"R_D", "ohm", "each side's load"), *_CIRCUIT[1:]),
    derived=_DERIVED,
    device_figures=_FIGURES,
    free_variables=_FREE,
    relations=(
        Relation("load_resistor", "system_to_circuit", "R_D", "(tau - rho_dd / omega_T * (G + B / Vs_tap)) / C_L",
                 "what the settling leaves after the summer's own drains, over the external load", "ResistiveSummer.from_response"),
        Relation("transconductance", "system_to_circuit", "g_m", "G / R_D", "the cursor pair from the gain", "ResistiveSummer.from_response"),
        Relation("tap_current", "system_to_circuit", "I_1", "B_1 / R_D", "tap 1's tail from its full scale, all of it on one side",
                 "ResistiveSummer.from_response"),
        Relation("tail", "system_to_circuit", "I_T", "g_m * v_star", "the cursor pair's tail at its V*", "ResistiveSummer.power_w"),
        Relation("node_capacitance", "loading", "C", "C_L + rho_dd / omega_T * (g_m + B / (R_D * Vs_tap))",
                 "the external load, the cursor pair's drain and every tap's pair's, each pair sized at its full scale", "ResistiveSummer.node_c_f"),
        Relation("input_capacitance", "loading", "C_in", "g_m / omega_T * (1 + rho_gd * G)", "C_gs and the Miller-multiplied C_gd",
                 "ResistiveSummer.input_load_f"),
        Relation("settling", "circuit_to_system", "tau", "R_D * C", "the node's pole", "ResistiveSummer.response"),
        Relation("gain", "circuit_to_system", "G", "g_m * R_D", "the cursor path's gain", "ResistiveSummer.gain"),
        Relation("noise", "noise", "sigma_n", "sqrt(2 * k_B * T / C * (1 + gamma_n * G + gamma_n * b / Vs_tail))",
                 "the loads, the cursor pair and the taps' tails (2 b / (V*_tail R_D) their transconductance), each through the node's pole",
                 "linkelf.core.noise.devices.summer_circuit_noise_v2"),
        Relation("power", "power", "P", "v_dd * (I_T + b / R_D)", "the tails, each always on", "ResistiveSummer.power_w"),
        _LAW, _LOW),
    limits=(Limit("self_loading", "rho_dd / omega_T * (G + B / Vs_tap) >= tau", "the summer's own drains are slower than the settling asked: "
                  "more current brings larger devices in proportion", "ResistiveSummer.from_response"), _HEADROOM),
    approximations=_APPROX,
    references=(_THAKKAR, _THESIS),
)


def _for_integrating(r):
    return dataclasses.replace(r, implemented_by=r.implemented_by.replace("ResistiveSummer", "IntegratingSummer"))


#: the circuit model library's entry ``summer.integrating``; its page: :doc:`/circuits/summer.integrating`
INTEGRATING_SUMMER = CircuitEntry(
    key="summer.integrating",
    name="Current-integrating summer",
    family="summer",
    status="built",
    implementation=IntegratingSummer,
    choose="Less current for the same gain and range where its window is longer than the settling summer's time constant by more than its "
           "reset switches take (three times less at half a UI against a sixth); for more noise, a clock and a reset each UI, so a half-rate "
           "or slower receiver.",
    summary="The same pairs with no load resistor: the node is reset to the supply, then their currents integrate on its capacitance over a "
            "window. For the same load it takes a fraction of a resistive summer's current, and its noise is higher.",
    schematic=draw_integrating_summer,
    small_signal="Each side a capacitance C = (1 + k_reset)(C_L + one drain of every pair), reset, then charged by the pairs' currents for W: an "
                 "ampere of differential current gives W / C. Noise: the reset's k T / C a side, each cursor device's channel and each tap's "
                 "tail source, integrated over W.",
    system_parameters=(Quantity("W_int", r"W", "s", "the window it integrates over"), _GAIN, _FULL, _APPLIED, _LOAD),
    circuit_parameters=(*_CIRCUIT, Quantity("k_reset", r"k_{reset}", "", "the reset switches' capacitance over the rest of the node's (not drawn)")),
    derived=_DERIVED,
    device_figures=_FIGURES,
    free_variables=_FREE,
    relations=(
        Relation("node_from_response", "system_to_circuit", "C",
                 "(1 + k_reset) * C_L / (1 - (1 + k_reset) * rho_dd / (omega_T * W_int) * (G + B / Vs_tap))",
                 "each side's capacitance with the drains the gain and the taps ask for", "IntegratingSummer.from_response"),
        Relation("transconductance", "system_to_circuit", "g_m", "G * C / W_int", "the cursor pair from the gain", "IntegratingSummer.from_response"),
        Relation("tap_current", "system_to_circuit", "I_1", "B_1 * C / W_int", "tap 1's tail from its full scale over the whole window",
                 "IntegratingSummer.from_response"),
        Relation("tail", "system_to_circuit", "I_T", "g_m * v_star", "the cursor pair's tail at its V*", "IntegratingSummer.power_w"),
        Relation("node_capacitance", "loading", "C", "(1 + k_reset) * (C_L + rho_dd / omega_T * (g_m + B * C / (W_int * Vs_tap)))",
                 "the external load, every pair's drain and the reset switch", "IntegratingSummer.node_c_f"),
        Relation("input_capacitance", "loading", "C_in", "g_m / omega_T * (1 + rho_gd * G)", "C_gs and the Miller-multiplied C_gd",
                 "IntegratingSummer.input_load_f"),
        Relation("gain", "circuit_to_system", "G", "g_m * W_int / C", "the cursor path's gain over the whole window", "IntegratingSummer.gain"),
        Relation("noise", "noise", "sigma_n", "sqrt(2 * k_B * T / C * (1 + 2 * gamma_n * G + 2 * gamma_n * b / Vs_tail))",
                 "the reset, the cursor pair and the taps' tails, white currents integrated over the window",
                 "linkelf.core.noise.devices.summer_circuit_noise_v2"),
        Relation("power", "power", "P", "v_dd * (I_T + b * C / W_int)", "the tails, each taken as always on", "IntegratingSummer.power_w",
                 "An upper bound where the tails are gated during the reset; the reset's clock is not counted."),
        _for_integrating(_LAW), _for_integrating(_LOW)),
    limits=(Limit("self_loading", "(1 + k_reset) * rho_dd / omega_T * (G + B / Vs_tap) >= W_int", "the summer's own drains take more charge than the "
                  "window gives: more current brings larger devices in proportion", "IntegratingSummer.from_response"),
            _for_integrating(_HEADROOM)),
    approximations=(*_APPROX[:2], "The reset takes no time: a window of 1 UI needs interleaved summers, of which one is counted.",
                    "The input is held through the window: a moving input is averaged over it, a loss at high frequency that is not "
                    "modelled.", *_APPROX[3:]),
    references=(_THAKKAR, _THESIS),
)

#: the summer family's entries, read by the registry
ENTRIES = (RESISTIVE_SUMMER, INTEGRATING_SUMMER)
