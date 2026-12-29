"""The circuit model library's transmit driver entries: the unterminated CMOS inverter, the stacked high-swing CMOS driver
(a cascode), the source-series-terminated segmented driver, its shunt-branch form and the current-mode pair. Four are
``built``: the stacked driver's equations are the closed form of
:class:`~linkelf.core.signal.analog.driver_circuit.StackedCmosDriver`, and the last three's those of the Tx FFE's drivers
(:mod:`~linkelf.core.signal.analog.driver_ffe_circuit`), each checked against its class and against independent solves
(switch-level RC networks, DC solves, nodal noise). The CMOS inverter is a ``reference`` entry: checked the same way, with no class of its
own.

Each is modelled at switch level where it switches: a device on is its on-resistance R_on = (R_on W) / W, its drain a capacitance
(C_d / W) W, its gate (C_g / W) W to the stage before, W each device's own width; a device off is open, its drain's capacitance
still on its node. The current-mode pair is a small-signal pair around its steered state.
"""

from __future__ import annotations

import dataclasses

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.driver_circuit import StackedCmosDriver
from linkelf.core.signal.analog.driver_ffe_circuit import CurrentModeFfeDriver, SegmentedVoltageDriver, ShuntBranchDriver
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity

__all__ = ["ENTRIES", "CMOS_INVERTER", "STACKED_CMOS", "SST_SEGMENTED", "SHUNT_BRANCH", "CURRENT_MODE", "draw_cmos_inverter",
           "draw_stacked_cmos", "draw_sst_segmented", "draw_shunt_branch", "draw_current_mode"]


_RRM_TX_CMOS = Reference("S. Palermo, \"Ring Resonator Modulator TX\", ECEN 721 Optical Interconnects Circuits and Systems, "
                         "lecture 11, Texas A&M University", "slide 29: a CMOS driver into the ring's junction and pads (40 fF), "
                         "co-simulated", "ecen721_lecture11_ee721_rrm_tx")
_RRM_TX_HIGH = Reference("S. Palermo, \"Ring Resonator Modulator TX\", ECEN 721 Optical Interconnects Circuits and Systems, "
                         "lecture 11, Texas A&M University", "slides 30 and 50: the high-swing cascode output stage, and a segmented "
                         "output stage's drain-source overstress and parasitic capacitance", "ecen721_lecture11_ee721_rrm_tx")
_LI_2014 = Reference("C. Li et al., ring-resonator modulator transceiver circuits, IEEE Journal of Solid-State Circuits, 2014",
                     "the transmitter's pulsed-cascode output stages at twice the core supply",
                     "ecen721_2014_ring_resonator_xcvr_circuits_li_jssc")
_PALERMO_LINKS = Reference("S. Palermo, \"Electrical Links\" (serial links chapter), 2011",
                           "Fig. 9.3 and its text: current-mode and voltage-mode output stages, the voltage-mode driver's quarter of the "
                           "current for the same swing", "ecen721_serial_links_chapter_palermo_2011")
_THESIS = Reference("Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "chapter 2, Eqs. 2.1 to 2.5: the signalling power of current-mode and voltage-mode drivers",
                    "ucb_eecs_2016_178")
_THESIS_PEVM = Reference("Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report "
                         "UCB/EECS-2016-178", "chapter 2 and appendix A: Eqs. 2.1 to 2.5, the signalling power; Eqs. 2.6 and 2.9 to 2.12, the "
                         "segmented driver with pre-emphasis; Eqs. 2.22 to 2.24, the shunt-branch driver", "ucb_eecs_2016_178")
_JUNG = Reference("K. Jung, Y. Lu and E. Alon, \"Power Analysis and Optimization for High-Speed I/O Transceivers\", 54th IEEE "
                  "International Midwest Symposium on Circuits and Systems (MWSCAS), 2011, doi 10.1109/MWSCAS.2011.6026623",
                  "section II and Fig. 2: the source-series-terminated driver, its segments and its power", "jung_lu_alon_2011")
_FORGHANI = Reference("M. Forghani, Y. Zhao, P. K. Khanna and B. Razavi, \"A 112-Gb/s 58-mW PAM4 Transmitter in 28-nm CMOS "
                      "Technology\", Symposium on VLSI Technology and Circuits, 2023", "the segmented source-series-terminated output "
                      "stage", "forghani2023")


# ------------------------------------------------------------------ schematics

def _inverter(sd, d, x, y_out, w_label, gate_label=None):
    """A CMOS inverter whose output is at (x, y_out): its PMOS above, NMOS below, gates joined on the left. Returns the gate point."""
    p = _draw.pmos(sd, d, drain=(x, y_out + 0.4), gate_side="left", label=w_label)
    n = _draw.nmos(sd, d, drain=(x, y_out - 0.4), gate_side="left", label=w_label)
    _draw.wire(sd, d, p.drain, n.drain)
    _draw.supply(sd, d, p.source)
    _draw.ground(sd, d, n.source)
    gx = p.gate[0]
    _draw.wire(sd, d, p.gate, n.gate)
    _draw.dot(sd, d, (gx, y_out))
    return (gx, y_out)


def draw_cmos_inverter(sd):
    """The unterminated CMOS driver: a pre-driver of pole f_pre, then the output inverter into its own drains C_d and the load C_L."""
    d = _draw.drawing(sd)
    gate = _inverter(sd, d, 4.0, 0.0, "$W, R_{on}$")
    _draw.port(sd, d, (-0.6, 0.0), "$v_{in}$")
    _draw.wire(sd, d, (-0.6, 0.0), (0.0, 0.0))
    _draw.box(sd, d, (0.0, -0.7), (1.6, 0.7), "$f_{pre}$")
    _draw.wire(sd, d, (1.6, 0.0), gate)
    _draw.wire(sd, d, (4.0, 0.0), (7.4, 0.0))
    for x, lab in ((5.2, "$C_d$"), (6.6, "$C_L$")):
        _draw.dot(sd, d, (x, 0.0))
        _draw.two(sd, d, "Capacitor", (x, 0.0), (x, -1.6), lab, loc="bottom")
        _draw.ground(sd, d, (x, -1.6))
    _draw.port(sd, d, (7.4, 0.0), "$v_{out}$", loc="right")
    return d


def draw_stacked_cmos(sd):
    """The cascode stack: in each half a switch at its rail, its gate driven by its pre-driver over V_g, and a cascode
    between it and the output whose gate sits at a fixed bias (V_b for the pull-down, V_b,p = V_sw - V_b for the pull-up); the output
    swings the stack's supply V_sw."""
    d = _draw.drawing(sd)
    x = 0.0
    cas_p = _draw.pmos(sd, d, drain=(x, 0.4), gate_side="left", label="$W, R_c$")
    sw_p = _draw.pmos(sd, d, drain=cas_p.source, gate_side="left", label="$W, R_{sw}$")
    cas_n = _draw.nmos(sd, d, drain=(x, -0.4), gate_side="left", label="$W, R_c$")
    sw_n = _draw.nmos(sd, d, drain=cas_n.source, gate_side="left", label="$W, R_{sw}$")
    _draw.supply(sd, d, sw_p.source, "$V_{sw}$")
    _draw.ground(sd, d, sw_n.source)
    _draw.wire(sd, d, cas_p.drain, cas_n.drain)
    for m, lab in ((sw_p, "$v_{in,p}$"), (cas_p, "$V_{b,p}$"), (cas_n, "$V_b$"), (sw_n, "$v_{in,n}$")):
        end_pt = (m.gate[0] - 0.5, m.gate[1])
        _draw.wire(sd, d, m.gate, end_pt)
        _draw.port(sd, d, end_pt, lab, loc="left")
    for node in (cas_p.source, cas_n.source):
        _draw.dot(sd, d, node)
        _draw.text(sd, d, (node[0] + 0.7, node[1]), "$C_x$")
    _draw.dot(sd, d, (x, 0.0))
    _draw.wire(sd, d, (x, 0.0), (3.4, 0.0))
    _draw.dot(sd, d, (2.4, 0.0))
    _draw.two(sd, d, "Capacitor", (2.4, 0.0), (2.4, -1.6), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (2.4, -1.6))
    _draw.port(sd, d, (3.4, 0.0), "$v_{out}$", loc="right")
    return d


def draw_sst_segmented(sd):
    """One half of the source-series-terminated driver: N_seg segments in parallel, each an inverter (R_on, W) from the regulated
    supply V_drv and a series resistor R_s, into the pad's C_L, the line of impedance R_t and the far end's R_t."""
    d = _draw.drawing(sd)
    gate = _inverter(sd, d, 1.4, 0.0, "$W, R_{on}$")
    _draw.port(sd, d, (gate[0] - 0.6, 0.0), "$v_{in}$")
    _draw.wire(sd, d, (gate[0] - 0.6, 0.0), gate)
    _draw.text(sd, d, (1.4, 2.4), "$V_{drv}$")
    _draw.two(sd, d, "Resistor", (1.4, 0.0), (3.8, 0.0), "$R_s$")
    _draw.text(sd, d, (2.6, -1.0), "$N_{seg}$")
    _draw.dot(sd, d, (4.4, 0.0))
    _draw.wire(sd, d, (3.8, 0.0), (4.4, 0.0))
    _draw.two(sd, d, "Capacitor", (4.4, 0.0), (4.4, -1.6), "$C_L$", loc="bottom")
    _draw.ground(sd, d, (4.4, -1.6))
    _draw.wire(sd, d, (4.4, 0.0), (5.0, 0.0))
    _draw.box(sd, d, (5.0, -0.45), (7.4, 0.45), "$R_t$")
    _draw.wire(sd, d, (7.4, 0.0), (8.4, 0.0))
    _draw.dot(sd, d, (8.4, 0.0))
    _draw.two(sd, d, "Resistor", (8.4, 0.0), (8.4, -2.0), "$R_t$", loc="bottom")
    _draw.ground(sd, d, (8.4, -2.0))
    _draw.port(sd, d, (9.2, 0.0), "$v_{rx}$", loc="right")
    _draw.wire(sd, d, (8.4, 0.0), (9.2, 0.0))
    return d


def draw_shunt_branch(sd):
    """The shunt-branch driver: N_seg segments on each output, each an inverter (R_on, W) from the regulated supply V_drv and a series
    resistor R_s, and two shunt switches of the same R_on in series between the outputs' inner nodes; each pad's C_L, then the line of R_t."""
    d = _draw.drawing(sd)
    for y, vin, vout, up in ((0.0, "$v_{in+}$", "$v_{o+}$", True), (-8.4, "$v_{in-}$", "$v_{o-}$", False)):
        gate = _inverter(sd, d, 1.4, y, "$W, R_{on}$")
        _draw.port(sd, d, (gate[0] - 0.6, y), vin)
        _draw.wire(sd, d, (gate[0] - 0.6, y), gate)
        _draw.text(sd, d, (1.4, y + 2.4), "$V_{drv}$")
        _draw.wire(sd, d, (1.4, y), (5.4, y))
        _draw.dot(sd, d, (5.4, y))
        _draw.two(sd, d, "Resistor", (5.4, y), (7.8, y), "$R_s$")
        _draw.text(sd, d, (6.6, y - 0.7), "$N_{seg}$")
        _draw.dot(sd, d, (8.4, y))
        _draw.wire(sd, d, (7.8, y), (9.0, y))
        _draw.two(sd, d, "Capacitor", (8.4, y), (8.4, y - 1.6), "$C_L$", loc="bottom")
        _draw.ground(sd, d, (8.4, y - 1.6))
        _draw.box(sd, d, (9.0, y - 0.45), (11.4, y + 0.45), "$R_t$")
        _draw.wire(sd, d, (11.4, y), (12.0, y))
        _draw.port(sd, d, (12.0, y), vout, loc="right")
    top = _draw.nmos(sd, d, drain=(5.4, -2.0), gate_side="left", label="$W, R_{on}$")
    low = _draw.nmos(sd, d, source=(5.4, -6.4), gate_side="left", label="$W, R_{on}$")
    _draw.wire(sd, d, (5.4, 0.0), top.drain)
    _draw.wire(sd, d, top.source, low.drain)
    _draw.wire(sd, d, low.source, (5.4, -8.4))
    for m in (top, low):
        _draw.wire(sd, d, m.gate, (m.gate[0] - 0.4, m.gate[1]))
        _draw.port(sd, d, (m.gate[0] - 0.4, m.gate[1]), "EN", loc="left")
    return d


def draw_current_mode(sd):
    """The current-mode driver: a pair steering the tail I_T between two back-terminations R_D, each output into its pad C_L, the
    line and the far end's R_t."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(0, 0), gate_side="left", label="$g_m$")
    m2 = _draw.nmos(sd, d, drain=(4, 0), gate_side="right", label="$g_m$")
    for m, side, name in ((m1, -1, "$v_{in+}$"), (m2, 1, "$v_{in-}$")):
        end = (m.gate[0] + side * 0.5, m.gate[1])
        _draw.wire(sd, d, m.gate, end)
        _draw.port(sd, d, end, name, loc="bottom")
    for x, out in ((0, -1), (4, 1)):
        _draw.wire(sd, d, (x, 0), (x, 0.6))
        _draw.dot(sd, d, (x, 0.6))
        _draw.two(sd, d, "Resistor", (x, 0.6), (x, 2.6), "$R_D$", loc="bottom" if x == 0 else "top")
        _draw.supply(sd, d, (x, 2.6), "$V_{DD}$")
        xe = x + out * 2.6
        _draw.wire(sd, d, (x, 0.6), (xe, 0.6))
        _draw.dot(sd, d, (xe, 0.6))
        _draw.two(sd, d, "Capacitor", (xe, 0.6), (xe, -1.0), "$C_L$", loc="bottom" if x == 0 else "top")
        _draw.ground(sd, d, (xe, -1.0))
        _draw.wire(sd, d, (xe, 0.6), (xe + out * 0.8, 0.6))
        _draw.port(sd, d, (xe + out * 0.8, 0.6), "$v_{o-}$ to $R_t$" if x == 0 else "$v_{o+}$ to $R_t$",
                   loc="left" if out < 0 else "right")
    _draw.wire(sd, d, m1.source, (0, -2.2), (4, -2.2), m2.source)
    _draw.dot(sd, d, (2, -2.2))
    _draw.two(sd, d, "SourceI", (2, -2.2), (2, -4.2), "$I_T$", loc="bottom")
    _draw.ground(sd, d, (2, -4.2))
    return d


# ------------------------------------------------------------------ the unterminated CMOS inverter

_SWITCH_FIGURES = (
    DeviceUse("r_sw_w", "the output devices' switching resistance, the mean of V/I while each pulls the output from its rail to "
                        "mid-swing, their gates at the supply, n and p averaged for a symmetric edge (not the triode "
                        "r_on_w)", "output inverter"),
    DeviceUse("c_d_per_w", "the output devices' drain junction and overlap at the output's mid-swing voltage", "output inverter"),
    DeviceUse("c_g_per_w", "each output device's gate at the supply", "output inverter"),
    DeviceUse("v_dd", "the driver's supply, the output's whole swing", ""),
    DeviceUse("v_max", "the rated voltage of the output devices' type", "output inverter"),
    DeviceUse("v_th", "the output devices' threshold magnitude (one figure for n and p)", "output inverter"),
    DeviceUse("a_vt", "the threshold mismatch coefficient of the output devices' type", "output inverter"),
    DeviceUse("l_ch", "the output devices' drawn length", "output inverter"),
)

#: the circuit model library's entry ``driver.cmos_inverter``; its page: :doc:`/circuits/driver.cmos_inverter`
CMOS_INVERTER = CircuitEntry(
    key="driver.cmos_inverter",
    name="Unterminated CMOS inverter driver",
    family="driver",
    status="reference",
    implementation=None,
    summary="A rail-to-rail inverter driving a capacitive load with no termination, as a ring modulator's junction or a short on-die "
            "line: its swing is its supply, its speed its on-resistance into the load and its own drains, its power the load's charge "
            "once per rising edge. A pre-driver's pole makes up the stated bandwidth.",
    schematic=draw_cmos_inverter,
    small_signal="Switch level, the n and p devices each of width W: the conducting device is R_on = (R_sw W) / W from its rail to the "
                 "output, the switching figure (the mean of V/I over the edge), the output node C_L + C_d with "
                 "C_d = 2 (C_d / W) W, the conducting device's drain and the off one's; one pole, f_out = 1 / (2 pi R_on (C_L + C_d)). "
                 "The pre-driver is one more pole, f_pre, loaded by both gates. The on-resistance's noise is 4 k T / R_on, its "
                 "integral k T / (C_L + C_d) whatever R_on (a held rail is a triode channel, whose resistance the switching figure "
                 "overstates; the integral does not read it).",
    system_parameters=(
        Quantity("B", r"B", "Hz", "the driver's -3 dB bandwidth, pre-driver and output together"),
        Quantity("C_L", r"C_L", "F", "the loading: the load capacitance at the output (a ring's junction and the pad)"),
        Quantity("f_b", r"f_b", "Hz", "the bit rate (its power)"),
    ),
    circuit_parameters=(
        Quantity("W", r"W", "m", "each output device's width, the n and the p alike"),
        Quantity("R_on", r"R_{on}", "ohm", "the conducting device's on-resistance"),
        Quantity("C_d", r"C_d", "F", "the output devices' own drain capacitance at the output, both drains"),
        Quantity("f_pre", r"f_{pre}", "Hz", "the pre-driver's pole"),
    ),
    derived=(
        Quantity("f_out", r"f_{out}", "Hz", "the output node's pole, chosen above B"),
        Quantity("tau_d", r"\tau_d", "s", "the device's own time constant (R_on W)(C_d / W): the output node alone, no load, is 2 tau_d"),
        Quantity("C_in", r"C_{in}", "F", "the output inverter's gates as the pre-driver's load"),
        Quantity("S_out", r"S_{out}", "V^2/Hz", "the output's noise density from the conducting device"),
        Quantity("sigma2_out", r"\sigma^2_{out}", "V^2", "the output's integrated noise"),
        Quantity("P", r"P", "W", "the power of the output node and the output inverter's gates, random NRZ"),
        Quantity("V_swing", r"V_{swing}", "V", "the output's swing"),
        Quantity("sigma_dcd", r"\sigma_{dcd}", "s", "the rms difference of the rising and falling edges' 50 % delays"),
    ),
    device_figures=_SWITCH_FIGURES,
    free_variables=(FreeChoice("f_out", "the output node's share of the bandwidth: a higher f_out needs a wider (more power) output "
                                          "inverter and leaves a slower, cheaper pre-driver"),),
    relations=(
        Relation("intrinsic", "timing", "tau_d", "r_sw_w * c_d_per_w", "the device's own time constant, independent of its width"),
        Relation("width", "system_to_circuit", "W", "2 * pi * f_out * r_sw_w * C_L / (1 - 4 * pi * f_out * tau_d)",
                 "the width that puts the output pole at f_out on C_L and its own two drains: R_on (C_L + C_d) = 1 / (2 pi f_out) "
                 "solved for W"),
        Relation("on_resistance", "system_to_circuit", "R_on", "r_sw_w / W", "the on-resistance at that width"),
        Relation("drain_capacitance", "loading", "C_d", "2 * c_d_per_w * W", "its own drains at the output, the n's and the p's"),
        Relation("pre_driver_pole", "system_to_circuit", "f_pre", "B / sqrt(2 / (1 + (B / f_out) ** 2) - 1)",
                 "the pre-driver's pole that makes the two poles' -3 dB B: (1 + (B / f_out)^2)(1 + (B / f_pre)^2) = 2"),
        Relation("output_pole", "circuit_to_system", "f_out", "1 / (2 * pi * R_on * (C_L + C_d))", "the output node's pole"),
        Relation("bandwidth", "circuit_to_system", "B",
                 "sqrt(smallest_positive_root(1 / (f_out ** 2 * f_pre ** 2), 1 / f_out ** 2 + 1 / f_pre ** 2, -1))",
                 "the two poles' -3 dB frequency: B^2 the positive root of x^2 / (f_out^2 f_pre^2) + x (1 / f_out^2 + 1 / f_pre^2) = 1"),
        Relation("input_capacitance", "loading", "C_in", "2 * c_g_per_w * W", "the output inverter's two gates, the pre-driver's load"),
        Relation("noise_density", "noise", "S_out", "4 * k_B * T * R_on / abs(1 + s * R_on * (C_L + C_d)) ** 2",
                 "the conducting channel's 4 k T R_on through the output pole"),
        Relation("noise_integrated", "noise", "sigma2_out", "k_B * T / (C_L + C_d)", "kT/C at the output, whatever R_on"),
        Relation("power", "power", "P", "f_b * (C_L + C_d + C_in) * v_dd ** 2 / 4",
                 "random NRZ rises on a quarter of the bits, each drawing (C_L + C_d) V_DD^2 from the supply, and the pre-driver "
                 "charges C_in likewise", "",
                 "The output's crowbar current while both devices conduct is left out; the pre-driver's own drains are its own entry."),
        Relation("swing", "large_signal", "V_swing", "v_dd", "rail to rail: the output swings the supply"),
        Relation("duty_cycle", "mismatch", "sigma_dcd",
                 "log(2) * (C_L + C_d) * R_on * sqrt(2) * a_vt / (sqrt(W * l_ch) * (v_dd - v_th))",
                 "each edge's 50 % delay is ln 2 R_on (C_L + C_d); a triode device's R_on = 1 / (beta (V_DD - V_TH)) moves by "
                 "sigma(V_TH) / (V_DD - V_TH) of itself, the n and p devices independently", "",
                 "The pull-up and pull-down are taken as equal at their nominal sizes; a systematic n-p imbalance adds to this."),
    ),
    limits=(
        Limit("output_node_too_slow", "4 * pi * f_out * tau_d >= 1",
              "the output node alone, its own drains on its own on-resistance, is slower than f_out: no width reaches it"),
        Limit("output_pole_below_bandwidth", "f_out <= B",
              "the output pole at or below the bandwidth: no pre-driver pole makes the two poles' -3 dB reach B"),
        Limit("past_rated_voltage", "v_dd > v_max", "a swing past the devices' rated voltage: a stacked driver is needed"),
    ),
    approximations=(
        "Switch level: a conducting device is its on-resistance (R_on W) / W, the n and p devices of one width W with their figures "
        "averaged so the edges are symmetric; the "
        "transition through both devices conducting is left out.",
        "Two real poles, the pre-driver's and the output's; the pre-driver's own load is the next entry up the chain.",
        "Random NRZ: a quarter of the bits rise, each rising edge drawing C V_DD^2 from the supply (half stored, half lost in R_on).",
    ),
    references=(_RRM_TX_CMOS,),
)


# ------------------------------------------------------------------ the stacked high-swing driver

_SHARE = "min(V_b - v_th, V_sw) / V_sw"
_OWN = "r_sw_w * c_d_per_w * (2 * s_x * k_sw + 2 * (1 + s_x) * (k_sw + k_c))"

#: the circuit model library's entry ``driver.stacked_cmos``; its page: :doc:`/circuits/driver.stacked_cmos`
STACKED_CMOS = CircuitEntry(
    key="driver.stacked_cmos",
    name="Stacked high-swing CMOS driver",
    family="driver",
    status="built",
    implementation=StackedCmosDriver,
    choose="A swing past one core device's rating, from core devices: a switch and a cascode a half, up to twice the rating less a "
           "threshold; for more switches in series than an inverter.",
    summary="A cascode stack: in each half a thin-oxide switch at its rail, driven by its pre-driver over the core supply, and a "
            "thin-oxide cascode between it and the output whose gate sits at a fixed bias, so the output swings past one device's "
            "rating with every device's |V_GS|, |V_GD|, |V_DS| and |V_GB| within it: a ring modulator's driver past the core supply, "
            "up to 2 v_max - v_th. Built as :class:`~linkelf.core.signal.analog.driver_circuit.StackedCmosDriver` (a "
            "cascode), whose closed form these equations are.",
    schematic=draw_stacked_cmos,
    small_signal="Switch level: the conducting half is its switch R_sw (gate at V_g) into the node it shares with its cascode, then "
                 "the cascode R_c (gate at V_b; the pull-up's at V_b,p = V_sw - V_b, drawn so) into the pin. The shared node holds a "
                 "drain and a source junction, C_x = 2 (C_d / W) W, and swings dv = V_b - v_th from its rail, a share s_x = dv / V_sw "
                 "of the output's swing, so it enters the ladder as s_x C_x; the pin holds the two cascodes' drains and the off "
                 "half's shared node at the same share, "
                 "C_out = C_x (1 + s_x); then the load's own ladder behind the pin (its first moment tau_load); the switch's gate "
                 "driven through the pre-driver's last stage, one pole tau_pre. Its first moment, the Elmore time constant, is "
                 "tau_pre + R_sw s_x C_x + (R_sw + R_c)(C_out + C_L) + tau_load; each device's on-resistance at its gate drive is the "
                 "figure's at v_dd times the overdrive's ratio.",
    system_parameters=(
        Quantity("V_sw", r"V_{sw}", "V", "the output swing required, the stack's supply"),
        Quantity("t_e", r"t_e", "s", "the 20 to 80 % edge required at the load's last node, read as its single-pole equivalent "
                 "ln 4 tau_E"),
        Quantity("C_L", r"C_L", "F", "the loading: the load's whole capacitance behind the pin"),
        Quantity("tau_load", r"\tau_{load}", "s", "the loading: the load's own first moment behind the pin, its series resistances "
                 "into the capacitance past them (0 for a lumped load)"),
        Quantity("f_b", r"f_b", "Hz", "the bit rate (its power)"),
    ),
    circuit_parameters=(
        Quantity("W", r"W", "m", "each device's width"),
        Quantity("V_g", r"V_g", "V", "the switches' gate drive, the pre-driver's supply domain (the inputs' swing, not drawn)"),
        Quantity("V_b", r"V_b", "V", "the pull-down cascode's gate bias (the pull-up's V_sw - V_b)"),
        Quantity("R_sw", r"R_{sw}", "ohm", "each switch's on-resistance at V_g"),
        Quantity("R_c", r"R_c", "ohm", "each cascode's on-resistance at V_b, its source at its rail"),
        Quantity("F", r"F", "", "the pre-driver's taper, each stage's load over its input (not drawn)"),
        Quantity("C_0", r"C_0", "F", "the pre-driver chain's first input, from which it tapers (not drawn)"),
    ),
    derived=(
        Quantity("k_sw", r"k_{sw}", "", "the switch's overdrive ratio: its on-resistance at V_g over the figure's at v_dd"),
        Quantity("k_c", r"k_c", "", "the cascode's overdrive ratio: its on-resistance at V_b over the figure's at v_dd"),
        Quantity("s_x", r"s_x", "", "the shared node's swing over the output's, (V_b - v_th) / V_sw"),
        Quantity("V_dev", r"V_{dev}", "V", "the largest voltage across any device's two terminals in either DC state"),
        Quantity("V_lim", r"V_{lim}", "V", "the largest swing a switch and a cascode at a fixed bias hold within the rating"),
        Quantity("tau_pre", r"\tau_{pre}", "s", "the pre-driver's last stage, its devices' own drains and its load of F times its "
                 "input"),
        Quantity("tau_E", r"\tau_E", "s", "the Elmore time constant at the load's last node"),
        Quantity("f_out", r"f_{out}", "Hz", "the output's bandwidth read from tau_E"),
        Quantity("C_in", r"C_{in}", "F", "each switch's gate, the load of its half's pre-driver chain"),
        Quantity("C_x", r"C_x", "F", "the node a switch shares with its cascode: a drain and a source junction"),
        Quantity("C_out", r"C_{out}", "F", "the pin's own capacitance: the two cascodes' drains and the off half's shared node at its "
                 "share"),
        Quantity("sigma2_out", r"\sigma^2_{out}", "V^2", "the output's integrated noise"),
        Quantity("S_0", r"S_0", "V^2/Hz", "the output's noise density at low frequency"),
        Quantity("E_load", r"E_{load}", "J", "the load's charge per bit"),
        Quantity("E_own", r"E_{own}", "J", "the output node's drains' charge per bit"),
        Quantity("E_inner", r"E_{inner}", "J", "the two shared nodes' charge per bit"),
        Quantity("N_pre", r"N_{pre}", "", "each pre-driver chain's stages, tapered by F from C_0, at least one"),
        Quantity("E_pre", r"E_{pre}", "J", "the two pre-driver chains' charge per bit"),
        Quantity("E_crowbar", r"E_{crowbar}", "J", "both halves on during the gate's ramp, per bit (Veendrick's form, an upper estimate)"),
        Quantity("E_b", r"E_b", "J", "the energy per bit, random NRZ"),
        Quantity("P", r"P", "W", "the driver's power, random NRZ"),
        Quantity("sigma_dcd", r"\sigma_{dcd}", "s", "the rms difference of the rising and falling edges' 50 % delays"),
    ),
    device_figures=(
        DeviceUse("r_sw_w", "each device's switching resistance with its gate at v_dd, the mean of V/I while it pulls its node from "
                            "the rail to mid-swing, n and p averaged (not the triode r_on_w)", "every stacked device"),
        DeviceUse("c_d_per_w", "a drain or source junction and overlap at the node's mid-swing voltage", "every stacked device"),
        DeviceUse("c_g_per_w", "each switch's gate at its domain's supply", "every stacked device"),
        DeviceUse("v_dd", "the supply r_sw_w is quoted at, and the switches' gate drive and the cascodes' bias where the rating "
                          "allows", "every stacked device"),
        DeviceUse("v_max", "the rated voltage of the devices' type: the most each may hold across any two terminals",
                  "every stacked device"),
        DeviceUse("v_th", "the devices' threshold magnitude (one figure for n and p): the shared node's off level below the bias",
                  "every stacked device"),
        DeviceUse("a_vt", "the threshold mismatch coefficient of the devices' type", "every stacked device"),
        DeviceUse("l_ch", "the devices' drawn length", "every stacked device"),
    ),
    free_variables=(FreeChoice("V_b", "the cascodes' bias within V_sw - v_max + v_th to v_max: the core supply where that holds "
                                      "it (the class's choice); a higher bias lowers R_c and raises the shared node's swing"),
                    FreeChoice("F", "a lower taper gives a faster gate edge (a smaller tau_pre) for more pre-driver stages and charge")),
    relations=(
        Relation("rating_limit", "system_to_circuit", "V_lim", "2 * v_max - v_th",
                 "the cascode holds its bias as V_GS with its half on and V_sw - V_b + v_th as V_DS with it off, so V_b <= v_max "
                 "and V_b >= V_sw - v_max + v_th", "StackedCmosDriver.largest_swing_v",
                 "More devices at fixed biases hold the same: the output's own device holds the two voltages. A swing past it takes "
                 "a cascode whose gate moves with the output (a dynamic bias), not built."),
        Relation("gate_drive", "system_to_circuit", "V_g", "min(v_dd, v_max)", "the switches' gates over the core supply", "StackedCmosDriver.from_response"),
        Relation("bias", "system_to_circuit", "V_b", "min(max(V_g, V_sw - v_max + v_th, v_th), v_max)",
                 "the core supply where the rating's window holds it, else the window's nearer end",
                 "StackedCmosDriver.from_response"),
        Relation("device_voltage", "large_signal", "V_dev", "max(V_g, V_b, V_sw - V_b + v_th)",
                 "the largest of: a switch's or a cascode's gate over its source with its half on, an off cascode's drain over its "
                 "source (its source no higher than V_b - v_th), an off switch's drain (no higher than V_b)", "StackedCmosDriver.largest_device_v"),
        Relation("overdrive_switch", "system_to_circuit", "k_sw", "(v_dd - v_th) / (V_g - v_th)",
                 "the triode resistance's law: the on-resistance at a gate drive V_g over the figure's at v_dd",
                 "linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio"),
        Relation("overdrive_cascode", "system_to_circuit", "k_c", "(v_dd - v_th) / (V_b - v_th)",
                 "the same law at the cascode's bias, its source at its rail",
                 "linkelf.core.signal.analog.driver_contract.DeviceClass.overdrive_ratio"),
        Relation("inner_share", "large_signal", "s_x", _SHARE,
                 "the shared node swings from its rail to V_b - v_th, where its cascode turns off: its share s_x of the swing",
                 "StackedCmosDriver.inner_nodes"),
        Relation("predriver", "timing", "tau_pre", "r_sw_w * k_sw * (2 * c_d_per_w + 2 * F * c_g_per_w)",
                 "the pre-driver's last stage, whatever its width: its pair's drains and its load, F times its pair's gates", "StackedCmosDriver.tau_pre_s"),
        Relation("width", "system_to_circuit", "W",
                 "r_sw_w * (k_sw + k_c) * C_L / (t_e / log(4) - tau_pre - " + _OWN + " - tau_load)",
                 "the width whose Elmore time constant is the edge's single-pole equivalent t_e / ln 4",
                 "StackedCmosDriver.from_response",
                 "The class's sizing \"closed form\"; its \"exact\" sizing refines the width on the ladder's exact step."),
        Relation("on_resistance", "system_to_circuit", "R_sw", "r_sw_w * k_sw / W", "each switch's on-resistance at its gate drive",
                 "StackedCmosDriver.r_on_ohm"),
        Relation("cascode_resistance", "system_to_circuit", "R_c", "r_sw_w * k_c / W", "each cascode's on-resistance at its bias",
                 "StackedCmosDriver.r_cascode_ohm"),
        Relation("inner_capacitance", "loading", "C_x", "2 * c_d_per_w * W", "the shared node's drain and source", "StackedCmosDriver.inner_nodes"),
        Relation("output_capacitance", "loading", "C_out", "C_x * (1 + s_x)",
                 "the two cascodes' drains and the off half's shared node, which follows the pin over the share s_x of its swing", "StackedCmosDriver.c_out_f"),
        Relation("elmore", "timing", "tau_E", "tau_pre + R_sw * s_x * C_x + (R_sw + R_c) * (C_out + C_L) + tau_load",
                 "the first moment at the load's last node: the pre-driver's pole, the switch on the shared node at its share, the "
                 "switch and the cascode on the pin and the load, and the load's own behind the pin",
                 "StackedCmosDriver.elmore_s"),
        Relation("edge", "circuit_to_system", "t_e", "log(4) * tau_E", "the edge's single-pole equivalent", "StackedCmosDriver.figures",
                 "The class's figure edge_closed_form_s; its exact edges at the junction are beside it."),
        Relation("bandwidth", "circuit_to_system", "f_out", "1 / (2 * pi * tau_E)", "the bandwidth read from the first moment", "",
                 "An all-pole network of real poles has its -3 dB at or above 1 / (2 pi tau_E): there the product of "
                 "(1 + (omega / p_i)^2) is at most 2 since the sum of 1 / p_i is tau_E. Above it by about 9 to 10 % at a 60 fF load, a "
                 "30 ps edge and F = 2 (the pre-driver's pole beside the switches'), for swings from 0.8 to 1.9 V on devices of "
                 "v_max 1.2 V: a safe-side reading."),
        Relation("input_capacitance", "loading", "C_in", "c_g_per_w * W", "each switch's gate, its half's chain's load", "StackedCmosDriver.gate_c_f"),
        Relation("noise_low_frequency", "noise", "S_0", "4 * k_B * T * (R_sw + R_c)", "the switch and the cascode in series below the "
                 "pole"),
        Relation("noise_integrated", "noise", "sigma2_out", "k_B * T / (C_L + C_out)",
                 "kT/C of the output node: in an RC network of grounded capacitors a node's variance is k T over its own capacitance", "",
                 "On a lumped load. Behind a series resistance (a ring's junction) the class gives the last node's k T / C_j."),
        Relation("energy_load", "power", "E_load", "C_L * V_sw ** 2 / 4", "the load's charge on a quarter of the bits",
                 "StackedCmosDriver.energy_j_per_bit"),
        Relation("energy_own", "power", "E_own", "C_x * V_sw ** 2 / 4", "the pin's two drains on a quarter of the bits",
                 "StackedCmosDriver.energy_j_per_bit"),
        Relation("energy_inner", "power", "E_inner", "C_x * s_x * V_sw ** 2 / 2",
                 "the two shared nodes, each charged by its swing s_x V_sw from the top rail on a rising transition (the pull-up's "
                 "through its switch, the pull-down's through its cascode from the pin), C dV V each on a quarter of the bits",
                 "StackedCmosDriver.energy_j_per_bit"),
        Relation("predriver_stages", "system_to_circuit", "N_pre", "max(1, ceil(log(max(C_in / C_0, 1)) / log(F)))",
                 "the stages from C_0 to C_in at a taper F",
                 "StackedCmosDriver.predriver_stages"),
        Relation("energy_predriver", "power", "E_pre",
                 "C_in * (1 - F ** (-N_pre)) / (1 - 1 / F) * (1 + c_d_per_w / (c_g_per_w * F)) * (V_g ** 2 + V_g * V_sw) / 4",
                 "the two chains' gates and drains, each stage F times smaller, on a quarter of the bits: the pull-down's from its own "
                 "supply V_g, the pull-up's, over V_sw - V_g to V_sw, from the top rail", "StackedCmosDriver.energy_j_per_bit"),
        Relation("energy_crowbar", "power", "E_crowbar",
                 "V_sw / V_g * 2.75 * tau_pre * max(V_g - 2 * v_th, 0) ** 3 / (48 * R_sw * (V_g - v_th))",
                 "both halves on while the gate ramps through 2.2 tau_pre / 0.8 (Veendrick), square-law switches, their current "
                 "from the top rail: an upper estimate", "StackedCmosDriver.energy_j_per_bit"),
        Relation("energy", "power", "E_b", "E_load + E_own + E_inner + E_pre + E_crowbar", "the energy per bit", "StackedCmosDriver.energy_j_per_bit"),
        Relation("power", "power", "P", "f_b * E_b", "the power at the bit rate, random NRZ"),
        Relation("duty_cycle", "mismatch", "sigma_dcd",
                 "log(2) * sqrt(2) * a_vt / sqrt(W * l_ch) * sqrt((R_sw * (s_x * C_x + C_out + C_L) / (V_g - v_th)) ** 2 "
                 "+ (R_c * (C_out + C_L) / (V_b - v_th)) ** 2)",
                 "each device's on-resistance moving by sigma(V_TH) over its own overdrive, independently, each through the "
                 "capacitance after it (its Elmore weight), the two halves independent",
                 "StackedCmosDriver.skew_random_sigma_s"),
    ),
    limits=(
        Limit("swing_past_rating", "V_sw > 2 * v_max - v_th",
              "no fixed bias holds every device within its rating: the output's cascode would hold more than v_max", "StackedCmosDriver.from_response"),
        Limit("stack_too_slow", "t_e / log(4) - tau_pre - " + _OWN + " - tau_load <= 0",
              "the pre-driver, the stack's own nodes and the load's own RC alone are slower than the edge: no width reaches it", "StackedCmosDriver.from_response"),
    ),
    approximations=(
        "Switch level: the conducting half's switch and cascode each on at its gate drive (the overdrive's ratio); the shared node "
        "a drain and a source junction, 2 C_d; the pin its two drains.",
        "The shared node swings from its rail to V_b - v_th (an off cascode's source rises until it holds its threshold), so it "
        "enters the ladder at that share of the output's swing; leakage may take it to V_b, which the rating's check takes as its "
        "worst. The off half's shared node follows the pin over the first s_x of its travel, taken as a capacitance s_x C_x at the pin "
        "over the whole edge.",
        "The edge is read from the Elmore time constant, the ladder's first moment (exact), as a single pole's: ln 4 tau_E. On a "
        "load that holds a line the first moment leaves its inductance out and is safe-side.",
    ),
    findings=(
        "A chain of n devices in series in each half, each gated over its own supply domain of V_sw / n, holds no such swing: with a "
        "half on every node sits at its rail, so the k-th device's gate stands k V_sw / n above its source, past the rating for "
        "k >= 2 (1.33 V on 0.88 V devices at 2 V). This circuit is a cascode: a fixed bias holds the swing to 2 v_max - v_th; the "
        "micro-ring design's 2.0 Vpp across its junction is the push-pull's with cascode sides.",
        "An inner node's energy is its C dV V from the top rail: (j V / n)^2 from the rail gives about half of it.",
        "A width with no overdrive ratio, no pre-driver pole and a lumped load reads 70 % low on the micro-ring design's 3D "
        "crossing, with R_on 24 % low, and a power of the output node's alone 50 % low. This entry is the class's closed form, "
        "checked against it to the last bits.",
    ),
    references=(_RRM_TX_HIGH, _LI_2014),
)


# ------------------------------------------------------------------ the source-series-terminated segmented driver

_SHUNT_RELATIONS = {
    "elmore": Relation("elmore", "timing", "tau_E",
                       "C_L * par(R_t, (R_on + R_s) / N_seg) + 3 * N_seg * c_d_per_w * W * par(R_on / N_seg, R_s / N_seg + R_t)",
                       "the first moment to the pad: each capacitance times the resistance it sees, three switches' drains a segment"),
    "input_capacitance": Relation("input_capacitance", "loading", "C_in", "3 * N_seg * c_g_per_w * W",
                                  "every segment's three switches' gates, an output"),
    "ffe_current": Relation("ffe_current", "power", "I_s", "V_drv / (2 * R_t) * abs(s_o) * (1 - abs(s_o) / 2)",
                            "the supply's current: the driving share of the segments from V_drv through the shunt and the line in parallel",
                            "ShuntBranchDriver.current_a"),
}

#: the circuit model library's entry ``driver.sst_segmented``; its page: :doc:`/circuits/driver.sst_segmented`
SST_SEGMENTED = CircuitEntry(
    key="driver.sst_segmented",
    name="Source-series-terminated segmented driver",
    family="driver",
    status="built",
    implementation=SegmentedVoltageDriver,
    choose="The conventional voltage-mode driver: each output is matched on its own, in common mode as well, and its current grows "
           "as the taps cancel more of the swing.",
    summary="A voltage-mode driver: in each half N_seg segments in parallel, each an inverter from a regulated supply V_drv and a "
            "series resistor R_s, together matching the line R_t. Matched, the receiver sees half the supply; its static current is a "
            "quarter of a current-mode driver's for the same swing. Segments carry an FFE's taps.",
    schematic=draw_sst_segmented,
    small_signal="Each half: the segments in parallel are R_on / N_seg and R_s / N_seg in series from V_drv (or ground) to the pad, the "
                 "drains, each segment's pull-up's and pull-down's, 2 N_seg (C_d / W) W between them, the pad's C_L, then the line R_t into the far end's R_t (a differential "
                 "termination 2 R_t). Switch level; the resistors' and channels' noise 4 k T R.",
    system_parameters=(
        Quantity("V_sig", r"V_{sig}", "V", "the differential amplitude at the receiver (+-V_sig, half the peak-to-peak)"),
        Quantity("R_t", r"R_t", "ohm", "the loading: each half's line impedance and termination"),
        Quantity("C_L", r"C_L", "F", "the loading: each pad's capacitance"),
        Quantity("N_seg", r"N_{seg}", "", "the segments in each half (an FFE's resolution)"),
        Quantity("B", r"B", "Hz", "the bandwidth required, read as 1 / (2 pi tau_E)"),
    ),
    circuit_parameters=(
        Quantity("V_drv", r"V_{drv}", "V", "the segments' regulated supply"),
        Quantity("R_on", r"R_{on}", "ohm", "each segment's switch on-resistance"),
        Quantity("R_s", r"R_s", "ohm", "each segment's series resistor"),
        Quantity("W", r"W", "m", "each segment's switch width"),
    ),
    derived=(
        Quantity("x_s", r"x_s", "", "the series resistor's share of a segment's resistance, R_s / (R_on + R_s)"),
        Quantity("R_out", r"R_{out}", "ohm", "each half's output resistance"),
        Quantity("tau_E", r"\tau_E", "s", "the Elmore time constant from the supply to the pad"),
        Quantity("f_out", r"f_{out}", "Hz", "the bandwidth read from tau_E"),
        Quantity("I_sig", r"I_{sig}", "A", "the static current through the line and its terminations"),
        Quantity("s_o", r"s", "", "the output over its swing with an FFE's weights, sum_k c_k a_(n-k), from -1 to 1"),
        Quantity("I_s", r"I(s)", "A", "the supply's current at that output"),
        Quantity("P", r"P", "W", "the static power from the supply the regulator runs from"),
        Quantity("S_rx", r"S_{rx}", "V^2/Hz", "the driver's resistances' noise at the receiver's differential input, below the pole"),
        Quantity("C_in", r"C_{in}", "F", "all the segments' gates, the pre-drivers' load"),
        Quantity("sigma_rout", r"\sigma_{R_{out}}", "ohm", "the rms spread of each half's output resistance from its switches' "
                                                         "threshold mismatch"),
    ),
    device_figures=(
        DeviceUse("r_on_w", "the segment's switches in triode near V_DS = 0, gates driven to the core supply v_dd, n and p "
                  "averaged", "segment switches"),
        DeviceUse("c_d_per_w", "the switches' drain junction and overlap at mid-swing", "segment switches"),
        DeviceUse("c_g_per_w", "the switches' gates at the regulated supply", "segment switches"),
        DeviceUse("v_dd", "the supply the regulator for V_drv runs from", ""),
        DeviceUse("v_max", "the rated voltage of the switches' type", "segment switches"),
        DeviceUse("v_th", "the switches' threshold magnitude (one figure for n and p)", "segment switches"),
        DeviceUse("a_vt", "the threshold mismatch coefficient of the switches' type", "segment switches"),
        DeviceUse("l_ch", "the switches' drawn length", "segment switches"),
    ),
    free_variables=(FreeChoice("x_s", "a larger resistor share makes the output resistance hold over process and voltage and its "
                                        "linearity better, and needs wider switches (more gate and drain capacitance)"),),
    relations=(
        Relation("supply", "system_to_circuit", "V_drv", "2 * V_sig", "matched (R_out = R_t), the receiver sees V_drv / 2"),
        Relation("switch_resistance", "system_to_circuit", "R_on", "(1 - x_s) * N_seg * R_t",
                 "each segment's switch, its share of N_seg R_t"),
        Relation("series_resistance", "system_to_circuit", "R_s", "x_s * N_seg * R_t", "each segment's resistor"),
        Relation("width", "system_to_circuit", "W", "r_on_w / R_on", "each segment's switch width"),
        Relation("output_resistance", "loading", "R_out", "(R_on + R_s) / N_seg", "the segments in parallel: the line's back-termination"),
        Relation("swing", "circuit_to_system", "V_sig", "V_drv * R_t / (R_out + R_t)",
                 "the receiver's differential amplitude: V_drv across 2 R_out + 2 R_t, 2 R_t at the receiver"),
        Relation("elmore", "timing", "tau_E",
                 "C_L * par(R_t, (R_on + R_s) / N_seg) + 2 * N_seg * c_d_per_w * W * par(R_on / N_seg, R_s / N_seg + R_t)",
                 "the first moment from the supply to the pad: each capacitance times the resistance it sees, the drains' through "
                 "R_on / N_seg on one side and R_s / N_seg + R_t on the other"),
        Relation("bandwidth", "circuit_to_system", "f_out", "1 / (2 * pi * tau_E)", "the bandwidth read from the first moment"),
        Relation("current", "power", "I_sig", "V_drv / (2 * (R_out + R_t))", "one half high and one low: V_drv across the loop"),
        Relation("power", "power", "P", "v_dd * I_sig", "the static current drawn through the regulator from V_DD", "",
                 "Matched, P = V_DD V_sig / (2 R_t), a quarter of a current-mode driver's 2 V_DD V_sig / R_t. The pre-drivers' "
                 "C V^2 f power is left out (the class counts its gates'); with an FFE splitting the segments the current is ffe_current's."),
        Relation("ffe_current", "power", "I_s", "V_drv / R_t * (1 / 2 - s_o ** 2 / 4)",
                 "the supply's current with the segments split between an FFE's taps: a share (1 + s_o) / 2 of one output's conductance up and "
                 "the rest down, the other output the reverse; the segments that fight draw through each other",
                 "SegmentedVoltageDriver.current_a"),
        Relation("noise", "noise", "S_rx", "8 * k_B * T * R_out * (R_t / (R_out + R_t)) ** 2",
                 "each half's R_out (its channels and resistors, 4 k T R) through the divider to the receiver, two halves"),
        Relation("input_capacitance", "loading", "C_in", "2 * N_seg * c_g_per_w * W", "every segment's two switches' gates, an output"),
        Relation("termination_spread", "mismatch", "sigma_rout",
                 "R_out * (1 - x_s) * a_vt / (sqrt(N_seg * W * l_ch) * (v_dd - v_th))",
                 "each segment's switch R_on, a share 1 - x_s of the segment, moves by sigma(V_TH) / (V_DD - V_TH) of itself; N_seg "
                 "independent segments in parallel average it by 1 / sqrt(N_seg)",
                 "", "The series resistors taken as matched (their own spread, trimmed in practice, is not in it)."),
    ),
    limits=(
        Limit("pad_too_slow", "2 * pi * B * (R_t * C_L / 2 + r_on_w * c_d_per_w * (1 + x_s)) >= 1",
              "matched, tau_E = R_t C_L / 2 + tau_d (1 + x_s), tau_d = (R_on W) (C_d / W), for any N_seg and width: at or past 1 / (2 pi B) no segmentation "
              "reaches B"),
        Limit("supply_too_low", "2 * V_sig > v_dd", "the regulated supply 2 V_sig above the supply it is regulated from"),
        Limit("past_rated_voltage", "2 * V_sig > v_max", "the switches would hold more than their rated voltage"),
        Limit("share_out_of_range", "(x_s < 0) or (x_s >= 1)", "the resistor's share of a segment lies in [0, 1): a switch needs "
              "some on-resistance"),
    ),
    approximations=(
        "Switch level: R_on and R_s in series per segment, segments in parallel.",
        "The line is its impedance R_t (a lossless matched line seen from the pad); the far end a differential 2 R_t, R_t per half.",
        "The bandwidth is read from the first moment; two real poles lie behind it.",
    ),
    findings=(
        "The entry first counted one drain and one gate a segment; a segment is an inverter, whose two drains hang on its node and whose two "
        "gates its pre-driver drives, as the CMOS inverter's entry has them. Corrected with the class: the devices' part of the time constant "
        "and the gates' load are twice what they read.",
    ),
    references=(_THESIS_PEVM, _PALERMO_LINKS, _JUNG, _FORGHANI),
)


# ------------------------------------------------------------------ the current-mode driver

#: the circuit model library's entry ``driver.shunt_branch``; its page: :doc:`/circuits/driver.shunt_branch`
SHUNT_BRANCH = dataclasses.replace(
    SST_SEGMENTED,
    key="driver.shunt_branch",
    name="Shunt-branch segmented driver",
    implementation=ShuntBranchDriver,
    choose="The least signalling power at any de-emphasis, by more the stronger it is, since its current falls with the output; for a "
           "third switch per segment to drive and an output matched in differential mode only.",
    summary="A voltage-mode driver for an FFE: the segments whose taps cancel leave both rails and shunt the two outputs instead, so the "
            "output resistance still matches the line and the current falls with the output, where the conventional segmented driver's "
            "rises. A third switch a segment loads the output and the pre-drivers.",
    schematic=draw_shunt_branch,
    small_signal="Each half: a share abs(s) of the N_seg segments from its rail, the rest from the shunt's middle, which is a virtual ground; "
                 "every segment R_on and R_s in series whichever switch conducts, so R_out is R_t at every output. Three switches' drains, "
                 "3 N_seg (C_d / W) W, between R_on and R_s; the pad's C_L, the line and the far end as the segmented driver's.",
    relations=tuple(_SHUNT_RELATIONS.get(x.key, x) for x in SST_SEGMENTED.relations if x.key not in ("current", "power"))
    + (Relation("power", "power", "P", "v_dd * I_s", "the static current drawn through the regulator from V_DD", "", "The mean over the data, "
                "with the logic and the gates, is the class's power_w."),),
    limits=(Limit("pad_too_slow", "2 * pi * B * (R_t * C_L / 2 + 3 * r_on_w * c_d_per_w * (1 + x_s) / 2) >= 1",
                  "matched, tau_E = R_t C_L / 2 + 3 tau_d (1 + x_s) / 2 for any N_seg and width: at or past 1 / (2 pi B) no segmentation "
                  "reaches B"),) + SST_SEGMENTED.limits[1:],
    derived=tuple(q for q in SST_SEGMENTED.derived if q.name != "I_sig"),
    findings=(),
    references=(_THESIS_PEVM, _PALERMO_LINKS),
)


#: the circuit model library's entry ``driver.current_mode``; its page: :doc:`/circuits/driver.current_mode`
CURRENT_MODE = CircuitEntry(
    key="driver.current_mode",
    name="Current-mode (CML) driver",
    family="driver",
    status="built",
    implementation=CurrentModeFfeDriver,
    choose="A supply current that does not move with the data or the taps; for the most signalling power of the three and a swing "
           "that a low supply limits. What drives its pairs' gates is not in its power figures; their load is given.",
    summary="A differential pair steering its tail current I_T between two back-termination resistors R_D into the line: swing and "
            "impedance set apart (the current and the resistors), at four times a matched voltage-mode driver's static power.",
    schematic=draw_current_mode,
    small_signal="Steered: the conducting device is a cascode on the ideal tail, so the tail's whole current, and its noise, reach its "
                 "side; each output is R_D in parallel with the line's R_t, on C_L and the pair's own drain C_dd = rho_dd g_m / w_T. "
                 "Around balance each device's g_m = I_T / V*.",
    system_parameters=(
        Quantity("V_sig", r"V_{sig}", "V", "the differential amplitude at the receiver (+-V_sig)"),
        Quantity("R_t", r"R_t", "ohm", "the loading: each half's line impedance and far-end termination"),
        Quantity("C_L", r"C_L", "F", "the loading: each pad's capacitance"),
        Quantity("B", r"B", "Hz", "the output's bandwidth required"),
    ),
    circuit_parameters=(
        Quantity("R_D", r"R_D", "ohm", "each back-termination resistor"),
        Quantity("I_T", r"I_T", "A", "the tail current"),
        Quantity("g_m", r"g_m", "S", "each device's transconductance at balance"),
        Quantity("g_mt", r"g_{m,t}", "S", "the tail source's transconductance (its channel noise); 0 for an ideal tail (not drawn)"),
    ),
    derived=(
        Quantity("C_dd", r"C_{dd}", "F", "each output's own drain capacitance"),
        Quantity("f_out", r"f_{out}", "Hz", "the output's pole"),
        Quantity("P", r"P", "W", "the static power"),
        Quantity("V_in_min", r"V_{in,min}", "V", "the differential input that steers the whole tail (square-law devices)"),
        Quantity("C_in", r"C_{in}", "F", "each gate's load on the pre-driver, at balance"),
        Quantity("S_rx", r"S_{rx}", "V^2/Hz", "the driver's own noise at the receiver's differential input, steered, below the pole"),
        Quantity("W", r"W", "m", "each device's width"),
        Quantity("sigma_os", r"\sigma_{os}", "V", "the pair's input-referred rms offset: the input at which the tail splits evenly"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the pair's V* and channel length", "the pair"),
        DeviceUse("rho_dd", "at the pair's V*, its drain at the output's mid level", "the pair"),
        DeviceUse("rho_gd", "at the pair's V*, its drain at the output's mid level", "the pair"),
        DeviceUse("gamma_n", "the tail device's white drain-current noise in saturation", "the tail"),
        DeviceUse("v_star", "the pair's bias at balance, I_T / g_m", "the pair"),
        DeviceUse("v_dd", "the driver's supply", ""),
        DeviceUse("g_m_per_w", "at the pair's V* and channel length", "the pair"),
        DeviceUse("a_vt", "the threshold mismatch coefficient of the pair's device type", "the pair"),
        DeviceUse("l_ch", "the pair's drawn length", "the pair"),
    ),
    free_variables=(FreeChoice("v_star", "a larger V* means smaller devices (less drain capacitance, a faster output) and a larger "
                                           "input swing from the pre-driver to steer the tail"),),
    relations=(
        Relation("back_termination", "system_to_circuit", "R_D", "R_t", "each R_D matches the line"),
        Relation("tail_current", "system_to_circuit", "I_T", "V_sig * (R_D + R_t) / (R_D * R_t)",
                 "the tail into R_D || R_t gives V_sig"),
        Relation("transconductance", "system_to_circuit", "g_m", "I_T / v_star", "each device at balance, I_T / 2 each"),
        Relation("drain_capacitance", "loading", "C_dd", "rho_dd * g_m / omega_T", "each output's own drain"),
        Relation("swing", "circuit_to_system", "V_sig", "I_T * par(R_D, R_t)", "the steered tail in R_D || R_t"),
        Relation("output_pole", "circuit_to_system", "f_out", "1 / (2 * pi * par(R_D, R_t) * (C_L + C_dd))", "the output node's pole"),
        Relation("input_swing", "large_signal", "V_in_min", "sqrt(2) * v_star", "the input that steers the whole tail into one device"),
        Relation("input_capacitance", "loading", "C_in", "(1 - rho_gd + rho_gd * (1 + g_m * par(R_D, R_t))) * g_m / omega_T",
                 "C_gs and the Miller-multiplied C_gd at balance"),
        Relation("power", "power", "P", "I_T * v_dd", "the tail from the supply: matched, 2 V_DD V_sig / R_t"),
        Relation("noise", "noise", "S_rx", "(8 * k_B * T / R_D + 4 * k_B * T * gamma_n * g_mt) * par(R_D, R_t) ** 2",
                 "the two R_D's 4 k T / R_D and the tail's channel noise, steered into one side, through R_D || R_t"),
        Relation("width", "system_to_circuit", "W", "g_m / g_m_per_w", "each device's width"),
        Relation("offset", "mismatch", "sigma_os", "sqrt(2) * a_vt / sqrt(W * l_ch)",
                 "the pair's two thresholds, independent: the input that splits the tail evenly moves by their difference", "",
                 "Near full steering an offset moves the crossing time of the output, a duty-cycle error of about sigma_os over "
                 "the input's slew rate."),
    ),
    limits=(
        Limit("output_too_slow", "pi * B * R_t * (C_L + 2 * rho_dd * V_sig / (R_t * v_star * omega_T)) >= 1",
              "matched, the output's R_t / 2 on C_L and the pair's own drains is slower than B"),
    ),
    approximations=(
        "Back-terminated (R_D = R_t) and fully steered: the conducting device a cascode on an ideal tail, r_o infinite.",
        "The pair's drain capacitance at its bias; the steered device's moves a little with its current.",
    ),
    findings=(
        "The driver notes this entry started from gave the noise as 4 k T / R_D + 4 k T gamma_n g_m: that is the pair at balance. "
        "Steered, as the data holds it nearly all the time, the conducting device's own channel noise does not reach its drain (it is "
        "a cascode on the tail's infinite impedance); the tail's noise 4 k T gamma_n g_m,t does, checked against the nodal solve.",
    ),
    references=(_THESIS, _PALERMO_LINKS),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (CMOS_INVERTER, STACKED_CMOS, SST_SEGMENTED, SHUNT_BRANCH, CURRENT_MODE)
