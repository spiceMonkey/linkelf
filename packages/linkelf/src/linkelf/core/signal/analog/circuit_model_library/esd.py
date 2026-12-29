"""The circuit model library's ESD networks: the four topologies of
:mod:`~linkelf.core.signal.analog.esd_circuit`, each built and implemented by its class (:class:`~linkelf.core.signal.analog.esd_circuit.LumpedEsd`,
:class:`~linkelf.core.signal.analog.esd_circuit.SeriesPeakingEsd`, :class:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd`,
:class:`~linkelf.core.signal.analog.esd_circuit.DistributedEsd`), their equations checked against independent nodal solves and against
the classes.

Each network is one leg's: port 1 the pad's side, port 2 the core's terminal, R the resistance it is designed against at port 2. A
current into the pad (a photodiode's, or a driver's seen from the line) is the drive the responses are read for.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.esd_circuit import BridgedTCoilEsd, DistributedEsd, LumpedEsd, SeriesPeakingEsd

__all__ = ["ENTRIES", "LUMPED", "SERIES_PEAKING", "BRIDGED_T_COIL", "DISTRIBUTED", "draw_lumped", "draw_series_peaking",
           "draw_bridged_t_coil", "draw_distributed"]


_GALAL = Reference("S. Galal and B. Razavi, \"Broadband ESD protection circuits in CMOS technology\", IEEE JSSC 38(12), 2003",
                   "Section III, Equations (2) to (4) and (8): the T-coil's design and its centre tap's response")
_RAZAVI_TCOIL = Reference("B. Razavi, \"The bridged T-coil\", IEEE Solid-State Circuits Magazine, Fall 2015",
                          "the T-coil's constant input resistance, its coupling and bridge from the damping")
_KLEVELAND = Reference("B. Kleveland et al., \"Distributed ESD protection for high-speed integrated circuits\", IEEE EDL 21(8), 2000",
                       "the clamp split along a line of sections, each section's image impedance R")

_CLAMP_NOTES = ("The clamp a linear capacitance, off (the networks are small-signal); its series resistance, its nonlinearity and its "
                "conduction not modelled.")


def _loading(core: bool = True) -> tuple:
    out = (Quantity("C_esd", r"C_{ESD}", "F", "the loading: the clamp's capacitance its protection needs"),
           Quantity("C_pad", r"C_{pad}", "F", "the loading: the pad's own capacitance, at port 1"))
    if core:
        out += (Quantity("C_core", r"C_{core}", "F", "the loading: the core's own capacitance at port 2, held by the core"),)
    return out + (Quantity("R", r"R", "ohm", "the resistance the network is designed against, at port 2"),)


def _shunt(sd, d, x, label, *, y=0.0, kind="Capacitor"):
    """A shunt element of ``kind`` from (x, y) to ground, its top dotted."""
    _draw.dot(sd, d, (x, y))
    _draw.two(sd, d, kind, (x, y), (x, y - 2.0), label, loc="bottom")
    _draw.ground(sd, d, (x, y - 2.0))


def _far_end(sd, d, x0, *, core: bool = True):
    """Port 2: R and (``core``) the core's capacitance to ground, from ``x0``."""
    x = x0
    if core:
        _draw.wire(sd, d, (x, 0.0), (x + 1.4, 0.0))
        x += 1.4
        _shunt(sd, d, x, "$C_{core}$")
    _draw.wire(sd, d, (x, 0.0), (x + 1.4, 0.0))
    _shunt(sd, d, x + 1.4, "$R$", kind="Resistor")


def _pad(sd, d):
    """Port 1: the current into the pad, the pad's capacitance."""
    _draw.port(sd, d, (0.0, 0.0), "$i_{in}$")
    _draw.wire(sd, d, (0.0, 0.0), (1.4, 0.0))
    _shunt(sd, d, 1.4, "$C_{pad}$")


def draw_lumped(sd):
    """The clamp and the pad at the pad's node, the core and R at the far end of a plain wire."""
    d = _draw.drawing(sd)
    _pad(sd, d)
    _draw.wire(sd, d, (1.4, 0.0), (2.8, 0.0))
    _shunt(sd, d, 2.8, "$C_{ESD}$")
    _far_end(sd, d, 2.8)
    return d


def draw_series_peaking(sd):
    """The clamp and the pad at the pad's node, a coil L in series to the core's terminal, R there."""
    d = _draw.drawing(sd)
    _pad(sd, d)
    _draw.wire(sd, d, (1.4, 0.0), (2.8, 0.0))
    _shunt(sd, d, 2.8, "$C_{ESD}$")
    _draw.two(sd, d, "Inductor2", (2.8, 0.0), (5.2, 0.0), "$L$")
    _far_end(sd, d, 5.2)
    return d


def draw_bridged_t_coil(sd):
    """Coupled coils L1 and L2 from the pad (A) to the core's terminal (B), the clamp at their centre tap, C_B from A to B."""
    d = _draw.drawing(sd)
    _pad(sd, d)
    a, x, b = (2.8, 0.0), (5.2, 0.0), (7.6, 0.0)
    _draw.wire(sd, d, (1.4, 0.0), a)
    _draw.two(sd, d, "Inductor2", a, x, "$L_1$")
    _draw.two(sd, d, "Inductor2", x, b, "$L_2$")
    _shunt(sd, d, x[0], "$C_{ESD}$")
    _draw.text(sd, d, (x[0], 1.0), "$k$")
    _draw.dot(sd, d, a)
    _draw.wire(sd, d, a, (a[0], 2.0))
    _draw.two(sd, d, "Capacitor", (a[0], 2.0), (b[0], 2.0), "$C_B$")
    _draw.wire(sd, d, (b[0], 2.0), b)
    _draw.dot(sd, d, b)
    _far_end(sd, d, b[0])
    return d


def draw_distributed(sd):
    """The clamp split into N sections along a line of coils, each a coil L_n then c_n to ground."""
    d = _draw.drawing(sd)
    _pad(sd, d)
    x = 1.4
    for _ in range(2):
        _draw.two(sd, d, "Inductor2", (x, 0.0), (x + 2.4, 0.0), "$L_n$")
        x += 2.4
        _shunt(sd, d, x, "$C_n$")
    _draw.text(sd, d, (2.6 + 1.2, 1.2), "$N$")
    _far_end(sd, d, x, core=False)
    return d


_COIL_Q = DeviceUse("q_ind", "the coil as drawn (its width, turns and metal), at the frequency f_Q (inf: lossless)", "the coils")
_F_Q = Quantity("f_Q", r"f_Q", "Hz", "the frequency the coils' Q is stated at (not drawn)")
_ZETA = Quantity("zeta", r"\zeta", "", "the response's damping, the second-order response's from the pad to the termination")
_SHAPE = Quantity("x_z", r"x(\zeta)", "", "a second-order low pass's -3 dB frequency over its natural frequency")
_X_Z = "sqrt(1 - 2 * zeta ** 2 + sqrt((1 - 2 * zeta ** 2) ** 2 + 1))"


# ------------------------------------------------------------------ the clamp alone

#: the circuit model library's entry ``esd.lumped``; its page: :doc:`/circuits/esd.lumped`
LUMPED = CircuitEntry(
    key="esd.lumped",
    name="Lumped clamp",
    family="esd",
    status="built",
    implementation=LumpedEsd,
    choose="The protection alone, with nothing to hide its capacitance: the reference the others are measured against.",
    summary="The clamp and the pad as one capacitance at the pad's node, no coil: nothing to design. The reference the other "
            "topologies' bandwidth extensions are read against, the pad's own pole with R.",
    schematic=draw_lumped,
    small_signal="A shunt capacitance C_A = C_ESD + C_pad on the leg, port 1 and port 2 one node; with R and the core's capacitance at "
                 "port 2 the pad's node sees a single pole.",
    system_parameters=_loading(),
    circuit_parameters=(Quantity("C_A", r"C_A", "F", "the clamp and the pad as one capacitance (not drawn: C_ESD and C_pad)"),),
    derived=(
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth of the current into R"),
        Quantity("BWX", r"BWX", "", "the bandwidth over the clamp's own, 1 / (2 pi R C_A)"),
        Quantity("Z_in", r"Z_{in}(s)", "ohm", "the pad's input impedance with R and the core's capacitance at port 2"),
        Quantity("S_n", r"S_n", "A^2/Hz", "the network's own noise current at the pad"),
    ),
    relations=(
        Relation("shunt", "system_to_circuit", "C_A", "C_esd + C_pad", "the clamp and the pad together", "LumpedEsd.c_f"),
        Relation("bandwidth", "circuit_to_system", "f_3dB", "1 / (2 * pi * R * (C_A + C_core))",
                 "one pole: the whole node's capacitance with R"),
        Relation("extension", "circuit_to_system", "BWX", "1", "no extension: the reference the others are read against", "LumpedEsd.bandwidth_extension"),
        Relation("input_impedance", "loading", "Z_in", "1 / (1 / R + s * (C_A + C_core))", "the node's impedance",
                 "LumpedEsd.input_impedance"),
        Relation("noise", "noise", "S_n", "0", "a lossless capacitance adds no noise: its two-port's real part is 0"),
    ),
    limits=(
        Limit("no_termination", "R <= 0", "the network is designed against a termination above 0"),
        Limit("negative_capacitance", "min(C_esd, C_pad, C_core) < 0", "a capacitance of the specification is 0 or more"),
    ),
    approximations=(_CLAMP_NOTES, "The pad's node one node: the wire between the pad and the core no length."),
    references=(_GALAL,),
)


# ------------------------------------------------------------------ the series coil

#: the circuit model library's entry ``esd.series_peaking``; its page: :doc:`/circuits/esd.series_peaking`
SERIES_PEAKING = CircuitEntry(
    key="esd.series_peaking",
    name="Series coil",
    family="esd",
    status="built",
    implementation=SeriesPeakingEsd,
    choose="One coil a side, between the pad and the core: about 1.4 times the bare clamp's bandwidth from a current source; from a "
           "matched source it helps where the core holds capacitance too. The match is not restored.",
    summary="The clamp and the pad at the pad's node, a coil in series to the core's terminal: with a current into the pad and R at "
            "the far end, a second-order response of damping zeta, its L = R^2 C_A / (4 zeta^2). Its bandwidth is 2 zeta x(zeta) "
            "times the clamp's own: 1.36 at zeta = sqrt(3) / 2, 1.41 at 1 / sqrt(2).",
    schematic=draw_series_peaking,
    small_signal="C_A = C_ESD + C_pad from the pad's node to ground, the coil L with its loss R_s = 2 pi f_Q L / Q from there to port 2, "
                 "R (and the core's capacitance) at port 2. The current into R over the current into the pad is "
                 "1 / (1 + s (R + R_s) C_A + s^2 L C_A) with the core's capacitance 0.",
    system_parameters=_loading() + (_ZETA,),
    circuit_parameters=(Quantity("L", r"L", "H", "the series coil"), _F_Q,
                        Quantity("R_s", r"R_s", "ohm", "the coil's loss resistance, in series with it (not drawn)")),
    derived=(
        Quantity("C_A", r"C_A", "F", "the pad's node's capacitance, the clamp's and the pad's"),
        _SHAPE,
        Quantity("BWX", r"BWX", "", "the bandwidth over the clamp's own, 1 / (2 pi R C_A)"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth of the current into R, lossless, the core's capacitance 0"),
        Quantity("H", r"H(s)", "A/A", "the current into R over the current into the pad, the core's capacitance 0"),
        Quantity("Z_L", r"Z_L(s)", "ohm", "port 2's termination, R with the core's capacitance beside it"),
        Quantity("Z_in", r"Z_{in}(s)", "ohm", "the pad's input impedance"),
        Quantity("S_coil", r"S_{coil}", "V^2/Hz", "the coil's loss's noise, a voltage in series with it"),
    ),
    device_figures=(_COIL_Q,),
    free_variables=(FreeChoice("zeta", "a lower damping, a larger L: more bandwidth, more peaking and group-delay ripple (0.35 to "
                                         "1.2 by default, L from 0.17 to 2 times R^2 C_A)"),),
    relations=(
        Relation("pad_node", "system_to_circuit", "C_A", "C_esd + C_pad", "the capacitance the coil peaks", "SeriesPeakingEsd.c_a_f"),
        Relation("coil_from_response", "system_to_circuit", "L", "R ** 2 * C_A / (4 * zeta ** 2)",
                 "the damping zeta = (R / 2) sqrt(C_A / L) read the other way",
                 "SeriesPeakingEsd.from_response"),
        Relation("coil_loss", "system_to_circuit", "R_s", "2 * pi * f_Q * L / q_ind", "the coil's loss from its Q at f_Q, held at every "
                 "frequency", "_coil_r"),
        Relation("transfer", "circuit_to_system", "H", "1 / (1 + s * (R + R_s) * C_A + s ** 2 * L * C_A)",
                 "the current into R: C_A's share of the pad's current through the coil",
                 "SeriesPeakingEsd.abcd"),
        Relation("damping", "circuit_to_system", "zeta", "R / 2 * sqrt(C_A / L)", "the response's damping, lossless"),
        Relation("shape", "circuit_to_system", "x_z", _X_Z, "the second-order low pass's -3 dB point over its natural frequency", "low_pass_bandwidth_ratio"),
        Relation("extension", "circuit_to_system", "BWX", "2 * zeta * x_z", "its natural frequency 2 zeta times the clamp's own pole", "SeriesPeakingEsd.bandwidth_extension"),
        Relation("bandwidth", "circuit_to_system", "f_3dB", "BWX / (2 * pi * R * C_A)", "the -3 dB bandwidth"),
        Relation("termination", "loading", "Z_L", "1 / (1 / R + s * C_core)", "what port 2 ends in"),
        Relation("input_impedance", "loading", "Z_in", "1 / (s * C_A + 1 / (R_s + s * L + Z_L))", "what the pad presents", "SeriesPeakingEsd.input_impedance"),
        Relation("noise_coil", "noise", "S_coil", "4 * k_B * T * R_s",
                 "the coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss)"),
    ),
    limits=(
        Limit("damping_not_positive", "zeta <= 0", "a series coil's damping is above 0 and finite"),
        Limit("nothing_to_peak", "C_A <= 0", "a series coil peaks the capacitance at the pad's node: it is above 0"),
        Limit("no_termination", "R <= 0", "the network is designed against a termination above 0"),
    ),
    approximations=(_CLAMP_NOTES, "The coil's loss a constant resistance, its value at f_Q; its own capacitance and self-resonance, "
                                  "and skin effect, left out.",
                    "The design's response read with the core's capacitance 0; the core's own capacitance at port 2 adds a pole the "
                    "design does not hold."),
    references=(_GALAL,),
)


# ------------------------------------------------------------------ the bridged T-coil

#: the circuit model library's entry ``esd.bridged_t_coil``; its page: :doc:`/circuits/esd.bridged_t_coil`
BRIDGED_T_COIL = CircuitEntry(
    key="esd.bridged_t_coil",
    name="Bridged T-coil",
    family="esd",
    status="built",
    implementation=BridgedTCoilEsd,
    choose="The usual choice where the clamp is most of the capacitance: 2.7 times its bandwidth at the clamp, and a match at every frequency with "
           "ideal coils and nothing at the pad or the core. Capacitance there takes from both; it needs a coupled coil.",
    summary="Two coupled coils L1 and L2 from the pad (A) to the core's terminal (B), the clamp at their centre tap (X), a bridging "
            "capacitance C_B from A to B. With C_L = C_ESD + C_core at X and R at B, the input impedance at A is R at every frequency "
            "when L1 = L2 = (C_L R^2 / 4)(1 + 1 / (4 zeta^2)), k = (4 zeta^2 - 1) / (4 zeta^2 + 1) and C_B = C_L / (16 zeta^2). Its "
            "bandwidth is 4 zeta x(zeta) times the clamp's own: 2.72 at zeta = sqrt(3) / 2 (k = 1/2, a uniform group delay).",
    schematic=draw_bridged_t_coil,
    small_signal="The coupled coils as their equivalent T: L1 + M from A, L2 + M from B and -M in the centre branch with C_X to ground "
                 "(M = k sqrt(L1 L2), the coils aiding from A to B), each coil's loss R_s in series with it; C_B from A to B; C_pad at "
                 "A. The centre tap's voltage over the current into A is R / ((R C_L)^2 s^2 / (16 zeta^2) + R C_L s / 2 + 1).",
    system_parameters=_loading() + (_ZETA,),
    circuit_parameters=(Quantity("L_1", r"L_1", "H", "the coil from the pad to the centre tap"),
                        Quantity("L_2", r"L_2", "H", "the coil from the centre tap to the core's terminal"),
                        Quantity("k_m", r"k", "", "the coils' coupling"),
                        Quantity("C_B", r"C_B", "F", "the bridging capacitance from A to B"),
                        _F_Q,
                        Quantity("R_s", r"R_s", "ohm", "each coil's loss resistance, in series with it (not drawn)")),
    derived=(
        Quantity("C_L", r"C_L", "F", "the capacitance the closed form compensates, at the centre tap"),
        Quantity("M", r"M", "H", "the mutual inductance"),
        Quantity("L_tot", r"L_{tot}", "H", "the whole inductance from A to B, L1 + L2 + 2 M"),
        _SHAPE,
        Quantity("BWX", r"BWX", "", "the bandwidth over the clamp's own, 1 / (2 pi R C_L)"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the -3 dB bandwidth of the centre tap's voltage"),
        Quantity("Z_X", r"Z_X(s)", "ohm", "the centre tap's voltage over the current into the pad"),
        Quantity("Z_in", r"Z_{in}(s)", "ohm", "the pad's input impedance, with C_L at the centre tap and R at B"),
        Quantity("S_coil", r"S_{coil}", "V^2/Hz", "each coil's loss's noise, a voltage in series with it"),
    ),
    device_figures=(_COIL_Q,),
    free_variables=(
        FreeChoice("zeta", "the damping sets k and C_B: k from 0.18 to 0.6 by default (Galal and Razavi's range); 1/2 at a uniform "
                             "group delay"),
        FreeChoice("C_L", "the capacitance it compensates, the clamp alone up to the clamp with the core's: a design against an "
                            "amplifier's input picks it with R for the least noise"),
        FreeChoice("R", "the resistance it is designed against, a quarter to four times the termination"),
    ),
    relations=(
        Relation("compensated", "system_to_circuit", "C_L", "C_esd + C_core", "the capacitance at the centre tap the design holds", "BridgedTCoilEsd.c_design_f"),
        Relation("coil_one", "system_to_circuit", "L_1", "C_L * R ** 2 / 4 * (1 + 1 / (4 * zeta ** 2))", "each coil",
                 "BridgedTCoilEsd.from_response"),
        Relation("coil_two", "system_to_circuit", "L_2", "L_1", "the coils equal: a symmetric T-coil", "BridgedTCoilEsd.from_response"),
        Relation("coupling", "system_to_circuit", "k_m", "(4 * zeta ** 2 - 1) / (4 * zeta ** 2 + 1)", "the coupling",
                 "BridgedTCoilEsd.from_response"),
        Relation("bridge", "system_to_circuit", "C_B", "C_L / (16 * zeta ** 2)", "the bridge",
                 "BridgedTCoilEsd.from_response"),
        Relation("coil_loss", "system_to_circuit", "R_s", "2 * pi * f_Q * L_1 / q_ind", "each coil's loss from its Q at f_Q", "_coil_r"),
        Relation("mutual", "circuit_to_system", "M", "k_m * sqrt(L_1 * L_2)", "the mutual inductance", "BridgedTCoilEsd.m_h"),
        Relation("total", "circuit_to_system", "L_tot", "L_1 + L_2 + 2 * M", "the whole inductance: R^2 C_L at the design"),
        Relation("centre_tap", "circuit_to_system", "Z_X", "R / ((R * C_L) ** 2 * s ** 2 / (16 * zeta ** 2) + R * C_L * s / 2 + 1)",
                 "the design's response at the centre tap",
                 "BridgedTCoilEsd.centre_tap_transfer"),
        Relation("shape", "circuit_to_system", "x_z", _X_Z, "the second-order low pass's -3 dB point over its natural frequency", "low_pass_bandwidth_ratio"),
        Relation("extension", "circuit_to_system", "BWX", "4 * zeta * x_z", "its natural frequency 4 zeta times the clamp's own pole", "BridgedTCoilEsd.bandwidth_extension"),
        Relation("bandwidth", "circuit_to_system", "f_3dB", "BWX / (2 * pi * R * C_L)", "the -3 dB bandwidth at the centre tap"),
        Relation("input_impedance", "loading", "Z_in", "R", "R at every frequency, lossless, with the whole C_L at the centre tap", "BridgedTCoilEsd.input_impedance",
                 "With the core's capacitance at B beside R instead of at the centre tap, Z_in departs from R (the class's notes)."),
        Relation("noise_coil", "noise", "S_coil", "4 * k_B * T * R_s",
                 "each coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss)"),
    ),
    limits=(
        Limit("coupling_not_positive", "zeta <= 1 / 2",
              "the coupling (4 zeta^2 - 1) / (4 zeta^2 + 1) is above 0 only for a damping above 1/2: coupled coils that oppose give no "
              "constant resistance"),
        Limit("nothing_to_compensate", "C_L <= 0", "a T-coil compensates the capacitance at its centre tap: it is above 0"),
        Limit("no_termination", "R <= 0", "the network is designed against a termination above 0"),
    ),
    approximations=(_CLAMP_NOTES,
                    "The coils' loss a constant resistance each, its value at f_Q; equal resistances leave the midband signal at the "
                    "centre tap unchanged with a source of R (Galal and Razavi). The coils' capacitance between turns taken in C_B.",
                    "The pad's capacitance at A not compensated (an asymmetric T-coil that absorbs it has no closed form)."),
    findings=("The closed form puts the whole C_L at the centre tap; the class's network holds the clamp alone at X and leaves the core "
              "its own capacitance, which a link places at port 2, where Z_in departs from R (the class's notes).",),
    references=(_GALAL, _RAZAVI_TCOIL),
)


# ------------------------------------------------------------------ the distributed clamp

#: the circuit model library's entry ``esd.distributed``; its page: :doc:`/circuits/esd.distributed`
DISTRIBUTED = CircuitEntry(
    key="esd.distributed",
    name="Distributed clamp",
    family="esd",
    status="built",
    implementation=DistributedEsd,
    choose="The clamp split along a line: a match over a stated band without a coupled coil; for several "
           "inductors.",
    summary="The clamp split into N equal parts along a line of N series coils, each section a coil L_n then c_n = C_ESD / N to "
            "ground, the pad at the start; L_n = R^2 c_n, so each section's image impedance is R at low frequency. Its delay is "
            "R C_ESD and its Bragg frequency N / (pi R C_ESD).",
    schematic=draw_distributed,
    small_signal="C_pad at port 1, then N sections of a series coil L_n (its loss R_s in series) and a shunt c_n, R at port 2. The "
                 "line's image impedance at the middle of a coil (its T-section's) is sqrt(L_n / c_n) sqrt(1 - (f / f_B)^2).",
    system_parameters=_loading(core=False) + (Quantity("N", r"N", "", "the number of sections"),),
    circuit_parameters=(Quantity("L_n", r"L_n", "H", "each section's coil"), Quantity("C_n", r"C_n", "F", "each section's part of the clamp"),
                        _F_Q, Quantity("R_s", r"R_s", "ohm", "each coil's loss resistance, in series with it (not drawn)")),
    derived=(
        Quantity("f_B", r"f_B", "Hz", "the sections' cutoff, the Bragg frequency"),
        Quantity("t_d", r"t_d", "s", "the line's delay"),
        Quantity("Z_img", r"Z_{img}(f)", "ohm", "the line's image impedance at the middle of a coil"),
        Quantity("S_coil", r"S_{coil}", "V^2/Hz", "each coil's loss's noise, a voltage in series with it"),
    ),
    device_figures=(_COIL_Q,),
    free_variables=(FreeChoice("N", "more sections, a higher Bragg frequency for the same delay (2 to 8 by default)"),
                    FreeChoice("R", "the resistance it is designed against, a quarter to four times the termination")),
    relations=(
        Relation("split", "system_to_circuit", "C_n", "C_esd / N", "the clamp split evenly", "DistributedEsd.c_section_f"),
        Relation("coil", "system_to_circuit", "L_n", "R ** 2 * C_n", "each section's image impedance R at low frequency",
                 "DistributedEsd.from_response"),
        Relation("coil_loss", "system_to_circuit", "R_s", "2 * pi * f_Q * L_n / q_ind", "each coil's loss from its Q at f_Q", "_coil_r"),
        Relation("bragg", "circuit_to_system", "f_B", "1 / (pi * sqrt(L_n * C_n))", "where the line's image impedance falls to 0",
                 "DistributedEsd.bragg_hz"),
        Relation("delay", "circuit_to_system", "t_d", "N * sqrt(L_n * C_n)", "the line's low-frequency delay",
                 "DistributedEsd.delay_s"),
        Relation("image", "loading", "Z_img", "sqrt(L_n / C_n) * sqrt(1 - (f / f_B) ** 2)",
                 "the line's image impedance at the middle of a coil (its T-section's): R at low frequency, 0 at f_B"),
        Relation("noise_coil", "noise", "S_coil", "4 * k_B * T * R_s",
                 "each coil's loss, a thermal voltage in series with it: at port 2 with port 1 open, 4 k T Re Z_22 (Twiss)"),
    ),
    limits=(
        Limit("no_sections", "N < 1", "a distributed clamp has a whole number of sections, 1 or more"),
        Limit("nothing_to_split", "C_esd <= 0", "a distributed clamp splits the clamp's capacitance: it is above 0"),
        Limit("no_termination", "R <= 0", "the network is designed against a termination above 0"),
    ),
    approximations=(_CLAMP_NOTES, "The coils' loss a constant resistance each, its value at f_Q; their mutual coupling and capacitance "
                                  "left out.",
                    "The line ends in R, not in its image impedance: its input impedance ripples about R towards f_B."),
    references=(_KLEVELAND,),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (LUMPED, SERIES_PEAKING, BRIDGED_T_COIL, DISTRIBUTED)
