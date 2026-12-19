"""The circuit model library's photodiode entry: a PIN diode's equivalent circuit, the carriers' transit and the output
circuit C_PD, R_sh and R_PD into a load, built in :mod:`linkelf.core.signal.optical.photodetector`, its equations derived here and
checked against an independent nodal solve and against the functions. The diode's device topology (its capacitance and transit from
its layers) is a later entry.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.optical.photodetector import UNIFORM_TRANSIT_F3DB_TAU, transit_for_total_bandwidth

__all__ = ["ENTRIES", "PIN_EQUIVALENT_CIRCUIT", "draw_pin_equivalent_circuit"]

_RC_SHARE = "(R_sh + R_PD + R_L) / (R_sh + (R_PD + R_L) * (1 + s * R_sh * C_PD))"


def draw_pin_equivalent_circuit(sd):
    """The PIN diode's equivalent circuit: the photocurrent through its transit term, C_PD and R_sh across it, R_PD in series, into
    the load R_L."""
    d = _draw.drawing(sd)
    _draw.wire(sd, d, (0, 0), (4.4, 0))
    _draw.wire(sd, d, (0, -2.4), (7.4, -2.4))
    for x, kind, label in ((0.0, "SourceI", "$i_{ph} H_{tr}$"), (1.8, "Capacitor", "$C_{PD}$"), (3.4, "Resistor", "$R_{sh}$")):
        _draw.dot(sd, d, (x, 0))
        _draw.dot(sd, d, (x, -2.4))
        _draw.two(sd, d, kind, (x, -2.4) if kind == "SourceI" else (x, 0), (x, 0) if kind == "SourceI" else (x, -2.4), label,
                  loc="bottom")
    _draw.two(sd, d, "Resistor", (4.4, 0), (6.4, 0), "$R_{PD}$")
    _draw.wire(sd, d, (6.4, 0), (7.4, 0))
    _draw.dot(sd, d, (7.4, 0))
    _draw.two(sd, d, "Resistor", (7.4, 0), (7.4, -2.4), "$R_L$", loc="bottom")
    _draw.dot(sd, d, (7.4, -2.4))
    _draw.ground(sd, d, (3.4, -2.4))
    _draw.port(sd, d, (8.4, 0), "$v_{out}$", loc="right")
    _draw.wire(sd, d, (7.4, 0), (8.4, 0))
    return d


#: the circuit model library's entry ``photodiode.pin_equivalent_circuit``; its page: :doc:`/circuits/photodiode.pin_equivalent_circuit`
PIN_EQUIVALENT_CIRCUIT = CircuitEntry(
    key="photodiode.pin_equivalent_circuit",
    name="PIN photodiode, equivalent circuit",
    family="photodiode",
    status="built",
    implementation=transit_for_total_bandwidth,
    summary="A PIN diode as a current source, its photocurrent R P shaped by the carriers' transit, in parallel with its junction "
            "capacitance C_PD and shunt resistance R_sh, with its series resistance R_PD to its terminals. From a data sheet's total "
            "bandwidth into its stated load, the transit term follows exactly.",
    schematic=draw_pin_equivalent_circuit,
    small_signal="A current source i_ph H_tr(s) across Y_sh = 1 / R_sh + s C_PD, R_PD in series to the terminals; into a resistive "
                 "load R_L the share of the photocurrent the load takes is Z_sh / (Z_sh + R_PD + R_L). Noise: the photocurrent's and "
                 "the dark current's shot noise 2 q I, inside the diode, and R_sh's and R_PD's thermal noise, a current 4 k T "
                 "Re(1 / Z_out) at the terminals.",
    system_parameters=(
        Quantity("BW", r"BW", "Hz", "the whole diode's -3 dB bandwidth into the load it was stated into, RC and transit together"),
        Quantity("R_L", r"R_L", "ohm", "the loading: the load the bandwidth was stated into (50 ohm on a data sheet)"),
        Quantity("P_opt", r"P_{opt}", "W", "the mean optical power received"),
        Quantity("wavelength", r"\lambda", "m", "the light's wavelength"),
    ),
    circuit_parameters=(
        Quantity("C_PD", r"C_{PD}", "F", "the junction's capacitance"),
        Quantity("R_sh", r"R_{sh}", "ohm", "the shunt resistance across the junction"),
        Quantity("R_PD", r"R_{PD}", "ohm", "the series resistance (contacts, undepleted layers)"),
        Quantity("f_t", r"f_t", "Hz", "the transit term's -3 dB frequency, as one pole (not drawn: in H_tr)"),
        Quantity("tau", r"\tau", "s", "the carriers' transit time across the intrinsic layer (not drawn: in H_tr)"),
        Quantity("eta", r"\eta", "", "the quantum efficiency (not drawn)"),
        Quantity("R_resp", r"\mathcal{R}", "A/W", "the responsivity (not drawn)"),
        Quantity("I_dark", r"I_{dark}", "A", "the dark current (not drawn)"),
    ),
    derived=(
        Quantity("g_rc", r"|H_{RC}(BW)|", "", "the output circuit's magnitude at the stated bandwidth, 1 at DC"),
        Quantity("H_rc", r"H_{RC}(s)", "", "the share of the photocurrent the load takes, 1 at DC"),
        Quantity("H_tr", r"H_{tr}(s)", "", "the transit term as one pole"),
        Quantity("H_tr_u", r"H_{tr,u}(s)", "", "the transit term for uniform generation and one saturated velocity"),
        Quantity("f_t_tau", r"f_{t,\tau}", "Hz", "the pole matched to the uniform form's mean delay tau / 3"),
        Quantity("f3_u", r"f_{3,u}", "Hz", "the uniform form's -3 dB frequency"),
        Quantity("Z_out", r"Z_{out}(s)", "ohm", "the diode's output impedance at its terminals"),
        Quantity("S_shot", r"S_{shot}", "A^2/Hz", "the photocurrent's and the dark current's shot noise"),
        Quantity("S_th", r"S_{th}", "A^2/Hz", "R_sh's and R_PD's thermal noise as a current at the terminals"),
    ),
    free_variables=(FreeChoice("R_L", "the load a bandwidth is stated into: the same diode reads a lower bandwidth into more load, so "
                                 "the transit term is solved for the load the figure was measured with, then used into the TIA's pin"),),
    relations=(
        Relation("rc_at_bandwidth", "system_to_circuit", "g_rc", "abs(" + _RC_SHARE.replace("s * R_sh", "2 * pi * j * BW * R_sh") + ")",
                 "the output circuit's magnitude at the stated bandwidth",
                 "rc_response"),
        Relation("transit_from_total", "system_to_circuit", "f_t", "BW / sqrt(2 * g_rc ** 2 - 1)",
                 "the transit pole that, with the output circuit, puts the whole at -3 dB at BW: |H_tr(BW)| = 1 / (sqrt(2) g_rc)", "transit_for_total_bandwidth",
                 "The pole form; the uniform form's tau the function solves by bisection, its magnitude monotonic in f tau."),
        Relation("responsivity", "system_to_circuit", "R_resp", "eta * q_e * wavelength / (h_P * c_0)", "electrons per photon, in A/W", "quantum_responsivity_a_per_w"),
        Relation("rc_share", "circuit_to_system", "H_rc", _RC_SHARE, "the share of the photocurrent the load takes, normalized at DC", "rc_response"),
        Relation("transit_pole", "circuit_to_system", "H_tr", "1 / (1 + s / (2 * pi * f_t))", "the transit term as one pole", "transit_response"),
        Relation("transit_uniform", "circuit_to_system", "H_tr_u", "2 * (s * tau - 1 + exp(-s * tau)) / (s * tau) ** 2",
                 "uniform generation, both carriers at one velocity: a current falling linearly to 0 over tau", "transit_response"),
        Relation("transit_pole_from_time", "circuit_to_system", "f_t_tau", "3 / (2 * pi * tau)",
                 "the pole with the uniform form's mean delay, tau / 3",
                 "transit_response"),
        Relation("uniform_bandwidth", "circuit_to_system", "f3_u", repr(UNIFORM_TRANSIT_F3DB_TAU) + " / tau",
                 "the uniform form's -3 dB frequency (the number solved once, |H_tr,u| = 1 / sqrt(2))", "transit_bandwidth_hz"),
        Relation("output_impedance", "loading", "Z_out", "R_PD + 1 / (1 / R_sh + s * C_PD)", "what a load or a TIA's pin sees", "photodiode_output_impedance"),
        Relation("shot_noise", "noise", "S_shot", "2 * q_e * (R_resp * P_opt + I_dark)", "the junction's current's shot noise",
                 "linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz",
                 "Inside the diode: it passes the transit term and the output circuit as the signal does."),
        Relation("thermal_noise", "noise", "S_th", "4 * k_B * T * real(1 / (R_PD + 1 / (1 / R_sh + s * C_PD)))",
                 "R_sh's and R_PD's thermal noise as a current into the terminals' node (Twiss's theorem)", "linkelf.core.noise.devices.tia_pin_noise",
                 "Counted at the TIA's pin with the source's temperature (front_end_temperature_k), off by default."),
    ),
    limits=(
        Limit("output_circuit_slower_than_the_total", "2 * g_rc ** 2 <= 1",
              "the output circuit alone is at or below -3 dB at the stated bandwidth: no transit term meets it", "transit_for_total_bandwidth"),
    ),
    approximations=(
        "The transit term as one pole or the uniform form; the photocurrent's spatial profile is not modelled.",
        "C_PD, R_sh and R_PD constant (bias-independent).",
        "The uniform form as written loses digits to cancellation where f tau is below about 1e-2 (u - 1 + exp(-u) near u^2 / 2); "
        "the function takes a series there.",
    ),
    references=(Reference("S. Palermo, \"Photodetectors\", ECEN 689 Optical Interconnects Circuits and Systems, lecture 3, Texas A&M "
                          "University", "slide 11: the equivalent circuit; the transit time and the RC limit", "palermo_l3_689"),
                Reference("ECEN 720/721 lecture 3, \"Photodetectors\", Texas A&M University", "the PIN diode's bandwidth and noise",
                          "ecen721_lecture3_ee721_photodetectors")),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (PIN_EQUIVALENT_CIRCUIT,)
