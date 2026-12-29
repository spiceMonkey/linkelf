"""The circuit model library's photodiode entries: a PIN diode's equivalent circuit, the carriers' transit and the output
circuit C_PD, R_sh and R_PD into a load, built in :mod:`linkelf.core.signal.optical.photodetector`; and the surface-illuminated diode
whose layers and diameter give that circuit its values, built in :mod:`linkelf.core.signal.optical.pin_photodiode`. Their equations
are derived here and checked against an independent solve and against the functions.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.optical.photodetector import UNIFORM_TRANSIT_F3DB_TAU, transit_for_total_bandwidth
from linkelf.core.signal.optical.pin_photodiode import SurfacePin

__all__ = ["ENTRIES", "PIN_EQUIVALENT_CIRCUIT", "SURFACE_PIN", "draw_pin_equivalent_circuit", "draw_surface_pin"]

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


def draw_surface_pin(sd):
    """The surface-illuminated diode as its circuit: the photocurrent the absorber gives, through the carriers' transit, C_j of its
    disc across it, R_s in series to the terminals."""
    d = _draw.drawing(sd)
    _draw.wire(sd, d, (0, 0), (3.2, 0))
    _draw.wire(sd, d, (0, -2.4), (6.4, -2.4))
    for x, kind, label in ((0.0, "SourceI", "$\\mathcal{R}(d) \\times P_{opt} \\times H_{tr}(s)$"), (3.2, "Capacitor", "$C_j$")):
        _draw.dot(sd, d, (x, 0))
        _draw.dot(sd, d, (x, -2.4))
        low, high = (x, -2.4), (x, 0)
        ends = (low, high) if kind == "SourceI" else (high, low)
        _draw.two(sd, d, kind, *ends, label, loc="bottom")
    _draw.two(sd, d, "Resistor", (3.2, 0), (5.4, 0), "$R_s$")
    _draw.ground(sd, d, (3.2, -2.4))
    _draw.port(sd, d, (6.4, 0), "$v_{out}$", loc="right")
    _draw.wire(sd, d, (5.4, 0), (6.4, 0))
    return d


_FULL = "(eta * (1 - R_surf) * q_e * wavelength / (h_P * c_0))"
_A, _E, _H = "alpha * d_abs", "(s * d_abs / v_e)", "(s * d_abs / v_h)"

#: the circuit model library's entry ``photodiode.surface_pin``; its page: :doc:`/circuits/photodiode.surface_pin`
SURFACE_PIN = CircuitEntry(
    key="photodiode.surface_pin",
    name="Surface-illuminated PIN photodiode, from its layers",
    family="photodiode",
    status="built",
    implementation=SurfacePin,
    summary="A PIN diode lit through its face: its absorber's thickness and its diameter give the photocurrent's source, its transit "
            "response and its capacitance. A thicker absorber takes more light and adds less capacitance, and its carriers take longer.",
    schematic=draw_surface_pin,
    small_signal="A current source R P H_tr(s) across C_j, R_s in series to the terminals; H_tr the current two drifting carriers "
                 "induce, each photon's electron and hole born where the light is absorbed. Noise: the photocurrent's and the dark "
                 "current's shot noise 2 q I, inside the diode.",
    system_parameters=(
        Quantity("R_resp", r"\mathcal{R}", "A/W", "the responsivity asked for"),
        Quantity("D_s", r"D_s", "m", "the spot's 1/e^2 diameter on the diode"),
        Quantity("kappa", r"\kappa", "", "the share of a Gaussian spot the disc catches"),
        Quantity("P_opt", r"P_{opt}", "W", "the mean optical power received"),
        Quantity("wavelength", r"\lambda", "m", "the light's wavelength"),
    ),
    circuit_parameters=(
        Quantity("d_abs", r"d", "m", "the absorber's thickness, the depleted layer's (no spacers here; the class takes them; not drawn)"),
        Quantity("D_j", r"D", "m", "the junction's diameter (not drawn)"),
        Quantity("alpha", r"\alpha", "1/m", "the absorber's absorption (not drawn)"),
        Quantity("eps_i", r"\varepsilon", "F/m", "the absorber's permittivity (not drawn)"),
        Quantity("v_e", r"v_e", "m/s", "the electrons' saturated velocity (not drawn)"),
        Quantity("v_h", r"v_h", "m/s", "the holes' saturated velocity (not drawn)"),
        Quantity("R_surf", r"R_{surf}", "", "the lit surface's reflectance (not drawn)"),
        Quantity("eta", r"\eta", "", "the carriers collected per photon absorbed (not drawn)"),
        Quantity("R_ser", r"R_s", "ohm", "the series resistance"),
        Quantity("J_dark", r"J_{dark}", "A/m^2", "the dark current per area (not drawn)"),
        Quantity("N_i", r"N", "1/m^3", "the undoped layer's residual doping (not drawn)"),
        Quantity("V_r", r"V_R", "V", "the reverse bias and the junction's own voltage (not drawn)"),
    ),
    derived=(
        Quantity("R_of_d", r"\mathcal{R}(d)", "A/W", "the responsivity a thickness gives"),
        Quantity("C_j", r"C_j", "F", "the junction's capacitance, its edge left out"),
        Quantity("H_tr", r"H_{tr}(s)", "", "the transit response, the light entering from the n side, one pass"),
        Quantity("Z_out", r"Z_{out}(s)", "ohm", "the diode's output impedance at its terminals"),
        Quantity("S_shot", r"S_{shot}", "A^2/Hz", "the photocurrent's and the dark current's shot noise"),
    ),
    free_variables=(FreeChoice("d_abs", "more light and less capacitance against a longer transit"),
                    FreeChoice("D_j", "a larger spot and looser alignment against more capacitance and dark current")),
    relations=(
        Relation("thickness_from_responsivity", "system_to_circuit", "d_abs", f"-log(1 - R_resp / {_FULL}) / alpha",
                 "the absorber one pass of the light needs", "SurfacePin.responsivity_a_per_w"),
        Relation("diameter_from_spot", "system_to_circuit", "D_j", "D_s * sqrt(-log(1 - kappa) / 2)", "the disc that catches the spot", "SurfacePin.from_response"),
        Relation("responsivity", "circuit_to_system", "R_of_d", f"{_FULL} * (1 - exp(-{_A}))", "one pass through the absorber", "SurfacePin.responsivity_a_per_w"),
        Relation("transit", "circuit_to_system", "H_tr",
                 f"(1 - {_A} / (1 - exp(-{_A})) * (1 - exp(-{_A} - {_E})) / ({_A} + {_E})) / {_E}"
                 f" + (1 - exp(-{_H}) * {_A} / (1 - exp(-{_A})) * (1 - exp({_H} - {_A})) / ({_A} - {_H})) / {_H}",
                 "electrons cross the depth they were born at, holes the rest", "SurfacePin.transit",
                 "Each term is (v / (s d)) times 1 less the transform of its carriers' arrival times; it loses digits to cancellation at low "
                 "frequency, where the class takes a series."),
        Relation("junction_capacitance", "circuit_to_system", "C_j", "eps_i * pi * D_j ** 2 / (4 * d_abs)", "the plate over the depleted layer",
                 "SurfacePin.junction_capacitance_f", "The class adds the disc's edge, a few per cent to a third."),
        Relation("output_impedance", "loading", "Z_out", "R_ser + 1 / (s * C_j)", "what a load or a TIA's pin sees", "linkelf.core.signal.optical.photodetector.photodiode_output_impedance"),
        Relation("shot_noise", "noise", "S_shot", "2 * q_e * (R_resp * P_opt + J_dark * pi * D_j ** 2 / 4)", "the junction's current's shot noise",
                 "linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz"),
    ),
    limits=(
        Limit("responsivity_above_every_photon", f"R_resp >= {_FULL}", "no thickness gives more than one carrier per photon that enters", "SurfacePin.responsivity_a_per_w"),
        Limit("not_depleted", "V_r < q_e * N_i * d_abs ** 2 / (2 * eps_i)",
              "the bias does not deplete the absorber: light absorbed outside the field arrives by diffusion, which has no such response", "SurfacePin.transit"),
    ),
    approximations=(
        "Saturated velocities across the whole layer: a mean field above the one they are quoted from, 54 kV/cm for holes in InGaAs and 100 for GaAs.",
        "One pass of the light and no spacer in the equations here; the class takes a reflecting far contact and depleted spacers.",
        "No screening of the field by the photocurrent, no carriers trapped at the layers' interfaces, no resonance.",
    ),
    references=(Reference("J. E. Bowers, C. A. Burrus, \"Ultrawide-band long-wavelength p-i-n photodetectors\", J. Lightwave Technol. 5(10), 1339 (1987)",
                          "the bandwidth and efficiency of a surface-illuminated diode; the abstract alone was read, the equations are derived here"),
                Reference("M. Gokkavas et al., IEEE Photon. Technol. Lett. 13(12), 1349 (2001)", "a device with its layers printed, against its diameter")),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (PIN_EQUIVALENT_CIRCUIT, SURFACE_PIN)
