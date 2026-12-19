"""The circuit model library's modulator-port entry: a lumped junction (a ring's or a short modulator's depletion junction)
with its series resistance and a termination across the port, driven through the driver's source resistance. The junction's
impedance and response are built in :mod:`linkelf.core.signal.optical.electrodes`; the termination's design from a bandwidth, the
drive's gain and the junction's noise are derived here, each checked against an independent nodal solve.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.optical.electrodes import junction_impedance

__all__ = ["ENTRIES", "LUMPED_JUNCTION", "draw_lumped_junction"]



def draw_lumped_junction(sd):
    """The driver's source and resistance into the port, the termination R_T across it, the junction's R_s and C_j."""
    d = _draw.drawing(sd)
    _draw.two(sd, d, "SourceV", (0, -2.4), (0, 0), "$v_s$")
    _draw.two(sd, d, "Resistor", (0, 0), (2.4, 0), "$R_{drv}$")
    _draw.dot(sd, d, (2.4, 0))
    _draw.wire(sd, d, (2.4, 0), (4.4, 0))
    _draw.two(sd, d, "Resistor", (2.4, 0), (2.4, -2.4), "$R_T$", loc="bottom")
    _draw.dot(sd, d, (4.4, 0))
    _draw.two(sd, d, "Resistor", (4.4, 0), (4.4, -1.2), "$R_s$", loc="bottom")
    _draw.two(sd, d, "Capacitor", (4.4, -1.2), (4.4, -2.4), "$C_j$", loc="bottom")
    _draw.wire(sd, d, (0, -2.4), (4.4, -2.4))
    _draw.dot(sd, d, (2.4, -2.4))
    _draw.ground(sd, d, (2.4, -2.4))
    _draw.port(sd, d, (5.4, -1.2), "$v_j$", loc="right")
    _draw.wire(sd, d, (4.4, -1.2), (5.4, -1.2))
    return d


#: the circuit model library's entry ``modulator.lumped_junction``; its page: :doc:`/circuits/modulator.lumped_junction`
LUMPED_JUNCTION = CircuitEntry(
    key="modulator.lumped_junction",
    name="Lumped modulator junction, terminated",
    family="modulator",
    status="built",
    implementation=junction_impedance,
    summary="A lumped depletion junction, C_j behind its series resistance R_s, at a port with a termination R_T across it, driven "
            "by a source of resistance R_drv. The junction's voltage follows the drive with one pole at 1 / (2 pi C_j (R_s + R_drv || "
            "R_T)): the termination speeds it and costs swing.",
    schematic=draw_lumped_junction,
    small_signal="Linear: the junction's capacitance at its bias, R_s in series, R_T across the port, the driver a voltage behind "
                 "R_drv. The junction's voltage v_j is the voltage across C_j.",
    system_parameters=(
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the junction voltage's -3 dB bandwidth from the driver"),
        Quantity("R_drv", r"R_{drv}", "ohm", "the loading: the driver's source resistance"),
        Quantity("V_pp", r"V_{pp}", "V", "the port's peak-to-peak swing"),
    ),
    circuit_parameters=(
        Quantity("R_s", r"R_s", "ohm", "the junction's series resistance"),
        Quantity("C_j", r"C_j", "F", "the junction's capacitance at its bias"),
        Quantity("R_T", r"R_T", "ohm", "the termination across the port; infinite for none"),
    ),
    derived=(
        Quantity("R_par", r"R_{\parallel}", "ohm", "R_drv parallel R_T, what the junction sees beside R_s"),
        Quantity("Z_port", r"Z_{port}(s)", "ohm", "the port's impedance"),
        Quantity("H_j", r"H_j(s)", "V/V", "the junction's voltage per port voltage"),
        Quantity("H_drive", r"H_{drv}(s)", "V/V", "the junction's voltage per source voltage"),
        Quantity("k_dc", r"k_{DC}", "V/V", "the drive's DC gain, R_T / (R_T + R_drv)"),
        Quantity("f_j", r"f_j", "Hz", "the junction's own corner, 1 / (2 pi R_s C_j)"),
        Quantity("S_vj", r"S_{v_j}", "V^2/Hz", "the resistors' thermal noise across the junction"),
        Quantity("P_T", r"P_T", "W", "the termination's power for a DC-free two-level drive"),
    ),
    free_variables=(FreeChoice("R_T", "the bandwidth against the swing: a smaller termination speeds the junction and takes the "
                                 "drive's DC gain to R_T / (R_T + R_drv)"),),
    relations=(
        Relation("parallel_from_bandwidth", "system_to_circuit", "R_par", "1 / (2 * pi * f_3dB * C_j) - R_s",
                 "the resistance the junction must see beside R_s for the bandwidth"),
        Relation("termination_from_bandwidth", "system_to_circuit", "R_T", "R_par * R_drv / (R_drv - R_par)",
                 "the termination that makes R_drv || R_T that resistance"),
        Relation("port_impedance", "loading", "Z_port", "par(R_T, R_s + 1 / (s * C_j))", "what the driver sees", "junction_impedance"),
        Relation("junction_response", "circuit_to_system", "H_j", "1 / (1 + s * R_s * C_j)", "the junction's voltage per port voltage", "junction_response"),
        Relation("junction_corner", "circuit_to_system", "f_j", "1 / (2 * pi * R_s * C_j)", "its corner", "junction_response"),
        Relation("drive_response", "circuit_to_system", "H_drive",
                 "1 / ((1 + R_drv / R_T) * (1 + s * C_j * (R_s + par(R_T, R_drv))))",
                 "the junction's voltage per source voltage: one pole"),
        Relation("drive_gain", "circuit_to_system", "k_dc", "1 / (1 + R_drv / R_T)", "its DC gain, R_T / (R_T + R_drv)"),
        Relation("drive_bandwidth", "circuit_to_system", "f_3dB", "1 / (2 * pi * C_j * (R_s + par(R_T, R_drv)))", "its bandwidth"),
        Relation("junction_noise", "noise", "S_vj", "4 * k_B * T * real(par(1 / (s * C_j), R_s + par(R_T, R_drv)))",
                 "R_s's, R_T's and R_drv's thermal noise across the junction (Nyquist's theorem at one temperature)"),
        Relation("termination_power", "power", "P_T", "V_pp ** 2 / (4 * R_T)",
                 "the termination's mean power for a port voltage of +-V_pp / 2, equally likely (the bias's own left out)"),
    ),
    limits=(
        Limit("junction_slower_than_the_response", "R_par <= 0",
              "the junction's own R_s C_j is slower than the response: no termination speeds it past 1 / (2 pi R_s C_j)"),
        Limit("slower_than_unterminated", "R_par >= R_drv",
              "the response is slower than the unterminated junction's: a termination only speeds it (slow it with a series "
              "resistance instead)"),
    ),
    approximations=("Lumped: the electrode much shorter than a wavelength at the bandwidth (a travelling-wave electrode is a line).",
                    "C_j at its bias, constant over the swing (its voltage dependence is the modulator's large-signal law).",
                    "The driver a voltage behind a resistance; its own output capacitance left out."),
    findings=("No function of the package designs the termination: junction_impedance takes R_T as given. This entry's "
              "system-to-circuit relations (R_T from the bandwidth, the junction and the driver's resistance) are what a "
              "from-response form would hold, checked here by a round trip and the two refusals.",),
    references=(Reference("ECEN 720/721 lecture 11, \"Ring Resonator Modulator TX\", Texas A&M University",
                          "the ring's junction as a lumped R C load on its driver", "ecen721_lecture11_ee721_rrm_tx"),
                Reference("C. Li et al., ring resonator modulator transceiver circuits, IEEE JSSC 2014",
                          "the lumped ring modulator's drive", "ecen721_2014_ring_resonator_xcvr_circuits_li_jssc")),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (LUMPED_JUNCTION,)
