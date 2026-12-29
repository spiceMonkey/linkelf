"""The circuit model library's laser driver entries: the current-steering stage and the push-pull stage of
:mod:`~linkelf.core.signal.analog.laser_driver_circuit`, both ``built``. The equations are the classes' own at their simplest, the steering stage with no cascode and the push-pull
stage an inverter, each checked against its class and against independent solves; what a cascode adds is the classes'.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity
from linkelf.core.signal.analog.laser_driver_circuit import CurrentSteeringLaserDriver, PushPullLaserDriver

__all__ = ["ENTRIES", "LASER_CURRENT_STEERING", "LASER_PUSH_PULL", "draw_laser_current_steering", "draw_laser_push_pull"]

_LECTURE = Reference("S. Palermo, \"VCSEL TX\", ECEN 721 Optical Interconnects Circuits and Systems, lecture 8, Texas A&M University", "current-mode and voltage-mode VCSEL drivers",
                     "ecen721_lecture8_ee721_vcsel_tx")
_PROESEL = Reference("J. Proesel, C. Schow, A. Rylyakov, \"25Gb/s 3.6pJ/b and 15Gb/s 1.37pJ/b VCSEL-Based Optical Links in 90nm CMOS\", ISSCC, 2012",
                     "figure 24.5.1: a pair steering 8 mA between the laser and a dummy, a 55 ohm termination with a coil", "ecen721_2012_25gbps_vcsel_link_proesel_isscc")


def _laser(sd, d, at):
    """The package and the laser from a driver's output up to the supply: r and L, then the laser's R_d and C_2 at its node."""
    x, y = at
    _draw.two(sd, d, "Resistor", (x, y), (x + 2, y), "$r_s$")
    _draw.two(sd, d, "Inductor2", (x + 2, y), (x + 4, y), "$L_s$")
    _draw.dot(sd, d, (x + 4, y))
    _draw.two(sd, d, "LED", (x + 4, y + 2.4), (x + 4, y), "$R_d$", loc="top")
    _draw.wire(sd, d, (x + 4, y), (x + 5.8, y))
    _draw.two(sd, d, "Capacitor", (x + 5.8, y), (x + 5.8, y + 2.4), "$C_2$", loc="bottom")
    _draw.wire(sd, d, (x + 4, y + 2.4), (x + 5.8, y + 2.4))
    _draw.supply(sd, d, (x + 4, y + 2.4), "$V_S$")


def draw_laser_current_steering(sd):
    """A pair steers I_T between a dummy leg and the laser; a source I_B brings the rest of its bias, a termination R_bt lies at the output."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(0, 0), gate_side="left")
    m2 = _draw.nmos(sd, d, drain=(4, 0), gate_side="right")
    for m, side, name in ((m1, -1, "$v_{in-}$"), (m2, 1, "$v_{in+}$")):
        end = (m.gate[0] + side * 0.5, m.gate[1])
        _draw.wire(sd, d, m.gate, end)
        _draw.port(sd, d, end, name, loc="bottom")
    _draw.wire(sd, d, (0, 0), (0, 0.6))
    _draw.two(sd, d, "Resistor", (0, 0.6), (0, 2.6), None)
    _draw.supply(sd, d, (0, 2.6), "$V_D$")
    _draw.wire(sd, d, (4, 0), (4, 0.6))
    _draw.dot(sd, d, (4, 0.6))
    _draw.two(sd, d, "Resistor", (4, 0.6), (4, 2.6), "$R_{bt}$", loc="top")
    _draw.port(sd, d, (4, 2.6), "$v_{mid}$", loc="top")
    _draw.wire(sd, d, (4, 0.6), (9.6, 0.6))
    _draw.dot(sd, d, (7.6, 0.6))
    _draw.dot(sd, d, (9.6, 0.6))
    _draw.two(sd, d, "SourceI", (7.6, 0.6), (7.6, -2.2), "$I_B$", loc="bottom")
    _draw.ground(sd, d, (7.6, -2.2))
    _draw.two(sd, d, "Capacitor", (9.6, 0.6), (9.6, -2.2), "$C_1$", loc="bottom")
    _draw.ground(sd, d, (9.6, -2.2))
    _laser(sd, d, (9.6, 0.6))
    _draw.wire(sd, d, m1.source, (0, -2.2), (4, -2.2), m2.source)
    _draw.dot(sd, d, (2, -2.2))
    _draw.two(sd, d, "SourceI", (2, -2.2), (2, -4.2), "$I_T$", loc="bottom")
    _draw.ground(sd, d, (2, -4.2))
    return d


def draw_laser_push_pull(sd):
    """An inverter on its own rail at the laser's cathode; the anode on the lifted supply V_S."""
    d = _draw.drawing(sd)
    p = _draw.pmos(sd, d, drain=(0, 1.0), gate_side="left", label="$W_p$")
    n = _draw.nmos(sd, d, drain=(0, 0.2), gate_side="left", label="$W_n$")
    _draw.wire(sd, d, p.drain, n.drain)
    _draw.supply(sd, d, p.source, "$V_{sw}$")
    _draw.ground(sd, d, n.source)
    x = min(p.gate[0], n.gate[0]) - 0.4
    _draw.wire(sd, d, p.gate, (x, p.gate[1]), (x, n.gate[1]), n.gate)
    _draw.port(sd, d, (x, 0.6), "$v_{in}$")
    _draw.dot(sd, d, (0, 0.6))
    _draw.wire(sd, d, (0, 0.6), (2.0, 0.6))
    _draw.dot(sd, d, (2.0, 0.6))
    _draw.two(sd, d, "Capacitor", (2.0, 0.6), (2.0, -1.4), "$C_1$", loc="bottom")
    _draw.ground(sd, d, (2.0, -1.4))
    _laser(sd, d, (2.0, 0.6))
    return d


_SYSTEM = (
    Quantity("I_m", r"I_m", "A", "the laser's modulation current, peak to peak, settled"),
    Quantity("I_b", r"I_b", "A", "its bias, the mean"),
    Quantity("V_lo", r"V_{lo}", "V", "the laser's voltage at I_b - I_m / 2, from its own V(I)"),
    Quantity("V_hi", r"V_{hi}", "V", "and at I_b + I_m / 2"),
    Quantity("R_d", r"R_d", "ohm", "the loading: the laser's dV/dI at its bias"),
    Quantity("C_2", r"C_2", "F", "the loading: the laser's capacitance and the package's at its end"),
    Quantity("C_p", r"C_p", "F", "the loading: the driver's pad"),
    Quantity("r_s", r"r_s", "ohm", "the loading: the package's series resistance"),
    Quantity("L_s", r"L_s", "H", "the loading: the package's series inductance"),
)
_DERIVED = (
    Quantity("D", r"D", "V", "the voltage swing the laser and the package ask at the output"),
    Quantity("C_o", r"C_o", "F", "the driver's own capacitance at its output"),
    Quantity("C_1", r"C_1", "F", "the capacitance at the driver's end"),
    Quantity("tau_1", r"\tau_1", "s", "the first moment of the laser's current after a step of the port's source"),
    Quantity("t_e", r"t_e", "s", "its 20 to 80 % edge, by one pole of that time constant"),
    Quantity("S_n", r"S_n", "A^2/Hz", "the noise as a current at the output, the light bright"),
    Quantity("P_o", r"P_o", "W", "the power from the output stage's supplies, the laser's with it"),
)
_SWING = Relation("voltage_swing", "loading", "D", "V_hi - V_lo + r_s * I_m", "the laser's own V(I) at its two levels, and the package's drop")
_NODE = Relation("driver_node", "loading", "C_1", "C_o + C_p", "the devices and the pad")
_EDGE = Relation("edge", "timing", "t_e", "log(4) * tau_1", "a single pole's edge; the pre-driver's time constant adds to tau_1 in the class", "LaserDriverCircuit.edge_s")

#: the circuit model library's entry ``driver.laser_current_steering``; its page: :doc:`/circuits/driver.laser_current_steering`
LASER_CURRENT_STEERING = CircuitEntry(
    key="driver.laser_current_steering",
    name="Current-steering laser driver",
    family="driver",
    status="built",
    implementation=CurrentSteeringLaserDriver,
    choose="A swing that does not hang on the laser's resistance, and a laser of a low one; for a slow edge where the resistance is high and no termination helps, a dummy leg's current, and a supply above the "
           "laser's highest voltage by its devices' headroom.",
    summary="A pair steers a tail between the laser and a dummy leg; a second source brings the rest of the laser's bias. With no termination the whole tail modulates the laser and the laser's own resistance sets the speed; "
            "a termination buys speed with tail.",
    schematic=draw_laser_current_steering,
    small_signal="A current source with G across it (the termination, the steered leg over the half of the time it conducts, the bias source) and the devices' drains, then the package's r and L, then the laser: R_d with C_2 across. The "
                 "steered device is a cascode on the tail, so the tail's noise passes whole and its own does not.",
    system_parameters=_SYSTEM,
    circuit_parameters=(
        Quantity("I_T", r"I_T", "A", "the tail"),
        Quantity("I_B", r"I_B", "A", "the bias source"),
        Quantity("R_bt", r"R_{bt}", "ohm", "the back termination, returned to the output's mean level"),
        Quantity("V_S", r"V_S", "V", "the laser's supply"),
        Quantity("V_D", r"V_D", "V", "the dummy leg's supply"),
    ),
    derived=_DERIVED + (Quantity("G", r"G", "S", "the conductance across the output"),),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the pair's V* and channel length", "the pair and the bias source"),
        DeviceUse("rho_dd", "at V*, the drain at the output's mid level", "the pair and the bias source"),
        DeviceUse("gamma_n", "white drain-current noise in saturation", "the tail and the bias source"),
        DeviceUse("a_v0", "g_m r_o at V*, the drain at the output's mid level", "every device"),
        DeviceUse("v_star", "the bias of the sources, and the pair's at balance", "every device"),
        DeviceUse("v_max", "the rating of the device whose drain is the output", "the pair, or its cascode"),
    ),
    free_variables=(FreeChoice("R_bt", "a smaller one discharges the node faster and takes more of the tail, whose drains then load the node more"),),
    relations=(
        _SWING,
        Relation("tail", "system_to_circuit", "I_T", "I_m + D * G", "the laser's share and what the conductance takes as the output swings by D", "CurrentSteeringLaserDriver.from_response",
                 "G holds the devices' own share, which follows the tail: the class solves the two together."),
        Relation("bias_source", "system_to_circuit", "I_B", "I_b - I_T / 2", "the tail brings half of itself on average; past I_T = 2 I_b the class lets the termination feed the rest", "CurrentSteeringLaserDriver.bias_source_a"),
        Relation("supply", "system_to_circuit", "V_S", "V_hi + r_s * (I_b + I_m / 2) + (1 + sqrt(2)) * v_star",
                 "in the bright level the laser drops the most; the tail's V* and the steered device's sqrt(2) V* stand under it, and a cascode's V* in the class", "CurrentSteeringLaserDriver.supply_v"),
        Relation("conductance", "loading", "G", "1 / R_bt + 2 / (a_v0 * v_star) * (I_T / (2 * (1 + a_v0 + sqrt(2))) + I_B)",
                 "a source's r_o is a_v0 V* / (2 I); the steered device stacks on the tail's", "CurrentSteeringLaserDriver.conductance_s"),
        Relation("drains", "loading", "C_o", "rho_dd / omega_T * (I_T + 2 * I_B) / v_star", "the pair's device, sized for the tail at balance, and the bias source's", "CurrentSteeringLaserDriver.c_port_f"),
        _NODE,
        Relation("modulation", "circuit_to_system", "I_m", "I_T - D * G", "the tail less what the conductance takes", "CurrentSteeringLaserDriver.response_given"),
        Relation("first_moment", "circuit_to_system", "tau_1", "(C_1 * (r_s + R_d) + C_2 * R_d * (1 + G * r_s) + G * L_s) / (1 + G * (r_s + R_d))",
                 "each capacitance through the resistance it sees and the inductance over the loop's: with G = 0 the laser's own R_d discharges them all", "CurrentSteeringLaserDriver.tau_s"),
        _EDGE,
        Relation("noise", "noise", "S_n", "4 * k_B * T * (gamma_n * 2 * (I_T + I_B) / v_star + 1 / R_bt)", "the tail's and the bias source's channels and the termination, with the tail through the laser",
                 "CurrentSteeringLaserDriver.noise_a2_per_hz"),
        Relation("power", "power", "P_o", "V_S * I_b + V_D * I_T / 2", "the laser's mean current from its supply, half the tail from the dummy's", "CurrentSteeringLaserDriver.power_w"),
    ),
    limits=(
        Limit("tail_past_the_bias", "I_m + D * G > 2 * I_b", "the tail brings more than the laser's bias on average, and with no termination nothing takes the rest"),
        Limit("past_rated_voltage", "V_hi - V_lo + r_s * I_m + (1 + sqrt(2)) * v_star > v_max", "in the dim level the off device holds the floor and the whole swing"),
    ),
    approximations=(
        "No cascode: the class adds one, or two that share the swing, whichever takes the least power, with their drains, headroom, inner node and share of the output resistance.",
        "The termination's direct current is 0: it returns to the output's mean level.",
        "Settled levels are exact from V(I); the speed is that of the laser's slope at its bias.",
    ),
    findings=(
        "The bias source was first given what the laser's curved V(I) adds at the port about its bias; its current is nominal at the output's mean level, and Kirchhoff's law at the output showed it counted twice.",
    ),
    references=(_PROESEL, _LECTURE),
)

_J_X = "(v_dd - v_th - V_x / 2) * V_x / (1 + V_x / E_v) * (1 + 2 * V_x / (a_v0 * v_star)) / (r_on_w * (v_dd - v_th))"
_J_Y = "(V_x + D - v_th - V_y / 2) * V_y / (1 + V_y / E_v) * (1 + 2 * V_y / (a_v0 * v_star)) / (r_on_w * (v_dd - v_th))"

#: the circuit model library's entry ``driver.laser_push_pull``; its page: :doc:`/circuits/driver.laser_push_pull`
LASER_PUSH_PULL = CircuitEntry(
    key="driver.laser_push_pull",
    name="Push-pull laser driver",
    family="driver",
    status="built",
    implementation=PushPullLaserDriver,
    choose="The least power, near half of a terminated steering stage's, for an eye close to its, where the laser's voltage swing fits within what the devices hold; for a rail that must sink current and an output that is a "
           "resistance only near its levels.",
    summary="A CMOS stage drives the laser's cathode between ground and its own rail; a slow loop holds the laser's far supply where the mean current is its bias. The laser's whole current goes through the stage in both levels, so the "
            "devices are sized by what they carry at the voltage they are left, not by a resistance.",
    schematic=draw_laser_push_pull,
    small_signal="A voltage source behind one resistance, the mean of what each half shows at its own level, with the output devices' drains, then the package's r and L, then the laser: R_d with C_2 across. It holds within a few percent of the "
                 "swing where the pull-down could give twice the bright current as an edge starts.",
    system_parameters=_SYSTEM,
    circuit_parameters=(
        Quantity("V_x", r"V_x", "V", "the output in the bright level, over ground (not drawn)"),
        Quantity("V_y", r"V_y", "V", "the output in the dim level, over the rail (not drawn)"),
        Quantity("V_sw", r"V_{sw}", "V", "the stage's rail"),
        Quantity("W_n", r"W_n", "m", "the pull-down's width"),
        Quantity("W_p", r"W_p", "m", "the pull-up's width"),
        Quantity("V_S", r"V_S", "V", "the laser's lifted supply"),
    ),
    derived=_DERIVED + (
        Quantity("E_v", r"E_v", "V", "the overdrive at which velocity saturation halves the mobility, solved from r_sw_w's saturated current"),
        Quantity("I_x", r"I_x", "A", "what the pull-down sinks at V_x"),
        Quantity("R_x", r"R_x", "ohm", "the pull-down's dV/dI at the bright level"),
        Quantity("R_y", r"R_y", "ohm", "the pull-up's dV/dI at the dim level"),
        Quantity("R_out", r"R_{out}", "ohm", "the port's resistance"),
    ),
    device_figures=(
        DeviceUse("r_on_w", "in triode near V_DS = 0, the gate at v_dd, n and p averaged", "both devices"),
        DeviceUse("a_v0", "g_m r_o at V*", "both devices"),
        DeviceUse("v_star", "the bias a_v0 is read at", "both devices"),
        DeviceUse("c_d_per_w", "the drain's junction and overlap at mid-swing", "both devices"),
        DeviceUse("v_dd", "the supply r_on_w is quoted at, and the gate drive", "both devices"),
        DeviceUse("v_th", "the threshold magnitude", "both devices"),
        DeviceUse("v_max", "the rating of the devices", "both devices"),
    ),
    free_variables=(FreeChoice("V_x", "a lower one saves the laser's supply and asks for a wider pull-down, whose gate then costs more energy than the supply saves"),
                    FreeChoice("V_y", "a higher one means a narrower pull-up and a lower rail; past a diode's drop its body conducts")),
    relations=(
        _SWING,
        Relation("supply", "system_to_circuit", "V_S", "V_hi + r_s * (I_b + I_m / 2) + V_x", "where the loop settles: the bright level's current through all of it to ground", "PushPullLaserDriver.supply_v"),
        Relation("rail", "system_to_circuit", "V_sw", "V_x + D - V_y", "the dim level's current flows into the rail, so the output stands above it", "PushPullLaserDriver.rail_v"),
        Relation("pull_down", "system_to_circuit", "W_n", f"(I_b + I_m / 2) / ({_J_X})", "the bright level's current at V_x, in triode", "PushPullLaserDriver.from_response"),
        Relation("pull_up", "system_to_circuit", "W_p", f"(I_b - I_m / 2) / ({_J_Y})", "the dim level's current into the rail: the output is the device's source, its gate at ground", "PushPullLaserDriver.from_response"),
        Relation("bright_current", "circuit_to_system", "I_x", f"W_n * ({_J_X})", "what the width carries: the bright level", "SwitchLaw.density"),
        Relation("bright_resistance", "loading", "R_x", "1 / ((I_b + I_m / 2) * ((v_dd - v_th - V_x) / ((v_dd - v_th - V_x / 2) * V_x) - 1 / (E_v + V_x) + 2 / (a_v0 * v_star + 2 * V_x)))",
                 "the triode current's slope", "PushPullLaserDriver.r_levels_ohm"),
        Relation("dim_resistance", "loading", "R_y", "1 / ((I_b - I_m / 2) * ((V_x + D - v_th) / ((V_x + D - v_th - V_y / 2) * V_y) - 1 / (E_v + V_y) + 2 / (a_v0 * v_star + 2 * V_y)))",
                 "the same, its gate drive moving with the output", "PushPullLaserDriver.r_levels_ohm"),
        Relation("port_resistance", "loading", "R_out", "(R_x + R_y) / 2", "one resistance for both levels", "PushPullLaserDriver.r_out_ohm"),
        Relation("drains", "loading", "C_o", "c_d_per_w * (W_n + W_p)", "both devices' drains", "PushPullLaserDriver.c_port_f"),
        _NODE,
        Relation("first_moment", "circuit_to_system", "tau_1", "(C_1 * R_out * (r_s + R_d) + C_2 * R_d * (r_s + R_out) + L_s) / (R_out + r_s + R_d)",
                 "each capacitance through the resistance it sees and the inductance over the loop's", "PushPullLaserDriver.tau_s"),
        _EDGE,
        Relation("noise", "noise", "S_n", "4 * k_B * T / R_x", "the pull-down's in the bright level, a resistance", "PushPullLaserDriver.noise_a2_per_hz"),
        Relation("power", "power", "P_o", "V_S * I_b", "all of the laser's current comes from the lifted supply; the dim level's goes into the rail, V_sw (I_b / 2 - I_m / 4) of it", "PushPullLaserDriver.power_w"),
    ),
    limits=(
        Limit("laser_asks_more_than_the_devices_hold", "V_hi - V_lo + r_s * I_m >= v_max", "the laser's own voltage swing reaches the rating: nothing is left for the pull-down"),
        Limit("past_rated_voltage", "V_x + D > v_max", "the off pull-down holds the output's dim level"),
    ),
    approximations=(
        "An inverter; the class goes on to a switch and a cascode a half where the swing is past one device, by the same law.",
        "Both devices in triode at their levels, one law for n and p.",
        "The loop that holds the lifted supply is ideal, and the rail sinks what flows into it.",
    ),
    findings=(
        "The stage was first sized by its devices' resistance near no voltage: an 8.6 um pull-down for 6.7 mA, of which a transistor-level transient found 4.5 mA to be the most it sinks there. Its eye, 65 % by the linear port, was all but closed.",
    ),
    references=(_LECTURE, _PROESEL),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (LASER_CURRENT_STEERING, LASER_PUSH_PULL)
