"""The circuit model library's latch and comparator entries: the current-mode (CML) latch and the StrongARM latch. Both are
``reference`` entries: documented and checked against independent solves (nodal natural frequencies with every device capacitance in
place, a linear regeneration ODE, a piecewise-linear transient, Lyapunov and frequency-domain noise integrals), with no class in the
package yet.

A latch's speed is its regeneration time constant and the delay from its clock to a full decision; its noise and offset are read at
its input. Each device's capacitance is read from the vocabulary's ratios to its gate's g_m / w_T.
"""

from __future__ import annotations

from linkelf.core.signal.analog.circuit_model_library import _draw
from linkelf.core.signal.analog.circuit_model_library.entry import CircuitEntry, DeviceUse, FreeChoice, Limit, Reference, Relation
from linkelf.core.signal.analog.circuit_model_library.vocabulary import Quantity

__all__ = ["ENTRIES", "CML_LATCH", "STRONGARM", "draw_cml_latch", "draw_strongarm"]


_THESIS = Reference("Energy-efficient equalization circuits for high-speed wireline links, UC Berkeley technical report "
                    "UCB/EECS-2016-178", "appendix B: the CML latch's model, tracking onto resistive loads then regenerating "
                    "through the cross-coupled pair, the devices' capacitance by its ratios to the gate's, its current and power",
                    "ucb_eecs_2016_178")
_RAZAVI_SA = Reference("B. Razavi, \"The StrongARM Latch\", IEEE Solid-State Circuits Magazine, vol. 7, no. 2, pp. 12-17, 2015",
                       "Figs. 1 and 2, Eqs. 1 to 15: the four phases, the amplification gain, the regeneration time constants, the "
                       "power, the offset and the input-referred noise", "razavi2015_sscm_strongarm")
_PALERMO_LATCH = Reference("S. Palermo, \"Electrical Links\" (serial links chapter), 2011",
                           "Fig. 9.4 and its text: the receiver's regenerative latch; later, a latch's input offset and its "
                           "correction", "ecen721_serial_links_chapter_palermo_2011")


# ------------------------------------------------------------------ schematics

def draw_cml_latch(sd):
    """The CML latch: a tracking pair (its tail I_T on in one clock phase) and a cross-coupled regeneration pair (its tail on in
    the other) share the loads R_L and the outputs' C_L; the regeneration pair's gates are labelled by the node they join."""
    d = _draw.drawing(sd)
    m1 = _draw.nmos(sd, d, drain=(0, 0), gate_side="left", label="$g_m$")
    m2 = _draw.nmos(sd, d, drain=(7, 0), gate_side="right", label="$g_m$")
    m3 = _draw.nmos(sd, d, drain=(2.6, 0), gate_side="left", label="$g_m$")
    m4 = _draw.nmos(sd, d, drain=(4.4, 0), gate_side="right", label="$g_m$")
    for m, side, name in ((m1, -1, "$v_{in+}$"), (m2, 1, "$v_{in-}$"), (m3, -1, "$v_Y$"), (m4, 1, "$v_X$")):
        end = (m.gate[0] + side * 0.4, m.gate[1])
        _draw.wire(sd, d, m.gate, end)
        _draw.port(sd, d, end, name, loc="bottom")
    for x, xm, out, name in ((0, 2.6, -1, "$v_X$"), (7, 4.4, 1, "$v_Y$")):
        _draw.wire(sd, d, (x, 0), (x, 1.0), (xm, 1.0), (xm, 0))
        _draw.dot(sd, d, (x, 1.0))
        _draw.two(sd, d, "Resistor", (x, 1.0), (x, 3.0), "$R_L$", loc="bottom" if x == 0 else "top")
        _draw.supply(sd, d, (x, 3.0), "$V_{DD}$")
        xc = x + out * 2.6
        _draw.wire(sd, d, (x, 1.0), (xc + out * 0.8, 1.0))
        _draw.dot(sd, d, (xc, 1.0))
        _draw.two(sd, d, "Capacitor", (xc, 1.0), (xc, -0.6), "$C_L$", loc="bottom" if x == 0 else "top")
        _draw.ground(sd, d, (xc, -0.6))
        _draw.port(sd, d, (xc + out * 0.8, 1.0), name, loc="left" if out < 0 else "right")
    _draw.wire(sd, d, m3.source, (2.6, -1.9), (4.4, -1.9), m4.source)
    _draw.dot(sd, d, (3.5, -1.9))
    _draw.two(sd, d, "SourceI", (3.5, -1.9), (3.5, -3.3), "$I_T$", loc="bottom")
    _draw.ground(sd, d, (3.5, -3.3))
    _draw.text(sd, d, (2.4, -2.7), "clkb")
    _draw.wire(sd, d, m1.source, (0, -4.0), (7, -4.0), m2.source)
    _draw.dot(sd, d, (5.6, -4.0))
    _draw.two(sd, d, "SourceI", (5.6, -4.0), (5.6, -5.6), "$I_T$", loc="bottom")
    _draw.ground(sd, d, (5.6, -5.6))
    _draw.text(sd, d, (4.7, -4.8), "clk")
    return d


def draw_strongarm(sd):
    """The StrongARM latch: the input pair M1, M2 on the clocked tail; the cross-coupled inverters M3, M5 and M4, M6 between X, Y
    and the input pair's drains P, Q; reset switches to the supply on P, Q, X and Y; C_P at P and Q, C_X at X and Y. The inverters'
    inputs are labelled by the node they join."""
    d = _draw.drawing(sd)
    cols = ((0.0, "left", -1, "$v_Y$", "$v_X$", "$v_{in+}$", "$C_P$", "$C_X$"),
            (8.0, "right", 1, "$v_X$", "$v_Y$", "$v_{in-}$", "$C_P$", "$C_X$"))
    devs = []
    for x, side, out, gate_net, node, vin, cp, cx in cols:
        m5 = _draw.pmos(sd, d, drain=(x, 2.4), gate_side=side, label="$g_{m,r}$")
        m3 = _draw.nmos(sd, d, drain=(x, 1.6), gate_side=side)
        m1 = _draw.nmos(sd, d, drain=(x, -0.7), gate_side=side, label="$g_m, W$")
        inward = -out
        s_x = _draw.pmos(sd, d, drain=(x + inward * 1.8, 2.0), gate_side="right" if inward > 0 else "left")
        s_p = _draw.pmos(sd, d, drain=(x + inward * 2.0, -0.3), gate_side="right" if inward > 0 else "left")
        devs.append((x, side, out, gate_net, node, vin, cp, cx, m5, m3, m1, s_x, s_p))
    for x, side, out, gate_net, node, vin, cp, cx, m5, m3, m1, s_x, s_p in devs:
        inward = -out
        _draw.supply(sd, d, m5.source, "$V_{DD}$")
        _draw.wire(sd, d, m5.drain, m3.drain)
        _draw.dot(sd, d, (x, 2.0))
        _draw.wire(sd, d, m3.source, m1.drain)
        _draw.dot(sd, d, (x, -0.3))
        gx = m5.gate[0]
        _draw.wire(sd, d, m5.gate, m3.gate)
        _draw.dot(sd, d, (gx, 2.0))
        _draw.wire(sd, d, (gx, 2.0), (gx + out * 0.5, 2.0))
        _draw.port(sd, d, (gx + out * 0.5, 2.0), gate_net, loc="left" if out < 0 else "right")
        _draw.wire(sd, d, m1.gate, (m1.gate[0] + out * 0.5, m1.gate[1]))
        _draw.port(sd, d, (m1.gate[0] + out * 0.5, m1.gate[1]), vin, loc="left" if out < 0 else "right")
        _draw.wire(sd, d, (x, 2.0), s_x.drain)
        _draw.supply(sd, d, s_x.source)
        _draw.wire(sd, d, s_x.gate, (s_x.gate[0] + inward * 0.3, s_x.gate[1]))
        _draw.port(sd, d, (s_x.gate[0] + inward * 0.3, s_x.gate[1]), "clk", loc="top")
        _draw.wire(sd, d, (x, -0.3), s_p.drain)
        _draw.supply(sd, d, s_p.source)
        _draw.wire(sd, d, s_p.gate, (s_p.gate[0] + inward * 0.3, s_p.gate[1]))
        _draw.port(sd, d, (s_p.gate[0] + inward * 0.3, s_p.gate[1]), "clk", loc="bottom")
        xcx = x + inward * 1.0
        _draw.dot(sd, d, (xcx, 2.0))
        _draw.two(sd, d, "Capacitor", (xcx, 2.0), (xcx, 0.9), cx, loc="bottom" if inward > 0 else "top")
        _draw.ground(sd, d, (xcx, 0.9))
        xcp = x + inward * 1.4
        _draw.dot(sd, d, (xcp, -0.3))
        _draw.two(sd, d, "Capacitor", (xcp, -0.3), (xcp, -1.4), cp, loc="bottom" if inward > 0 else "top")
        _draw.ground(sd, d, (xcp, -1.4))
        _draw.text(sd, d, (x + inward * 0.35, 2.35), node)
    m7 = _draw.nmos(sd, d, drain=(4.0, -2.8), gate_side="left", label="$I_T$")
    _draw.wire(sd, d, devs[0][10].source, (0.0, -2.8), (8.0, -2.8), devs[1][10].source)
    _draw.dot(sd, d, (4.0, -2.8))
    _draw.ground(sd, d, m7.source)
    _draw.wire(sd, d, m7.gate, (m7.gate[0] - 0.4, m7.gate[1]))
    _draw.port(sd, d, (m7.gate[0] - 0.4, m7.gate[1]), "clk", loc="left")
    return d


# ------------------------------------------------------------------ the CML latch

#: the circuit model library's entry ``latch.cml_latch``; its page: :doc:`/circuits/latch.cml_latch`
CML_LATCH = CircuitEntry(
    key="latch.cml_latch",
    name="CML latch",
    family="latch",
    status="reference",
    implementation=None,
    summary="A current-mode latch: a pair tracks the input onto resistive loads while its tail is on, then a cross-coupled pair of "
            "the same size regenerates the tracked difference to a full decision. Its clock-to-Q is the tracking time plus the "
            "regeneration's log of the gain still needed; the regeneration pair's own capacitance loads the outputs in both phases, "
            "which caps its tracking bandwidth at f_T / (2 + 2 rho_dd + 3 rho_gd) at unit gain and fanout (f_T / 4.9 at "
            "rho_dd = 1, rho_gd = 0.3).",
    schematic=draw_cml_latch,
    small_signal="Each output a node of R_L and C_node = C_L + (1 + 2 rho_dd + 2 rho_gd) C_gg, C_gg = g_m / w_T: the tracking pair's "
                 "drain (rho_dd), the regeneration pair's drain (rho_dd) and gate (1), and the two bridging C_gd between the outputs, "
                 "which a differential signal doubles (2 rho_gd). Tracking: one pole, gain A_pre = g_m R_L, time constant "
                 "tau_pre = R_L C_node. Regenerating: one unstable pole, tau_reg = C_node / (g_m - 1 / R_L) = tau_pre / (A_pre - 1). "
                 "Noise: each output's R_L (4 k T / R_L) and the conducting pair's channel (4 k T gamma_n g_m).",
    system_parameters=(
        Quantity("T_dq", r"T_{dq}", "s", "the clock-to-Q budget: tracking plus regeneration to a full decision (one UI in a DFE)"),
        Quantity("A_tot", r"A_{tot}", "", "the total gain the latch gives in T_dq: the decision swing over the smallest input"),
        Quantity("V_d", r"V_d", "V", "the differential swing of a full decision"),
        Quantity("C_L", r"C_L", "F", "the loading: each output's external capacitance (the next stage)"),
        Quantity("f_3dB", r"f_{3dB}", "Hz", "the tracking bandwidth"),
    ),
    circuit_parameters=(
        Quantity("g_m", r"g_m", "S", "each device's transconductance at balance (both pairs alike)"),
        Quantity("R_L", r"R_L", "ohm", "each load"),
        Quantity("I_T", r"I_T", "A", "each pair's tail current, on in its own clock phase"),
    ),
    derived=(
        Quantity("A_pre", r"A_{pre}", "", "the tracking gain g_m R_L, also the regeneration pair's loop gain"),
        Quantity("N_tau", r"N_\tau", "", "the tracking time in tracking time constants"),
        Quantity("A_reach", r"A_{reach}", "", "the gain reached by the end of tracking, a step settled N_tau time constants"),
        Quantity("N_tot", r"N_{tot}", "", "the clock-to-Q in tracking time constants"),
        Quantity("tau_pre", r"\tau_{pre}", "s", "the tracking time constant R_L C_node"),
        Quantity("tau_reg", r"\tau_{reg}", "s", "the regeneration time constant"),
        Quantity("C_gg", r"C_{gg}", "F", "each device's gate capacitance g_m / w_T"),
        Quantity("C_node", r"C_{node}", "F", "each output's capacitance to a differential signal"),
        Quantity("C_in", r"C_{in}", "F", "each input's capacitance while tracking"),
        Quantity("W", r"W", "m", "each device's width"),
        Quantity("sigma_n", r"\sigma_n", "V", "the input-referred rms noise, differential"),
        Quantity("sigma_os", r"\sigma_{os}", "V", "the input-referred rms offset of the two pairs' threshold mismatch"),
        Quantity("V_swing", r"V_{swing}", "V", "the largest differential output, the tail fully steered"),
        Quantity("P", r"P", "W", "the power"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the pairs' V* and channel length (both pairs alike)", "both pairs"),
        DeviceUse("rho_dd", "at the pairs' V*, the drain at the output's common-mode voltage", "both pairs"),
        DeviceUse("rho_gd", "at the pairs' V*, the drain at the output's common-mode voltage", "both pairs"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at the pairs' V*", "both pairs"),
        DeviceUse("v_star", "the pairs' bias at balance, I_T / g_m", "both pairs"),
        DeviceUse("g_m_per_w", "at the pairs' V* and channel length", "both pairs"),
        DeviceUse("a_vt", "the threshold mismatch coefficient of the pairs' device type", "both pairs"),
        DeviceUse("l_ch", "the pairs' drawn length", "both pairs"),
        DeviceUse("v_dd", "the latch's supply", ""),
    ),
    free_variables=(
        FreeChoice("A_pre", "a higher tracking gain shortens the regeneration (A_pre - 1 sets its rate) and needs more g_m for the "
                              "same tracking pole: the thesis's low-gain optimum for a DFE's first tap"),
        FreeChoice("N_tau", "more tracking time constants reach more of A_pre before regenerating and leave less of T_dq for it"),
        FreeChoice("v_star", "a larger V* means smaller devices (less mismatch area is the cost) and more current for the same g_m"),
    ),
    relations=(
        Relation("reached", "timing", "A_reach", "A_pre * (1 - exp(-N_tau))",
                 "a step tracked N_tau time constants from rest reaches that share of A_pre"),
        Relation("time_constants", "timing", "N_tot", "N_tau + max(log(A_tot / A_reach), 0) / (A_pre - 1)",
                 "T_dq in tracking time constants: N_tau tracking, then ln(A_tot / A_reach) regeneration time constants, each "
                 "tau_pre / (A_pre - 1)"),
        Relation("tracking_time_constant", "system_to_circuit", "tau_pre", "T_dq / N_tot", "the tracking time constant T_dq allows"),
        Relation("transconductance", "system_to_circuit", "g_m",
                 "A_pre * C_L / (tau_pre - (1 + 2 * rho_dd + 2 * rho_gd) * A_pre / omega_T)",
                 "tau_pre = (A_pre / g_m)(C_L + (1 + 2 rho_dd + 2 rho_gd) g_m / w_T) solved for g_m: the external load's share over "
                 "what the self-loading leaves"),
        Relation("load", "system_to_circuit", "R_L", "A_pre / g_m", "the load that gives A_pre"),
        Relation("tail", "system_to_circuit", "I_T", "g_m * v_star", "each pair's tail at its V*"),
        Relation("width", "system_to_circuit", "W", "g_m / g_m_per_w", "each device's width"),
        Relation("gate_capacitance", "loading", "C_gg", "g_m / omega_T", "each device's gate"),
        Relation("node_capacitance", "loading", "C_node", "C_L + (1 + 2 * rho_dd + 2 * rho_gd) * C_gg",
                 "each output to a differential signal: the external load, two drains, the regeneration pair's gate and the two "
                 "bridging C_gd counted twice"),
        Relation("input_capacitance", "loading", "C_in", "(1 - rho_gd) * C_gg + rho_gd * C_gg * (1 + A_pre)",
                 "C_gs and the Miller-multiplied C_gd of the tracking pair, read at low frequency"),
        Relation("tracking_pole", "circuit_to_system", "tau_pre", "R_L * C_node", "the tracking time constant"),
        Relation("regeneration", "circuit_to_system", "tau_reg", "C_node / (g_m - 1 / R_L)", "the regeneration time constant"),
        Relation("bandwidth", "circuit_to_system", "f_3dB", "1 / (2 * pi * tau_pre)", "the tracking bandwidth"),
        Relation("clock_to_q", "circuit_to_system", "T_dq",
                 "N_tau * tau_pre + max(log(A_tot / A_reach), 0) * tau_reg", "tracking then regeneration to A_tot"),
        Relation("noise", "noise", "sigma_n",
                 "sqrt(2 * k_B * T * (1 + gamma_n * g_m * R_L) * A_pre / (C_node * (A_pre - 1) * A_reach ** 2))",
                 "both outputs' R_L and conducting channel, 2 k T (1 + gamma_n A_pre) / C_node on the difference while tracking, "
                 "and the noise the regeneration amplifies from its start, 1 / (A_pre - 1) of that: together A_pre / (A_pre - 1) "
                 "times the tracked noise, over the reached gain A_reach^2",
                 "", "The tracked noise is taken stationary at the end of tracking, and the regeneration's term is its limit for a "
                 "long regeneration (the share 1 - exp(-2 t / tau_reg) of it taken as 1): an upper bound."),
        Relation("offset", "mismatch", "sigma_os",
                 "sqrt(2) * a_vt / sqrt(W * l_ch) * sqrt(1 + 1 / ((A_pre - 1) * (1 - exp(-N_tau))) ** 2)",
                 "the tracking pair's threshold difference, plus the regeneration pair's referred through the unstable balance it "
                 "moves, A_pre / (A_pre - 1), and back through the reached gain A_reach"),
        Relation("swing", "large_signal", "V_swing", "I_T * R_L", "the tail fully steered into one load"),
        Relation("power", "power", "P", "I_T * v_dd", "one tail on in each clock phase",
                 "", "A DFE's tap current at the outputs (the thesis's T_t1 term) belongs to the summer, not counted here."),
    ),
    limits=(
        Limit("self_loading", "(1 + 2 * rho_dd + 2 * rho_gd) * A_pre * N_tot / omega_T >= T_dq",
              "the latch's own capacitance alone, at A_pre, is slower than T_dq allows: no g_m reaches it"),
        Limit("no_regeneration", "A_pre <= 1", "the cross-coupled pair's loop gain g_m R_L at or below 1 does not regenerate"),
        Limit("swing_below_decision", "A_pre * v_star < V_d", "the tail's full swing I_T R_L = A_pre V* is below a full decision"),
    ),
    approximations=(
        "Both pairs the same size and current; their capacitances taken the same in both phases (a pair whose tail is off keeps its "
        "overlap and junctions but loses most of its channel's C_gs, so the tracking phase reads slow on the safe side).",
        "Linear about balance in both phases, as the thesis's analysis is; the regeneration's large-signal end, where one side "
        "cuts off, is in the swing only.",
        "The input a step held through tracking; the tracking phase starts from rest (the last decision's residue, the latch's own "
        "memory, is not modelled).",
        "The loads' own capacitance and the DFE's tap at the outputs are not counted.",
    ),
    references=(_THESIS, _PALERMO_LATCH),
)


# ------------------------------------------------------------------ the StrongARM latch

#: the circuit model library's entry ``latch.strongarm``; its page: :doc:`/circuits/latch.strongarm`
STRONGARM = CircuitEntry(
    key="latch.strongarm",
    name="StrongARM latch",
    family="latch",
    status="reference",
    implementation=None,
    summary="A clocked comparator with no static current: on the clock's edge the input pair discharges P and Q (amplification, a "
            "gain 2 V_TH / V* in time 2 C_P V_TH / I_T), then the cross-coupled NMOS pair and then the PMOS pair turn on and "
            "regenerate X and Y to the rails. Its noise is set by C_P and V*, its speed by the inverters' g_m against their own "
            "capacitance.",
    schematic=draw_strongarm,
    small_signal="Amplification: P and Q are integrators of C_P discharged by the input pair, each device g_m = I_T / V*; it lasts "
                 "until P and Q have fallen by V_TH and the NMOS pair conducts. Then X and Y fall with P and Q (C_X and C_P in series "
                 "carry the common-mode current) by |V_THP| until the PMOS pair conducts. Meanwhile, per volt of input, "
                 "C_X d(X - Y) / dt = g (X - Y + P - Q) and C_P d(P - Q) / dt = -g (X - Y + P - Q) - g_m with g = g_m,r / 2: the "
                 "sum's natural mode has the time constant tau_3 = C_X / (g (1 - C_X / C_P)), growing for C_X < C_P and decaying "
                 "for C_X > C_P, and the input pair's differential current g_m V_in keeps forcing it. Then both cross-coupled "
                 "inverters conduct, g_m,r = g_m3 + g_m5 together: C_X d(X - Y) / dt gains g (X - Y) from the PMOS pair. While "
                 "the input pair still holds P and Q off ground (in saturation) they float on C_P and the regeneration's time "
                 "constant is tau_4, up to twice tau_reg; once the tail's current has brought P and Q to ground it is "
                 "tau_reg = C_X / g_m,r. C_X = C_L + (1 + rho_dd + 2 rho_gd) g_m,r / w_T: the inverters' drains and the other "
                 "inverter's gates, the four bridging C_gd counted twice.",
    system_parameters=(
        Quantity("sigma_n", r"\sigma_n", "V", "the input-referred rms noise, differential"),
        Quantity("tau_reg", r"\tau_{reg}", "s", "the regeneration time constant of the cross-coupled inverters"),
        Quantity("C_L", r"C_L", "F", "the loading: each output's external capacitance (the next stage)"),
        Quantity("V_in", r"V_{in}", "V", "the smallest differential input to decide in T_dq"),
        Quantity("V_d", r"V_d", "V", "the differential swing of a full decision"),
        Quantity("f_clk", r"f_{clk}", "Hz", "the clock rate (its power)"),
    ),
    circuit_parameters=(
        Quantity("C_P", r"C_P", "F", "the capacitance at P and at Q: the input pair's drains, the NMOS pair's sources, the reset "
                                     "switches and any added"),
        Quantity("I_T", r"I_T", "A", "the tail's current in amplification, I_T / 2 a side"),
        Quantity("g_m", r"g_m", "S", "each input device's transconductance at I_T / 2"),
        Quantity("g_mr", r"g_{m,r}", "S", "each cross-coupled inverter's transconductance, NMOS and PMOS together"),
        Quantity("W", r"W", "m", "each input device's width"),
        Quantity("V_tp", r"V_{tp}", "V", "the p-channel threshold's magnitude: the vocabulary's v_th read for the PMOS pair (not drawn)"),
    ),
    derived=(
        Quantity("t_amp", r"t_{amp}", "s", "the amplification phase's length: P and Q fall by V_TH"),
        Quantity("C_X", r"C_X", "F", "each output's capacitance to a differential signal"),
        Quantity("A_1", r"A_1", "", "the amplification phase's gain from the input to P - Q"),
        Quantity("var_dev", r"\overline{v^2_{dev}}", "V^2", "the input pair's noise on P - Q at the end of amplification"),
        Quantity("var_sw", r"\overline{v^2_{sw}}", "V^2", "the reset switches' kT/C on P - Q"),
        Quantity("t_x", r"t_x", "s", "the time X and Y take to fall by |V_THP|"),
        Quantity("tau_3", r"\tau_3", "s", "the natural mode's time constant while only the NMOS pair conducts (negative where "
                                           "C_X > C_P: the mode decays)"),
        Quantity("n_3", r"n_3", "", "that phase's length in its time constants, t_x / tau_3"),
        Quantity("A_x", r"A_x", "", "the gain from the input to X - Y when the PMOS pair turns on"),
        Quantity("A_px", r"A_{p,x}", "", "the gain from the input to P - Q when the PMOS pair turns on"),
        Quantity("tau_4", r"\tau_4", "s", "the last phase's regeneration time constant while P and Q float on C_P"),
        Quantity("A_4", r"A_4", "", "the last phase's growing mode on X - Y at the PMOS pair's turn-on, per volt of input"),
        Quantity("t_g", r"t_g", "s", "the time after the PMOS pair's turn-on at which the tail's current brings P and Q to ground "
                                     "(infinite where their equilibrium lies above it)"),
        Quantity("T_4", r"T_4", "s", "the last phase's length, from the PMOS pair's turn-on to the decision"),
        Quantity("T_dq", r"T_{dq}", "s", "the clock-to-Q at V_in"),
        Quantity("C_in", r"C_{in}", "F", "each input's capacitance in amplification"),
        Quantity("sigma_os", r"\sigma_{os}", "V", "the input-referred rms offset of the input pair's threshold mismatch"),
        Quantity("V_swing", r"V_{swing}", "V", "the outputs' swing"),
        Quantity("P", r"P", "W", "the power"),
    ),
    device_figures=(
        DeviceUse("omega_T", "small-signal, at the inverters' bias near their switching point (one figure for n and p)", "M3 to M6"),
        DeviceUse("rho_dd", "at the inverters' bias, the drain near the switching point", "M3 to M6"),
        DeviceUse("rho_gd", "at the inverters' bias, the drain near the switching point", "M3 to M6"),
        DeviceUse("gamma_n", "the white drain-current noise in saturation at the input pair's V*", "M1, M2"),
        DeviceUse("v_star", "the input pair's bias at the clock's edge, I_T / g_m", "M1, M2"),
        DeviceUse("v_th", "the n-channel threshold, with body effect at the NMOS pair's source", "M3, M4"),
        DeviceUse("g_m_per_w", "at the input pair's V* and channel length", "M1, M2"),
        DeviceUse("a_vt", "the threshold mismatch coefficient of the input pair's device type", "M1, M2"),
        DeviceUse("l_ch", "the input pair's drawn length", "M1, M2"),
        DeviceUse("v_dd", "the latch's supply: its outputs' swing and the reset level", ""),
    ),
    free_variables=(
        FreeChoice("v_star", "a smaller V* gives more gain 2 V_TH / V* before the noisy regeneration and less noise for the same "
                               "C_P, with wider input devices (more input capacitance and kick-back)"),
        FreeChoice("t_amp", "a longer amplification needs less tail current (I_T = 2 C_P V_TH / t_amp) and leaves less of the "
                              "clock-to-Q for regeneration"),
    ),
    relations=(
        Relation("noise_capacitance", "system_to_circuit", "C_P",
                 "(k_B * T / sigma_n ** 2) * (2 * gamma_n * v_star / v_th + v_star ** 2 / (2 * v_th ** 2))",
                 "the capacitance at P and Q that gives sigma_n: the input pair's integrated noise and the switches' kT/C, each over "
                 "A_1^2"),
        Relation("tail", "system_to_circuit", "I_T", "2 * C_P * v_th / t_amp", "the tail that discharges C_P by V_TH in t_amp"),
        Relation("transconductance", "system_to_circuit", "g_m", "I_T / v_star", "each input device at I_T / 2"),
        Relation("regeneration_transconductance", "system_to_circuit", "g_mr",
                 "C_L / (tau_reg - (1 + rho_dd + 2 * rho_gd) / omega_T)",
                 "tau_reg = (C_L + (1 + rho_dd + 2 rho_gd) g_m,r / w_T) / g_m,r solved for g_m,r"),
        Relation("width", "system_to_circuit", "W", "g_m / g_m_per_w", "each input device's width"),
        Relation("output_capacitance", "loading", "C_X", "C_L + (1 + rho_dd + 2 * rho_gd) * g_mr / omega_T",
                 "each output to a differential signal"),
        Relation("input_capacitance", "loading", "C_in", "g_m / omega_T",
                 "the input device's gate with its drain an integrating node C_P much larger than C_gd", "",
                 "The drain's fall of V_TH in amplification also kicks back rho_gd C_gg V_TH of charge onto the input once a "
                 "decision; not in C_in."),
        Relation("amplification_time", "timing", "t_amp", "2 * C_P * v_th / I_T", "P and Q fall by V_TH at I_T / 2 each"),
        Relation("amplification_gain", "circuit_to_system", "A_1", "g_m * t_amp / C_P",
                 "the integrators' differential gain over t_amp: 2 V_TH / V*"),
        Relation("regeneration", "circuit_to_system", "tau_reg", "C_X / g_mr", "the cross-coupled inverters, P and Q at AC ground"),
        Relation("nmos_regeneration", "timing", "tau_3", "C_X / (g_mr / 2 * (1 - C_X / C_P))",
                 "while only the NMOS pair conducts (taken as half of g_m,r): the natural mode of X - Y + P - Q, its loop gain "
                 "reduced by 1 - C_X / C_P; it grows for C_X < C_P and decays for C_X > C_P"),
        Relation("device_noise", "noise", "var_dev", "4 * k_B * T * gamma_n * g_m * t_amp / C_P ** 2",
                 "each input device's 4 k T gamma_n g_m integrated on C_P for t_amp (a one-sided density S integrates to "
                 "S t / (2 C^2) a node), the two nodes' difference"),
        Relation("switch_noise", "noise", "var_sw", "2 * k_B * T / C_P", "kT/C on P and on Q from the reset"),
        Relation("input_noise", "noise", "sigma_n", "sqrt(var_dev + var_sw) / A_1", "referred to the input by the amplification's gain", "",
                 "The cross-coupled devices' noise is left out: it acts after A_1 of gain, as the source notes."),
        Relation("crossing_time", "timing", "t_x", "2 * (C_X + C_P) * V_tp / I_T + 2 * C_X * C_P / (g_mr * (C_X + C_P))",
                 "X and Y follow P and Q down, C_X and C_P together carrying I_T / 2 a side, after the NMOS pair's overdrive builds "
                 "with the time constant C_X C_P / (g_m3 (C_X + C_P))"),
        Relation("nmos_phase_length", "timing", "n_3", "t_x / tau_3", "the NMOS pair's phase in its natural mode's time constants"),
        Relation("handed_gain", "timing", "A_x",
                 "A_1 * g_mr * t_x / (2 * C_X) * ((exp(n_3) - 1) / n_3 + t_x / t_amp * (exp(n_3) - 1 - n_3) / n_3 ** 2)",
                 "X - Y when the PMOS pair turns on, per volt of input: the difference A_1 on P - Q carried by the natural mode, and "
                 "the input pair's differential current g_m (A_1 / t_amp per C_P) still forcing it through the phase", "",
                 "At C_X = C_P exactly n_3 = 0 and the form is 0 / 0; its limit is A_1 g_m,r t_x (1 + t_x / (2 t_amp)) / (2 C_X). "
                 "Past C_X = C_P the natural mode decays and X - Y grows by the forcing alone, about g_m t / (C_X - C_P) per volt."),
        Relation("handed_difference", "timing", "A_px", "A_1 * (exp(n_3) + t_x / t_amp * (exp(n_3) - 1) / n_3) - A_x",
                 "P - Q when the PMOS pair turns on, per volt of input: the forced natural mode less what it handed to X - Y"),
        Relation("floating_regeneration", "timing", "tau_4", "4 * tau_reg / (2 - C_X / C_P + sqrt(4 + (C_X / C_P) ** 2))",
                 "both inverters conducting with P and Q floating on C_P (the input pair in saturation): the growing natural "
                 "frequency of C_X dx / dt = g (2 x + p), C_P dp / dt = -g (x + p); tau_reg where C_X << C_P, 2 tau_reg where "
                 "C_X >> C_P"),
        Relation("growing_weight", "timing", "A_4",
                 "(1 / tau_4 + g_mr / (2 * C_P)) / (2 / tau_4 - 1 / tau_reg + g_mr / (2 * C_P)) * (A_x + 2 * g_m / g_mr "
                 "+ (1 / tau_reg - 1 / tau_4) * 2 * C_P / g_mr * (A_px - 4 * g_m / g_mr))",
                 "the last phase's growing mode on X - Y from the state the NMOS phase hands it, (A_x, A_px) less the input pair's "
                 "forced equilibrium (-2 g_m / g_m,r, 4 g_m / g_m,r), projected by the mode's left eigenvector"),
        Relation("grounding_time", "timing", "t_g",
                 "2 * (C_X + 2 * C_P) / g_mr * max(log(I_T / g_mr * (C_X + 2 * C_P) / (C_X + C_P) "
                 "/ max(2 * I_T / g_mr - (v_dd - v_th - V_tp), 0)), 0)",
                 "the common mode of P and Q, from V_DD - V_TH - V_tp less the NMOS pair's overdrive I_T C_X / (g_m,r (C_X + C_P)) at "
                 "the turn-on, falls toward V_DD - V_TH - V_tp - 2 I_T / g_m,r with the time constant 2 (C_X + 2 C_P) / g_m,r and "
                 "reaches ground at t_g; it never does where that equilibrium is above ground", "",
                 "The common mode's two poles taken as their slower one, |trace| / determinant of its matrix: within 15 % of its "
                 "own two-pole solve on the tests' designs."),
        Relation("last_phase", "timing", "T_4",
                 "tau_4 * log(V_d / (A_4 * V_in)) - max(tau_4 * log(V_d / (A_4 * V_in)) - t_g, 0) * (1 - tau_reg / tau_4)",
                 "growth from A_4 V_in to V_d at tau_4 while P and Q float; past t_g, with P and Q at ground, at tau_reg"),
        Relation("clock_to_q", "circuit_to_system", "T_dq", "t_amp + t_x + T_4",
                 "amplification, the NMOS pair's phase to the PMOS pair's threshold, then the last phase", "",
                 "Against a transient of the four nodes with piecewise-linear devices (g_m,r / 2 times the overdrive above "
                 "threshold), over 63 seeded designs with C_X scaled 0.25 to 4 times about each at 1 mV, it lies within -13 % and "
                 "+12 % where the PMOS pair turns on before the decision with P and Q still above ground (within -6 % and +4 % on "
                 "the tests' three designs at 1 mV and 10 uV). Where the decision comes first (A_x V_in >= V_d, C_X well below C_P) "
                 "it reads long, up to +12 %; where the NMOS pair's overdrive I_T C_X / (g_m,r (C_X + C_P)) at the turn-on already "
                 "exceeds V_DD - V_TH - V_tp (P and Q at ground before the PMOS pair turns on) it reads short, up to -36 %. With "
                 "square-law cross-coupled devices (g_m,r at a 0.15 V overdrive) it lies within -30 % and +20 %: the form is as good "
                 "as g_m,r taken as one figure."),
        Relation("offset", "mismatch", "sigma_os", "sqrt(2) * a_vt / sqrt(W * l_ch)",
                 "the input pair's threshold difference; the cross-coupled devices' act after A_1 of gain and are left out"),
        Relation("swing", "large_signal", "V_swing", "v_dd", "rail to rail: one output to ground, the other held at the supply"),
        Relation("power", "power", "P", "f_clk * v_dd * (2 * C_P * v_dd + C_X * (v_dd + V_tp))",
                 "every cycle P and Q are discharged to ground and the falling output too, the other output's dip of |V_THP| "
                 "restored from the supply; the reset recharges them", "",
                 "Against a four-node transient (the piecewise-linear devices, each rolled off in triode so the nodes settle at "
                 "the rails, the supply's charge integrated) it lies within -26 % and +2.2 % for C_X / C_P from 0.09 to 30: short "
                 "by the crowbar current through the falling side while its PMOS is still on, which grows with C_X / C_P (a lower "
                 "bound there); over where C_X is well below C_P and the losing output dips less than |V_THP|."),
    ),
    limits=(
        Limit("self_loading", "(1 + rho_dd + 2 * rho_gd) / omega_T >= tau_reg",
              "the inverters' own capacitance alone regenerates slower than tau_reg: no g_m,r reaches it"),
        Limit("decision_past_supply", "V_d > v_dd", "a decision larger than the rail-to-rail swing"),
    ),
    approximations=(
        "The tail an ideal current I_T while P and Q fall (a clocked switch in saturation); the input devices in saturation with a "
        "constant g_m through amplification.",
        "C_P and C_X lumped to ground; one w_T and one set of capacitance ratios for the inverters' NMOS and PMOS, and the NMOS "
        "pair's g_m taken as half of g_m,r.",
        "The clock-to-Q is the sum of the phases, each linear about balance: the NMOS pair's phase, forced by the input pair's "
        "current, hands X - Y and P - Q to the last; the last grows at tau_4 while P and Q float and at tau_reg once the tail's "
        "current has brought them to ground, their common mode taken as one pole toward its equilibrium (the clock-to-Q's note "
        "gives its error against a transient).",
        "If C_P from the noise is below the devices' own capacitance at P, the noise is lower than asked; not refused.",
    ),
    findings=(
        "The source's Eq. 13 gives the noise on P - Q in amplification as 8 k T gamma_n g_m t / C^2. A one-sided density "
        "4 k T gamma_n g_m on each node integrates over a window t to 4 k T gamma_n g_m t / (2 C^2) a node (the window's "
        "|sin(pi f t) / (pi f C)|^2 integrates to t / (2 C^2)), 4 k T gamma_n g_m t / C^2 on the difference: Eq. 13, Eq. 14 and the "
        "first term of Eq. 15 are twice this. At gamma_n = 1, V* = 0.15 V, V_TH = 0.35 V the device term is 2 k T gamma_n V* / "
        "(C V_TH) = 0.86 k T / C against the source's 1.71 k T / C. Confirmed independently by a "
        "frequency integral and Monte Carlo.",
        "The source's power, roughly (2 C_P + C_X) V_DD^2 f_CK, leaves out the other output's dip by about |V_THP| before the PMOS "
        "pair restores it from the supply, C_X |V_THP| V_DD a cycle (the term confirmed independently). With it the form is "
        "still short of a four-node transient by the crowbar current, up to 26 % at C_X = 30 C_P where the source's is 42 % short "
        "(the power relation's note).",
        "The source's Eq. 9 gives the NMOS pair's regeneration time constant while only it conducts as C_X / (g_m3 (1 - C_X / "
        "C_P)). Past C_X = C_P that time constant is negative: the mode decays and there is no regeneration in that phase (the sign "
        "confirmed independently). X - Y still grows then, by the input pair's current forcing P - Q (the handed gain "
        "A_x): 4.43 V_in at C_X = 7.5 C_P with A_1 = 3.5, in the four nodes' transient (in its linear limit) and in A_x. In the "
        "last phase P and Q float on C_P until the tail's current grounds them, so it regenerates at tau_4, 1.77 tau_reg there, "
        "rather than at tau_reg.",
    ),
    references=(_RAZAVI_SA, _PALERMO_LATCH),
)

#: every entry of this family module, in the order the circuit model library's index lists them
ENTRIES = (CML_LATCH, STRONGARM)
