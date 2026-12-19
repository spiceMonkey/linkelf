"""The vocabulary of device figures and the physical constants.

A device figure is a number a technology gives a circuit. LinkElf names no process node: a user or a
separate technology tool supplies the figures as plain numbers, by the names here, in a device table (:mod:`linkelf.devices.table`).
The circuit model library names the figures each of its entries needs by the same names, with the conditions to extract each at for
its topology (:class:`~linkelf.core.signal.analog.circuit_model_library.entry.DeviceUse`), so the list a technology tool fills is one
list across the library. :mod:`linkelf.core.signal.analog.circuit_model_library.vocabulary` re-exports what this module defines.

**Two gammas, named apart.** Compact circuit models in the literature use "gamma" for two different things: the ratio of a device's
drain capacitance to its gate capacitance, C_dd / C_gg (the self-loading ratio of the compact models built from the last stage
backwards, as in the equalization-circuits report UCB/EECS-2016-178, its Eq. 4.3, where the noise coefficient is called alpha), and
the channel noise coefficient of the drain current noise 4 k T gamma g_m (the usual gamma, the CTLE's and the TIA's ``gamma`` in this
package). Here the first is ``rho_dd`` and the second ``gamma_n``; neither is called gamma.

**The capacitances.** For a device of gate capacitance C_gg = g_m / omega_T (its gate to everything else, source and drain at AC
ground): C_gd = rho_gd C_gg, the gate-drain part; C_gs = (1 - rho_gd) C_gg; C_dd = rho_dd C_gg, the drain's own capacitance with gate
and source at AC ground (its junction and C_gd); C_ss = rho_ss C_gg, the source's own with gate and drain at AC ground (C_gs and its
junction). So the drain's junction is (rho_dd - rho_gd) C_gg and the source's (rho_ss - 1 + rho_gd) C_gg.

**Two resistances of a switch.** ``r_on_w`` is the triode figure, near V_DS = 0 with the gate at the supply: what a switch that
passes a small signal shows, and the 4 k T / R_on of its noise. ``r_sw_w`` is the switching figure, the mean of V/I
while the switch pulls its node from the rail to mid-swing, (3/4) V_DD / I_dsat to first order: what an edge's delay follows, as a
gate-delay model's equivalent resistance. The second is some 2 to 3 times the first, so a driver sized on the triode figure comes
out too fast.

**What a table may hold.** :data:`FIGURE_RANGES` gives each figure's broad physical range in SI, the one place it is stated, and
:data:`P_CHANNEL_FIGURES` the figures a table may give apart for the p-channel device. :data:`PROVENANCE_FIELDS` names what a
table's optional provenance block may say of where its figures were read, and :data:`PROVENANCE_RANGES` the broad
ranges of its two numbers.

This module imports nothing of LinkElf: the package :mod:`linkelf.devices` stands alone.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = ["DeviceFigure", "DEVICE_FIGURES", "FIGURE_RANGES", "P_CHANNEL_FIGURES", "PROVENANCE_FIELDS", "PROVENANCE_RANGES",
           "BOLTZMANN_J_PER_K", "ELECTRON_CHARGE_C", "PLANCK_J_S", "SPEED_OF_LIGHT_M_PER_S"]

#: Boltzmann's constant, J/K (exact in the SI since 2019)
BOLTZMANN_J_PER_K = 1.380649e-23
#: the elementary charge, C (exact in the SI since 2019)
ELECTRON_CHARGE_C = 1.602176634e-19
#: Planck's constant, J s (exact in the SI since 2019)
PLANCK_J_S = 6.62607015e-34
#: the speed of light in vacuum, m/s (exact)
SPEED_OF_LIGHT_M_PER_S = 299792458.0


@dataclass(frozen=True)
class DeviceFigure:
    """A device figure of the vocabulary.

    Attributes
    ----------
    name : str
        The name expressions and entries use.
    symbol : str
        Its LaTeX.
    unit : str
    meaning : str
    conditions : str
        Where it is usually extracted; an entry states its own
        (:class:`~linkelf.core.signal.analog.circuit_model_library.entry.DeviceUse`).
    other_names : str, default ""
        What the literature also calls it, where that could be confused.

    Examples
    --------
    >>> DEVICE_FIGURES["omega_T"].unit
    'rad/s'
    """

    name: str
    symbol: str
    unit: str
    meaning: str
    conditions: str
    other_names: str = ""


_FIGURES = (
    DeviceFigure("omega_T", r"\omega_T", "rad/s", "the transit frequency g_m / C_gg (f_T = omega_T / 2 pi)",
                 "small-signal, at the device's V* and channel length, C_gg with source and drain at AC ground"),
    DeviceFigure("rho_dd", r"\rho_{dd}", "", "C_dd / C_gg, the drain's own capacitance (its junction and C_gd, gate and source at AC "
                 "ground) over the gate's: the drain-to-gate capacitance ratio",
                 "small-signal, at the device's V*, its channel length and its drain's mid-swing voltage",
                 "gamma in the compact models of UCB/EECS-2016-178, Eq. 4.3 (not the noise coefficient)"),
    DeviceFigure("rho_gd", r"\rho_{gd}", "", "C_gd / C_gg, the gate-drain (Miller) part of the gate capacitance",
                 "small-signal, at the device's V*, its channel length and its drain's mid-swing voltage"),
    DeviceFigure("rho_ss", r"\rho_{ss}", "", "C_ss / C_gg, the source's own capacitance (C_gs and its junction, gate and drain at AC "
                 "ground) over the gate's", "small-signal, at the device's V* and channel length, its source at its operating voltage"),
    DeviceFigure("gamma_n", r"\gamma_n", "", "the channel noise coefficient: the drain current noise 4 k T gamma_n g_m",
                 "the white drain-current noise at the device's V* and channel length, in saturation",
                 "gamma, the usual name; alpha in the compact models of UCB/EECS-2016-178, Eq. 4.8"),
    DeviceFigure("f_flicker", r"f_{1/f}", "Hz", "the 1/f corner of the drain-current noise: 4 k T gamma_n g_m (1 + f_flicker / f)",
                 "the drain-current noise spectrum at the device's bias, width and length (a larger gate area lowers it)"),
    DeviceFigure("a_v0", r"A_{v0}", "V/V", "the intrinsic gain g_m r_o = g_m / g_ds",
                 "small-signal, at the device's V*, its channel length and its drain-source voltage"),
    DeviceFigure("v_star", r"V^{*}", "V", "2 I_D / g_m, the inverse of the current efficiency (the overdrive of a square-law device)",
                 "the device's bias; chosen by headroom (small enough) and linearity (large enough)"),
    DeviceFigure("eta_b", r"\eta_b", "", "g_mb / g_m, the body effect's share of the transconductance",
                 "small-signal, at the device's V*, its channel length and its source-body voltage"),
    DeviceFigure("v_th", r"V_{TH}", "V", "the threshold voltage", "at the device's channel length and its source-body voltage"),
    DeviceFigure("a_vt", r"A_{VT}", "V m", "the threshold mismatch coefficient: sigma(V_TH) = A_VT / sqrt(W L) for one device",
                 "a matched pair's measured offsets against gate area"),
    DeviceFigure("g_m_per_w", r"g_m/W", "S/m", "the transconductance per width", "at the device's V* and channel length"),
    DeviceFigure("r_on_w", r"R_{on} W", "ohm m", "a switch's on-resistance times its width",
                 "in triode near V_DS = 0, its gate at the supply, at its channel length",
                 "the triode resistance, which a small-signal switch and its thermal noise 4 k T / R_on read; not r_sw_w, the "
                 "switching figure an edge's delay follows"),
    DeviceFigure("r_sw_w", r"R_{sw} W", "ohm m", "a switch's effective switching resistance times its width: the mean of V/I while "
                 "it pulls its node from the rail to mid-swing, (3/4) V_DD / I_dsat to first order",
                 "in an inverter-discharge testbench at the device class's supply, its gate at the supply, at its channel length",
                 "the equivalent resistance R_eq of a gate-delay model; not r_on_w, the triode figure near V_DS = 0, some 2 to 3 times "
                 "smaller"),
    DeviceFigure("c_d_per_w", r"C_d/W", "F/m", "a switch's drain capacitance per width (its junction and overlap)",
                 "at the output's mid-swing voltage, the device's channel length"),
    DeviceFigure("c_g_per_w", r"C_g/W", "F/m", "a logic gate's input capacitance per width", "at the supply, the device's channel length"),
    DeviceFigure("v_dd", r"V_{DD}", "V", "the supply the topology runs from", "the die's supply for that circuit"),
    DeviceFigure("v_max", r"V_{max}", "V", "the most voltage a device's terminals may hold for its rated lifetime",
                 "the technology's reliability rating for the device type"),
    # -- figures the amplifier, TIA-input and peaking entries add
    DeviceFigure("q_ind", r"Q_{ind}", "", "an on-chip inductor's quality factor omega L / R_s: its series loss resistance R_s at that "
                 "frequency", "the inductor as drawn (its width, turns, metal), read at the frequency the entry names"),
    # -- figures the latch and driver entries add
    DeviceFigure("l_ch", r"L", "m", "the channel length a device is drawn at (its gate area W L sets its mismatch)",
                 "the drawn length of the device type, the one every other figure of that device is read at"),
)

#: the vocabulary of device figures, by name
DEVICE_FIGURES = {d.name: d for d in _FIGURES}

#: each figure's broad physical range, (lowest, highest) in its SI unit, both included: a device table's value outside it is a slip
#: of a unit or a digit, not a technology (a value in fF/um where F/m is meant is 1e9 times too large). The one place these are
#: stated; :func:`linkelf.devices.checks.validate` and the published schema read them.
FIGURE_RANGES = {
    "omega_T": (1e9, 1e13),           # f_T from 0.16 GHz to 1.6 THz
    "rho_dd": (0.05, 3.0),
    "rho_gd": (0.01, 0.9),            # C_gd is a part of C_gg
    "rho_ss": (0.3, 3.0),
    "gamma_n": (0.3, 5.0),            # 2/3 long-channel, about 1 at minimum length, up to 3.5 reported
    "f_flicker": (0.0, 1e10),
    "a_v0": (1.0, 1000.0),
    "v_star": (0.04, 1.0),            # from weak inversion's 2 n k T / q up
    "eta_b": (0.0, 1.0),
    "v_th": (0.0, 2.0),               # a magnitude
    "a_vt": (1e-10, 5e-8),            # 0.1 to 50 mV um
    "g_m_per_w": (10.0, 1e4),         # 10 uS/um to 10 mS/um
    "r_on_w": (1e-5, 0.1),            # 10 ohm um to 100 kohm um
    "r_sw_w": (1e-5, 0.1),
    "c_d_per_w": (1e-11, 1e-8),       # 0.01 to 10 fF/um
    "c_g_per_w": (1e-11, 1e-8),
    "v_dd": (0.3, 12.0),
    "v_max": (0.3, 15.0),
    "q_ind": (0.5, 100.0),
    "l_ch": (3e-9, 1e-5),             # from 3e-9 m to 10 um
}

#: the figures a device table may give apart for the p-channel device (``value_p``): a device's own figures. The rest are one
#: figure for n and p: the class's supply ``v_dd``, its rating ``v_max``, its reading bias ``v_star`` and its drawn length
#: ``l_ch``, and ``q_ind``, an inductor's.
P_CHANNEL_FIGURES = frozenset(DEVICE_FIGURES) - {"v_dd", "v_max", "v_star", "l_ch", "q_ind"}

#: what a device table's optional provenance block may say, each ``{field: (JSON type, meaning)}``, every field
#: optional: where the figures were read, so that a run's record names it beside the table. A tool that extracts a table fills it
#: from its own test bench; the shipped examples leave the process and the kit's version empty
PROVENANCE_FIELDS = {
    "process": ("string", "the process the figures were read in, free text (empty in an example table)"),
    "pdk_version": ("string", "the process design kit's version, free text (empty in an example table)"),
    "corner": ("string", "the process corner the models were read at: TT, SS, FF, SF, FS, or the kit's own name"),
    "temperature_k": ("number", "the temperature the figures were read at, K: a design takes it as its circuits' temperature where "
                                "it states none"),
    "supply_v": ("number", "the supply the test benches ran at, V, where one supply holds for the table (each class's v_dd is its "
                           "own)"),
    "extracted_by": ("string", "the tool that read the figures, with its version"),
    "date": ("string", "the day the figures were read, YYYY-MM-DD"),
}

#: the provenance block's numbers, (lowest, highest) in SI, both included: a value outside is a slip, not a corner
PROVENANCE_RANGES = {
    "temperature_k": (1.0, 700.0),    # from a cryogenic bench to past any rated junction
    "supply_v": FIGURE_RANGES["v_dd"],
}
