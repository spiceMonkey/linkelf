"""The micro-ring co-packaged NRZ reference design's profile: a ring modulator on an external laser's light, NRZ at 53.125 GBd per
wavelength, over 500 m of single-mode fiber to a drop ring, a photodiode, a TIA and a receiver with a digital clock recovery.

A design profile (kind ``"design"``) of one reference design, a lane of an optical compute interconnect of the OCI
type (:mod:`linkelf.profiles.tdec`, ``OCI-1.0-200G-NRZ``): group A's second wavelength, 1310.28 nm, modulated by a carrier-depletion
micro-ring driven straight from a CMOS driver over a hybrid bond, its light from an external laser source shared by four ports; the
other three wavelengths of the group run beside it, passive rings on the transmit bus and aggressors at the receiver's drop ring. It
is LinkElf's own design, judged in the time domain (the ring's resonance is not linear) against a bit error ratio
target and by TDEC against the OCI's transmitter rows. It names parameters, never knobs: the builders read them.

**Where each value comes from** (:data:`DESIGN`, one row per value: value, unit, status, source). The status says what kind of
value it is:

- ``"measured"``: a published measurement of that quantity;
- ``"derived"``: computed from cited values, by a formula (each row says which);
- ``"assumption"``: a modelling choice that no measurement pins, or an industry model's value;
- ``"standard"``: a value the OCI's specification sets;
- ``"design"``: the design's own choice.

**The light's path.** The external laser source's 17 dBm per wavelength (the OCI leaves its power to the implementation) loses
11.72 dB to the ring (:func:`els_path_db`: the polarization-maintaining patch and its connectors, the laser-input coupler, the
polarization error at a 16 dB extinction ratio, a four-way split and its excess, the routing, and 2 dB of attenuation held back),
so 5.28 dBm, 3.37 mW, reaches the ring (:func:`ring_input_w`). The ring's output loses 2.8 dB to TP2, the plant 2.5 dB (its 0.2 dB
multipath penalty a loss only where the link holds no reflections: with them the multipath is their own), and the
receiver 4.1 dB to the photodiode beside the drop ring's own loss, which follows from its linewidth and intrinsic Q
(``demux_fwhm_hz``, ``demux_q_intrinsic``), not set beside them.

**The reflections**: the OCI's transmitter and receiver reflectances (-19 dB each) at the plant's two ends, two
plant connections of -35 dB at 80 m and 330 m with the fiber's own 0.4 dB/km sharing the plant's loss (assumptions: the OCI gives
neither a connection's reflectance nor its place), each module's edge coupler and pigtail connector at -22 dB each, 0.5 m apart
(assumptions whose powers add to the OCI's -19 dB), at the pigtail's own phase, and the OCI's RIN test: 21.4 dB of return loss
(Table 2-2, note 6), its reflector 2 m past the transmitter (an assumption).

**The laser's RIN** (:func:`els_rin_profile`): the OCI's -144 dB/Hz held to 60 GHz, then falling 40 dB a decade, an assumption: a
RIN given white runs to half the sample rate in the time domain (850 GHz at 32 samples per UI), so its noise would grow with the
samples per UI. The spectrum is a :class:`~linkelf.core.noise.optical.laser.RinProfile` of ten points a decade, each segment a
power law, so its integral is the law's.

**The driver's edge** (``driver_edge_s``): the junction's 20 to 80 % edge that the driver, as its circuit (``tx_driver_model``
``"circuit"``), is sized to; at the system level the row is not read. On the 2.5D crossing it is 12.3 ps, derived from the OCI's
17 ps transition time at TP2 less the reference receiver's and the ring's own edges in root sum square. On the 3D crossing it is
10 ps unless the caller gives one: there the least-energy driver solved with its transmit T-coil at 12.3 ps misses two of the OCI's
transmitter rows at TP2, TDEC (3.45 dB against 3.4) and OMA - TDEC (-7.15 against -6.9 dBm), and at 10 ps it meets both
(2.62 dB, -6.32 dBm) for about 2 fJ/b more. A given edge is taken on either crossing.

**The corners** (:data:`CORNERS`): the lock's residual 10 pm either way (``lock_red``, the resonance red of its set point, and
``lock_blue``; of it up to 1 pm the wander the data's light heats into the ring about its balance, 0.15 pm rms and at most 0.5
pm at 0.5 us with a correlation time near 0.2 us, which a lock this slow does not follow: the design holds the ring at its balance
by default), the hot corner of the self-heating coefficient, 160 pm/mW (``hot_k``; it acts only on a link built
with ``thermal=True``: a held ring sits at its balance whatever its coefficient), and the modules' coherent pairs both at
pi (``mpi_worst_phase``), the phase of the eight k pi / 4 that closes the eye the most (the eye at 1e-3 60.5 mV at
pi against 62.6 mV at 0). **The variants** (:data:`VARIANTS`): an under-coupled ring, a 37 ohm driver, a drop ring of 40 or
100 GHz, a one-tap DFE, the loss-shift ratio 0.04, two drifts of the receiver's clock: 50 ppm on the design's 4 MHz loop, and
100 ppm on a loop of 8 MHz, and the neighbours 3 dB above the victim at TP3 (``unequal_lanes``: the OCI lets two lanes' received
OMA differ by up to 3 dB).

**The stressed receiver test** is not this profile's: its numbers, its signal's recipe and its sinusoidal jitter are the stressed
receiver profile ``OCI-1.0-200G-NRZ`` (:mod:`linkelf.profiles.stressed_rx`), run by :mod:`linkelf.system.stressed_rx`. The design
gives the receiver from TP3 on with its neighbours at the aggressor OMA.

**The receiver**: the photodiode as its equivalent circuit, its port the Norton source of R_sh and C_PD,
and a circuit TIA built from its response and its loading over the shunt-feedback topology:
its transimpedance, bandwidth with the photodiode's 25 fF and Q stated, its R_F, A0, f_a and e_n derived (the rows
``tia_r_f_ohm`` to ``tia_e_n_v_per_rthz``, which a changed loading derives again and which are not inputs), its noise its circuit's
calibrated to the averaged 15 pA/sqrt(Hz) and placed as the block's own; its offset loop taken as an AC coupling,
so the slicer sits at the photocurrent's average; the CTLE of the electrical links' form, its zero and first pole at f_b / 4 and its
second at f_b, its DC gains 0 to -7 dB (peaking 0 to 5.3 dB); the slicer with no DFE; a digital bang-bang clock recovery of 4 MHz
all assumptions. The receiver's clock runs at the transmitter's rate in the design's counts
(``rx_clock_offset_ppm`` 0): a drift pulls in before the counts (on 2.5D with no slip, on 3D after one or two slips at
the design power, the 4 MHz loop's slew bound 60 ppm there; the variants above).

**The slicer's comparators**: four interleaved groups (a quarter-rate receiver), each comparator's offset drawn
with 10 mV RMS and trimmed to a 1 mV step, and a minimum overdrive of 1 mV, all assumptions of the order a CMOS slicer's calibration
leaves (:class:`~linkelf.blocks.DecisionFeedback`'s comparators).

**What is not modelled** (each with its estimate where one exists): two-photon and free-carrier absorption in the ring (about
1.4 dB/cm against 93 dB/cm intrinsic, a rough estimate); the junction's carrier dynamics beyond its RC; backscatter splitting; the
coupling's change with the wavelength across the group; polarization beyond the extinction ratio as a loss (one TE ring bank per
polarization after the splitter-rotator); the rings' other resonances (with a 1.99 THz free spectral range they fall 180 to 210
GHz from group B's channels, reached only through the band splitter's leak, for which no public figure exists); the lock's
dynamics (a static set point with its residual a corner); and the module's host side, a separate retimed link.
"""

from __future__ import annotations

import math

import numpy as np

from linkelf.profiles.base import Profile
from linkelf.profiles.design import _ctle_circuit_rows, design_profile
from linkelf.profiles.pam4_pluggable import _derived_rows, _follow_tia

__all__ = ["MRM_CPO_NRZ", "F_BAUD_GBD", "STATUSES", "DESIGN", "SPARAMS", "CORNERS", "VARIANTS", "RDL_WIDTH_TABLE_FILE",
           "mrm_cpo_nrz_profile", "els_path_db", "ring_input_w", "els_rin_profile", "demux_drop_loss_db", "rdl_width_law"]

#: the profile's name
MRM_CPO_NRZ = "nrz-200g-mrm-cpo"
#: the signaling rate of each wavelength, GBd
F_BAUD_GBD = 53.125
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("measured", "derived", "assumption", "standard", "design")

_OCI = "OCI MSA 200G Optical Compute Interconnect Line Interface Specification v1.0 (2026)"
_OWN = "LinkElf's micro-ring co-packaged NRZ reference design, the design's own"
_GR = "Galal and Razavi, IEEE JSSC 38(12), 2003"
_KLEVELAND = "Kleveland et al., IEEE Electron Device Letters 21(8), 2000"
_PATEL = "a 112 Gb/s PAM4 linear TIA with a co-packaged photodiode, IEEE CICC 2022"
_PATEL_J = ("Patel, Sharif-Bakhtiar and Chan Carusone, a 112 Gb/s 4-PAM linear TIA with co-packaged photodiodes, "
            "IEEE JSSC 2022")
_THESIS_UCB = "a PhD thesis, UC Berkeley, UCB/EECS-2016-178 (2016), ch. 4"
_LIU22 = "Z. Liu, C. Li and B. Cheng, J. Semicond. 43(6) 060202 (2022), on Lischke et al., Nature Photonics 15 (2021)"
_XIA26 = "T. Xia et al., arXiv:2612.07112 (2026)"
_CHEN16 = ("H. Chen et al., Opt. Express 24(5), 4622 (2016), an imec silicon-contacted lateral germanium waveguide photodiode, its pad "
           "fitted apart")
_DECLERCQ25 = "Declercq et al., ECOC 2025, an imec 300 mm germanium waveguide photodiode"
_DAUDLIN25 = "Daudlin et al., Nature Photonics 19, 502 (2025), an AIM vertical germanium PIN, its pads given apart"
_SURVEY_PD = "LinkElf's survey of published photodiodes, December 2026"
_HUANG = "Huang et al. (2026), a lateral-junction micro-ring modulator"
_PKG = ("the literature on short routes at a microbump interface: Daudlin et al., Nature Photonics 2025 (pads at 25 um pitch, measured "
        "and simulated); a 2022 IEEE TCPMT field-solver study of microbumps and hybrid bonds; arXiv 2511.10760's compact models")
_SURVEY_PKG = "LinkElf's survey of published 2.5D receive crossings, December 2026"
_SURVEY_TRACES = "LinkElf's survey of published on-chip traces, December 2026"
_RDL = ("LinkElf's own field calculation of the line's cross-section (method of moments and partial-element "
        "inductance): row B, a 4 um copper strip 1 um thick on the third metal over a ground plane on the first, 3 um of oxide, "
        "fitted by the causal law R_dc sqrt(1 + j f / f_d) + j 2 pi f L, within 8 % of the field calculation's loss from 1 to 60 GHz")
_RDL_H1 = ("the same field calculation, line H1: a 2 um copper strip 1 um thick on row B's layers (3 um of oxide over the plane), "
           "62.3 ohm, fitted by the same causal law within 4.7 % of its loss from 1 to 60 GHz; a narrow line, for an electrically short "
           "route that nothing terminates (the TIA's input is no 50 ohm load), its corners line H4 (a 1 um strip 5 um over its "
           "plane, 87.6 ohm) and line A (a 2 um strip 1 um over a plane, 36.8 ohm), the per-length rows moving together as one line")
_TRACE_LAW = ("LinkElf's field calculation of on-chip top-metal routes (the interposer note's method of moments with partial-element "
              "inductance, the plane a perfect conductor): a 2 um line with grounded shields 2 to 3 um either side 136 to 178 fF/mm, a "
              "lone 1 to 3 um line 4 to 6 um over its plane or the substrate 94 to 110 fF/mm, a line 1 to 2 um over a lower plane 137 "
              "to 221 fF/mm; a TIA's input is routed with grounds beside it, so the shielded value; a course's figures agree, about "
              "100 fF/mm for an isolated wire and 160 with close neighbours (MIT OpenCourseWare 6.884, 2005, lecture 4)")
_THESES = ("the mixed-signal equalizers' theses (UCB/EECS-2014-189, a DFE summer's settling; UCB/EECS-2016-178, a driver's FFE and a "
           "loop-unrolled DFE)")
_CIRCUITS = "'circuit' its circuit, derived from that system level and its loading"
#: the common source of the equalizers' circuit rows, read only where the block's model is ``"circuit"``
_AT_CIRCUIT = "read at the circuit level only: "
_FILES = ("LinkElf's micro-ring co-packaged NRZ reference design: the piece as S-parameters, Touchstone file "
          "entries cascaded in its place in signal order (linkelf.blocks.TouchstoneFile); empty, its parametric model")
_TIA_DERIVED = (_OWN + ": derived in closed form from the TIA's response (tia_z_t_ohm over tia_buffer_gain, tia_bandwidth_hz, tia_q) "
                "under its buffer's pole (tia_buffer_pole_ratio) and its loading (tia_quoted_c_pd_f with tia_c_in_f), by "
                "linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response; its e_n calibrated so the "
                "circuit's averaged input noise with the quoted source, through the whole response, is tia_noise_a_per_rthz, R_F at "
                "300 K and tia_i_n_a_per_rthz kept")

#: the receive front end's group at the reference design's rows, by integration: the solve at the defaults step's
#: rows with the photodiode collecting 90 % of the carriers, every member
#: met, seeded with the fronts before it and the three best of a scan of the photodiode's length: the anchored photodiode's length,
#: the receive clamp's sections and the resistance it is designed against, the TIA's input capacitance, its stages' gain, count and pole ratio
#: (``rx_front_values``)
RX_FRONT_VALUES = {
    '2p5d': {
        'pd': {'length_m': 1.2546772463879762e-05},
        'rx_esd': {'sections': 4.0, 'r_design_ohm': 55.18079902922726},
        'tia': {'c_in_f': 5.325176872563245e-14, 'post_gain': 6.530948962483777, 'stages': 4.0, 'stage_pole_ratio': 2.5092634601888597},
    },
    '3d': {
        'pd': {'length_m': 1.8000258611028226e-05},
        'rx_eic': {'sections': 4.0, 'r_design_ohm': 428.89992967836076},
        'tia': {'c_in_f': 2.4660647699301147e-14, 'post_gain': 2.380844684048287, 'stages': 2.0, 'stage_pole_ratio': 1.7365164555672514},
    },
}

#: the rows ``RX_FRONT_VALUES`` were found at, by integration: each row the receive group's solve reads, with a digest of its value
#: (``rx_front_rows``; written by linkelf.system._designs.mrm_cpo_nrz.rx_front_rows at the reference design's rows; the receive
#: side's temperature, 300 K, added, where the die's figures came to be read from a device table; the
#: ``die_*`` names the TIA's figures, read from its table, oci_design_rx, where those rows retired; written
#: again by the defaults step, and for the photodiode's collection)
RX_FRONT_ROWS = {
    '2p5d': {
        'M': 'e29c9c180c', 'die_a_v0': '585348dbd2', 'die_c_gd_ratio': '221764976e', 'die_f_t_hz': '5f4e778e33',
        'die_gamma_cap': 'd2cbad71ff', 'die_gamma_noise': 'd0ff5974b6', 'die_v_star_v': '44896b0936', 'die_vdd_v': '8139b33952',
        'eic_esd_c_f': 'a7de82d36a', 'eic_trace_2p5d_m': '8ea0c6aafd', 'els_wavelength_nm': '4ae8684083',
        'esd_coil_q': '0de7cf39e1', 'esd_coil_q_f_hz': 'a8cdb3a6fb', 'esd_damping': '64765e1814', 'esd_damping_max': 'd0ff5974b6',
        'esd_damping_min': 'b4af4e0d40', 'esd_sections': '4b227777d4', 'f_b': 'c308fb57f5', 'group_wavelengths_nm': 'a5c454e014',
        'integration': '2528e87776', 'pd_anchor_bandwidth_hz': '83fd85548d', 'pd_anchor_c_f': 'd3d41e56db',
        'pd_anchor_dark_current_a': '5fa00a98b6', 'pd_anchor_length_m': '8607e2c23a', 'pd_anchor_r_s_ohm': '12845c8e1f',
        'pd_anchor_responsivity_a_per_w': 'faf3c00099', 'pd_anchor_wavelength_m': '4a531f016f', 'pd_anchor_width_m': '4c64212124',
        'pd_bond_sparams': '2e38e77b22', 'pd_c_contact_per_m': 'cbae4b8f85', 'pd_c_corner': '349eb78051', 'pd_c_f': 'ec677e7862',
        'pd_geometry_free': '3cbc87c768', 'pd_length_m': '8607e2c23a', 'pd_length_max_m': '7a84fa024a',
        'pd_length_min_m': 'eeab3922e1', 'pd_port_r_ohm': 'e9bae7bed3', 'pd_quantum_efficiency': '8139b33952',
        'pd_topology': 'd01b4ad5eb', 'pic_pad_c_f': '73ac371bbf', 'pic_trace_2p5d_m': '8ea0c6aafd', 'rdl_tan_delta': '8d938122d3',
        'rx_esd_topology': 'd29d56f736', 'rx_groups': 'd745cde03e', 'rx_rdl_c_f_per_mm': 'e5a964e44d',
        'rx_rdl_l_h_per_mm': 'ea971a9252', 'rx_rdl_length_mm': 'a976726b1d', 'rx_rdl_r_dc_ohm_per_mm': 'cad7531a5d',
        'rx_rdl_skin_corner_hz': 'c3f99e37af', 'rx_temperature_k': 'a970559125', 'rx_trace_corner': '349eb78051',
        'tia_bandwidth_hz': '5d90e837d6', 'tia_buffer_gain': 'fbd04e1aae', 'tia_buffer_pole_ratio': '9f29a13043',
        'tia_c_fixed_f': '450c457dcb', 'tia_c_in_f': 'a7de82d36a', 'tia_c_in_max_f': '737dd8aef0', 'tia_c_in_min_f': 'fcdc333378',
        'tia_c_rf_par_f': '6b2293f6b9', 'tia_c_wire_f': 'ad865fff57', 'tia_i_n_a_per_rthz': '8aed642bf5',
        'tia_load_c_f': 'a7de82d36a', 'tia_noise_a_per_rthz': '24f16d3455', 'tia_noise_excess': 'c02a87b566',
        'tia_post_gain_max': 'e38e216cb5', 'tia_power_max_w': '312b95ee5a', 'tia_q': '3c831709a4',
        'tia_quoted_c_pd_f': 'f6da0299fa', 'tia_shape_tolerance_db': 'd0ff5974b6', 'tia_stage_pole_ratio': 'b8736b9999',
        'tia_stage_pole_ratio_max': 'fbd04e1aae', 'tia_stage_pole_ratio_min': '9f29a13043', 'tia_stage_topology': '7d308f0017',
        'tia_stages': 'd4735e3a26', 'tia_stages_max': 'e7f6c01177', 'tia_z_t_ohm': '9ed67f8751', 'trace_c_f_per_mm': 'ce9a41c96f',
        'trace_l_h_per_mm': '8ae6eee937', 'trace_r_dc_ohm_per_mm': 'a19a158434', 'trace_skin_corner_hz': 'e0c7f3adfb',
        'trace_tan_delta': '8d938122d3', 'tx_bond_sparams': '2e38e77b22', 'tx_pad_sparams': '2e38e77b22', 'ubump_c_f': 'fcdc333378',
        'ubump_l_h': 'f4713f9c10', 'ubump_r_ohm': '773a15ec53',
    },
    '3d': {
        'M': 'e29c9c180c', 'die_a_v0': '585348dbd2', 'die_c_gd_ratio': '221764976e', 'die_f_t_hz': '5f4e778e33',
        'die_gamma_cap': 'd2cbad71ff', 'die_gamma_noise': 'd0ff5974b6', 'die_v_star_v': '44896b0936', 'die_vdd_v': '8139b33952',
        'eic_trace_3d_m': 'eeab3922e1', 'els_wavelength_nm': '4ae8684083', 'esd_coil_q': '0de7cf39e1',
        'esd_coil_q_f_hz': 'a8cdb3a6fb', 'esd_damping': '64765e1814', 'esd_damping_max': 'd0ff5974b6',
        'esd_damping_min': 'b4af4e0d40', 'esd_sections': '4b227777d4', 'f_b': 'c308fb57f5', 'group_wavelengths_nm': 'a5c454e014',
        'hb_bond_c_f': '883fed5d7c', 'hb_bond_l_h': 'd4b4467b75', 'hb_esd_c_f': '37f0b23488', 'hb_pad_c_f': '6b2293f6b9',
        'integration': '8e77624e61', 'pd_anchor_bandwidth_hz': '83fd85548d', 'pd_anchor_c_f': 'd3d41e56db',
        'pd_anchor_dark_current_a': '5fa00a98b6', 'pd_anchor_length_m': '8607e2c23a', 'pd_anchor_r_s_ohm': '12845c8e1f',
        'pd_anchor_responsivity_a_per_w': 'faf3c00099', 'pd_anchor_wavelength_m': '4a531f016f', 'pd_anchor_width_m': '4c64212124',
        'pd_bond_sparams': '2e38e77b22', 'pd_c_contact_per_m': 'cbae4b8f85', 'pd_c_corner': '349eb78051', 'pd_c_f': 'ec677e7862',
        'pd_geometry_free': '3cbc87c768', 'pd_length_m': '8607e2c23a', 'pd_length_max_m': '7a84fa024a',
        'pd_length_min_m': 'eeab3922e1', 'pd_port_r_ohm': 'e9bae7bed3', 'pd_quantum_efficiency': '8139b33952',
        'pd_topology': 'd01b4ad5eb', 'pic_trace_3d_m': 'eeab3922e1', 'rx_esd_topology': 'd29d56f736', 'rx_groups': '748814630d',
        'rx_temperature_k': 'a970559125', 'rx_trace_corner': '349eb78051', 'tia_bandwidth_hz': '5d90e837d6',
        'tia_buffer_gain': 'fbd04e1aae', 'tia_buffer_pole_ratio': '9f29a13043', 'tia_c_fixed_f': '450c457dcb',
        'tia_c_in_f': 'a7de82d36a', 'tia_c_in_max_f': '737dd8aef0', 'tia_c_in_min_f': 'fcdc333378', 'tia_c_rf_par_f': '6b2293f6b9',
        'tia_c_wire_f': 'ad865fff57', 'tia_i_n_a_per_rthz': '8aed642bf5', 'tia_load_c_f': 'a7de82d36a',
        'tia_noise_a_per_rthz': '24f16d3455', 'tia_noise_excess': 'c02a87b566', 'tia_post_gain_max': 'e38e216cb5',
        'tia_power_max_w': '312b95ee5a', 'tia_q': '3c831709a4', 'tia_quoted_c_pd_f': 'f6da0299fa',
        'tia_shape_tolerance_db': 'd0ff5974b6', 'tia_stage_pole_ratio': 'b8736b9999', 'tia_stage_pole_ratio_max': 'fbd04e1aae',
        'tia_stage_pole_ratio_min': '9f29a13043', 'tia_stage_topology': '7d308f0017', 'tia_stages': 'd4735e3a26',
        'tia_stages_max': 'e7f6c01177', 'tia_z_t_ohm': '9ed67f8751', 'trace_c_f_per_mm': 'ce9a41c96f',
        'trace_l_h_per_mm': '8ae6eee937', 'trace_r_dc_ohm_per_mm': 'a19a158434', 'trace_skin_corner_hz': 'e0c7f3adfb',
        'trace_tan_delta': '8d938122d3', 'tx_bond_sparams': '2e38e77b22', 'tx_pad_sparams': '2e38e77b22',
    },
}

#: the driver's edge at the junction on the 3D crossing (``integration`` ``"3d"``) where the caller gives none: a design choice
#: beside the 2.5D crossing's derived 12.3 ps (:data:`DESIGN`'s ``driver_edge_s``), chosen in :func:`mrm_cpo_nrz_profile`
_DRIVER_EDGE_3D = (10e-12, "s", "design", _OWN + ": the 3D crossing's edge at the junction, 10 ps, faster than the 12.3 ps derived "
                   "from the OCI's 17 ps transition time (Table 2-2), which the 2.5D crossing keeps: on the hybrid bond the least-energy "
                   "driver co-optimized with its transmit T-coil at 12.3 ps (4.9 um a side, 34.3 fJ/b, its output resistance 246 ohm) "
                   "misses two of the OCI's transmitter rows at TP2, TDEC (3.45 dB against at most 3.4) and OMA - TDEC (-7.15 "
                   "against at least -6.9 dBm); at 10 ps it meets both (2.62 dB and -6.32 dBm) for about 2 fJ/b more (36.6 fJ/b); "
                   "the 2.5D crossing's co-optimized driver meets TDEC at 12.3 ps (2.41 dB). A given driver_edge_s is taken on "
                   "either crossing")

#: the CTLE's circuit rows that a default run does not reach (the completeness audit's section 6): on by name,
#: inert while ctle_topology is None (the system level has no circuit to draw noise or compress)
_INERT = {k: "; inert while ctle_topology is None: the CTLE at its system level has no circuit " + what + " to run"
          for k, what in (("ctle_circuit_noise", "noise"), ("ctle_circuit_compression", "large-signal law"))}

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (F_BAUD_GBD, "GBd", "standard", _OCI + ", Table 2-1: the optical signaling rate of each wavelength"),
    "n_levels": (2, "", "standard", _OCI + ", Table 2-1: NRZ"),
    "DER_0": (2.4e-4, "", "standard", _OCI + ", Table 2-3 note 2: the bit error ratio the receiver's sensitivity is read at"),
    "M": (32, "", "design", _OWN + ": samples per UI of the end-to-end link, the time domain's default"),
    "tdec_samples_per_ui": (64, "", "design", _OWN + ": the TDEC run's grid, finer than the link's, so each 0.04 UI histogram "
                                                     "holds two or three columns"),
    "test_pattern": ("PRBS31", "", "standard", _OCI + ", Table 2-3: the receiver sensitivity's test pattern"),
    "tx_jitter_mode": ("edge", "", "design", _OWN + ": the transmitter's jitter moves the driver's edges"),
    "tx_rj_ui": (0.01, "UI", "assumption", "the OCI gives no transmitter jitter; 0.01 UI RMS (188 fs), the electrical NRZ reference "
                                           "link's"),
    "rx_clock_rj_ui": (0.005, "UI", "assumption", "the receiver's sampling clock's random jitter, which the loop does not track; "
                                                 "with cdr_pi_model 'circuit', that of the clock before the interpolator"),
    "tx_dcd_ui": (0.0, "UI", "assumption", _OWN + ": the even-odd jitter at the driver's output, peak to peak, from the serializer's "
                  "half-rate clock's duty-cycle error (a DutyCycle); 0 so no recorded figure moves; "
                  "0.02 UI in the variant tx_dcd_pj: a 1 % duty-cycle error left on the half-rate clock after its correction (pp = |1 - 2 d|), an "
                  "assumption, no open source measures a ring transmitter's; the driver's own rise-fall skew is another mechanism, its circuit's "
                  "(tx_driver_model 'circuit')"),
    "tx_pj_ui": (0.0, "UI", "assumption", _OWN + ": a periodic jitter at the driver's output, zero to peak, a supply's tone through "
                 "the driver's delay or a clock's spur (a PeriodicJitter); 0 so no recorded figure moves; "
                 "0.0245 UI in the variant tx_dcd_pj: 46.1 fs per mV of tone measured on a five-buffer CMOS clock path at "
                 "0.8 V (Mo et al., IEEE OJ-SSCS 2021) times a 10 mV tone, 0.46 ps, over the 18.8 ps UI; a stated number at both levels, "
                 "the driver as its circuit too (with no clock path's circuit the supply's tone is not modelled, so the "
                 "circuit derives none; its supply sensitivity times tx_supply_tone_v is reported beside it)"),
    "tx_pj_hz": (300e6, "Hz", "assumption", _OWN + ": the periodic jitter's frequency, the supply tone's: 300 MHz, the tone Mo et al. (IEEE OJ-SSCS 2021) inject, a "
                 "power network's resonance being at tens to hundreds of MHz; above the 4 MHz clock recovery, so the receiver does not "
                 "track it"),
    # the external laser source and its path to the ring
    "els_wavelength_nm": (1310.28, "nm", "standard", _OCI + ", Table 2-6: group A's wavelength 1 (+-0.2 nm)"),
    "group_wavelengths_nm": ((1308.0, 1310.28, 1312.58, 1314.88), "nm", "standard", _OCI + ", Table 2-2: group A's four wavelengths"),
    "els_power_dbm": (17.0, "dBm", "assumption", "a high-power external laser class; the OCI leaves the power to the implementation "
                                                 "(Table 2-6 note 1)"),
    "els_rin_db_per_hz": (-144.0, "dB/Hz", "standard", _OCI + ", Table 2-6: the laser's RIN at most, measured at its -26 dB "
                                                       "return-loss tolerance (note 3); held to els_rin_corner_hz"),
    "els_rin_corner_hz": (60e9, "Hz", "assumption", _OWN + ": where the laser's RIN starts to fall (module notes)"),
    "els_rin_rolloff_db_per_decade": (40.0, "dB/decade", "assumption", _OWN + ": the RIN's fall above its corner"),
    "els_rin_points_per_decade": (10, "", "design", _OWN + ": the RIN spectrum's points a decade above its corner"),
    "els_rin_end_hz": (10e12, "Hz", "design", _OWN + ": the RIN spectrum's last point, beyond half the sample rate at 128 samples "
                                                     "per UI (3.4 THz); the level is held flat past it"),
    "els_linewidth_hz": (1e6, "Hz", "standard", _OCI + ", Table 2-6: the laser's linewidth at most"),
    "els_per_db": (16.0, "dB", "standard", _OCI + ", Table 2-6: the polarization extinction ratio at least"),
    "pmf_loss_db": (1.0, "dB", "assumption", "the polarization-maintaining patch and its two connectors; no published connector figure"),
    "laser_coupler_loss_db": (1.5, "dB", "assumption", _OWN + ": the laser-input edge coupler"),
    "per_loss_db": (0.2, "dB", "derived", "the light in the other polarization at the extinction ratio els_per_db, 10 log10(1 + "
                                          "10^(-1.6)) = 0.11 dB, rounded up"),
    "split_ways": (4, "", "assumption", _OWN + ": four ports from one laser input"),
    "split_excess_db": (0.5, "dB", "assumption", _OWN + ": the splitter's excess loss"),
    "route_in_loss_db": (0.5, "dB", "assumption", _OWN + ": the routing on the chip to the ring"),
    "els_attenuation_db": (2.0, "dB", "assumption", _OCI + ", Table 2-6 note 1: the source's power can be lowered on request; 2 dB "
                                                    "held back, the size the implementation's"),
    # the driver and its path to the junction
    "driver_swing_vpp": (2.0, "V", "assumption", "the swing across the junction; 1.6 to 2 Vpp measured on fast rings"),
    "ring_bias_v": (1.0, "V", "assumption", "the junction's reverse bias: the swing runs 0 to 2 V reverse"),
    "driver_ohm": (50.0, "ohm", "assumption", "the CMOS driver's output resistance; no published figure (37 ohm a variant)"),
    # the driver as its circuit: off by default, the system level's driver_ohm behind an ideal step
    "tx_driver_model": ("system", "", "design", _OWN + ": the driver at its system level ('system': driver_ohm behind an ideal step) or "
                        "as its circuit ('circuit': tx_driver_topology built from the swing, driver_edge_s and the crossing's loading, "
                        "its output resistance, its own drains, its pre-driver's pole, its rails and its rise-fall skew in the run"
                        ", off by default; its loading is a ladder, the transmit pad's network one of its branches, a bridged T-coil "
                        "exactly, co-optimized with the circuit's width so the junction's step meets the edge and, "
                        "through the OCI's reference receiver, settles within 1 % by 2 UI at the least energy)"),
    "tx_driver_topology": ("push-pull", "", "design", _OWN + ": the circuit's topology, one of 'inverter' (on the core supply), "
                           "'stack' (a switch and a cascode at a fixed bias in each half, up to 2 v_max - v_th), 'thick inverter', "
                           "'push-pull' (the ring's two terminals driven in antiphase, each side tx_driver_side at half the swing); "
                           "'push-pull' with cascode sides by default (the single-ended stack holds no more "
                           "than 1.51 V on the design's devices, so 2.0 Vpp is the push-pull's, each side 1.0 V)"),
    "driver_sizing": ("exact", "", "design", _OWN + ": the circuit's width from its exact edge at the junction ('exact': the "
                      "narrowest width whose switch-level ladder's step through the crossing gives driver_edge_s) or from the closed "
                      "form's Elmore delay ('closed form', the start, safe-side by some three times on the 2.5D line)"),
    "tx_driver_side": ("stack", "", "design", _OWN + ": a push-pull driver's sides, 'inverter', 'stack' or 'thick inverter'"),
    "driver_edge_s": (12.3e-12, "s", "derived", _OCI + ", Table 2-2: the transition time at TP2 at most, 17 ps (on SSPR, 20 to 80 % of "
                      "the rising and the falling edge, its note 5), less the reference receiver's "
                      "own 20 to 80 % (8.9 ps, its fourth-order Bessel-Thomson at 26.5625 GHz) and the ring's photon lifetime's (7.7 ps, "
                      "ln 4 over 2 pi times its 28.6 GHz half-width), in root-sum-square: the junction's 20 to 80 % edge the row leaves "
                      "the drive, its single-pole equivalent (the circuit's Elmore delay times ln 4) the circuit is sized to ("
                      "an estimate); the 2.5D crossing's: the 3D crossing's is 10 ps unless given (module notes, the driver's edge)"),
    "driver_fanout": (2.0, "", "assumption", _OWN + ": the pre-driver's last stage's fanout, its load over its input: a driver's "
                      "taper ends in a low fanout for a fast gate edge (2 to 4)"),
    "driver_c0_f": (2e-15, "F", "assumption", _OWN + ": the pre-driver chain's first input, a small inverter's, from which it tapers"),
    "driver_n_max": (4, "", "design", _OWN + ": the most devices in series a stack takes"),
    "driver_pn_mismatch": (0.1, "", "assumption", "the pull-up's and the pull-down's resistances apart over their mean, a skewed "
                           "process corner's after sizing (0 to 0.2): the circuit's rise-fall skew follows from it"),
    "tx_supply_tone_v": (0.0, "V", "assumption", _OWN + ": a tone on each driver supply domain, zero to peak, at tx_pj_hz; the circuit's "
                         "supply sensitivity times it is reported as the periodic jitter it would make, not applied ("
                         "no clock path's circuit, the supply's tone not modelled; tx_pj_ui is the run's); 0 so no figure moves; "
                         "10 mV in the variant tx_dcd_pj, a power network's resonance holding tens of mV at tens to hundreds of MHz "
                         "(Mo et al., IEEE OJ-SSCS 2021)"),
    "pad_c_f": (36e-15, "F", "measured", "the modulator's pad, via " + _HUANG),
    "bond_c_f": (10e-15, "F", "assumption", "the hybrid bond and the driver's output: 7.2 fF for the bond (simulated) and the rest"),
    "bond_l_h": (15e-12, "H", "assumption", "the hybrid bond's inductance; 10 to 20 pH, no primary value"),
    "junction_r_ohm": (60.0, "ohm", "assumption", "the junction's series resistance, inside the 16 to 386 ohm measured"),
    "junction_c_f": (15e-15, "F", "assumption", "the junction's capacitance, inside the 6.6 to 20 fF measured"),
    # the ring
    "ring_radius_m": (6e-6, "m", "assumption", "a measured 6 um lateral ring, via " + _HUANG),
    "ring_group_index": (4.0, "", "derived", "an 11.1 nm free spectral range measured on the same geometry, via " + _HUANG),
    "ring_q_loaded": (4000.0, "", "assumption", "inside the 2,500 to 5,500 measured; a 57.2 GHz linewidth at 1310.28 nm"),
    "ring_q_intrinsic": (9000.0, "", "assumption", "a doped ring of about 93 dB/cm; over-coupled, Q_i / Q_c 1.25"),
    "ring_coupling": ("over", "", "assumption", "over-coupled, stated; under-coupled a variant"),
    "ring_detuning_hw": (0.6, "", "derived", "the resonance, hot, red of the laser by this many half-widths at the bias: the OMA's "
                                             "largest at this swing, under 1 dB of peaking at 0.58 to 0.62 (" + _HUANG + ")"),
    "ring_shift_pm_per_v": (29.0, "pm/V", "derived", "the resonance's shift per volt at the bias, on the abrupt junction's law: a 30 "
                                                     "pm/V average over 0 to 2 V reverse; 27 to 33 pm/V measured (" + _HUANG + ")"),
    "ring_shift_law": ("abrupt", "", "design", _OWN + ": the shift on the abrupt junction's square-root law"),
    "ring_built_in_v": (1.0, "V", "assumption", "the junction's built-in voltage, doping near 1e18; the law's 1.7 times steeper "
                                                "slope at 0 V than at 2 V"),
    "ring_loss_shift_ratio": (0.06, "", "derived", "the loss's move per unit of the resonance's, q = lambda d alpha / (4 pi d n) at "
                                                   "1310 nm (0.074 measured near 1587 nm scaled with the wavelength; "
                                                   "0.04 a variant)"),
    "ring_self_heating_pm_per_mw": (136.0, "pm/mW", "derived", "the resonance's shift per mW the ring absorbs: 134 pm per mW of bus "
                                                              "power on resonance (" + _HUANG + ", simulated) over the 0.99 absorbed "
                                                              "there; 160 the hot corner"),
    "ring_heater_nm_per_mw": (0.16, "nm/mW", "measured", "the heater's efficiency with no undercut, via " + _HUANG),
    "ring_thermal_tau_s": (0.5e-6, "s", "assumption", "the ring's thermal time constant, the long end of 1.6 ns to 0.5 us ("
                                                      "a one-pole thermal state)"),
    "lock_offset_pm": (0.0, "pm", "design", _OWN + ": the lock's residual, the resonance red of its set point by this much (the lock "
                                                   "corners' +-10 pm, of it up to 1 pm the ring's self-heating wander"
                                                   ")"),
    # the transmitter to TP2, the plant and the receiver to the photodiode
    "tx_bus_loss_db": (0.5, "dB", "assumption", "the transmit bus past three detuned rings and its waveguide"),
    "bidi_tx_loss_db": (0.5, "dB", "assumption", "the band splitter on the transmit side; no published value for an OCI engine"),
    "out_coupler_loss_db": (1.5, "dB", "assumption", _OWN + ": the output edge coupler"),
    "tx_pigtail_loss_db": (0.3, "dB", "assumption", _OWN + ": the pigtail and its connector on the transmit side"),
    "fiber_length_m": (500.0, "m", "standard", _OCI + ", Table 2-5: SMF-28"),
    "plant_loss_db": (2.5, "dB", "standard", _OCI + ", Table 2-5: the plant's loss at most, mostly its connectors"),
    "mpi_penalty_db": (0.2, "dB", "standard", _OCI + ", Table 2-5: the multipath interference penalty, taken as a loss where the "
                                               "link holds no reflections (with them, the multipath is their own)"),
    # the reflections
    "tx_reflectance_db": (-19.0, "dB", "standard", _OCI + ", Table 2-2: the transmitter's data path reflectance at most (Tx_data_Ref), "
                                                    "looking into it from the data path's egress"),
    "rx_reflectance_db": (-19.0, "dB", "standard", _OCI + ", Table 2-3: the receiver's reflectance at most (Rx_Ref)"),
    "plant_connection_positions_m": ((80.0, 330.0), "m", "assumption", "the plant's connections between the two modules (patch "
                                                                       "panels), from the transmitter's end: uneven, so that no two of "
                                                                       "the plant's pairs share a round trip within 80 m of fiber and "
                                                                       "their copies are near independent; the OCI gives none"),
    "plant_fiber_loss_db_per_km": (0.4, "dB/km", "assumption", "the fiber's own loss at 1310 nm, its share of the plant's loss; the "
                                                              "rest the connections', shared evenly"),
    "connection_reflectance_db": (-35.0, "dB", "assumption", "each plant connection's reflectance; the OCI states none"),
    "module_reflectance_db": (-22.0, "dB", "assumption", "each of a module's two reflections inside it, its edge coupler's and its "
                                                         "pigtail connector's: two equal ones, whose powers add to the OCI's -19 dB"),
    "pigtail_length_m": (0.5, "m", "assumption", "a module's fiber pigtail, from its coupler to its connector"),
    "module_reflection_phase_rad": ("carrier", "rad", "design", _OWN + ": the round-trip phase of a module's pair, a pair short enough "
                                                                  "to be coherent: 'carrier', the pigtail's own; a corner sets the "
                                                                  "worst"),
    "rin_test_return_loss_db": (21.4, "dB", "standard", _OCI + ", Table 2-2 note 6: RIN_OMA measured with 21.4 dB of return loss"),
    "rin_test_reflector_m": (2.0, "m", "assumption", "the RIN test's reflector, a patch cord's length past the transmitter's connector"),
    "dispersion_ps_per_nm": ((-0.9, 1.7), "ps/nm", "standard", _OCI + ", Table 2-5: the plant's dispersion at its two ends"),
    "fiber_zero_dispersion_wavelength_nm": (1312.0, "nm", "assumption", "a nominal SMF-28 near its band's centre; the link's "
                                                                        "nominal dispersion (the plant's extremes a variant)"),
    "fiber_zero_dispersion_slope_ps_per_nm2_km": (0.092, "ps/nm^2/km", "assumption", "SMF-28's zero-dispersion slope at most"),
    "rx_pigtail_loss_db": (0.3, "dB", "assumption", _OWN + ": the pigtail and its connector on the receive side"),
    "in_coupler_loss_db": (1.5, "dB", "assumption", _OWN + ": the input edge coupler"),
    "psr_loss_db": (0.5, "dB", "assumption", _OWN + ": the polarization splitter-rotator, one ring bank per polarization"),
    "bidi_rx_loss_db": (0.5, "dB", "assumption", "the band splitter on the receive side"),
    "rx_waveguide_loss_db": (0.3, "dB", "assumption", _OWN + ": the waveguide to the photodiode"),
    "demux_fwhm_hz": (57.2e9, "Hz", "assumption", "the drop ring's linewidth, the modulator ring's; 40 and "
                                                  "100 GHz variants"),
    "demux_q_intrinsic": (40000.0, "", "assumption", "an undoped filter ring (a lightly doped one measured 39,000); its drop loss "
                                                     "follows from it and the linewidth"),
    # the photodiode, the TIA and the receiver
    "pd_responsivity_a_per_w": (0.9, "A/W", "measured", "a germanium photodiode's, 0.93 A/W measured (Samanta)"),
    "pd_bandwidth_hz": (56e9, "Hz", "assumption", "the photodiode's bandwidth into 50 ohm, its RC with pd_port_c_f included; the "
                                                 "transit term follows from it"),
    "pd_port_c_f": (25e-15, "F", "assumption", "the photodiode with its bond and pad, 15 fF and 10 fF, carried by its output port"),
    "pd_port_r_ohm": (1e4, "ohm", "assumption", "the photodiode's shunt resistance, the silicon-photonics pluggable's"),
    "pd_dark_current_a": (20e-9, "A", "assumption", "a germanium photodiode's dark current of the order measured, negligible beside "
                                                    "the TIA's noise"),
    "pd_bond_l_h": (15e-12, "H", "assumption", "the hybrid bond from the photodiode to the TIA, the transmitter's bond (bond_l_h)"),
    "tia_z_t_ohm": (2000.0, "ohm", "assumption", "the receiver's transimpedance through its output buffer, 66 dB ohm, of the order a "
                                                 "CMOS optical receiver at this rate gives before its slicer; no published figure for "
                                                 "this design"),
    "tia_bandwidth_hz": (35e9, "Hz", "assumption", "the TIA's bandwidth with the photodiode's capacitance, Buscaino 2021's model value; "
                                                   "quoted with its source (tia_quoted_c_pd_f)"),
    "tia_noise_a_per_rthz": (15e-12, "A/rtHz", "assumption", "the TIA's input-referred noise: an assumed system-model value "
                                                             "(Buscaino 2021, Sec. V-A), not a measured TIA; the circuit's averaged "
                                                             "input noise with its quoted source through its whole response"
                                                             "; f_T,eff / gamma 53 GHz at tia_c_in_f, inside "
                                                             "the published 22 to 104 GHz (LinkElf's survey of published TIAs)"),
    "tia_i_n_a_per_rthz": (0.0, "A/rtHz", "assumption", "the amplifier's input current noise, none (a field-effect input)"),
    "tia_quoted_c_pd_f": (25e-15, "F", "derived", "the source the TIA's figures are quoted with: the photodiode's capacitance, "
                                                  "pd_port_c_f (its bandwidth includes it)"),
    "tia_c_in_f": (20e-15, "F", "assumption", "the amplifier's input capacitance with its pad, of the order a CMOS inverter TIA's "
                   "(published TIAs: 10 to 30 fF at a 3D or monolithic attach); a co-design's seed"),
    # the package's crossings, driver to ring and photodiode to TIA: each capacitance once
    "integration": ("2p5d", "", "design", _OWN + ": the package: '2p5d' the dies side by side on a "
                    "silicon interposer, each crossing a microbump, a redistribution line and a microbump; '3d' the electronic die "
                    "hybrid-bonded face to face onto the photonic one; 'recorded' an earlier form of the crossing (pad_c_f, "
                    "bond_c_f, bond_l_h, pd_port_c_f, pd_bond_l_h), microbump-scale values kept for comparison"),
    "pd_c_f": (15e-15, "F", "derived", "the photodiode's own capacitance: pd_port_c_f less its 10 fF of bond and pad (the profile's "
                                       "split), which the package's crossing gives instead"),
    "pic_pad_c_f": (6e-15, "F", "derived", "2.5D, both crossings: the photonic die's pad and its via stack at a 40 to 55 um microbump "
                    "interface, its bump apart (ubump_c_f): a 25 um disk 4 to 6 um over the die's substrate gives 5.4 to 7.1 fF, and the "
                    "3 fF measured on a smaller pad at 25 um pitch (Daudlin et al., Nature Photonics 2025) scaled to a 25 um pad 5 to "
                    "8 fF; 3 fF (that measured pad) to 8 fF (a 30 um pad at 55 um pitch with its vias); " + _SURVEY_PKG),
    "ubump_c_f": (12e-15, "F", "derived", "2.5D, both crossings: a microbump with its landing pad on the interposer, one at each end "
                  "of each line (one bump on both crossings): at 40 um pitch the bump's body about 3 fF to its "
                  "grounded neighbours (parallel cylinders 20 um across and 20 um tall in underfill) and a 25 um landing 3 um over the "
                  "line's plane about 9 fF (a disk over a plane); 5 fF (a 25 to 36 um pitch, a 15 um landing) to 27 fF (55 um pitch, "
                  "the plane 1 um under the landing), inside the under 25 to 30 fF quoted for whole microbump interfaces (Abrams et "
                  "al., JLT 2020); the landing's ground the least certain part (about 4 fF with the plane voided under it); "
                  + _SURVEY_PKG),
    "ubump_l_h": (10e-12, "H", "assumption", "2.5D, both crossings: a microbump's series inductance with a nearby return, an "
                                             "inference from its geometry (3 to 30 pH; 1.7 ohm at 26.6 GHz); " + _SURVEY_PKG),
    "ubump_r_ohm": (0.03, "ohm", "measured", "2.5D, both crossings: a microbump's series resistance, 5 to 100 mohm simulated (40 mohm at "
                                             "25 um pitch in a field solver, 4.6 to 32 mohm in a compact model); " + _SURVEY_PKG
                                             + "; " + _PKG),
    "eic_pad_c_f": (10e-15, "F", "measured", "2.5D: the electronic die's pad on the transmit crossing (the TIA's input, tia_c_in_f, "
                                             "holds its own pad, so the receive crossing adds none), 6 to 12 fF: 6 fF "
                                             "extracted at 25 um pitch, a 25 um pad 6 to 9 fF with the metals under it voided and up "
                                             "to 21 fF over a metal 1 to 2 um below; " + _SURVEY_PKG + "; " + _PKG),
    "eic_esd_c_f": (20e-15, "F", "assumption", "2.5D, both crossings: the electronic die's ESD clamp at each pad with its wiring "
                    "(one clamp on both crossings): a clamp of about 15 fF for the 30 V CDM that die-to-die "
                    "interfaces target (UCIe's advanced package, the industry council's die-to-die roadmap), which silicon-proven "
                    "local clamps of 7 to 15 fF and the diode areas a compact study needs at 30 V CDM (9 to 30 fF at an assumed 0.5 to "
                    "1.5 fF/um^2) support, and about 5 fF of wiring, an inference; 7 fF (the smallest such clamp quoted; 0 for an input "
                    "with none, as several published TIAs have) to 50 fF (a 50 V CDM, 250 V HBM clamp, the BoW specification's level, "
                    "with its wiring); the clamp's capacitance in each pad's network, and what a T-coil is "
                    "designed against where it is sized from the rows; the co-designed receive network's sizes (rx_front_values) are "
                    "found at this row: a change makes them stale (rx_front_rows, rx_front_stale); " + _SURVEY_PKG),
    "rdl_length_mm": (0.5, "mm", "design", _OWN + ": 2.5D: the redistribution line on the transmit crossing (and the receive "
                                                  "crossing's where rx_rdl_length_mm is None), the front ends at the dies' facing edges"),
    "rdl_r_dc_ohm_per_mm": (5.15, "ohm/mm", "derived", "2.5D: the transmit line's resistance at DC (and the receive line's where "
                                                       "rx_rdl_r_dc_ohm_per_mm is None), the strip's and the plane's, " + _RDL),
    "rdl_skin_corner_hz": (4.91e9, "Hz", "derived", "2.5D: the transmit line's law's f_d, where the skin effect starts (and the receive "
                                                    "line's where rx_rdl_skin_corner_hz is None), " + _RDL),
    "rdl_l_h_per_mm": (0.324e-9, "H/mm", "derived", "2.5D: the transmit line's inductance at high frequency (Z0 48.7 ohm lossless; and "
                                                    "the receive line's where rx_rdl_l_h_per_mm is None), " + _RDL),
    "rdl_c_f_per_mm": (137e-15, "F/mm", "derived", "2.5D: the transmit line's capacitance (and the receive line's where "
                                                   "rx_rdl_c_f_per_mm is None), " + _RDL),
    "rdl_tan_delta": (0.002, "", "assumption", "2.5D, both lines: the oxide's loss tangent (0.001 to 0.002; a polymer route about "
                                               "0.01); " + _SURVEY_PKG),
    "rx_rdl_length_mm": (0.35, "mm", "design", "2.5D: the receive crossing's line, landing to landing (None: "
                         "rdl_length_mm): a die gap of 150 um (100 to 200 um, the spacing an assembly on a bridge or a common substrate "
                         "holds, US patent 10,192,810) and about 100 um from each die's edge to its first signal bump; 0.2 mm (a 100 um "
                         "gap, 50 um to each first bump) to 1.0 mm (a route past the first rows or around a neighbour); the published "
                         "side-by-side receive routes are 250 to 600 um; " + _SURVEY_PKG),
    "rx_rdl_r_dc_ohm_per_mm": (10.18, "ohm/mm", "derived", "2.5D: the receive line's resistance at DC, the strip's and the plane's "
                               "(None: rdl_r_dc_ohm_per_mm), 20.13 to 10.33 with its capacitance's corners, " + _RDL_H1),
    "rx_rdl_skin_corner_hz": (9.81e9, "Hz", "derived", "2.5D: the receive line's law's f_d (None: rdl_skin_corner_hz), "
                              "24.1 to 6.50 GHz with its capacitance's corners, " + _RDL_H1),
    "rx_rdl_l_h_per_mm": (0.418e-9, "H/mm", "derived", "2.5D: the receive line's inductance at high frequency (None: "
                          "rdl_l_h_per_mm), 0.590 to 0.247 nH/mm with its capacitance's corners, " + _RDL_H1),
    "rx_rdl_c_f_per_mm": (107e-15, "F/mm", "derived", "2.5D: the receive line's capacitance to its plane (None: "
                          "rdl_c_f_per_mm), 76 fF/mm (H4) to 182 (A), " + _RDL_H1 + "; " + _SURVEY_PKG),
    "rdl_width_m": (2e-6, "m", "design", "2.5D: the receive line's strip width, line H1's 2 um (row B's 4 um before it); "
                    "where the line is a member of the receive group its per-length law follows the width "
                    "(rdl_width_law: the field calculation's rows, " + "rdl_width_table.json, within 0.05 % of the rx_rdl_ rows at "
                    "2 um), else the rx_rdl_ rows above"),
    "rdl_width_min_m": (0.4e-6, "m", "assumption", "2.5D: the narrowest strip a co-design may take, the minimum width of a silicon "
                        "interposer's redistribution layers"),
    "rdl_width_max_m": (20e-6, "m", "assumption", "2.5D: the widest strip a co-design may take, a stated maximum (19 ohm, 347 fF/mm)"),
    "hb_pad_c_f": (1e-15, "F", "assumption", "3D: a hybrid bond's pad and via stack, per side, at a few um pitch (0.3 to 3.5 fF), an "
                                             "inference from " + _PKG),
    "hb_bond_c_f": (0.1e-15, "F", "assumption", "3D: the copper-to-copper bond itself, 0.07 to 1 fF simulated, " + _PKG),
    "hb_bond_l_h": (0.5e-12, "H", "assumption", "3D: the bond's inductance, an inference from its 1 to 5 um height (no source quotes "
                                                "one)"),
    "hb_esd_c_f": (5e-15, "F", "assumption", "3D: a clamp sized for a few volts of CDM, which a roadmap allows for hybrid-bonded I/O"
                                             ", an inference; read as eic_esd_c_f is under 2.5D (the clamp in the "
                                             "network; the co-designed receive T-coil sized against its solved c_design_f, found at "
                                             "this row: a change makes those sizes stale)"),
    # the on-chip traces of the receive crossing: the photodiode to its bump or bond on the photonic die, the bump and
    # its ESD to the TIA's input on the electronic die, each a distributed line of the trace_ law, its length per integration
    "pic_trace_2p5d_m": (50e-6, "m", "derived", "2.5D: the photonic die's top-metal trace from the photodiode's anode contact to its "
                         "signal microbump's pad (its via stack inside pic_pad_c_f), a distributed line of the trace_ law: in a 40 um "
                         "microbump array the nearest bump lies within p / sqrt(2) = 28 um, and about 20 um more clears the drop ring, its "
                         "heater and the bus (a drop ring with its photodiode is about 27 um across, Abrams et al., JLT 2020; devices sit at "
                         "a 25 um by 75 um pitch with their pads over them, Daudlin et al., OFC 2021); " + _SURVEY_TRACES),
    "pic_trace_2p5d_min_m": (20e-6, "m", "derived", "2.5D: the photonic trace's low corner (rx_trace_corner 'low'): the bump over the "
                             "photodiode, as the 25 um-pitch engines place it, a short jog from the contact"),
    "pic_trace_2p5d_max_m": (150e-6, "m", "derived", "2.5D: the photonic trace's high corner (rx_trace_corner 'high'): the receive "
                             "bumps kept to the rows facing the electronic die, the photodiode a ring row behind 3 to 4 rows of 40 um "
                             "bumps (3.5 x 40 um); a side-by-side receiver's TIA sits about 130 um from the photodiode's pads (Gu et al., "
                             "arXiv 2511.23196)"),
    "eic_trace_2p5d_m": (50e-6, "m", "derived", "2.5D: the electronic die's trace from the microbump's pad, past the ESD clamp's tap (and "
                         "a coil, where one is used), to the TIA's input device (the clamp's and the pad's own capacitance in "
                         "eic_esd_c_f and tia_c_in_f), a distributed line of the trace_ law: a TIA with its ESD diodes, its input "
                         "T-coil (20 um square) and its offset loop fits in 0.0165 mm^2, about 128 um square (" + _PATEL_J + "), so its "
                         "input route is at most about 65 um, 40 to 60 um with the clamp at the pad and a coil beside it; "
                         + _SURVEY_TRACES),
    "eic_trace_2p5d_min_m": (20e-6, "m", "assumption", "2.5D: the electronic trace's low corner: no coil, the clamp under the pad and "
                             "the input device beside it, an inference"),
    "eic_trace_2p5d_max_m": (120e-6, "m", "derived", "2.5D: the electronic trace's high corner: a coil and a large clamp in line, the "
                             "TIA a block away (from the 128 um block)"),
    "pic_trace_3d_m": (5e-6, "m", "derived", "3D: the photonic die's via stack and short jog from the photodiode's contact to its "
                       "hybrid-bond pad, a distributed line of the trace_ law: at 5 to 10 um bond pitch every device can have its pad "
                       "over it, as the 25 um-pitch microbump engines already place it (Daudlin et al., OFC 2021 and Nature Photonics "
                       "2025); " + _SURVEY_TRACES),
    "pic_trace_3d_min_m": (2e-6, "m", "assumption", "3D: the photonic trace's low corner, the via stack alone, an inference"),
    "pic_trace_3d_max_m": (20e-6, "m", "assumption", "3D: the photonic trace's high corner, the pad up to two pitches aside to clear the "
                           "ring's heater, an inference"),
    "eic_trace_3d_m": (5e-6, "m", "derived", "3D: the electronic die's route from the bond pad, with its CDM-only clamp, to the TIA's "
                       "input device, a distributed line of the trace_ law: the electronic cells mirror the photonic devices under their "
                       "pads (Daudlin et al., OFC 2021), so the input device sits under or beside its pad; " + _SURVEY_TRACES),
    "eic_trace_3d_min_m": (2e-6, "m", "assumption", "3D: the electronic trace's low corner, the via stack alone, an inference"),
    "eic_trace_3d_max_m": (25e-6, "m", "derived", "3D: the electronic trace's high corner, a 20 to 25 um peaking coil between the pad and "
                           "the input (the 2.5D receivers' quoted coils)"),
    "trace_c_f_per_mm": (150e-15, "F/mm", "derived", "the on-chip traces' capacitance per length, on both dies and at both integrations"
                         ": " + _TRACE_LAW + "; " + _SURVEY_TRACES),
    "trace_c_min_f_per_mm": (95e-15, "F/mm", "derived", "the traces' low capacitance (rx_trace_corner 'low'): a lone narrow wire over "
                             "the substrate or a far plane, with no shields (a photonic die's back end often keeps metal off the "
                             "optics)"),
    "trace_c_max_f_per_mm": (220e-15, "F/mm", "derived", "the traces' high capacitance (rx_trace_corner 'high'): a line 1 um over a "
                             "lower plane"),
    "trace_l_h_per_mm": (0.42e-9, "H/mm", "derived", "the traces' inductance at high frequency: the field calculation's 0.27 to 0.54 "
                         "nH/mm across its cases at 26.6 GHz (the lone 2 um lines 0.47 to 0.52, the shielded 0.32 to 0.39); "
                         + _SURVEY_TRACES),
    "trace_l_min_h_per_mm": (0.27e-9, "H/mm", "derived", "the traces' low inductance, with the high capacitance (a line close over a "
                             "plane)"),
    "trace_l_max_h_per_mm": (0.54e-9, "H/mm", "derived", "the traces' high inductance, with the low capacitance (a lone narrow wire)"),
    "trace_r_dc_ohm_per_mm": (5.0, "ohm/mm", "derived", "the traces' resistance at DC: a 2 um by 2 um copper top metal (rho 2.0e-8 ohm m; "
                              "aluminium 7.5 ohm/mm); " + _SURVEY_TRACES),
    "trace_r_dc_min_ohm_per_mm": (2.5, "ohm/mm", "derived", "the traces' low resistance, with the high capacitance (a 4 um copper "
                                  "line)"),
    "trace_r_dc_max_ohm_per_mm": (10.0, "ohm/mm", "derived", "the traces' high resistance, with the low capacitance (a 1 um copper "
                                  "line)"),
    "trace_skin_corner_hz": (2.9e9, "Hz", "derived", "the traces' law's f_d: R_dc sqrt(1 + j f / f_d) gives the shielded 2 um copper "
                             "trace's 11.3 ohm/mm at 26.6 GHz from its 5.0 at DC (the field calculation's) at 2.90 GHz; held at every "
                             "corner"),
    "trace_tan_delta": (0.002, "", "assumption", "the traces' dielectric loss tangent, the field calculation's oxide"),
    "rx_trace_corner": ("nominal", "", "design", "the on-chip traces: 'nominal' each trace at its length row and the law "
                        "at trace_c_f_per_mm, trace_l_h_per_mm and trace_r_dc_ohm_per_mm; 'low' the least loading, each length at its "
                        "_min row and the law a lone narrow wire's (trace_c_min_f_per_mm with trace_l_max_h_per_mm and "
                        "trace_r_dc_max_ohm_per_mm); 'high' the most, each length at its _max row and the law a line close over a plane's "
                        "(trace_c_max_f_per_mm with trace_l_min_h_per_mm and trace_r_dc_min_ohm_per_mm); the skin corner and the loss "
                        "tangent held. A trace of length 0 is no block: the crossing without it, to the bit"),
    # the pads' ESD networks: each pad of the electronic die, the photodiode and the ring none
    "tx_esd_topology": ("tcoil", "", "design", _OWN + ": the network at the electronic die's transmit pad, designed "
                        "against the driver's output resistance (driver_ohm; with tx_driver_model 'circuit' a T-coil co-optimized with the "
                        "circuit, the others the circuit's own and its drains at their fixed point): "
                        "'tcoil' a bridged T-coil, the clamp at its centre tap "
                        "(" + _GR + "); 'peaking' a series coil after the clamp; 'distributed' the clamp in esd_sections parts along "
                        "coils (" + _KLEVELAND + "); 'lumped' the clamp a capacitance at the pad, the crossing before the decision"),
    "rx_esd_topology": ("distributed", "", "design", _OWN + ": the network at the electronic die's receive pad, "
                        "designed against the TIA's input resistance, as tx_esd_topology names them; the distributed clamp at both "
                        "crossings, one front end for the design (counted, its sensitivity -15.13 dBm OMA against "
                        "the co-designed T-coil's -14.88 at 3D, -11.15 against -11.18 at 2.5D)"),
    "esd_damping": (3 ** 0.5 / 2, "", "design", _OWN + ": the coils' damping, sqrt(3)/2: a T-coil's k = 1/2, a uniform group delay "
                    "(" + _GR + "; the coupling of a co-packaged 112 Gb/s TIA's T-coil, " + _PATEL + ")"),
    "esd_sections": (4, "", "assumption", "a distributed clamp's sections (2 to 8), " + _KLEVELAND),
    "esd_coil_q": (7.0, "", "assumption", "an on-chip coil's Q, the realistic model's 7 at 6.5 GHz (" + _GR + "), its resistance "
                   "2 pi f_Q L / Q at every frequency"),
    "esd_coil_q_f_hz": (6.5e9, "Hz", "assumption", "where esd_coil_q is stated, " + _GR),
    "tia_a0_max": (20.0, "V/V", "assumption", "the core amplifier's largest DC gain a solve may take, an inverter core of up to three "
                   "stages (a single inverter's g_m r_o is some 5 to 10 in FinFET nodes); " + _PATEL_J),
    "tia_gbp_max_hz": (500e9, "Hz", "assumption", "the core amplifier's largest gain-bandwidth product A0 f_A, the technology's "
                       "g_m / (2 pi C_L) that bounds a shunt-feedback TIA's transimpedance (R_F <= A0 f_A / (2 pi C_T f_3dB^2), "
                       + _PATEL_J + ")"),
    "tia_shape_tolerance_db": (1.0, "dB", "assumption", "the RMS of the dB difference between the TIA's whole response and its "
                               "target up to twice the bandwidth that a co-designed front end must meet"),
    # the receive front end's co-design: the die's device figures, the TIA's stages, the
    # photodiode's geometry, the group
    # the device tables: the design's own working figures as shipped tables of their own (oci_design_tx, oci_design_rx and oci_design_ctle, the figures its rows dev_core_*, dev_thick_* and die_* held, to the bit)
    "tx_device_table": ("oci_design_tx", "", "design", "the transmit side's device table, a shipped table's name or a "
                        "table file's path, read by the driver where driver_device_table names none: oci_design_tx, the design's own "
                        "working figures of its core and 1.8 V devices (its rows dev_core_* and dev_thick_*)"),
    "driver_device_table": (None, "", "design", "the driver's own device table, over tx_device_table"),
    "tx_temperature_k": (None, "K", "design", "the transmit side's circuits' temperature; None: its device table's "
                         "provenance temperature, else 300 K"),
    "tia_device_table": (None, "", "design", "the TIA's own device table, over rx_device_table (oci_design_rx, the "
                         "design's own working figures of its receiver die, its rows die_*)"),
    "die_v_star_v": (0.2, "V", "assumption", "V* = 2 I_D / g_m, the thesis's example's 200 mV (" + _THESIS_UCB + ", p. 57)"),
    "die_vdd_v": (0.9, "V", "assumption", "the receiver die's analog supply, " + _PATEL_J + "'s 0.9 V"),
    "tia_stages": (2, "", "design", "gain stages after the TIA's loop, " + _PATEL_J + "'s three-stage TIA: the loop "
                   "and two stages; a co-design's seed, free up to tia_stages_max"),
    "tia_stages_max": (6, "", "assumption", "the most gain stages a co-design may take (a gain above what one stage "
                       "gives at its pole takes more stages; each stage's Miller load on the one before falls with its gain, so a "
                       "longer chain of lower gain each can load the core less)"),
    "tia_stage_topology": ("loaded_inverter", "", "design", "the stages' topology: 'loaded_inverter' an inverter transconductor into "
                           "a load that sets its gain (" + _PATEL_J + "'s stages 2 and 3, into shunt-feedback loads), 'cml' a "
                           "resistively loaded differential pair (" + _THESIS_UCB + ", Eqs. 4.2 to 4.8)"),
    "tia_stage_pole_ratio": (2.5, "", "assumption", "each stage's pole over tia_bandwidth_hz, a co-design's seed"),
    "tia_stage_pole_ratio_min": (1.5, "", "assumption", "the stages' lowest pole ratio a co-design may take"),
    "tia_stage_pole_ratio_max": (4.0, "", "assumption", "the stages' highest pole ratio a co-design may take"),
    "tia_load_c_f": (20e-15, "F", "assumption", "what the TIA's last stage drives: the CTLE's input with its wiring"),
    "tia_c_wire_f": (2e-15, "F", "assumption", "each of the TIA's internal nodes' wiring"),
    "tia_c_rf_par_f": (1e-15, "F", "assumption", "R_F's parasitic capacitance at the core's output"),
    "tia_c_fixed_f": (10e-15, "F", "assumption", "the part of tia_c_in_f its core's size does not move, its own pad and input wiring "
                      "(LinkElf's survey of published TIAs: the profile's 10 fF pad inside its 20 fF)"),
    "tia_c_in_min_f": (12e-15, "F", "assumption", "the TIA's smallest input capacitance a co-design may take (published TIAs: 10 to "
                       "30 fF "
                       "at a 3D or monolithic attach, pad included)"),
    "tia_c_in_max_f": (60e-15, "F", "assumption", "the TIA's largest input capacitance a co-design may take: its own pad and gate; "
                       "at a flip-chip attach the published 50 to 150 fF holds the bump, the pad and the ESD clamp too, which the "
                       "crossing models here"),
    "tia_noise_excess": (3.75, "", "assumption", "the TIA core's channel noise over the die's ideal, X in e_n^2 = X 4 k T "
                         "gamma_n / (omega_T C_in), gamma_n and omega_T the receiver die's (its table's), C_in the TIA's whole input "
                         "capacitance ("
                         "the core's noise from the die's rows, the calibration to published TIAs one stated "
                         "factor): LinkElf's survey of published TIAs' input noise puts f_T,eff / gamma = f_T / (gamma X) at 40 to 150 GHz, "
                         "central 80 (published CMOS front ends 22 to 104 GHz through this model; the designed path's 1.57 nV at "
                         "20 fF is 53 GHz), and 80 GHz on the die's 300 GHz and gamma 1 is X = 3.75"),
    "tia_post_gain_max": (16.0, "V/V", "assumption", "the stages' largest gain a co-design may take"),
    "tia_power_max_w": (10e-3, "W", "assumption", "the TIA's devices' supply power a co-design may take, below the 47 mW of "
                        + _PATEL_J + "'s TIA with its buffers at 112 Gb/s; the record reports the optimum without it too"),
    "pd_topology": ("si_contacted_ge_pin", "", "design", "the photodiode's device under a co-designed front end (a "
                    "waveguide photodiode is small and its node pad-limited): 'si_contacted_ge_pin' a silicon-contacted lateral "
                    "germanium PIN anchored on a measured device "
                    "(:class:`~linkelf.core.signal.optical.waveguide_photodiode.SiContactedGePin`), the pd_anchor_ rows' (" + _CHEN16
                    + "), at pd_length_m and the corner pd_c_corner names, the form a foundry micro-ring link uses; "
                    "'lateral_ge_pin' a lateral germanium PIN by its geometry "
                    "(:class:`~linkelf.core.signal.optical.waveguide_photodiode.LateralGePin`) at pd_length_m, pd_intrinsic_width_m "
                    "and pd_ge_height_m, " + _XIA26 + "'s O-band diode's cross-section; 'vertical_ge_pin' a vertical one "
                    "(:class:`~linkelf.core.signal.optical.waveguide_photodiode.VerticalGePin`) at pd_length_m, pd_vertical_width_m "
                    "and pd_intrinsic_thickness_m; 'fixed' the photodiode by its figures (pd_c_f, pd_responsivity_a_per_w), the earlier "
                    "build; a device's capacitance the junction's and pd_c_contact_f, the pads the crossing's; read "
                    "where tia_build is 'codesigned', the other builds taking the photodiode by its figures"),
    "pd_geometry_free": (True, "", "design", "the photodiode's geometry free in the receive group's solve; False "
                         "holds it at its rows, a published device's (the ladder's rung (c))"),
    "pd_length_m": (14.2e-6, "m", "measured", "the germanium's length, the anchored device's (" + _CHEN16 + ": 14.2 um), the "
                    "length every form takes; " + _XIA26 + "'s O-band lateral diode is 18 um"),
    "pd_anchor_length_m": (14.2e-6, "m", "measured", "the measured device's length, " + _CHEN16),
    "pd_anchor_width_m": (0.5e-6, "m", "measured", "the measured device's germanium width (0.16 um thick), " + _CHEN16),
    "pd_anchor_c_f": (6.8e-15, "F", "measured", "the measured device's own capacitance at -1 V by an S22 fit, its pad apart (6.2 fF at "
                      "-2 V, 9.8 at 0 V), " + _CHEN16 + "; a plate law over its germanium, slab and contacts gives 68 to 73 % less "
                      "(the depletion in the doped silicon), so the device scales this with its length (" + _SURVEY_PD + ")"),
    "pd_anchor_r_s_ohm": (103.0, "ohm", "measured", "the measured device's series resistance at -1 V, " + _CHEN16),
    "pd_anchor_responsivity_a_per_w": (0.93, "A/W", "measured", "the measured device's responsivity at 1310 nm, " + _CHEN16 + "; with "
                                       "germanium's 8,260 /cm (Nunley et al. 2016) the mode's confinement Gamma is 0.325 at "
                                       "pd_quantum_efficiency 0.90 (0.181 at 1.0)"),
    "pd_anchor_wavelength_m": (1310e-9, "m", "measured", "the wavelength the anchor's responsivity and bandwidth are measured at"),
    "pd_anchor_bandwidth_hz": (44e9, "Hz", "measured", "the measured device's bandwidth at 1310 nm and -1 V, transit-limited (its RC "
                               "into 50 ohm 153 GHz), " + _CHEN16 + "; the device's transit term is the one that gives it with its "
                               "own RC, and holds with its cross-section"),
    "pd_anchor_dark_current_a": (2.4e-9, "A", "measured", "the measured device's dark current at -1 V, " + _CHEN16 + "; scaled by W^2 "
                                 "L (DeRose et al., Opt. Express 19, 24897 (2011))"),
    "pd_c_contact_per_m": (0.04e-9, "F/m", "derived", "the contact rails' share of the anchored device's capacitance per length: "
                           "coplanar strips 2 um apart, 1 um wide, 0.044 fF/um, against the offshoots' 0.04 to 0.06 fF/um of "
                           "Lischke et al., Nature Photonics 15 (2021) (" + _SURVEY_PD + ")"),
    "pd_c_corner": ("nominal", "", "design", "the anchored device's capacitance: 'nominal' pd_anchor_c_f; 'low' pd_c_low_f; 'high' "
                    "pd_c_high_f; each over the anchor's length, the rest of the device held"),
    "pd_c_low_f": (5e-15, "F", "measured", "the low corner, " + _DECLERCQ25 + " (below 5 fF; 0.9 A/W, 100 GHz)"),
    "pd_c_high_f": (17e-15, "F", "measured", "the high corner, " + _DAUDLIN25 + " (1 A/W); the vertical-PIN class"),
    "pd_intrinsic_width_m": (0.25e-6, "m", "measured", "the lateral diode's intrinsic gap, " + _XIA26 + "'s 0.25 um"),
    "pd_ge_height_m": (0.21e-6, "m", "measured", "the germanium's height, " + _XIA26 + "'s 210 nm"),
    "pd_vertical_width_m": (2.0e-6, "m", "assumption", "a vertical diode's germanium width; its capacitance the plate's with "
                            "Palmer's edge factors, still 12 to 22 % below three measured vertical diodes (" + _SURVEY_PD + ")"),
    "pd_intrinsic_thickness_m": (0.4e-6, "m", "assumption", "a vertical diode's intrinsic germanium thickness"),
    "pd_absorption_per_m": (1.563e5, "1/m", "measured", "the mode's effective absorption in a lateral diode's germanium at 1310 nm: "
                            "94 % quantum efficiency on " + _XIA26 + "'s 18 um O-band diode, 1 - exp(-alpha 18 um) = 0.94; the "
                            "material's absorption times the mode's confinement in the germanium"),
    "pd_vertical_absorption_per_m": (1.563e5, "1/m", "assumption", "the mode's effective absorption in a vertical diode at 1310 nm"),
    "pd_quantum_efficiency": (0.90, "", "assumption", "the carriers collected per photon absorbed, coupling and contact losses in it "
                              "(the absorption carries the rest, so the anchored device keeps its measured responsivity at its own "
                              "length): a longer diode then approaches 0.95 A/W at 1310 nm, inside the 0.9 to 1.0 A/W measured on "
                              "published O-band waveguide diodes, where 1.0 would let it approach a perfect diode's 1.06 A/W ("
                              + _SURVEY_PD + ")"),
    "pd_v_sat_e_m_per_s": (6.0e4, "m/s", "measured", "germanium's saturated electron drift velocity near 300 K"),
    "pd_v_sat_h_m_per_s": (6.5e4, "m/s", "measured", "germanium's saturated hole drift velocity near 300 K (" + _LIU22 + ", Eq. (1))"),
    "pd_c_contact_f": (2e-15, "F", "assumption", "the photodiode's contacts, vias and local metal beside its junction, not its pads "
                       "(the crossing's pic_pad_c_f and hb_pad_c_f)"),
    "pd_contact_sheet_ohm_sq": (90.0, "ohm/sq", "assumption", "the doped silicon's sheet resistance from a contact to the junction; "
                                "with pd_contact_gap_m, R_s = 2 R_sh g / L on a lateral diode, the 265 GHz fin's 9 ohm at 10 um ("
                                + _LIU22 + ")"),
    "pd_contact_gap_m": (0.5e-6, "m", "assumption", "the path from a contact to the junction"),
    "pd_dark_a_per_m2": (1.02e3, "A/m^2", "measured", "the dark current per the junction's area: " + _XIA26 + "'s 3.85 nA at -3 V on "
                         "its 18 um by 210 nm O-band junction"),
    "pd_length_min_m": (5e-6, "m", "assumption", "the shortest diode a co-design may take"),
    "pd_length_max_m": (40e-6, "m", "measured", "the longest, " + _XIA26 + "'s C-band diode's 36 um"),
    "pd_width_min_m": (0.1e-6, "m", "measured", "the narrowest intrinsic gap, the 265 GHz fin's 90 to 100 nm (" + _LIU22 + ")"),
    "pd_width_max_m": (1.0e-6, "m", "assumption", "the widest intrinsic gap a co-design may take (transit-limited near 30 GHz)"),
    "pd_vertical_width_min_m": (0.5e-6, "m", "assumption", "a vertical diode's narrowest germanium a co-design may take"),
    "pd_vertical_width_max_m": (4.0e-6, "m", "assumption", "a vertical diode's widest germanium a co-design may take"),
    "esd_damping_min": (0.6, "", "assumption", "the coils' smallest damping a co-design may take (a T-coil's k 0.18, " + _GR + ")"),
    "esd_damping_max": (1.0, "", "assumption", "the coils' largest damping a co-design may take (a T-coil's k 0.6)"),
    "rx_group_objective": ("least_optical_noise", "", "design", "the receive front end's group: the "
                           "photodiode, the receive ESD network and the TIA realized together for the least output noise referred "
                           "to the optical input, each meeting its own system level; its members and boundaries in rx_groups"),
    "rx_front_values": (RX_FRONT_VALUES, "", "design", "the receive front end's group at this profile's own rows: "
                        "rx_front_codesign's solve at the rows of the defaults step (its "
                        "record mrm_cpo_nrz_defaults_r448_r451_2026-12-16.json), every member met, seeded with the two fronts "
                        "mrm_cpo_nrz_esd_r434_2026-12-15.json found for the crossing (its distributed clamp's and its T-coil's; a "
                        "single unseeded solve can end noisier), by integration, each member's free variables: a link is built at them, each member checked against its own "
                        "system level there, where the rows the group reads are those they were found at (rx_front_rows; else "
                        "rx_front_stale decides); where they name other free variables than the profile's (a member's topology "
                        "changed), or None, the group is solved on the build"),
    "rx_front_rows": (RX_FRONT_ROWS, "", "design", "the rows rx_front_values were found at, by integration: each row the receive "
                      "group's solve reads (its declaration, bounds, specifications, objective and evaluation; the optical plant's "
                      "left out, the objective being referred to the optical input) with a digest of its value "
                      "(linkelf.system._designs.mrm_cpo_nrz.rx_front_rows): a profile whose rows "
                      "differ does not take the stored sizes silently (rx_front_stale); None, or no entry for the integration, "
                      "takes rx_front_values as given"),
    "rx_front_stale": ("refuse", "", "design", "what a build does where a row the receive group reads differs from those "
                       "rx_front_values were found at (rx_front_rows): 'refuse' raises ProfileConflict naming the rows that changed "
                       "and the stale sizes; 'solve' solves the group again at the profile's rows (rx_front_codesign, minutes); "
                       "'keep' keeps the stored sizes, as a taped-out design keeps them at a corner or on another plant"),
    "tia_build": ("codesigned", "", "design", _OWN + ": the TIA behind the package's crossing: "
                  "'codesigned' the receive front end's group (rx_groups) realized together, the photodiode by pd_topology, the "
                  "receive ESD network by rx_esd_topology and the TIA's loop and stages from the die's device figures, for the least "
                  "noise referred to the optical input; 'rebuilt' "
                  "solved from its response (tia_z_t_ohm, tia_bandwidth_hz, tia_q and its buffer's pole) on the exact network before "
                  "its pin, the photodiode's port and the crossing as their Norton equivalent, the receive ESD network designed against "
                  "its input resistance (a fixed point), its amplifier's e_n held at the design's; 'summed' the same response at the "
                  "node's capacitance summed (the earlier build, kept for comparison); 'designed' the design's circuit, "
                  "built for tia_quoted_c_pd_f, as it is. The 'recorded' crossing is that source, so it takes the design's TIA either way"),
    "tia_buffer_gain": (4.0, "V/V", "assumption", "the output buffer's gain, the post-amplifier before the CTLE; the loop's R_T is "
                                                  "tia_z_t_ohm over it"),
    "tia_buffer_pole_ratio": (1.5, "", "assumption", "the output buffer's pole over the quoted bandwidth"),
    "tia_q": (2 ** -0.5, "", "assumption", "the loop's Q with the quoted source, Butterworth"),
    "ac_corner_hz": (5e6, "Hz", "assumption", "the TIA's offset loop taken as an AC coupling: the slicer at the photocurrent's "
                                              "average"),
    "ctle_peaking_max_db": (6.0, "dB", "assumption", "the CTLE's peaking, searched from 0 to this; the OCI's reference receiver has "
                                                    "none"),
    "f_z": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's zero at f_b / 4"),
    "f_p1": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's first pole at f_b / 4"),
    "f_p2": (F_BAUD_GBD, "GHz", "design", _OWN + ": the CTLE's second pole at f_b"),
    "g_DC": ("[-7:1:0]", "dB", "design", _OWN + ": the CTLE's DC gains, its peaking 0 to 5.3 dB in the link's band (the settings "
                                               "within ctle_peaking_max_db)"),
    "dfe_taps": (0, "", "design", _OWN + ": the DFE's taps, none by default (a one-tap DFE a variant); 0 is the slicer alone, "
                                         "whatever rx_dfe_model says but 'system', which needs a tap"),
    # the mixed-signal equalizers
    "tx_ffe_model": ("off", "", "design", _OWN + ": the Tx FFE in each lane's driver: 'off' none; 'ideal' its taps at whole UIs; "
                     "'system' its behavioural limits (tx_ffe_tap_skew_ui, tx_ffe_tap_jitter_rms_ui, tx_ffe_pole_hz, "
                     "tx_ffe_segments); 'circuit' is refused: the drivers' circuits drive a terminated 50 ohm line, not a ring's junction"),
    "tx_ffe_taps": (2, "", "design", _OWN + ": a main tap and one post-cursor, normalized to the driver's peak, the post-tap from the "
                                            "joint solve with the receiver"),
    "tx_ffe_tap_skew_ui": ((0.0, 0.02), "UI", "assumption", "each tap's static skew against the main, 0.4 ps on the post-tap: the "
                                                             "three buffer chains matched to a residue, " + _THESES),
    "tx_ffe_tap_jitter_rms_ui": (0.002, "UI", "assumption", "each tap's own random jitter, its flop's and buffer's, uncorrelated "
                                                            "with the clock's: 38 fs RMS"),
    "tx_ffe_pole_hz": (None, "Hz", "assumption", "the driver's output node's pole: none of its own, as the design's driver (its edges "
                                                 "the crossing's)"),
    "tx_ffe_segments": (None, "", "design", _OWN + ": the driver's segments, the weights' resolution; None, continuous ("
                                                   "a parameter, off by default)"),
    "rx_ffe_model": ("off", "", "design", _OWN + ": the analog Rx FFE, a tapped delay line before the sampler: 'off' none; 'ideal' "
                     "its taps a UI apart with no limit; 'system' its cells' bandwidth, loss and delay error, its tap DAC and its "
                     "summer's pole and noise; " + _CIRCUITS),
    "rx_ffe_taps": (3, "", "design", _OWN + ": one tap before the cursor, the cursor and one after (the study)"),
    "rx_ffe_cursor": (1, "", "design", _OWN + ": the cursor tap"),
    "rx_ffe_cell_bandwidth_hz": (2 * F_BAUD_GBD * 1e9, "Hz", "assumption", "each delay cell's pole, twice the baud rate, " + _THESES),
    "rx_ffe_cell_loss_db": (0.3, "dB", "assumption", "each delay cell's loss from the line's input, whose gain here is 1. A line of coils with "
                                                     "a Q of 15 loses 1.4 and 1.7 dB in its two cells but its input stands 1.4 dB up, so its main "
                                                     "tap reads a gain of 1.00, and 0.97 here"),
    "rx_ffe_cell_delay_error_ui": (0.02, "UI", "assumption", "each delay cell's delay error, 0.4 ps"),
    "rx_ffe_tap_bits": (7, "bits", "assumption", "the taps' DAC, sign and magnitude"),
    "rx_ffe_tap_full_scale": (1.2, "", "assumption", "the taps' DAC's full scale, V/V"),
    "rx_ffe_summer_bandwidth_hz": (60e9, "Hz", "assumption", "the FFE's summer's pole"),
    "rx_ffe_summer_noise_v_per_rthz": (2.9e-9, "V/rtHz", "assumption", "the FFE's summer's input-referred white noise, 0.89 mV RMS "
                                                                       "through its pole: its circuit's at the solved taps"),
    "rx_ffe_topology": ("coil_line", "", "design", _OWN + ": " + _AT_CIRCUIT + "'coil_line', a line of coils and shunt capacitors with a "
                        "pair a tap on one pair of loads; 'buffer_line', a line of resistively loaded pairs in its place"),
    "rx_ffe_tap_range": ((0.25, 1.2, 0.5), "V/V", "assumption", "each tap's largest weight, at the step of rx_ffe_tap_bits over "
                         "rx_ffe_tap_full_scale, at the system and the circuit level, where it sizes the tap's pair: that full scale for "
                         "all three taps leaves the summer no headroom on die_vdd_v; these hold the taps solved on both packagings"
                         "; None, that full scale for every tap (the system level only)"),
    "rx_ffe_cell_bandwidth_min_hz": (F_BAUD_GBD * 1e9, "Hz", "assumption", _AT_CIRCUIT + "the least bandwidth of a cell of the line, in "
                                     "place of rx_ffe_cell_bandwidth_hz, a single pole's: a line of coils is flat to near the frequency "
                                     "it stops at, so the baud rate, twice the band the signal uses"),
    "rx_ffe_cell_loss_max_db": (2.0, "dB", "assumption", _AT_CIRCUIT + "the most a cell of the line may lose toward DC, in place of "
                                "rx_ffe_cell_loss_db: coils of rx_ffe_coil_q lose 1.4 dB in the first cell of three taps and 1.7 dB in "
                                "the second, and 0.3 dB asks a Q of about 90"),
    "rx_ffe_loading_c_f": (20e-15, "F", "assumption", _AT_CIRCUIT + "what the summer drives a side beside its own drains: the DFE's cursor "
                                                      "pair, or the slicer's samplers, and the wiring"),
    "rx_ffe_v_star_v": (0.2, "V", "assumption", _AT_CIRCUIT + "the taps' pairs' V* at their largest weight, die_v_star_v's"),
    "rx_ffe_line_z0_ohm": (50.0, "ohm", "assumption", _AT_CIRCUIT + "the line of coils' impedance a side, and its end's"),
    "rx_ffe_coil_q": (15.0, "", "assumption", _AT_CIRCUIT + "the line's coils' quality factor at half the baud rate"),
    "rx_ffe_device_table": (None, "", "design", _OWN + ": " + _AT_CIRCUIT + "the Rx FFE's own device table over rx_device_table; None, that"),
    "rx_dfe_model": ("ideal", "", "design", _OWN + ": the DFE (dfe_taps taps; with none, the slicer alone): 'ideal' its feedback "
                     "exact at the post-cursors; 'system' the analog DFE's summer, its feedback's delay and settling, its tap DAC and "
                     "its noise; 'off' none, with dfe_taps 0; " + _CIRCUITS),
    "rx_dfe_feedback_delay_ui": (0.65, "UI", "assumption", _OWN + ": from the clock edge to the feedback at the summer, about the least a "
                                                            "comparator of the lane's devices decides in, rx_slicer_decision_ui's"),
    "rx_dfe_summer_tau_ui": (1.0 / 6.0, "UI", "assumption", "the summer's time constant, 2.1 of them in the 0.35 UI the feedback has left, 88 % "
                                                            "settled, " + _THESES),
    "rx_dfe_unrolled": (False, "", "design", _OWN + ": a direct first tap; True, loop-unrolled (its edge samplers see tap 1's ISI"
                                                    ")"),
    "rx_dfe_tap_bits": (6, "bits", "assumption", "the DFE's tap DAC, sign and magnitude"),
    "rx_dfe_tap_full_scale": (0.7, "", "assumption", "the DFE's tap DAC's full scale, a share of the slicer's level: it holds the tap solved with "
                                                      "the Rx FFE on at rx_dfe_feedback_delay_ui, up to 0.64 on 2.5D"),
    "rx_dfe_summer_noise_rms_v": (0.9e-3, "V", "assumption", "the DFE summer's own noise at the slicer, RMS: its circuit's 0.88 mV at the "
                                                              "solved tap"),
    "rx_dfe_topology": ("resistive", "", "design", _OWN + ": " + _AT_CIRCUIT + "'resistive', a cursor pair and a pair a tap on one pair of "
                                                   "loads"),
    "rx_dfe_loading_c_f": (20e-15, "F", "assumption", _AT_CIRCUIT + "what a slice's summing node drives a side beside its own drains: its data "
                                                      "and edge comparators, and the wiring"),
    "rx_dfe_v_star_v": (0.2, "V", "assumption", _AT_CIRCUIT + "the cursor's and the tap's pairs' V*, die_v_star_v's"),
    "rx_dfe_device_table": (None, "", "design", _OWN + ": " + _AT_CIRCUIT + "the DFE's own device table over rx_device_table; None, that"),
    # the CTLE's circuit level (V* 0.3 V): the system level by default, one row away
    **{k: (v, u, "design" if k in ("ctle_topology", "ctle_circuit_noise", "ctle_circuit_compression") else "assumption",
           _OWN + ": " + why + _INERT.get(k, ""))
       for k, (v, u, why) in _ctle_circuit_rows(F_BAUD_GBD * 1e9, rx_table="oci_design_rx", ctle_table="oci_design_ctle").items()},
    "slicer_interleave": (4, "", "assumption", "the slicer's interleaved groups, a quarter-rate receiver"),
    "slicer_offset_rms_v": (10e-3, "V", "assumption", "each comparator's offset before trimming, RMS"),
    "slicer_trim_lsb_v": (1e-3, "V", "assumption", "the offsets' trim step; the residual within half of it"),
    "min_overdrive_v": (1e-3, "V", "assumption", "the comparators' minimum overdrive, within which a decision is at random"),
    "rx_slicer_device_table": ("example_finfet", "", "design", _OWN + ": the clocked circuits' devices in the lane's power, a table "
                               "that holds a switch's resistance and capacitance; read for power only"),
    "rx_slicer_noise_v": (1e-3, "V", "assumption", "each comparator's input noise at most, RMS, which sizes it in the lane's power; read for power "
                                                   "only"),
    "rx_slicer_decision_ui": (0.65, "UI", "assumption", "the time in which a direct first tap's comparator decides, which sizes it in the lane's "
                              "power, rx_dfe_feedback_delay_ui's; about the least these devices reach within rx_dfe_loading_c_f; read for "
                              "power only"),
    # the clock recovery
    "cdr_detector": ("bb", "", "design", _OWN + ": a bang-bang phase detector"),
    "cdr_corner_hz": (4e6, "Hz", "assumption", "the loop's tracking corner; the OCI names a clock recovery, not its bandwidth, and 4 MHz "
                                               "is IEEE 802.3's at this rate"),
    "cdr_update_ui": (16, "UI", "assumption", "the loop updated every 16 UI"),
    "cdr_latency_ui": (16, "UI", "assumption", "the loop's latency from a decision to the interpolator, one update"),
    "cdr_damping": (1.0, "", "assumption", "the loop's damping, critically damped"),
    "cdr_pi_steps_per_ui": (64, "", "assumption", "a phase interpolator of 64 steps per UI"),
    "cdr_pi_model": ("system", "", "design", _OWN + ": the phase interpolator: 'system', its step alone, every code at its phase; 'circuit', "
                     "its circuit's table of phases, and its jitter beside rx_clock_rj_ui"),
    "cdr_pi_topology": ("current_summing", "", "design", _OWN + ": " + _AT_CIRCUIT + "'current_summing', two weighted pairs on one pair of "
                        "loads; 'cmos', inverters of two clocks tied together, whose table's devices have a switch's resistance and "
                        "capacitance per width"),
    "cdr_pi_weights": ("linear", "", "design", _OWN + ": " + _AT_CIRCUIT + "the current-summing one's two weights per code, 'linear' or "
                                               "'sinusoidal'"),
    "cdr_pi_always_on": (False, "", "design", _OWN + ": " + _AT_CIRCUIT + "the current-summing one's weights as the difference of two "
                                              "tails, every pair on at every code, at twice the current; False, the quadrant's two pairs"),
    "cdr_pi_tau_turn": (0.2, "", "assumption", _AT_CIRCUIT + "its output's time constant over its clock's period, slicer_interleave UI"),
    "cdr_pi_swing_v": (0.1, "V", "assumption", _AT_CIRCUIT + "the current-summing one's output amplitude, differential: its jitter "
                                                  "falls as it rises, and its current rises"),
    "cdr_pi_v_star_v": (0.2, "V", "assumption", _AT_CIRCUIT + "its pairs' V* at the full tail"),
    "cdr_pi_loading_c_f": (10e-15, "F", "assumption", _AT_CIRCUIT + "what its output drives a side beside its own drains"),
    "cdr_pi_device_table": (None, "", "design", _OWN + ": " + _AT_CIRCUIT + "its own device table over rx_device_table; None, that"),
    "cdr_mode": ("live", "", "design", _OWN + ": the clock recovery's mode: 'live', the loop closed in the time "
                                              "domain on its own decisions; 'locked', its linear model at its lock (the detector's gain "
                                              "and lock from the design's S-curve), the transmitter's jitter followed through H and "
                                              "every clock inside the loop left through 1 - H, the OCI link's studies' mode"
                                              "; 'stated', its transfer at the design gain with the stated jitter only"),
    "rx_clock_offset_ppm": (0.0, "ppm", "assumption", "the receiver's clock at the transmitter's rate in the counts: a locked "
                                                      "second-order loop holds a drift with no static phase error; the loop's integral "
                                                      "starts at 0, so a step of drift near its slew bound (the 4 MHz loop's 106 ppm on "
                                                      "2.5D, 60 ppm on 3D, at the design's lock with the receiver) slips "
                                                      "cycles before it locks; the variants drift_50_ppm and drift_100_ppm_8_mhz run a "
                                                      "drift (every count after the pull-in matches the count with no drift; "
                                                      "on 3D the pull-in slips one or two cycles first)"),
    # the lanes' powers and the OCI's stressed receiver test
    "aggressor_offset_db": (0.0, "dB", "design", _OWN + ": every neighbour's received power over the victim's at TP3, their plant "
                                                       "attenuators less this (past their loss, their lasers higher); "
                                                       "the OCI lets two lanes' received OMA differ by up to 3 dB (Table 2-3), the "
                                                       "variant unequal_lanes its worst in service"),
}
DESIGN.update(_derived_rows(DESIGN, _TIA_DERIVED))

#: The pieces of the design's drive and receive paths as S-parameters: ``{name: (value, unit, status,
#: source)}`` as :data:`DESIGN`'s rows; empty, the piece's parametric model of :data:`DESIGN`.
SPARAMS = {f"{piece}_sparams": ((), "", "design", f"{_FILES}: {what}") for piece, what in (
    ("tx_pad", "the modulator's pad and the hybrid bond from the driver"),
    ("tx_bond", "the hybrid bond's inductance to the junction"),
    ("pd_bond", "the photodiode's bond to the TIA"))}

#: the corners (module notes): ``{name: {row: value}}``, each the rows it changes from :data:`DESIGN`
CORNERS = {
    "nominal": {},
    "lock_red": {"lock_offset_pm": 10.0},
    "lock_blue": {"lock_offset_pm": -10.0},
    "hot_k": {"ring_self_heating_pm_per_mw": 160.0},
    "mpi_worst_phase": {"module_reflection_phase_rad": math.pi},
}

#: the variants (module notes): ``{name: {row: value}}``
VARIANTS = {
    "under_coupled": {"ring_coupling": "under"},
    "driver_37_ohm": {"driver_ohm": 37.0},
    "demux_40_ghz": {"demux_fwhm_hz": 40e9},
    "demux_100_ghz": {"demux_fwhm_hz": 100e9},
    "dfe_1_tap": {"dfe_taps": 1},
    "q_0p04": {"ring_loss_shift_ratio": 0.04},
    "drift_50_ppm": {"rx_clock_offset_ppm": 50.0},
    "drift_100_ppm_8_mhz": {"rx_clock_offset_ppm": 100.0, "cdr_corner_hz": 8e6},
    "locked_clock": {"cdr_mode": "locked"},
    "tx_dcd_pj": {"tx_dcd_ui": 0.02, "tx_pj_ui": 0.0245, "tx_supply_tone_v": 0.01},
    "unequal_lanes": {"aggressor_offset_db": 3.0},
}

#: the RIN table's first point, Hz: its flat part from here to ``els_rin_corner_hz`` is the table's own (a run's band starts at 0)
_RIN_FIRST_HZ = 1e6
#: the losses from the laser source to the ring (module notes), each a row of :data:`DESIGN` in dB
_ELS_PATH = ("pmf_loss_db", "laser_coupler_loss_db", "per_loss_db", "split_excess_db", "route_in_loss_db", "els_attenuation_db")


def mrm_cpo_nrz_profile(*, corner: str = "nominal", variant: str | None = None, **design) -> Profile:
    """The micro-ring co-packaged NRZ reference design's profile (module notes).

    Parameters
    ----------
    corner : str, default "nominal"
        A name of :data:`CORNERS`.
    variant : str, optional
        A name of :data:`VARIANTS`.
    **design
        A value of :data:`DESIGN` or :data:`SPARAMS` to change, by its name (``fiber_length_m=300``, say); given last, over the
        corner's and the variant's. With ``integration="3d"`` and no ``driver_edge_s`` given, the driver's edge is the 3D
        crossing's own, 10 ps (module notes, the driver's edge); a given edge is taken on either crossing.

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`MRM_CPO_NRZ`; each value's source is its status and its source, a changed one's
        ``"design: changed from the reference design"`` with the corner or variant named.

    Raises
    ------
    ValueError
        A corner, a variant or a value's name that is not one of the design's.

    Examples
    --------
    >>> p = mrm_cpo_nrz_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.value("ring_coupling")
    ('design', 53.125, 0.00024, 'over')
    >>> mrm_cpo_nrz_profile(corner="lock_red").value("lock_offset_pm"), mrm_cpo_nrz_profile(variant="demux_40_ghz").value("demux_fwhm_hz")
    (10.0, 40000000000.0)
    >>> mrm_cpo_nrz_profile().parameters["pad_c_f"].source.split(":")[0]
    'measured'
    >>> [mrm_cpo_nrz_profile(integration=k).value("driver_edge_s") for k in ("2p5d", "3d")]
    [1.23e-11, 1e-11]
    >>> mrm_cpo_nrz_profile(integration="3d", driver_edge_s=12.3e-12).value("driver_edge_s")
    1.23e-11
    """
    if corner not in CORNERS:
        raise ValueError(f"not a corner of the micro-ring design: {corner!r}; they are {sorted(CORNERS)}")
    if variant is not None and variant not in VARIANTS:
        raise ValueError(f"not a variant of the micro-ring design: {variant!r}; they are {sorted(VARIANTS)}")
    rows = {**DESIGN, **SPARAMS}
    unknown = sorted(set(design) - set(rows) - {"rx_groups"})
    if unknown:
        raise ValueError(f"not values of the micro-ring reference design: {unknown}; they are {sorted(rows)}")
    changes = {**{k: (v, f"the {corner} corner") for k, v in CORNERS[corner].items()},
               **({k: (v, f"the {variant} variant") for k, v in VARIANTS[variant].items()} if variant else {}),
               **{k: (v, "given") for k, v in design.items()}}
    values = {}
    for k, (v, unit, status, source) in rows.items():
        if k in changes:
            new, why = changes[k]
            values[k] = (new, unit, f"design: changed from the reference design ({why})")
        else:
            values[k] = (v, unit, f"{status}: {source}")
    _follow_tia(values, {**{k: v for k, (v, _) in changes.items()}}, _TIA_DERIVED)
    if "driver_edge_s" not in changes and values["integration"][0] == "3d":
        v, unit, status, source = _DRIVER_EDGE_3D
        values["driver_edge_s"] = (v, unit, f"{status}: {source}")
    from linkelf.core.noise import declarations as NS

    if "rx_groups" not in design:
        esd = "rx_eic" if values["integration"][0] == "3d" else "rx_esd"
        values["rx_groups"] = ((("rx_front", ("pd", esd, "tia"), str(values["rx_group_objective"][0]), "rx_waveguide", "ac"),), "",
                               "design: the receive front end's group: its name, its members in signal order, its "
                               "objective (rx_group_objective) and the blocks on either side of its span")
    else:
        values["rx_groups"] = (tuple(tuple(g) for g in design["rx_groups"]), "", "design: changed from the reference design (given)")
    values["noise_through"] = (("tia",), "", "the TIA's input-referred current noise placed through its transimpedance")
    return design_profile(MRM_CPO_NRZ, values=values, noise=(NS.OwnNoise("tia"),), noise_set="physical", source=_OWN,
                          builder="mrm_cpo_nrz")


def els_path_db(profile: Profile | None = None) -> float:
    """The loss from the external laser source to the ring, dB: the patch and its connectors, the laser-input coupler, the
    polarization error, the split (10 log10 of its ways) and its excess, the routing and the attenuation held back (module notes).

    Examples
    --------
    >>> round(els_path_db(), 2)
    11.72
    """
    p = profile or mrm_cpo_nrz_profile()
    return float(sum(float(p.value(k)) for k in _ELS_PATH) + 10.0 * math.log10(float(p.value("split_ways"))))


def ring_input_w(profile: Profile | None = None) -> float:
    """The power the external laser source delivers to the ring, W: ``els_power_dbm`` less :func:`els_path_db`.

    Examples
    --------
    >>> round(ring_input_w() * 1e3, 2)                     # 5.28 dBm
    3.37
    """
    p = profile or mrm_cpo_nrz_profile()
    return 1e-3 * 10.0 ** ((float(p.value("els_power_dbm")) - els_path_db(p)) / 10.0)


def demux_drop_loss_db(profile: Profile | None = None) -> float:
    """The drop ring's loss at its peak, dB, from its linewidth and intrinsic Q: a symmetric add-drop ring drops (1 - Q_L / Q_i)^2
    of the light on resonance, Q_L the carrier over the linewidth (module notes).

    Examples
    --------
    >>> round(demux_drop_loss_db(), 3), round(demux_drop_loss_db(mrm_cpo_nrz_profile(variant="demux_40_ghz")), 2)
    (0.915, 1.34)
    """
    p = profile or mrm_cpo_nrz_profile()
    from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

    q_l = SPEED_OF_LIGHT_M_S / (float(p.value("els_wavelength_nm")) * 1e-9) / float(p.value("demux_fwhm_hz"))
    return float(-20.0 * math.log10(1.0 - q_l / float(p.value("demux_q_intrinsic"))))


#: the interposer line's per-length law against its width, the field calculation's rows
RDL_WIDTH_TABLE_FILE = "rdl_width_table.json"


def rdl_width_law():
    """The interposer line's per-length law against its strip's width (:class:`~linkelf.core.signal.analog.line_law.LineWidthLaw`): the field calculation's rows of the profile's stack (row B: a
    copper strip 1 um thick, 3 um of oxide over a ground plane), fitted to the causal law the profile's ``rdl_`` rows hold, from
    ``data/rdl_width_table.json``.

    Examples
    --------
    >>> law = rdl_width_law()
    >>> v = law.at(4e-6)
    >>> round(v["r_dc_ohm_per_mm"], 2), round(v["c_f_per_mm"] * 1e15, 1), round(law.z0_ohm(4e-6), 1), round(law.fit_tolerance, 2)
    (5.15, 137.0, 48.6, 0.22)
    """
    import json
    from importlib import resources

    from linkelf.core.signal.analog.line_law import LineWidthLaw

    text = resources.files("linkelf.profiles").joinpath("data", RDL_WIDTH_TABLE_FILE).read_text(encoding="utf-8")
    return LineWidthLaw.from_table(json.loads(text))


def els_rin_profile(profile: Profile | None = None):
    """The external laser source's RIN spectrum (:class:`~linkelf.core.noise.optical.laser.RinProfile`, module notes): flat at
    ``els_rin_db_per_hz`` from 1 MHz to ``els_rin_corner_hz``, then falling ``els_rin_rolloff_db_per_decade``, by ``els_rin_points_per_decade``
    points a decade to ``els_rin_end_hz``. Each segment is a power law, so the spectrum is the law exactly, and its integral the law's:
    S_0 f_c (1 + (1 - (f_c / f)^(n - 1)) / (n - 1)) to f, for a fall of 10 n dB a decade.

    Examples
    --------
    >>> r = els_rin_profile()
    >>> float(r.rin_db(1e9)), round(float(r.rin_db(600e9)), 9)
    (-144.0, -184.0)
    """
    from linkelf.core.noise.optical.laser import RinProfile

    p = profile or mrm_cpo_nrz_profile()
    s0, fc = float(p.value("els_rin_db_per_hz")), float(p.value("els_rin_corner_hz"))
    slope, per, end = float(p.value("els_rin_rolloff_db_per_decade")), int(p.value("els_rin_points_per_decade")), float(p.value("els_rin_end_hz"))
    decades = math.log10(end / fc)
    f = fc * 10.0 ** (np.arange(int(math.ceil(decades * per)) + 1) / per)
    f[-1] = end
    level = s0 - slope * np.log10(f / fc)
    f, level = np.r_[_RIN_FIRST_HZ, f], np.r_[s0, level]          # the flat part the table's own, so a run holds nothing below it
    return RinProfile(tuple(f), tuple(level), source=f"{MRM_CPO_NRZ}: {s0:g} dB/Hz to {fc:g} Hz, then -{slope:g} dB a decade")
