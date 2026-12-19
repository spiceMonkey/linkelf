"""The 200G PAM4 silicon-photonics pluggable reference design's profile: a module DSP drives a silicon depletion Mach-Zehnder modulator
directly, fed by a DFB laser shared by four lanes, over 500 m of single-mode fiber to a germanium photodiode, a TIA and the DSP's
receiver.

A design profile (kind ``"design"``) of one reference design, 200 Gb/s per lane in PAM4 at 106.25 GBd at 1311 nm, a lane
of an 800GBASE-DR4 module, the module retimed by its DSP: LinkElf's own design, judged end to end against a bit error ratio target
and by TDECQ against the transmitter's test of IEEE P802.3dj D3.3 Clause 180 (:func:`~linkelf.system.build.build_link` builds it by
the builder the profile names, :func:`~linkelf.system.run.run_system` runs it). The module's host side (its electrical interface to
the host) is not in it: the optical segment runs from the DSP's transmitter to the DSP's receiver. It names parameters, never knobs:
the builders read them.

**Where each value comes from** (:data:`DESIGN`, one row per value: value, unit, status, source). The status says what kind of
value it is:

- ``"measured"``: a published measurement of that quantity;
- ``"commercial"``: a production part's data sheet, brief or product page;
- ``"derived"``: computed from cited values, by a formula (each row says which);
- ``"fitted"``: set so that the model reaches a published target (each row says which);
- ``"inferred"``: estimated from cited values through premises no source states (each row says which, and that they are
  inferences);
- ``"assumption"``: a modelling choice that no measurement pins, or an industry model's value;
- ``"standard"``: a value an IEEE 802.3 clause or table sets;
- ``"design"``: the design's own choice.

The modulator is a series push-pull travelling-wave silicon depletion Mach-Zehnder (:class:`~linkelf.blocks.optical.DepletionMachZehnder`
on a junction-loaded :class:`~linkelf.blocks.optical.TravellingWaveElectrode`), its values those of commercial 200G-per-lane silicon
modulators where they are published and of the literature where they are not. Its phase shifter is 2.75 mm long: longer
than the 2.0 to 2.6 mm of the commercial devices, so that the DSP's driver reaches the extinction the modules show without a separate
driver; a single electrode longer than about 2.5 mm is longer than any published device at 100 GBd and above, so the design's
length is its own, and the design's record sweeps it from 2.25 to 4 mm. Its electrode's signal strips carry a DC resistance beside
their skin loss, an inferred value; the couplers' imbalance weakens the arm a positive drive depletes more, the side
whose chirp costs more at the transmitter test's dispersion (the other side is the falling slope with the drive inverted).

**The corners** (:data:`CORNERS`): the laser at the low end of its kind (``low_laser``), the modulator at the least efficient
commercial V_pi L (``low_efficiency``), and the junction slower, its r_j fitted to the slowest commercial EO bandwidth the profile
cites with the line held (``slow_junction``). Each runs in the time domain as the nominal design does.

**The laser's noise**: ``laser_rin_db_per_hz`` and ``laser_linewidth_hz`` take numbers, the design's; each also takes the name of
a spectrum in :mod:`linkelf.profiles.laser_noise` (a RIN spectrum, a frequency-noise spectrum).

**The photodiode and the TIA as circuits**, as in the 100G pluggable (:mod:`linkelf.profiles.pam4_pluggable`):
the photodiode's ``pd_bandwidth_hz`` is its total into 50 ohm, its circuit (``pd_port_c_f``, ``pd_port_r_ohm``) its output port, its
transit term solved from the total; the TIA a shunt-feedback circuit referred to its pin, its R_F, A0 and f_A derived from its
response (``tia_z_t_ohm`` over ``tia_buffer_gain``, ``tia_bandwidth_hz``, ``tia_q``) under its output buffer's pole
(``tia_buffer_pole_ratio``, 1.5 times the bandwidth) and its loading (``tia_quoted_c_pd_f``, the source its figures
are quoted with, and ``tia_c_in_f``), its noise the circuit's own, its amplifier's e_n calibrated so its averaged
input noise with the quoted source, through the whole response, is the stated 16 pA/rtHz,
and the thermal noise of what its pin sees. The bumps (``pic_bond_l_h``, ``pd_bond_l_h``) are per leg.

**What is not modelled**: reflections back into the laser (an isolator in its package is assumed), a junction capacitance that moves
with the swing (the line is loaded by the capacitance at the bias), forward bias of a junction (the drive stays within the bias), the
heater's thermal crosstalk and the bias controller's dither, the curve's dependence on the wavelength across the lane's band, and the
module's host interface.
"""

from __future__ import annotations

import math

from linkelf.profiles.base import Profile
from linkelf.profiles.design import _ctle_circuit_rows, design_profile
from linkelf.profiles.pam4_pluggable import _derived_rows, _follow_tia

__all__ = ["SIPH_PLUGGABLE", "F_BAUD_GBD", "STATUSES", "DESIGN", "CORNERS", "SPARAMS", "siph_pluggable_profile", "corner_values",
           "trace_gamma"]

#: the profile's name
SIPH_PLUGGABLE = "pam4-200g-siph-pluggable"
#: the signaling rate, GBd (IEEE P802.3dj D3.3 Clause 180)
F_BAUD_GBD = 106.25
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("measured", "commercial", "derived", "fitted", "inferred", "assumption", "standard", "design")

_C180 = "IEEE P802.3dj D3.3 Clause 180 (800GBASE-DR4)"
_OWN = "LinkElf's 200G PAM4 silicon-photonics pluggable reference design, the design's own"
_LIU = "Liu et al., arXiv 2611.35453 (2026)"
_PICDS = "commercial silicon-photonics PIC data sheets for 800G and 1.6T modules: 90 ohm typical differential input impedance"
_DSPDRV = ("3.0 Vppd DSP drivers: three commercial optical DSPs' product briefs (a 3.0 V differential high-swing driver; about "
           "3 Vpp)")
_JOHNSON = ("J. Johnson, ITU-T workshop, 11 July 2026, 'Chromatic dispersion constraints on 400G/lane PAM4 PMDs', slide 4: an industry "
            "simulation's assumptions")
_KHAIRI = "Khairi et al., a 3 nm 200 Gb/s per lane optical DSP transceiver (2024)"
_E2 = ("fitted: with the skin loss a series term the research model's values give 54.3 GHz, so the "
       "unloaded line's impedance and index and the junction's resistance are fitted again to the same targets: a 90 ohm loaded line "
       "of index 3.9 at 53 GHz, within 2.5 % of the light's group index 4.0, and a 55 GHz EO bandwidth of a 2.25 mm modulator from a "
       "matched 90 ohm source, the commercial devices' (three foundries' MZMs: an O-band 200G MZM of 60 GHz, one of 50 GHz and a 2.5 mm "
       "device of 47 GHz); the research model's values were 155.8 ohm, 2.248 and 2.87 ohm mm. Beside the fit, " + _LIU + "'s TCAD of a "
       "lateral junction at this doping gives R_s 2.0 to 2.3 ohm mm and C_pn 180 to 210 fF/mm (r_j c_j 0.36 to 0.48 ps on its "
       "optimized stepped slab; a conventional slab's is larger), against the fit's 0.55 ps")
_FILES = ("LinkElf's 200G silicon-photonics pluggable reference design: the piece as S-parameters, Touchstone file "
          "entries cascaded in its place in signal order (linkelf.blocks.TouchstoneFile: a path, its port order, reference, s2p_as, "
          "frequency limit and direction); empty, its parametric model")
_STUDY = ("LinkElf's 200G silicon-photonics pluggable reference design, the design's own, from its study of the receiver's taps "
          "(run on a model of the link's curves); the design is judged in "
          "the time domain at these numbers, and the study is not run again there")

_TIA_CIRCUIT = ("LinkElf's 200G silicon-photonics pluggable reference design: the TIA as a shunt-feedback "
                "circuit referred to its pin, a representative circuit (C_F = 0, an output buffer of a gain and one pole)")
_TIA_DERIVED = (_TIA_CIRCUIT + ": derived in closed form from the TIA's response (tia_z_t_ohm over tia_buffer_gain, tia_bandwidth_hz, "
                "tia_q) under its buffer's pole (tia_buffer_pole_ratio) and its loading (tia_quoted_c_pd_f with "
                "tia_c_in_f), by linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response; its e_n "
                "calibrated so the circuit's averaged input noise with the quoted source, through the whole response, is "
                "tia_noise_a_per_rthz, R_F at 300 K and tia_i_n_a_per_rthz kept, by "
                "linkelf.core.noise.devices.tia_e_n_for_averaged_noise")

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (F_BAUD_GBD, "GBd", "standard", _C180 + ": the signaling rate"),
    "n_levels": (4, "", "standard", _C180 + ": PAM4"),
    "DER_0": (2.281e-4, "", "standard", "IEEE P802.3dj D3.3 Table 180-19: BERmax, the PMD's bit error ratio less what the adjacent "
                                        "sublayers add (the error ratio profile P802.3dj-D3.3-180-DR's ber_max)"),
    "M": (32, "", "design", _OWN + ": samples per UI of the end-to-end link, the time domain's default (16 before)"),
    "tdecq_samples_per_ui": (64, "", "design", _OWN + ": the TDECQ run's grid, finer than the link's: the analysis shifts its "
                                                      "windows by whole samples, up to 0.047 UI of their 0.05 UI here, and each "
                                                      "0.04 UI window holds several columns; at 32 the shift reaches 0.031 UI and a "
                                                      "window holds one column, and TDECQ reads 0.10 to 0.16 dB apart ("
                                                      "32 before)"),
    # the module DSP's transmitter
    "dsp_amplitude_v": (0.5, "V", "design", _OWN + ": the DSP's DAC's peak level before its output stage's gain"),
    "tx_ffe_taps": (9, "", "measured", _KHAIRI + ": a 9-tap transmitter FFE"),
    "tx_ffe_pre_taps": (2, "", "design", _OWN + ": the Tx FFE's taps before its cursor"),
    "dac_bits": (5.5, "bit", "assumption", "Lam et al. (2021), the requirement of a 200G optical DSP's DAC; a 7-bit DAC measured "
                                           "(" + _KHAIRI + "): the effective number of bits, between the Tx FFE and the hold, full "
                                           "scale the FFE's peak output, its quantization error uniform (0: no DAC)"),
    "tx_jitter_rj_ui": (0.035, "UI", "assumption", _JOHNSON + ": the transmitter's jitter, RMS"),
    "tx_jitter_dd_ui": (0.0, "UI", "assumption", _JOHNSON + ": none beside the RMS jitter"),
    "tx_jitter_mode": ("edge", "", "design", "the design's own (ahead of the default): how the transmitter's "
                       "jitter moves its waveform, each transition of the driver moved by its offset"),
    # its output stage, the driver (direct drive)
    "driver_source_ohm": (45.0, "ohm", "assumption", "matched to the chain, per leg, 90 ohm differential; no 200G driver "
                                                     "publishes its output impedance"),
    "driver_swing_vppd": (1.8, "V", "design", "the swing into a matched load in the driver's linear range, 60 % of its "
                                              "3.0 Vppd rating; differential peak to peak"),
    "driver_full_swing_vppd": (3.0, "V", "commercial", _DSPDRV + ": the rated swing, where the driver's compression has its THD"),
    "driver_thd": (0.02, "", "measured", "Niu et al., IEEE T-MTT (2024): under 2 % THD at 3.56 Vppd"),
    "driver_bandwidth_hz": (65e9, "Hz", "measured", "a 224 Gb/s distributed SiGe driver (IMS), its 3 dB bandwidth; " + _JOHNSON
                                                    + " takes a fourth-order Bessel-Thomson at 65 GHz"),
    "driver_response_order": (4, "", "assumption", _JOHNSON + ": the Bessel-Thomson's order"),
    "driver_noise_v_per_rthz": (14.8e-9, "V/rtHz", "derived", "the driver's own output noise, differential, into a matched load (the "
                                                              "driver waveform's unit, half the open-circuit voltage): "
                                                              "a noise figure of 8 dB at 20 dB of gain from a 50 ohm source per side, "
                                                              "sqrt(2) sqrt(4 k T 50 (F - 1)) 10 / 2; the open-circuit figure is 29.7; "
                                                              "no driver publishes one; the density at low frequency, shaped by the "
                                                              "driver's own response"),
    # the trace to the modulator, the DSP's package and the modulator's pads
    "dsp_package_length_mm": (4.0, "mm", "design", _OWN + ": the DSP package's trace from the driver's die to its ball"),
    "dsp_package_z_ohm": (90.0, "ohm", "design", _OWN + ": differential, matched to the chain"),
    "dsp_package_gamma": ((0.0, 1e-3, 1e-4), "", "design", _OWN + ": gamma_0, a_1, a_2 per mm, as the 100G design's host package"),
    "dsp_package_tau_ns_per_mm": (0.006, "ns/mm", "design", _OWN),
    "dsp_package_c_pad_f": (0.0, "F", "design", _OWN + ": no die pad of its own: the driver's 65 GHz bandwidth is quoted port to port, "
                                                   "its pad inside it, so the pad is deleted, not de-embedded (30 fF before); re-derived "
                                                   "and adopted"),
    "dsp_package_c_ball_f": (30e-15, "F", "design", _OWN + ": the ball"),
    "trace_length_mm": (5.0, "mm", "assumption", "the DSP beside the modulator's chip on the module's board; no module publishes it"),
    "trace_z_ohm": (90.0, "ohm", "assumption", "matched to the chain, differential"),
    "trace_index": (1.84, "", "assumption", "a stripline in a Megtron-7-class laminate, Dk about 3.4"),
    "trace_conductor_db_per_mm": (0.00714, "dB/mm", "assumption", "at 1 GHz, growing as sqrt(f): with the dielectric term 0.07 dB/mm at "
                                                                  "53 GHz, usual for this laminate class"),
    "trace_dielectric_db_per_mm": (0.000335, "dB/mm", "assumption", "at 1 GHz, growing as f: Df about 0.002 at Dk 3.4"),
    "pic_bond_l_h": (50e-12, "H", "assumption", "a flip-chip bump to the modulator's pad, per leg; a 28 nm driver flip-chipped on a "
                                                "silicon modulator puts 150 pH at its far end (Li et al., Nat. Electron. 2023)"),
    "pic_pad_c_f": (30e-15, "F", "assumption", "the modulator's RF pad, per leg to ground"),
    # the modulator: its junction, phase shifter and electrode
    "mzm_length_m": (2.75e-3, "m", "design", "2.75 mm, V_pi 5.45 V, for direct drive; longer than the commercial "
                                             "2.0 to 2.6 mm (a foundry PDK's cell 2 mm, another foundry's devices 2.25 to 2.58 mm)"),
    "mzm_doping_per_cm3": (6.7e17, "cm^-3", "measured", _LIU + ", Methods: the core's doping on both sides of the junction"),
    "mzm_bias_v": (2.5, "V", "measured", _LIU + ", section 4: the large-signal reverse bias per junction"),
    "mzm_v_pi_l_v_m": (0.015, "V m", "commercial", "1.5 V cm per arm at about 2 to 2.5 V of bias, V_pi 6.7 V at 2.25 mm; 1.4 V cm (a "
                                                   "foundry's 2.5 mm device, V_pi 5.6 V) to 1.6 V cm (a foundry PDK's cell, 2 mm, "
                                                   "V_pi about 8 V, arXiv 2509.20267)"),
    "mzm_law": ("abrupt", "", "derived", "an abrupt junction of equal doping, its depletion charge sqrt(V_bi + V), its built-in voltage "
                                        "from the doping (Sze and Ng, Physics of Semiconductor Devices, 2007)"),
    "mzm_loss_db_per_mm": (1.3, "dB/mm", "assumption", "the phase shifter's loss at the bias, inside the whole-modulator bounds of about "
                                                       "0.8 (a foundry's, 2025) to 2.2 dB/mm (" + _LIU + ")"),
    "mzm_loss_slope_db_per_mm_v": (-0.084, "dB/mm/V", "derived", "the free carriers' index-to-absorption ratio |dn| / dk at 1.31 um "
                                                                 "for the doping on both sides, 21.6 by R. A. Soref and B. R. Bennett's "
                                                                 "1.3 um coefficients (IEEE JQE 23(1), 1987), through V_pi L: "
                                                                 "-10 log10(e) 2 pi / (V_pi L |dn| / dk) per volt of the depletion "
                                                                 "coordinate, -0.32 dB/mm from 0 to 3 V on the square-root law, both "
                                                                 "sides depleted alike (-0.093 before); the other "
                                                                 "published fit at 1.3 um, Nedeljkovic, Soref and Mashanovich (IEEE "
                                                                 "Photonics J. 3(6), 2011), gives -0.077"),
    "mzm_c_junction_f_per_m": (198e-12, "F/m", "derived", "0.198 fF/um per junction: an abrupt junction of 220 nm height at 6.7e17 per "
                                                          "cm^3 and the bias, by the depletion approximation (its -2kT/q term would add "
                                                          "0.8 %); " + _LIU + "'s TCAD gives 180 to 210 fF/mm at -3 V, where this "
                                                          "law gives 185"),
    "mzm_r_junction_ohm_m": (2.79e-3, "ohm m", "fitted", "2.79 ohm mm per junction, " + _E2),
    "mzm_insertion_loss_db": (0.57, "dB", "commercial", "the couplers' and the modulator's waveguides' loss, set so that the on-chip loss "
                                                       "at the bias is the commercial 3.5 dB at 2.25 mm with the phase shifters' 2.9 dB "
                                                       "(on-chip insertion loss 2.1 to 5.4 dB across vendors and foundries)"),
    "mzm_extinction_ratio_db": (25.0, "dB", "assumption", "the static extinction, the couplers' imbalance; not pinned by any source "
                                                          "read. The weaker coupler weight is on the arm a positive drive depletes "
                                                          "more, the model's side: which arm a fabricated coupler "
                                                          "weakens is not drawn, and the other side is the same device on the falling "
                                                          "slope with the drive inverted, its chirp of the other sign; this side's "
                                                          "chirp costs the more at the transmitter test's dispersion"),
    "mzm_optical_group_index": (4.0, "", "assumption", "a 220 nm silicon rib waveguide at 1311 nm: a semi-vectorial mode solve of "
                                                       "400 to 500 nm ribs on a 90 to 100 nm slab gives 3.96 to 3.99 (silicon's "
                                                       "dispersion from H. H. Li, 1980, silica's from Malitson, 1965; LinkElf's own"
                                                       "); no published O-band measurement found"),
    "electrode_z_ohm": (155.5, "ohm", "fitted", "the unloaded line's impedance, differential, " + _E2),
    "electrode_index": (2.239, "", "fitted", "the unloaded line's microwave index, " + _E2),
    "electrode_skin_loss_db_per_cm_rtghz": (0.146, "dB/cm/rtGHz", "derived", "the unloaded line's skin loss at 1 GHz: a 50 ohm silicon "
                                                                             "modulator line's, scaled by 1/Z to the higher impedance "
                                                                             "of a wider gap at the same strip width (Wheeler's "
                                                                             "incremental-inductance rule gives a little less; a "
                                                                             "narrower strip would raise it)"),
    "electrode_r_dc_ohm_per_m": (2.0 / 2.75e-3, "ohm/m", "inferred", "the signal strips' DC resistance per leg, 2.0 ohm over the "
                                                                    "design's 2.75 mm, per metre so that it follows the length; the "
                                                                    "line's series term is then a flat conductor's internal "
                                                                    "impedance, this at DC and the skin loss above. "
                                                                    "Inferred: no commercial modulator publishes its electrode's metal "
                                                                    "or width. At DC it is 3 um of aluminium at 0.011 ohm/sq (IHP's "
                                                                    "open SG13G2 PDK's top metal, typical; 0.0075 to 0.0145 over its "
                                                                    "corners) over a strip 15.1 um wide (3 um strips 10 to 30 um wide "
                                                                    "give 3.0 to 1.0 ohm, 2 um of aluminium 3.0 ohm at 15.1 um). The "
                                                                    "model's conductor is the slab that meets both this and the line's "
                                                                    "own skin loss (261 ohm/m per leg at 1 GHz): about 21.8 um by "
                                                                    "2.08 um at aluminium's 3.3e-8 ohm m, its corner f_c 7.74 GHz, "
                                                                    "where the skin depth is its half-thickness. A 3 um strip 15.1 um "
                                                                    "wide would carry more skin loss than the line's (at least 315 "
                                                                    "ohm/m at 1 GHz, its current uniform around it), so the line's "
                                                                    "fitted loss and this metal are not one drawn strip's; the value "
                                                                    "moves no static level, "
                                                                    "and the whole resistance moves the EO bandwidth by 0.02 GHz"),
    "electrode_termination_ohm": (90.0, "ohm", "commercial", _PICDS + ": the termination on chip equal to the line, differential"),
    # the laser and the light path
    "laser_power_dbm": (20.0, "dBm", "measured", "100 mW uncooled 1311 nm CW DFB data sheets (two vendors)"),
    "laser_lanes": (4, "", "measured", "one laser shared by four lanes (commercial 800G and 1.6T module data sheets)"),
    "laser_split_excess_db": (0.5, "dB", "assumption", "the splitter's loss beyond its 1:4 share"),
    "laser_coupling_db": (1.5, "dB", "assumption", "the laser's coupling into the silicon chip; not published"),
    "route_loss_db": (1.5, "dB", "assumption", "the chip's routing and monitor taps after the modulator: 0 to 2 dB beyond the modulator "
                                               "and the couplers in a module's power budget"),
    "fiber_coupling_db": (0.82, "dB", "measured", "the chip's edge coupler to the fiber, 0.82 dB measured (Nanophotonics 2024; below "
                                                   "2 dB, APN 2025): the one loss of the light path with a published "
                                                   "measurement, taken so that the launch reaches the commercial modules' 2.5 to 4.0 dBm "
                                                   "average (with 1.5 dB, an assumption, the outer OMA is short of the OMA_outer limit)"),
    "laser_rin_db_per_hz": (-150.0, "dB/Hz", "assumption", _JOHNSON + "; kimber_3dj_01a_2603 (IEEE 802.3dj): an industry model's RIN"),
    "laser_linewidth_hz": (10e6, "Hz", "assumption", _JOHNSON + ": an industry model's linewidth"),
    "laser_smsr_db": (45.0, "dB", "measured", "an uncooled high-power DFB (CLEO 2022)"),
    "laser_wavelength_nm": (1311.0, "nm", "standard", _C180 + ": inside the lane's 1304.5 to 1317.5 nm"),
    # the fiber
    "fiber_length_m": (500.0, "m", "standard", _C180 + ": 800GBASE-DR4's reach"),
    "fiber_attenuation_db_per_km": (0.35, "dB/km", "design", _OWN + ": a nominal fiber at 1311 nm; the clause's cabling allows 0.5"),
    "fiber_zero_dispersion_wavelength_nm": (1312.0, "nm", "design", _OWN + ": a nominal fiber"),
    # the module's receiver
    "pd_responsivity_a_per_w": (0.9, "A/W", "measured", "a germanium waveguide photodiode at 1310 nm (imec, 2025; iSiPP300)"),
    "pd_bandwidth_hz": (70e9, "Hz", "measured", "a germanium photodiode of about 70 GHz (" + _KHAIRI + "), its -3 dB bandwidth into 50 "
                                               "ohm, its RC included; its transit term is solved from it"),
    "pd_dark_current_a": (20e-9, "A", "assumption", "Kuschnerov et al. (2022), a model's value, negligible beside the TIA's noise"),
    "pd_port_r_ohm": (1e4, "ohm", "design", _OWN + ": the photodiode's shunt resistance"),
    "pd_port_c_f": (40e-15, "F", "design", _OWN + ": the photodiode's capacitance with its pad"),
    "pd_bond_l_h": (50e-12, "H", "assumption", "a flip-chip bump between the photodiode and the TIA (a commercial TIA's data sheet: "
                                               "photodiode flip-chip bumps), per leg"),
    "tia_z_t_ohm": (3000.0, "ohm", "measured", "Bhatt et al. (2021): about 3 kohm of transimpedance; quoted with its source "
                                               "(tia_quoted_c_pd_f)"),
    "tia_bandwidth_hz": (60e9, "Hz", "commercial", "a commercial 200G TIA's data sheet; quoted with its source (tia_quoted_c_pd_f)"),
    "tia_noise_a_per_rthz": (16e-12, "A/rtHz", "assumption", "lam_b400g_01a_210329 (IEEE 802.3 B400G), a model's input-referred noise, "
                                                          "16 pA/rtHz averaged over the TIA's bandwidth (by the textbook's definition, "
                                                          "the output noise's RMS over the whole "
                                                          "response, the output buffer's pole bounding it"
                                                          ", over the midband transimpedance and sqrt(BW); 11.5 to 18.8 "
                                                          "pA/rtHz across published TIAs), with the quoted source (tia_quoted_c_pd_f); "
                                                          "the circuit's amplifier noise is calibrated to it"
                                                          "; 0, a noiseless TIA"),
    "tia_i_n_a_per_rthz": (0.0, "A/rtHz", "assumption", _TIA_CIRCUIT + ": the amplifier's input current noise, none (a field-effect "
                                                                   "input, its gate current's shot noise negligible); the averaged "
                                                                   "figure's rest above R_F's is its e_n"),
    "tia_port_ohm": (50.0, "ohm", "design", _OWN + ": the TIA's output resistance, per leg; its input is the circuit's Z_in(f), "
                                                  "R_F / (A0 + 1) = 39.85 ohm at DC as derived under the buffer's pole ("
                                                  "50.0 with no pole)"),
    "tia_quoted_c_pd_f": (40e-15, "F", "assumption", _OWN + ": the source the TIA's figures are quoted with, a photodiode's capacitance "
                                                            "at its pin, the design's own photodiode's with its pad; no "
                                                            "data sheet's test source is published to the design; no bond"),
    "tia_c_in_f": (30.6e-15, "F", "assumption", _TIA_CIRCUIT + ": the amplifier's input capacitance with its pad, the rest of the "
                                                               "loading C_T; chosen so that the derived input resistance "
                                                               "is 50 ohm with no buffer pole (39.85 ohm with one"
                                                               ")"),
    "tia_buffer_gain": (7.5, "V/V", "assumption", _TIA_CIRCUIT + ": the output buffer's gain; the loop's R_T is tia_z_t_ohm over it"),
    "tia_buffer_pole_ratio": (1.5, "", "assumption", _TIA_CIRCUIT + ": the output buffer's pole over the quoted bandwidth"
                                                                    ", so the loop is solved so the loop times the pole is the "
                                                                    "quoted response; None, no pole (the loop alone)"),
    "tia_q": (2 ** -0.5, "", "assumption", _TIA_CIRCUIT + ": the loop's Q with the quoted source, Butterworth"),
    "ac_corner_hz": (5e6, "Hz", "design", _OWN + ": the AC coupling at the DSP's input"),
    "rx_clock_rj_ui": (0.02, "UI", "assumption", "kimber_3dj_01a_2505 (IEEE 802.3dj), a model's sampling clock jitter, RMS"),
    "f_z": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's zero at f_b / 4 (as IEEE 802.3 Equation (93A-22) takes it); "
                                                    + _KHAIRI + " has a CTLE in its front end"),
    "f_p1": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's first pole at f_b / 4"),
    "f_p2": (F_BAUD_GBD, "GHz", "design", _OWN + ": the CTLE's second pole at f_b"),
    "g_DC": ("[-12:1:0]", "dB", "design", _OWN + ": the CTLE's DC gains"),
    # the CTLE's circuit level: the system level by default, the circuit's values illustrative
    **{k: (v, u, "design" if k in ("ctle_topology", "ctle_circuit_noise", "ctle_circuit_compression") else "assumption", _OWN + ": " + why)
       for k, (v, u, why) in _ctle_circuit_rows(F_BAUD_GBD * 1e9).items()},
    "N_qb": (5.5, "bit", "assumption", "a 7-bit ADC (" + _KHAIRI + "; Wang et al., ISSCC 2024), its effective number of bits near "
                                       "Nyquist, between the sampler and the Rx FFE, its quantization error uniform (0: no ADC)"),
    "P_qc": (1e-7, "", "design", _OWN + ": the ADC's clipping probability, which sets its full scale by the clip rule on the link's pulse"),
    "ffe_pre_tap_len": (1, "", "design", _STUDY + ": the Rx FFE's pre-cursor taps"),
    "ffe_post_tap_len": (6, "", "design", _STUDY + ": the Rx FFE's post-cursor taps"),
    "N_b": (1, "UI", "design", _STUDY + ": the DFE's taps"),
}
DESIGN.update(_derived_rows(DESIGN, _TIA_DERIVED))

#: The pieces of the design's electrical chain as S-parameters: ``{name: (value, unit, status, source)}`` as
#: :data:`DESIGN`'s rows, each ``<piece>_sparams``, in signal order. A value is what the piece's class takes as ``sparams=``: one or
#: more Touchstone file entries (:class:`linkelf.blocks.TouchstoneFile`, a path or a mapping of its fields) cascaded in order inside
#: the piece; empty (the reference design's), the piece's parametric model of :data:`DESIGN`.
SPARAMS = {f"{piece}_sparams": ((), "", "design", f"{_FILES}: {what}") for piece, what in (
    ("dsp_package", "the DSP's package from its die to its ball, given from the die (PackageNetwork dsp_pkg)"),
    ("trace", "the module board's trace from the DSP to the modulator's chip, given from the DSP's side (BoardNetwork trace)"),
    ("pic_bond", "the bump or bond wire to the modulator's pad (SeriesImpedance pic_bond)"),
    ("pic_pad", "the modulator's RF pad (ShuntAdmittance pic_pad)"),
    ("pd_bond", "the bump or bond wire from the photodiode to the TIA (SeriesImpedance pd_bond)"))}

#: the corners (module notes): ``{name: {value: replacement}}``, each from its source; the nominal corner changes nothing
CORNERS = {
    "nominal": {},
    "low_laser": {"laser_power_dbm": (18.5, "70 mW, the low end of uncooled high-power DFBs (two vendors' data sheets), as at the end of life or "
                                            "hot")},
    "low_efficiency": {"mzm_v_pi_l_v_m": (0.016, "1.6 V cm, a foundry PDK's cell (arXiv 2509.20267), the least efficient of the "
                                                 "commercial devices")},
    "slow_junction": {"mzm_r_junction_ohm_m": (3.43e-3, "3.43 ohm mm per junction (r_j c_j 0.68 ps), fitted to the slowest commercial "
                                                       "EO bandwidth the profile cites (a foundry's 2.5 mm device, 47 GHz) with the "
                                                       "line held: a junction's process corner, its metal unchanged")},
}


def siph_pluggable_profile(**design) -> Profile:
    """The 200G PAM4 silicon-photonics pluggable reference design's profile (module notes).

    Parameters
    ----------
    **design
        A value of :data:`DESIGN` or :data:`SPARAMS` to change, by its name (``mzm_length_m=3e-3``, say; or
        ``trace_sparams=["trace.s4p"]``, the board's trace as a Touchstone file); the TIA's circuit
        (:data:`~linkelf.profiles.pam4_pluggable.TIA_DERIVED`) follows its response and loading and its noise.

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`SIPH_PLUGGABLE`, its noise set ``"physical"``: the TIA's own noise
        (:class:`~linkelf.core.noise.declarations.OwnNoise`, its ``noise_a_per_rthz``, the input-referred current
        noise ``tia.input_noise`` placed through its transimpedance, and the thermal noise of what its pin sees,
        ``tia.output_noise``, as the block holds them; placed by :func:`~linkelf.system.config.configure`), and its builder (``builder``, :func:`~linkelf.system.build.build_link`). Each
        value's source is its status and its source.

    Raises
    ------
    ValueError
        A name that is not one of :data:`DESIGN` or :data:`SPARAMS`, or a row of the TIA's circuit given directly (it follows from
        the response and loading).

    Examples
    --------
    >>> p = siph_pluggable_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.value("mzm_length_m")
    ('design', 106.25, 0.0002281, 0.00275)
    >>> p.parameters["electrode_z_ohm"].source.split(":")[0]
    'fitted'
    >>> round(p.value("mzm_v_pi_l_v_m") / p.value("mzm_length_m"), 3)          # V_pi, V
    5.455
    """
    rows = {**DESIGN, **SPARAMS}
    unknown = sorted(set(design) - set(rows))
    if unknown:
        raise ValueError(f"not values of the silicon-photonics pluggable reference design: {unknown}; they are {sorted(rows)}")
    values = {}
    for k, (v, unit, status, source) in rows.items():
        changed = k in design
        values[k] = (design[k] if changed else v, unit, f"{'design' if changed else status}: "
                     f"{'changed from the reference design' if changed else source}")
    from linkelf.core.noise import declarations as NS

    _follow_tia(values, design, _TIA_DERIVED)
    noise = (NS.OwnNoise("tia"),)
    values["noise_through"] = (("tia",), "", "the TIA's input-referred current noise placed through its transimpedance")
    return design_profile(SIPH_PLUGGABLE, values=values, noise=noise, noise_set="physical", source=_OWN, builder="siph_pluggable")


def corner_values(corner: str) -> dict:
    """The values a corner of :data:`CORNERS` changes, ``{name: value}``.

    Examples
    --------
    >>> corner_values("low_laser")
    {'laser_power_dbm': 18.5}
    """
    if corner not in CORNERS:
        raise ValueError(f"corner is one of {tuple(CORNERS)}, not {corner!r}")
    return {k: v for k, (v, _) in CORNERS[corner].items()}


def trace_gamma(profile: Profile) -> tuple[tuple[float, float, float], float]:
    """The trace's loss and delay in IEEE 802.3's line form (Equations (93A-9) to (93A-11)): ``([gamma_0, a_1, a_2], tau)`` per mm, from
    the profile's conductor loss (dB/mm at 1 GHz, growing as sqrt(f)), dielectric loss (dB/mm at 1 GHz, growing as f) and index. The
    form's a_2 term carries its own phase, (1 - j 2/pi ln f), so the line is causal: a loss growing as f
    with no phase of its own has a response that starts before its delay.

    Examples
    --------
    >>> g, tau = trace_gamma(siph_pluggable_profile())
    >>> [round(x, 9) for x in g], round(tau, 7)
    ([0.0, 0.000822023, 3.8568e-05], 0.0061376)
    """
    np_per_db = math.log(10.0) / 20.0
    a1 = float(profile.value("trace_conductor_db_per_mm")) * np_per_db           # Np/mm at 1 GHz, f in GHz
    a2 = float(profile.value("trace_dielectric_db_per_mm")) * np_per_db
    tau = float(profile.value("trace_index")) / 299.792458                       # ns/mm
    return (0.0, a1, a2), tau
