"""The 100G PAM4 pluggable reference design's profile: a host SerDes, its channel to a module, the module's driver and EML, 2 km of
single-mode fiber, the photodiode, TIA and the channel back to the host's receiver.

A design profile (kind ``"design"``) of one reference design, 100 Gb/s per lane in PAM4 at 53.125 GBd in the O band, a
100GBASE-FR1-class link: LinkElf's own design, judged against a bit error ratio target end to end and by TDECQ against the
100GBASE-DR transmitter's test (:func:`~linkelf.system.build.build_link` builds it by the builder the profile names,
:func:`~linkelf.system.run.run_system` runs it). It names parameters, never knobs:
the builders read them.

**Where each value comes from** (:data:`DESIGN`, one row per value: value, unit, status, source). The status says what kind of
value it is:

- ``"measured"``: a published measurement of that quantity;
- ``"derived"``: computed from cited measurements, by a fit or a formula (each row says which);
- ``"assumption"``: a modelling choice that no measurement pins;
- ``"standard"``: a value an IEEE 802.3 clause or table sets;
- ``"design"``: the design's own choice, a reference design's (the host's channel, the module's package and the receive side).

The EML and its driver follow a literature survey of 53 GBd O-band EMLs. Its sources, cited by row:

- [J22] IEEE 802.3df task force contribution johnson_3df_01a_221011 (October 2022): a measured O-band CWDM EML's extinction curve and
  chirp at three biases, its PAM4 operating point (outer extinction 5.8 dB and RLM 0.90 at 0.6 Vpp about -1.45 V) and alpha on the
  four levels (0, 0.43, 0.76, 1.08), and its model's RIN, linewidth and transmitter jitter;
- [M23] an EML vendor's technical report (2023), an uncooled CWDM EML chip: its biases at 5 and 85 C, its extinction at 1.0 Vpp,
  its 53 and 48 GHz responses on the submount; [M22] the same vendor's technical report (2022): a 50 ohm drive;
- [T19] Trajkovic et al., IEEE J. Sel. Topics Quantum Electron. (2019): extracted R_s of 4.1 to 11.3 ohm of InP EAMs;
- [S] and [MA] two linear EML drivers' data sheets: 2 % and under 4 % THD, 48 GHz;
- IEEE Std 802.3-2022 Clause 140 (100GBASE-DR and FR1) and IEEE Std 802.3ck-2022 Table 163-11 (the host transmitter's equalizer,
  its die, its edge T_r and its SNR_TX with the DAC inside it, as 120D.3.1.6
  measures the transmitter's SNDR),
  and Tables 162-20, 163-11 and 120F-8 (the host transmitter's jitter: 0.01 UI RMS of random jitter and 0.02 UI of dual-Dirac
  jitter; it was [J22]'s 0.025 UI RMS for its EML model).

**The laser's noise**: ``eml_rin_db_per_hz`` and ``eml_linewidth_hz`` take numbers, the design's; each also takes the name of a
spectrum in :mod:`linkelf.profiles.laser_noise` (a RIN spectrum, a frequency-noise spectrum).

**The EML's curve** is a threshold-cubic absorption law, T(V) = 10^(-k ((V_t - V)_+)^n / 10), V_t = -0.52 V, k = 3.6 dB/V^3, n = 3,
fitted to [J22]'s three numbers: its linear-power inflection at -1.45 V, and 5.80 dB of outer extinction with an RLM of 0.906 for four
equal steps over 0.6 Vpp there. It is tabulated from -2.30 to -0.50 V in 0.05 V steps and held beyond (:func:`eml_curve`). Its
chirp follows the bias: the cubic alpha(V) = 1.669 V^3 + 6.607 V^2 + 10.273 V + 6.692 through [J22]'s twelve level values (rms
0.003), valid from -2.0 to -0.9 V and held beyond (:func:`eml_alpha_curve`; ``eml_alpha_model`` ``"constant"`` takes the constant
``eml_chirp_alpha`` 0.6 in its place, the value at the bias, adequate for DR, FR1 and LR1).

**The temperature corners** (:data:`CORNERS`): the nominal design, and the cold (5 C) and hot (85 C) corners of [M23]'s uncooled chip:
the bias it tracks (-2.35 and -1.05 V), the curve stretched about it (by 1.92 and 1.37, derived to give [M23]'s 5.0 and 7.15 dB of
outer extinction at 1.0 Vpp), the junction's capacitance (90 and 100 fF, derived to give its 53 and 48 GHz), and a 1.0 Vpp swing.

**The module's package** is a 2 mm line of 100 ohm differential, which in LinkElf's pair model is a matched 50 ohm single-ended line
(the driver's 50 ohm and the EML's 50 ohm termination at its ends): a line of 50 ohm differential here would be 25 ohm per leg,
a reflection of -1/3 at each end, which no matched module carries.

**The TIA's noise** (``tia_noise_a_per_rthz``) is the design's nominal, 30 pA/rtHz averaged over the TIA's bandwidth as data sheets
quote it (within the 20 to 40 pA/rtHz of typical TIAs at this rate, with margin), with the source its figures are quoted with
(``tia_quoted_c_pd_f``). The link takes it as the circuit's own noise (the circuit
calibrated): R_F's thermal noise, the amplifier's input current noise ``tia_i_n_a_per_rthz`` (0, an assumption) and its input voltage
noise e_n, each placed in the circuit where it acts, e_n (``tia_e_n_v_per_rthz``, derived) set so that the circuit's averaged input
noise with the quoted source is the stated 30 (:func:`~linkelf.core.noise.devices.tia_averaged_noise`, the textbook's definition,
the output noise's RMS over the whole response, its output buffer's pole bounding it, over the midband
transimpedance and the square root of the -3 dB bandwidth). With the link's own front end the same circuit gives what that front end
makes of it. 0 states a noiseless TIA. The design's first version had set 12 pA/rtHz, with no source; the records of its
first versions hold their figures at that value, then at 30 taken as a flat spectral density.

**The photodiode and the TIA as circuits**. The photodiode's ``pd_bandwidth_hz`` is its total into 50 ohm, its RC
included; its equivalent circuit (``pd_port_c_f``, ``pd_port_r_ohm``) is its output port, and its transit term is solved from the
total (:class:`~linkelf.blocks.optical.Photodetector`). The TIA is a shunt-feedback circuit referred to its pin
(:meth:`~linkelf.blocks.analog.Tia.from_shunt_feedback` with ``port``): its input port is the circuit's Z_in(f), so the bond wire
(``pd_bond_l_h``, per leg) and any package files between the photodiode and the TIA end in what the TIA presents, and the TIA's
noise takes what its pin sees. The circuit follows from the TIA's response and its loading: its quoted
transimpedance and bandwidth (``tia_z_t_ohm``, ``tia_bandwidth_hz``), its Q (``tia_q``), its output buffer's gain
(``tia_buffer_gain``) and pole (``tia_buffer_pole_ratio``, 1.5 times the bandwidth, the loop is solved so the loop
times the pole is the quoted response), on the loading C_T of the source its figures are quoted with (``tia_quoted_c_pd_f``, 40 fF at its pin) and
the amplifier's input with its pad (``tia_c_in_f``); R_F, A0 and f_A (``tia_r_f_ohm``, ``tia_a0``, ``tia_f_a_hz``) are derived in
closed form, not given. With that source the circuit has the quoted bandwidth and transimpedance; with the link's own front end
it has what that front end gives. Its noise is the circuit's own, calibrated to the stated figure with the quoted source, and the
thermal noise of the photodiode's shunt resistance and of any lossy piece before the pin.

**The host's receiver** is AC coupling, a CTLE, a sampler, an ADC, a symbol-spaced FFE of
``ffe_pre_tap_len`` (3) pre-cursor and ``ffe_post_tap_len`` (10) post-cursor taps and a slicer with a DFE of ``N_b`` (2) taps, the
taps solved by minimum mean-square error from the link itself (by the profile's builder). The three numbers are the
design's own, from a study of the slicer's margin (read at a detector error ratio of 1e-4, the target's bit error ratio being
2.4e-4) against them (pre-cursor taps 0 to 4, post-cursor taps 0 to 12, DFE taps 0 to 2): the smallest set beyond
which more taps add under 0.1 dB. The study with no converters gave no DFE taps; at the design's values it gives two: the ADC's
quantization noise, which every FFE tap carries and a DFE does not, makes a DFE worth more than before. (The study ranked them on
a model of the link's curves; the design is judged in the time domain.)

**The converters** are values of the host SerDes's models, the design's own: the transmitter's DAC of
``host_dac_bits`` (6) bits between its FFE and its hold, its full scale the FFE's peak output, in both setups (the TDECQ setup's
transmitter is the same host transmitter); and the receiver's ADC between the sampler and the Rx FFE, of ``N_qb`` (5) bits, its
full scale the clip level at which it clips with probability ``P_qc`` (1e-7) on the link's pulse at the ADC. Each converter's bits
are its effective number of bits under the uniform quantization error's convention: a quantizer of that many bits over its full
scale F, its error of RMS LSB / sqrt(12), LSB = 2 F / (2^N - 1), with no other noise added. The time domain, which judges the
design, quantizes the signal sample by sample. Both resolutions are the design's own: IEEE 802.3's tables at 100 Gb/s per lane carry no quantizer, and no table gives a
transmitter DAC's resolution. ``N_qb`` and ``P_qc`` take the names a design profile gives an ADC (the COM sheet's,
:mod:`linkelf.profiles.design`); 0 bits of either converter leaves it out.

**The host receiver's clock**: the sampler's random jitter, ``rx_clock_rj_ui``, 0.01 UI RMS (188 fs at f_b), the
design's own, as the NRZ reference design names it; IEEE 802.3's tables at 100 Gb/s per lane give no value for a
host receiver's clock. The TDECQ setup's reference receiver is IEEE 802.3's, with its own clock recovery, and does not take it.

**The electrical pieces as S-parameters** (:data:`SPARAMS`): each piece of the electrical chain, the host's package,
board and connector on either side, the module's bond wire and package, the photodiode's bond wire and package, takes one or more
Touchstone files in place of its parametric model, the value ``<piece>_sparams`` (a list of paths, or of mappings of a
:class:`~linkelf.blocks.network.TouchstoneFile`'s fields: path, port order, reference, ``s2p_as``, frequency limit, direction),
cascaded in signal order as one block of the piece's name. The names are the pieces' as an engineer calls them, each with
``_sparams``, the ending the package's blocks take S-parameters under (``sparams=``), one per piece and side, so that a measured
board and a modelled connector mix. Empty, the reference design's, the piece is its parametric model and the design's links are as
they were. The photodiode's package has no parametric model here (its pad is in ``pd_port_c_f``); files given for it are inserted
after the bond wire.
"""

from __future__ import annotations

import math

import numpy as np

from linkelf.profiles import noise as PN
from linkelf.profiles.base import Profile
from linkelf.profiles.design import _ctle_circuit_rows, design_profile

__all__ = ["PAM4_PLUGGABLE", "F_BAUD_GBD", "STATUSES", "DESIGN", "CORNERS", "SPARAMS", "pam4_pluggable_profile", "eml_curve",
           "eml_alpha_curve", "tx_ffe_ranges", "tia_circuit_values", "tia_calibrated_e_n", "TIA_RESPONSE", "TIA_NOISE", "TIA_DERIVED"]

#: the profile's name
PAM4_PLUGGABLE = "pam4-100g-pluggable"
#: the signaling rate, GBd (IEEE Std 802.3-2022 Table 140-6)
F_BAUD_GBD = 53.125
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("measured", "derived", "assumption", "standard", "design")

_J22 = "[J22] IEEE 802.3df contribution johnson_3df_01a_221011 (2022)"
_M23 = "[M23] an EML vendor's technical report (2023), uncooled CWDM EML"
_M22 = "[M22] the same vendor's technical report (2022)"
_T19 = "[T19] Trajkovic et al., IEEE JSTQE (2019)"
_DRV = "two linear EML drivers' data sheets: one 2 % THD at 48 GHz, the other under 4 % THD"
_OWN = "LinkElf's 100G PAM4 pluggable reference design, the design's own"
_C140 = "IEEE Std 802.3-2022 Clause 140"
_CK_TX = ("IEEE Std 802.3ck-2022 Table 163-11, the COM values of Clause 163's backplane (KR) channel at 100 Gb/s per lane, taken for "
          "the host transmitter (the host transmitter's die and noise from 802.3ck)")
_CK_TR = ("IEEE Std 802.3ck-2022 163.10.1, whose text sets T_r at 7.5 ps for COM with Table 163-11 (the table holds no T_r), taken "
          "for the host transmitter")
_R358 = ("re-derived and adopted: "
         "IEEE 802.3 states every lumped capacitance of a package, board or connector per leg (Annex 93A, Equation (93A-8))")
_STUDY = ("LinkElf's 100G PAM4 pluggable reference design, the design's own, from its study of the host receiver's taps at the "
          "design's values: the smallest numbers beyond which one more tap adds under 0.1 dB of the "
          "statistical engine's margin")
_TIA = ("LinkElf's 100G PAM4 pluggable reference design, the design's own nominal: 30 pA/rtHz averaged "
        "over the TIA's bandwidth with its quoted source (tia_quoted_c_pd_f), by the textbook's definition: the "
        "output noise's RMS over the whole response, the output buffer's pole bounding it, divided by the midband "
        "transimpedance and sqrt(BW); within the 20 to 40 pA/rtHz of typical TIAs at this rate, with margin; the circuit's "
        "amplifier noise is calibrated to it; 0, a noiseless TIA")
_TIA_CIRCUIT = ("LinkElf's 100G PAM4 pluggable reference design: the TIA as a shunt-feedback circuit referred "
                "to its pin, a representative circuit (C_F = 0, an output buffer of a gain and one pole)")
_TIA_DERIVED = (_TIA_CIRCUIT + ": derived in closed form from the TIA's response (tia_z_t_ohm over tia_buffer_gain, tia_bandwidth_hz, "
                "tia_q) under its buffer's pole (tia_buffer_pole_ratio) and its loading (tia_quoted_c_pd_f with "
                "tia_c_in_f), by linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response; its e_n "
                "calibrated so the circuit's averaged input noise with the quoted source, through the whole response, is "
                "tia_noise_a_per_rthz, R_F at 300 K and tia_i_n_a_per_rthz kept, by "
                "linkelf.core.noise.devices.tia_e_n_for_averaged_noise")


def _pole_hz(bandwidth_hz: float, buffer_pole_ratio: float | None) -> float | None:
    return None if buffer_pole_ratio is None else float(buffer_pole_ratio) * float(bandwidth_hz)


def tia_circuit_values(z_t_ohm: float, bandwidth_hz: float, q: float, c_quoted_f: float, c_in_f: float, buffer_gain: float,
                       buffer_pole_ratio: float | None = None) -> dict:
    """A pluggable's TIA as a shunt-feedback circuit from its response and its loading: R_F, A0 and the
    amplifier's pole f_A, in closed form by :meth:`ShuntFeedbackTia.from_response
    <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>` with C_F = 0, from its quoted transimpedance and
    bandwidth, its Q, and its loading: the source the figures were quoted with (a photodiode's capacitance at its pin) and the
    amplifier's input capacitance with its pad; the loop's R_T is the quoted transimpedance over the output buffer's gain, and the
    loop is solved under the buffer's pole at ``buffer_pole_ratio`` times the bandwidth so the loop times the pole is the quoted
    response (None: no pole, the loop alone).

    Examples
    --------
    >>> v = tia_circuit_values(1000.0, 40e9, 2 ** -0.5, 40e-15, 65.9e-15, 2.5)
    >>> round(v["tia_r_f_ohm"], 2), round(v["tia_a0"], 3), round(v["tia_f_a_hz"] / 1e9, 2)
    (450.0, 8.0, 53.23)
    >>> v = tia_circuit_values(1000.0, 40e9, 2 ** -0.5, 40e-15, 65.9e-15, 2.5, 1.5)
    >>> round(v["tia_r_f_ohm"], 2), round(v["tia_a0"], 3), round(v["tia_f_a_hz"] / 1e9, 2)
    (439.85, 10.037, 68.42)
    """
    from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia

    t = ShuntFeedbackTia.from_response(z_t_ohm / buffer_gain, c_t_f=c_quoted_f + c_in_f, c_pd_f=c_quoted_f, bandwidth_hz=bandwidth_hz,
                                       q=q, buffer_bandwidth_hz=_pole_hz(bandwidth_hz, buffer_pole_ratio))
    return {"tia_r_f_ohm": t.r_f_ohm, "tia_a0": t.a0, "tia_f_a_hz": t.f_a_hz}


def tia_calibrated_e_n(z_t_ohm: float, bandwidth_hz: float, q: float, c_quoted_f: float, c_in_f: float, buffer_gain: float,
                       buffer_pole_ratio: float | None, averaged_a_per_rthz: float, i_n_a_per_rthz: float = 0.0) -> float:
    """A pluggable's TIA amplifier's input voltage noise e_n, calibrated so the circuit's averaged input noise with its quoted source,
    through the whole response with the buffer's pole, is the stated figure:
    the circuit of :func:`tia_circuit_values` referred to its pin, R_F at 300 K and i_n as given, by
    :func:`~linkelf.core.noise.devices.tia_e_n_for_averaged_noise`; 0 for a stated 0 (a noiseless TIA). The block calibrates its own
    circuit the same way when it is built; this row is the record of it.

    Examples
    --------
    >>> round(tia_calibrated_e_n(1000.0, 40e9, 2 ** -0.5, 40e-15, 65.9e-15, 2.5, None, 30e-12) * 1e9, 4)
    1.0413
    >>> round(tia_calibrated_e_n(1000.0, 40e9, 2 ** -0.5, 40e-15, 65.9e-15, 2.5, 1.5, 30e-12) * 1e9, 4)
    1.241
    """
    from linkelf.core.noise.devices import tia_e_n_for_averaged_noise
    from linkelf.core.signal.analog.tia_circuit import OutputBuffer, QuotedSource, ShuntFeedbackTia

    if float(averaged_a_per_rthz) == 0.0:
        return 0.0
    pole = _pole_hz(bandwidth_hz, buffer_pole_ratio)
    t = ShuntFeedbackTia.from_response(z_t_ohm / buffer_gain, c_t_f=c_quoted_f + c_in_f, c_pd_f=c_quoted_f, bandwidth_hz=bandwidth_hz,
                                       q=q, i_n_a_per_rthz=i_n_a_per_rthz, buffer_bandwidth_hz=pole)
    if pole is None:
        return tia_e_n_for_averaged_noise(t.at_pin(), float(averaged_a_per_rthz), QuotedSource(c_quoted_f))
    return tia_e_n_for_averaged_noise(t.at_pin(), float(averaged_a_per_rthz), QuotedSource(c_quoted_f),
                                      buffer=OutputBuffer(float(buffer_gain), pole))


#: the rows a pluggable's TIA circuit is built from, its response and its loading, in :func:`tia_circuit_values`'s order
TIA_RESPONSE = ("tia_z_t_ohm", "tia_bandwidth_hz", "tia_q", "tia_quoted_c_pd_f", "tia_c_in_f", "tia_buffer_gain", "tia_buffer_pole_ratio")
#: the rows its noise is calibrated from besides: the averaged figure and the amplifier's i_n
TIA_NOISE = ("tia_noise_a_per_rthz", "tia_i_n_a_per_rthz")
#: the circuit's rows derived from them (not given directly)
TIA_DERIVED = ("tia_r_f_ohm", "tia_a0", "tia_f_a_hz", "tia_e_n_v_per_rthz")
_DERIVED_UNITS = {"tia_r_f_ohm": "ohm", "tia_a0": "V/V", "tia_f_a_hz": "Hz", "tia_e_n_v_per_rthz": "V/rtHz"}


def _derived(values) -> dict:
    """The derived rows' values from ``values`` (name -> value; the pole's ratio None for none)."""
    num = [None if values[k] is None and k == "tia_buffer_pole_ratio" else float(values[k]) for k in TIA_RESPONSE + TIA_NOISE]
    v = tia_circuit_values(*num[:len(TIA_RESPONSE)])
    v["tia_e_n_v_per_rthz"] = tia_calibrated_e_n(*num)
    return v


def _derived_rows(rows: dict, source: str) -> dict:
    """The circuit's rows derived from the response, loading and noise rows of ``rows``."""
    v = _derived({k: rows[k][0] for k in TIA_RESPONSE + TIA_NOISE})
    return {k: (v[k], _DERIVED_UNITS[k], "derived", source) for k in TIA_DERIVED}


def _follow_tia(values: dict, design: dict, derived_source: str) -> None:
    """Derive the TIA's circuit again where a response or loading row changed; a circuit row given directly is
    refused, since it follows from them."""
    given = sorted(k for k in TIA_DERIVED if k in design)
    if given:
        raise ValueError(f"{', '.join(given)}: the TIA's circuit follows from its response and loading and its e_n "
                         f"from its averaged noise; give {', '.join(TIA_RESPONSE + TIA_NOISE)} instead")
    if any(k in design for k in TIA_RESPONSE + TIA_NOISE):
        v = _derived({k: values[k][0] for k in TIA_RESPONSE + TIA_NOISE})
        for k in TIA_DERIVED:
            values[k] = (v[k], _DERIVED_UNITS[k], f"derived: {derived_source}; derived again from the changed figures")


_CK_JITTER = ("IEEE Std 802.3ck-2022 Tables 162-20, 163-11 and 120F-8, a 100G-per-lane host transmitter's jitter in COM")
_CONV = "LinkElf's 100G PAM4 pluggable reference design, the design's own"
_FILES = ("LinkElf's 100G PAM4 pluggable reference design: the piece as S-parameters, Touchstone file entries "
          "cascaded in its place in signal order (linkelf.blocks.TouchstoneFile: a path, its port order, reference, s2p_as, frequency "
          "limit and direction); empty, its parametric model")

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (F_BAUD_GBD, "GBd", "standard", _C140 + ", Table 140-6: the signaling rate"),
    "n_levels": (4, "", "standard", _C140 + ": PAM4"),
    "DER_0": (2.4e-4, "", "standard", _C140 + ", 140.1: the bit error ratio at the PMD service interface"),
    "M": (32, "", "design", _OWN + ": samples per UI of the end-to-end link, the time domain's default (16 before)"),
    "tdecq_samples_per_ui": (64, "", "design", _OWN + ": the TDECQ run's grid, finer than the link's: the analysis shifts its "
                                                      "windows by whole samples, up to 0.047 UI of their 0.05 UI here, and each "
                                                      "0.04 UI window holds several columns; at 32 the shift reaches 0.031 UI and a "
                                                      "window holds one column, and TDECQ reads 0.10 to 0.16 dB apart ("
                                                      "32 before)"),
    # the host's transmitter and its channel to the module
    "host_amplitude_v": (0.4, "V", "design", _OWN + ": the SerDes's peak level"),
    "host_tx_ffe_taps": (5, "", "standard", "IEEE Std 802.3ck-2022 Table 163-11: c(-3) to c(1)"),
    "host_dac_bits": (6, "bit", "design", _CONV + ": the host transmitter DAC's effective number of bits, between its FFE and its "
                                                  "hold, full scale the FFE's peak output, its quantization error uniform, RMS LSB / "
                                                  "sqrt(12); no IEEE 802.3 table gives a transmitter DAC's resolution (0: no DAC)"),
    "host_port_ohm": (50.0, "ohm", "design", _OWN + ": the SerDes's and the driver's ports, per leg"),
    "host_package_length_mm": (12.0, "mm", "design", _OWN),
    "host_package_z_ohm": (90.0, "ohm", "design", _OWN + ": differential"),
    "host_package_gamma": ((0.0, 1e-3, 1e-4), "", "design", _OWN + ": gamma_0, a_1, a_2 per mm"),
    "host_package_tau_ns_per_mm": (0.006, "ns/mm", "design", _OWN),
    "host_package_c_pad_f": (60e-15, "F", "design", _OWN + ": the die pad of the receive side's package (the host's SerDes receiver); "
                                                    "the transmit side's die is Table 163-11's (host_tx_die_c_d_f, host_tx_die_l_s_h, "
                                                    "host_tx_die_c_b_f), in its package's slots"),
    "host_tx_die_c_d_f": (120e-15, "F", "standard", _CK_TX + ": the die's capacitance C_d, per leg, in the host transmitter package's "
                                                             "pad slot, replacing the 60 fF pad there; the table's "
                                                             "C_p, 87 fF per leg at the package-to-board interface, is not used: the "
                                                             "design's host package has no ball capacitance"),
    "host_tx_die_l_s_h": (0.12e-9, "H", "standard", _CK_TX + ": the die's series inductance L_s, in the package's l_comp slot"),
    "host_tx_die_c_b_f": (30e-15, "F", "standard", _CK_TX + ": the bump's capacitance C_b, per leg, in the package's c_bump slot"),
    "host_tx_t_r_s": (7.5e-12, "s", "standard", _CK_TR + ": the transition time T_r, the Gaussian edge of Equation (93A-46) on the "
                                                         "transmitter itself (PamTransmitter.edge; -2.40 dB at "
                                                         "f_b / 2); 0: the ideal hold"),
    "host_snr_tx_db": (33.0, "dB", "standard", _CK_TX + ": SNR_TX, the transmitter's signal to noise and distortion, referred as "
                                                        "host_snr_tx_referral states, the DAC's quantization (host_dac_bits) counted "
                                                        "inside it: the transmitter adds only the remainder, its noise per symbol "
                                                        "against its peak level A (about 37.6 dB at the design's taps); a DAC whose "
                                                        "error alone reaches SNR_TX is refused; inf: no noise"),
    "host_snr_tx_referral": ("sndr", "", "standard", "IEEE Std 802.3ck-2022 162.9.4.6, whose transmitter SNDR is measured as IEEE "
                             "Std 802.3-2022 120D.3.1.6 sets out: 'sndr', SNR_TX is that SNDR "
                             "at the transmitter's output, the peak p_max of its own linear fit pulse (162.9.4.1.1's fit: 85.8.3.3.5 with "
                             "N_p 200 and D_p 4, on PRBS13Q) at its operating taps, levels, DAC and edge, over the fit's error "
                             "sigma_e (the DAC's quantization among it) and the noise sigma_n at a low-slope point in a run of "
                             "identical symbols, without the test system's response; 'peak', SNR_TX against the peak level A with "
                             "the DAC's LSB^2 / 12 inside it, 178A's form (train E's first build)"),
    "host_board_length_mm": (150.0, "mm", "design", _OWN),
    "host_board_z_ohm": (100.0, "ohm", "design", _OWN + ": differential"),
    "host_board_gamma": ((0.0, 3.8206e-4, 9.5909e-5), "", "design", _OWN + ": gamma_0, a_1, a_2 per mm"),
    "host_board_tau_ns_per_mm": (5.79e-3, "ns/mm", "design", _OWN),
    "host_connector_l_h": (0.15e-9, "H", "design", _OWN),
    "host_connector_c_f": (40e-15, "F", "design", _OWN + ": the connector's 80 fF per leg to the ground, across the pair 40 fF (the "
                                                  "ConnectorNetwork's c_f), its return loss 13.2 dB at f_b / 2, just above (better "
                                                  "than) the 11 to 13 dB of 112G-class connectors (80 fF across the pair before, 160 "
                                                  "fF per leg, 6.1 dB); "
                                                  + _R358),
    # the module's driver
    "driver_source_ohm": (50.0, "ohm", "measured", _M22 + ": the EML's drive impedance"),
    "driver_bandwidth_hz": (45e9, "Hz", "assumption", _DRV + ": a fourth-order Bessel-Thomson at 45 GHz, bracketed by the 48 GHz"),
    "driver_response_order": (4, "", "assumption", _DRV + ": the Bessel-Thomson's order"),
    "driver_thd": (0.02, "", "derived", _DRV + ": a tanh whose full swing sits at about half its limit"),
    "tx_jitter_rj_ui": (0.01, "UI", "standard", _CK_JITTER + ": the host transmitter's random jitter, RMS (sigma_RJ there)"),
    "tx_jitter_dd_ui": (0.02, "UI", "standard", _CK_JITTER + ": the host transmitter's dual-Dirac jitter, peak (A_DD there)"),
    "tx_jitter_mode": ("edge", "", "design", "the design's own (ahead of the default): how the transmitter's "
                       "jitter moves its waveform, each transition of the driver moved by its offset"),
    # the module's package and bond
    "module_bond_l_h": (0.25e-9, "H", "design", _OWN),
    "module_package_length_mm": (2.0, "mm", "design", _OWN),
    "module_package_z_ohm": (100.0, "ohm", "design", _OWN + ": differential, a matched 50 ohm single-ended line (module notes)"),
    "module_package_c_pad_f": (0.0, "F", "design", _OWN + ": no pad after the bond: the submount's pad is inside the EML's "
                                                      "junction capacitance, fitted to its 48 GHz measured probe-on-submount, and a pad "
                                                      "before the bond is the driver's, inside its quoted response (40 fF before); "
                                                      + _R358),
    # the EML: its curve, bias and swing
    "eml_curve_vt_v": (-0.52, "V", "derived", _J22 + ": the threshold-cubic law fitted to its operating point"),
    "eml_curve_k_db": (3.6, "dB/V^3", "derived", _J22 + ": the threshold-cubic law fitted to its operating point"),
    "eml_curve_order": (3, "", "derived", _J22 + ": the threshold-cubic law"),
    "eml_curve_span_v": ((-2.30, -0.50), "V", "derived", _J22 + ": tabulated over this span, held beyond"),
    "eml_curve_step_v": (0.05, "V", "derived", _J22 + ": the table's step"),
    "eml_bias_v": (-1.45, "V", "measured", _J22 + ": the linear-power inflection"),
    "eml_swing_vpp": (0.60, "V", "measured", _J22 + ": the swing at the junction"),
    "eml_chirp_alpha": (0.60, "", "measured", _J22 + ": alpha at the bias"),
    "eml_alpha_cubic": ((1.669, 6.607, 10.273, 6.692), "", "derived", _J22 + ": alpha(V) = a V^3 + b V^2 + c V + d through its twelve "
                                                                             "level values, rms 0.003"),
    "eml_alpha_span_v": ((-2.0, -0.9), "V", "derived", _J22 + ": the span of the published alphas, held beyond"),
    "eml_alpha_model": ("bias", "", "design", _OWN + ": alpha follows the bias (\"bias\") or is eml_chirp_alpha (\"constant\")"),
    # its electrode
    "eml_r_termination_ohm": (50.0, "ohm", "assumption", _T19 + ": common practice; no named EML's value is published"),
    "eml_r_series_ohm": (8.0, "ohm", "derived", _T19 + ": the middle of its 4.1 to 11.3 ohm"),
    "eml_c_junction_f": (100e-15, "F", "derived", _M23 + ": sets the junction's response to its 48 GHz (pad included)"),
    # its laser and the light
    "eml_power_dbm": (10.0, "dBm", "derived", _M23 + ": a facet OMA of 7.8 dBm, inside its 5.3 to 8.6 dBm"),
    "eml_insertion_loss_db": (5.8, "dB", "derived", "an OMA of +2.0 dBm and an average of +1.3 dBm at TP2, inside measured modules'"),
    "eml_rin_db_per_hz": (-145.0, "dB/Hz", "assumption", _J22 + ": its EML model's RIN"),
    "eml_linewidth_hz": (2e6, "Hz", "assumption", "a standalone 1310 nm DFB's 1 to 2 MHz"),
    "eml_wavelength_nm": (1311.0, "nm", "measured", _M23 + "; " + _C140),
    # the corners
    "cold_bias_v": (-2.35, "V", "measured", _M23 + ": the bias at 5 C"),
    "cold_stretch": (1.92, "", "derived", _M23 + ": 5.0 dB of outer extinction at 1.0 Vpp"),
    "cold_c_junction_f": (90e-15, "F", "derived", _M23 + ": its 53 GHz at 5 C"),
    "hot_bias_v": (-1.05, "V", "measured", _M23 + ": the bias at 85 C"),
    "hot_stretch": (1.37, "", "derived", _M23 + ": 7.15 dB of outer extinction at 1.0 Vpp"),
    "hot_c_junction_f": (100e-15, "F", "derived", _M23 + ": its 48 GHz at 85 C"),
    "corner_swing_vpp": (1.0, "V", "measured", _M23 + ": the swing at both corners"),
    # the fiber
    "fiber_length_m": (2e3, "m", "standard", _C140 + ", Table 140-5: 100GBASE-FR1's reach"),
    "fiber_attenuation_db_per_km": (0.35, "dB/km", "design", _OWN),
    "fiber_zero_dispersion_wavelength_nm": (1312.0, "nm", "design", _OWN + ": a nominal fiber"),
    # the module's receiver
    "pd_responsivity_a_per_w": (0.8, "A/W", "design", _OWN),
    "pd_bandwidth_hz": (50e9, "Hz", "design", _OWN + ": the photodiode's -3 dB bandwidth into 50 ohm, its RC included; "
                                                     "its transit term is solved from it"),
    "pd_dark_current_a": (1e-8, "A", "design", _OWN),
    "pd_port_r_ohm": (1e4, "ohm", "design", _OWN + ": the photodiode's shunt resistance"),
    "pd_port_c_f": (40e-15, "F", "design", _OWN + ": the photodiode's capacitance"),
    "pd_bond_l_h": (0.2e-9, "H", "design", _OWN + ": per leg"),
    "tia_z_t_ohm": (1000.0, "ohm", "design", _OWN + ": the TIA's quoted transimpedance, with its quoted source (tia_quoted_c_pd_f)"),
    "tia_bandwidth_hz": (40e9, "Hz", "design", _OWN + ": the TIA's quoted -3 dB bandwidth, with its quoted source (tia_quoted_c_pd_f)"),
    "tia_noise_a_per_rthz": (30e-12, "A/rtHz", "design", _TIA),
    "tia_i_n_a_per_rthz": (0.0, "A/rtHz", "assumption", _TIA_CIRCUIT + ": the amplifier's input current noise, none (a field-effect "
                                                                   "input, its gate current's shot noise negligible); the averaged "
                                                                   "figure's rest above R_F's is its e_n"),
    "tia_port_ohm": (50.0, "ohm", "design", _OWN + ": the TIA's output resistance; its input is the circuit's Z_in(f), R_F / (A0 + 1) "
                                                  "= 39.85 ohm at DC as derived under the buffer's pole (50.0 "
                                                  "with no pole)"),
    "tia_quoted_c_pd_f": (40e-15, "F", "assumption", _OWN + ": the source the TIA's figures are quoted with, a photodiode's capacitance "
                                                            "at its pin, the design's own photodiode's; no bond; part "
                                                            "of the loading C_T"),
    "tia_c_in_f": (65.9e-15, "F", "assumption", _TIA_CIRCUIT + ": the amplifier's input capacitance with its pad, the rest of the "
                                                               "loading C_T; chosen so that the derived input resistance "
                                                               "is 50 ohm with no buffer pole (39.85 ohm with one"
                                                               ")"),
    "tia_buffer_gain": (2.5, "V/V", "assumption", _TIA_CIRCUIT + ": the output buffer's gain; the loop's R_T is tia_z_t_ohm over it"),
    "tia_buffer_pole_ratio": (1.5, "", "assumption", _TIA_CIRCUIT + ": the output buffer's pole over the quoted bandwidth"
                                                                    ", so the loop is solved so the loop times the pole is the "
                                                                    "quoted response; None, no pole (the loop alone)"),
    "tia_q": (2 ** -0.5, "", "assumption", _TIA_CIRCUIT + ": the loop's Q with the quoted source, Butterworth"),
    # the host's receiver
    "ac_corner_hz": (5e6, "Hz", "design", _OWN + ": the AC coupling at the host's input"),
    "rx_clock_rj_ui": (0.01, "UI", "design", "LinkElf's 100G PAM4 pluggable reference design, the design's own"
                                            ": the random jitter of the host receiver's sampling clock, RMS; IEEE 802.3's "
                                            "tables at 100 Gb/s per lane give no value for a host receiver's clock"),
    "f_z": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's zero at f_b / 4 (as IEEE 802.3 Equation (93A-22) takes it)"),
    "f_p1": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's first pole at f_b / 4"),
    "f_p2": (F_BAUD_GBD, "GHz", "design", _OWN + ": the CTLE's second pole at f_b"),
    "g_DC": ("[-12:1:0]", "dB", "design", _OWN + ": the CTLE's DC gains"),
    # the CTLE's circuit level: the system level by default, the circuit's values illustrative
    **{k: (v, u, "design" if k in ("ctle_topology", "ctle_circuit_noise", "ctle_circuit_compression") else "assumption", _OWN + ": " + why)
       for k, (v, u, why) in _ctle_circuit_rows(F_BAUD_GBD * 1e9).items()},
    "N_qb": (5, "bit", "design", _CONV + ": the host receiver ADC's effective number of bits, between the sampler and the Rx FFE, "
                                  "its quantization error uniform, RMS LSB / sqrt(12) (0: no ADC)"),
    "P_qc": (1e-7, "", "design", _CONV + ": the ADC's clipping probability, which sets its full scale by the clip rule on the link's "
                                  "pulse at the ADC"),
    "ffe_pre_tap_len": (3, "", "design", _STUDY + ": the Rx FFE's pre-cursor taps"),
    "ffe_post_tap_len": (10, "", "design", _STUDY + ": the Rx FFE's post-cursor taps"),
    "N_b": (2, "UI", "design", _STUDY + ": the DFE's taps"),
}
DESIGN.update(_derived_rows(DESIGN, _TIA_DERIVED))

#: The pieces of the design's electrical chain as S-parameters: ``{name: (value, unit, status, source)}`` as
#: :data:`DESIGN`'s rows, each ``<piece>_sparams``, in signal order. A value is what the piece's class takes as ``sparams=``: one or
#: more Touchstone file entries (:class:`linkelf.blocks.TouchstoneFile`, a path or a mapping of its fields) cascaded in order inside
#: the piece, from the side the source names (a receive-side host piece is turned round, so its files are given as the transmit
#: side's are); empty (the reference design's), the piece's parametric model of :data:`DESIGN`.
SPARAMS = {f"{piece}_sparams": ((), "", "design", f"{_FILES}: {what}") for piece, what in (
    ("host_tx_package", "the host's package on the transmit side, given from its die (PackageNetwork host_tx_pkg)"),
    ("host_tx_board", "the host's board trace on the transmit side, given from the package's side (BoardNetwork host_tx_board)"),
    ("host_tx_connector", "the host's connector on the transmit side, given from the board's side (ConnectorNetwork host_tx_conn)"),
    ("module_bond", "the module's bond wire from the driver (SeriesImpedance module_bond)"),
    ("module_package", "the module's package to the EML's electrode, given from the driver's side (PackageNetwork module_pkg)"),
    ("pd_bond", "the photodiode's bond wire to the TIA (SeriesImpedance pd_bond)"),
    ("pd_package", "the photodiode's package or submount between its bond and the TIA, given from the bond's side (block pd_pkg): "
                   "the reference design has none, its pad's capacitance in pd_port_c_f, so files here add to that port"),
    ("host_rx_connector", "the host's connector on the receive side, given from the board's side as the transmit side's and turned "
                          "round on the link (ConnectorNetwork host_rx_conn, flip)"),
    ("host_rx_board", "the host's board trace on the receive side, given from the package's side and turned round on the link "
                      "(BoardNetwork host_rx_board, flip)"),
    ("host_rx_package", "the host's package on the receive side, given from its die and turned round on the link (PackageNetwork "
                        "host_rx_pkg, flip)"))}

#: the temperature corners (module notes): ``{name: (bias name, stretch name, capacitance name, swing name)}``; the nominal corner's
#: stretch is 1
CORNERS = {
    "nominal": ("eml_bias_v", None, "eml_c_junction_f", "eml_swing_vpp"),
    "cold": ("cold_bias_v", "cold_stretch", "cold_c_junction_f", "corner_swing_vpp"),
    "hot": ("hot_bias_v", "hot_stretch", "hot_c_junction_f", "corner_swing_vpp"),
}


def pam4_pluggable_profile(**design) -> Profile:
    """The 100G PAM4 pluggable reference design's profile (module notes).

    Parameters
    ----------
    **design
        A value of :data:`DESIGN` or :data:`SPARAMS` to change, by its name (``fiber_length_m=500``, say; or
        ``host_tx_board_sparams=["board.s4p"]``, the host's transmit board as a Touchstone file); the TIA's circuit
        (:data:`TIA_DERIVED`) follows its response and loading (:data:`TIA_RESPONSE`) and its noise
        (:data:`TIA_NOISE`).

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`PAM4_PLUGGABLE`, its noise set ``"physical"``: the TIA's own noise
        (:class:`~linkelf.core.noise.declarations.OwnNoise`, its circuit's own noise calibrated to the averaged figure
        and the thermal noise of what its pin sees, ``tia.output_noise``, as the block holds them, so a setting of the block, its
        ``averaged_noise_a_per_rthz``, moves them; with the figure stated 0, a noiseless TIA and its ``noise_a_per_rthz``; placed by
        :func:`~linkelf.system.config.configure`), and its builder (``builder``, :func:`~linkelf.system.build.build_link`). Each
        value's source is its status and its source.

    Raises
    ------
    ValueError
        A name that is not one of :data:`DESIGN` or :data:`SPARAMS`, or a row of the TIA's circuit given directly
        (:data:`TIA_DERIVED`: it follows from the response and loading); a ``host_snr_tx_db`` that is not a number or
        is minus infinity (inf: no noise); a ``host_snr_tx_referral`` other than ``"sndr"`` or ``"peak"``.

    Examples
    --------
    >>> p = pam4_pluggable_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.value("eml_bias_v")
    ('design', 53.125, 0.00024, -1.45)
    >>> p.parameters["eml_bias_v"].source.split(":")[0]
    'measured'
    >>> p.value("noise")
    (OwnNoise(block='tia'),)
    """
    rows = {**DESIGN, **SPARAMS}
    unknown = sorted(set(design) - set(rows))
    if unknown:
        raise ValueError(f"not values of the pluggable reference design: {unknown}; they are {sorted(rows)}")
    snr = design.get("host_snr_tx_db", 0.0)
    if isinstance(snr, (int, float)) and not (math.isfinite(snr) or snr == math.inf):
        raise ValueError(f"host_snr_tx_db, SNR_TX in dB, is a finite number or inf (no noise), not {snr!r}")
    referral = design.get("host_snr_tx_referral", "sndr")
    if referral not in ("sndr", "peak"):
        raise ValueError(f"host_snr_tx_referral is 'sndr' (SNR_TX as 120D.3.1.6 measures it) or 'peak', not {referral!r}")
    values = {}
    for k, (v, unit, status, source) in rows.items():
        changed = k in design
        values[k] = (design[k] if changed else v, unit, f"{'design' if changed else status}: "
                     f"{'changed from the reference design' if changed else source}")
    from linkelf.core.noise import declarations as NS

    _follow_tia(values, design, _TIA_DERIVED)
    noise = (NS.OwnNoise("tia"),)
    values["noise_through"] = (("tia",), "", "the TIA's input-referred current noise placed through its transimpedance")
    return design_profile(PAM4_PLUGGABLE, values=values, noise=noise, noise_set="physical", source=_OWN, builder="pam4_pluggable")


def _value(profile: Profile, name: str):
    return profile.value(name)


def eml_curve(profile: Profile | None = None) -> tuple[np.ndarray, np.ndarray]:
    """The EML's static curve as a table (v, T) at the nominal corner (module notes): T(V) = 10^(-k ((V_t - V)_+)^n / 10) over the
    profile's span in its step, held beyond by the block.

    Examples
    --------
    >>> v, t = eml_curve()
    >>> float(v[0]), float(v[-1]), v.size, round(float(10 * np.log10(np.interp(-1.45, v, t))), 2)     # -2.9 dB at the bias
    (-2.3, -0.5, 37, -2.9)
    """
    p = pam4_pluggable_profile() if profile is None else profile
    lo, hi = (float(x) for x in _value(p, "eml_curve_span_v"))
    step = float(_value(p, "eml_curve_step_v"))
    v = np.round(np.linspace(lo, hi, int(round((hi - lo) / step)) + 1), 10)
    vt, k, n = float(_value(p, "eml_curve_vt_v")), float(_value(p, "eml_curve_k_db")), float(_value(p, "eml_curve_order"))
    return v, 10.0 ** (-k * np.clip(vt - v, 0.0, None) ** n / 10.0)


def eml_alpha_curve(profile: Profile | None = None, *, points: int = 111) -> tuple[np.ndarray, np.ndarray] | None:
    """alpha(V) as a table (v, alpha) over the profile's span, from its cubic (module notes); None when the design takes the constant
    ``eml_chirp_alpha`` (``eml_alpha_model`` ``"constant"``).

    Examples
    --------
    >>> v, a = eml_alpha_curve()
    >>> round(float(np.interp(-1.45, v, a)), 2), round(float(a[0]), 2), round(float(a[-1]), 2)
    (0.6, -0.78, 1.58)
    """
    p = pam4_pluggable_profile() if profile is None else profile
    model = _value(p, "eml_alpha_model")
    if model == "constant":
        return None
    if model != "bias":
        raise ValueError(f"{p.name}: eml_alpha_model is 'bias' or 'constant', not {model!r}")
    lo, hi = (float(x) for x in _value(p, "eml_alpha_span_v"))
    v = np.linspace(lo, hi, int(points))
    return v, np.polyval(np.asarray(_value(p, "eml_alpha_cubic"), dtype=float), v)


def tx_ffe_ranges() -> tuple[tuple[float, float], ...]:
    """The host transmitter's equalizer ranges, c(-3) to c(1), (low, high) each: IEEE Std 802.3ck-2022 Table 163-11's, the cursor
    from its minimum to 1 (read from :func:`~linkelf.profiles.com_tables.com_table`).

    Examples
    --------
    >>> tx_ffe_ranges()
    ((-0.06, 0.0), (0.0, 0.12), (-0.34, 0.0), (0.54, 1.0), (-0.2, 0.0))
    """
    from linkelf.profiles.com_tables import com_table

    rows = {r.symbol: r.value for r in com_table("802.3ck-2022-163").rows if r.table == "163-11"}
    span = lambda s: (float(rows[s]["min"]), float(rows[s]["max"]))           # noqa: E731
    return span("c(-3)"), span("c(-2)"), span("c(-1)"), (float(rows["c(0)"]), 1.0), span("c(1)")
