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
- [M23] Mitsubishi Electric ADVANCE 184, TR2 (2023), an uncooled CWDM EML chip: its biases at 5 and 85 C, its extinction at 1.0 Vpp,
  its 53 and 48 GHz responses on the submount; [M22] Mitsubishi Electric ADVANCE 177, TR5 (2022): a 50 ohm drive;
- [T19] Trajkovic et al., IEEE J. Sel. Topics Quantum Electron. (2019): extracted R_s of 4.1 to 11.3 ohm of InP EAMs;
- [S] Semtech GN1862 and [MA] MACOM MAOM-005321 linear EML drivers: 2 % and under 4 % THD, 48 GHz;
- IEEE Std 802.3-2022 Clause 140 (100GBASE-DR and FR1) and IEEE Std 802.3ck-2022 Table 163-11 (the host transmitter's equalizer),
  and Tables 162-20, 163-11 and 120F-8 (the host transmitter's jitter: 0.01 UI RMS of random jitter and 0.02 UI of dual-Dirac
  jitter; it was [J22]'s 0.025 UI RMS for its EML model).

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

**The TIA's noise** (``tia_noise_a_per_rthz``) is the design's nominal, 30 pA/rtHz input-referred and flat: within the 20 to 40
pA/rtHz of typical TIAs at this rate, with margin. The design's first version had set 12 pA/rtHz, with no source; the records of
its first versions hold their figures at that value, the later ones at the nominal.

**The host's receiver** is AC coupling, a CTLE, a sampler, an ADC, a symbol-spaced FFE of
``ffe_pre_tap_len`` (3) pre-cursor and ``ffe_post_tap_len`` (10) post-cursor taps and a slicer with a DFE of ``N_b`` (2) taps, the
taps solved by minimum mean-square error from the link itself (by the profile's builder). The three numbers are the
design's own, from its study of the statistical engine's margin (read at the pattern walk's detector error ratio of 1e-4, the
target's bit error ratio being 2.4e-4) against them (pre-cursor taps 0 to 4, post-cursor taps 0 to 12, DFE
taps 0 to 2): the smallest set beyond which more taps add under 0.1 dB. The study with no converters gave no DFE taps; at the
design's values it gives two: the ADC's quantization noise, which every FFE tap carries and a DFE does not, makes a DFE worth more
than before. With the statistical engine taking the ADC's error by its bounded distribution it gives the same three numbers.

**The converters** are values of the host SerDes's models, the design's own: the transmitter's DAC of
``host_dac_bits`` (6) bits between its FFE and its hold, its full scale the FFE's peak output, in both setups (the TDECQ setup's
transmitter is the same host transmitter); and the receiver's ADC between the sampler and the Rx FFE, of ``N_qb`` (5) bits, its
full scale the clip level at which it clips with probability ``P_qc`` (1e-7) on the link's pulse at the ADC. Each converter's bits
are its effective number of bits under the uniform quantization error's convention: a quantizer of that many bits over its full
scale F, its error of RMS LSB / sqrt(12), LSB = 2 F / (2^N - 1), with no other noise added. The time domain quantizes; the
statistical engine's pattern path runs the DAC on its patterns and takes the ADC's error by its own distribution, uniform on plus or
minus LSB / 2 per sample through the FFE's taps (earlier it took it as a Gaussian of variance LSB^2 / 12). Both
resolutions are the design's own: IEEE 802.3's tables at 100 Gb/s per lane carry no quantizer, and no table gives a
transmitter DAC's resolution. ``N_qb`` and ``P_qc`` take the names a design profile gives an ADC (the COM sheet's,
:mod:`linkelf.profiles.design`); 0 bits of either converter leaves it out.

**The host receiver's clock**: the sampler's random jitter, ``rx_clock_rj_ui``, 0.01 UI RMS (188 fs at f_b), the
design's own, as the NRZ reference design names it; IEEE 802.3's tables at 100 Gb/s per lane give no value for a
host receiver's clock. The TDECQ setup's reference receiver is IEEE 802.3's, with its own clock recovery, and does not take it.
"""

from __future__ import annotations

import numpy as np

from linkelf.profiles import noise as PN
from linkelf.profiles.base import Profile
from linkelf.profiles.design import design_profile

__all__ = ["PAM4_PLUGGABLE", "F_BAUD_GBD", "STATUSES", "DESIGN", "CORNERS", "pam4_pluggable_profile", "eml_curve", "eml_alpha_curve",
           "tx_ffe_ranges"]

#: the profile's name
PAM4_PLUGGABLE = "pam4-100g-pluggable"
#: the signaling rate, GBd (IEEE Std 802.3-2022 Table 140-6)
F_BAUD_GBD = 53.125
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("measured", "derived", "assumption", "standard", "design")

_J22 = "[J22] IEEE 802.3df contribution johnson_3df_01a_221011 (2022)"
_M23 = "[M23] Mitsubishi Electric ADVANCE 184 TR2 (2023), uncooled CWDM EML"
_M22 = "[M22] Mitsubishi Electric ADVANCE 177 TR5 (2022)"
_T19 = "[T19] Trajkovic et al., IEEE JSTQE (2019)"
_DRV = "linear EML drivers' data sheets: Semtech GN1862 (2 % THD, 48 GHz), MACOM MAOM-005321 (under 4 % THD)"
_OWN = "LinkElf's 100G PAM4 pluggable reference design, the design's own"
_C140 = "IEEE Std 802.3-2022 Clause 140"
_STUDY = ("LinkElf's 100G PAM4 pluggable reference design, the design's own, from its study of the host receiver's taps at the "
          "design's values: the smallest numbers beyond which one more tap adds under 0.1 dB of the "
          "statistical engine's margin")
_TIA = ("LinkElf's 100G PAM4 pluggable reference design, the design's own nominal: input-referred, flat; set within "
        "the 20 to 40 pA/rtHz of typical TIAs at this rate, with margin")
_CK_JITTER = ("IEEE Std 802.3ck-2022 Tables 162-20, 163-11 and 120F-8, a 100G-per-lane host transmitter's jitter in COM")
_CONV = "LinkElf's 100G PAM4 pluggable reference design, the design's own"

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (F_BAUD_GBD, "GBd", "standard", _C140 + ", Table 140-6: the signaling rate"),
    "n_levels": (4, "", "standard", _C140 + ": PAM4"),
    "DER_0": (2.4e-4, "", "standard", _C140 + ", 140.1: the bit error ratio at the PMD service interface"),
    "M": (16, "", "design", _OWN + ": samples per UI of the end-to-end link"),
    "tdecq_samples_per_ui": (32, "", "design", _OWN + ": the TDECQ run's grid, where its windows move in steps of 1/32 UI, below the "
                                                      "0.05 UI they shift by"),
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
    "host_package_c_pad_f": (60e-15, "F", "design", _OWN),
    "host_board_length_mm": (150.0, "mm", "design", _OWN),
    "host_board_z_ohm": (100.0, "ohm", "design", _OWN + ": differential"),
    "host_board_gamma": ((0.0, 3.8206e-4, 9.5909e-5), "", "design", _OWN + ": gamma_0, a_1, a_2 per mm"),
    "host_board_tau_ns_per_mm": (5.79e-3, "ns/mm", "design", _OWN),
    "host_connector_l_h": (0.15e-9, "H", "design", _OWN),
    "host_connector_c_f": (80e-15, "F", "design", _OWN),
    # the module's driver
    "driver_source_ohm": (50.0, "ohm", "measured", _M22 + ": the EML's drive impedance"),
    "driver_bandwidth_hz": (45e9, "Hz", "assumption", _DRV + ": a fourth-order Bessel-Thomson at 45 GHz, bracketed by the 48 GHz"),
    "driver_response_order": (4, "", "assumption", _DRV + ": the Bessel-Thomson's order"),
    "driver_thd": (0.02, "", "derived", _DRV + ": a tanh whose full swing sits at about half its limit"),
    "tx_jitter_rj_ui": (0.01, "UI", "standard", _CK_JITTER + ": the host transmitter's random jitter, RMS (sigma_RJ there)"),
    "tx_jitter_dd_ui": (0.02, "UI", "standard", _CK_JITTER + ": the host transmitter's dual-Dirac jitter, peak (A_DD there)"),
    # the module's package and bond
    "module_bond_l_h": (0.25e-9, "H", "design", _OWN),
    "module_package_length_mm": (2.0, "mm", "design", _OWN),
    "module_package_z_ohm": (100.0, "ohm", "design", _OWN + ": differential, a matched 50 ohm single-ended line (module notes)"),
    "module_package_c_pad_f": (40e-15, "F", "design", _OWN),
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
    "pd_bandwidth_hz": (50e9, "Hz", "design", _OWN),
    "pd_dark_current_a": (1e-8, "A", "design", _OWN),
    "pd_port_r_ohm": (1e4, "ohm", "design", _OWN + ": the photodiode's shunt resistance"),
    "pd_port_c_f": (40e-15, "F", "design", _OWN + ": the photodiode's capacitance"),
    "pd_bond_l_h": (0.2e-9, "H", "design", _OWN),
    "tia_z_t_ohm": (1000.0, "ohm", "design", _OWN),
    "tia_bandwidth_hz": (40e9, "Hz", "design", _OWN),
    "tia_noise_a_per_rthz": (30e-12, "A/rtHz", "design", _TIA),
    "tia_port_ohm": (50.0, "ohm", "design", _OWN + ": the TIA's input and output"),
    # the host's receiver
    "ac_corner_hz": (5e6, "Hz", "design", _OWN + ": the AC coupling at the host's input"),
    "rx_clock_rj_ui": (0.01, "UI", "design", "LinkElf's 100G PAM4 pluggable reference design, the design's own"
                                            ": the random jitter of the host receiver's sampling clock, RMS; IEEE 802.3's "
                                            "tables at 100 Gb/s per lane give no value for a host receiver's clock"),
    "f_z": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's zero at f_b / 4 (as IEEE 802.3 Equation (93A-22) takes it)"),
    "f_p1": (F_BAUD_GBD / 4, "GHz", "design", _OWN + ": the CTLE's first pole at f_b / 4"),
    "f_p2": (F_BAUD_GBD, "GHz", "design", _OWN + ": the CTLE's second pole at f_b"),
    "g_DC": ("[-12:1:0]", "dB", "design", _OWN + ": the CTLE's DC gains"),
    "N_qb": (5, "bit", "design", _CONV + ": the host receiver ADC's effective number of bits, between the sampler and the Rx FFE, "
                                  "its quantization error uniform, RMS LSB / sqrt(12) (0: no ADC)"),
    "P_qc": (1e-7, "", "design", _CONV + ": the ADC's clipping probability, which sets its full scale by the clip rule on the link's "
                                  "pulse at the ADC"),
    "ffe_pre_tap_len": (3, "", "design", _STUDY + ": the Rx FFE's pre-cursor taps"),
    "ffe_post_tap_len": (10, "", "design", _STUDY + ": the Rx FFE's post-cursor taps"),
    "N_b": (2, "UI", "design", _STUDY + ": the DFE's taps"),
}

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
        A value of :data:`DESIGN` to change, by its name (``fiber_length_m=500``, say); the TIA's declared noise follows.

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`PAM4_PLUGGABLE`, its noise set ``"physical"``: the TIA's input-referred current noise
        (``tia.input_noise``, placed through the TIA's transimpedance, ``noise_through``, by
        :func:`~linkelf.system.config.configure`), and its builder (``builder``, :func:`~linkelf.system.build.build_link`). Each
        value's source is its status and its source.

    Raises
    ------
    ValueError
        A name that is not one of :data:`DESIGN`.

    Examples
    --------
    >>> p = pam4_pluggable_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.value("eml_bias_v")
    ('design', 53.125, 0.00024, -1.45)
    >>> p.parameters["eml_bias_v"].source.split(":")[0]
    'measured'
    >>> [d.source_id for d in p.value("noise")]
    ['tia.input_noise']
    """
    unknown = sorted(set(design) - set(DESIGN))
    if unknown:
        raise ValueError(f"not values of the pluggable reference design: {unknown}; they are {sorted(DESIGN)}")
    values = {}
    for k, (v, unit, status, source) in DESIGN.items():
        changed = k in design
        values[k] = (design[k] if changed else v, unit, f"{'design' if changed else status}: "
                     f"{'changed from the reference design' if changed else source}")
    from linkelf.core.noise import declarations as NS

    density = float(values["tia_noise_a_per_rthz"][0])
    noise = ((NS.NoiseDeclaration("tia.input_noise", "current", NS.FlatDensity(density ** 2), NS.Node("tia", "input"),
                                  referred="input", note="the TIA's input-referred current noise, flat"),) if density else ())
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
