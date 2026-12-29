"""The 400G per lane DR link of the Open CPX type, co-packaged (CPX) or near-package optics (NPO): an exploration design, 212.5 GBd PAM4
over 500 m of single-mode fiber from a thin-film lithium niobate (TFLN) Mach-Zehnder fed by an external laser.

A design profile (kind ``"design"``) of a link for exploration, not a standard's PMD: no standard exists at 400 Gb/s per
lane, so nothing here is judged for compliance. The link is set up as IEEE P802.3dv contribution balan_3dv_01a_2611 (Nov 2026, p. 4) sets
its own: a host transmitter (a 6-bit DAC, a 5-tap FIR with 2 taps before its cursor, precoding, a fourth-order Bessel-Thomson at
106 GHz), its chip-to-module channel, a driver and the modulator, a CW laser, 500 m of fiber, the channel's and the coupling's
losses, a photodiode, a TIA, the module-to-chip channel, and the host's receiver (a fourth-order Bessel-Thomson at 90 GHz with
8 nV/rtHz, a 21-tap FFE with 5 taps before its cursor, then a 1-tap DFE or an MLSD, and the precoding's inverse). The module is
of the Open CPX type (Open CPX Specification 1.0): co-packaged or near the package, linear (no retimer: the host's SerDes drives the
modulator through the module's driver, its transmit FFE tuned at TP2, p. 54), fed by an external laser source split 1 to at least 3
or 4 (Table 10-1, p. 54). Open CPX states no electrical value at 212.5 GBd; where the link needs one it takes the contribution's.
:func:`~linkelf.system.build.build_link` builds it by the builder the profile names, and its run is
:func:`~linkelf.system.run.run_system`'s (the time-domain engine only).

**CPX and NPO are one design here**: the same link, set apart by the host's loss between its transmitter and the module's
driver alone. The nominal design has 25 mm of board trace and the socket, 3.7 dB at the Nyquist frequency, 106.25 GHz; the corner
``"c2m_5db"`` adds 5 dB, 8.7 dB in all, a module further from its host. ``c2m_loss_db`` sets any loss between. The module's driver
restores the swing and adds no noise of its own (below), so what more loss costs here is the bandwidth.

**Where each value comes from** (:data:`DESIGN`, one row per value: value, unit, status, source). The status says what kind of
value it is: ``"source"``, a value balan_3dv_01a_2611 states for its own link; ``"measured"``, a published measurement;
``"proposed"``, a value of a P802.3dv proposal (not a draft); ``"derived"``, computed from cited values by the formula the row
gives; ``"fitted"``, set so that the model reaches a stated target; ``"assumption"``, LinkElf's choice where no source to hand pins
the value; ``"design"``, the design's own choice.

**The modulator** is a push-pull TFLN Mach-Zehnder: a Pockels modulator, its phase linear in the drive
(:class:`~linkelf.blocks.optical.MachZehnder`, V_pi from V_pi L over the length), on a matched travelling-wave electrode
(:class:`~linkelf.blocks.optical.TravellingWaveElectrode`, its loss growing as sqrt(f), the light's and the microwave's indices a
little apart). V_pi L is that of published TFLN modulators (typical values); the electrode's loss and indices are LinkElf's assumptions, values usual for
TFLN that no source to hand gives. The electrode's length is fitted so the E-O response's -3 dB point is 80 GHz, the contribution's
nominal E-O bandwidth (``mzm_length_m``); the corner ``"wide_eo"`` shortens it to 110 GHz, a wider response TFLN reaches (an
assumption). The contribution's E-O response is its driver's and its modulator's together: here the driver is a flat gain into the
electrode, so the whole of that response is the electrode's.

**The TIA's noise** is an assumption, 20 pA/rtHz, where the contribution takes 28: ``tia_noise_a_per_rthz=28e-12`` gives its link. At 1.5 dB of
channel loss the quieter TIA is worth 0.85 dB of the slicer's SNR.

**Not modelled**: the multi-path interference the contribution counts in its channel loss (0.5 dB of its 0 to 3 dB), the laser's
phase noise (a push-pull modulator's light carries no chirp and 500 m at 1311 nm disperses little), a dielectric loss of the
electrode beside its skin loss, the driver's own bandwidth and noise, the module's DC and supply paths, and the inner FEC (paused;
the target is the outer RS(544,514)'s).
"""

from __future__ import annotations

import math

from linkelf.profiles.base import Profile
from linkelf.profiles.design import design_profile

__all__ = ["CPX_400G", "F_BAUD_GBD", "STATUSES", "DESIGN", "CORNERS", "cpx_400g_profile", "corner_values", "drive_peak_v"]

#: the profile's name
CPX_400G = "pam4-400g-cpx-dr-tfln"
#: the signaling rate, GBd
F_BAUD_GBD = 212.5
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("source", "measured", "proposed", "derived", "fitted", "assumption", "design")

_BALAN = "IEEE P802.3dv contribution balan_3dv_01a_2611, Nov 2026, p. 4"
_BALAN6 = "IEEE P802.3dv contribution balan_3dv_01a_2611, Nov 2026, p. 6"
_CPX = "Open CPX Specification 1.0"
_W1 = "IEEE P802.3dv contribution welch_3dv_01c_2611, Nov 2026"
_TFLN = ("J. Declercq et al., ECOC 2025, a transfer-printed TFLN modulator, typical values: 7 mm, push-pull, V_pi 4 V at 1310 nm, "
         "extinction 32 dB, the modulator's own loss 5.1 dB")
_OWN = "LinkElf's 400G Open CPX type DR link for exploration, the design's own"

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (F_BAUD_GBD, "GBd", "proposed", f"{_W1}, p. 7: 212.5 GBd, each lane (the contribution's 212 GBd)"),
    "n_levels": (4, "", "source", _BALAN + ": PAM4"),
    "DER_0": (2.4e-4, "", "design", "judged with the outer RS(544,514) alone, the bit error ratio at the host receiver's "
                                    "slicer (the contribution shows its link's figures with RS(544,514), p. 5)"),
    "M": (32, "", "design", _OWN + ": samples per UI, the time domain's default"),
    # the host transmitter
    "tx_amplitude_v": (0.5, "V", "design", _OWN + ": the DAC's peak level before the FIR; the driver's gain sets the swing"),
    "tx_ffe_taps": (5, "", "source", _BALAN + ": a 5-tap transmit FIR"),
    "tx_ffe_pre_taps": (2, "", "source", _BALAN + ": 2 taps before its cursor and 2 after (2-1-2)"),
    "tx_ffe_rule": ("precursor_zf", "", "assumption",
                    "the contribution does not give its taps, and Open CPX (p. 54) has the host's FFE tuned at TP2: the taps before the "
                    "cursor and the cursor null the UI-spaced small-signal pulse's precursors at TP2 exactly, the taps after it zero (the "
                    "post-cursors left to the receiver), the taps' magnitudes summing to 1; 'dfe_aware_ls', the least-norm taps over all "
                    "five, gives a positive post tap that adds post-cursor ISI (TDECQ 5.33 against 3.52 dB on the nominal link)"),
    "host_snr_tx_db": (33.0, "dB", "assumption", "the host transmitter's SNR_TX, its signal to noise and distortion as IEEE Std "
                                                 "802.3-2022 120D.3.1.6 measures it (host_snr_tx_referral), the DAC's quantization "
                                                 "and the transmitter's jitter counted inside it, as the 100G design's 33 dB"),
    "host_snr_tx_referral": ("sndr", "", "assumption", "SNR_TX is the transmitter's SNDR at its operating taps and levels, the noise "
                                                      "added after the FIR and the DAC the rest of it once the DAC's error is out"),
    "tx_jitter_rj_ui": (0.0, "UI", "assumption", "the host transmitter's random jitter, RMS, beyond SNR_TX: none, SNR_TX counting the "
                                                 "transmitter's jitter inside it"),
    "rx_clock_rj_ui": (0.01, "UI", "assumption", "the host receiver's sampling clock's random jitter, RMS, as the 100G design's; on only "
                                                 "where a run asks for jitter"),
    "dac_bits": (6.0, "bit", "source", _BALAN + ": a DAC of 6 effective bits, its full scale the FIR's peak output"),
    "precoding": (True, "", "source", _BALAN + ": precoding 1/(1+D) mod 4 at the transmitter and its inverse at the receiver; the "
                                     "sweep sets it by the rule of precoding_alpha_min"),
    "precoding_alpha_min": (0.5, "", "design", _OWN + ": in the sweep of the receiver's target 1 + alpha D, precoding on where alpha is "
                                                      "this or more, where one decision error would otherwise propagate; off below"),
    "host_tx_bandwidth_hz": (106e9, "Hz", "source", _BALAN + ": the host transmitter's fourth-order Bessel-Thomson, 106 GHz"),
    "c2m_loss_db": (0.0, "dB", "assumption", _BALAN + " draws a chip-to-module channel but states no loss for it (its 5 dB at 106 GHz "
                                             "is the module-to-chip channel's): no loss beyond the host's trace and the CPX connector "
                                             "here; the corner c2m_5db adds the module-to-chip's 5 dB (" + _CPX + " "
                                             "gives none at 212.5 GBd: its 15 dB die-to-socket budget at Nyquist, p. 51, is for 106.25 GBd)"),
    "c2m_loss_at_hz": (106e9, "Hz", "assumption", "the frequency c2m_loss_db is stated at"),
    "host_port_ohm": (46.25, "ohm", "source", _CPX + ": 92.5 ohm differential lanes (p. 30), so the host's and the module's ports "
                                             "46.25 ohm per leg"),
    "host_trace_length_mm": (25.0, "mm", "assumption", "a short host board trace from the ASIC's package to the CPX socket (a "
                                                       "near-package module; no source states it at 212.5 GBd)"),
    "host_trace_z_ohm": (92.5, "ohm", "source", _CPX + ": the lanes' differential impedance, p. 30"),
    "host_trace_index": (1.84, "", "assumption", "a stripline in a low-loss laminate, Dk about 3.4, as the 200G design's trace"),
    "host_trace_conductor_db_per_mm": (0.00714, "dB/mm", "assumption", "at 1 GHz, growing as sqrt(f), as the 200G design's trace: "
                                                                        "with the dielectric term about 0.11 dB/mm at 106 GHz"),
    "host_trace_dielectric_db_per_mm": (0.000335, "dB/mm", "assumption", "at 1 GHz, growing as f, as the 200G design's trace"),
    "cpx_connector_l_h": (0.14e-9, "H", "assumption", "the CPX socket and connector as a series inductance then a capacitance across "
                                                       "the pair, a 92.5 ohm section about 1.5 ps long (its cut-off near 212 GHz); checked within " + _CPX + "'s "
                                                       "1.05 dB insertion loss at 53.125 GHz, p. 30"),
    "cpx_connector_c_f": (16e-15, "F", "assumption", "as cpx_connector_l_h: sqrt(L / C) = 92.5 ohm"),
    "driver_bandwidth_hz": (120e9, "Hz", "assumption", "the module's linear driver as a fourth-order Bessel-Thomson, wider than the "
                                                      "TFLN electrode so the electrode sets the E-O response; the corner slow_driver "
                                                      "takes the Nyquist frequency, 106.25 GHz"),
    "channel_loss_law": ("sqrt_f", "", "assumption",
                         "both electrical channels lose in dB as sqrt(f), a skin-effect line's law: exp(-(1 + j) a sqrt(f / f_ref)), "
                         "causal, a set by the loss at f_ref; no source to hand gives their shape"),
    # the driver and the modulator
    "er_db": (3.0, "dB", "source", _BALAN + ": the extinction ratio, 3.0 dB; the driver's gain set so the outer levels' steady "
                                   "powers at TP2 are this far apart (drive_peak_v)"),
    "mzm_v_pi_l_v_m": (0.028, "V m", "measured", _TFLN + ": V_pi L 2.8 V cm"),
    "mzm_length_m": (11.85e-3, "m", "fitted", "set so the electrode's E-O response, the travelling-wave closed form, is 3 dB down at "
                                              "80 GHz, " + _BALAN + "'s nominal E-O bandwidth (swept there 70 to 92 GHz); V_pi 2.36 V"),
    "mzm_insertion_loss_db": (3.0, "dB", "assumption", "the modulator's own loss on the chip, below the 5.1 dB of a transfer-printed "
                                                       "device (" + _TFLN + ")"),
    "mzm_extinction_ratio_db": (32.0, "dB", "measured", _TFLN + ": the static extinction"),
    "electrode_z_ohm": (92.5, "ohm", "assumption", "differential, matched to " + _CPX + "'s 92.5 ohm lines (p. 52 and 53); the "
                                                   "electrode is terminated in its own impedance"),
    "electrode_microwave_index": (2.25, "", "assumption", "the microwave's index of a TFLN electrode designed near the light's; no "
                                                          "source to hand"),
    "mzm_optical_group_index": (2.30, "", "assumption", "the light's group index in a TFLN ridge waveguide in the O-band; no source "
                                                        "to hand"),
    "electrode_loss_db_per_cm_rtghz": (0.6, "dB/cm/rtGHz", "assumption", "a TFLN electrode's loss at 1 GHz, growing as sqrt(f); "
                                                                          "no source to hand"),
    # the laser
    "laser_power_dbm": (18.5, "dBm", "assumption", "the external laser's power, set so the average power at TP2 is about the 5.5 dBm "
                                                   "maximum of " + _W1 + ", p. 7"),
    "laser_wavelength_nm": (1311.0, "nm", "assumption", "the middle of the lane's 1304.5 to 1317.5 nm (" + _W1 + ", p. 7)"),
    "laser_rin_db_per_hz": (-152.0, "dB/Hz", "source", _BALAN + ": the CW laser's RIN (RIN_OMA -142 dB/Hz)"),
    "els_split": (4, "", "source", _CPX + ", Table 10-1 (p. 54): an external laser fiber split 1 to at least 4 transmit lanes"),
    "els_excess_db": (1.0, "dB", "assumption", "the split's excess loss and the laser fiber's coupling into the module"),
    # the channel
    "fiber_length_m": (500.0, "m", "source", _BALAN + ": 500 m of SMF"),
    "fiber_attenuation_db_per_km": (0.5, "dB/km", "assumption", "single-mode fiber in the O-band"),
    "fiber_zero_dispersion_wavelength_nm": (1312.0, "nm", "assumption", "the fiber block's default, G.652 fiber"),
    "channel_loss_db": (3.0, "dB", "source", _BALAN + ": the channel's loss, 0 to 3 dB (0.5 dB of it for MPI, not modelled): the "
                                             "largest at the design point; the received power is moved from it"),
    "rx_coupling_loss_db": (3.0, "dB", "source", _BALAN + ": the receiver's coupling loss"),
    # the module's receiver
    "pd_responsivity_a_per_w": (0.9, "A/W", "source", _BALAN + ": 0.9 A/W, with its shot noise"),
    "pd_bandwidth_hz": (100e9, "Hz", "source", _BALAN + ": the photodiode's fourth-order Bessel-Thomson, 100 GHz"),
    "tia_noise_a_per_rthz": (20e-12, "A/rtHz", "assumption", "the TIA's input noise, flat: quieter than " + _BALAN + "'s 28 pA/rtHz, "
                                                             "which published linear TIAs of 48 to 66 GHz are well under (7 to 12 pA/rtHz); none "
                                                             "to hand has this link's 92 GHz"),
    "tia_bandwidth_hz": (92e9, "Hz", "source", _BALAN + ": the TIA's fourth-order Bessel-Thomson, 92 GHz"),
    "tia_z_t_ohm": (1000.0, "ohm", "assumption", "the TIA's transimpedance, differential; the contribution gives none, and it sets "
                                                 "the TIA's noise against the host receiver's"),
    "m2c_loss_db": (5.0, "dB", "source", _BALAN + ": the module-to-chip channel, 5 dB at 106 GHz (its law channel_loss_law)"),
    "m2c_loss_at_hz": (106e9, "Hz", "source", _BALAN + ": the frequency m2c_loss_db is stated at"),
    # the host receiver
    "ac_corner_hz": (20e6, "Hz", "assumption", "the host receiver's AC coupling, a first-order high-pass; the contribution has none "
                                              "drawn, and the photocurrent's DC must not reach the FFE"),
    "host_rx_bandwidth_hz": (90e9, "Hz", "source", _BALAN + ": the host receiver's fourth-order Bessel-Thomson, 90 GHz"),
    "host_rx_noise_v_per_rthz": (8e-9, "V/rtHz", "source", _BALAN + ": 8 nV/rtHz at the host receiver, standing for its ADC's and "
                                                           "front end's noise, white into its Bessel-Thomson"),
    "ffe_taps": (21, "", "source", _BALAN + ": a 21-tap FFE (5-1-15)"),
    "ffe_pre_taps": (5, "", "source", _BALAN + ": 5 taps before its cursor"),
    "dfe_alpha": (1.0, "", "source", _BALAN + ": a 1-tap DFE held at h1 = 1.0; the receiver's target 1 + alpha D at the design point, "
                                     "the sweep's own alpha elsewhere"),
    "mlsd_depth_ui": (64, "UI", "design", _OWN + ": the MLSD's decision delay"),
    "train_symbols": (60_000, "", "design", _OWN + ": the symbols of the noisy run the receiver's FFE is solved on, by least squares "
                                                    "for the target, at each sampling phase"),
    # the source's figures at 80 GHz, read off its plots (for the record's comparison, not used by the build)
    "source_tdecq_db_80g": (3.65, "dB", "source", _BALAN6 + ": TDECQ at 80 GHz, read off the plot"),
    "source_tdecq_b1_80g": (0.56, "", "source", _BALAN6 + ": the TDECQ reference equalizer's DFE tap at 80 GHz, read off the plot"),
    "source_slicer_snr_db_80g": (20.0, "dB", "source", _BALAN6 + ": the link's SNR at 80 GHz, read off the plot"),
    "source_ber_at_m2dbm": (1e-4, "", "source", "IEEE P802.3dv contribution balan_3dv_01a_2611, Nov 2026, p. 5: the BER at -2 dBm OMA at the "
                                                "photodiode with RIN -152 dB/Hz, about, read off the plot"),
}

#: the corners: ``{corner: {name: value}}``, the nominal design first
CORNERS = {
    "nominal": {},
    "wide_eo": {"mzm_length_m": 9.96e-3},       # 110 GHz E-O response (an assumption: a wider TFLN response); V_pi 2.81 V
    "c2m_5db": {"c2m_loss_db": 5.0},            # NPO further from its host: 5 dB more on the chip-to-module channel (an assumption)
    "slow_driver": {"driver_bandwidth_hz": 106.25e9},  # a driver at the Nyquist frequency (an assumption)
}


def cpx_400g_profile(*, corner: str = "nominal", **design) -> Profile:
    """The 400G Open CPX type DR link's profile (module notes).

    Parameters
    ----------
    corner : str, default "nominal"
        A name of :data:`CORNERS`.
    **design
        A value of :data:`DESIGN` to change, given last, over the corner's, by its name (``mzm_length_m=10e-3``, say).

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`CPX_400G`, and its builder (``builder``, :func:`~linkelf.system.build.build_link`). Each value's source is its status
        and its source.

    Raises
    ------
    ValueError
        An unknown corner, or a name that is not one of :data:`DESIGN`.

    Examples
    --------
    >>> p = cpx_400g_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.parameters["mzm_length_m"].source.split(":")[0]
    ('design', 212.5, 0.00024, 'fitted')
    >>> round(p.value("mzm_v_pi_l_v_m") / p.value("mzm_length_m"), 3)          # V_pi, V
    2.363
    >>> cpx_400g_profile(corner="c2m_5db").value("c2m_loss_db")
    5.0
    """
    unknown = sorted(set(design) - set(DESIGN))
    if unknown:
        raise ValueError(f"not values of the 400G Open CPX type link: {unknown}; they are {sorted(DESIGN)}")
    at_corner, values = corner_values(corner), {}
    for k, (v, unit, status, source) in DESIGN.items():
        changed, cornered = k in design, k in at_corner
        values[k] = (design[k] if changed else at_corner.get(k, v), unit, f"{'design' if changed or cornered else status}: "
                     f"{'changed from the design' if changed else f'the {corner} corner' if cornered else source}")
    return design_profile(CPX_400G, values=values, source=_OWN, builder="cpx_400g")


def corner_values(corner: str) -> dict:
    """The values a corner changes (:data:`CORNERS`).

    Raises
    ------
    ValueError
        An unknown corner.
    """
    if corner not in CORNERS:
        raise ValueError(f"no corner {corner!r}; the corners are {list(CORNERS)}")
    return dict(CORNERS[corner])


def drive_peak_v(v_pi_v: float, er_db: float) -> float:
    """The drive's peak, either side of quadrature, at which a balanced push-pull Mach-Zehnder's outer powers are ``er_db`` apart:
    the power is (1 + sin(pi V / V_pi)) / 2 of its peak there, so (1 + s) / (1 - s) = r, r = 10^(ER / 10), and
    V = V_pi asin((r - 1) / (r + 1)) / pi.

    Examples
    --------
    >>> round(drive_peak_v(2.0, 3.0) / 2.0, 4)                   # a fraction of V_pi
    0.1078
    """
    r = 10 ** (float(er_db) / 10)
    return float(v_pi_v) * math.asin((r - 1) / (r + 1)) / math.pi
