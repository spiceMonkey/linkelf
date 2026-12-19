"""The NRZ reference link's design profile: 25.78125 Gb/s over a backplane, a CTLE, a DFE and a bang-bang clock recovery.

A design profile (kind ``"design"``) of one reference link, judged against a bit error ratio
target and no clause's compliance: LinkElf's own design, from the COM values IEEE Std 802.3-2022 gives
100GBASE-KR4 and what a block link needs beside them. :func:`~linkelf.system.build.build_link` builds it by the builder the profile names, and
:func:`~linkelf.system.run.run_system` runs it.

**The table's values** (:data:`TABLE_93_8`): the COM parameters of IEEE Std 802.3-2022 Table 93-8 under the COM sheet's names, in the
sheet's own forms (a range as ``"[-0.18:0.02:0]"``), so that the profile over a COM sheet is that sheet set to Clause 93: the
signaling rate f_b of 25.78125 GBd; the channel's largest start frequency f_min and frequency step Delta_f; the device package of Annex 93A (C_d, the two lengths z_p of Tests 1 and 2, C_p, R_0, R_d, and
the line of Table 93A-3 with its Z_c of 78.2 ohm, 93A.1.2.3); the receiver's bandwidth f_r of 0.75 f_b; the Tx FFE's cursor floor
c(0) and its ranges c(-1) and c(1); the CTLE of Equation (93A-22) with its DC gain from -12 to 0 dB, its zero and first pole at f_b / 4
and its second pole at f_b; the amplitudes A_v, A_fe and A_ne; two levels and R_LM 1; SNR_TX; M samples per UI; a 14-tap DFE limited
to 1 either way (93A.1.6's limit on the magnitude, the table's b_max(n)); sigma_RJ and A_DD; eta_0; and the target DER_0. Three
entries set the COM sheet of 802.3ck back to the package of 802.3-2022 (``L_s`` and ``C_b`` 0, and no floating taps, ``N_bg`` 0), and
``T_r`` 0 leaves out the transmitter's transition filter, which Annex 93A takes only where a clause sets it (93A.1.4).

**The target.** ``DER_0``, by default 1e-12: an NRZ symbol carries one bit, so the detector error ratio is the bit error ratio, and
1e-12 is the ratio a link with no forward error correction is designed to, as 93.9.1 asks of a channel whose FEC only detects
errors. Table 93-8's 1e-5, the ratio at the FEC's input, is the alternative (``der_0=1e-5``).

**The noise where it physically is** (:mod:`linkelf.profiles.noise`): the transmitter's noise per symbol at its
output, A_v 10^(-SNR_TX / 20) (Eq. (93A-30)'s reference, the peak level); eta_0 at the CTLE's input shaped by the receiver's
filter H_r, a fourth-order Butterworth at f_r f_b (Eq. (93A-20)), eta_0 |H_r|^2, as Annex 178A places it (Equation (178A-19)); the
table's sigma_RJ and A_DD at the transmitter's clock, since 93.8.2.3 sets them to the transmitter's measured effective random and
bounded uncorrelated jitter; and the receiver clock's own jitter at the sampler, which the table does not hold (below).

**The design values** (:data:`DESIGN`), which the table does not name, each with its reason:

- the samples per UI: the table's M, 32, which the mapping table holds equal to the transmitter's grid, so the block link is sampled
  as the COM figure is.
- ``cdr_bandwidth_hz`` 10 MHz and ``cdr_damping`` 1: Table 93-7's jitter tolerance cases are 5 UI at 190 kHz and 1 UI at 940 kHz;
  a second-order loop of 10 MHz leaves under a tenth of a UI of the second, and its integral holds the receiver clock's offset.
- ``cdr_update_ui`` 16 and ``cdr_latency_ui`` 16: a loop updated every 16 UI, the width of a 16-bit deserializer that runs its logic
  at f_b / 16, and its phase applied one update interval later.
- ``cdr_pi_steps_per_ui`` 64: a phase interpolator of 64 steps per UI, whose rounding (a step over sqrt(12), 0.0045 UI RMS) is below
  the table's 0.01 UI of random jitter.
- ``rx_clock_rj_ui`` 0.005 UI RMS (194 fs at f_b): the random jitter of the receiver's sampling clock, a phase-locked oscillator's,
  which the loop does not track (its white part above the loop's bandwidth).
- ``rx_clock_offset_ppm`` 100: the receiver's clock at the edge of 93.8.1.2's 25.78125 GBd +-100 ppm against a transmitter at its
  nominal rate, which the loop's integral tracks.

The profile names parameters, never knobs: the builder reads the design values; :func:`~linkelf.system.config.configure`
lists them as not used by the mapping table.

**The optical NRZ reference link** (:func:`nrz_optical_reference_profile`): NRZ at 64 GBd by default (the
rate a parameter), an EML at 1310 nm over 10 km of single-mode fiber, a photodiode and a TIA, AC coupling, then the electrical link's
receiver: the CTLE of Equation (93A-22) with Table 93-8's 13 DC gains, its zero and first pole at f_b / 4 and its second pole at f_b
as the table sets them from f_b, a 14-tap DFE limited to 1 either way, and the bang-bang clock recovery of :data:`DESIGN`. The
transmitter's jitter is Table 93-8's sigma_RJ and A_DD at its clock, as the electrical link takes it (in UI, so it scales with the
rate). No IEEE 802.3 clause sets an NRZ optical PMD at 64 Gb/s, and no optical clause's text is held here, so every optical value
(:data:`OPTICAL_DESIGN`) is the design's own, chosen for a 64 GBd EML link over 10 km, each with its reason:

- ``eml_wavelength_nm`` 1310: the O band's centre, where a 10 km link's dispersion is smallest.
- ``eml_absorption_db_per_v2`` 3.75 and ``eml_bias_v`` -1: the electro-absorption modulator's static curve, T(V) = 10^(-k V^2 / 10)
  for a junction voltage V at or below 0 (reverse bias negative) and 1 above, k in dB per V^2: 15 dB of extinction at -2 V, a
  quadratic Stark shift's form; biased at -1 V, 3.75 dB down, where the curve's slope in dB is steep and its loss moderate.
- ``eml_extinction_ratio_db`` 5 and ``eml_oma_dbm`` +2: the launch's extinction ratio and outer OMA, a high-speed EML's (an average
  launch power of +1.8 dBm). The builder solves the drive's swing for the extinction ratio at the bias (on this curve the ratio in
  dB is 4 k A for a swing of +-A V, so A = 1/3 V) and the laser's power for the OMA, OMA / (T(bias + A) - T(bias - A)).
- ``eml_chirp_alpha`` 1: an EAM's chirp factor at its bias, positive (the frequency rises with the power), which with the fiber's
  positive dispersion below closes the eye (the intensity response cos(theta) - alpha sin(theta) falls).
- ``eml_bandwidth_hz`` 45 GHz: the electrode's pole, 0.7 f_b at 64 GBd, a 64 GBd EML's.
- ``eml_rin_db_per_hz`` -145 and ``eml_linewidth_hz`` 1 MHz: a DFB laser's relative intensity noise and linewidth. Each takes a
  number, or the name of a spectrum in :mod:`linkelf.profiles.laser_noise` (a RIN spectrum, a frequency-noise spectrum).
- ``fiber_length_m`` 10 km and ``fiber_attenuation_db_per_km`` 0.4: a cabled single-mode fiber's planning loss in the O band.
- ``fiber_zero_dispersion_wavelength_nm`` 1300 and ``fiber_zero_dispersion_slope_ps_per_nm2_km`` 0.092: the low end of the zero-
  dispersion wavelength a standard single-mode fiber holds (about 1300 to 1324 nm) with its largest slope, D = +0.91 ps/(nm km) at
  1310 nm (:func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`): the worst case for this EML, whose positive chirp
  turns the fiber's positive dispersion into a closing eye (the other end, 1324 nm, gives D = -1.30 ps/(nm km), on which the chirp
  opens it).
- ``connection_loss_db`` 2: connectors and splices.
- ``pd_responsivity_a_per_w`` 0.7, ``pd_bandwidth_hz`` 50 GHz and ``pd_dark_current_a`` 10 nA: a 50 GHz PIN photodiode's.
- ``tia_z_t_ohm`` 1 kOhm, ``tia_bandwidth_hz`` 45 GHz and ``tia_noise_a_per_rthz`` 20 pA/sqrt(Hz): a 64 GBd TIA's gain, its pole at
  0.7 f_b, and its input-referred noise density, flat.
- ``ac_corner_hz`` 2 MHz: the AC coupling after the TIA, H(s) = s tau / (1 + s tau), a fifth of the clock recovery's bandwidth: its
  baseline wander on random data is 1 % of the signal (sqrt(T / (2 tau))), and a time-domain run's start from rest settles in some
  eight time constants (40,000 UI at 64 GBd), over which the builder trains the clock recovery and the DFE.
- ``M`` 32: samples per UI, the time domain's default and the rate below which it warns on a link with jitter (16 before), the grid's Nyquist frequency at 16 f_b, far above every pole of the link.

**Its electrical pieces as S-parameters** (:data:`OPTICAL_SPARAMS`). The reference design drives the EML from the
transmitter and the receiver from the TIA directly, with no electrical piece between them. Each of its two electrical joins takes,
in place of that direct join, one or more Touchstone files cascaded in signal order (a driver's package, a board trace and a bond
to the EML's electrode; the TIA's output through a board and a connector to the receiver):

- ``tx_channel_sparams``: between the transmitter and the EML, the files' block ``tx_channel`` between a source of
  ``electrical_port_ohm`` per leg (``tx_out``) and a load of the same (``eml_in``), whose voltage drives the EML; the EML's drive is
  single-ended, so each file reads as one leg's data unless its entry says how (``s2p_as``, as the 100G design's
  single-ended pieces);
- ``rx_channel_sparams``: between the TIA and the AC coupling, ``rx_channel`` between ``tia_out`` and ``rx_in``, each file read as
  a piece's are (a 2-port as the pair's differential mode);
- ``electrical_port_ohm`` 50: the two ends' resistance per leg, matched to the files' usual reference, so that a matched through
  joins as the direct join does.

Empty, the reference design's, the join is direct and no port is built. The files are read as a piece's ``sparams=`` are (:class:`~linkelf.blocks.network.PackageNetwork`), each a :class:`~linkelf.blocks.network.TouchstoneFile` (a path or a
mapping of its fields), cascaded in order as one block. This design's sheet path is another thing: the electrical NRZ reference
design takes its channel's files through the sheet (``nrz_reference_channel(files=...)``), whole channels with their packages, as a
sheet's case does.

The noise where it physically is: the laser's RIN and linewidth on the EML, the photodiode's shot noise of its own current, the TIA's
input-referred current noise at the TIA's input (a declaration of the profile; a configure places it through the TIA's
transimpedance, ``noise_options={"transfers": {"tia": ...}}``), the transmitter's sigma_RJ and A_DD at its clock and the receiver
clock's own random jitter and offset at the sampler (:func:`optical_noise_declarations`). The transmitter's noise per symbol (Table
93-8's SNR_TX) is left out: the optical transmitter's noise is its laser's RIN.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.noise.devices import tx_noise_rms_v
from linkelf.core.operators.filters import butterworth_zpk, zpk_response
from linkelf.profiles import noise as PN
from linkelf.profiles.base import Profile
from linkelf.profiles.design import _ctle_circuit_rows, design_profile
from linkelf.profiles.standard import _numbers

__all__ = ["NRZ_REFERENCE", "F_BAUD_HZ", "TABLE_93_8", "DESIGN", "nrz_reference_profile", "profile_number", "rx_filter_hz",
           "tx_noise_v", "noise_declarations", "NRZ_OPTICAL_REFERENCE", "OPTICAL_F_BAUD_GBD", "OPTICAL_DESIGN", "OPTICAL_SPARAMS",
           "OPTICAL_RECEIVER",
           "nrz_optical_reference_profile", "optical_noise_declarations", "JTOL_CORNER_DIVISOR", "PI_TABLE", "PI_UI_PER_TURN",
           "nrz_jtol_mask", "nrz_reference_interpolator"]

#: the profile's name
NRZ_REFERENCE = "nrz-25g-reference"
#: the signaling rate f_b, Table 93-8
F_BAUD_HZ = 25.78125e9

_T = "IEEE Std 802.3-2022 Table 93-8"
_P = "IEEE Std 802.3-2022 Annex 93A, Table 93A-3 and 93A.1.2.3"
_S = "the 802.3-2022 package on the 802.3ck COM sheet"

#: The COM values of Table 93-8 (and Annex 93A's package line), under the COM sheet's names and in its forms: ``{name: (value, unit,
#: source)}``. ``DER_0`` is the profile's target (:func:`nrz_reference_profile`).
TABLE_93_8 = {
    "f_b": (25.78125, "GBd", _T), "f_min": (0.05, "GHz", _T), "Delta_f": (0.01, "GHz", _T),
    "C_d": ("[2.5e-4 2.5e-4]", "nF", _T), "L_s": ("[0 0]", "nH", _S), "C_b": ("[0 0]", "nF", _S),
    "z_p select": ("[1 2]", "", _T + ", Tests 1 and 2"), "z_p (TX)": ("[12 30]", "mm", _T), "z_p (NEXT)": ("[12 12]", "mm", _T),
    "z_p (FEXT)": ("[12 30]", "mm", _T), "z_p (RX)": ("[12 30]", "mm", _T),
    "C_p": ("[1.8e-4 1.8e-4]", "nF", _T), "R_0": (50.0, "ohm", _T), "R_d": ("[55 55]", "ohm", _T),
    "A_v": (0.4, "V", _T), "A_fe": (0.4, "V", _T), "A_ne": (0.6, "V", _T),
    "L": (2, "", _T), "modulation": ("NRZ", "", _T + ": two levels"), "M": (32, "", _T), "f_r": (0.75, "f_b", _T),
    "c(0)": (0.62, "", _T), "c(-1)": ("[-0.18:0.02:0]", "", _T), "c(-2)": (0, "", _T), "c(-3)": (0, "", _T),
    "c(1)": ("[-0.38:0.02:0]", "", _T),
    "N_b": (14, "UI", _T), "b_max(1)": (1, "", _T), "b_max(2..N_b)": ("[" + " ".join(["1"] * 13) + "]", "", _T),
    "b_min(1)": (-1, "", _T + ", the magnitude limit"), "b_min(2..N_b)": ("[" + " ".join(["-1"] * 13) + "]", "", _T + ", the magnitude limit"),
    "g_DC": ("[-12:1:0]", "dB", _T), "f_z": (6.4453125, "GHz", _T + ", f_b / 4"), "f_p1": (6.4453125, "GHz", _T + ", f_b / 4"),
    "f_p2": (25.78125, "GHz", _T + ", f_b"), "g_DC_HP": ("[]", "dB", _T + ": no low-frequency stage"),
    "T_r": (0, "ns", "IEEE Std 802.3-2022 93A.1.4: no transition filter unless the clause sets one"),
    "sigma_RJ": (0.01, "UI", _T), "A_DD": (0.05, "UI", _T), "eta_0": (5.2e-8, "V^2/GHz", _T), "SNR_TX": (27, "dB", _T),
    "R_LM": (1, "", _T),
    "package_tl_gamma0_a1_a2": ("[0 1.734e-3 1.455e-4]", "", _P), "package_tl_tau": (6.141e-3, "ns/mm", _P),
    "package_Z_c": ("[78.2 78.2]", "ohm", _P), "N_bg": (0, "", _S + ": no floating taps"),
}

#: The design values the table does not name (see the module notes for each reason): ``{name: (value, unit)}``.
DESIGN = {
    "cdr_bandwidth_hz": (10e6, "Hz"), "cdr_damping": (1.0, ""), "cdr_update_ui": (16, "UI"),
    "cdr_latency_ui": (16, "UI"), "cdr_pi_steps_per_ui": (64, ""), "rx_clock_rj_ui": (0.005, "UI"), "rx_clock_offset_ppm": (100.0, "ppm"),
}
_DESIGN_SOURCE = "LinkElf's NRZ reference design, each value's reason in linkelf.profiles.nrz_reference"
#: the CTLE's circuit level (:mod:`linkelf.profiles.design`'s notes), ``{name: (value, unit, why)}``: the system level by
#: default; the statistical engine searches and judges this link, so its pair's large-signal law is off by default, and Table 93-8's
#: eta_0 is the receiver's noise at the CTLE's input, so its pair's own noise is off by default too
_CTLE_CIRCUIT = _ctle_circuit_rows(25.78125e9, compression=False, noise=False)


def profile_number(profile: Profile, name: str) -> np.ndarray:
    """The numbers of a profile's value, a sheet's text evaluated as the COM sheet's reader does (a range ``"[a:b:c]"`` from a in
    steps of b up to c).

    Examples
    --------
    >>> profile_number(nrz_reference_profile(), "c(-1)").round(2).tolist()[:3]
    [-0.18, -0.16, -0.14]
    """
    a = _numbers(profile.value(name))
    if a is None:
        raise ValueError(f"{profile.name}: {name} holds no number ({profile.value(name)!r})")
    return np.atleast_1d(a).astype(float)


def rx_filter_hz(profile: Profile) -> float:
    """The receiver filter's corner, f_r f_b in Hz (Eq. (93A-20)).

    Examples
    --------
    >>> rx_filter_hz(nrz_reference_profile()) / 1e9
    19.3359375
    """
    return float(profile_number(profile, "f_r")[0] * profile_number(profile, "f_b")[0] * 1e9)


def tx_noise_v(profile: Profile) -> float:
    """The transmitter's noise per symbol at its output, A_v 10^(-SNR_TX / 20), V RMS (:func:`~linkelf.core.noise.devices.tx_noise_rms_v`,
    the peak level as Eq. (93A-30) refers it).

    Examples
    --------
    >>> round(tx_noise_v(nrz_reference_profile()), 6)
    0.017867
    """
    return float(tx_noise_rms_v(profile_number(profile, "A_v")[0], profile_number(profile, "SNR_TX")[0], 2))


def noise_declarations(profile_values: dict, *, f_max_hz: float | None = None, n_points: int = 1025) -> tuple:
    """The reference link's noise where it physically is (module notes), from the profile's values.

    Parameters
    ----------
    profile_values : dict
        ``{name: value}``: ``f_b``, ``f_r``, ``A_v``, ``SNR_TX``, ``eta_0``, ``sigma_RJ``, ``A_DD``, and the design's
        ``rx_clock_rj_ui`` and ``rx_clock_offset_ppm``, in the profile's units.
    f_max_hz : float, optional
        The receiver noise's grid reaches this. Default: 16 f_b, half the rate of a grid of 32 samples per UI.
    n_points : int, default 1025

    Returns
    -------
    tuple of NoiseDeclaration
        ``tx_noise`` at the transmitter's output, ``rx_eta0`` at the CTLE's input, ``tx.rj`` and ``tx.dd`` at the transmitter's clock,
        ``sampler.rj`` and ``sampler.ppm`` at the sampler's.
    """
    v = {k: float(np.atleast_1d(_numbers(x))[0]) for k, x in profile_values.items()}
    f_b = v["f_b"] * 1e9
    f = np.linspace(0.0, 16 * f_b if f_max_hz is None else float(f_max_hz), int(n_points))
    h_r = zpk_response(f, butterworth_zpk(v["f_r"] * f_b, 4))
    eta0 = v["eta_0"] / 1e9 * np.abs(h_r) ** 2                      # V^2/GHz to V^2/Hz, through H_r (Eq. (93A-20))
    out = PN.physical_noise(tx_rms_v=float(tx_noise_rms_v(v["A_v"], v["SNR_TX"], 2)), rx_sources={"rx_eta0": eta0}, f_hz=f)
    out += PN.clock_jitter("tx", rj_ui=v["sigma_RJ"], dd_ui=v["A_DD"])
    out += PN.clock_jitter("sampler", rj_ui=v.get("rx_clock_rj_ui", 0.0), freq_offset_ppm=v.get("rx_clock_offset_ppm", 0.0))
    return out


def nrz_reference_profile(*, der_0: float = 1e-12, **design) -> Profile:
    """The NRZ reference link's design profile (module notes).

    Parameters
    ----------
    der_0 : float, default 1e-12
        The target bit error ratio, the sheet's ``DER_0`` (one bit per NRZ symbol); 1e-5 is Table 93-8's.
    **design
        A design value of :data:`DESIGN` to change, by its name (``rx_clock_offset_ppm=0``, say); the noise follows. Or a row of
        the CTLE's circuit level (``ctle_topology="source_degenerated"``, say; :mod:`linkelf.profiles.design`'s notes).

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`NRZ_REFERENCE`, its noise set ``"physical"``.

    Raises
    ------
    ValueError
        A design name that is not one of :data:`DESIGN`, or a target outside (0, 0.5).

    Examples
    --------
    >>> p = nrz_reference_profile()
    >>> p.kind, p.value("DER_0"), p.value("L"), p.value("noise_set")
    ('design', 1e-12, 2, 'physical')
    >>> [d.source_id for d in p.value("noise")]
    ['tx_noise', 'rx_eta0', 'tx.rj', 'tx.dd', 'sampler.rj', 'sampler.ppm']
    """
    unknown = sorted(set(design) - set(DESIGN) - set(_CTLE_CIRCUIT))
    if unknown:
        raise ValueError(f"not design values of the NRZ reference link: {unknown}; they are {sorted({**DESIGN, **_CTLE_CIRCUIT})}")
    if not 0.0 < float(der_0) < 0.5:
        raise ValueError(f"DER_0 is a ratio in (0, 0.5), not {der_0!r}")
    values = {k: (v, u, s) for k, (v, u, s) in TABLE_93_8.items()}
    values["DER_0"] = (float(der_0), "", f"the target bit error ratio; {_T}'s DER_0 is 1e-5")
    chosen = {k: (design.get(k, v), u) for k, (v, u) in DESIGN.items()}
    values.update({k: (v, u, _DESIGN_SOURCE) for k, (v, u) in chosen.items()})
    values.update({k: (design.get(k, v), u, f"{_DESIGN_SOURCE}: {why}") for k, (v, u, why) in _CTLE_CIRCUIT.items()})
    noise = noise_declarations({**{k: TABLE_93_8[k][0] for k in ("f_b", "f_r", "A_v", "SNR_TX", "eta_0", "sigma_RJ", "A_DD")},
                                "rx_clock_rj_ui": chosen["rx_clock_rj_ui"][0], "rx_clock_offset_ppm": chosen["rx_clock_offset_ppm"][0]})
    values["jtol_mask"] = _mask_value(values["f_b"][0])
    return design_profile(NRZ_REFERENCE, values=values, noise=noise, source=_DESIGN_SOURCE, builder="nrz_reference")


# ------------------------------------------------------------------ the optical NRZ reference link

#: the optical profile's name
NRZ_OPTICAL_REFERENCE = "nrz-optical-reference"
#: the optical link's default signaling rate, GBd
OPTICAL_F_BAUD_GBD = 64.0

#: The optical design's own values, none a clause's (module notes give each reason): ``{name: (value, unit)}``.
OPTICAL_DESIGN = {
    "M": (32, ""),
    "eml_wavelength_nm": (1310.0, "nm"), "eml_absorption_db_per_v2": (3.75, "dB/V^2"), "eml_bias_v": (-1.0, "V"),
    "eml_extinction_ratio_db": (5.0, "dB"), "eml_oma_dbm": (2.0, "dBm"), "eml_chirp_alpha": (1.0, ""),
    "eml_bandwidth_hz": (45e9, "Hz"), "eml_rin_db_per_hz": (-145.0, "dB/Hz"), "eml_linewidth_hz": (1e6, "Hz"),
    "fiber_length_m": (10e3, "m"), "fiber_attenuation_db_per_km": (0.4, "dB/km"), "fiber_zero_dispersion_wavelength_nm": (1300.0, "nm"),
    "fiber_zero_dispersion_slope_ps_per_nm2_km": (0.092, "ps/(nm^2 km)"), "connection_loss_db": (2.0, "dB"),
    "pd_responsivity_a_per_w": (0.7, "A/W"), "pd_bandwidth_hz": (50e9, "Hz"), "pd_dark_current_a": (10e-9, "A"),
    "pd_shot_noise": (True, ""),
    "tia_z_t_ohm": (1000.0, "ohm"), "tia_bandwidth_hz": (45e9, "Hz"), "tia_noise_a_per_rthz": (20e-12, "A/rtHz"),
    "ac_corner_hz": (2e6, "Hz"),
}
#: The optical link's electrical joins as S-parameters (module notes): ``{name: (value, unit)}``; each ``*_sparams``
#: empty (the reference design's: a direct join), or Touchstone file entries cascaded in the join's place in signal order
OPTICAL_SPARAMS = {"tx_channel_sparams": ((), ""), "rx_channel_sparams": ((), ""), "electrical_port_ohm": (50.0, "ohm")}
#: The receiver the optical link takes from the electrical one, Table 93-8's (its CTLE's DC gains, its 14 DFE taps and their limit,
#: the transmitter's jitter): ``{name: (value, unit)}``; the CTLE's zero and poles are set from the rate.
OPTICAL_RECEIVER = {
    "g_DC": ("[-12:1:0]", "dB"), "N_b": (14, "UI"), "b_max": (1.0, ""), "sigma_RJ": (0.01, "UI"), "A_DD": (0.05, "UI"),
}
_OPTICAL_SOURCE = "LinkElf's optical NRZ reference design, each value's reason in linkelf.profiles.nrz_reference"
_R174 = "the optical NRZ link's rate, a parameter of its profile"
_OPTICAL_SPARAMS_SOURCE = ("LinkElf's optical NRZ reference design: its electrical joins as S-parameters, each value's reason "
                           "in linkelf.profiles.nrz_reference")


def optical_noise_declarations(values: dict) -> tuple:
    """The optical reference link's declared noise (module notes): the TIA's input-referred current noise at its input, the
    transmitter's jitter at its clock, the receiver clock's jitter and offset at the sampler. The laser's RIN and linewidth and the
    photodiode's shot noise are the blocks' own (the EML and the photodiode realize them).

    Parameters
    ----------
    values : dict
        ``{name: value}``: ``tia_noise_a_per_rthz``, ``sigma_RJ``, ``A_DD``, ``rx_clock_rj_ui``, ``rx_clock_offset_ppm``.

    Returns
    -------
    tuple of NoiseDeclaration
        ``tia.input_noise`` (a current at the TIA's input, referred there; none at a density of 0), then ``tx.rj``, ``tx.dd``,
        ``sampler.rj`` and ``sampler.ppm`` as :func:`~linkelf.profiles.noise.clock_jitter` gives them.

    Examples
    --------
    >>> [d.source_id for d in optical_noise_declarations({"tia_noise_a_per_rthz": 2e-11, "sigma_RJ": 0.01, "A_DD": 0.05,
    ...                                                   "rx_clock_rj_ui": 0.005, "rx_clock_offset_ppm": 100.0})]
    ['tia.input_noise', 'tx.rj', 'tx.dd', 'sampler.rj', 'sampler.ppm']
    """
    from linkelf.core.noise import declarations as NS

    out = []
    density = float(values["tia_noise_a_per_rthz"])
    if density:
        out.append(NS.NoiseDeclaration("tia.input_noise", "current", NS.FlatDensity(density ** 2), NS.Node("tia", "input"),
                                       referred="input", note="the TIA's input-referred current noise, flat"))
    out += PN.clock_jitter("tx", rj_ui=float(values["sigma_RJ"]), dd_ui=float(values["A_DD"]))
    out += PN.clock_jitter("sampler", rj_ui=float(values.get("rx_clock_rj_ui", 0.0)),
                           freq_offset_ppm=float(values.get("rx_clock_offset_ppm", 0.0)))
    return tuple(out)


def nrz_optical_reference_profile(*, f_b_gbd: float = OPTICAL_F_BAUD_GBD, der_0: float = 1e-12, **design) -> Profile:
    """The optical NRZ reference link's design profile (module notes).

    Parameters
    ----------
    f_b_gbd : float, default :data:`OPTICAL_F_BAUD_GBD` (64)
        The signaling rate in GBd: the CTLE's zero and poles follow it, f_b / 4, f_b / 4 and f_b, as Table 93-8 sets
        them from f_b; the optical parts do not.
    der_0 : float, default 1e-12
        The target bit error ratio, ``DER_0`` (one bit per NRZ symbol).
    **design
        A value of :data:`OPTICAL_DESIGN`, of :data:`OPTICAL_SPARAMS` (the electrical joins as Touchstone files), of
        :data:`DESIGN` (the clock recovery and the receiver's clock), or ``sigma_RJ`` and
        ``A_DD`` of :data:`OPTICAL_RECEIVER` (the transmitter's jitter) to change, by its name (``fiber_length_m=0``, say); the noise
        follows. Or a row of the CTLE's circuit level (``ctle_topology="source_degenerated"``, say; :mod:`linkelf.profiles.design`'s
        notes), its loading by default the one for this rate's f_p2.

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`NRZ_OPTICAL_REFERENCE`, its noise set ``"physical"``.

    Raises
    ------
    ValueError
        A name that is none of those, a rate not above 0, or a target outside (0, 0.5).

    Examples
    --------
    >>> p = nrz_optical_reference_profile()
    >>> p.value("f_b"), p.value("f_z"), p.value("f_p2"), p.value("L"), p.value("DER_0")
    (64.0, 16.0, 64.0, 2, 1e-12)
    >>> [d.source_id for d in p.value("noise")]
    ['tia.input_noise', 'tx.rj', 'tx.dd', 'sampler.rj', 'sampler.ppm']
    """
    changeable = {**OPTICAL_DESIGN, **OPTICAL_SPARAMS, **DESIGN, "sigma_RJ": OPTICAL_RECEIVER["sigma_RJ"], "A_DD": OPTICAL_RECEIVER["A_DD"]}
    circuit = _ctle_circuit_rows(float(f_b_gbd) * 1e9) if float(f_b_gbd) > 0 else {}
    unknown = sorted(set(design) - set(changeable) - set(circuit))
    if unknown:
        raise ValueError(f"not design values of the optical NRZ reference link: {unknown}; they are {sorted(changeable)}")
    if not float(f_b_gbd) > 0:
        raise ValueError(f"the rate is above 0 GBd, not {f_b_gbd!r}")
    if not 0.0 < float(der_0) < 0.5:
        raise ValueError(f"DER_0 is a ratio in (0, 0.5), not {der_0!r}")
    f_b = float(f_b_gbd)
    t = "IEEE Std 802.3-2022 Table 93-8"
    values = {"f_b": (f_b, "GBd", _R174), "L": (2, "", "NRZ, two levels"), "modulation": ("NRZ", "", "two levels"),
              "f_z": (f_b / 4, "GHz", f"{t}: the CTLE's zero at f_b / 4, at this rate"),
              "f_p1": (f_b / 4, "GHz", f"{t}: the CTLE's first pole at f_b / 4, at this rate"),
              "f_p2": (f_b, "GHz", f"{t}: the CTLE's second pole at f_b, at this rate"),
              "DER_0": (float(der_0), "", "the target bit error ratio")}
    chosen = {k: design.get(k, v) for k, (v, _) in changeable.items()}
    for k, (v, u) in OPTICAL_RECEIVER.items():
        jitter = k in ("sigma_RJ", "A_DD")
        values[k] = (chosen[k] if jitter else v, u, t + (", the electrical link's transmitter jitter" if jitter else
                                                         ", the magnitude limit" if k == "b_max" else ""))
    values.update({k: (chosen[k], u, _DESIGN_SOURCE) for k, (_, u) in DESIGN.items()})
    values.update({k: (chosen[k], u, _OPTICAL_SOURCE) for k, (_, u) in OPTICAL_DESIGN.items()})
    values.update({k: (chosen[k], u, _OPTICAL_SPARAMS_SOURCE) for k, (_, u) in OPTICAL_SPARAMS.items()})
    values.update({k: (design.get(k, v), u, f"{_OPTICAL_SOURCE}: {why}") for k, (v, u, why) in circuit.items()})
    noise = optical_noise_declarations({k: chosen[k] for k in ("tia_noise_a_per_rthz", "sigma_RJ", "A_DD", "rx_clock_rj_ui",
                                                                "rx_clock_offset_ppm")})
    values["jtol_mask"] = _mask_value(f_b)
    values["noise_through"] = (("tia",), "", "the TIA's input-referred current noise placed through its transimpedance")
    return design_profile(NRZ_OPTICAL_REFERENCE, values=values, noise=noise, source=_OPTICAL_SOURCE, builder="nrz_optical_reference")


# ------------------------------------------------------------------ the clock recovery's illustrative mask and interpolator

#: the illustrative jitter tolerance mask's corner is f_b over this (:func:`nrz_jtol_mask`): 15.47 MHz at 25.78125 GBd, near the
#: loop's 10 MHz; an illustrative choice, not a requirement of any standard for this link
JTOL_CORNER_DIVISOR = 1667.0
#: the illustrative phase interpolator table's file in the profiles' data (:func:`nrz_reference_interpolator`): code and error, LSB
PI_TABLE = "nrz_reference_pi_table.csv"
#: the turn of the illustrative interpolator's input clock, UI: a half-rate clock, two UI a period
PI_UI_PER_TURN = 2.0


def _mask_value(f_b_gbd: float) -> tuple:
    """The profile's ``jtol_mask`` value: :func:`nrz_jtol_mask` at ``f_b_gbd``, with its unit and source."""
    from linkelf.profiles.jtol import illustrative_jtol_mask

    mask = illustrative_jtol_mask(float(f_b_gbd) * 1e9 / JTOL_CORNER_DIVISOR, name="NRZ reference, illustrative")
    return mask, "UI pp", mask.source


def nrz_jtol_mask(profile: Profile | None = None):
    """An illustrative jitter tolerance mask for the NRZ reference links, not a standard's: the profiles' ``jtol_mask``.

    :func:`~linkelf.profiles.jtol.illustrative_jtol_mask` with its corner at f_b / :data:`JTOL_CORNER_DIVISOR` (15.47 MHz at the
    electrical profile's 25.78125 GBd, near the loop's bandwidth of 10 MHz): 0.1 UI peak to peak above the corner, rising 20 dB a
    decade to 1 UI at a tenth of it, flat below. IEEE Std 802.3-2022 sets no sinusoidal jitter tolerance for this link (Clause 93's
    receiver is tested for interference tolerance, 93.8.2.3, with no sinusoid); the mask's corner and plateaus are a choice made to
    read the loop against, and a margin below 0 dB against it is a result, not a failure. A link's jitter tolerance
    (:func:`~linkelf.system.link_analysis.link_jitter_tolerance`) reads it from the profile.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`nrz_reference_profile`: its ``f_b``.

    Returns
    -------
    JtolMask
        ``illustrative=True``, named ``"NRZ reference, illustrative"``.

    Examples
    --------
    >>> m = nrz_jtol_mask()
    >>> [round(f / 1e6, 4) for f in m.f_hz], m.corner_ui, m.illustrative
    ([1.5466, 15.4657], (1.0, 0.1), True)
    """
    p = nrz_reference_profile() if profile is None else profile
    return _mask_value(float(profile_number(p, "f_b")[0]))[0]


def nrz_reference_interpolator(profile: Profile | None = None, *, ui_per_turn: float = PI_UI_PER_TURN):
    """An illustrative code-to-phase table for the NRZ reference links' phase interpolator, not a measured one.

    Read from the profiles' data (:data:`PI_TABLE`, :func:`~linkelf.core.signal.ams.phase_interpolator.read_phase_table`): each code's
    phase error against the ideal step, in LSB, over one turn of a half-rate clock (``ui_per_turn``, 2 UI: 128 codes at the profile's
    64 steps per UI). Its integral nonlinearity is periodic, the 4th harmonic of the turn of 0.35 LSB and the 8th of 0.13 LSB, as a
    quadrature interpolator's error repeats every quadrant, within +-0.5 LSB; a smaller differential term alternates +-0.05 LSB from
    code to code (its DNL within +-0.22 LSB). Under the clock's offset of 100 ppm the code turns at f_rot = 1.29 MHz
    (:func:`~linkelf.core.signal.ams.phase_interpolator.rotation_hz`), and the table's harmonics are tones at 5.16, 10.3 and 82.5 MHz
    through the loop's error transfer; with no offset the loop holds the two codes about its lock, which the table moves.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`nrz_reference_profile`: its ``cdr_pi_steps_per_ui`` is the step.
    ui_per_turn : float, default :data:`PI_UI_PER_TURN`

    Returns
    -------
    PhaseInterpolator
        For the link's ``interpolator`` (:func:`~linkelf.system.build.build_link`, ``interpolator="illustrative"`` builds it).

    Raises
    ------
    ValueError
        A step and turn that do not hold the table's 128 codes.

    Examples
    --------
    >>> pi = nrz_reference_interpolator()
    >>> lin = pi.linearity()
    >>> pi.codes_per_turn, round(lin.inl_peak_lsb, 3), round(lin.dnl_peak_lsb, 3)
    (128, 0.502, 0.215)
    """
    from importlib import resources

    from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator, read_phase_table

    p = nrz_reference_profile() if profile is None else profile
    steps = float(profile_number(p, "cdr_pi_steps_per_ui")[0])
    with resources.as_file(resources.files("linkelf.profiles").joinpath("data", PI_TABLE)) as path:
        codes, values = read_phase_table(path)
    return PhaseInterpolator.measured(values, steps, ui_per_turn=float(ui_per_turn), codes=codes, quantity="error", unit="LSB",
                                      source=f"illustrative ({PI_TABLE}, not measured)")
