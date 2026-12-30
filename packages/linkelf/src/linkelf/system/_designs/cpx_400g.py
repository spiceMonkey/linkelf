"""The 400G Open CPX type DR link's wiring and its run (:mod:`linkelf.profiles.cpx_400g`): an exploration, not a
compliance check.

**The link**, end to end in the time-domain engine at the profile's samples per UI: the host's transmitter (``tx``: a PAM4
transmitter with its 5-tap FIR, its 6-bit DAC and its precoder), its fourth-order Bessel-Thomson (``host_tx_bt4``), the
chip-to-module channel (``c2m``), the driver (``driver``, a flat gain, :class:`~linkelf.blocks.gain.Vga`), the TFLN Mach-Zehnder (``mzm``) on its matched
travelling-wave electrode, biased at quadrature on its rising slope and fed by the external laser through its split (``laser``,
``els_split``), the fiber (``fiber``), the channel's loss (``channel``), the coupling into the receiver (``rx_coupling``), the
photodiode with its shot noise and its Bessel-Thomson (``pd``, ``pd_bt4``), the TIA with its input noise and its Bessel-Thomson
(``tia``, ``tia_bt4``), the module-to-chip channel (``m2c``), the host's AC coupling (``ac``), the host receiver's noise and its Bessel-Thomson (``host_noise``,
``host_bt4``), the sampler, the 21-tap FFE, then the 1-tap DFE (``dfe``) or the MLSD (``mlsd``), and the precoding's decoder
(``decoder``). TP2 is the modulator's output.

**The electrical channels** lose in dB as sqrt(f) (the profile's ``channel_law``): exp(-(1 + j) a sqrt(f / f_ref)), a causal
skin-effect law set by its loss at f_ref, run as an FIR (:func:`~linkelf.core.signal.optical.electrodes.response_fir`) whose tail
below 1e-6 of its peak is dropped (about 1 % of its DC on these channels: the law's slow approach to DC).

**The transmitter's FIR** is fitted to the small-signal pulse at TP2, computed from the blocks' responses in closed form (the hold,
the Bessel-Thomson, the host channel, the driver, the electrode; the modulator's curve linear about quadrature): the taps before
the cursor and the cursor null the UI-spaced pulse's precursors exactly, the taps after it zero, the post-cursors left to the
receiver, the taps' magnitudes summing to 1 (the profile's ``tx_ffe_rule``). The transmitter adds noise for its SNR_TX (the
profile's ``host_snr_tx_db``, its SNDR with the DAC's quantization and its jitter inside). The driver's gain sets the steady drive of the outer symbols to the peak that gives the extinction ratio
(:func:`~linkelf.profiles.cpx_400g.drive_peak_v`).

**The receiver** is solved for the target 1 + alpha D (alpha the DFE's held tap, or the MLSD's target): one noisy time-domain run of
``train_symbols`` symbols recorded at the sampler's input; at each sample of the UI about the link's delay, the FFE solved by least
squares for that target on the precoded levels sent (data-aided); the phase of least error kept, its error the slicer SNR (the mean
square of the PAM4 levels over the error's, correct decisions fed back); the levels its output's gain on the PAM4 levels. The DFE
holds its tap at alpha; the MLSD runs the same target. Precoding is on where alpha is at least ``precoding_alpha_min``.

**The figures**: the bit error ratio counted after the decoder with its 99 % interval, against ``DER_0``; the slicer SNR; the
received OMA at the photodiode from the launch and the losses (a hand sum, :func:`received_oma_dbm`); TDECQ at TP2 as an
exploration figure (:func:`tdecq_setup`); and the sweep of alpha (:func:`run_cpx_400g`).
"""

from __future__ import annotations

import dataclasses
import math
from typing import Mapping

import numpy as np

from linkelf.blocks import (ConvolutionFIR, Coupler, CwLaser, DecisionFeedback, Link, MachZehnder, MlseDetector, NoiseAdder,
                            OpticalAttenuator, PamTransmitter, Photodetector, RationalFilter, Sampler, SingleModeFiber, SymbolFFE,
                            Tia, TravellingWaveElectrode, TxDac)
from linkelf.blocks.gain import Vga
from linkelf.blocks.network import BoardNetwork, ConnectorNetwork, RxPort, TxPort, network_section
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.receiver import RxPrecodingDecoder
from linkelf.blocks.tx_dsp import TxPrecoder
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.operators.filters import bessel_thomson_3db_zpk, zpk_response
from linkelf.core.signal.dsp.precoding import precode
from linkelf.core.signal.optical.electrodes import response_fir
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.cpx_400g import CORNERS, corner_values, cpx_400g_profile, drive_peak_v
from linkelf.system._designs import Builder
from linkelf.system.config import ConfiguredLink, configure

__all__: list[str] = []

#: the 200G TDECQ profile whose form the exploration's TDECQ takes, its rates and filters scaled to 212.5 GBd (:func:`tdecq_setup`)
TDECQ_BASE = "P802.3dj-D3.3-180-DR1"
_NP_PER_DB = math.log(10) / 20
_PULSE_UI = 256
_AC_OHM = 50.0


def _num(p: Profile, name: str) -> float:
    return float(p.value(name))


def settle_ui(p: Profile) -> int:
    """UIs run before a count or a record: eight time constants of the AC coupling."""
    return int(math.ceil(8 * _num(p, "f_b") * 1e9 / (2 * math.pi * _num(p, "ac_corner_hz"))))


def _profile(profile: Profile | None, corner: str = "nominal") -> Profile:
    """The profile at a corner: the default design's with the corner's values, or ``profile`` with them."""
    from linkelf.profiles.design import design_profile

    values = corner_values(corner)
    if profile is None:
        return cpx_400g_profile(**values)
    return profile.apply(design_profile(f"{profile.name} ({corner})", values=values)) if values else profile


def timebase(p: Profile, samples_per_ui: int | None = None) -> TimeBase:
    m = int(_num(p, "M")) if samples_per_ui is None else int(samples_per_ui)
    return TimeBase(ui_s=1.0 / (_num(p, "f_b") * 1e9), samples_per_ui=m)


def skin_channel_response(f_hz, loss_db: float, at_hz: float) -> np.ndarray:
    """exp(-(1 + j) a sqrt(f / f_ref)), a = ``loss_db`` in nepers: ``loss_db`` dB down at ``at_hz``, causal (module notes)."""
    a = float(loss_db) * _NP_PER_DB
    return np.exp(-(1 + 1j) * a * np.sqrt(np.abs(np.asarray(f_hz, dtype=float)) / float(at_hz)))


def host_section(p: Profile) -> list:
    """The chip-to-module channel's pieces: the host's board trace (:class:`~linkelf.blocks.network.BoardNetwork`, its loss growing
    as sqrt(f) and as f) and the CPX socket and connector (:class:`~linkelf.blocks.network.ConnectorNetwork`)."""
    np_per_db = _NP_PER_DB
    a1 = _num(p, "host_trace_conductor_db_per_mm") * np_per_db
    a2 = _num(p, "host_trace_dielectric_db_per_mm") * np_per_db
    return [BoardNetwork("host_trace", _num(p, "host_trace_length_mm"), _num(p, "host_trace_z_ohm"), [0.0, a1, a2],
                         _num(p, "host_trace_index") / 299.792458),
            ConnectorNetwork("cpx_connector", _num(p, "cpx_connector_l_h"), _num(p, "cpx_connector_c_f"))]


def c2m_response(p: Profile, f_hz) -> np.ndarray:
    """H(f) of the chip-to-module channel from the host's port to the driver's input, both ``host_port_ohm`` per leg, over its DC
    (the ports' divider taken out: the driver's gain sets the drive), times ``c2m_loss_db``'s further loss as sqrt(f)."""
    f = np.asarray(f_hz, dtype=float)
    r = _num(p, "host_port_ohm")
    grid = np.r_[0.0, np.abs(f)]
    h = network_section(host_section(p), TxPort("serdes_out", r_ohm=r), RxPort("driver_in", r_ohm=r), grid).h
    h = h[1:] / h[0]
    h = np.where(f < 0, np.conj(h), h)
    return h * skin_channel_response(f, _num(p, "c2m_loss_db"), _num(p, "c2m_loss_at_hz"))


def _c2m_fir(p: Profile, tb: TimeBase) -> ConvolutionFIR:
    f = np.linspace(0.0, 0.5 / tb.dt_s, int(np.ceil(0.5 / tb.dt_s / 10e6)) + 1)       # a step of at most 10 MHz
    return ConvolutionFIR("c2m", response_fir(c2m_response(p, f), threshold=1e-6).taps, tb)


def _skin_channel(name: str, tb: TimeBase, loss_db: float, at_hz: float) -> ConvolutionFIR:
    f = np.linspace(0.0, 0.5 / tb.dt_s, int(np.ceil(0.5 / tb.dt_s / 10e6)) + 1)       # a step of at most 10 MHz
    return ConvolutionFIR(name, response_fir(skin_channel_response(f, loss_db, at_hz), threshold=1e-6).taps, tb)


def _bt4(name: str, tb: TimeBase, f_hz: float) -> RationalFilter:
    return RationalFilter(name, bessel_thomson_3db_zpk(float(f_hz), 4), tb)


def tfln_electrode(p: Profile) -> TravellingWaveElectrode:
    """The TFLN modulator's travelling-wave electrode, per leg (half the differential impedance), terminated in its own impedance."""
    return TravellingWaveElectrode("tw", _num(p, "mzm_length_m"), 0.5 * _num(p, "electrode_z_ohm"), _num(p, "electrode_microwave_index"),
                                   _num(p, "mzm_optical_group_index"), _num(p, "electrode_loss_db_per_cm_rtghz"))


def v_pi(p: Profile) -> float:
    """V_pi = V_pi L over the electrode's length."""
    return _num(p, "mzm_v_pi_l_v_m") / _num(p, "mzm_length_m")


def tfln_mzm(p: Profile, tb: TimeBase) -> MachZehnder:
    """The TFLN Mach-Zehnder: push-pull, biased at quadrature on its rising slope (-V_pi / 2), on its electrode."""
    vp = v_pi(p)
    return MachZehnder("mzm", tb, v_pi_v=vp, bias_v=-0.5 * vp, insertion_loss_db=_num(p, "mzm_insertion_loss_db"),
                       extinction_ratio_db=_num(p, "mzm_extinction_ratio_db"), input_port=tfln_electrode(p))


def _hold_response(f: np.ndarray, tb: TimeBase) -> np.ndarray:
    """A hold of one UI, on the sample grid, per unit level: M samples of 1."""
    m = tb.samples_per_ui
    w = 2 * np.pi * f * tb.dt_s
    with np.errstate(invalid="ignore", divide="ignore"):
        h = np.where(w == 0, float(m), np.sin(m * w / 2) / np.sin(w / 2))
    return h * np.exp(-1j * w * (m - 1) / 2)


def tp2_pulse(p: Profile, tb: TimeBase) -> np.ndarray:
    """The small-signal pulse at the electrode's curve (TP2 before the modulator's curve, linear about quadrature) per unit of the
    transmitter's level, on the sample grid, from the blocks' responses in closed form: the hold, the host's Bessel-Thomson, the
    chip-to-module channel (:func:`c2m_response`), the driver's Bessel-Thomson and the electrode (module notes)."""
    n = _PULSE_UI * tb.samples_per_ui
    f = np.fft.rfftfreq(n, tb.dt_s)
    h = (_hold_response(f, tb) * zpk_response(f, bessel_thomson_3db_zpk(_num(p, "host_tx_bandwidth_hz"), 4)) * c2m_response(p, f)
         * zpk_response(f, bessel_thomson_3db_zpk(_num(p, "driver_bandwidth_hz"), 4)) * tfln_electrode(p).response(f))
    return np.fft.irfft(h, n)


def tx_fir(p: Profile, tb: TimeBase) -> np.ndarray:
    """The transmitter's FIR by the profile's ``tx_ffe_rule`` (module notes), at the UI-spaced pulse's peak phase at TP2, the taps'
    magnitudes summing to 1. ``"precursor_zf"``: the taps before the cursor and the cursor null the precursors exactly, the taps
    after it zero, the post-cursors left to the receiver. ``"dfe_aware_ls"``: the taps of least norm over all of them that null the
    precursors and keep the cursor; its post taps come out positive and add post-cursor ISI. A fit that nulled the post-cursors too
    would trade most of the swing for the channel's skin-effect tail."""
    rule = str(p.value("tx_ffe_rule"))
    if rule not in ("precursor_zf", "dfe_aware_ls"):
        raise ProfileConflict(f"{p.name}: tx_ffe_rule {rule!r} is not built; 'precursor_zf' and 'dfe_aware_ls' are")
    n, pre = int(_num(p, "tx_ffe_taps")), int(_num(p, "tx_ffe_pre_taps"))
    if n < 1 or not 0 <= pre < n:
        raise ProfileConflict(f"{p.name}: the transmit FIR has at least 1 tap and its pre-cursor taps fewer: {n}, {pre}")
    pulse = tp2_pulse(p, tb)
    m = tb.samples_per_ui
    k = int(np.argmax(pulse))
    span = 24                                                    # UIs of the pulse either side of its cursor
    h = np.array([pulse[k + m * j] if 0 <= k + m * j < pulse.size else 0.0 for j in range(-span, span + 1)])
    rows = np.arange(-pre, 1)                                    # the precursors and the cursor (0); the post-cursors not fitted
    conv = np.array([[h[r - (i - pre) + span] if 0 <= r - (i - pre) + span < h.size else 0.0 for i in range(n)] for r in rows])
    if rule == "precursor_zf":                                   # the pre taps and the cursor only: a square system
        c = np.zeros(n)
        c[:pre + 1] = np.linalg.solve(conv[:, :pre + 1], (rows == 0).astype(float))
    else:
        c, *_ = np.linalg.lstsq(conv, (rows == 0).astype(float), rcond=None)    # the least-norm taps that meet them
    return c / np.sum(np.abs(c))


def driver_gain(p: Profile, tb: TimeBase, ffe: np.ndarray, c2m: ConvolutionFIR) -> float:
    """The driver's gain that puts the outer symbols' steady drive at :func:`drive_peak_v`: over the transmitter's peak level,
    the FIR's sum and the channel's DC (its FIR's sum)."""
    dc = _num(p, "tx_amplitude_v") * float(np.sum(ffe)) * float(np.sum(c2m.taps))
    return drive_peak_v(v_pi(p), _num(p, "er_db")) / dc


def received_oma_dbm(p: Profile, *, at: str = "pd") -> float:
    """The outer OMA from the launch and the losses, a hand sum: the laser's power less its split, the modulator's loss, and its
    outer powers' difference at quadrature, (r - 1) / (r + 1) of its peak transmission; at ``"tp2"`` or, less the fiber's, the
    channel's and the coupling's losses, at ``"pd"``. The modulator's static extinction is not in it (32 dB moves it by 0.1 %)."""
    r = 10 ** (_num(p, "er_db") / 10)
    s = (r - 1) / (r + 1)
    tp2 = (_num(p, "laser_power_dbm") - 10 * math.log10(_num(p, "els_split")) - _num(p, "els_excess_db")
           - _num(p, "mzm_insertion_loss_db") + 10 * math.log10(s))
    if at == "tp2":
        return tp2
    if at != "pd":
        raise ValueError(f"at is 'tp2' or 'pd', not {at!r}")
    return tp2 - _num(p, "fiber_attenuation_db_per_km") * _num(p, "fiber_length_m") / 1e3 - _num(p, "channel_loss_db") \
        - _num(p, "rx_coupling_loss_db")


def _laser_feed(p: Profile, tb: TimeBase, laser_noise: bool) -> list:
    split = _num(p, "els_split")
    if split < 1:
        raise ProfileConflict(f"{p.name}: els_split is at least 1, not {split:g}")
    return [CwLaser("laser", tb, power_dbm=_num(p, "laser_power_dbm"), wavelength_nm=_num(p, "laser_wavelength_nm"),
                    rin_db_per_hz=_num(p, "laser_rin_db_per_hz") if laser_noise else None),
            Coupler("els_split", loss_db=10 * math.log10(split) + _num(p, "els_excess_db"))]


def _tx_snr_db(p: Profile, tx: PamTransmitter) -> float | None:
    """The SNR of the noise the transmitter adds per symbol against its peak level A, after its FIR and DAC: what is left of
    ``host_snr_tx_db`` (SNR_TX as IEEE Std 802.3-2022 120D.3.1.6 measures the transmitter's SNDR, p_max^2 / (sigma_e^2 + sigma_n^2),
    at its operating taps and levels, on its test pattern with no precoding) once the fit's error sigma_e, the DAC's quantization
    among it, is out. None for an infinite
    SNR_TX. Distortion that alone reaches SNR_TX is refused."""
    from linkelf.system._designs.pam4_pluggable import sndr_terms

    snr = _num(p, "host_snr_tx_db")
    if snr == math.inf:
        return None
    if str(p.value("host_snr_tx_referral")) != "sndr" or not math.isfinite(snr):
        raise ProfileConflict(f"{p.name}: host_snr_tx_db is a finite SNDR in dB or inf, referred as 'sndr'; not "
                              f"{snr!r}, {p.value('host_snr_tx_referral')!r}")
    plain = tx if tx.precoder is None else dataclasses.replace(tx, precoder=dataclasses.replace(tx.precoder, enabled=False))
    t = sndr_terms(plain)                                    # measured on its test pattern, not precoded
    room = t["p_max_v"] ** 2 * 10 ** (-snr / 10) - t["sigma_e_v"] ** 2
    if not room > 0:
        raise ProfileConflict(f"{p.name}: the host transmitter's distortion (sigma_e {t['sigma_e_v'] * 1e3:.4g} mV, its DAC's "
                              f"quantization among it) is at or below SNR_TX ({snr:g} dB against p_max {t['p_max_v']:.4g} V), which "
                              "counts it inside: nothing is left for the transmitter's own noise")
    return float(20 * math.log10(float(tx.amplitude_v) / (math.sqrt(room) / t["noise_gain"])))


def _tx_blocks(p: Profile, tb: TimeBase, precoding: bool, jitter: bool = False) -> list:
    ffe = tx_fir(p, tb)
    amplitude = _num(p, "tx_amplitude_v")
    bits = _num(p, "dac_bits")
    dac = TxDac("tx.dac", tb, n_bits=bits, full_scale_v=amplitude * float(np.sum(np.abs(ffe)))) if bits > 0 else None
    tx = PamTransmitter("tx", tb, n_levels=int(_num(p, "n_levels")), amplitude_v=amplitude, ffe_taps=tuple(float(c) for c in ffe),
                        dac=dac, precoder=TxPrecoder("tx.precoder", tb, n_levels=int(_num(p, "n_levels")), enabled=bool(precoding)),
                        jitter_rj_ui=_num(p, "tx_jitter_rj_ui") if jitter else 0.0)
    snr = _tx_snr_db(p, tx)                                  # at its own taps, levels and DAC
    tx = tx if snr is None else dataclasses.replace(tx, snr_tx_db=snr)
    c2m = _c2m_fir(p, tb)
    return [tx, _bt4("host_tx_bt4", tb, _num(p, "host_tx_bandwidth_hz")), c2m, _bt4("driver_bt4", tb, _num(p, "driver_bandwidth_hz")),
            Vga("driver", tb, gain_db=20 * math.log10(driver_gain(p, tb, ffe, c2m))), tfln_mzm(p, tb)]


def tx_link(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None, laser_noise: bool = True,
            precoding: bool = False, jitter: bool = False) -> Link:
    """The transmitter to TP2 (the modulator's output), fed by the laser: the link TDECQ runs on (:func:`tdecq_setup`)."""
    p = _profile(profile, corner)
    tb = timebase(p, samples_per_ui)
    return Link.chain(*_tx_blocks(p, tb, precoding, jitter), feeds={"mzm.carrier": _laser_feed(p, tb, laser_noise)})


def _white_noise(name: str, source: str, tb: TimeBase, e_v_per_rthz: float) -> NoiseAdder:
    """White noise of ``e_v_per_rthz`` to the grid's Nyquist frequency, added to the waveform."""
    src = NoiseSource.voltage(source, f_hz=np.array([0.0, 0.5 / tb.dt_s]), psd_v2_per_hz=np.full(2, float(e_v_per_rthz) ** 2))
    return NoiseAdder(name, (src,), tb)


def _rx_blocks(p: Profile, tb: TimeBase, *, detector: str, alpha: float, precoding: bool, settings: Mapping | None,
               jitter: bool = False) -> list:
    if detector not in ("dfe", "mlsd"):
        raise ValueError(f"detector is 'dfe' or 'mlsd', not {detector!r}")
    s = dict(settings or {})
    n_ffe, pre = int(_num(p, "ffe_taps")), int(_num(p, "ffe_pre_taps"))
    taps = np.asarray(s.get("ffe.taps", np.eye(n_ffe)[pre]), dtype=float)
    levels = np.asarray(s.get("levels_v", pam_levels(int(_num(p, "n_levels")))), dtype=float)
    last = (DecisionFeedback("dfe", levels, tb, taps=(float(alpha),)) if detector == "dfe" else
            MlseDetector("mlsd", levels, tb, taps=(float(alpha),), depth=int(_num(p, "mlsd_depth_ui"))))
    lam = _num(p, "laser_wavelength_nm")
    return [SingleModeFiber("fiber", tb, length_m=_num(p, "fiber_length_m"), attenuation_db_per_km=_num(p, "fiber_attenuation_db_per_km"),
                            zero_dispersion_wavelength_nm=_num(p, "fiber_zero_dispersion_wavelength_nm"), wavelength_nm=lam),
            OpticalAttenuator("channel", loss_db=_num(p, "channel_loss_db")),
            OpticalAttenuator("rx_coupling", loss_db=_num(p, "rx_coupling_loss_db")),
            Photodetector("pd", tb, responsivity_a_per_w=_num(p, "pd_responsivity_a_per_w"), shot_noise=True),
            Tia("tia", tb, z_t_ohm=_num(p, "tia_z_t_ohm")),
            _bt4("pd_bt4", tb, _num(p, "pd_bandwidth_hz")),
            _white_noise("tia_noise", "tia.input_noise", tb, _num(p, "tia_noise_a_per_rthz") * _num(p, "tia_z_t_ohm")),
            _bt4("tia_bt4", tb, _num(p, "tia_bandwidth_hz")),
            _skin_channel("m2c", tb, _num(p, "m2c_loss_db"), _num(p, "m2c_loss_at_hz")),
            SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _AC_OHM * _num(p, "ac_corner_hz")), _AC_OHM), tb),
            _white_noise("host_noise", "host_rx.noise", tb, _num(p, "host_rx_noise_v_per_rthz")), _bt4("host_bt4", tb, _num(p, "host_rx_bandwidth_hz")),
            Sampler("sampler", tb, phase_samples=float(s.get("sampler.phase_samples", 0.0)),
                    jitter_rj_ui=_num(p, "rx_clock_rj_ui") if jitter else 0.0),
            SymbolFFE("ffe", taps, tb, cursor=pre), last,
            RxPrecodingDecoder("decoder", tb, n_levels=int(_num(p, "n_levels")), enabled=bool(precoding))]


def cpx_400g_link(profile: Profile | None = None, *, corner: str = "nominal", detector: str = "dfe", alpha: float | None = None,
                  precoding: bool | None = None, settings: Mapping | None = None, laser_noise: bool = True, jitter: bool = False) -> Link:
    """The link end to end (module notes), its receiver at ``settings`` (``sampler.phase_samples``, ``ffe.taps``, ``levels_v``: a
    solve's, :func:`solve_receiver`; none: an FFE that passes its cursor). ``alpha``: the receiver's target 1 + alpha D, default
    the profile's ``dfe_alpha``; ``precoding``: default on where alpha is at least ``precoding_alpha_min``; ``jitter``: the
    transmitter's ``tx_jitter_rj_ui`` (none by default: SNR_TX holds it) and the sampler's ``rx_clock_rj_ui`` as random jitter
    (default off, as the contribution's set-up, which states none)."""
    p = _profile(profile, corner)
    tb = timebase(p)
    a = _num(p, "dfe_alpha") if alpha is None else float(alpha)
    pre = (a >= _num(p, "precoding_alpha_min") and bool(p.value("precoding"))) if precoding is None else bool(precoding)
    return Link.chain(*_tx_blocks(p, tb, pre, jitter), *_rx_blocks(p, tb, detector=detector, alpha=a, precoding=pre, settings=settings,
                                                             jitter=jitter),
                      feeds={"mzm.carrier": _laser_feed(p, tb, laser_noise)})


def with_channel_loss(link: Link, loss_db: float) -> Link:
    """The link with its channel's loss replaced: the received power moved."""
    return link.replace("channel", OpticalAttenuator("channel", loss_db=float(loss_db)))


def _precoded_levels(symbols: np.ndarray, n: int, precoding: bool) -> np.ndarray:
    sent = precode(symbols, n_levels=n).symbols if precoding else np.asarray(symbols)
    return np.asarray(pam_levels(n), dtype=float)[np.asarray(sent, dtype=int)]


def solve_receiver(conf: ConfiguredLink, p: Profile, *, alpha: float, precoding: bool, seed: int = 3) -> dict:
    """The sampler's phase, the FFE's taps and the levels for the target 1 + ``alpha`` D (module notes), with the slicer SNR.

    Returns ``{"sampler.phase_samples", "ffe.taps", "levels_v", "slicer_snr_db", "mse"}``."""
    from linkelf.blocks.base import Probe
    from linkelf.engines.timedomain import TimeDomainEngine

    m = conf.link.blocks["tx"].timebase.samples_per_ui
    n, n_ffe, pre = int(_num(p, "n_levels")), int(_num(p, "ffe_taps")), int(_num(p, "ffe_pre_taps"))
    total = settle_ui(p) + int(_num(p, "train_symbols"))
    r = TimeDomainEngine().run(conf, Stimulus("random"), total, record=(Probe("sampler", point="in", kind="waveform"),), seed=seed,
                               skip_ui=settle_ui(p))
    first, y = r.values["inputs"]["sampler"]
    w = np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)]
    a = _precoded_levels(np.asarray(r.values["symbols"]), n, precoding)
    k = np.arange(settle_ui(p) + 200, total - 200)                         # UIs read, clear of the run's ends
    lags = np.arange(0, 120 * m)
    corr = np.array([abs(float(w[k * m + c] @ a[k])) if (k[-1] * m + c) < w.size else 0.0 for c in lags[::2]])
    c0 = int(lags[::2][int(np.argmax(corr))])
    target = a[k - pre] + float(alpha) * a[k - pre - 1]
    best = None
    for c in range(c0 - m // 2, c0 + m // 2):
        idx = (k[:, None] - np.arange(n_ffe)[None, :]) * m + c
        if idx.min() < 0 or idx.max() >= w.size:
            continue
        x = w[idx]
        taps, *_ = np.linalg.lstsq(x, target, rcond=None)
        out = x @ taps
        mse = float(np.mean((out - target) ** 2))
        if best is None or mse < best[0]:
            best = (mse, c, taps, out)
    mse, c, taps, out = best
    gain = float(out @ target / (target @ target))
    snr = 10 * math.log10(float(np.mean(a ** 2)) / float(np.mean((out / gain - target) ** 2)))
    return {"sampler.phase_samples": float(c), "ffe.taps": tuple(float(t) for t in taps),
            "levels_v": gain * np.asarray(pam_levels(n), dtype=float), "slicer_snr_db": snr, "mse": mse}


def _count(conf: ConfiguredLink, p: Profile, n_symbols: int, seed: int):
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.engines.timedomain.error_propagation import PropagationFloor
    from linkelf.system._designs import _counted as C

    r = TimeDomainEngine().run(conf, Stimulus("random"), int(n_symbols) + settle_ui(p), seed=int(seed), skip_ui=settle_ui(p))
    floor = PropagationFloor(conf, seed=int(seed), skip_ui=settle_ui(p), mode="open_loop")
    return C.counted(r, _num(p, "DER_0"), floor=floor), r


def point(profile: Profile | None = None, *, corner: str = "nominal", detector: str = "dfe", alpha: float | None = None,
          precoding: bool | None = None, channel_loss_db: float | None = None, n_symbols: int = 300_000, seed: int = 1,
          laser_noise: bool = True, jitter: bool = False) -> dict:
    """One point of the link: its receiver solved for 1 + alpha D (:func:`solve_receiver`), then counted over ``n_symbols``.

    Returns the count's figures (``ber``, ``bit_errors``, ``n_bits``, ``interval``, ``statement``), ``slicer_snr_db``,
    ``oma_pd_dbm`` (:func:`received_oma_dbm`), ``alpha``, ``precoding``, ``detector``, ``channel_loss_db`` and ``settings``."""
    p = _profile(profile, corner)
    if channel_loss_db is not None:
        from linkelf.profiles.design import design_profile

        p = p.apply(design_profile(f"{p.name} (loss)", values={"channel_loss_db": float(channel_loss_db)}))
    a = _num(p, "dfe_alpha") if alpha is None else float(alpha)
    pre = (a >= _num(p, "precoding_alpha_min") and bool(p.value("precoding"))) if precoding is None else bool(precoding)
    link = cpx_400g_link(p, detector=detector, alpha=a, precoding=pre, laser_noise=laser_noise, jitter=jitter)
    s = solve_receiver(configure(link, p), p, alpha=a, precoding=pre)
    conf = configure(cpx_400g_link(p, detector=detector, alpha=a, precoding=pre, settings=s, laser_noise=laser_noise, jitter=jitter), p)
    c, r = _count(conf, p, n_symbols, seed)
    return {"detector": detector, "alpha": a, "precoding": pre, "jitter": bool(jitter), "channel_loss_db": _num(p, "channel_loss_db"),
            "oma_pd_dbm": received_oma_dbm(p), "ber": c.ber, "bit_errors": c.errors, "n_bits": c.n, "interval": c.interval,
            "statement": c.text, "slicer_snr_db": s["slicer_snr_db"], "settings": {k: v for k, v in s.items() if k != "mse"},
            "warnings": tuple(r.provenance.warnings)}


def tdecq_setup(p: Profile):
    """The exploration's TDECQ profile: the 200G one (:data:`TDECQ_BASE`), its rates and filters scaled to the link's signaling
    rate, its reference equalizer's numbers those of the P802.3dv baseline proposal (IEEE P802.3dv contribution welch_3dv_01c_2611,
    p. 10: 22 taps, up to 5 before the main, its DFE tap from 0 to 0.7, which the 200G profile's 0.33 would hold at its bound).
    Exploration, scaled from the 200G set-up: no standard exists at 400G, and no limit is judged."""
    from linkelf.profiles.design import design_profile
    from linkelf.profiles.tdecq import tdecq_profile

    f_b = _num(p, "f_b")
    base = tdecq_profile(TDECQ_BASE)
    k = f_b / float(base.value("baud_gbd"))
    note = f"exploration, scaled from the 200G set-up ({TDECQ_BASE}) to {f_b:g} GBd, no standard"
    prop = "exploration: the P802.3dv baseline proposal's reference equalizer, IEEE P802.3dv contribution welch_3dv_01c_2611, p. 10"
    values = {name: (float(base.value(name)) * k, "GHz" if name.endswith("ghz") else "GBd", note)
              for name in ("baud_gbd", "receiver_bw_ghz", "receiver_bt4_to_ghz", "noise_bw_ghz", "transition_time_bw_ghz")}
    values.update({"eq_ffe_taps": (22, "taps", prop), "eq_precursors": ((0, 5), "", prop), "eq_main_min": (0.8, "", prop),
                   "eq_ratio_limits": (((-5, -0.15, 0.1), (-4, -0.15, 0.1)) + tuple(tuple(r) for r in base.value("eq_ratio_limits")), "",
                                       prop + " (the row i <= -3 written out to -5)"),
                   "eq_b1_range": ((0.0, 0.7), "", prop), "limits": ((), "", note + ": no limit judged")})
    return base.apply(design_profile(f"{base.name} at {f_b:g} GBd (exploration)", values=values))


def run_tdecq_point(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int = 32) -> dict:
    """TDECQ at TP2 through :func:`tdecq_setup`, as an exploration figure: ``{"tdecq_db", "b1", "corner_db"}``, the largest over
    the test fiber's two corners and the reference DFE tap there."""
    from linkelf.system.tdecq import run_tdecq

    p = _profile(profile, corner)
    run = run_tdecq(tx_link(p, samples_per_ui=samples_per_ui), tdecq_setup(p), tecq=False)
    rep = run.values["tdecq"]
    worst = max(rep.results, key=lambda name: rep.results[name].tdecq_db)
    return {"tdecq_db": float(rep.results[worst].tdecq_db), "b1": float(rep.results[worst].b1), "capture": worst,
            "by_capture_db": {name: float(v.tdecq_db) for name, v in rep.results.items()}}


def run_cpx_400g(profile: Profile | None = None, *, corners=("nominal", "wide_eo"), alphas=(0.0, 0.2, 0.4, 0.6, 0.8, 1.0),
                 losses_db=None, detectors=("dfe", "mlsd"), n_symbols: int = 300_000, seed: int = 1, tdecq: bool = True) -> dict:
    """The exploration's figures: per corner, TDECQ (:func:`run_tdecq_point`) and, at each channel loss of ``losses_db`` (default
    the profile's), the sweep of alpha, one :func:`point` per detector and alpha, counted over ``n_symbols``.

    Returns ``{corner: {"tdecq": ..., "sweep": [point, ...]}}``."""
    out = {}
    for corner in corners:
        p = _profile(profile, corner)
        rows = []
        for loss in (losses_db if losses_db is not None else (_num(p, "channel_loss_db"),)):
            for det in detectors:
                for a in alphas:
                    rows.append(point(p, detector=det, alpha=float(a), channel_loss_db=float(loss), n_symbols=n_symbols, seed=seed))
        out[corner] = {"tdecq": run_tdecq_point(p) if tdecq else None, "sweep": rows}
    return out


def _build(profile: Profile, *, corner: str = "nominal", part: str = "link", detector: str = "dfe", alpha: float | None = None,
           precoding: bool | None = None, laser_noise: bool = True, samples_per_ui: int | None = None, jitter: bool = False) -> Link:
    """The link of :data:`BUILDER`: end to end (``part="link"``, :func:`cpx_400g_link`) or its transmitter to TP2
    (``part="transmitter"``, :func:`tx_link`)."""
    if part == "transmitter":
        return tx_link(profile, corner=corner, samples_per_ui=samples_per_ui, laser_noise=laser_noise, jitter=jitter)
    return cpx_400g_link(profile, corner=corner, detector=detector, alpha=alpha, precoding=precoding, laser_noise=laser_noise,
                         jitter=jitter)


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None, n_symbols: int = 300_000,
         seed: int = 1):
    """The link's run in the time-domain engine against ``DER_0``: the receiver solved when ``settings`` is None, then counted. The link
    is built again at the settings, from the profile and the options read off ``conf``'s link: its detector, target and precoding, its
    laser's noise and its clocks' random jitter, each on or off."""
    from linkelf.system.run import SystemResult

    if engine.name != "time_domain":
        raise ValueError(f"the 400G Open CPX type link runs in the time-domain engine, not {engine.name!r}")
    p = profile
    det = "mlsd" if "mlsd" in conf.link.blocks else "dfe"
    last = conf.link.blocks[det]
    alpha = float(last.taps[0])
    pre = bool(conf.link.blocks["decoder"].enabled)
    noisy = conf.link.blocks["laser"].rin_db_per_hz is not None
    jitter = any(conf.link.blocks[n].jitter_rj_ui > 0 for n in ("tx", "sampler"))
    s = dict(settings) if settings is not None else solve_receiver(conf, p, alpha=alpha, precoding=pre)
    at = configure(cpx_400g_link(p, detector=det, alpha=alpha, precoding=pre, settings=s, laser_noise=noisy, jitter=jitter), p)
    c, r = _count(at, p, n_symbols, seed)
    values = {"target": _num(p, "DER_0"), "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval,
              "statement": c.text, "error_ratio": c.verdict, "slicer_snr_db": s.get("slicer_snr_db", math.nan),
              "oma_pd_dbm": received_oma_dbm(p)}
    return SystemResult(values, {}, r.provenance, settings={k: v for k, v in s.items() if k not in ("mse", "slicer_snr_db")}, link=at,
                        verdict=c.verdict.verdict, target=_num(p, "DER_0"), search={})


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("cpx_400g", _build, corners=tuple(CORNERS), parts=("link", "transmitter"),
                  variants={"link": {"detector": "dfe", "alpha": None, "precoding": None, "laser_noise": True, "jitter": False},
                            "transmitter": {"samples_per_ui": None, "laser_noise": True, "jitter": False}},
                  run=_run, run_options=("n_symbols", "seed"), tdecq_setup=tdecq_setup,
                  rebuilt_with=("detector", "alpha", "precoding", "laser_noise", "jitter"),
                  run_settings=("sampler.phase_samples", "ffe.taps", "levels_v"))
