"""The 100G PAM4 pluggable reference design's builder: a host SerDes drives a module's EML through its channel, 2 km of single-mode
fiber, and the module's photodiode and TIA drive the host's receiver back through the same kind of channel.

Private: its profile is :func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`, every value with its source and status,
which names this builder; the public calls are :func:`~linkelf.system.build.build_link` (``part="link"`` or ``"transmitter"``, at a
corner), :func:`~linkelf.system.run.run_system` (which runs :data:`BUILDER`'s search and report for a link configured with the
profile), :func:`~linkelf.system.link_analysis.optical_sensitivity` and :func:`~linkelf.system.tdecq.run_tdecq`. Two setups, both
from blocks that exist:

**The transmitter** (:func:`pam4_pluggable_tx_link`, the part ``"transmitter"``), judged by TDECQ against the 100GBASE-DR
transmitter's test (:func:`~linkelf.system.tdecq.run_tdecq` on :data:`TDECQ_PROFILE`):

.. code-block:: text

    tx (PamTransmitter: level table, 5-tap FFE c(-3)..c(1), DAC, random and dual-Dirac jitter) -> serdes_out -> host_tx package,
    board, connector
    -> driver_in -> driver (TxDriver: Bessel-Thomson, gain, compression from its THD) -> module bond wire, package
    -> eml (Eml: its curve at its bias, alpha(V), laser, a LumpedElectrode port)

**The end-to-end link** (:func:`pam4_pluggable_link`, the part ``"link"``), judged against the profile's bit error ratio in either
engine, its figures the ones optical engineers read (below, "The figures"): the transmitter, then

.. code-block:: text

    fiber (2 km) -> pd -> pd_out (Norton), pd bond wire -> tia_in -> tia -> tia_out -> host_rx connector, board, package
    -> serdes_in -> ac (AC coupling) -> ctle -> sampler (its clock's jitter) -> adc (AdcQuantizer) -> ffe (SymbolFFE) -> dfe

**The converters**, the host SerDes's: its transmitter's DAC (a :class:`~linkelf.blocks.transmitter.TxDac` of the profile's
``host_dac_bits`` in the transmitter's ``dac`` slot, between its FFE and its hold, before the Tx noise), its full scale the FFE's
peak output, the amplitude times the sum of the taps' magnitudes, so that no output saturates; both setups take it, the transmitter
being one. And its receiver's ADC, a block of the link between the sampler and the Rx FFE (an
:class:`~linkelf.blocks.receiver.AdcQuantizer` of ``N_qb`` bits), its full scale set with the receiver (below). The host receiver's
sampler takes the profile's ``rx_clock_rj_ui`` as its random clock jitter; the TDECQ setup's reference receiver is IEEE 802.3's and
keeps its own clock recovery.

**The transmitter's settings** (:func:`pam4_pluggable_transmitter`), the design's own rules, each set once from the link itself:

- the host's Tx FFE, five taps c(-3) to c(1), zero-forced on the link's small-signal pulse at the driver's output (two noiseless
  time-domain passes of a small swing), so that the host's channel is equalized and the driver's and the optics' memory is left to the
  reference receiver (the design's rule), then each tap clipped to IEEE Std 802.3ck-2022 Table 163-11's range and the taps normalized
  to a sum of magnitudes of 1;
- the driver's gain, which puts the junction's outer levels at +-half the profile's swing (0.6 Vpp nominal, 1.0 Vpp at the corners)
  once the driver's compression has bent them: the compression is a tanh whose THD at that full swing is the profile's
  (:meth:`TransferCurve.compression_from_thd <linkelf.blocks.stages.TransferCurve.compression_from_thd>`), so its linear peak is
  the swing times u / tanh(u), u the THD's argument (0.505 at 2 %);
- the level table, which makes the light's four levels equal through the static chain: the driver's linear gain, its compression,
  the section's DC transfer to the junction, the bias and the EML's curve, one chain (:func:`~linkelf.core.signal.dsp.mapper.levels_from_curve`).
  With bandwidth before the curves the FFE gives the curves the table's levels at the sampling instant only, so the dynamic levels
  are near equal, not equal (RLM 0.95 or more is the literature's target).

The transmitter's jittered hold delays its waveform by half a UI (:attr:`PamTransmitter.delay_samples
<linkelf.blocks.transmitter.PamTransmitter.delay_samples>`): the builders place the sampler from the transmitter they build, its delay
included, and a link built with the jitter off moves the sampler with it.

**The host's receiver** is AC coupling, a CTLE, a sampler, an ADC, a symbol-spaced FFE and a slicer with a DFE, as a host receiver
at 100 Gb/s per lane, ADC- and DSP-based, carries one. The FFE's pre-cursor and post-cursor taps and the DFE's are profile values
(``ffe_pre_tap_len``, ``ffe_post_tap_len``, ``N_b``), the design's own, chosen by a study of the slicer margin (at 1e-4; below)
against the counts: the smallest set beyond which more taps add under 0.1 dB. On this link the FFE takes what the CTLE leaves, a
pre-cursor of 0.1 to 0.17 of the cursor that no DFE reaches and a tail of small post-cursors; the design's DFE has two taps, which
take the first post-cursors without the ADC's quantization noise that an FFE tap carries. The time domain's DFE feeds back its own
decisions, so an error can propagate; the statistical engine leaves that out (its DFE fed the symbols sent), a known effect that the
package's validation measures where the time domain counts.

Its settings for the link as it stands (:func:`pam4_pluggable_link` builds them; the search, :func:`_run` with no settings, searches
them):

- the FFE and the DFE solved together by minimum mean-square error, unit gain on the cursor
  (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`), for the link's small-signal pulse at the sampler, UI-spaced at the candidate
  phase (two noiseless time-domain passes of a small swing, as the transmitter's FFE takes its pulse), and the noise there as its
  autocorrelation at UI lags: the random noise the link draws (two time-domain runs of the same random symbols with their noise from
  independent seeds, their difference over sqrt(2): the TIA's noise, the photodiode's shot noise, and with them on the transmitter's
  jitter and the laser's RIN and phase noise, each as the link has it), and the link's distortion, what a noiseless run of the same
  symbols leaves after the linear pulse that best fits it by least squares (:func:`~linkelf.core.signal.dsp.adapt.linear_fit_pulse`),
  the transmitter DAC's quantization error with it, a function of the symbols; and, white at the FFE's input (lag 0 alone), the
  sampler's random jitter at first order, ``rx_clock_rj_ui`` squared times the mean square slope of that noiseless run at the phase
  (the runs record the sampler's input, so the jitter the sampler draws is in none of them), and the ADC's quantization noise,
  LSB^2 / 12, its variance: a mean-square error reads a uniform error and a Gaussian of one variance alike (the statistical engine
  takes the error itself by its bounded distribution). The distortion is in the noise because a linear equalizer cannot cancel it
  and the large signal carries it: the curves bend each level's response. With no converters and no clock jitter it was a few times
  the random noise and most of what the solve saw; left out, nothing weighed against post-cursors the FFE makes for the DFE, and the
  sets with DFE taps lost about a dB of slicer margin (at 1e-4) on average and more than 3 dB at worst. With the ADC's and the
  jitter's noise beside it, as the design has them, it moves them by a few hundredths of a dB;
- the sampler at the sample of the pulse, from half a UI before its peak to half a UI after it, whose solved taps leave the least
  error (:func:`~linkelf.core.signal.dsp.taps.mmse_error`): the MMSE's own error, which holds the noise, the distortion and the ISI
  left beyond the taps' reach, and which the taps minimize, so phase and taps answer one criterion (the peak distortion's eye, by
  which a receiver with a DFE alone is placed, holds neither noise nor distortion); one UI of phases, so that each phase is read once
  and the FFE's cursor tap is the one nearest the peak;
- the ADC's full scale, at each phase the solve tries, the clip level at which the link's signal there exceeds it with the profile's
  ``P_qc`` on each side (:func:`~linkelf.core.analysis.clipping.adc_clip_level`, its slow method: the pulse at the ADC one UI apart,
  with a Gaussian of the random noise, the distortion and the jitter's noise beside it), and its LSB^2 / 12 in that phase's noise;
- the DFE's levels each level's mean at the FFE's output in a noiseless time-domain pass at those settings.

With no FFE taps (``ffe_pre_tap_len`` and ``ffe_post_tap_len`` 0, the FFE a single tap of 1), no converters and no clock jitter
(``N_qb``, ``host_dac_bits`` and ``rx_clock_rj_ui`` 0) the receiver is a DFE's alone, to the bit: the sampler where a DFE of ``N_b``
taps reads the pulse best (from half a UI before its peak to a UI after it, the largest cursor over the precursors and the
postcursors beyond the DFE's reach) and the DFE's taps the post-cursors there over the cursor.

**The search** (:func:`_run` with no settings, which :func:`~linkelf.system.run.run_system` runs): at each CTLE setting of the
profile's ``g_DC`` (inside its limits), the receiver solved as above and the statistical engine (its pattern path: the EML's curve and
the photodiode's square law are not linear) gives the bit error ratio and the slicer margin (at 1e-4; below), and the setting of the
highest margin is kept, a tie going to the lower error ratio: far below the target the error ratios of near-equal settings differ by
the random pass's own spread, about the ratio itself near 1e-16, while the margins are smooth across the settings. A setting is named
by its peaking, the height of the CTLE's peak over DC (:attr:`Ctle.peaking_db <linkelf.blocks.analog.Ctle.peaking_db>`), with the
standard's DC gain g_DC beside it: 0 to 10.13 dB of peaking (g_DC 0 to -12 dB), the peak lying near f_b / 2 below the gain the zero
and the first pole reach at high frequency, as the second pole turns the response down first. It runs with the transmitter's jitter
and the laser's RIN and phase noise off, as they add little to the choice and much to the time (the converters and the receiver's
clock jitter stay, cheap on the pattern path); at the setting found the receiver is solved again for the link's own noise, those on
(the design point), and the link is judged there. Every setting reads below the target on the search's model; with no converters
they lay within 0.19 dB of each other, and with the design's ADC they spread over 1.6 dB, the strongest peaking the better: 9.15 dB
of peaking (g_DC -11 dB) is chosen (5.38 dB, 8.17 dB of peaking (g_DC -10 dB) within 0.001 dB) and no peaking (g_DC 0 dB) reads
worst (3.77 dB). The ADC's quantization noise joins after the CTLE and passes the FFE, so what the CTLE equalizes before the ADC
leaves the FFE less to do and less of that noise to gather: at the design point the FFE's squared taps sum to 1.02 at 9.15 dB of
peaking, 1.11 at 4.36 dB of peaking (g_DC -6 dB) and 1.26 with none, and with no ADC the setting that reads best on the search's
model is 1.7 dB of peaking (g_DC -3 dB). On the reference design a pattern walk takes some five seconds with both off, 85 to 95
seconds with the jitter on, and 240 to 290 seconds with the laser's noise on: the pattern path carries the laser's noise through the
field's response to the decision, and the AC coupling's slow corner makes that response the whole of its grid
(:func:`~linkelf.engines.statistical.patterns.pattern_walk`). The variant ``laser_noise=False`` leaves it out. The receiver's own
time-domain passes (the pulse, the noise, the distortion, the levels) take a second or two.

**The figures** (a :class:`~linkelf.system.run.SystemResult` with its ``verdict``, ``target`` and ``search``), first those optical
engineers read:

- the bit error ratio at the design point (``ber``), the statistical engine's or the time domain's count with its two-sided 99 %
  interval, against the target ``DER_0``, 2.4e-4, the bit error ratio IEEE 802.3 sets for 100GBASE-FR1 and its kin;
- the received power (``power``), from the launch and the losses: the launch's static levels (as :func:`pam4_pluggable_calibration`
  gives them: the level table through the driver's compression, the section to the EML and its curve at its bias, its insertion loss
  and its laser's power; +2.0 dBm of outer OMA and +1.3 dBm of average power on the reference design) less the loss from the EML to
  the photodiode, each fiber's attenuation times its length and each optical attenuator's loss (0.7 dB here): the received OMA
  (outer: the highest level less the lowest) and average power, in dBm;
- from :func:`~linkelf.system.link_analysis.optical_sensitivity` (the statistical engine, through :func:`_ber_at_power`), the
  receiver's sensitivity, the received OMA and the average power at which the bit error ratio is the target, and the power margin,
  the extra optical loss before the photodiode that takes the link there (``sensitivity``, the optical NRZ link's keys:
  ``rx_oma_at_target_dbm``, ``rx_power_at_target_dbm``, ``power_margin_db``, ``trials``, ``converged``). The loss is taken in the
  fiber's attenuation, raised by the loss over its length (a gain beyond the fiber's own loss, or any loss on a fiber of no length,
  in the laser's power): either is one real scalar on the optical field, as an attenuator in front of the photodiode is, so the
  fiber's dispersion and the laser's relative noise stay as they are, and the photodiode's shot noise follows the light. At each
  trial the receiver is solved again at the run's CTLE setting as above (the sampler's phase, the ADC's full scale, the FFE's and the
  DFE's taps and the DFE's levels), as a module's host receiver holds its ADC's swing to the signal it gets and adapts its taps: held
  at the design point's, the DFE's levels would stay at the design point's swing and the slicer would close a few dB down. The
  trials are a secant on the Q factor against the received power on a linear scale, to 1e-3 of the target's Q. Q is proportional to
  the received power where the receiver's own noise sets it; here the ADC's quantization error and the link's distortion, which
  scale with the signal, hold Q up near the design point, so the first trials' line reaches no positive power, the trials step 3 dB
  down until they pass the target and the secant then closes on it. On the reference design's full model: a received OMA of
  +1.27 dBm (+0.60 dBm average), the sensitivity -6.94 dBm of OMA (-7.61 dBm average), a power margin of 8.21 dB, in five trials,
  which the time domain's counts at that loss and 0.5 dB either side put at 8.18 dB;
- TDECQ, the transmitter's test through the 100GBASE-DR reference receiver (:func:`~linkelf.system.tdecq.run_tdecq` on the part
  ``"transmitter"``).

Second, the slicer margin (at 1e-4; ``margin_db``, the value key the statistical engine's pattern path gives it under): each level's
distance to its threshold over the distance its PDF's tail reaches at the pattern walk's detector error ratio of 1e-4, the worst of
the six sides, in dB. It has the form of the figure IEEE 802.3 Annex 93A defines for 802.3's electrical channels, not an optical
one's; here it compares receiver choices, smooth where error ratios far below the target are not, and the search ranks the CTLE's
settings by it. Beside them the levels and thresholds; from the time domain the bit errors of a run of random symbols counted after
the AC coupling has settled, their two-sided 99 % interval and verdict.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks import (AdcQuantizer, BoardNetwork, Ctle, DecisionFeedback, Eml, Link, LumpedElectrode, PackageNetwork,
                            PamTransmitter, Photodetector, RxPort, Sampler, SingleModeFiber, SymbolFFE, Tia, TxDac, TxDriver, TxPort,
                            network_section, series_l, shunt_c)
from linkelf.blocks.analog import CtleStage
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.stages import TransferCurve
from linkelf.core.analysis.tx_characterization import linearity
from linkelf.core.operators.transfer_curves import tanh_limit_from_thd
from linkelf.core.signal.dsp.mapper import levels_from_curve
from linkelf.core.signal.dsp.taps import zf_ffe
from linkelf.core.signal.optical.modulators import electro_absorption_transmission
from linkelf.core.types import Stimulus, TimeBase
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.pam4_pluggable import CORNERS, eml_alpha_curve, eml_curve, pam4_pluggable_profile, tx_ffe_ranges
from linkelf.profiles.standard import _numbers
from linkelf.system._designs import Builder
from linkelf.system.config import ConfiguredLink, at_settings, configure

__all__: list[str] = []

#: the TDECQ profile the transmitter is judged against: 100GBASE-DR's (IEEE Std 802.3-2022 Clause 140)
TDECQ_PROFILE = "802.3-2022-140-100GBASE-DR"
#: the AC coupling's load, ohm: its time constant is this times its capacitor
_AC_LOAD_OHM = 50.0
#: the small-signal passes' swing, a fraction of the transmitter's
_SMALL = 1e-3
#: the time domain's symbols after a run's start before its count: eight of the AC coupling's time constants, at least this
_SETTLE_MIN_UI = 20_000
#: the noiseless pass that reads each level's mean at the decision, and the symbols of it read
_LEVEL_PASS_UI, _LEVEL_READ_UI = 30_000, 8_000
#: the receiver's small-signal pass: its symbols, and the one moved
_PULSE_UI, _PULSE_K0 = 256, 48
#: the Rx FFE's solve: the UI-spaced pulse from this many UI before the sample to this many after it
_SOLVE_PRE_UI, _SOLVE_POST_UI = 32, 64
#: the distortion's linear fit (:func:`_noise_at_sampler`): this many UI before the small-signal pulse's peak and after it
_FIT_PRE_UI, _FIT_POST_UI = 32, 64
#: the noise passes' symbols read after the AC coupling has settled, and the seeds of their symbols and of the two runs' noise
_NOISE_READ_UI, _NOISE_SEEDS = 30_000, (11, 101, 202)
#: the ADC's full scale as the link is first built, V: the receiver's passes do not reach the ADC, and its setting replaces it
#: (:func:`_receiver`)
_ADC_START_FULL_SCALE_V = 1.0


def _profile(profile) -> Profile:
    return pam4_pluggable_profile() if profile is None else profile


def _num(p: Profile, name: str) -> float:
    a = _numbers(p.value(name))
    if a is None:
        raise ProfileConflict(f"{p.name}: {name} holds no number ({p.value(name)!r})")
    return float(np.atleast_1d(a)[0])


def _numbers_of(p: Profile, name: str) -> np.ndarray:
    v = p.value(name)
    a = np.asarray(v, dtype=float) if isinstance(v, (tuple, list, np.ndarray)) else _numbers(v)
    if a is None:
        raise ProfileConflict(f"{p.name}: {name} holds no number ({v!r})")
    return np.atleast_1d(np.asarray(a, dtype=float))


def _timebase(p: Profile, samples_per_ui: int | None = None) -> TimeBase:
    m = int(_num(p, "M")) if samples_per_ui is None else int(samples_per_ui)
    return TimeBase(ui_s=1.0 / (_num(p, "f_b") * 1e9), samples_per_ui=m)


def _corner(p: Profile, corner: str) -> dict:
    if corner not in CORNERS:
        raise ValueError(f"corner is one of {tuple(CORNERS)}, not {corner!r}")
    bias, stretch, cj, swing = CORNERS[corner]
    return {"bias_v": _num(p, bias), "stretch": 1.0 if stretch is None else _num(p, stretch), "c_junction_f": _num(p, cj),
            "swing_vpp": _num(p, swing)}


def _host_channel(p: Profile, tag: str, *, back: bool = False) -> list:
    """The host's package, board and connector, the SerDes's side first (``back``: the module's side first, the receive direction)."""
    out = [PackageNetwork(f"{tag}_pkg", _num(p, "host_package_length_mm"), _num(p, "host_package_z_ohm"),
                          list(_numbers_of(p, "host_package_gamma")), _num(p, "host_package_tau_ns_per_mm"),
                          c_pad_f=_num(p, "host_package_c_pad_f"), flip=back),
           BoardNetwork(f"{tag}_board", _num(p, "host_board_length_mm"), _num(p, "host_board_z_ohm"), list(_numbers_of(p, "host_board_gamma")),
                        _num(p, "host_board_tau_ns_per_mm")),
           series_l(f"{tag}_conn_l", _num(p, "host_connector_l_h")), shunt_c(f"{tag}_conn_c", _num(p, "host_connector_c_f"))]
    return out[::-1] if back else out


def _module_section(p: Profile) -> list:
    return [series_l("module_bond", _num(p, "module_bond_l_h")),
            PackageNetwork("module_pkg", _num(p, "module_package_length_mm"), _num(p, "module_package_z_ohm"),
                           list(_numbers_of(p, "host_package_gamma")), _num(p, "host_package_tau_ns_per_mm"),
                           c_pad_f=_num(p, "module_package_c_pad_f"))]


def _eml(p: Profile, tb: TimeBase, corner: str) -> Eml:
    alpha = eml_alpha_curve(p)
    eml = Eml("eml", tb, curve=eml_curve(p), bias_v=_num(p, "eml_bias_v"), chirp_alpha=0.0 if alpha is not None else _num(p, "eml_chirp_alpha"),
              chirp_alpha_curve=alpha, insertion_loss_db=_num(p, "eml_insertion_loss_db"), power_dbm=_num(p, "eml_power_dbm"),
              wavelength_nm=_num(p, "eml_wavelength_nm"), linewidth_hz=_num(p, "eml_linewidth_hz"),
              rin_db_per_hz=_num(p, "eml_rin_db_per_hz"),
              input_port=LumpedElectrode("ea", r_termination_ohm=_num(p, "eml_r_termination_ohm"), r_series_ohm=_num(p, "eml_r_series_ohm"),
                                         c_junction_f=_num(p, "eml_c_junction_f")))
    if corner == "nominal":
        return eml
    c = _corner(p, corner)
    return eml.at_corner(c["bias_v"], stretch=c["stretch"], c_junction_f=c["c_junction_f"])


def _driver(p: Profile, tb: TimeBase, gain: float, full_swing_v: float | None) -> TxDriver:
    drv = TxDriver("driver", tb, bandwidth_hz=_num(p, "driver_bandwidth_hz"), gain=float(gain), kind="waveform",
                   output_port=TxPort("driver_out", r_ohm=_num(p, "driver_source_ohm")), response="bessel-thomson",
                   response_order=int(_num(p, "driver_response_order")))
    if full_swing_v is None:
        return drv
    return drv.with_curve(TransferCurve.compression_from_thd(
        thd=_num(p, "driver_thd"), amplitude_v=float(full_swing_v),
        source=f"a tanh with {100 * _num(p, 'driver_thd'):g} % THD at the full swing's peak of {full_swing_v:.4g} V (driver data sheets)",
        takes="driver output, V", gives="driver output, V"))


def _dac_bits(p: Profile) -> float | None:
    """The host transmitter DAC's bits, ``host_dac_bits``; None for 0 (no DAC)."""
    bits = _num(p, "host_dac_bits")
    if bits < 0:
        raise ProfileConflict(f"{p.name}: host_dac_bits is not negative: {bits:g}")
    return None if bits == 0 else bits


def _tx_dac(p: Profile, tb: TimeBase, amplitude_v: float, ffe) -> TxDac | None:
    """The host transmitter's DAC: ``host_dac_bits`` bits, its full scale the FFE's peak output, the amplitude times
    the sum of the taps' magnitudes (the level table is normalized to the peak), so that no output saturates; None without bits."""
    bits = _dac_bits(p)
    if bits is None:
        return None
    return TxDac("tx.dac", tb, n_bits=bits, full_scale_v=float(abs(amplitude_v) * np.sum(np.abs(np.asarray(ffe, dtype=float)))))


def _tx_blocks(p: Profile, tb: TimeBase, *, corner: str, ffe, levels, gain: float, full_swing_v, jitter_ui: float,
               amplitude_v: float | None = None, dd_ui: float = 0.0) -> list:
    amplitude = _num(p, "host_amplitude_v") if amplitude_v is None else amplitude_v
    tx = PamTransmitter("tx", tb, n_levels=int(_num(p, "n_levels")), amplitude_v=amplitude, ffe_taps=tuple(float(c) for c in ffe),
                        levels=None if levels is None else tuple(float(x) for x in levels), jitter_rj_ui=float(jitter_ui),
                        jitter_dd_ui=float(dd_ui),
                        dac=_tx_dac(p, tb, amplitude, ffe))
    return [tx, TxPort("serdes_out", r_ohm=_num(p, "host_port_ohm")), *_host_channel(p, "host_tx"),
            RxPort("driver_in", r_ohm=_num(p, "host_port_ohm")), _driver(p, tb, gain, full_swing_v), *_module_section(p), _eml(p, tb, corner)]


def _pulse(link: Link, profile: Profile, record: str, n_ui: int = 96, k0: int = 24) -> np.ndarray:
    """The link's small-signal pulse at ``record``'s output (``"sampler"``: its input) per volt of symbol level: two noiseless
    time-domain passes of a swing :data:`_SMALL` of the transmitter's, symbol 1 then 2 at UI ``k0``, every block quiet; the samples
    from the run's start."""
    from linkelf.blocks.base import Probe
    from linkelf.engines.timedomain import TimeDomainEngine

    blocks = {n: b.quiet() for n, b in link.blocks.items()}
    tx = blocks["tx"]
    blocks["tx"] = tx.small_signal(_SMALL)
    quiet = dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=list(link.routes))
    conf = configure(quiet, _noiseless_profile(profile))
    probe = (Probe(record, point="in", kind="waveform"),) if record == "sampler" else (record,)
    out = []
    for level in (1, 2):
        sym = np.ones(n_ui, dtype=int)
        sym[k0] = level
        r = TimeDomainEngine().run(conf, Stimulus("symbols", symbols=sym), n_ui, record=probe, seed=0, skip_ui=0)
        first, y = (r.values["inputs"] if record == "sampler" else r.values["outputs"])[record]
        out.append(np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)])
    step = float(np.diff(blocks["tx"].level_table[[1, 2]])[0]) * float(blocks["tx"].amplitude_v)
    return (out[1] - out[0]) / step


def _noiseless_profile(profile: Profile) -> Profile:
    """The profile the internal passes configure with: the levels alone, no declared noise (the passes are noiseless)."""
    from linkelf.profiles.design import design_profile

    return design_profile(f"{profile.name} (noiseless pass)", values={"n_levels": int(_num(profile, "n_levels"))})


@dataclass(frozen=True)
class PluggableTransmitter:
    """The transmitter's settings the design's rules give (module notes; :func:`pam4_pluggable_transmitter`).

    Attributes
    ----------
    corner : str
    ffe_taps : tuple of float
        c(-3) to c(1).
    ffe_zero_forced : tuple of float
        The zero-forced taps before Table 163-11's ranges clipped them (sum of magnitudes 1).
    gain : float
        The driver's gain, V/V.
    full_swing_v : float
        The driver's linear output at the outer level, where its compression has the profile's THD.
    levels : tuple of float
        The level table, normalized to the peak.
    dc_transfer : float
        The section's DC transfer from the driver's waveform to the junction (1 for a matched, lossless section: LinkElf's Thevenin
        waveform is the voltage into a matched load, half the open-circuit voltage).
    pulse_ui : numpy.ndarray
        The small-signal pulse at the driver's output one UI apart about its cursor (3 before, 8 after), over the cursor, with the
        FFE at its identity.
    equalized_ui : numpy.ndarray
        The same with the FFE.
    """

    corner: str
    ffe_taps: tuple
    ffe_zero_forced: tuple
    gain: float
    full_swing_v: float
    levels: tuple
    dc_transfer: float
    pulse_ui: np.ndarray = field(repr=False, compare=False)
    equalized_ui: np.ndarray = field(repr=False, compare=False)


def _ui_samples(pulse: np.ndarray, m: int, pre: int = 3, post: int = 8) -> tuple[np.ndarray, int, float]:
    """The pulse one UI apart through its peak: (samples from ``pre`` before to ``post`` after, the peak's index, the peak)."""
    k = int(np.argmax(np.abs(pulse)))
    h = pulse[k % m::m]
    cur = k // m
    take = np.array([h[cur + j] if 0 <= cur + j < h.size else 0.0 for j in range(-pre, post + 1)])
    return take, cur, float(h[cur])


def _clip_ffe(c: np.ndarray, ranges) -> np.ndarray:
    for _ in range(3):
        c = np.array([min(max(x, lo), hi) for x, (lo, hi) in zip(c, ranges)])
        c = c / np.sum(np.abs(c))
    return c


def pam4_pluggable_transmitter(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None,
                               ffe_taps=None) -> PluggableTransmitter:
    """The transmitter's settings from the design's rules (module notes): the Tx FFE zero-forced at the driver's output and clipped to
    Table 163-11, the driver's gain for the profile's swing, the compression's full swing and the level table through the chain.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`.
    corner : {"nominal", "cold", "hot"}, default "nominal"
        The EML's temperature corner (:data:`~linkelf.profiles.pam4_pluggable.CORNERS`): its bias, curve, junction and swing.
    samples_per_ui : int, optional
        The grid; default the profile's ``M``.
    ffe_taps : sequence of float, optional
        Five taps to use in place of the zero-forced ones.

    Returns
    -------
    PluggableTransmitter

    Examples
    --------
    >>> t = pam4_pluggable_transmitter()
    >>> np.round(t.ffe_taps, 3).tolist(), round(t.gain, 3), np.round(t.levels, 4).tolist()
    ([-0.0, 0.003, -0.045, 0.754, -0.198], 1.815, [-1.0, -0.2817, 0.2839, 1.0])
    """
    p = _profile(profile)
    tb = _timebase(p, samples_per_ui)
    m = tb.samples_per_ui
    c = _corner(p, corner)
    identity = (0.0, 0.0, 0.0, 1.0, 0.0)
    raw = _pulse(Link.chain(*_tx_blocks(p, tb, corner=corner, ffe=identity, levels=None, gain=1.0, full_swing_v=None, jitter_ui=0.0)),
                 p, "driver")
    pulse_ui, cur, peak = _ui_samples(raw, m)
    if ffe_taps is None:
        k = int(np.argmax(np.abs(raw)))
        h = raw[k % m::m]
        zf = np.real(zf_ffe(h, k // m, 3, 1).taps)
        zf = zf / np.sum(np.abs(zf))
        taps = _clip_ffe(zf, tx_ffe_ranges())
    else:
        taps = np.asarray(ffe_taps, dtype=float)
        if taps.size != 5:
            raise ValueError(f"the host's Tx FFE has five taps, c(-3) to c(1), not {taps.size}")
        zf = taps
    eq = _pulse(Link.chain(*_tx_blocks(p, tb, corner=corner, ffe=taps, levels=None, gain=1.0, full_swing_v=None, jitter_ui=0.0)),
                p, "driver")
    eq_ui, _, eq_peak = _ui_samples(eq, m)
    # the section's DC transfer from the driver's waveform to the junction
    mod = _module_section(p)
    ea = _eml(p, tb, corner).input_port
    dc = float(abs(network_section(mod, TxPort("driver_out", r_ohm=_num(p, "driver_source_ohm")), ea, np.array([0.0, 1e6])).h[0]
                   * ea.response(np.array([0.0]))[0]))
    u = _tanh_u(_num(p, "driver_thd"))
    y_peak = 0.5 * c["swing_vpp"] / dc                                  # the compressed peak at the driver's output
    full = y_peak * u / math.tanh(u)                                    # its linear peak, the compression's full swing
    gain = full / (_num(p, "host_amplitude_v") * eq_peak)
    limit = tanh_limit_from_thd(1.0, full, _num(p, "driver_thd"))
    curve, bias = _eml(p, tb, corner).curve, c["bias_v"]
    power = lambda y: electro_absorption_transmission(bias + dc * np.asarray(y, dtype=float), curve, chirp_alpha=0.0).real ** 2  # noqa: E731
    table = levels_from_curve([lambda x: full * np.asarray(x, dtype=float), lambda x: limit * np.tanh(x / limit), power],
                              int(_num(p, "n_levels")), -1.0, 1.0)
    return PluggableTransmitter(corner, tuple(float(x) for x in taps), tuple(float(x) for x in zf), float(gain), float(full),
                                tuple(float(x) for x in table), dc, pulse_ui / peak, eq_ui / eq_peak)


def _tanh_u(thd: float) -> float:
    """The argument u = g A / L at which a tanh's THD is ``thd`` (:func:`~linkelf.core.operators.transfer_curves.tanh_limit_from_thd`)."""
    return 1.0 / tanh_limit_from_thd(1.0, 1.0, float(thd))


def pam4_pluggable_tx_link(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None,
                           transmitter: PluggableTransmitter | None = None, level_table: bool = True, tx_jitter: bool = True) -> Link:
    """The pluggable's transmitter, from the host's SerDes to the EML's light (module notes), at the design's settings.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`.
    corner : {"nominal", "cold", "hot"}, default "nominal"
    samples_per_ui : int, optional
        Default the profile's ``M``; a TDECQ run takes ``tdecq_samples_per_ui`` (:func:`run_pam4_pluggable_tdecq`).
    transmitter : PluggableTransmitter, optional
        The settings; default :func:`pam4_pluggable_transmitter` of the profile, corner and grid.
    level_table : bool, default True
        False: equally spaced levels (the driver's compression and the curve's squeeze left as they are).
    tx_jitter : bool, default True
        False: no transmitter jitter (so no jittered hold and no delay).

    Returns
    -------
    Link
        Blocks ``tx``, ``serdes_out``, ``host_tx_pkg``, ``host_tx_board``, ``host_tx_conn_l``, ``host_tx_conn_c``, ``driver_in``,
        ``driver``, ``module_bond``, ``module_pkg``, ``eml``.

    Examples
    --------
    >>> link = pam4_pluggable_tx_link()
    >>> link.through[0], link.through[-1], link.blocks["driver"].response, link.blocks["eml"].bias_v
    ('tx', 'eml', 'bessel-thomson', -1.45)
    """
    p = _profile(profile)
    tb = _timebase(p, samples_per_ui)
    t = pam4_pluggable_transmitter(p, corner=corner, samples_per_ui=tb.samples_per_ui) if transmitter is None else transmitter
    return Link.chain(*_tx_blocks(p, tb, corner=corner, ffe=t.ffe_taps, levels=t.levels if level_table else None, gain=t.gain,
                                  full_swing_v=t.full_swing_v, jitter_ui=_num(p, "tx_jitter_rj_ui") if tx_jitter else 0.0,
                                  dd_ui=_num(p, "tx_jitter_dd_ui") if tx_jitter else 0.0))


def _rx_blocks(p: Profile, tb: TimeBase) -> list:
    g = _numbers_of(p, "g_DC")
    f_b = _num(p, "f_b") * 1e9
    lam = _num(p, "eml_wavelength_nm")
    return [SingleModeFiber("fiber", tb, length_m=_num(p, "fiber_length_m"), attenuation_db_per_km=_num(p, "fiber_attenuation_db_per_km"),
                            zero_dispersion_wavelength_nm=_num(p, "fiber_zero_dispersion_wavelength_nm"), wavelength_nm=lam),
            Photodetector("pd", tb, responsivity_a_per_w=_num(p, "pd_responsivity_a_per_w"), bandwidth_hz=_num(p, "pd_bandwidth_hz"),
                          dark_current_a=_num(p, "pd_dark_current_a"), shot_noise=True),
            TxPort("pd_out", r_ohm=_num(p, "pd_port_r_ohm"), c_f=_num(p, "pd_port_c_f"), kind="norton"), series_l("pd_bond", _num(p, "pd_bond_l_h")),
            Tia("tia", tb, z_t_ohm=_num(p, "tia_z_t_ohm"), bandwidth_hz=_num(p, "tia_bandwidth_hz"), noise_a_per_rthz=_num(p, "tia_noise_a_per_rthz"),
                input_port=RxPort("tia_in", r_ohm=_num(p, "tia_port_ohm"), sense="current")),
            TxPort("tia_out", r_ohm=_num(p, "tia_port_ohm")), *_host_channel(p, "host_rx", back=True),
            RxPort("serdes_in", r_ohm=_num(p, "host_port_ohm")),
            SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _AC_LOAD_OHM * _num(p, "ac_corner_hz")), _AC_LOAD_OHM), tb),
            Ctle("ctle", tb, CtleStage(np.full(g.size, _num(p, "f_z") * 1e9), np.full(g.size, _num(p, "f_p1") * 1e9),
                                       np.full(g.size, _num(p, "f_p2") * 1e9), g), index=int(np.argmin(np.abs(g + 6.0))))]


def _settle_ui(p: Profile) -> int:
    tau = 1.0 / (2 * math.pi * _num(p, "ac_corner_hz"))
    return max(_SETTLE_MIN_UI, int(math.ceil(8 * tau * _num(p, "f_b") * 1e9)))


def _sampling_phase(pulse: np.ndarray, m: int, n_taps: int) -> float:
    """The sample of the pulse a DFE of ``n_taps`` reads best: from half a UI before its peak to a UI after it, the one whose cursor
    over every precursor's and every postcursor's beyond the DFE's reach (their magnitudes summed, the peak distortion's eye) is
    largest; the precursors and the far postcursors to 32 UI either side. The receiver with no FFE taps (module notes)."""
    k = int(np.argmax(pulse))
    best, out = -np.inf, float(k)
    for c in range(max(k - m // 2, 32 * m), min(k + m, pulse.size - 32 * m) + 1):
        h = pulse[c - 32 * m: c + 32 * m + 1: m]
        eye = h[32] - np.sum(np.abs(h[:32])) - np.sum(np.abs(h[33 + n_taps:]))
        if eye > best:
            best, out = eye, float(c)
    return out


def _counts(p: Profile) -> tuple[int, int, int]:
    """The receiver's numbers of taps: the FFE's pre-cursor and post-cursor taps and the DFE's (``ffe_pre_tap_len``,
    ``ffe_post_tap_len``, ``N_b``)."""
    pre, post, n_b = (int(_num(p, n)) for n in ("ffe_pre_tap_len", "ffe_post_tap_len", "N_b"))
    if min(pre, post, n_b) < 0:
        raise ProfileConflict(f"{p.name}: the receiver's numbers of taps are not negative: {pre}, {post}, {n_b}")
    return pre, post, n_b


def _adc_values(p: Profile) -> tuple[float | None, float]:
    """The host receiver ADC's bits ``N_qb`` (its effective number of bits; None for 0: no ADC) and its clipping probability
    ``P_qc``."""
    n_qb, p_qc = _num(p, "N_qb"), _num(p, "P_qc")
    if n_qb < 0:
        raise ProfileConflict(f"{p.name}: N_qb is not negative: {n_qb:g}")
    if n_qb and not 0 < p_qc < 1:
        raise ProfileConflict(f"{p.name}: P_qc is a probability between 0 and 1, not {p_qc:g}")
    return (None if n_qb == 0 else n_qb), p_qc


def _adc_at(adc: AdcQuantizer, per_level: np.ndarray, c: int, m: int, n_levels: int, sigma_v: float, p_qc: float) -> AdcQuantizer:
    """The ADC with its full scale at sample ``c`` of the pulse: the clip level at which the link's signal there, the
    pulse at the ADC one UI apart at that phase per unit of normalized level, with the Gaussian noise ``sigma_v`` beside it, exceeds
    with probability ``p_qc`` on each side (:func:`~linkelf.core.analysis.clipping.adc_clip_level`, its slow method)."""
    from linkelf.core.analysis.clipping import adc_clip_level

    clip = adc_clip_level(per_level[c % m::m], n_levels, method="slow", p_qc=p_qc, sigma_noise_v=sigma_v)
    return dataclasses.replace(adc, full_scale_v=float(clip.clip_v))


def _autocorr(x: np.ndarray, n_lags: int) -> np.ndarray:
    """A sequence's autocorrelation at lags 0 to ``n_lags`` - 1, its mean taken out (the biased estimate, a valid autocorrelation)."""
    x = np.asarray(x, dtype=float) - float(np.mean(x))
    return np.array([float(x[: x.size - j] @ x[j:]) / x.size for j in range(int(n_lags))])


def _noise_at_sampler(conf: ConfiguredLink, p: Profile, pulse: np.ndarray) -> tuple[np.ndarray, np.ndarray, int, np.ndarray]:
    """What a linear receiver sees at the sampler beside the small-signal pulse (module notes), on the sample grid from the
    transmitter's start: the random noise, two time-domain runs of ``conf`` on the same random symbols with their noise drawn from
    independent seeds, their difference over sqrt(2); and the distortion, a noiseless run of the same symbols (every block quiet)
    less the linear pulse that best fits it (:func:`~linkelf.core.signal.dsp.adapt.linear_fit_pulse`) from :data:`_FIT_PRE_UI`
    before the small-signal pulse's peak (``pulse``, :func:`_pulse` at the sampler) to :data:`_FIT_POST_UI` after it, per sampling
    phase, the fit's UIs (rows) by the phases (columns); and the noiseless run's mean square slope at each sampling phase, in V^2 per
    UI^2 (a central difference), which the sampler's own jitter turns into noise. All after the AC coupling has settled; the runs record
    the sampler's input, so the sampler's jitter is in none of them. Returns ``(noise, distortion, the noise's first sample after the
    settling, the slope's mean square per phase)``."""
    from linkelf.blocks.base import Probe
    from linkelf.core.signal.dsp.adapt import linear_fit_pulse
    from linkelf.core.operators.distributions import pam_levels
    from linkelf.engines.timedomain import TimeDomainEngine

    link = conf.link
    m = link.blocks["tx"].timebase.samples_per_ui
    n = int(_num(p, "n_levels"))
    settle = _settle_ui(p)
    total = settle + _NOISE_READ_UI
    symbols = np.random.default_rng(_NOISE_SEEDS[0]).integers(0, n, total)
    probe = (Probe("sampler", point="in", kind="waveform"),)

    def wave(c, seed):
        r = TimeDomainEngine().run(c, Stimulus("symbols", symbols=symbols), total, record=probe, seed=seed, skip_ui=0)
        first, y = r.values["inputs"]["sampler"]
        return np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)][: total * m]

    noise = (wave(conf, _NOISE_SEEDS[1]) - wave(conf, _NOISE_SEEDS[2])) / math.sqrt(2.0)
    quiet = dataclasses.replace(link, blocks={name: b.quiet() for name, b in link.blocks.items()}, aggressors=list(link.aggressors),
                                routes=list(link.routes))
    clean = wave(configure(quiet, _noiseless_profile(p)), 0)
    delay_ui = int(np.argmax(pulse)) // m - _PULSE_K0                   # the link's delay to the pulse's peak, whole UIs
    n_p, d_p = _FIT_PRE_UI + 1 + _FIT_POST_UI, _FIT_PRE_UI
    x = np.asarray(pam_levels(n), dtype=float)[symbols[settle: total - delay_ui]]
    target = clean[(settle + delay_ui) * m: total * m]
    fit = linear_fit_pulse(target, x, m, n_p, d_p).pulse.reshape(n_p, m)
    first, stop = n_p - 1 - d_p, x.size - d_p                          # the UIs whose symbols the fit knows, as it takes them
    design = x[np.arange(first, stop)[:, None] + d_p - np.arange(n_p)]
    distortion = target.reshape(-1, m)[first:stop] - design @ fit
    settled = clean[settle * m: total * m]
    slope = (settled[2:] - settled[:-2]) * (m / 2.0)                    # V per UI at samples 1 .. n - 2 of the settled run
    slope_ms = np.array([float(np.mean(slope[(j - 1) % m::m] ** 2)) for j in range(m)])
    return noise, distortion, settle * m, slope_ms


def _solve_at(h: np.ndarray, pre: int, post: int, n_b: int, n_levels: int, noise_autocorr_v2: np.ndarray) -> tuple:
    """The Rx FFE (``pre`` + 1 + ``post`` taps, its cursor tap ``pre``) and the DFE (``n_b`` taps) solved together by minimum
    mean-square error (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`, unit gain on the cursor) for the UI-spaced pulse ``h``,
    per unit of normalized level, its cursor at index :data:`_SOLVE_PRE_UI`, and the noise at the FFE's input as its autocorrelation
    at UI lags; and the error the solved taps leave (:func:`~linkelf.core.signal.dsp.taps.mmse_error`, RMS, over the cursor).
    Returns ``(ffe, dfe, error)``."""
    from linkelf.core.signal.dsp.adapt import solve_taps
    from linkelf.core.signal.dsp.taps import mmse_error, mmse_system, pam_symbol_power

    n_ffe = int(pre) + 1 + int(post)
    level = float(h[_SOLVE_PRE_UI])
    rn = np.asarray(noise_autocorr_v2, dtype=float)[:n_ffe]
    s = solve_taps(h, _SOLVE_PRE_UI, n_ffe, int(pre), int(n_b), level, int(n_levels), noise_autocorr_v2=rn)
    power = pam_symbol_power(int(n_levels))
    system = mmse_system(h, rn, _SOLVE_PRE_UI + int(pre), int(n_b), np.arange(n_ffe), power)
    return s.ffe, s.dfe, float(mmse_error(*system, s.ffe / level, s.dfe, power)) / math.sqrt(power)


def _receiver(conf: ConfiguredLink, p: Profile, *, distortion: bool = True) -> dict:
    """The sampler's phase, the Rx FFE's and the DFE's taps and the DFE's levels for the configured link as it stands (module notes).

    With FFE taps (the profile's ``ffe_pre_tap_len`` + 1 + ``ffe_post_tap_len`` above 1): at each sample of the link's small-signal
    pulse at the sampler from half a UI before its peak to half a UI after it, the FFE and the DFE solved together by minimum
    mean-square error (:func:`_solve_at`) for the pulse there and the noise there, the random noise and the distortion of
    :func:`_noise_at_sampler` at that phase as their autocorrelation at UI lags (``distortion=False``: the random noise alone, the
    study's comparison); the phase whose solved taps leave the least error is kept. With none, the receiver: the
    sample a DFE reads best (:func:`_sampling_phase`) and its taps the post-cursors there over the cursor. The pulse is taken with
    the transmitter quiet, so the phase is moved by the configured transmitter's delay (its jittered hold). The DFE's levels are each
    level's mean at the FFE's output in a noiseless pass at those settings."""
    from linkelf.engines.timedomain import TimeDomainEngine

    link = conf.link
    tx = link.blocks["tx"]
    m, n = tx.timebase.samples_per_ui, int(_num(p, "n_levels"))
    delay = int(tx.delay_samples)
    pre, post, n_b = _counts(p)
    n_ffe = pre + 1 + post
    adc = link.blocks.get("adc")
    adc_on = isinstance(adc, AdcQuantizer) and adc.n_bits is not None
    _, p_qc = _adc_values(p)
    rj = float(link.blocks["sampler"].jitter_rj_ui)
    pulse = _pulse(link, p, "sampler", n_ui=_PULSE_UI, k0=_PULSE_K0)
    per_level = pulse * float(tx.amplitude_v)                           # per unit of normalized level, the outer level 1
    k = int(np.argmax(pulse))
    if n_ffe > 1 or adc_on:
        noise, residue, start, slope_ms = _noise_at_sampler(conf, p, pulse)

    def beside(c):                                       # what the solve takes beside the pulse at sample c: its autocorrelation
        rn = _autocorr(noise[start + (c + delay) % m::m], n_ffe)
        if distortion:
            rn = rn + _autocorr(residue[:, c % m], n_ffe)
        rn = rn.copy()
        rn[0] += rj ** 2 * slope_ms[c % m]               # the sampler's random jitter at first order, white at the FFE's input
        if not adc_on:
            return rn, None
        sigma = math.sqrt(float(np.var(noise[start + (c + delay) % m::m])) + float(np.var(residue[:, c % m]))
                          + rj ** 2 * float(slope_ms[c % m]))
        at = _adc_at(adc, per_level, c, m, n, sigma, p_qc)
        rn[0] += at.adc.lsb_v ** 2 / 12                  # the ADC's quantization noise, white at the FFE's input
        return rn, at

    if n_ffe == 1:
        c = int(_sampling_phase(pulse, m, n_b))
        h = pulse[c + m * np.arange(n_b + 1)]
        ffe, dfe = np.ones(1), h[1:] / h[0]
        at = beside(c)[1] if adc_on else None
    else:
        if k - _SOLVE_PRE_UI * m - m // 2 < 0 or k + m // 2 + _SOLVE_POST_UI * m >= pulse.size:
            raise ValueError(f"the small-signal pulse's record ({pulse.size} samples) does not hold the solve's span about its peak")
        best = None
        for c in range(k - m // 2, k + m // 2):
            rn, at = beside(c)
            ffe, dfe, error = _solve_at(per_level[c - _SOLVE_PRE_UI * m: c + _SOLVE_POST_UI * m + 1: m], pre, post, n_b, n, rn)
            if best is None or error < best[0]:
                best = (error, c, ffe, dfe, at)
        _, c, ffe, dfe, at = best
    phase = float(c - _PULSE_K0 * m)                     # counted from the transmitter's start, as the sampler counts it
    ffe_taps, dfe_taps = tuple(float(x) for x in ffe), tuple(float(x) for x in dfe)
    settings = {"sampler.phase_samples": phase + float(delay), "ffe.taps": ffe_taps, "ffe.cursor": pre if n_ffe > 1 else 0,
                "dfe.taps": dfe_taps}
    if adc_on:
        settings["adc.full_scale_v"] = float(at.full_scale_v)
    quiet = link.with_settings({**settings, "sampler.phase_samples": phase})
    quiet = dataclasses.replace(quiet, blocks={name: b.quiet() for name, b in quiet.blocks.items()}, aggressors=list(quiet.aggressors),
                                routes=list(quiet.routes))
    r = TimeDomainEngine().run(configure(quiet, _noiseless_profile(p)), Stimulus("random"), _LEVEL_PASS_UI, record=("ffe",), seed=7,
                               skip_ui=0)
    first, y = r.values["outputs"]["ffe"]
    y = np.asarray(y, dtype=float)
    sym = np.asarray(r.values["symbols"])
    # the sampler's phase counts from the transmitter's start and holds the pulse's delay: its sample of UI k is symbol k's, and the
    # FFE's output of UI k is symbol k - cursor's
    lag = int(settings["ffe.cursor"])
    k_ui = np.arange(max(int(first), _LEVEL_PASS_UI - _LEVEL_READ_UI), min(int(first) + y.size, sym.size + lag))
    levels = sym[k_ui - lag]
    settings["dfe.levels_v"] = np.array([np.mean(y[k_ui[levels == j] - int(first)]) for j in range(n)])
    settings["pulse"] = pulse
    return settings


def pam4_pluggable_link(profile: Profile | None = None, *, corner: str = "nominal", transmitter: PluggableTransmitter | None = None,
                        tx_jitter: bool = True, laser_noise: bool = True, ctle_index: int | None = None) -> Link:
    """The pluggable end to end (module notes): its transmitter, 2 km of fiber, the module's receiver and the host's.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`.
    corner : {"nominal", "cold", "hot"}, default "nominal"
    transmitter : PluggableTransmitter, optional
        Default :func:`pam4_pluggable_transmitter` of the profile and corner.
    tx_jitter : bool, default True
        False: no transmitter jitter, so no jittered hold and no delay.
    laser_noise : bool, default True
        False: the EML's laser with no RIN and no phase noise (its quiet twin), which the statistical engine's pattern path takes in
        seconds where with them it takes minutes on this link (module notes).
    ctle_index : int, optional
        The CTLE's setting, an index into the profile's ``g_DC``; default the one nearest 4.36 dB of peaking (g_DC -6 dB).

    Returns
    -------
    Link
        The transmitter's blocks (:func:`pam4_pluggable_tx_link`, its DAC in ``tx``), then ``fiber``, ``pd``, ``pd_out``,
        ``pd_bond``, ``tia``, ``tia_out``, the host's channel back, ``serdes_in``, ``ac``, ``ctle``, ``sampler`` (the profile's
        ``rx_clock_rj_ui`` its random jitter), ``adc`` (an :class:`~linkelf.blocks.receiver.AdcQuantizer` of ``N_qb`` bits, a
        through with 0), ``ffe`` (a
        :class:`~linkelf.blocks.receiver.SymbolFFE` of the profile's ``ffe_pre_tap_len`` + 1 + ``ffe_post_tap_len`` taps, its cursor
        tap ``ffe_pre_tap_len``) and ``dfe`` (``N_b`` taps): the sampler's phase, the FFE's and the DFE's taps solved together by
        minimum mean-square error for the link's small-signal pulse and the noise at the sampler, with the transmitter's delay, the
        ADC's full scale from its clip rule, and the DFE's levels the noiseless means after the FFE (module notes). Configure it
        with :func:`pam4_pluggable_configure`, which places the TIA's noise.

    Examples
    --------
    >>> link = pam4_pluggable_link()
    >>> link.through[-5:], link.blocks["ffe"].taps.size, link.blocks["ffe"].cursor, len(link.blocks["dfe"].taps)
    (('ctle', 'sampler', 'adc', 'ffe', 'dfe'), 14, 3, 2)
    >>> link.blocks["adc"].n_bits, link.blocks["sampler"].jitter_rj_ui, link.blocks["tx"].dac.n_bits
    (5.0, 0.01, 6.0)
    """
    p = _profile(profile)
    tb = _timebase(p)
    tx = pam4_pluggable_tx_link(p, corner=corner, transmitter=transmitter, tx_jitter=tx_jitter)
    rx = _rx_blocks(p, tb)
    if ctle_index is not None:
        rx[-1] = rx[-1].with_settings(index=int(ctle_index))
    n = int(_num(p, "n_levels"))
    blocks = [tx.blocks[b] for b in tx.through]
    if not laser_noise:
        blocks[-1] = blocks[-1].quiet()
    pre, post, n_b = _counts(p)
    n_ffe = pre + 1 + post
    n_qb, _ = _adc_values(p)
    link = Link.chain(*blocks, *rx, Sampler("sampler", tb, phase_samples=0.0, jitter_rj_ui=_num(p, "rx_clock_rj_ui")),
                      AdcQuantizer("adc", tb, n_qb, full_scale_v=None if n_qb is None else _ADC_START_FULL_SCALE_V),
                      SymbolFFE("ffe", np.eye(n_ffe)[pre if n_ffe > 1 else 0], tb, cursor=pre if n_ffe > 1 else 0),
                      DecisionFeedback("dfe", np.linspace(-1.0, 1.0, n), tb, taps=(0.0,) * n_b))
    s = _receiver(configure(link, p), p)
    return link.with_settings({k: v for k, v in s.items() if k != "pulse"})


# ------------------------------------------------------------------ the calibration's static steps

def pam4_pluggable_calibration(profile: Profile | None = None, *, corner: str = "nominal",
                               transmitter: PluggableTransmitter | None = None) -> dict:
    """The design's static calibration figures, each beside the literature's target (the steps that need no run of a pattern):

    - ``static_curve``: the curve alone at the bias, four equal steps over the swing at the junction: ``outer_er_db`` (5.8 dB),
      ``rlm`` (Annex 120D's R_LM, 0.906) and ``inflection_v``, where the curve's linear power is steepest (-1.45 V);
    - ``electrode``: the junction's response to the driver's waveform with no bond wire or package, ``junction_3db_hz`` (48 GHz at
      100 fF, 53 GHz at 90 fF), ``dc_transfer`` (1: the junction sees the driver's matched-load waveform, half its open-circuit
      voltage), and ``with_section_3db_hz``, with the module's bond wire and package;
    - ``levels``: the static chain's R_LM with equal drive through the driver's compression and the curve (``rlm_without_table``,
      0.76 to 0.83) and with the level table (``rlm_with_table``, 0.95 or more), and the table's junction levels in thirds of the
      swing (0, 1.043, 1.956, 3 for the curve alone);
    - ``power``: the launch's static ``oma_outer_dbm`` (+2.0 dBm) and ``average_dbm`` (+1.3 dBm) after the insertion loss, and the facet
      OMA before it (5.3 to 8.6 dBm).

    Parameters
    ----------
    profile : Profile, optional
    corner : {"nominal", "cold", "hot"}, default "nominal"
    transmitter : PluggableTransmitter, optional
        Default :func:`pam4_pluggable_transmitter`.

    Returns
    -------
    dict

    Examples
    --------
    >>> c = pam4_pluggable_calibration()
    >>> round(c["static_curve"]["outer_er_db"], 2), round(c["static_curve"]["rlm"], 3), round(c["static_curve"]["inflection_v"], 2)
    (5.8, 0.906, -1.45)
    """
    p = _profile(profile)
    tb = _timebase(p)
    c = _corner(p, corner)
    t = pam4_pluggable_transmitter(p, corner=corner) if transmitter is None else transmitter
    eml = _eml(p, tb, corner)
    power = lambda v: np.abs(eml.transmission(np.asarray(v, dtype=float))) ** 2 / 10 ** (-eml.insertion_loss_db / 10)  # noqa: E731
    half = 0.5 * c["swing_vpp"]
    equal = half * np.linspace(-1.0, 1.0, 4)
    pw = power(equal)
    grid = np.linspace(-1.2, 1.2, 24001)
    inflection = c["bias_v"] + grid[np.argmax(np.gradient(power(grid), grid))]
    f = np.linspace(0.0, 100e9, 10001)
    ea = eml.input_port
    src = TxPort("driver_out", r_ohm=_num(p, "driver_source_ohm"))
    alone = np.abs(network_section([], src, ea, f).h * ea.response(f))
    with_section = np.abs(network_section(_module_section(p), src, ea, f).h * ea.response(f))
    f3 = lambda h: float(f[np.flatnonzero(20 * np.log10(h / h[0]) <= -3.0)[0]])          # noqa: E731
    limit = tanh_limit_from_thd(1.0, t.full_swing_v, _num(p, "driver_thd"))
    chain = lambda x: power(t.dc_transfer * limit * np.tanh(t.full_swing_v * np.asarray(x, dtype=float) / limit))   # noqa: E731
    junction = t.dc_transfer * limit * np.tanh(t.full_swing_v * np.asarray(t.levels) / limit)
    laser_w = 10 ** (_num(p, "eml_power_dbm") / 10) * 1e-3
    il = 10 ** (-_num(p, "eml_insertion_loss_db") / 10)
    launch = laser_w * il * chain(np.asarray(t.levels))
    return {"corner": corner,
            "static_curve": {"outer_er_db": float(10 * np.log10(pw[3] / pw[0])), "rlm": linearity(pw).rlm, "inflection_v": float(inflection),
                             "swing_vpp": c["swing_vpp"], "bias_v": c["bias_v"]},
            "electrode": {"junction_3db_hz": f3(alone), "dc_transfer": float(alone[0]), "with_section_3db_hz": f3(with_section)},
            "levels": {"rlm_without_table": linearity(chain(np.linspace(-1.0, 1.0, 4))).rlm, "rlm_with_table": linearity(chain(np.asarray(t.levels))).rlm,
                       "junction_levels_thirds": tuple(float(x) for x in 1.5 * (junction / half + 1.0))},
            "power": {"oma_outer_dbm": float(10 * np.log10((launch[3] - launch[0]) * 1e3)), "average_dbm": float(10 * np.log10(launch.mean() * 1e3)),
                      "facet_oma_dbm": float(10 * np.log10((launch[3] - launch[0]) / il * 1e3))}}


# ------------------------------------------------------------------ the run against the target

def _ctle_indices(conf: ConfiguredLink, p: Profile) -> list[int]:
    g = _numbers_of(p, "g_DC")
    lo, hi = p.limits.get("g_DC", (-np.inf, np.inf))
    keep = [i for i, x in enumerate(g) if lo - 1e-9 <= x <= hi + 1e-9]
    if not keep:
        raise ProfileConflict(f"{p.name}: no CTLE DC gain of {g.tolist()} lies within the limits ({lo:g}, {hi:g})")
    return keep


def _for_search(conf: ConfiguredLink) -> ConfiguredLink:
    """The configured link with its transmitter's jitter and its laser's noise off (a search's), no other change."""
    blocks = dict(conf.link.blocks)
    blocks["tx"] = dataclasses.replace(blocks["tx"], jitter_rj_ui=0.0, jitter_dd_ui=0.0)
    blocks["eml"] = blocks["eml"].quiet()
    return dataclasses.replace(conf, link=dataclasses.replace(conf.link, blocks=blocks, aggressors=list(conf.link.aggressors),
                                                              routes=list(conf.link.routes)))


def _ranked(rows: list) -> dict:
    """The search's pick among its rows (``ctle_index``, ``ber``, ``margin_db``): the highest slicer margin (at 1e-4), a tie going
    to the lower bit error ratio. Far below the target the error ratios of near-equal gains differ by the random
    pass's own spread, while the margins, read at the walk's detector error ratio, are smooth across the gains.

    Examples
    --------
    >>> _ranked([{"ctle_index": 1, "ber": 7e-17, "margin_db": 5.379}, {"ctle_index": 2, "ber": 3e-17, "margin_db": 5.378}])["ctle_index"]
    1
    >>> _ranked([{"ctle_index": 1, "ber": 7e-17, "margin_db": 5.0}, {"ctle_index": 2, "ber": 3e-17, "margin_db": 5.0}])["ctle_index"]
    2
    """
    return max(rows, key=lambda r: (r["margin_db"], -r["ber"]))


def _search(conf: ConfiguredLink, p: Profile, indices) -> tuple[dict, dict]:
    import time

    from linkelf.engines.statistical.engine import StatisticalEngine
    from linkelf.system.run import _run_link

    t0 = time.perf_counter()
    quiet = _for_search(conf)
    g = _numbers_of(p, "g_DC")
    rows, solved = [], {}
    for i in indices:
        s = _receiver(at_settings(quiet, {"ctle.index": int(i)}), p)
        s.pop("pulse")
        at = at_settings(quiet, {"ctle.index": int(i), **s})
        r = _run_link(at, StatisticalEngine())
        ber = float(r.values["ber"])
        rows.append({"ctle_index": int(i), "ctle_db": float(g[i]), "ber": ber, "margin_db": float(np.min(r.values["margin_db"]))})
        solved[int(i)] = s
    i = _ranked(rows)["ctle_index"]                     # the highest margin
    s = solved[i]
    tx, eml = conf.link.blocks["tx"], conf.link.blocks["eml"]
    own = not (tx.jitter_rj_ui == 0 and tx.jitter_dd_ui == 0 and eml.rin_db_per_hz is None and eml.linewidth_hz == 0)
    if own:                                    # the design point: the receiver solved again for the link's own noise (module notes)
        s = _receiver(at_settings(conf, {"ctle.index": i}), p)
        s.pop("pulse")
    settings = {"ctle.index": i, **s}
    return settings, {"candidates": rows, "ctle_index": i, "ctle_db": float(g[i]), "solved_at": "the link's own model" if own else
                      "the search's model", "seconds": time.perf_counter() - t0}


def _received_power(conf: ConfiguredLink, p: Profile) -> dict:
    """The light at the photodiode from the launch and the losses (module notes, "The figures"): the launch's static levels, the
    transmitter's level table through the driver's compression at its full swing (its limit times the argument at which a tanh has
    the profile's ``driver_thd``), the DC transfer of the section between the driver and the EML, and the EML's curve at its bias
    with its insertion loss and its laser's power (:func:`pam4_pluggable_calibration`'s ``power``); less the loss on the path from
    the EML to the photodiode, each fiber's attenuation times its length and each optical attenuator's loss. Powers in W, levels
    lowest first; OMA the outer one, the highest level less the lowest."""
    from linkelf.blocks import OpticalAttenuator

    link = conf.link
    b, names = link.blocks, list(link.through)
    tx, drv, eml = b["tx"], b["driver"], b["eml"]
    ea = eml.input_port
    section = [b[n] for n in names[names.index("driver") + 1: names.index("eml")]]
    dc = float(abs(network_section(section, drv.output_port, ea, np.array([0.0, 1e6])).h[0] * ea.response(np.array([0.0]))[0]))
    full = float(drv.transfer_curve.curve.limit) * _tanh_u(_num(p, "driver_thd"))
    drive = dc * drv.transfer_curve.output(full * np.asarray(tx.level_table, dtype=float))
    launch = 10 ** (float(eml.power_dbm) / 10) * 1e-3 * np.abs(eml.transmission(drive)) ** 2
    loss = 0.0
    for n in names[names.index("eml") + 1: names.index("pd")]:
        if isinstance(b[n], SingleModeFiber):
            loss += float(b[n].attenuation_db_per_km) * float(b[n].length_m) / 1000.0
        elif isinstance(b[n], OpticalAttenuator):
            loss += float(b[n].loss_db)
    rx = launch * 10.0 ** (-loss / 10.0)
    dbm = lambda w: float(10 * np.log10(w * 1e3))                          # noqa: E731
    return {"launch_w": launch, "launch_oma_dbm": dbm(launch[-1] - launch[0]), "launch_avg_dbm": dbm(launch.mean()),
            "extinction_ratio_db": float(10 * np.log10(launch[-1] / launch[0])), "loss_db": float(loss), "rx_w": rx,
            "rx_oma_dbm": dbm(rx[-1] - rx[0]), "rx_avg_dbm": dbm(rx.mean())}


def _at_loss(conf: ConfiguredLink, loss_db: float) -> ConfiguredLink:
    """The link with ``loss_db`` of optical loss more before its photodiode (module notes, "The figures"): the fiber's attenuation
    raised by the loss over its length, as the record's sweep raises it; where that would fall below 0 (a gain beyond the fiber's own
    loss) or the fiber has no length, the laser's power lowered by the loss instead. Either is one real scalar on the field, as an
    attenuator in front of the photodiode is: the fiber's dispersion does not change, nor the laser's relative noise."""
    fiber = conf.link.blocks["fiber"]
    km = float(fiber.length_m) / 1000.0
    if km > 0 and float(fiber.attenuation_db_per_km) + float(loss_db) / km >= 0:
        return at_settings(conf, {"fiber.attenuation_db_per_km": float(fiber.attenuation_db_per_km) + float(loss_db) / km})
    return at_settings(conf, {"eml.power_dbm": float(conf.link.blocks["eml"].power_dbm) - float(loss_db)})


def _ber_at_loss(conf: ConfiguredLink, p: Profile, ctle_index: int, loss_db: float, engine) -> float:
    """The statistical bit error ratio with ``loss_db`` of optical loss more (:func:`_at_loss`), the receiver solved again there
    (:func:`_receiver`: the sampler's phase, the ADC's full scale, the FFE's and the DFE's taps and the DFE's levels) at the CTLE
    index ``ctle_index``, as the record's sweep solves it."""
    from linkelf.system.run import _run_link

    c = at_settings(_at_loss(conf, loss_db), {"ctle.index": int(ctle_index)})
    s = _receiver(c, p)
    s.pop("pulse")
    return float(_run_link(at_settings(c, s), engine).values["ber"])




def _ber_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float) -> float:
    """The statistical bit error ratio with the received power moved by ``x_db`` (an extra loss of -``x_db`` before the photodiode,
    :func:`_at_loss`), the receiver solved again there at the run's CTLE (:func:`_ber_at_loss`): how the design's receiver follows a
    change of the received power, which :func:`~linkelf.system.link_analysis.optical_sensitivity` takes (module notes, "The
    figures")."""
    at = at_settings(conf, dict(settings))
    return _ber_at_loss(at, profile, int(at.link.blocks["ctle"].index), -float(x_db), engine)


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = 1_000_000, settle_ui: int | None = None, seed: int = 1):
    """Run the pluggable end to end in an engine and report against its target (module notes); the design's run of
    :func:`~linkelf.system.run.run_system`.

    ``settings`` None: the receiver's search finds them (module notes), over the CTLE settings of the profile's ``g_DC`` within its
    limits, whichever the engine. ``stimulus``: the time domain's pattern, default random symbols; ``n_symbols`` its counted
    symbols; ``settle_ui`` its symbols before the count, default eight of the AC coupling's time constants, at least 20,000.
    """
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.system.run import SystemResult, _run_link

    p = profile
    target = _num(p, "DER_0")
    search = {}
    if settings is None:
        settings, search = _search(conf, p, _ctle_indices(conf, p))
    at = at_settings(conf, dict(settings))
    if isinstance(engine, TimeDomainEngine):
        from linkelf.core.analysis.interference_tolerance import error_ratio_verdict
        from linkelf.core.analysis.measure import binomial_interval

        settle = _settle_ui(p) if settle_ui is None else int(settle_ui)
        r = engine.run(at, Stimulus("random") if stimulus is None else stimulus, int(n_symbols) + settle, seed=int(seed), skip_ui=settle)
        e = r.values["errors"]
        errors, n = int(e.bit_errors), int(e.n_bits)
        lo, hi = binomial_interval(errors, n, 0.99)
        verdict = error_ratio_verdict(errors, n, target, confidence=0.99)
        values = {"target": target, "bit_errors": errors, "n_bits": n, "ber": errors / n if n else math.nan, "interval": (lo, hi),
                  "error_ratio": verdict, "symbol_errors": int(e.symbol_errors), "n_symbols": int(e.n_symbols),
                  "power": _received_power(at, p)}
        return SystemResult(values, {}, r.provenance, settings=dict(settings), link=at, verdict=verdict.verdict, target=target,
                            search=dict(search))
    r = _run_link(at, engine)
    values = {**dict(r.values), "target": target, "power": _received_power(at, p)}
    ber = float(values["ber"])
    return SystemResult(values, dict(r.budget), r.provenance, settings=dict(settings), link=at, verdict="pass" if ber <= target else "fail",
                        target=target, search=dict(search))


def _build(profile: Profile, *, corner: str = "nominal", part: str = "link", tx_jitter: bool = True, laser_noise: bool = True,
           ctle_index: int | None = None, samples_per_ui: int | None = None, level_table: bool = True) -> Link:
    """The link of :data:`BUILDER`: the pluggable end to end (``part="link"``, :func:`pam4_pluggable_link`), or its transmitter for
    TDECQ (``part="transmitter"``, :func:`pam4_pluggable_tx_link`, on the profile's TDECQ grid ``tdecq_samples_per_ui`` unless
    ``samples_per_ui`` is given: at 16 samples per UI the measurement's windows cannot move by their 0.05 UI and TDECQ is
    overstated)."""
    if part == "transmitter":
        m = int(_num(profile, "tdecq_samples_per_ui")) if samples_per_ui is None else int(samples_per_ui)
        return pam4_pluggable_tx_link(profile, corner=corner, samples_per_ui=m, level_table=level_table, tx_jitter=tx_jitter)
    return pam4_pluggable_link(profile, corner=corner, tx_jitter=tx_jitter, laser_noise=laser_noise, ctle_index=ctle_index)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("pam4_pluggable", _build, corners=tuple(CORNERS), parts=("link", "transmitter"),
                  variants={"link": {"tx_jitter": True, "laser_noise": True, "ctle_index": None},
                            "transmitter": {"samples_per_ui": None, "level_table": True, "tx_jitter": True}},
                  run=_run, run_options=("stimulus", "n_symbols", "settle_ui", "seed"), ber_at_power=_ber_at_power,
                  tdecq_profile=TDECQ_PROFILE)
