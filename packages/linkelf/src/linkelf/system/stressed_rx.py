"""The stressed receiver test of an optical PMD as a system measurement: the conformance test signal calibrated by its clause, the
receiver under test run on the time-domain engine at the clause's OMA, and the verdict by the clause's error ratio (IEEE Std 802.3-2022
121.8.10 and the clauses that reuse it, 124.8.10, 140.7.13, 151.8.13; P802.3dj D3.3 180.9.15 to 183.9.15).

A builder of the system catalog, beside :mod:`linkelf.system.tdecq`, whose reference receiver measures the signal's
SECQ. From a stressed receiver profile (:mod:`linkelf.profiles.stressed_rx`):

**The conformance signal** (:func:`calibrate_stressed_signal`). The source of Figure 121-8, from blocks:

.. code-block:: text

    srs_tx (pattern generator, sinusoidal jitter on its clock) -> srs_lpf (low-pass filter: ISI) -> srs_si (sinusoidal interferer)
        -> srs_noise (Gaussian noise) -> srs_eo (E/O converter, linear in power: the extinction ratio)

The E/O converter is an ideal intensity modulator (an :class:`~linkelf.blocks.optical.Eml` whose transmission is linear in the drive,
no chirp, no bandwidth), so the interferer and the noise reach the light as they are added to the drive; the low-pass filter is a
fourth-order Bessel-Thomson response (the profile's ``lpf_order``); the noise is white up to the signaling rate (``noise_band_baud``).
SECQ is TDECQ's method on the capture without the test fiber: :func:`~linkelf.system.tdecq.run_tdecq` with no corner and TECQ, so
its reference receiver, its clock recovery and its return loss are TDECQ's. The calibration follows 121.8.10.2 in this order:

1. the signaling rate is the profile's;
2. with the sinusoidal jitter, the interferer and the noise off, the extinction ratio of the E/O converter is set to the transmit
   table's minimum (121.8.10.2: approximately the minimum; the drafts: as the table gives it, so at the minimum meets both), read as
   P3 / P0 of the outer OMA on the capture;
3. the low-pass filter, which 121.8.10.1 adjusts with the interferer and the noise: its bandwidth is set so that the transition time
   (:func:`~linkelf.core.analysis.optical.signal_checks.transition_time`, stresses off) is at the table's maximum, within
   ``transition_tolerance_ps`` and not above it. LinkElf's order: the slowest edge the table allows, so that ISI carries the most of
   the closure the conditions permit;
4. the Gaussian noise: set so that RIN_xOMA with the noise on and the jitter and interferer off is ``rin_margin_db`` under the table's
   limit, read as the profile's ``rin_method`` says (:func:`source_rin`): for the drafts by Equation (180-21)
   (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma`) on the SECQ capture, which applies the RIN's return loss (each
   profile's x is its TDECQ channel's return loss); for the 2022 clauses by 52.9.6 as 121.8.8 and its counterparts name it
   (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_modulation_off`): the same O/E and return loss with a
   fourth-order Bessel-Thomson filter at the signaling rate, the noise read with the pattern generator's drive at 0 and the power
   with the square wave on. Either way over B (or BW) of the measuring
   system's filter as the run has it, as the transmitter's RIN check reads it (:func:`source_rin`, Notes);
5. the sinusoidal jitter at ``sj_hz`` (by default 50 MHz, the bottom of the calibration window of 121.8.10.2) with the mask's
   amplitude there (:func:`sinusoidal_jitter`), then the interferer's amplitude solved so that SECQ is the receive table's value within
   ``secq_tolerance_db``. Should the signal be over-stressed with no interferer (ISI at the slowest edge allowed and the noise at
   its RIN close more than SECQ, as at 26.5625 GBd), the filter is widened, and then, if it must be, the noise lowered.
   121.8.10.2 iterates the interferer, the noise and the extinction ratio in no stated order: this order is LinkElf's;
6. the checks: SECQ, the extinction ratio, the transition time, RIN, SECQ - 10 log10(C_eq) where the clause has the bound (Clauses 121,
   124 and 140's DR), the sinusoidal jitter (set from the mask and measured on the square wave against a clean clock, as 121.8.10.2
   allows), the interferer's frequency, and overshoot, undershoot and the power excursion where the clause names them (140 FR1 and LR1,
   151, 181, 183). The calibrated SECQ is the last :func:`~linkelf.system.tdecq.run_tdecq` of the calibration itself.

**An NRZ signal** (:func:`calibrate_nrz_stressed_signal`; IEEE Std 802.3-2022 95.8.8, its numbers the profile's, as the OCI's). The same
source with two levels and without the interferer (:data:`NRZ_SOURCE_BLOCKS`), its closure SEC, TDEC's measurement
(:func:`stressed_eye_closure`), not SECQ: the extinction ratio at the least, the filter's share of the closure, then the noise to the
total. The sinusoidal jitter is the run's choice: none, the OCI's own test, or a clause's mask with that clause's clock recovery
(:class:`~linkelf.profiles.stressed_rx.JitterMethod`), on while the closure is calibrated so the total is the same. J2 and J4 of the
stressed eye are measured and reported, not targets. The largest sinusoid a receiver tolerates on the signal is
:func:`~linkelf.system.link_analysis.link_jitter_tolerance`'s, information beside the pass or fail at the mask.

**The test** (:func:`run_stressed_receiver`). The calibrated source with an attenuator that puts
its OMA at the receiver at the clause's stressed receiver sensitivity, the sinusoidal jitter at the test's frequency with the mask's
amplitude there, aggressor lanes at the clause's OMA (:class:`AggressorLane`, joined to the receiver under test where the user's
crosstalk path says), the receiver under test as a link of blocks (a photodetector to its decision), and precoding as the receiver
requests (180 to 183 only). One run per lane under test, each judged on its own:

- Clauses 121 to 151: the BER against the target of 121.1.1 (2.4e-4), by a Clopper-Pearson interval
  (:func:`~linkelf.core.analysis.jtol.ser_verdict`) on the bits counted: a pass when its upper bound is under the target, a fail when its
  lower bound is above it, at the profile's confidence (the interval widened by the run's own dispersion where its errors come in
  bursts); the bits an error-free run needs to prove a pass are reported;
- Clauses 180 to 183: the block error ratio of Annex 174A with the clause's BERadded and mask
  (:func:`~linkelf.core.analysis.error_ratio.error_ratio_report` with :func:`~linkelf.profiles.error_ratio.error_ratio_arguments`):
  174A.9.5 (the mask) or 174A.9.6 (the BLER per lane), either of them (the clause lets the test use either), never 174A.9.7.

A short run proves a fail and never a pass: each verdict says what the run held (test blocks, bits) against what a
proven pass needs.

**The receiver's reflectance** (:func:`check_receiver_reflectance`, row Q6): no model measures it, so it is the receiver's
declared property judged as given against the receive table's maximum, a :class:`~linkelf.system.optical_tx.ReflectanceCheck`.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping, NamedTuple, Sequence

import numpy as np

from linkelf.blocks.clock.base import _require_live
from linkelf.blocks.analog import Tia
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.noise import NoiseAdder, SineInterferer
from linkelf.blocks.optical import Eml, OpticalAttenuator, Photodetector
from linkelf.blocks.receiver import RxPrecodingDecoder
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.blocks.tx_dsp import TxPrecoder
from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.jtol import ser_verdict
from linkelf.core.analysis.measure import verdict_dispersion
from linkelf.core.analysis.optical import signal_checks as S
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.operators.filters import bessel_thomson_3db_zpk, bessel_thomson_zpk
from linkelf.core.signal.sources.symbols import square_wave
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import TECQ, Bler, Check, decided_and_sent
from linkelf.engines.timedomain.solvers import capture_from_run
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import design_profile
from linkelf.profiles.error_ratio import error_ratio_arguments, error_ratio_profile
from linkelf.profiles.stressed_rx import RIN_METHODS, JitterMethod, jitter_method, stressed_rx_catalog, stressed_rx_profile
from linkelf.profiles.tdecq import tdecq_profile
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.link_analysis import _at, following_sampler
from linkelf.system.optical_tx import ReflectanceCheck, _analog_noise_bandwidth, _run_noise_bandwidth, judge_reflectance
from linkelf.system.tdecq import TdecqRun, reference_receiver, run_tdecq

__all__ = ["NRZ_SOURCE_BLOCKS", "NrzStressedSignal", "nrz_source_link", "stressed_eye_closure", "stress_to",
           "calibrate_nrz_stressed_signal", "SOURCE_BLOCKS", "SQUARE_WAVE", "StressSettings", "StressedSignal", "AggressorLane", "StressedRxRun", "source_link",
           "sinusoidal_jitter", "with_precoding", "source_rin", "calibrate_stressed_signal", "measure_stressed_signal",
           "stressed_receiver_link", "run_stressed_receiver", "ber_check", "bler_figures", "bler_objective",
           "check_receiver_reflectance"]

#: the blocks of the stressed source, in order (``srs_lpf`` only with a filter)
SOURCE_BLOCKS = ("srs_tx", "srs_lpf", "srs_si", "srs_noise", "srs_eo")

#: the blocks of the two-level (NRZ) stressed source, in order
NRZ_SOURCE_BLOCKS = ("srs_tx", "srs_lpf", "srs_noise", "srs_eo")

#: the two-level calibration's search: at most this many measurements per stress, and the filter's range over the rate
STRESS_MAX_EVALS, _LPF_RANGE = 24, (0.1, 2.0)

#: 3 dB frequency of the fourth-order Bessel-Thomson prototype 105 / theta_4(s), rad/s
_BT4_3DB = 2.1139176749042154

#: the pattern generator's offset range, UI: beyond the masks' largest jitter peak (5 UI peak to peak), the same at every jitter
#: frequency so that the source's delay, and a receiver's sampling phase, do not move with it
_MAX_OFFSET_UI = 3.5

#: the patterns this builder sends for the test, by the profile's name for them
_PATTERNS = {"PRBS31Q": Stimulus("PRBS31Q", convention="802.3"), "PRBS31": Stimulus("PRBS31")}


def _linear_eo(v):
    """The E/O converter's power transmission: linear in the drive, 0.5 (1 + v), held in [0, 1]."""
    return np.clip(0.5 * (1.0 + np.asarray(v, dtype=float)), 0.0, 1.0)


def _profile(profile) -> Profile:
    p = stressed_rx_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "srs_oma_max_dbm" not in p.parameters:
        raise ProfileConflict("give a stressed receiver profile (linkelf.profiles.stressed_rx.stressed_rx_profile) or its name")
    return p


# ------------------------------------------------------------------------------------------------------------- the source


@dataclass(frozen=True)
class StressSettings:
    """The stressed source's settings: what the calibration sets (:func:`calibrate_stressed_signal`).

    Attributes
    ----------
    drive_v : float
        The pattern generator's peak drive into the E/O converter (levels ``drive_v * (-1, -1/3, 1/3, 1)``): the extinction ratio is
        (1 + drive_v) / (1 - drive_v) before the filters.
    lpf_bw_hz : float or None
        The low-pass filter's 3 dB bandwidth (fourth-order Bessel-Thomson); None: no filter.
    noise_rms_v : float
        The Gaussian noise generator's RMS on the drive, white up to ``noise_band_hz``.
    si_amplitude_v : float
        The sinusoidal interferer's peak on the drive.
    si_hz, sj_pp_ui, sj_hz : float
        The interferer's frequency; the sinusoidal jitter's peak-to-peak amplitude (UI) and frequency.
    power_dbm : float
        The E/O converter's laser: the light at a drive of 0 is half of it.
    wavelength_nm : float
    noise_band_hz : float
    """

    drive_v: float
    lpf_bw_hz: float | None
    noise_rms_v: float
    si_amplitude_v: float
    si_hz: float
    sj_pp_ui: float
    sj_hz: float
    power_dbm: float
    wavelength_nm: float
    noise_band_hz: float

    def __post_init__(self):
        if not 0.0 < self.drive_v < 1.0:
            raise ValueError(f"drive_v is in (0, 1), the E/O converter's linear range, not {self.drive_v!r}")
        if self.lpf_bw_hz is not None and not self.lpf_bw_hz > 0:
            raise ValueError("lpf_bw_hz is more than 0, or None for no filter")
        for k in ("noise_rms_v", "si_amplitude_v", "sj_pp_ui"):
            if not getattr(self, k) >= 0:
                raise ValueError(f"{k} is 0 or more")
        if self.drive_v + self.si_amplitude_v + 5 * self.noise_rms_v >= 1.0:
            raise ValueError("the drive, the interferer and the noise reach the E/O converter's end (its transmission is linear on -1 to 1)")


def source_link(settings: StressSettings, timebase: TimeBase, *, sj: bool = True, si: bool = True, noise: bool = True,
                precoding: bool = False, modulation: bool = True) -> Link:
    """The stressed source of Figure 121-8 from blocks, its stresses on or off (:data:`SOURCE_BLOCKS`).

    Parameters
    ----------
    settings : StressSettings
    timebase : TimeBase
    sj, si, noise : bool, default True
        Each stress on, or off (the calibration's steps turn them off). Off, the interferer is at 0 and the noise adder bypassed, so
        every other block draws the same streams.
    precoding : bool, default False
        The pattern generator's precoder (:class:`~linkelf.blocks.tx_dsp.TxPrecoder`) enabled.
    modulation : bool, default True
        False: the pattern generator's drive at 0, so the E/O converter's light is unmodulated at its mean power (half the
        laser's) with the noise, the interferer and the jitter as given: the laser on and its modulation off, as IEEE Std
        802.3-2022 52.9.6 measures the noise of RIN.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=16)
    >>> s = StressSettings(0.38, 60e9, 0.01, 0.02, 1.0371e9, 0.05, 50e6, 3.0, 1311.0, 106.25e9)
    >>> source_link(s, tb).through
    ('srs_tx', 'srs_lpf', 'srs_si', 'srs_noise', 'srs_eo')
    """
    tb = timebase
    s = settings
    jitter = (PeriodicJitter(((s.sj_pp_ui / 2.0, s.sj_hz),)),) if sj and s.sj_pp_ui > 0 else ()
    if s.sj_pp_ui / 2.0 > _MAX_OFFSET_UI - 0.25:
        raise ValueError(f"the sinusoidal jitter's peak, {s.sj_pp_ui / 2.0:g} UI, is beyond the source's {_MAX_OFFSET_UI:g} UI")
    tx = PamTransmitter("srs_tx", tb, n_levels=4, amplitude_v=s.drive_v if modulation else 0.0, jitter_extra=jitter, jitter_mode="edge",
                        max_offset_ui=_MAX_OFFSET_UI,
                        precoder=TxPrecoder("srs_tx.precoder", tb, enabled=True) if precoding else None)
    blocks = [tx]
    if s.lpf_bw_hz is not None:
        blocks.append(RationalFilter("srs_lpf", bessel_thomson_zpk(s.lpf_bw_hz / _BT4_3DB, 4), tb))
    blocks.append(SineInterferer("srs_si", tb, amplitude_v=s.si_amplitude_v if si else 0.0, f_hz=s.si_hz))
    f = np.linspace(0.0, 0.5 / tb.dt_s, 2049)
    psd = np.where(f <= s.noise_band_hz, s.noise_rms_v ** 2 / s.noise_band_hz, 0.0)
    blocks.append(NoiseAdder("srs_noise", (NoiseSource.voltage("srs.gaussian", f_hz=f, psd_v2_per_hz=psd),), tb, kind="waveform",
                             bypass=not (noise and s.noise_rms_v > 0)))
    blocks.append(Eml("srs_eo", tb, curve=_linear_eo, power_dbm=s.power_dbm, wavelength_nm=s.wavelength_nm))
    return Link.chain(*blocks)


def sinusoidal_jitter(profile, f_hz: float) -> float:
    """The peak-to-peak sinusoidal jitter (UI) of a profile's mask at ``f_hz``: Table 121-12, or Table 182-17 for Clauses 182 and
    183 (IEEE Std 802.3-2022 121.8.10.4; P802.3dj D3.3 182.9.15.1, 183.9.15.1).

    Raises
    ------
    ValueError
        A frequency where the mask states no requirement (below its first corner).

    Examples
    --------
    >>> [round(sinusoidal_jitter("802.3-2022-121-200GBASE-DR4", f), 6) for f in (40e3, 400e3, 4e6, 50e6)]
    [5.0, 0.5, 0.05, 0.05]
    """
    p = _profile(profile)
    mask = p.value("jtol_mask")
    f = float(f_hz)
    if not f > 0 or not bool(mask.specified(f)):
        raise ValueError(f"{p.name}: the sinusoidal jitter mask states no requirement at {f:g} Hz ({mask.source}); from "
                         f"{mask.f_hz[0]:g} Hz up")
    return float(mask.amplitude_ui(f))


# ------------------------------------------------------------------------------------------------------------- precoding


def with_precoding(link: Link, enabled: bool) -> Link:
    """The link with its lane's precoding on or off at both ends (P802.3dj D3.3 176.7.1.2): the first block of the through path, a
    transmitter, precodes (it is given a :class:`~linkelf.blocks.tx_dsp.TxPrecoder` when it has none), and the last block of a link
    that decides is followed by an :class:`~linkelf.blocks.receiver.RxPrecodingDecoder` (added when there is none). Turned off, they stay
    and do nothing. A new link, not an edit.

    Raises
    ------
    LinkError
        A through path that does not start with a :class:`~linkelf.blocks.transmitter.PamTransmitter` or a
        :class:`~linkelf.blocks.tx_dsp.TxPrecoder`.
    """
    blocks, through = dict(link.blocks), list(link.through)
    first = blocks[through[0]]
    if isinstance(first, TxPrecoder):
        blocks[first.name] = first.with_settings(enabled=bool(enabled))
    elif isinstance(first, PamTransmitter):
        pre = first.precoder or TxPrecoder(f"{first.name}.precoder", first.timebase, n_levels=int(first.n_levels))
        blocks[first.name] = first.with_settings(precoder=pre.with_settings(enabled=bool(enabled)))
    else:
        raise LinkError(f"precoding: the through path starts with {through[0]!r}, which neither transmits nor precodes symbols")
    last = blocks[through[-1]]
    if isinstance(last, RxPrecodingDecoder):
        blocks[last.name] = last.with_settings(enabled=bool(enabled))
    elif "symbols" in getattr(last, "observables", ()):
        name = f"{last.name}.decoder"
        if name in blocks:
            raise LinkError(f"precoding: a block is named {name!r} already")
        tb = next(b.timebase for b in blocks.values() if getattr(b, "timebase", None) is not None)
        blocks[name] = RxPrecodingDecoder(name, tb, enabled=bool(enabled))
        through.append(name)
    return dataclasses.replace(link, blocks=blocks, through=tuple(through), aggressors=list(link.aggressors), routes=list(link.routes))


# ------------------------------------------------------------------------------------------------------------- captures


def _secq_profile(p: Profile) -> Profile:
    if "tdecq_profile" not in p.parameters:
        raise ProfileConflict(f"{p.name}: a two-level (NRZ) signal, calibrated to its stressed eye closure: calibrate_nrz_stressed_signal")
    return tdecq_profile(str(p.value("tdecq_profile")))


def _capture(link: Link, tp: Profile, *, engine, seed, pattern, periods, settle) -> T.CapturedWaveform:
    """The capture of ``link`` through TDECQ's reference receiver without the test fiber, its clock recovered: the capture of
    :func:`~linkelf.system.tdecq.run_tdecq`'s TECQ, not scored."""
    conf = configure(reference_receiver(link, tp, corner=None))
    return _captured(conf, tp, engine=engine, seed=seed, pattern=pattern, periods=periods, settle=settle)


@runs_already_tracked                     # a clause's stress, already tracked
def _captured(conf: ConfiguredLink, tp: Profile, *, engine, seed, pattern, periods, settle) -> T.CapturedWaveform:
    """The capture of a configured reference receiver (:func:`_capture`), its clock recovered as the profile says."""
    period = pattern_period(pattern)
    res = engine.run(conf, pattern, (settle + periods) * period, seed=seed)
    c = capture_from_run(res, conf.link.through[-1], period, periods=periods)
    if tp.value("clock_recovery") == "first_order":
        c, _ = T.recover_clock(c, float(tp.value("baud_gbd")) * 1e9, float(tp.value("cru_corner_mhz")) * 1e6)
    return c


#: the square wave of the RIN and jitter measurements: eight threes, then eight zeros (IEEE Std 802.3-2022 121.8.10.2; 52.9.6 d)
#: with the PAM4 clauses' square wave), one period of :func:`~linkelf.core.signal.sources.symbols.square_wave` (120.5.11.2.4)
SQUARE_WAVE = tuple(int(x) for x in square_wave())


def _rin_method(p: Profile, method: str | None) -> str:
    m = str(p.value("rin_method")) if method is None else str(method)
    if m not in RIN_METHODS:
        raise ValueError(f"the RIN method is one of {RIN_METHODS}, not {method!r}")
    return m


def _rin_receiver(p: Profile, tp: Profile) -> Profile:
    """The TDECQ profile whose reference receiver is the measuring system of IEEE Std 802.3-2022 52.9.6 as the 2022 clauses take
    it: the O/E (AC-coupled by the measurement), the return loss of the RIN's x (the TDECQ channel's), and a fourth-order
    Bessel-Thomson filter whose upper -3 dB is ``rin_filter_bw_baud`` times the signaling rate (121.8.8 c) and its counterparts)."""
    if "rin_filter_bw_baud" not in p.parameters:
        raise ProfileConflict(f"{p.name}: RIN by 52.9.6 is the method of the 2022 clauses, whose exceptions set its measuring system's "
                              "bandwidth; this profile names none (its RIN is Equation (180-21))")
    if int(p.value("rin_filter_order")) != 4:
        raise ProfileConflict(f"{p.name}: this builder's RIN filter is fourth order, not {p.value('rin_filter_order')!r}")
    bw = float(p.value("rin_filter_bw_baud")) * float(p.value("baud_gbd"))
    return tp.apply(design_profile("rin_measuring_system", values={"receiver_bw_ghz": bw},
                                   source=f"{p.parameters['rin_filter_bw_baud'].source}; {p.parameters['rin_filter_order'].source}"))


class _RinReading(NamedTuple):
    """RIN_xOMA as :func:`_rin` read it (dB/Hz), over ``noise_bandwidth_hz``: B of Equation (180-21) or BW of Equation (52-1), the
    noise bandwidth of the measuring system's filter as the run has it
    (:func:`~linkelf.system.optical_tx._run_noise_bandwidth`); ``noise_bandwidth_analog_hz``, the analog response's, for reference
    (:func:`~linkelf.system.optical_tx._analog_noise_bandwidth`)."""

    rin_db_per_hz: float
    noise_bandwidth_hz: float
    noise_bandwidth_analog_hz: float


@runs_already_tracked                     # a clause's stress, already tracked
def _rin(p: Profile, tp: Profile, st: StressSettings, tb: TimeBase, kw, method: str) -> _RinReading:
    """RIN_xOMA of the source at ``st`` with its sinusoidal jitter and interferer off and its noise on (121.8.10.2; P802.3dj D3.3
    180.9.15): by Equation (180-21) on the SECQ capture (the reference receiver, the return loss of the RIN's x), or by IEEE Std
    802.3-2022 52.9.6 (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_modulation_off`): the measuring system's
    output with the modulation off, against its output with the square wave on. Either over the noise bandwidth of the measuring
    system's filter in the run that read the noise, by the helper the transmitter's RIN check takes."""
    if method == "equation_180_21":
        conf = configure(reference_receiver(source_link(st, tb, sj=False, si=False), tp, corner=None))
        b = _run_noise_bandwidth(conf)
        return _RinReading(S.rin_xoma(_captured(conf, tp, **kw), b), b, _analog_noise_bandwidth(tp))
    rp = _rin_receiver(p, tp)
    engine, seed, m = kw["engine"], kw["seed"], tb.samples_per_ui
    period = pattern_period(kw["pattern"])
    n = (int(kw["settle"]) + int(kw["periods"])) * period
    skip = int(kw["settle"]) * period * m

    def out(link, stimulus, n_symbols):
        conf = configure(reference_receiver(link, rp, corner=None))
        res = engine.run(conf, stimulus, n_symbols, seed=seed)
        return np.asarray(res.values["outputs"][conf.link.through[-1]][1], dtype=float), conf

    off, conf_off = out(source_link(st, tb, sj=False, si=False, modulation=False), kw["pattern"], n)
    off = off[skip: skip + int(kw["periods"]) * period * m]
    k = len(SQUARE_WAVE)
    whole = (int(kw["periods"]) * period // k) * k * m                   # whole periods of the square wave, after the settling
    on = out(source_link(st, tb, sj=False, si=False), Stimulus("symbols", symbols=np.asarray(SQUARE_WAVE)), n)[0][skip: skip + whole]
    b = _run_noise_bandwidth(conf_off)
    return _RinReading(S.rin_xoma_modulation_off(off, on, b), b, _analog_noise_bandwidth(rp))


def source_rin(profile, settings: StressSettings, *, method: str | None = None, samples_per_ui: int | None = None, engine=None,
               seed: int = 0, periods: int | None = None, settle_periods: int | None = None) -> float:
    """RIN_xOMA (dB/Hz) of a stressed source with its sinusoidal jitter and interferer off and its Gaussian noise on, the condition
    the calibration sets the noise by (IEEE Std 802.3-2022 121.8.10.2; P802.3dj D3.3 180.9.15).

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile.
    settings : StressSettings
    method : {"52.9.6", "equation_180_21"}, optional
        Default the profile's ``rin_method``: IEEE Std 802.3-2022 52.9.6 for the 2022 clauses (121.8.8 and its counterparts),
        P802.3dj D3.3 Equation (180-21) for the drafts. The other is for comparison.
    samples_per_ui, engine, seed, periods, settle_periods
        As :func:`calibrate_stressed_signal`'s.

    Raises
    ------
    ValueError
        An unknown method.

    Notes
    -----
    The noise bandwidth is that of the measuring system's filter as the run has it, its discrete response up to half the sampling
    rate, read by the same helper as the transmitter's RIN check (:func:`~linkelf.system.optical_tx.measure_rin`), so both
    builders read RIN the same way. The source's RIN is the measurement of the transmit table's row: IEEE Std 802.3-2022
    121.8.10.2 (and 124.8.10, 140.7.13, 151.8.13) and P802.3dj D3.3 180.9.15 to 183.9.15 bound RIN_xOMA of the source, the Gaussian
    noise on and the sinusoidal jitter and interferer off, by the transmit table's limit, which 121.8.8 and its counterparts measure
    by 52.9.6 and 180.9.13 to 183.9.13 by Equation (180-21). There B is the noise bandwidth of the reference receiver of 180.9.2, at
    whose output the noise is read, and BW that of the measuring system (Equation (52-1); its filter's upper -3 dB at about the
    signaling rate by 121.8.8 c) and its counterparts). In a run both are the fourth-order Bessel-Thomson block the noise went
    through, so a white noise reads its own level at any samples per UI. The analog response's noise bandwidth, which a
    :class:`StressedSignal` keeps beside the run's (its quantities ``rin_noise_bandwidth_analog_hz`` and
    ``rin_noise_bandwidth_hz``), would read it lower by 10 log10 of their ratio: 0.03 dB at 32 samples per UI and 0.37 dB at 8 for
    a filter at the signaling rate (52.9.6 for the 2022 clauses), 0.007 dB and 0.11 dB for one at half of it (the drafts'
    reference receiver).
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    tp = _secq_profile(p)
    baud = float(p.value("baud_gbd")) * 1e9
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=int(p.value("samples_per_ui") if samples_per_ui is None else samples_per_ui))
    kw = dict(engine=TimeDomainEngine() if engine is None else engine, seed=seed, pattern=Stimulus(str(tp.value("tdecq_pattern"))),
              periods=int(tp.value("capture_periods") if periods is None else periods),
              settle=int(tp.value("settle_periods") if settle_periods is None else settle_periods))
    return _rin(p, tp, settings, tb, kw, _rin_method(p, method)).rin_db_per_hz


def _solve(f, lo, hi, target, tol, *, max_evals, grow=2.0, limit=None, log=False):
    """``x`` with ``|f(x) - target| <= tol`` for ``f`` increasing in ``x``: the bracket ``[lo, hi]`` grown from ``hi`` (up to
    ``limit``) until ``f(hi)`` reaches the target, then the Illinois method. Returns ``(x, f(x), evaluations)``; ``x`` is the best
    found when ``max_evals`` run out."""
    seen = []

    def ev(x):
        y = f(x)
        seen.append((x, y))
        return y

    t = (lambda x: math.log(x)) if log else (lambda x: x)
    u = (lambda z: math.exp(z)) if log else (lambda z: z)
    f_lo, f_hi = ev(lo), ev(hi)
    while f_hi < target - tol and len(seen) < max_evals:
        if limit is not None and hi >= limit:
            break
        lo, f_lo = hi, f_hi
        hi = hi * grow if limit is None else min(hi * grow, limit)
        f_hi = ev(hi)
    a, b, fa, fb, side = t(lo), t(hi), f_lo - target, f_hi - target, 0
    while len(seen) < max_evals and min(abs(fa), abs(fb)) > tol and fa < 0 < fb:
        z = b - fb * (b - a) / (fb - fa)
        fz = ev(u(z)) - target
        if fz > 0:
            b, fb = z, fz
            if side == 1:
                fa /= 2
            side = 1
        else:
            a, fa = z, fz
            if side == -1:
                fb /= 2
            side = -1
    x, y = min(seen, key=lambda xy: abs(xy[1] - target))
    return x, y, len(seen)


# ------------------------------------------------------------------------------------------------------------- the NRZ signal


@dataclass(frozen=True)
class NrzStressedSignal:
    """A calibrated two-level stressed receiver test signal (:func:`calibrate_nrz_stressed_signal`).

    Attributes
    ----------
    profile : str
        The stressed receiver profile.
    settings : StressSettings
        The source's settings; ``sj_pp_ui`` 0 for a signal with no sinusoidal jitter.
    timebase : TimeBase
    jitter : JitterMethod or None
        The mask and the clock recovery the signal was calibrated with; None: no sinusoidal jitter.
    quantities : mapping
        ``sec_db`` (the mean over the seeds), ``sec_seeds_db``, ``sec_isi_db`` (the filter's share), ``extinction_ratio_db``,
        ``oma_outer_dbm`` and ``average_power_dbm`` (the source's), ``j2_ui`` and ``j4_ui`` (the stressed eye's jitter on the
        recovered clock, pooled over the seeds, with ``jitter_crossings`` how many), ``sj_pp_ui``, ``sj_hz``.
    checks : tuple of Check
    steps : tuple of dict
        Each search's measurements.
    verdict : str
        ``"calibrated"`` when every check passed, else ``"not calibrated"``.
    overrides : tuple of str
    """

    profile: str
    settings: StressSettings
    timebase: TimeBase
    jitter: JitterMethod | None
    quantities: Mapping[str, object]
    checks: tuple
    steps: tuple
    verdict: str
    overrides: tuple = ()

    @property
    def link(self) -> Link:
        """The calibrated source, every stress on."""
        return nrz_source_link(self.settings, self.timebase)

    @property
    def sec_db(self) -> float:
        return float(self.quantities["sec_db"])

    def as_dict(self) -> dict:
        """The signal as plain values, for a record: its settings, its quantities, its verdict and its searches."""
        return {"profile": self.profile, **dataclasses.asdict(self.settings), **self.quantities, "oma_dbm": self.quantities["oma_outer_dbm"],
                "jitter": None if self.jitter is None else self.jitter.name, "met": self.verdict == "calibrated",
                "steps": [dict(s) for s in self.steps]}


def _nrz_source(v: Mapping, tb: TimeBase, *, sj: bool = True, noise: bool = True, generator: str = "srs_tx") -> list:
    """The two-level source's blocks at the settings ``v`` (:class:`StressSettings`' names). With a sinusoid in the settings the
    generator keeps the offset range the masks ask for whether the sinusoid is on or off, so its delay does not move with it; with
    none it is a plain generator."""
    jitter, reach = (), {}
    if float(v["sj_pp_ui"]) > 0:
        if float(v["sj_pp_ui"]) / 2.0 > _MAX_OFFSET_UI - 0.25:
            raise ValueError(f"the sinusoidal jitter's peak, {float(v['sj_pp_ui']) / 2.0:g} UI, is beyond the source's {_MAX_OFFSET_UI:g} UI")
        reach = {"max_offset_ui": _MAX_OFFSET_UI, "jitter_mode": "edge"}
        jitter = (PeriodicJitter(((float(v["sj_pp_ui"]) / 2.0, float(v["sj_hz"])),)),) if sj else ()
    sigma, band = float(v["noise_rms_v"]), float(v["noise_band_hz"])
    f = np.linspace(0.0, 0.5 / tb.dt_s, 2049)
    psd = np.where(f <= band, sigma ** 2 / band, 0.0)
    return [PamTransmitter(generator, tb, n_levels=2, amplitude_v=float(v["drive_v"]), jitter_extra=jitter, **reach),
            RationalFilter("srs_lpf", bessel_thomson_3db_zpk(float(v["lpf_bw_hz"]), 4), tb),
            NoiseAdder("srs_noise", (NoiseSource.voltage("srs.gaussian", f_hz=f, psd_v2_per_hz=psd),), tb, kind="waveform",
                       bypass=not (noise and sigma > 0)),
            Eml("srs_eo", tb, curve=_linear_eo, power_dbm=float(v["power_dbm"]), wavelength_nm=float(v["wavelength_nm"]))]


def nrz_source_link(settings: StressSettings, timebase: TimeBase, *, sj: bool = True, noise: bool = True,
                    generator: str = "srs_tx") -> Link:
    """The two-level stressed source (:data:`NRZ_SOURCE_BLOCKS`): a pattern generator with the sinusoidal jitter on its clock, a
    fourth-order Bessel-Thomson low-pass filter that makes the ISI, Gaussian noise flat to ``noise_band_hz``, and an E/O converter
    linear in power. No interferer and no limiter: a signal whose settings hold an interferer is refused.

    Parameters
    ----------
    settings : StressSettings
    timebase : TimeBase
    sj, noise : bool, default True
        Each stress on, or off.
    generator : str, default "srs_tx"
        The pattern generator's name in the link.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> s = StressSettings(0.38, 22e9, 0.05, 0.0, 0.0, 0.05, 50e6, 0.0, 1311.0, 53.125e9)
    >>> nrz_source_link(s, tb).through == NRZ_SOURCE_BLOCKS
    True
    """
    if settings.si_amplitude_v:
        raise ValueError("the two-level source has no sinusoidal interferer: si_amplitude_v is 0")
    return Link.chain(*_nrz_source(dataclasses.asdict(settings), timebase, sj=sj, noise=noise, generator=generator))


def _sec(p: Profile, v: Mapping, tb: TimeBase, *, sj: bool = True, noise: bool = True, seed: int = 0, periods: int = 3,
         engine=None, jitter: bool = False) -> dict:
    """One capture of the two-level source through the profile's reference receiver and its SEC (:func:`stressed_eye_closure`); with
    ``jitter`` also the capture on the recovered clock (``on_clock``)."""
    from linkelf.core.analysis.optical.tdec import tdec
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.profiles.tdec import tdec_method, tdec_profile

    tp = tdec_profile(p.value("tdec_profile"))
    m = tb.samples_per_ui
    bw = float(p.value("sec_receiver_bt4_ghz")) * 1e9
    ref = [Photodetector("ref_pd", tb, responsivity_a_per_w=1.0, shot_noise=False), Tia("ref_oe", tb, z_t_ohm=1.0),
           RationalFilter("ref_bt4", bessel_thomson_3db_zpk(bw, 4), tb)]
    pattern = Stimulus(str(p.value("srs_calibration_pattern")))
    with_warnings = configure(Link.chain(*_nrz_source(v, tb, sj=sj, noise=noise), *ref))
    n = pattern_period(pattern)
    r = (TimeDomainEngine() if engine is None else engine).run(with_warnings, pattern, n * (int(periods) + 1), record=("ref_bt4",),
                                                               seed=int(seed), skip_ui=0)
    x0, y = r.values["outputs"]["ref_bt4"]
    sym = np.asarray(r.values["symbols"], dtype=int)
    y = np.asarray(y, dtype=float)
    held = int(periods)
    k0 = -(-(int(x0) + n * m) // (n * m)) * n                   # the first symbol of a whole period after the first period
    while k0 * m - int(x0) + held * n * m > y.size:
        held -= 1
    if held < 1:
        raise ValueError(f"the stressed signal's run holds no whole period of {pattern.pattern} after the first")
    c = T.capture(y[k0 * m - int(x0): k0 * m - int(x0) + held * n * m], m, sym[k0: k0 + n])
    tone = sj and float(v["sj_pp_ui"]) > 0
    on_clock = (T.recover_clock(c, 1.0 / tb.ui_s, jitter_method(p).cru_corner_mhz * 1e6 if v.get("cru_hz") is None else float(v["cru_hz"]))[0]
                if tone or jitter else None)
    res = tdec(on_clock if tone else c, tdec_method(tp))
    p1, p0 = float(res.p_ave) + float(res.oma) / 2, float(res.p_ave) - float(res.oma) / 2
    out = {"sec_db": float(res.tdec_db), "oma_w": float(res.oma), "oma_dbm": float(10 * np.log10(float(res.oma) * 1e3)),
           "p_ave_dbm": float(10 * np.log10(float(res.p_ave) * 1e3)),
           "extinction_ratio_db": float(10 * np.log10(p1 / p0)) if p0 > 0 else math.inf, "periods": held,
           "pattern": pattern.pattern, "receiver_bt4_hz": bw}
    return {**out, "on_clock": on_clock} if jitter else out


def stressed_eye_closure(profile, settings: StressSettings, timebase: TimeBase, *, sj: bool = True, noise: bool = True, seed: int = 0,
                         periods: int | None = None, jitter: JitterMethod | None = None, engine=None) -> dict:
    """The stressed eye closure, SEC, of a two-level stressed signal: TDEC's measurement (IEEE Std 802.3-2022 95.8.5, the multimode
    terms 0 as 95.8.8.2 sets them) on the source's light through the profile's reference receiver, over whole periods of its
    calibration pattern after one that settles. With the sinusoidal jitter on it is read on the clock recovered from the capture,
    ``jitter``'s corner (default the profile's); without, on the pattern generator's own clock.

    Parameters
    ----------
    profile : Profile or str
        An NRZ stressed receiver profile.
    settings : StressSettings
    timebase : TimeBase
    sj, noise : bool, default True
    seed : int, default 0
    periods : int, optional
        Default the profile's ``srs_capture_periods``.
    jitter : JitterMethod, optional
    engine : TimeDomainEngine, optional

    Returns
    -------
    dict
        ``sec_db``, ``oma_w``, ``oma_dbm``, ``p_ave_dbm``, ``extinction_ratio_db``, ``periods``, ``pattern``, ``receiver_bt4_hz``.
    """
    p = _nrz_profile(profile)
    v = {**dataclasses.asdict(settings), "cru_hz": None if jitter is None else jitter.cru_corner_mhz * 1e6}
    return _sec(p, v, timebase, sj=sj, noise=noise, seed=seed, engine=engine,
                periods=int(p.value("srs_capture_periods") if periods is None else periods))


def stress_to(closure_of, target_db: float, lo: float, hi: float, *, tol_db: float, rising: bool, max_evals: int = STRESS_MAX_EVALS) -> dict:
    """The stress x in [``lo``, ``hi``] at which ``closure_of(x)`` (an eye closure, dB) is ``target_db`` within ``tol_db``: bisection on
    log x (the noise's RMS and the filter's bandwidth are scales), ``rising`` whether the closure grows with x (the noise) or falls
    (the filter's bandwidth). Returns ``x``, ``sec_db``, ``evals`` (every ``(x, sec_db)`` measured) and ``converged``.

    Raises
    ------
    ValueError
        A range not above 0, or one whose ends do not hold the target between them (the closure at each end named).

    Examples
    --------
    >>> r = stress_to(lambda x: 10 * x, 3.4, 0.01, 1.0, tol_db=0.01, rising=True)
    >>> abs(r["sec_db"] - 3.4) <= 0.01, r["converged"]
    (True, True)
    """
    if not 0 < float(lo) < float(hi):
        raise ValueError(f"a stress's range is above 0 and rising: {lo!r} to {hi!r}")
    evals = []

    def at(x):
        v = float(closure_of(float(x)))
        evals.append((float(x), v))
        return v

    a, b = float(lo), float(hi)
    fa, fb = at(a), at(b)
    sign = 1.0 if rising else -1.0
    if not (sign * (fa - target_db) <= 0 <= sign * (fb - target_db)):
        raise ValueError(f"the eye closure does not reach {target_db:g} dB within the stress's range: {fa:.4g} dB at {a:.4g}, "
                         f"{fb:.4g} dB at {b:.4g}")
    for x, v in ((a, fa), (b, fb)):
        if abs(v - target_db) <= tol_db:
            return {"x": x, "sec_db": v, "evals": evals, "converged": True}
    while len(evals) < int(max_evals):
        mid = math.sqrt(a * b)
        v = at(mid)
        if abs(v - target_db) <= tol_db:
            return {"x": mid, "sec_db": v, "evals": evals, "converged": True}
        if sign * (v - target_db) < 0:
            a = mid
        else:
            b = mid
    x, v = min(evals, key=lambda e: abs(e[1] - target_db))
    return {"x": x, "sec_db": v, "evals": evals, "converged": False}


def _nrz_profile(profile) -> Profile:
    p = stressed_rx_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "sec_db" not in p.parameters:
        raise ProfileConflict("give an NRZ stressed receiver profile, whose signal is calibrated to a stressed eye closure (SEC), or its "
                              "name (OCI-1.0-200G-NRZ); a PAM4 profile's is calibrated to SECQ, by calibrate_stressed_signal")
    return p


@runs_already_tracked                     # a test's applied stress, tracked by the test
def calibrate_nrz_stressed_signal(profile, *, jitter: str | None = None, sj_hz: float | None = None,
                                  loop_bandwidth_hz: float | None = None, timebase: TimeBase | None = None,
                                  wavelength_nm: float | None = None, seeds=None, periods: int | None = None,
                                  engine=None) -> NrzStressedSignal:
    """The stressed signal of an NRZ stressed receiver profile, calibrated to its stressed eye closure (the steps of IEEE Std
    802.3-2022 95.8.8.2, in paraphrase, with the profile's numbers):

    1. the extinction ratio at the profile's least (``srs_er_min_db``), from the linear E/O converter's drive in closed form,
       d = (r - 1) / (r + 1);
    2. every other stress off, the low-pass filter's bandwidth that closes the eye by ``srs_isi_sec_db``, the least 95.8.8.2 asks of
       it. The pattern is fixed, so with no noise one capture is every capture;
    3. with ``jitter``, the sinusoid on at the mask's amplitude, at a frequency from 50 MHz up;
    4. the Gaussian noise that brings the closure, the mean over ``seeds``, to the profile's total ``sec_db``. The total is met, not
       exceeded beyond ``sec_tolerance_db``: with the sinusoid on the noise fills only what the filter and the sinusoid leave.

    Parameters
    ----------
    profile : Profile or str
        An NRZ profile of :mod:`linkelf.profiles.stressed_rx` (``"OCI-1.0-200G-NRZ"``).
    jitter : str, optional
        None, the default: no sinusoidal jitter, the OCI's own test. A name of the profile's ``jitter_methods``: the signal of a test
        with that clause's sinusoidal jitter; its closure is then read on that clause's clock recovery.
    sj_hz : float, optional
        The sinusoid's frequency while calibrating; default the profile's ``sj_default_hz``.
    loop_bandwidth_hz : float, optional
        The receiver's loop bandwidth, for the calibration window's top, 10 times it.
    timebase : TimeBase, optional
        Default the profile's rate and ``samples_per_ui``.
    wavelength_nm : float, optional
        Default the interface's first channel.
    seeds : sequence of int, optional
        The noise's; default the profile's ``srs_seeds``.
    periods : int, optional
    engine : TimeDomainEngine, optional

    Returns
    -------
    NrzStressedSignal

    Raises
    ------
    ProfileConflict
        A profile whose signal is not calibrated to SEC.
    KeyError
        A jitter method the profile does not hold.
    ValueError
        A sinusoid outside the calibration's window, or given with no method; no seed; a stress whose range does not reach its
        target.

    Examples
    --------
    >>> calibrate_nrz_stressed_signal("OCI-1.0-200G-NRZ", jitter="802.3-2022-95", sj_hz=1e6)
    Traceback (most recent call last):
    ...
    ValueError: OCI-1.0-200G-NRZ: the sinusoidal jitter is at 50 MHz or above while the signal is calibrated, not 1 MHz
    """
    from linkelf.core.analysis.optical.tdec import eye_jitter_ui
    from linkelf.profiles.tdec import tdec_profile

    p = _nrz_profile(profile)
    baud = float(p.value("baud_gbd")) * 1e9
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=int(p.value("samples_per_ui"))) if timebase is None else timebase
    seeds = tuple(int(s) for s in (p.value("srs_seeds") if seeds is None else seeds))
    if not seeds:
        raise ValueError("the stressed signal's calibration needs at least one seed")
    periods = int(p.value("srs_capture_periods") if periods is None else periods)
    method = None if jitter is None else jitter_method(p, jitter)
    if method is None and sj_hz is not None:
        raise ValueError(f"{p.name}: a sinusoid's frequency with no jitter method: name one of {sorted(p.value('jitter_methods'))}")
    f_sj, pp = 0.0, 0.0
    if method is not None:
        f_sj = float(p.value("sj_default_hz") if sj_hz is None else sj_hz)
        low, top = float(p.value("sj_calibration_hz")["low_hz"]), p.value("sj_calibration_hz")["high_lb_multiple"]
        if f_sj < low:
            raise ValueError(f"{p.name}: the sinusoidal jitter is at {low / 1e6:g} MHz or above while the signal is calibrated, not "
                             f"{f_sj / 1e6:g} MHz")
        if loop_bandwidth_hz is not None and f_sj > max(low, float(top) * float(loop_bandwidth_hz)):
            raise ValueError(f"{p.name}: the sinusoidal jitter is at most {top} times the receiver's loop bandwidth while the signal is "
                             f"calibrated, {float(top) * float(loop_bandwidth_hz) / 1e6:g} MHz, not {f_sj / 1e6:g} MHz")
        pp = method.amplitude_ui(f_sj)
    if wavelength_nm is None:
        wavelength_nm = tdec_profile(p.value("tdec_profile")).value("wavelengths_nm")["A"][0][1]
    target, isi, tol = (float(p.value(k)) for k in ("sec_db", "srs_isi_sec_db", "sec_tolerance_db"))
    r = 10.0 ** (float(p.value("srs_er_min_db")) / 10.0)
    d = (r - 1.0) / (r + 1.0)
    v = {"drive_v": d, "lpf_bw_hz": baud, "noise_rms_v": 0.0, "si_amplitude_v": 0.0, "si_hz": 0.0, "sj_pp_ui": pp, "sj_hz": f_sj,
         "power_dbm": 0.0, "wavelength_nm": float(wavelength_nm), "noise_band_hz": float(p.value("noise_band_baud")) * baud,
         "cru_hz": None if method is None else method.cru_corner_mhz * 1e6}

    def read(change, seed=seeds[0], **kw):
        return _sec(p, {**v, **change}, tb, seed=seed, periods=periods, engine=engine, **kw)

    def mean(x):
        return float(np.mean([read({"noise_rms_v": x}, sd)["sec_db"] for sd in seeds]))

    lpf = stress_to(lambda f: read({"lpf_bw_hz": f}, noise=False, sj=False)["sec_db"], isi, _LPF_RANGE[0] * baud, _LPF_RANGE[1] * baud,
                    tol_db=tol, rising=False)
    v["lpf_bw_hz"] = lpf["x"]
    noise = stress_to(mean, target, 1e-4 * d, 0.5 * d, tol_db=tol, rising=True)
    v["noise_rms_v"] = noise["x"]
    each = {sd: read({}, sd, jitter=True) for sd in seeds}
    eyes = [e["on_clock"] for e in each.values()]
    first = each[seeds[0]]
    sec_db = float(np.mean([e["sec_db"] for e in each.values()]))
    q = {"sec_db": sec_db, "sec_seeds_db": {sd: float(e["sec_db"]) for sd, e in each.items()}, "sec_isi_db": lpf["sec_db"],
         "extinction_ratio_db": first["extinction_ratio_db"], "oma_outer_dbm": first["oma_dbm"], "average_power_dbm": first["p_ave_dbm"],
         "sj_pp_ui": pp, "sj_hz": f_sj}
    if all(e is not None for e in eyes):
        q.update(j2_ui=eye_jitter_ui(eyes, 1e-2), j4_ui=eye_jitter_ui(eyes, 1e-4),
                 jitter_crossings=int(sum(T._crossing_times(e)[0].size for e in eyes)))
    src = {k: p.parameters[k].source for k in ("sec_db", "srs_isi_sec_db", "srs_er_min_db")}
    er_tol = 0.05
    checks = (_check("sec_db", "target", target, sec_db, tol - abs(sec_db - target), src["sec_db"]),
              _check("sec_isi_db", "target", isi, lpf["sec_db"], tol - abs(lpf["sec_db"] - isi), src["srs_isi_sec_db"]),
              _check("extinction_ratio_db", "target", p.value("srs_er_min_db"), first["extinction_ratio_db"],
                     er_tol - abs(first["extinction_ratio_db"] - float(p.value("srs_er_min_db"))), src["srs_er_min_db"]))
    steps = ({"step": "filter", "evals": lpf["evals"], "converged": lpf["converged"]},
             {"step": "noise", "evals": noise["evals"], "converged": noise["converged"]})
    ok = all(c.passed for c in checks) and lpf["converged"] and noise["converged"]
    v.pop("cru_hz")
    return NrzStressedSignal(p.name, StressSettings(**v), tb, method, q, checks, steps, "calibrated" if ok else "not calibrated")


# ------------------------------------------------------------------------------------------------------------- calibration


@dataclass(frozen=True)
class StressedSignal:
    """A calibrated stressed receiver conformance test signal (:func:`calibrate_stressed_signal`).

    Attributes
    ----------
    profile : str
        The stressed receiver profile.
    settings : StressSettings
    timebase : TimeBase
    secq : TdecqRun
        The last :func:`~linkelf.system.tdecq.run_tdecq` of the calibration, at ``settings``: SECQ is its TECQ capture's TDECQ.
    quantities : mapping of str to float
        ``secq_db``, ``secq_less_ceq_db``, ``ceq``, ``extinction_ratio_db``, ``transition_time_ps``, ``rin_db_per_hz`` with
        ``rin_noise_bandwidth_hz`` (the B or BW it is read over, of the measuring system's filter as the run has it) and
        ``rin_noise_bandwidth_analog_hz`` (the analog response's, for reference; :func:`source_rin`, Notes),
        ``oma_outer_dbm`` and ``average_power_dbm`` (of the source, on the SECQ capture), ``sj_pp_ui`` (set), ``sj_measured_pp_ui``
        (on the square wave, None when not measured), and with a hit ratio ``overshoot_pct``, ``undershoot_pct``,
        ``power_excursion_dbm`` (this last at the receive table's stressed receiver sensitivity).
    checks : tuple of Check
        Each condition of the calibration against its target or limit.
    steps : tuple of dict
        What each step set and measured, in order.
    verdict : str
        ``"calibrated"`` when every check passed, else ``"not calibrated"``.
    overrides, warnings : tuple of str
    """

    profile: str
    settings: StressSettings
    timebase: TimeBase
    secq: TdecqRun
    quantities: Mapping[str, float]
    checks: tuple
    steps: tuple
    verdict: str
    overrides: tuple = ()
    warnings: tuple = ()

    @property
    def link(self) -> Link:
        """The calibrated source, every stress on."""
        return source_link(self.settings, self.timebase)

    @property
    def secq_db(self) -> float:
        return float(self.quantities["secq_db"])


def _check(quantity, bound, limit, measured, margin, source, proven=True) -> Check:
    return Check(quantity, bound, float(limit), float(measured), float(margin), bool(margin >= 0), source, proven)


def _drive_for_extinction(drive: float, measured_db: float, target_db: float) -> float:
    """The drive that takes the linear E/O converter's extinction ratio from ``measured_db`` to ``target_db``: its levels' ratio
    (1 + d) / (1 - d) times the correction 10^((target - measured) / 10), solved for d (what the filters and the reference receiver
    take from the ratio scales with it)."""
    r = 10 ** ((float(target_db) - float(measured_db)) / 10)
    return float((drive * (r + 1) + (r - 1)) / ((r - 1) * drive + (r + 1)))


def calibrate_stressed_signal(profile, *, sj_hz: float | None = None, si_hz: float | None = None, loop_bandwidth_hz: float | None = None,
                              samples_per_ui: int | None = None, lane: int = 0, engine=None, seed: int = 0, stimulus: Stimulus | None = None,
                              periods: int | None = None, settle_periods: int | None = None, verify_sj: bool = True,
                              max_evals: int = 12, rin_method: str | None = None) -> StressedSignal:
    """The stressed receiver conformance test signal of a profile, calibrated (IEEE Std 802.3-2022 121.8.10.2; module notes).

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile (:mod:`linkelf.profiles.stressed_rx`).
    sj_hz : float, optional
        The sinusoidal jitter's frequency while calibrating; default the profile's ``sj_default_hz`` (50 MHz). Below the window of
        121.8.10.2 (50 MHz), or above 10 times ``loop_bandwidth_hz`` when it is given, it warns.
    si_hz : float, optional
        The interferer's frequency; default the profile's ``si_frequency_default_hz``. Outside the clause's range: refused.
    loop_bandwidth_hz : float, optional
        LB, the receiver's clock recovery bandwidth, for the window's top.
    samples_per_ui : int, optional
        Default the profile's (32).
    lane : int, default 0
        The lane whose wavelength the source takes (the middle of its range).
    engine : TimeDomainEngine, optional
    seed : int, default 0
    stimulus : Stimulus, optional
        The pattern SECQ is measured on; default the TDECQ profile's (SSPRQ). Another one is recorded as an override.
    periods, settle_periods : int, optional
        As :func:`~linkelf.system.tdecq.run_tdecq`'s.
    verify_sj : bool, default True
        Measure the sinusoidal jitter on the square wave against a clean clock (one more run).
    max_evals : int, default 12
        Measurements per solved step.
    rin_method : {"52.9.6", "equation_180_21"}, optional
        How step 4 and the checks read RIN (:func:`source_rin`); default the profile's (``rin_method``: 52.9.6 for the 2022
        clauses, Equation (180-21) for the drafts). Another one is recorded as an override.

    Returns
    -------
    StressedSignal

    Raises
    ------
    ProfileConflict
        A profile that is not a stressed receiver profile.
    ValueError
        An interferer's frequency outside the clause's range; a sinusoidal jitter frequency where the mask states nothing; a
        source too slow for the transition time even without a filter; an unknown RIN method.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    tp = _secq_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    m = int(p.value("samples_per_ui") if samples_per_ui is None else samples_per_ui)
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=m)
    warnings, overrides, steps = [], [], []
    method = _rin_method(p, rin_method)
    if method != p.value("rin_method"):
        overrides.append(f"RIN by {method} in place of the profile's {p.value('rin_method')} ({p.parameters['rin_method'].source})")
    pattern = Stimulus(str(tp.value("tdecq_pattern"))) if stimulus is None else stimulus
    if stimulus is not None and stimulus.pattern.upper() != str(tp.value("tdecq_pattern")).upper():
        overrides.append(f"SECQ pattern {stimulus.pattern} in place of {tp.value('tdecq_pattern')}: no compliance claim")
    if pattern_period(pattern) is None:
        raise ValueError(f"SECQ is measured on whole periods of a pattern; {pattern.pattern!r} does not repeat")
    periods = int(tp.value("capture_periods") if periods is None else periods)
    settle = int(tp.value("settle_periods") if settle_periods is None else settle_periods)
    lanes = tp.value("lane_wavelengths_nm")
    if not 0 <= int(lane) < len(lanes):
        raise ValueError(f"lane {lane}: the profile has lanes 0 to {len(lanes) - 1}")
    lam = 0.5 * (float(lanes[int(lane)][0]) + float(lanes[int(lane)][1]))
    # the interferer and the jitter
    si_hz = float(p.value("si_frequency_default_hz") if si_hz is None else si_hz)
    lo, hi = p.value("si_frequency_hz")
    if not (si_hz > float(lo) and (hi is None or si_hz < float(hi))):
        raise ValueError(f"{p.name}: the interferer's frequency is above {float(lo):g} Hz" + ("" if hi is None else f" and below {float(hi):g} Hz")
                         + f" ({p.parameters['si_frequency_hz'].source}), not {si_hz:g}")
    sj_hz = float(p.value("sj_default_hz") if sj_hz is None else sj_hz)
    sj_pp = sinusoidal_jitter(p, sj_hz)
    window = p.value("sj_calibration_hz")
    if sj_hz < float(window["low_hz"]) or (loop_bandwidth_hz is not None and sj_hz > float(window["high_lb_multiple"]) * float(loop_bandwidth_hz)):
        warnings.append(f"the sinusoidal jitter's frequency {sj_hz:g} Hz is outside the calibration window of 121.8.10.2 (from "
                        f"{float(window['low_hz']):g} Hz to {window['high_lb_multiple']} times the loop bandwidth)")
    # step 2: the extinction ratio
    er_target, er_tol = float(p.value("srs_er_min_db")), float(p.value("er_tolerance_db"))
    oma_target = float(p.value("srs_oma_max_dbm"))
    ratio = 10 ** (er_target / 10)
    drive = (ratio - 1) / (ratio + 1)
    power = oma_target + 6.0 - 10 * np.log10(drive)            # the source's OMA 6 dB above the test's: an attenuator sets it
    band = float(p.value("noise_band_baud")) * baud
    st = StressSettings(drive, None, 0.0, 0.0, si_hz, sj_pp, sj_hz, float(power), lam, band)
    kw = dict(engine=engine, seed=seed, pattern=pattern, periods=periods, settle=settle)

    def clean(s):
        return _capture(source_link(s, tb, sj=False, si=False, noise=False), tp, **kw)

    def er_of(c):
        p3, p0 = T.outer_levels(c)
        return float(10 * np.log10(p3 / p0))

    def set_er(s, label):
        er = er_of(clean(s))
        for _ in range(4):
            if abs(er - er_target) <= er_tol / 2:
                break
            s = dataclasses.replace(s, drive_v=_drive_for_extinction(s.drive_v, er, er_target))
            er = er_of(clean(s))
        steps.append({"step": label, "set": {"drive_v": s.drive_v}, "measured": {"extinction_ratio_db": er}})
        return s, er

    st, er = set_er(st, "extinction ratio")
    # step 3: the low-pass filter, the transition time at the table's maximum
    tt_max, tt_tol = float(p.value("srs_transition_time_max_ps")), float(p.value("transition_tolerance_ps"))
    ui_ps = 1e12 / baud

    def tt_of(bw):
        return S.transition_time(clean(dataclasses.replace(st, lpf_bw_hz=bw))).time_ui * ui_ps

    tt0 = S.transition_time(clean(st)).time_ui * ui_ps
    if tt0 > tt_max:
        raise ValueError(f"{p.name}: with no filter the source's transition time is {tt0:.2f} ps, above {tt_max:g} ps: the reference "
                         "receiver alone is slower than the table allows")
    # the transition time falls as the bandwidth grows: solve on its negative, increasing
    bw, neg_tt, n = _solve(lambda b: -tt_of(b), 0.25 * baud, 0.5 * baud, -(tt_max - tt_tol / 2), tt_tol / 2, max_evals=max_evals,
                           limit=8.0 * baud, log=True)
    st = dataclasses.replace(st, lpf_bw_hz=float(bw))
    steps.append({"step": "low-pass filter", "set": {"lpf_bw_hz": bw}, "measured": {"transition_time_ps": -neg_tt,
                                                                                     "without_filter_ps": tt0}, "evaluations": n})
    st, er = set_er(st, "extinction ratio again, with the filter")
    # step 4: the noise, at the RIN target
    rin_max, margin = float(p.value("srs_rin_max_db_per_hz")), float(p.value("rin_margin_db"))
    rin_target = rin_max - margin

    def rin_of(sigma):
        return _rin(p, tp, dataclasses.replace(st, noise_rms_v=float(sigma)), tb, kw, method).rin_db_per_hz

    floor = rin_of(0.0)
    if floor >= rin_target:
        sigma, rin, n = 0.0, floor, 1
        warnings.append(f"RIN_xOMA without noise is {floor:.2f} dB/Hz, at or above the target {rin_target:g}: no noise is added")
    else:
        sigma0 = 0.01 * st.drive_v
        sigma, rin, n = _solve(rin_of, sigma0 / 8, sigma0, rin_target, 0.1, max_evals=max_evals, limit=0.2, log=True)
    st = dataclasses.replace(st, noise_rms_v=float(sigma))
    steps.append({"step": "noise", "set": {"noise_rms_v": sigma}, "measured": {"rin_db_per_hz": rin, "rin_without_noise": floor},
                  "evaluations": n + 1, "rin_method": method})
    # step 5: the interferer, for SECQ, with the jitter and the noise on
    secq_target, secq_tol = float(p.value("secq_db")), float(p.value("secq_tolerance_db"))
    runs = {}

    def secq_of(s):
        r = run_tdecq(source_link(s, tb), tp, corners=(), tecq=True, stimulus=stimulus, periods=periods, settle_periods=settle,
                      seed=seed, engine=engine)
        runs[s] = r
        return float(r.values["tdecq"].results[TECQ].tdecq_db)

    room = 1.0 - st.drive_v - 5.0 * st.noise_rms_v - 1e-6          # the interferer's peak the E/O converter's range leaves
    s0 = secq_of(st)
    if s0 > secq_target + secq_tol:                                # over-stressed with no interferer: a wider filter, then less noise
        wide, s_val, n = _solve(lambda b: -secq_of(dataclasses.replace(st, lpf_bw_hz=b)), st.lpf_bw_hz, 2 * st.lpf_bw_hz,
                                -secq_target, secq_tol, max_evals=max_evals, limit=8.0 * baud, log=True)
        s_val = -s_val
        st = dataclasses.replace(st, lpf_bw_hz=float(wide))
        steps.append({"step": "filter widened for SECQ", "set": {"lpf_bw_hz": wide}, "measured": {"secq_db": s_val,
                                                                                                   "without_interferer": s0},
                      "evaluations": n})
        if s_val > secq_target + secq_tol:
            sig, s_val, n = _solve(lambda x: secq_of(dataclasses.replace(st, noise_rms_v=x)), 0.0, st.noise_rms_v, secq_target,
                                   secq_tol, max_evals=max_evals)
            st = dataclasses.replace(st, noise_rms_v=float(sig))
            steps.append({"step": "noise lowered for SECQ", "set": {"noise_rms_v": sig}, "measured": {"secq_db": s_val}, "evaluations": n})
    elif s0 < secq_target - secq_tol:
        a, s_val, n = _solve(lambda x: secq_of(dataclasses.replace(st, si_amplitude_v=x)), 0.0, min(0.02, room), secq_target, secq_tol,
                             max_evals=max_evals, limit=room)
        st = dataclasses.replace(st, si_amplitude_v=float(a))
        steps.append({"step": "interferer", "set": {"si_amplitude_v": a}, "measured": {"secq_db": s_val, "without_interferer": s0},
                      "evaluations": n + 1})
    else:
        steps.append({"step": "interferer", "set": {"si_amplitude_v": 0.0}, "measured": {"secq_db": s0}, "evaluations": 1})
    run = runs.get(st)
    if run is None:
        secq_of(st)
        run = runs[st]
    # step 6: the checks
    return _measure(p, tp, st, tb, run, kw=kw, verify_sj=verify_sj, steps=steps, warnings=warnings, overrides=overrides,
                    rin_method=method)


def _measure(p: Profile, tp: Profile, st: StressSettings, tb: TimeBase, run: TdecqRun, *, kw, verify_sj, steps=(), warnings=(),
             overrides=(), rin_method: str | None = None) -> StressedSignal:
    """A source at ``st`` measured against its profile's conditions: SECQ from ``run`` (its :func:`run_tdecq` without the test
    fiber), the transition time and RIN on captures of the same source with stresses off, the sinusoidal jitter on the square wave."""
    rep = run.values["tdecq"]
    res = rep.results[TECQ]
    secq_target, secq_tol = float(p.value("secq_db")), float(p.value("secq_tolerance_db"))
    er_target, er_tol = float(p.value("srs_er_min_db")), float(p.value("er_tolerance_db"))
    tt_max, rin_max = float(p.value("srs_transition_time_max_ps")), float(p.value("srs_rin_max_db_per_hz"))
    sj_pp = sinusoidal_jitter(p, st.sj_hz)
    q = {"secq_db": float(res.tdecq_db), "secq_less_ceq_db": float(res.tdecq_less_ceq_db), "ceq": float(res.ceq),
         "extinction_ratio_db": float(rep.quantities["extinction_ratio_db"]), "oma_outer_dbm": float(rep.quantities["oma_outer_dbm"]),
         "average_power_dbm": float(rep.quantities["average_power_dbm"]), "sj_pp_ui": float(st.sj_pp_ui), "sj_hz": float(st.sj_hz),
         "si_hz": float(st.si_hz), "si_pp_over_oma": st.si_amplitude_v / st.drive_v, "noise_rms_over_oma": st.noise_rms_v / (2 * st.drive_v),
         "lpf_bw_hz": float(st.lpf_bw_hz) if st.lpf_bw_hz else np.nan}
    clean = _capture(source_link(st, tb, sj=False, si=False, noise=False), tp, **kw)
    q["transition_time_ps"] = S.transition_time(clean).time_ui * tb.ui_s * 1e12
    method = _rin_method(p, rin_method)
    rin = _rin(p, tp, st, tb, kw, method)
    q["rin_db_per_hz"] = rin.rin_db_per_hz
    q["rin_noise_bandwidth_hz"], q["rin_noise_bandwidth_analog_hz"] = rin.noise_bandwidth_hz, rin.noise_bandwidth_analog_hz
    shift = float(p.value("srs_oma_max_dbm")) - q["oma_outer_dbm"]           # the excursion at the test's OMA
    for k in ("overshoot_pct", "undershoot_pct"):
        q[k] = float(rep.quantities.get(k, np.nan))
    q["power_excursion_dbm"] = float(rep.quantities.get("power_excursion_dbm", np.nan)) + shift
    q["sj_measured_pp_ui"] = _measured_sj(st, tb, tp, kw["engine"], kw["seed"]) if verify_sj else None
    chk = [_check("secq_db", "within", secq_target, q["secq_db"], secq_tol - abs(q["secq_db"] - secq_target),
                  p.parameters["secq_db"].source),
           _check("extinction_ratio_db", "within", er_target, q["extinction_ratio_db"], er_tol - abs(q["extinction_ratio_db"] - er_target),
                  f"{p.parameters['srs_er_min_db'].source}; {p.value('srs_er_rule')}"),
           _check("transition_time_ps", "max", tt_max, q["transition_time_ps"], tt_max - q["transition_time_ps"],
                  p.parameters["srs_transition_time_max_ps"].source),
           _check("rin_xoma_db_per_hz", "max", rin_max, q["rin_db_per_hz"], rin_max - q["rin_db_per_hz"],
                  f"{p.parameters['srs_rin_max_db_per_hz'].source} ({p.value('srs_rin_strength')}; "
                  + (p.parameters['rin_method'].source if method == p.value("rin_method") else f"RIN by {method}, an override")
                  + ")"),
           _check("sj_pp_ui", "within", sj_pp, q["sj_pp_ui"], 1e-9 * sj_pp - abs(q["sj_pp_ui"] - sj_pp),
                  f"{p.parameters['jtol_mask'].source} at {st.sj_hz:g} Hz")]
    lo, hi = p.value("si_frequency_hz")
    inside = st.si_hz > float(lo) and (hi is None or st.si_hz < float(hi))
    chk.append(Check("si_hz", "range", float(lo), float(st.si_hz), float(st.si_hz - float(lo)) if inside else -1.0, inside,
                     p.parameters["si_frequency_hz"].source))
    if q["sj_measured_pp_ui"] is not None:
        chk.append(_check("sj_measured_pp_ui", "within", sj_pp, q["sj_measured_pp_ui"], 0.03 * sj_pp - abs(q["sj_measured_pp_ui"] - sj_pp),
                          "IEEE Std 802.3-2022 121.8.10.2: measured on the square wave against a clean clock; LinkElf's tolerance 3 %"))
    if p.value("secq_less_ceq_max_db") is not None:
        lim = float(p.value("secq_less_ceq_max_db"))
        chk.append(_check("secq_less_ceq_db", "max", lim, q["secq_less_ceq_db"], lim - q["secq_less_ceq_db"],
                          p.parameters["secq_less_ceq_max_db"].source))
    for k, name in (("srs_overshoot_max_pct", "overshoot_pct"), ("srs_overshoot_max_pct", "undershoot_pct"),
                    ("srs_power_excursion_max_dbm", "power_excursion_dbm")):
        if p.value(k) is not None:
            lim = float(p.value(k))
            chk.append(_check(name, "max", lim, q[name], lim - q[name] if np.isfinite(q[name]) else -np.inf, p.parameters[k].source))
    verdict = "calibrated" if all(c.passed for c in chk) else "not calibrated"
    return StressedSignal(p.name, st, tb, run, q, tuple(chk), tuple(steps), verdict, tuple(overrides) + tuple(p.replaced), tuple(warnings))


def measure_stressed_signal(profile, settings: StressSettings, *, samples_per_ui: int | None = None, engine=None, seed: int = 0,
                            stimulus: Stimulus | None = None, periods: int | None = None, settle_periods: int | None = None,
                            verify_sj: bool = True, rin_method: str | None = None) -> StressedSignal:
    """A stressed source at settings given, measured against its profile's conditions without calibrating it (step 6 of
    :func:`calibrate_stressed_signal`): its SECQ by :func:`~linkelf.system.tdecq.run_tdecq` without the test fiber, its extinction
    ratio, transition time, RIN and sinusoidal jitter, each a check. A source of the user's own settings, or a calibration's again.

    Parameters
    ----------
    profile : Profile or str
    settings : StressSettings
    samples_per_ui, engine, seed, stimulus, periods, settle_periods, verify_sj, rin_method
        As :func:`calibrate_stressed_signal`'s.

    Returns
    -------
    StressedSignal
        With no steps.

    Raises
    ------
    ValueError
        A sinusoidal jitter frequency where the mask states nothing.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    tp = _secq_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=int(p.value("samples_per_ui") if samples_per_ui is None else samples_per_ui))
    sinusoidal_jitter(p, settings.sj_hz)
    pattern = Stimulus(str(tp.value("tdecq_pattern"))) if stimulus is None else stimulus
    overrides = []
    method = _rin_method(p, rin_method)
    if method != p.value("rin_method"):
        overrides.append(f"RIN by {method} in place of the profile's {p.value('rin_method')} ({p.parameters['rin_method'].source})")
    if stimulus is not None and stimulus.pattern.upper() != str(tp.value("tdecq_pattern")).upper():
        overrides.append(f"SECQ pattern {stimulus.pattern} in place of {tp.value('tdecq_pattern')}: no compliance claim")
    periods = int(tp.value("capture_periods") if periods is None else periods)
    settle = int(tp.value("settle_periods") if settle_periods is None else settle_periods)
    run = run_tdecq(source_link(settings, tb), tp, corners=(), tecq=True, stimulus=stimulus, periods=periods, settle_periods=settle,
                    seed=seed, engine=engine)
    kw = dict(engine=engine, seed=seed, pattern=pattern, periods=periods, settle=settle)
    return _measure(p, tp, settings, tb, run, kw=kw, verify_sj=verify_sj, overrides=overrides, rin_method=method)


@runs_already_tracked                     # a clause's stress, already tracked
def _measured_sj(st: StressSettings, tb: TimeBase, tp: Profile, engine, seed) -> float:
    """The sinusoidal jitter on the square wave of eight threes and eight zeros against a clean clock (121.8.10.2): the source with
    its filter, no interferer and no noise, through TDECQ's O/E and oscilloscope response (no clock recovery), at least four jitter
    periods."""
    conf = configure(reference_receiver(source_link(st, tb, si=False, noise=False), tp, corner=None))
    n = max(20000, int(math.ceil(4.0 / (st.sj_hz * tb.ui_s))))
    res = engine.run(conf, Stimulus("symbols", symbols=np.r_[[3] * 8, [0] * 8]), n, seed=seed)
    _, y = res.values["outputs"][conf.link.through[-1]]
    return S.tone_jitter_pp(np.asarray(y)[64 * tb.samples_per_ui:], tb.samples_per_ui, st.sj_hz, 1.0 / tb.ui_s)


# ------------------------------------------------------------------------------------------------------------- the test


@dataclass(frozen=True)
class AggressorLane:
    """An aggressor lane of a stressed receiver test: another lane's transmitter at the clause's aggressor OMA, and the path by
    which its light or current reaches the lane under test (the crosstalk the receiver under test has).

    Attributes
    ----------
    tx : Link
        Its transmitter, the through path ending in an optical field; block names of its own.
    coupling : tuple of Block
        From its light to where it joins the lane under test (a photodetector and a gain for electrical crosstalk; an attenuation
        for a demultiplexer's leak), in signal order.
    join_before : str
        The receiver's block whose input it joins.
    oma_dbm : float, optional
        The transmitter's own OMA; default measured on its capture through the reference receiver without the test fiber.
    """

    tx: Link
    coupling: tuple
    join_before: str
    oma_dbm: float | None = None


@dataclass(frozen=True)
class StressedRxRun(Result):
    """What :func:`run_stressed_receiver` gives: a :class:`~linkelf.engines.base.Result` with the links it ran.

    ``values``: ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"``, over the lanes under test), ``verdicts`` (per lane),
    ``family`` (``"ber"`` or ``"bler"``), and per lane ``ber`` and ``ber_check`` (the BER family) or ``error_ratio`` (an
    :class:`~linkelf.core.analysis.error_ratio.ErrorRatioReport`, the BLER family), ``decided`` and ``sent`` (aligned, from the first UI
    counted); ``held`` and ``needed`` (bits, or test blocks, the run held and an error-free run needs to prove a pass), ``inputs``
    (checks of the test's signal against the receive table), ``oma_dbm``, ``voa_db``, ``sj_hz``, ``sj_pp_ui``, ``precoding``,
    ``pattern``, ``symbols``. The BLER family also gives, per lane, what a run that is not failing is reported with (:func:`bler_figures`): ``bler_upper`` (the :class:`~linkelf.engines.timedomain.objective.Bler` objective's figure, the upper
    bound of the BLER by 174A.9.6), ``estimate`` (the extrapolated error ratio, an
    :class:`~linkelf.core.analysis.error_ratio.ErrorRatioEstimate` labelled an estimate, or None) and ``estimate_note``; and
    ``bler_limit``. An estimate never makes a verdict: ``verdict`` is the run's.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        The link of each lane, ``"lane0"`` on.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


def ber_check(bit_errors: int, bits: int, target: float, *, confidence: float = 0.99, source: str = "",
              dispersion: float = 1.0) -> tuple[Check, int]:
    """A lane's BER against a target, as a check a run of its length proves or not, and the bits an error-free run
    needs to prove a pass.

    The Clopper-Pearson interval at ``confidence`` on each side (:func:`~linkelf.core.analysis.jtol.ser_verdict`): a fail is proven when
    its lower bound is above the target, a pass when its upper bound is at or under it. The interval takes the errors as independent
    unless the count's ``dispersion`` is given (a time-domain run's ``values["error_clustering"].dispersion``):
    errors in bursts (a DFE's) make the plain interval too narrow, and with a dispersion above 1 it is widened
    (:func:`~linkelf.core.analysis.measure.clustered_interval`), so a count near the target is proven later. The dispersion is of
    the symbol errors, taken for the bits. The stressed receiver test of IEEE Std 802.3-2022 121.1.1 states its BER for errors
    random enough. A run of fewer than about 20 error events does not measure the dispersion of a receiver that propagates errors:
    the tests give the link's own there (:func:`~linkelf.core.analysis.measure.verdict_dispersion`). The bits
    needed are scaled by the dispersion given.

    Returns
    -------
    (Check, int)
        The check (``passed``: the measured BER under the target; ``proven``: the interval settles it) and the bits needed.

    Examples
    --------
    >>> c, need = ber_check(0, 10_000, 2.4e-4)
    >>> c.passed, c.proven, need
    (True, False, 19186)
    >>> ber_check(40, 10_000, 2.4e-4)[0].proven, ber_check(0, 30_000, 2.4e-4)[0].proven
    (True, True)
    >>> ber_check(8, 10_000, 2.4e-4)[0].proven, ber_check(8, 10_000, 2.4e-4, dispersion=3.0)[0].proven          # bursts of three
    (True, False)
    >>> ber_check(0, 30_000, 2.4e-4, dispersion=2.0)[0].proven, ber_check(0, 30_000, 2.4e-4, dispersion=2.0)[1]
    (False, 38372)
    """
    k, n, t = int(bit_errors), int(bits), float(target)
    if n < 1 or k < 0 or k > n:
        raise ValueError(f"a BER is of 0 to {n} errors in at least one bit, not {k} in {n}")
    if not 0.0 < t < 1.0:
        raise ValueError(f"the target is a ratio in (0, 1), not {target!r}")
    alpha = 1.0 - float(confidence)
    if not 0.0 < alpha < 0.5:
        raise ValueError("confidence is in (0.5, 1)")
    measured = k / n
    said = ser_verdict(k, n, t, alpha, dispersion=dispersion)
    passed = measured < t
    need = int(math.ceil(max(float(dispersion), 1.0) * math.log(alpha) / math.log1p(-t)))
    return Check("ber", "max", t, measured, t - measured, passed, source, said == ("pass" if passed else "fail")), need


def _overall(verdicts) -> str:
    v = list(verdicts)
    if "fail" in v:
        return "fail"
    return "not proven" if "not proven" in v else "pass"


def _either(mask: str, per_lane: str) -> str:
    """The verdict of a test that may use 174A.9.5 or 174A.9.6: a pass when either proves one, a fail when both prove one."""
    if "pass" in (mask, per_lane):
        return "pass"
    return "fail" if mask == per_lane == "fail" else "not proven"


def _join(src: Link, tail: Sequence, rx: Link) -> Link:
    """``src``'s blocks, then ``tail``, then ``rx``'s through path: a new link (names must differ)."""
    taken = set(src.blocks) & set(rx.blocks) | {b.name for b in tail} & (set(src.blocks) | set(rx.blocks))
    if taken:
        raise LinkError(f"block names taken twice by the source and the receiver: {sorted(taken)}")
    blocks = {**src.blocks, **{b.name: b for b in tail}, **rx.blocks}
    return dataclasses.replace(rx, blocks=blocks, through=tuple(src.through) + tuple(b.name for b in tail) + tuple(rx.through),
                               aggressors=list(rx.aggressors), routes=list(rx.routes))


def stressed_receiver_link(signal: StressedSignal | NrzStressedSignal, rx: Link, *, voa_db: float, sj_hz: float | None = None,
                           precoding: bool | None = None, aggressors: Sequence[tuple[AggressorLane, float]] = ()) -> Link:
    """The link of one lane's stressed receiver test: the calibrated source (its sinusoidal jitter at ``sj_hz`` with the mask's
    amplitude there), an attenuator (``srs_voa``) and the receiver under test, with each aggressor lane (and its attenuator's loss)
    as a crosstalk path.

    Raises
    ------
    LinkError
        A receiver that does not start on the field or does not end in a decision; names taken twice.
    """
    first, end = rx.blocks[rx.through[0]], rx.blocks[rx.through[-1]]
    if getattr(first, "input_domain", None) != "field":
        raise LinkError(f"the receiver's first block {rx.through[0]!r} does not take the optical field: start it with a photodetector")
    if "symbols" not in getattr(end, "observables", ()):
        raise LinkError(f"the receiver's last block {rx.through[-1]!r} makes no decision: end it with a decision block")
    if not float(voa_db) >= 0:
        raise ValueError(f"the attenuator attenuates: voa_db is 0 or more, not {voa_db!r}")
    st = signal.settings
    if isinstance(signal, NrzStressedSignal):
        src = nrz_source_link(_at_frequency(signal, sj_hz), signal.timebase)
    else:
        if sj_hz is not None:
            st = dataclasses.replace(st, sj_hz=float(sj_hz), sj_pp_ui=sinusoidal_jitter(signal.profile, sj_hz))
        src = source_link(st, signal.timebase)
    link = _join(src, [OpticalAttenuator("srs_voa", float(voa_db))], rx)
    for i, (lane, loss) in enumerate(aggressors):
        voa = OpticalAttenuator(f"agg{i}_voa", float(loss))
        names = [lane.tx.blocks[n] for n in lane.tx.through] + [voa] + list(lane.coupling)
        link = link.add_aggressor(f"agg{i}", names, lane.join_before)
    if precoding is not None:
        link = with_precoding(link, precoding)
    return link


def _at_frequency(signal: NrzStressedSignal, sj_hz: float | None) -> StressSettings:
    """A two-level signal's settings with its sinusoid at ``sj_hz`` and its mask's amplitude there; as calibrated with None."""
    if sj_hz is None:
        return signal.settings
    if signal.jitter is None:
        raise ValueError(f"{signal.profile}: the signal was calibrated with no sinusoidal jitter, so a sinusoid on it would close the eye "
                         "beyond the test's total: calibrate it with a jitter method (calibrate_nrz_stressed_signal's jitter)")
    return dataclasses.replace(signal.settings, sj_hz=float(sj_hz), sj_pp_ui=signal.jitter.amplitude_ui(sj_hz))


def _aggressor_oma(lane: AggressorLane, tp: Profile, engine, seed) -> float:
    if lane.oma_dbm is not None:
        return float(lane.oma_dbm)
    if "tdecq_pattern" not in tp.parameters:
        raise ValueError("a two-level test's aggressor lane states its transmitter's OMA (oma_dbm)")
    pattern = Stimulus(str(tp.value("tdecq_pattern")))
    c = _capture(lane.tx, tp, engine=engine, seed=seed, pattern=pattern, periods=1, settle=int(tp.value("settle_periods")))
    p3, p0 = T.outer_levels(c)
    return float(10 * np.log10((p3 - p0) * 1e3))


def run_stressed_receiver(signal: StressedSignal | NrzStressedSignal, rx, *, pmd: str | None = None, oma_dbm: float | None = None, sj_hz: float | None = None,
                          precoding: bool | None = None, aggressors: Sequence[AggressorLane] = (), n_symbols: int = 100_000,
                          stimulus: Stimulus | None = None, tx_profiles=(), engine=None, seed: int = 0, mode: str | None = None,
                          skip_ui: int | None = None, settings: Mapping[str, object] | None = None) -> StressedRxRun:
    """The stressed receiver test of a receiver against its profile, through the time-domain engine (module notes).

    With an NRZ signal (:class:`NrzStressedSignal`) the sinusoidal jitter is the signal's choice: none, or its mask's amplitude at
    ``sj_hz``, where the verdict is a pass or a fail at that amplitude; one run per frequency. A sampler that wraps its offset into one
    UI then follows the clock for the run (:func:`~linkelf.system.link_analysis.following_sampler`).

    Parameters
    ----------
    signal : StressedSignal or NrzStressedSignal
        The calibrated conformance signal (:func:`calibrate_stressed_signal`, :func:`calibrate_nrz_stressed_signal`).
    rx : Link or sequence of Link
        The receiver under test, one link per lane under test: its through path from a block that takes the field (a photodetector)
        to one that decides.
    pmd : str, optional
        The PMD under test, for the BLER family's p (one of the profile's ``error_ratio_pmds``); default the first.
    oma_dbm : float, optional
        The OMA at the receiver; default the receive table's stressed receiver sensitivity. An attenuator after the source sets it.
    sj_hz : float, optional
        The sinusoidal jitter's frequency for the test, its amplitude the mask's there; default the calibration's. Refused on an NRZ
        signal calibrated with none.
    precoding : bool, optional
        The lane precoded at both ends (Clauses 180 to 183 enable it when the receiver requests it); None: the links as they are.
    aggressors : sequence of AggressorLane
        Each at the clause's aggressor OMA. A multi-lane PMD's test has them; with none, the run warns.
    n_symbols : int, default 100,000
        Symbols per lane's run.
    stimulus : Stimulus, optional
        Default the profile's test pattern (PRBS31Q); for Clauses 182 and 183, whose pattern goes through the Inner FEC, give one (the
        run then makes no compliance claim).
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the receiver's design profile).
    engine : TimeDomainEngine, optional
    seed : int, default 0
        Lane i runs with ``seed + i``.
    mode : {"open_loop", "closed_loop"}, optional
        Default closed loop when a link has routes (a clock recovery, a live adaptation).
    skip_ui : int, optional
        As the engine's.
    settings : mapping of str to object, optional
        The receiver's settings by ``"block.setting"``, a clock recovery's detector gain and start among them; default the blocks' own.

    Returns
    -------
    StressedRxRun

    Raises
    ------
    ProfileConflict
        Precoding asked of a clause that has none; a PMD not in the profile; a pattern this builder does not send and no stimulus.
    ValueError
        An OMA the source cannot reach (above its own); no lane.
    LinkError
        As :func:`stressed_receiver_link`; a receiver whose clock recovery is not live (a locked or stated loop has
        no slew limit or slip, which the test exists to find).
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    _require_live(rx, "a stressed receiver test")
    p = _profile(signal.profile)
    nrz = isinstance(signal, NrzStressedSignal)
    tp = p if nrz else _secq_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    lanes = [rx] if isinstance(rx, Link) else list(rx)
    if not lanes:
        raise ValueError("give at least one lane's receiver")
    family = str(p.value("family"))
    if precoding and p.value("precoding") == "none":
        raise ProfileConflict(f"{p.name}: its stressed receiver test has no precoding ({p.parameters['precoding'].source})")
    oma = float(p.value("srs_oma_max_dbm") if oma_dbm is None else oma_dbm)
    voa = float(signal.quantities["oma_outer_dbm"]) - oma
    if voa < 0:
        raise ValueError(f"the source's OMA is {signal.quantities['oma_outer_dbm']:.2f} dBm: it cannot give {oma:g} dBm")
    if nrz:
        sj_pp = _at_frequency(signal, sj_hz).sj_pp_ui
        sj_hz = None if signal.jitter is None else float(signal.settings.sj_hz if sj_hz is None else sj_hz)
        if sj_pp > 0:
            lanes = [following_sampler(lane, 0.5 * sj_pp + 0.5) for lane in lanes]
    else:
        sj_hz = float(signal.settings.sj_hz if sj_hz is None else sj_hz)
        sj_pp = sinusoidal_jitter(p, sj_hz)
    overrides, warnings = list(signal.overrides), []
    name = str(p.value("srs_test_pattern"))
    if stimulus is None:
        if name not in _PATTERNS:
            raise ProfileConflict(f"{p.name}: the test pattern is {name!r} ({p.parameters['srs_test_pattern'].source}), which this builder "
                                  "does not generate: give a stimulus (the run then makes no compliance claim)")
        stimulus = _PATTERNS[name]
    elif (stimulus.pattern.upper(), stimulus.convention) != (name.upper(), None if nrz else "802.3"):
        overrides.append(f"pattern {stimulus.pattern} in place of the profile's {name}: no compliance claim")
    if oma_dbm is not None and oma != float(p.value("srs_oma_max_dbm")):
        overrides.append(f"OMA {oma:g} dBm in place of the table's {float(p.value('srs_oma_max_dbm')):g} dBm")
    agg_level = p.value("aggressor_oma_dbm")
    if aggressors and agg_level is None:
        raise ProfileConflict(f"{p.name}: its test has no aggressor lanes ({p.parameters['aggressor_oma_dbm'].source})")
    if not aggressors and agg_level is not None and not (nrz and any(lane.aggressors or lane.feeds for lane in lanes)):
        warnings.append(f"no aggressor lanes: the clause runs the other lanes at {float(agg_level):g} dBm OMA "
                        f"({p.value('aggressor_note')}); this run is of the lane alone")
    agg = [(a, _aggressor_oma(a, tp, engine, seed) - float(agg_level)) for a in aggressors]
    for i, (_, loss) in enumerate(agg):
        if loss < 0:
            raise ValueError(f"aggressor {i}: its transmitter's OMA is below the clause's {float(agg_level):g} dBm")
    # the error ratio the clause judges by
    er_args = None
    if family == "bler":
        pmds = list(p.value("error_ratio_pmds"))
        pmd = pmds[0] if pmd is None else pmd
        if pmd not in pmds:
            raise ProfileConflict(f"{p.name}: no PMD {pmd!r}; it has {pmds}")
        er_args = error_ratio_arguments(str(p.value("error_ratio_profile")), pmd)
    # the test's inputs against the receive table
    avg_dbm = float(signal.quantities["average_power_dbm"]) - voa
    inputs = [_check("average_receive_power_dbm", "max", p.value("average_receive_power_max_dbm"), avg_dbm,
                     float(p.value("average_receive_power_max_dbm")) - avg_dbm, p.parameters["average_receive_power_max_dbm"].source),
              _check("average_receive_power_dbm", "min", p.value("average_receive_power_min_dbm"), avg_dbm,
                     avg_dbm - float(p.value("average_receive_power_min_dbm")), p.parameters["average_receive_power_min_dbm"].source),
              _check("receive_oma_dbm", "max", p.value("receive_oma_max_dbm"), oma, float(p.value("receive_oma_max_dbm")) - oma,
                     p.parameters["receive_oma_max_dbm"].source),
              _check("average_receive_power_dbm", "damage", p.value("damage_threshold_dbm"), avg_dbm,
                     float(p.value("damage_threshold_dbm")) - avg_dbm, p.parameters["damage_threshold_dbm"].source)]
    lane_links = [stressed_receiver_link(signal, lane_rx, voa_db=voa, sj_hz=sj_hz, precoding=precoding, aggressors=agg)
                  for lane_rx in lanes]
    out, links, prov, run_warnings = _run_lanes(p, lane_links, er_args=er_args, stimulus=stimulus, n_symbols=n_symbols,
                                                tx_profiles=tx_profiles, engine=engine, seed=seed, mode=mode, skip_ui=skip_ui,
                                                settings=settings)
    if nrz and sj_hz is not None:
        out["sj_periods"] = min(out["held"]) * signal.timebase.ui_s * sj_hz
        if out["sj_periods"] < 2.0:
            warnings.append(f"the count holds {out['sj_periods']:.2g} periods of the sinusoidal jitter: give n_symbols for two or more")
    out = {"family": family, "oma_dbm": oma, "voa_db": voa, "sj_hz": sj_hz, "sj_pp_ui": sj_pp, "precoding": precoding,
           "pattern": stimulus.pattern, "symbols": int(n_symbols), "inputs": tuple(inputs), **out}
    if family == "bler":
        out["pmd"] = pmd
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles),
                                     warnings=tuple(warnings + run_warnings), overrides=prov.overrides + tuple(overrides),
                                     methods=prov.methods + (("stressed_receiver", str(p.value("srs_method"))),))
    return StressedRxRun(values=out, budget={}, provenance=provenance, links=links)


def check_receiver_reflectance(profile, reflectance_db=None) -> ReflectanceCheck:
    """A receiver's declared reflectance against its receive table's maximum (``receiver_reflectance_max_db``; IEEE Std 802.3-2022
    Tables 121-7, 124-7, 140-7, 151-8; P802.3dj D3.3 Tables 180-8, 181-6, 182-8, 183-7).

    No model of LinkElf measures a reflectance: the value is the receiver's declared property, judged as given, as the
    transmitter's is (:func:`~linkelf.system.optical_tx.check_transmitter_reflectance`): a pass at or below the maximum, a fail above
    it, and with none given the check is not run, never a pass.

    Parameters
    ----------
    profile : Profile or str
        A stressed receiver profile.
    reflectance_db : float, optional
        The declared reflectance (dB).

    Returns
    -------
    ReflectanceCheck
        Its side ``"receiver"``.

    Raises
    ------
    ProfileConflict
        A profile whose receive table states no receiver reflectance.

    Examples
    --------
    >>> [check_receiver_reflectance("802.3-2022-140-100GBASE-FR1", r).verdict for r in (None, -30.0, -26.0, -20.0)]
    ['not run', 'pass', 'pass', 'fail']
    """
    p = _profile(profile)
    if "receiver_reflectance_max_db" not in p.parameters or p.value("receiver_reflectance_max_db") is None:
        raise ProfileConflict(f"{p.name}: its receive table states no receiver reflectance (receiver_reflectance_max_db)")
    return judge_reflectance("receiver", p.name, float(p.value("receiver_reflectance_max_db")),
                             p.parameters["receiver_reflectance_max_db"].source, reflectance_db)


def bler_figures(report: E.ErrorRatioReport, allocation: Mapping, *, confidence: float = 0.99) -> dict:
    """What a run of the BLER family that is not failing is reported with: the upper bound of its block error ratio
    by 174A.9.6, the figure the :class:`~linkelf.engines.timedomain.objective.Bler` objective gives (so a search compares what the
    run proves, never the luck of a short run), and the error ratio of its histogram extrapolated as the NOTE of P802.3dj D3.3
    180.9.14 and 180.9.15 suggests (:func:`~linkelf.core.analysis.error_ratio.error_ratio_estimate`), labelled an estimate.

    Parameters
    ----------
    report : ErrorRatioReport
        One lane's (:func:`~linkelf.core.analysis.error_ratio.error_ratio_report`).
    allocation : mapping
        The error ratio allocation (:func:`~linkelf.profiles.error_ratio.error_ratio_arguments`).
    confidence : float, default 0.99

    Returns
    -------
    dict
        ``bler_upper`` (the objective's figure), ``bler_lower`` and ``bler`` (the measured), ``bler_limit``, ``estimate`` (an
        :class:`~linkelf.core.analysis.error_ratio.ErrorRatioEstimate`, or None) and ``estimate_note`` (its label, or why there
        is none).
    """
    from linkelf.engines.base import Observation

    objective = Bler(allocation, confidence=confidence)
    upper = objective.value(Observation({}, "figure", values={"error_ratio": report}))
    lane = max(report.lanes, key=lambda x: x.bler_bounds[1])
    try:
        est = E.error_ratio_estimate(lane.counts, p=report.p, ber_added=float(allocation["ber_added"]),
                                     bler_limit=float(allocation["bler_limit"]), mask=report.mask)
        note = est.label
    except ValueError as e:
        est, note = None, f"no estimate: {e}"
    return {"bler_upper": upper, "bler_lower": float(lane.bler_bounds[0]), "bler": float(lane.bler),
            "bler_limit": float(allocation["bler_limit"]), "estimate": est, "estimate_note": note}


@runs_already_tracked                     # a clause's stress, already tracked
def _run_lanes(p: Profile, lane_links: Sequence[Link], *, er_args, stimulus, n_symbols, tx_profiles, engine, seed, mode, skip_ui,
               settings=None):
    """Each lane's link run on the time-domain engine (lane i with ``seed + i``) and judged by the profile's family: the BER
    against its target (:func:`ber_check`), or Annex 174A with either method (and the figures, :func:`bler_figures`). Returns
    the values the runs give, the configured links, the first run's provenance and the runs' warnings."""
    family = str(p.value("family"))
    conf_level = float(p.value("confidence"))
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    links, verdicts, values_lane, decided_all, sent_all, prov, warnings = {}, {}, [], [], [], None, []
    for i, link in enumerate(lane_links):
        conf = configure(link, *tx_profiles)
        if settings:
            conf = _at(conf, settings)
        run_mode = mode or ("closed_loop" if link.routes else "open_loop")
        res = engine.run(conf, stimulus, int(n_symbols), seed=seed + i, mode=run_mode, skip_ui=skip_ui)
        prov = prov or res.provenance
        warnings += [f"lane{i}: {w}" for w in res.provenance.warnings]
        decided, sent = decided_and_sent(res.values)
        decided_all.append(decided)
        sent_all.append(sent)
        links[f"lane{i}"] = conf
        if family == "ber":
            bits = int(res.values["errors"].n_bits)
            floor = PropagationFloor(conf, stimulus, engine=engine, mode=run_mode, seed=seed + i, skip_ui=skip_ui)
            chk, need = ber_check(int(res.values["errors"].bit_errors), bits, float(p.value("ber_target")), confidence=conf_level,
                                  source=p.parameters["ber_target"].source, dispersion=verdict_dispersion(res.values, floor))
            verdicts[f"lane{i}"] = ("fail" if not chk.passed else "pass") if chk.proven else "not proven"
            values_lane.append({"ber": float(res.values["ber"]), "ber_check": chk, "held": bits, "needed": need})
    out = {"decided": decided_all, "sent": sent_all}
    if family == "bler":
        reps = [E.error_ratio_report([d], [s], confidence=conf_level, **er_args) for d, s in zip(decided_all, sent_all)]
        for i, r in enumerate(reps):
            verdicts[f"lane{i}"] = _either(r.verdicts["mask"], r.verdicts["per_lane"])
        figs = [bler_figures(r, er_args, confidence=conf_level) for r in reps]
        out.update(error_ratio=reps, held=[r.blocks for r in reps], needed=[r.blocks_needed for r in reps],
                   methods=("174A.9.5", "174A.9.6"), bler_upper=[f["bler_upper"] for f in figs],
                   bler_limit=float(er_args["bler_limit"]), estimate=[f["estimate"] for f in figs],
                   estimate_note=[f["estimate_note"] for f in figs])
    else:
        out.update(ber=[v["ber"] for v in values_lane], ber_check=[v["ber_check"] for v in values_lane],
                   held=[v["held"] for v in values_lane], needed=[v["needed"] for v in values_lane])
    out.update(verdict=_overall(verdicts.values()), verdicts=verdicts)
    return out, links, prov, warnings


def bler_objective(profile, pmd: str | None = None, *, method: str = "per_lane") -> Bler:
    """The :class:`~linkelf.engines.timedomain.objective.Bler` of a profile's error ratio allocation, for one PMD: an error ratio
    profile's name (:mod:`linkelf.profiles.error_ratio`), or a stressed receiver profile of the BLER family.

    Raises
    ------
    ProfileConflict
        A profile with no error ratio allocation (Clauses 121 to 151, judged by a BER; a TDECQ profile), or a PMD it does not have.

    Examples
    --------
    >>> b = bler_objective("P802.3dj-D3.3-180-DR2-DR4-DR8", "800GBASE-DR4")
    >>> b.allocation["p"], b.allocation["ber_added"], b.allocation["mask"][0]
    (4, 6.4e-05, 0.23)
    """
    name = profile if isinstance(profile, str) else getattr(profile, "name", None)
    if isinstance(name, str) and name in stressed_rx_catalog():
        p = stressed_rx_profile(name)
        if p.value("family") != "bler":
            raise ProfileConflict(f"{name}: its receiver is judged by a BER ({p.parameters['ber_target'].source}), with no error ratio "
                                  "allocation to give a block error ratio")
        pmds = list(p.value("error_ratio_pmds"))
        pmd = pmds[0] if pmd is None else pmd
        if pmd not in pmds:
            raise ProfileConflict(f"{name}: no PMD {pmd!r}; it has {pmds}")
        return Bler(error_ratio_arguments(str(p.value("error_ratio_profile")), pmd), method=method)
    try:
        prof = error_ratio_profile(name) if isinstance(name, str) else None
    except KeyError:
        prof = None
    if prof is None:
        raise ProfileConflict(f"{name!r} has no error ratio allocation: give an error ratio profile (linkelf.profiles.error_ratio) or a "
                              "stressed receiver profile of Clauses 180 to 183")
    lanes = prof.value("lanes")
    pmd = next(iter(lanes)) if pmd is None else pmd
    if pmd not in lanes:
        raise ProfileConflict(f"{name}: no PMD {pmd!r}; it has {sorted(lanes)}")
    return Bler(error_ratio_arguments(name, pmd), method=method)
