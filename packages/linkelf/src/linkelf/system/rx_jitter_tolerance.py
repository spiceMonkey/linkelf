"""Receiver jitter tolerance as a system measurement: the clause's test channel, calibrated as the clause says, the transmitter's
sinusoidal jitter set at each case of its table, and the receiver under test run on the time-domain engine and judged at every
case by the clause's error criterion (IEEE Std 802.3ck-2022 162.9.5.4 and 163.9.3.6; P802.3dj D3.3 178.9.3.5 and 179.9.5.4, an
unapproved draft).

A builder of the system catalog, beside :func:`~linkelf.system.rx_interference.run_interference_tolerance`, whose
procedure each clause's jitter tolerance test follows with exceptions. From a profile of :mod:`linkelf.profiles.rx_jitter_amplitude`
(its interference tolerance profile, :mod:`linkelf.profiles.rx_interference`, gives the test channels, the COM table and its
exceptions, and the error criterion; :mod:`linkelf.profiles.jtol` the cases):

1. **The test channel** (:func:`jitter_tolerance_channel`): the interference tolerance test's channel of the clause's test (Test 2
   for 162 and 163, Test H for 178 and 179, per class), refused outside its loss range.
2. **The cases** (:func:`~linkelf.profiles.rx_jitter_amplitude.jitter_cases`): Table 162-17 or Table 179-16; a requirement at each
   case's frequency and peak-to-peak amplitude, and none between them (a case not of the table is refused).
3. **The jitter-stressed transmitter** (:func:`case_transmitter`): the test transmitter with a sinusoid of the case's frequency
   and half its peak-to-peak amplitude as its peak, moving its edges (``jitter_point="output"``), its jittered hold
   built for the profile's ``max_offset_ui`` at every case so that its delay is the same. :func:`measure_case_jitter` measures the
   jitter back at the clause's test point (the transmitter's output through H_t and the test system's Bessel-Thomson response),
   against the nominal clock and through the reference clock recovery unit referred back by its error transfer
   (:func:`~linkelf.core.analysis.tx_characterization.sinusoidal_jitter`): the clauses state the amplitude at the test point and no
   method. :func:`stressed_tx_values` measures the transmitter's numbers in COM with the case's jitter on (J3u and J_RMS, or JH4u
   and JH_RMS, through the reference unit by :func:`~linkelf.system.tx_characterization.run_tx_characterization`).
4. **The calibration** (:func:`calibrate_jitter_tolerance`), as the clause says:

   - ``"com_each_case"`` (Clause 162, 162.9.5.4.2): no noise; the test channel's COM by 162.9.5.3.3 a) to e) with each case's
     jitter-stressed transmitter at least Table 162-16's 3 dB. The clause names no case; each case stresses the output
     differently, so each case has its own calibration (LinkElf's reading).
   - ``"com_at_case"`` (Clause 163, 163.9.3.6 a) to c)): no broadband noise; the COM of 93C.2 items 3) to 7), with the
     transmitter's J_RMS and J3u measured at Case F, at least 3 dB; once, for every case.
   - ``"noise_at_case"`` (Clauses 178 and 179, 178.9.3.5.2 and 179.9.5.4.2): the noise calibration of the interference tolerance
     test (:func:`~linkelf.system.rx_interference.calibrate_noise`) with the transmitter's output at Case G, its noise kept for
     every case.

   The COM uses the jitter-stressed transmitter's A_DD and sigma_RJ (``stressed_tx``); the time-domain transmitter carries the
   unstressed ones (``tx``) and the sinusoid, so the jitter is not counted twice.
5. **The test** (:func:`run_jitter_tolerance`): at each case the test link (:func:`jitter_tolerance_link`): the COM link of the
   calibration up to its channel, the jitter-stressed transmitter, the noise where the clause adds it, and the receiver under test
   (given, or :func:`reference_receiver`: the COM reference receiver at its settings with a Mueller-Muller clock recovery loop, its
   deciding block the one the COM table names: the MLSD that Annex 178A.1.10 lets a reference receiver use in place of the DFE where
   the table sets MLSE, Clauses 178 and 179, and the DFE elsewhere), run in closed loop when the receiver has a loop.
   Each case is judged by the interference tolerance profile's criterion for the
   pattern the run sends (:func:`judge_decisions`): for 163 a PRBS31Q run by the bit error ratio of 163.9.3.5 j) (the
   FEC symbol error ratio's 1e-3 divided by 10; a failure of it alone reads not proven), any other by the FEC symbol error ratio;
   for 162 the FEC symbol error ratio; Annex 174A for 178 and 179. A case's pass needs the criterion proven over a count that
   spans at least ``min_periods`` whole periods of its jitter (LinkElf's rule: every phase of the jitter seen), and the
   calibration's checks met; a short run proves a fail, never a pass. The test passes when every case of the table
   passes, fails when one case is proven failing, and is not proven otherwise (a run of some cases only is never a pass).

Precoding: where the clause lets the receiver ask (178.9.3.4.3 b) and 179.9.5.3.5, by 178.9.3.5.2 and 179.9.5.4.2),
``precoding=True`` precodes at both ends (:func:`~linkelf.system.stressed_rx.with_precoding`); Clauses 162 and 163 name none, so
it is refused there.

The pattern: each clause's test follows its interference tolerance procedure and its pattern (the profile's
``jtol_pattern``). Clause 162's is scrambled idle encoded by FEC (162.9.5.4.2 by 162.9.5.3.5 and Table 162-16; IEEE Std 802.3-2022
119.2.4.9), which is not generated and for which the clause permits no alternative: a run sends PRBS31Q and its provenance's
overrides say so, naming the clause's pattern and 119.2.4.9, with "no compliance claim"
(:func:`~linkelf.system.rx_interference.pattern_overrides`, the interference tolerance builder's rule); its verdict and values are
the run's own, and :mod:`linkelf.system.compliance` reads its row ``not proven``, never a pass or a fail. Where the clause allows
PRBS31Q (163.9.3.5 j) by 163.9.3.6, 120F.3.2.4 i) by 120F.3.2.5, 178.9.3.4.3 c), Table 179-15, 176C.6.4.5.3 3), 176D.8.12.4) the
run carries no such override. A ``stimulus`` other than PRBS31Q makes no compliance claim anywhere.

Not built here: the clauses' scrambled idle (a run sends PRBS31Q, as the runs do); a jitter applied to each lane in turn and
summed (the NOTEs of 162.9.5.4.2: one lane is run).
"""

from __future__ import annotations

import dataclasses
import math
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.clock import ClockRecovery, DigitalCdr
from linkelf.blocks.clock.base import _require_live
from linkelf.blocks.receiver import DecisionFeedback, MlseDetector, Sampler
from linkelf.blocks.transmitter import JitterDoubleCountWarning, PamTransmitter
from linkelf.core.analysis import interference_tolerance as IT
from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis.optical.tdecq import capture as align_capture
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.signal.sources.stimulus import edge_filter
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Optimizer, Result
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain.objective import Check
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import design_profile
from linkelf.profiles.jtol import jtol_parameters
from linkelf.profiles.rx_interference import rx_interference_profile, tolerance_case
from linkelf.profiles.rx_jitter_amplitude import JitterCase, jitter_case, jitter_cases, rx_jitter_amplitude_profile
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system import rx_interference as RI
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.reference import ChannelFiles, path_amplitudes, reference_link, sheet_parameters
from linkelf.system.run import SystemResult, run_system
from linkelf.system.stressed_rx import with_precoding
from linkelf.system.tx_characterization import observation_link, run_tx_characterization

__all__ = ["CDR_BLOCK", "REFERENCE_BANDWIDTH_FACTOR", "DELAY_MARGIN_UI", "FLOOR_SYMBOLS", "JitterCalibration", "JitterCaseRun", "JitterToleranceRun", "interference_profile", "jitter_tolerance_channel",
           "cru_corner_hz", "case_transmitter", "pattern_generator", "measure_case_jitter", "stressed_tx_values", "margin_with_no_noise",
           "calibrate_jitter_tolerance", "reference_receiver", "jitter_tolerance_link", "case_symbols", "judge_decisions",
           "run_jitter_tolerance"]

#: the clock recovery block of :func:`reference_receiver`
CDR_BLOCK = "cdr"
#: the reference receiver's loop: second order, damping 1, an update every 16 UI with 1 UI of latency (LinkElf's)
_REF_LOOP = {"damping": 1.0, "update_ui": 16, "latency_ui": 1}
#: the reference receiver's loop bandwidth over the clause's reference unit's corner (LinkElf's)
REFERENCE_BANDWIDTH_FACTOR = 2.0
#: how far a reference receiver's sampler may move beyond the transmitter's largest excursion, UI (its lock point and overshoot)
_SAMPLER_SLACK_UI = 0.25
#: symbols a default run adds for the link's delay, whose symbols are not counted
DELAY_MARGIN_UI = 2000
#: the least symbols a default run counts where the profile's error criterion has no countable proof, as Annex 174A's (LinkElf's:
#: whole sets of interleaved test blocks, as the interference tolerance test's runs; a proven pass is out of reach)
FLOOR_SYMBOLS = 200_000


def _profile(profile) -> Profile:
    p = rx_jitter_amplitude_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "jtol_cases" not in p.parameters:
        raise ProfileConflict("give a receiver jitter and amplitude tolerance profile (linkelf.profiles.rx_jitter_amplitude) or its name")
    return p


def interference_profile(profile) -> Profile:
    """The clause's interference tolerance profile (:mod:`linkelf.profiles.rx_interference`): test channels, COM table, error
    criterion.

    Examples
    --------
    >>> interference_profile("P802.3dj-D3.3-178-KR").value("subclause")
    '178.9.3.4'
    """
    return rx_interference_profile(str(_profile(profile).value("interference_profile")))


def _baud(p: Profile) -> float:
    return float(interference_profile(p).value("baud_gbd")) * 1e9


def cru_corner_hz(profile) -> float:
    """The corner of the clause's reference clock recovery unit, Hz (its jitter catalog entry's, :func:`~linkelf.profiles.jtol.jtol_parameters`).

    Examples
    --------
    >>> cru_corner_hz("802.3ck-2022-163-KR")
    4000000.0
    """
    p = _profile(profile)
    return float(jtol_parameters(str(p.value("jtol_cases")))["cru_corner_mhz"].value) * 1e6


def jitter_tolerance_channel(profile, cls=None, **kw) -> RI.ToleranceChannel:
    """The clause's jitter tolerance test channel: the interference tolerance test's channel of ``jtol_test`` (Test 2 for 162 and 163,
    Test H for 178 and 179, by class ``cls``), as :func:`~linkelf.system.rx_interference.tolerance_channel` builds it (``network``,
    ``length_mm`` or ``target_db`` in ``kw``).

    Examples
    --------
    >>> ch = jitter_tolerance_channel("802.3ck-2022-163-KR")
    >>> ch.case.test, round(ch.il_db, 6), ch.check.passed
    ('Test 2', 28.0, True)
    """
    p = _profile(profile)
    ip = interference_profile(p)
    return RI.tolerance_channel(ip, tolerance_case(ip, str(p.value("jtol_test")), cls), **kw)


# ------------------------------------------------------------------ the jitter-stressed transmitter

def case_transmitter(tx: PamTransmitter, case: JitterCase, *, max_offset_ui: float, phase_rad: float = 0.0) -> PamTransmitter:
    """The transmitter with a case's sinusoidal jitter: a :class:`~linkelf.core.noise.jitter.PeriodicJitter` of the case's frequency
    whose peak is half its peak-to-peak amplitude, beside the transmitter's own jitter; moving its edges (edge mode,
    ``jitter_point="output"``, so the jitter moves the FFE's output transitions as a test signal's would); its jittered hold built
    for ``max_offset_ui``, so its delay is the same at every case. The sinusoid is the test's applied stress, not the transmitter's
    own jitter counted twice, so beside the transmitter's own A_DD it gives no
    :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`.

    Raises
    ------
    ValueError
        A case whose peak is more than ``max_offset_ui``.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> tx = PamTransmitter("tx", TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8))
    >>> t = case_transmitter(tx, JitterCase("A", 4e4, 5.0, "Table 162-17"), max_offset_ui=2.75)
    >>> t.jitter_extra[-1].tones, t.jitter_mode, t.jitter_point, t.delay_samples
    (((2.5, 40000.0, 0.0),), 'edge', 'output', 22)
    """
    peak = 0.5 * float(case.amplitude_pp_ui)
    if peak > float(max_offset_ui):
        raise ValueError(f"case {case.label}: a peak of {peak:g} UI is more than max_offset_ui {max_offset_ui:g}")
    tone = PeriodicJitter(((peak, float(case.f_hz), float(phase_rad)),))
    with warnings.catch_warnings():                 # the test's applied stress beside the transmitter's A_DD, not its own jitter twice
        warnings.simplefilter("ignore", JitterDoubleCountWarning)
        return dataclasses.replace(tx, jitter_mode="edge", jitter_point="output", max_offset_ui=float(max_offset_ui),
                                   jitter_extra=tuple(tx.jitter_extra) + (tone,))


def pattern_generator(table: Profile, tx: RI.TxSheetValues, *, name: str = "tx") -> PamTransmitter:
    """A test transmitter with the numbers COM takes: the COM table's symbol rate, levels and A_v, at preset 1 (one tap), its edge
    the Gaussian H_t of the measured T_r (Equation (93A-46), :func:`~linkelf.core.signal.sources.stimulus.edge_filter`), its noise
    SNR_TX and its jitter A_DD and sigma_RJ (dual Dirac, as COM's model), each symbol's whole pulse moved (``jitter_mode="pulse"``,
    the standard's per-symbol term). The pattern generator whose jitter :func:`stressed_tx_values` and
    :func:`measure_case_jitter` measure.
    """
    par = sheet_parameters(table)
    tb = TimeBase(ui_s=float(par.signal.ui_s), samples_per_ui=int(par.signal.samples_per_ui))
    amp = float(path_amplitudes(par, 0)["thru"])
    return PamTransmitter(name, tb, n_levels=int(par.signal.n_levels), amplitude_v=amp, snr_tx_db=float(tx.snr_tx_db),
                          jitter_rj_ui=float(tx.sigma_rj_ui), jitter_dd_ui=float(tx.a_dd_ui), jitter_mode="pulse", jitter_point="output",
                          edge=edge_filter("gaussian", float(tx.t_r_s), tb.dt_s))


def _with_edge(tx: PamTransmitter, t_r_s) -> PamTransmitter:
    if t_r_s is None:
        return tx
    return dataclasses.replace(tx, edge=edge_filter("gaussian", float(t_r_s), tx.timebase.dt_s))


@runs_already_tracked                     # a clause's stress, already tracked
def measure_case_jitter(profile, transmitter: PamTransmitter, case, *, t_r_s=None, periods: float = 1.0, min_repetitions: int = 24,
                        seed: int = 0, engine=None) -> X.SinusoidalJitter:
    """The sinusoidal jitter of a case measured back at the clause's test point: ``transmitter`` (the test transmitter without the
    case's jitter) with the case's jitter (:func:`case_transmitter`), its edge H_t of transition time ``t_r_s`` (None: its own
    edge), and the test system's fourth-order Bessel-Thomson response (the interference tolerance profile's
    ``observation_bw_ghz``), run on PRBS13Q for whole repetitions spanning ``periods`` periods of the jitter after the reference
    unit settles, and at least ``min_repetitions`` of them (the pattern's own data-dependent jitter has lines at multiples of its
    repetition rate, 6.5 MHz at 53.125 GBd and 13 MHz at 106.25 GBd, and Case G's 40 MHz lies 1.1 MHz from the third: a capture
    of 24 repetitions tells them apart), and read by :func:`~linkelf.core.analysis.tx_characterization.sinusoidal_jitter` with the clause's reference unit
    (:func:`cru_corner_hz`).

    Returns
    -------
    SinusoidalJitter
        ``pp_ui`` against the nominal clock, ``referred_pp_ui`` through the reference unit referred back: each the case's
        amplitude within the fit's noise.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    c = jitter_case(p, case)
    ip = interference_profile(p)
    engine = TimeDomainEngine() if engine is None else engine
    tp = tx_characterization_profile(str(ip.value("tx_characterization_profile")))
    stim = Stimulus("PRBS13Q", convention="802.3")
    period = pattern_period(stim)
    fb, fc = _baud(p), cru_corner_hz(p)
    settle = int(math.ceil(5.0 * fb / (2.0 * math.pi * fc)))
    keep = max(int(math.ceil((settle + float(periods) * fb / c.f_hz) / period)) + 1, int(min_repetitions))

    def captured(tx, reps):
        link = observation_link(Link.chain(_with_edge(tx, t_r_s)), tp)
        res = engine.run(configure(link), stim, (reps + 2) * period, seed=seed)
        y = np.asarray(res.values["outputs"][link.through[-1]][1], dtype=float)
        sym = np.asarray(res.values["symbols"])[:period]
        m = y.size // np.asarray(res.values["symbols"]).size
        start = align_capture(y[-2 * period * m:], m, sym).offset - X.central_sample(m) + (y.size - 2 * period * m)
        start %= period * m
        return y[start: start + reps * period * m], m, sym

    # the levels from the transmitter without the case's jitter: a jitter of several UI moves the symbols against the pattern
    quiet, m, sym = captured(case_transmitter(transmitter, _NO_JITTER, max_offset_ui=float(p.value("max_offset_ui"))), 2)
    levels = X.mean_signal_levels(quiet, m, sym)
    wave, m, sym = captured(case_transmitter(transmitter, c, max_offset_ui=float(p.value("max_offset_ui"))), keep)
    return X.sinusoidal_jitter(wave, m, sym, levels, fb, c.f_hz, corner_hz=fc, skip_ui=settle,
                               reach_ui=max(0.5, 2.0 * c.peak_ui + 0.5))


@runs_already_tracked                     # a clause's stress, already tracked
def stressed_tx_values(profile, tx: RI.TxSheetValues, case, *, transmitter: PamTransmitter, periods=None, captures=1, seed: int = 0,
                       engine=None) -> RI.TxSheetValues:
    """The transmitter's numbers in COM with a case's jitter on: the jitter spread and RMS the clause names (J3u and J_RMS for 162
    and 163, JH4u and JH_RMS for 178 and 179) measured through the reference unit by
    :func:`~linkelf.system.tx_characterization.run_tx_characterization` on ``transmitter`` (the test transmitter, its edge and
    jitter its own) with the case's jitter (:func:`case_transmitter`), and A_DD and sigma_RJ from them; SNR_TX, R_LM and T_r stay
    ``tx``'s (162.9.5.3.3 d), 163.9.3.6 c), 178.9.3.4.2, 179.9.5.3.3 c): the jitter measured with the case's jitter at the test
    point).

    Parameters
    ----------
    periods : int, optional
        PRBS13Q repetitions per capture; default enough to span one period of the jitter after the reference unit settles (a
        multiple of 6, at least the profile's own).

    Every case of the tables is measured, Case A (2.5 UI peak) too: the characterization reads each transition around the reference
    unit's clock (within half a UI of it for the clock itself, a UI for the table's transitions;
    :func:`~linkelf.core.analysis.tx_characterization.recovered_clock_phase`,
    :func:`~linkelf.core.analysis.tx_characterization.transition_times`), which tracks the slow cases' jitter, so only what the unit
    leaves of it (A |1 - H(f)|, 0.025 UI peak at most over Table 162-17 and Table 179-16) must stay within those windows.

    Raises
    ------
    ValueError
        A transmitter whose jitter the reference unit does not track (what it leaves, with the case's, moving a transition out of
        the window around the recovered clock: it cannot be acquired; from
        :func:`~linkelf.core.analysis.tx_characterization.transition_times`, which the characterization reports as a closed eye,
        its jitter not measured); a negative discriminant of the dual-Dirac solution (the
        clauses' NOTE: use another transmitter).
    """
    p = _profile(profile)
    c = jitter_case(p, case)
    ip = interference_profile(p)
    tp = tx_characterization_profile(str(ip.value("tx_characterization_profile")))      # the jitter does not depend on N_p
    fb = _baud(p)
    if periods is None:
        per = 8191
        need = int(math.ceil(fb / c.f_hz / per)) + 1
        periods = max(int(tp.value("capture_periods")), 6 * int(math.ceil(need / 6)))
    stressed = case_transmitter(transmitter, c, max_offset_ui=float(p.value("max_offset_ui")))
    run = run_tx_characterization(Link.chain(stressed), tp, periods=int(periods), captures=int(captures), seed=seed, engine=engine)
    q = run.values["characterization"].quantities
    jit = dict(ip.value("jitter"))
    lost = [k for k in (jit["spread"], jit["rms"]) if k not in q]
    if lost:                                           # the transitions not read: a closed eye, or a jitter the unit does not track
        why = "; ".join(run.values["characterization"].closed_eye.values()) or "not measured"
        raise ValueError(f"{p.name} case {c.label}: {', '.join(lost)} not measured with the case's jitter: {why}")
    a_dd, s_rj = IT.dual_dirac_from_jitter(float(q[jit["spread"]]), float(q[jit["rms"]]), float(jit["q"]))
    src = dict(tx.sources)
    src.update({jit["spread"]: f"measured with case {c.label}'s jitter", jit["rms"]: f"measured with case {c.label}'s jitter"})
    return dataclasses.replace(tx, a_dd_ui=float(a_dd), sigma_rj_ui=float(s_rj), sources=src)


# ------------------------------------------------------------------ the calibration

@dataclass(frozen=True)
class JitterCalibration:
    """What :func:`calibrate_jitter_tolerance` found for a case.

    Attributes
    ----------
    profile : str
    case : JitterCase
        The case the calibration was made at.
    calibration : str
        The profile's ``jtol_calibration``.
    channel : ToleranceChannel
    tx : TxSheetValues
        The test transmitter's own numbers, without the case's jitter: what the time-domain transmitter carries beside the sinusoid.
    stressed_tx : TxSheetValues
        Its numbers with the case's jitter on: what COM takes.
    margin_db : tuple of float
        COM per package case; ``margin_min_db`` the least; ``checks`` (:class:`~linkelf.engines.timedomain.objective.Check`): COM at
        least the clause's minimum (162, 163), or the noise calibration's (178, 179).
    noise : NoiseCalibration or None
        The interference tolerance calibration (178, 179), whose noise every case keeps; None where no noise is added.
    result : SystemResult
        The statistical engine's run (its ``link``: the worst package case's COM link at the settings chosen).
    values : mapping
        The COM sheet's entries set.
    warnings : tuple of str
    """

    profile: str
    case: JitterCase
    calibration: str
    channel: RI.ToleranceChannel
    tx: RI.TxSheetValues
    stressed_tx: RI.TxSheetValues
    margin_db: tuple
    margin_min_db: float
    checks: tuple
    noise: RI.NoiseCalibration | None
    result: SystemResult
    values: Mapping[str, object]
    warnings: tuple = ()

    @property
    def passed(self) -> bool:
        """Whether every check of the calibration is met."""
        return all(c.passed for c in self.checks)


@runs_already_tracked                     # a clause's stress, already tracked
def margin_with_no_noise(profile, channel: RI.ToleranceChannel, tx: RI.TxSheetValues, table: Profile, *, cls=None, tx_model="instrument",
                      search: Optimizer | Callable | None = None, sheet_values=None, workers: int = 1, work_dir=None):
    """The test channel's COM with no added noise, by the interference tolerance test's COM table and exceptions
    (:func:`~linkelf.system.rx_interference.sheet_exceptions`, without its noise calibration): 162.9.5.3.3 a) to e), or 93C.2 items 3)
    to 7) with no broadband noise (163.9.3.6 a) and b)).

    Parameters
    ----------
    profile : Profile or str
        An interference tolerance profile (:mod:`linkelf.profiles.rx_interference`) or a jitter and amplitude one (its
        ``interference_profile``).
    channel : ToleranceChannel
    tx : TxSheetValues
    table : Profile
        The clause's COM table (:func:`~linkelf.system.rx_interference.sheet_table`).
    sheet_values : mapping, optional
        More sheet entries (a narrower search, the transmitter's A_v), recorded.

    Returns
    -------
    tuple
        ``(result, values)``: the statistical engine's :class:`~linkelf.system.run.SystemResult` (``margin_db`` per package case; its
        ``link`` the worst case's at the settings chosen) and the sheet entries set.
    """
    if isinstance(profile, str):
        ip = rx_interference_profile(profile)              # the two catalogs name each clause alike
    elif isinstance(profile, Profile) and "noise_calibration" in profile.parameters:
        ip = profile
    else:
        ip = interference_profile(profile)
    values = RI.sheet_exceptions(ip, tx, cls=cls, tx_model=tx_model, table=table,
                               sheet_values={**dict(sheet_values or {}), "RX_CALIBRATION": 0, "PSDRXCAL": 0})
    sheet = table.apply(design_profile(f"{ip.name}-no-noise", values=values))
    fb = float(ip.value("baud_gbd")) * 1e9
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) if work_dir is None else Path(work_dir)
        work.mkdir(parents=True, exist_ok=True)
        thru = RI.write_channel_s4p(channel.network, work / "test_channel.s4p", 2.0 * fb).resolve()
        conf = configure(reference_link(sheet, ChannelFiles(str(thru))), sheet, on_conflict="replace")
        res = run_system(conf, StatisticalEngine(), optimizer=RI._resolve_search(search, conf), workers=workers, base_dir=work,
                         keep_records=True)
    return res, values


def calibrate_jitter_tolerance(profile, case, channel: RI.ToleranceChannel, tx: RI.TxSheetValues, stressed_tx: RI.TxSheetValues,
                               table: Profile, *, cls=None, tx_model="instrument", search: Optimizer | Callable | None = None,
                               sheet_values=None, noise_path=None, workers: int = 1, work_dir=None) -> JitterCalibration:
    """The jitter tolerance test channel calibrated at a case, as the clause says (162.9.5.4.2, 163.9.3.6, 178.9.3.5.2,
    179.9.5.4.2).

    Parameters
    ----------
    profile : Profile or str
        A receiver jitter and amplitude tolerance profile.
    case : str or JitterCase
        The case: Clause 163's Case F, the draft's Case G (``jtol_calibration_case``); any case of Clause 162, which has one
        calibration per case.
    channel : ToleranceChannel
        :func:`jitter_tolerance_channel`: built for the clause's test, its loss in range.
    tx, stressed_tx : TxSheetValues
        The test transmitter's numbers without and with the case's jitter (:func:`stressed_tx_values`).
    table : Profile
        The clause's COM table (:func:`~linkelf.system.rx_interference.sheet_table`).
    cls, tx_model, search, sheet_values, noise_path, workers, work_dir
        As :func:`~linkelf.system.rx_interference.calibrate_noise`.

    Returns
    -------
    JitterCalibration

    Raises
    ------
    ProfileConflict
        A case the clause does not calibrate at; a case not of the table.
    ValueError
        A channel of another test, or outside its range; as :func:`~linkelf.system.rx_interference.calibrate_noise`.
    """
    p = _profile(profile)
    c = jitter_case(p, case)
    ip = interference_profile(p)
    mode = str(p.value("jtol_calibration"))
    at = p.value("jtol_calibration_case")
    if at is not None and c.label != at:
        raise ProfileConflict(f"{p.name}: the clause calibrates the test channel once, at Case {at} "
                              f"({p.parameters['jtol_calibration_case'].source}), not at Case {c.label}")
    test = str(p.value("jtol_test"))
    if channel.case.test != test:
        raise ValueError(f"{p.name}: the jitter tolerance test channel is {test}'s, not {channel.case.label}'s "
                         f"({p.parameters['jtol_test'].source})")
    if not channel.check.passed:
        raise ValueError(f"{p.name} {channel.case.label}: the test channel's loss {channel.il_db:.3f} dB is outside "
                         f"{channel.case.il_min_db} to {channel.case.il_max_db} dB")
    if mode == "noise_at_case":
        cal = RI.calibrate_noise(ip, channel.case, channel, stressed_tx, table, cls=channel.case.cls, noise_path=noise_path, tx_model=tx_model,
                                 search=search, sheet_values=sheet_values, workers=workers, work_dir=work_dir)
        return JitterCalibration(p.name, c, mode, channel, tx, stressed_tx, cal.margin_db, cal.margin_min_db, cal.checks, cal, cal.result,
                                 cal.values, cal.warnings)
    res, values = margin_with_no_noise(ip, channel, stressed_tx, table, cls=channel.case.cls, tx_model=tx_model, search=search,
                                    sheet_values=sheet_values, workers=workers, work_dir=work_dir)
    margin_db = tuple(float(x) for x in res.values["margin_db"])
    worst = min(margin_db)
    least = float(p.value("jtol_com_min_db"))
    checks = (Check("margin_db", "min", least, worst, worst - least, bool(worst >= least), p.parameters["jtol_com_min_db"].source),)
    return JitterCalibration(p.name, c, mode, channel, tx, stressed_tx, margin_db, worst, checks, None, res, values,
                             tuple(res.provenance.warnings))


# ------------------------------------------------------------------ the test link

def _com_channel_index(link: Link) -> int:
    names = list(link.through)
    ch = RI._com_channel(link)
    return names.index(ch.name)


def _shift_phases(receiver: Link, shift: int) -> Link:
    if not shift:
        return receiver
    blocks = dict(receiver.blocks)
    for n, b in blocks.items():
        if hasattr(b, "phase_samples") and isinstance(b, Sampler):
            blocks[n] = b.with_settings(phase_samples=float(b.phase_samples) + shift)
    return dataclasses.replace(receiver, blocks=blocks, aggressors=list(receiver.aggressors), routes=list(receiver.routes))


def _base_receiver(base: Link) -> Link:
    names = list(base.through)
    after = names[_com_channel_index(base) + 1:]
    return Link(blocks={n: base.blocks[n] for n in after}, through=tuple(after), aggressors=[], routes=list(base.routes),
                adapters=dict(base.adapters), feeds=dict(base.feeds), feed_symbols=dict(base.feed_symbols))


def _test_transmitter(calibration: JitterCalibration, base: Link, transmitter: PamTransmitter | None) -> PamTransmitter:
    ref = base.blocks[base.through[0]]
    if transmitter is not None:
        return dataclasses.replace(transmitter, name=ref.name)
    t = calibration.tx
    return dataclasses.replace(ref, snr_tx_db=float(t.snr_tx_db), jitter_rj_ui=float(t.sigma_rj_ui), jitter_dd_ui=float(t.a_dd_ui))


def _assemble(calibration: JitterCalibration, tx: PamTransmitter, receiver: Link, noise: bool) -> Link:
    base = calibration.result.link.link
    names = list(base.through)
    at = _com_channel_index(base)
    blocks = {n: base.blocks[n] for n in names[: at + 1]}
    blocks[names[0]] = tx
    clash = set(receiver.blocks) & (set(blocks) | {RI.NOISE_BLOCK})
    if clash:
        raise LinkError(f"the receiver holds names of the test system's blocks: {sorted(clash)}")
    through = names[: at + 1]
    if noise:
        if calibration.noise is None:
            raise ValueError(f"{calibration.profile}: the clause adds no noise to its jitter tolerance test")
        blocks[RI.NOISE_BLOCK] = RI._adder(calibration.noise, base)
        through.append(RI.NOISE_BLOCK)
    blocks.update(receiver.blocks)
    return Link(blocks=blocks, through=tuple(through + list(receiver.through)), aggressors=[], routes=list(receiver.routes),
                adapters=dict(receiver.adapters), feeds=dict(receiver.feeds),
                feed_symbols=dict(receiver.feed_symbols))


def _table_detector(calibration: JitterCalibration) -> str:
    """The deciding block the COM table of the calibration's link names: ``"mlse"`` where it sets MLSE (the MLSD reference receiver
    of 178A.1.10), else ``"dfe"``."""
    rx_mlse = sheet_parameters(calibration.result.link.profile).rx.mlse
    return "mlse" if rx_mlse is not None and np.any(np.asarray(rx_mlse)) else "dfe"


def reference_receiver(calibration: JitterCalibration, *, bandwidth_hz: float | None = None, damping: float | None = None,
                       update_ui: int | None = None, latency_ui: int | None = None, s_curve_symbols: int = 20000,
                       seed: int = 0, detector: str | None = None, mlse_depth: int = 64) -> Link:
    """The reference receiver of a jitter tolerance test: the COM link's receiver after its channel at the settings COM chose (CTLE,
    any Rx FFE, sampler, and the deciding block the COM table names), its sampler's phase steered by a clock recovery loop
    (:class:`~linkelf.blocks.clock.base.ClockRecovery`, :data:`CDR_BLOCK`; Mueller-Muller, second order). A receiver of LinkElf's:
    the clauses' receiver tests treat the receiver as a black box and state no reference receiver for jitter tolerance, so this one is
    built as the clause's COM receiver is. The loop observes the deciding block, which decides each UI as many UI after its sample as
    the Rx FFEs after the sampler have cursors (6 UI behind the Rx FFE of Clauses 178 and 179, 0 with no Rx FFE), and a sequence
    detector's depth more; the loop declares no ``decision_delay_ui``, so every engine takes that delay from the wiring.

    ``detector``, the deciding block. None, the default: the one the COM table of the calibration's link names, so
    the receiver is the one the clause's COM assumes. Where the table sets MLSE (Clauses 178 and 179) that is the MLSD reference
    receiver: IEEE P802.3dj D3.3 178A.1.10 (a draft) lets a reference receiver be specified with a maximum likelihood sequence
    detector in place of the DFE, and these tables specify it. Elsewhere it is the DFE. ``"dfe"`` builds the DFE receiver on
    every clause; ``"mlse"`` the MLSD, refused where the table sets no MLSE. None reads the table as a clock
    recovery's ``decision_delay_ui`` of None reads the wiring: the default is derived from what is given, and
    each receiver keeps its name.

    The MLSD: an :class:`~linkelf.blocks.receiver.MlseDetector` in the DFE's place, whose target is the DFE's one tap (178A.1.10
    computes it with N_b set to 1) at the DFE's levels, deciding ``mlse_depth`` UI late, and the clock recovery observing it, its
    decisions' delay that depth and the Rx FFE's cursors, from the wiring. Its detector's gain and lock point are measured on what the
    loop reads of the detector (the target's error, :func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`). Far from its lock its
    decisions fail sooner than a DFE's (on the 106.25 GBd validation link its loop pulls in from about 0.22 UI late, against
    0.45 UI for the DFE's, and started 0.25 UI late holds a false lock), so
    the builder starts it at its lock at every case (:func:`jitter_tolerance_link`).

    The loop's gains are designed for ``bandwidth_hz`` (default :data:`REFERENCE_BANDWIDTH_FACTOR` times the clause's reference
    unit's corner, :func:`cru_corner_hz`: 8 MHz; a loop at the corner itself, 4 MHz, left a few errors at Case C, 1.333 MHz, on
    Clause 163's Test 2 channel) by :func:`~linkelf.core.signal.dsp.cdr.loop_gains`; its detector's gain
    and lock point are measured on the test link with the loop open (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`) with no noise and no sinusoid; it observes the receiver's deciding block, so a precoding decoder after it changes
    nothing. The receiver is in the COM link's time, as a receiver given to :func:`jitter_tolerance_link` is.

    Returns
    -------
    Link
        The receiver's blocks with the clock recovery and its route to the sampler.

    Raises
    ------
    LinkError
        A COM link whose receiver has not one sampler.
    ValueError
        A ``detector`` other than None, ``"dfe"`` and ``"mlse"``; ``"mlse"`` where the COM table sets no MLSE; the MLSD (``"mlse"``,
        or the default where the table sets MLSE) with a DFE of other than one tap; a detector with no lock point on the link.
    """
    from linkelf.engines.timedomain.s_curve import measure_s_curve

    if detector is not None and detector not in ("dfe", "mlse"):
        raise ValueError(f"detector is 'dfe' or 'mlse', or None for the one the COM table names, not {detector!r}")
    p = _profile(calibration.profile)
    table = _table_detector(calibration)
    detector = table if detector is None else detector       # the COM table's receiver by default
    base = calibration.result.link.link
    rx = _base_receiver(base)
    samplers = [n for n in rx.through if isinstance(rx.blocks[n], Sampler)]
    if len(samplers) != 1:
        raise LinkError("the COM link's receiver has one sampler")
    s = rx.blocks[samplers[0]]
    reach = float(p.value("max_offset_ui")) + _SAMPLER_SLACK_UI
    blocks = dict(rx.blocks)
    if detector == "mlse":                                   # the MLSD reference receiver of 178A.1.10
        if table != "mlse":
            raise ValueError(f"{p.name}: the COM table sets no MLSE, so its reference receiver is the DFE's; detector='mlse' is the "
                             "MLSD reference receiver of 178A.1.10 where the table names it")
        dfe = rx.blocks[rx.through[-1]]
        if not isinstance(dfe, DecisionFeedback) or len(dfe.taps) != 1:
            raise ValueError(f"{p.name}: the COM link's DFE has {len(getattr(dfe, 'taps', ()))} taps; the MLSD reference receiver of "
                             "178A.1.10 is computed with N_b = 1, its target the one tap")
        blocks[dfe.name] = MlseDetector(dfe.name, dfe.levels_v, dfe.timebase, taps=tuple(float(t) for t in dfe.taps),
                                        depth=int(mlse_depth))
    blocks[s.name] = dataclasses.replace(s, timing_input=True, max_offset_ui=reach)
    fb = 1.0 / s.timebase.ui_s
    loop = dict(_REF_LOOP)
    loop.update({k: v for k, v in (("damping", damping), ("update_ui", update_ui), ("latency_ui", latency_ui)) if v is not None})
    bw = REFERENCE_BANDWIDTH_FACTOR * cru_corner_hz(p) if bandwidth_hz is None else float(bandwidth_hz)
    kp, ki = loop_gains(bw, fb, int(loop["update_ui"]), damping=loop["damping"])
    n_levels = int(getattr(base.blocks[base.through[0]], "n_levels", 4))
    # the loop's decisions' delay (the Rx FFEs' cursors after the sampler, a sequence detector's depth) from the wiring
    cdr = DigitalCdr(CDR_BLOCK, s.timebase, kp=kp, ki=ki, detector="mm", update_ui=int(loop["update_ui"]),
                        latency_ui=int(loop["latency_ui"]), n_levels=n_levels, observe=rx.through[-1])
    blocks[CDR_BLOCK] = cdr
    out = Link(blocks=blocks, through=rx.through, aggressors=[], routes=list(rx.routes), adapters=dict(rx.adapters), feeds=dict(rx.feeds),
               feed_symbols=dict(rx.feed_symbols))
    out.add_route(CDR_BLOCK, s.name, "timing", int(loop["latency_ui"]))
    probe = _link(calibration, _NO_JITTER, out, _test_transmitter(calibration, base, None).quiet(), False)
    curve = measure_s_curve(configure(probe), Stimulus("PRBS31Q", convention="802.3"), int(s_curve_symbols),
                            offsets_ui=np.linspace(-0.3, 0.3, 25), seed=seed)
    if not (np.isfinite(curve.gain) and curve.gain > 0):
        raise ValueError("the reference receiver's detector has no lock point on this link (its S-curve does not cross zero)")
    out.blocks[CDR_BLOCK] = dataclasses.replace(cdr, pd_gain=float(curve.gain), phase0_ui=float(curve.lock_ui))
    return out


def jitter_tolerance_link(calibration: JitterCalibration, case, *, receiver: Link | None = None, transmitter: PamTransmitter | None = None,
                          noise: bool | None = None, phase_rad: float = 0.0) -> Link:
    """The test link of a case: the calibration's COM link up to its channel, the test transmitter with the case's jitter
    (:func:`case_transmitter`; the COM link's transmitter with the unstressed SNR_TX, A_DD and sigma_RJ, or ``transmitter``), the
    channel noise where the clause adds it (``noise``, default the profile's ``jtol_noise``), and the receiver.

    ``receiver`` (default :func:`reference_receiver`, the receiver the COM table names) is given in the COM link's time, as it would
    follow that link's channel: its samplers' phases are moved by the delay the test transmitter's jittered hold adds.

    ``phase_rad``: the phase of the case's sinusoid at the first UI. At 0, the default and the phase every case of
    :func:`run_jitter_tolerance` runs at, the sinusoid starts at its zero, so the signal starts at the timing the receiver's loop was
    measured at with no sinusoid, and the loop starts at its lock. At another phase the signal starts half the case's peak-to-peak times
    its sine away from it, up to 2.5 UI at Case A, and every loop of the receiver is started that far from where it is given, at its
    lock as the signal starts. Left where it is given, a loop that observes a sequence detector (the MLSD reference receiver) held a
    false lock on Clause 179's Case C (0.25 UI peak) with the sinusoid at its peak, its decisions failing sooner than a DFE's away from
    the lock (``far_start``), and a DFE's
    pulled in on that case by slipping a whole UI, which takes a UI of the sampler's reach.

    Raises
    ------
    LinkError
        A receiver that holds names of the test system's blocks; a receiver whose clock recovery is not live (a
        locked or stated loop has no slew limit or slip, which the test exists to find).
    ValueError
        Noise asked of a clause that adds none.
    """
    p = _profile(calibration.profile)
    c = jitter_case(p, case)
    rx = reference_receiver(calibration) if receiver is None else receiver
    _require_live(rx, "a jitter tolerance test")
    return _link(calibration, c, rx, transmitter, bool(p.value("jtol_noise")) if noise is None else bool(noise), phase_rad)


#: no sinusoid: the test transmitter built as at every case (its delay the same), for training and the detector's S-curve
_NO_JITTER = JitterCase("none", 1e6, 0.0, "no sinusoid")


def _link(calibration: JitterCalibration, c: JitterCase, receiver: Link, transmitter, noise: bool, phase_rad: float = 0.0) -> Link:
    p = _profile(calibration.profile)
    base = calibration.result.link.link
    tx = case_transmitter(_test_transmitter(calibration, base, transmitter), c, max_offset_ui=float(p.value("max_offset_ui")),
                          phase_rad=phase_rad)
    shift = tx.delay_samples - base.blocks[base.through[0]].delay_samples
    return _assemble(calibration, tx, _start_at_lock(_shift_phases(receiver, shift), c, phase_rad), noise)


def _start_at_lock(receiver: Link, c: JitterCase, phase_rad: float) -> Link:
    """The receiver with each loop started at its lock as the case's sinusoid leaves the signal at the first UI: its ``phase0_ui``
    moved by the sinusoid's value there, half the peak-to-peak times ``sin(phase_rad)`` (none at phase 0). A loop left where it is
    given pulls in from there: one that observes a sequence detector can hold a false lock, its decisions failing sooner than a DFE's
    away from the lock, and one on a DFE can slip a whole UI on its way, which takes a UI of the sampler's reach (Clause
    179's Case C at a phase of pi / 2), so every loop starts at its lock (the guard, extended to every detector)."""
    start = 0.5 * float(c.amplitude_pp_ui) * math.sin(float(phase_rad))
    if start == 0.0:
        return receiver
    blocks, moved = dict(receiver.blocks), False
    for n, b in receiver.blocks.items():
        if isinstance(b, ClockRecovery):
            blocks[n] = dataclasses.replace(b, phase0_ui=float(b.phase0_ui) + start)
            moved = True
    if not moved:
        return receiver
    return dataclasses.replace(receiver, blocks=blocks, aggressors=list(receiver.aggressors), routes=list(receiver.routes))


# ------------------------------------------------------------------ the verdicts

def case_symbols(profile, case, *, settle_ui: int, n_symbols: int | None = None, max_symbols: int | None = None,
                 stimulus: Stimulus | None = None, floor=None) -> tuple[int, int]:
    """How long a case's run is: ``(n_symbols, needed)``, where ``needed`` is the counted symbols a proven pass needs: at least
    ``min_periods`` whole periods of the case's jitter and an error-free count that proves the criterion the run's pattern takes
    (:func:`~linkelf.system.rx_interference.symbols_needed`: for a PRBS31Q run at Clause 163 or Annex 120F the bit error ratio's
    bits, two per PAM4 symbol; for the FEC symbol error ratio its FEC symbols, five PAM4 symbols each). ``n_symbols``
    default: ``settle_ui``, ``needed`` and :data:`DELAY_MARGIN_UI` (the link's delay, whose symbols are not counted; Annex 174A's
    pass needs about 5e11 test blocks, the jitter's periods only), capped at ``max_symbols``. ``stimulus``: what the
    run sends (default PRBS31Q as 802.3 generates it). ``floor``: the link's dispersion, which scales the count's symbols (:func:`~linkelf.system.rx_interference.symbols_needed`).

    Examples
    --------
    >>> case_symbols("802.3ck-2022-163-KR", "F", settle_ui=20000)
    (45025, 23025)
    >>> case_symbols("802.3ck-2022-163-KR", "A", settle_ui=20000)
    (1350125, 1328125)
    >>> case_symbols("802.3ck-2022-162-CR", "F", settle_ui=20000)
    (45015, 23015)
    """
    p = _profile(profile)
    c = jitter_case(p, case)
    ip = interference_profile(p)
    periods = int(math.ceil(float(p.value("min_periods")) * _baud(p) / c.f_hz))
    count = RI.symbols_needed(ip, stimulus, floor=floor)
    need = periods
    least = 0
    if count is not None:
        need = max(need, count)
    else:
        least = FLOOR_SYMBOLS
    n = int(settle_ui) + max(need, least) + DELAY_MARGIN_UI if n_symbols is None else int(n_symbols)
    if max_symbols is not None:
        n = min(n, int(max_symbols))
    return n, need


def _decided(res):
    v = res.values
    if "decisions" not in v:
        raise ValueError("the run made no decisions: the receiver's last block decides")
    dec_start, dec = v["decisions"]
    sym, delay, first = np.asarray(v["symbols"]), int(v["delay_ui"]), int(v["counted_from_ui"])
    last = min(sym.size, dec_start + np.size(dec) - delay)
    return np.asarray(dec)[first + delay - dec_start: last + delay - dec_start], sym[first:last]


def judge_decisions(ip: Profile, decided, sent, *, pmd=None, confidence=None, stimulus: Stimulus | None = None, estimate=None,
                    floor=None):
    """A run's decided symbols judged by an interference tolerance profile's error criterion for the pattern the run sent, as
    :func:`~linkelf.system.rx_interference.run_interference_tolerance` judges (the shared rule,
    :func:`~linkelf.system.rx_interference.judge_error_criterion`): a PRBS31Q run at Clause 163 or Annex 120F by the bit
    error ratio of 163.9.3.5 j) or 120F.3.2.4 i) (whose procedures 163.9.3.6 and 120F.3.2.5 follow), a failure of which alone reads
    not proven; Clause 162 by the FEC symbol error ratio (its PRBS31Q stands in for scrambled idle encoded by FEC); Annex 174A with
    the methods the clause allows (178, 179, 176C, 176D) whichever the pattern.

    Parameters
    ----------
    stimulus : Stimulus, optional
        What the run sent; default PRBS31Q as 802.3 generates it.
    estimate : callable or mapping, optional
        The bit error ratio criterion's estimate where it is not a pass.

    Returns
    -------
    tuple
        ``(verdict, checks, criterion, held, needed)``.
    """
    return RI.judge_error_criterion(ip, decided, sent, stimulus=stimulus, pmd=pmd, confidence=confidence, estimate=estimate,
                                    floor=floor)


@dataclass(frozen=True)
class JitterCaseRun:
    """One case's run: ``case``; ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"``); ``checks`` (the calibration's, the jitter's
    periods counted, the criterion's); ``criterion``, ``held`` and ``needed`` (as the interference tolerance test's); ``counted_symbols``
    and ``periods_counted`` (of the case's jitter); ``n_symbols``, ``settle_ui``; ``ser``, ``ber``; ``seconds``; ``link`` (the
    configured test link)."""

    case: JitterCase
    verdict: str
    checks: tuple
    criterion: Mapping[str, object]
    held: Mapping[str, int]
    needed: Mapping[str, object]
    counted_symbols: int
    periods_counted: float
    n_symbols: int
    settle_ui: int
    ser: float
    ber: float
    seconds: float
    link: ConfiguredLink | None = field(default=None, repr=False)


@dataclass(frozen=True)
class JitterToleranceRun(Result):
    """What :func:`run_jitter_tolerance` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``verdict`` (``"pass"``
    when every case of the table passes, ``"fail"`` when one is proven failing, else ``"not proven"``), ``cases`` (a
    :class:`JitterCaseRun` per case run, by label), ``cases_run``, ``cases_required`` (the table's), ``calibrations`` (by case),
    ``precoding``, ``trained`` and ``pattern``; its provenance's ``overrides`` carry the pattern's label where the run sends a
    stand-in the clause does not allow."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


def _overall(verdicts: Mapping[str, str], required) -> str:
    """Every case of the table passed: pass; one failed: fail; else not proven.

    Examples
    --------
    >>> _overall({"A": "pass", "B": "pass"}, ("A", "B")), _overall({"A": "pass"}, ("A", "B")), _overall({"A": "fail"}, ("A", "B"))
    ('pass', 'not proven', 'fail')
    """
    if any(v == "fail" for v in verdicts.values()):
        return "fail"
    if set(required) <= set(verdicts) and all(verdicts[k] == "pass" for k in required):
        return "pass"
    return "not proven"


def _calibrations(p: Profile, calibration, labels) -> dict:
    mode = str(p.value("jtol_calibration"))
    if isinstance(calibration, JitterCalibration):
        if mode == "com_each_case":
            raise ProfileConflict(f"{p.name}: the clause computes the test channel's COM with each case's jitter-stressed transmitter "
                                  f"({p.parameters['jtol_calibration'].source}): give one calibration per case, by label")
        if calibration.case.label != p.value("jtol_calibration_case") or calibration.profile != p.name:
            raise ProfileConflict(f"{p.name}: the calibration is made at Case {p.value('jtol_calibration_case')}, not "
                                  f"{calibration.case.label} of {calibration.profile}")
        return {k: calibration for k in labels}
    if not isinstance(calibration, Mapping):
        raise TypeError("calibration is a JitterCalibration or a mapping of them by case label")
    if mode != "com_each_case":
        raise ProfileConflict(f"{p.name}: the clause calibrates the test channel once, at Case {p.value('jtol_calibration_case')} "
                              f"({p.parameters['jtol_calibration'].source}), and keeps it for every case: give that one calibration")
    out = {}
    for k in labels:
        if k not in calibration:
            raise ValueError(f"{p.name}: no calibration for case {k}")
        cal = calibration[k]
        if cal.case.label != k or cal.profile != p.name:
            raise ProfileConflict(f"{p.name}: the calibration given for case {k} was made at case {cal.case.label} of {cal.profile}")
        out[k] = cal
    return out


@runs_already_tracked                     # a clause's stress, already tracked
def run_jitter_tolerance(calibration, *, receiver: Link | Callable | None = None, cases=None, transmitter: PamTransmitter | None = None,
                         training=None, precoding: bool = False, stimulus: Stimulus | None = None, n_symbols: int | None = None,
                         settle_ui: int = 20000, max_symbols: int | None = None, seed: int = 0, engine=None, profiles=(),
                         pmd: str | None = None, confidence: float | None = None) -> JitterToleranceRun:
    """A receiver's jitter tolerance test, through the time-domain engine, at every case of the clause's table (or ``cases``).

    Parameters
    ----------
    calibration : JitterCalibration or mapping
        :func:`calibrate_jitter_tolerance`: Clauses 163, 178 and 179 one, at their calibration case, kept for every case; Clause
        162 one per case, by label.
    receiver : Link or callable, optional
        The receiver under test, its blocks after the channel, in the COM link's time (with its clock recovery and the route to
        its sampler, if it has one), or a function of a calibration giving it; default :func:`reference_receiver` with the deciding
        block the COM table names: the MLSD of 178A.1.10 on Clauses 178 and 179, whose tables set MLSE, the DFE
        elsewhere. The DFE receiver on 178 or 179: ``receiver=lambda cal: reference_receiver(cal, detector="dfe")``. Every case's
        sinusoid starts at its zero, where the receiver's loop starts, at its lock (:func:`jitter_tolerance_link`). A bang-bang
        loop under a large sinusoid beyond its bandwidth has a false lock: past about 0.707 UIpp its
        averaged edge curve gains a second stable zero, where a loop started 0.27 to 0.40 UI off can stay; started at its lock, the
        figures hold.
    cases : sequence of str, optional
        The cases to run (default all of the table's); a run of some only is never a pass.
    transmitter : PamTransmitter, optional
        The test transmitter without the case's jitter; default the COM link's with the unstressed numbers.
    training : mapping, Optimizer or callable, optional
        As :func:`~linkelf.system.rx_interference.run_interference_tolerance`: the transmitter's settings the receiver asks for,
        found on each calibration's link with no noise and no sinusoid; None: the taps COM chose.
    precoding : bool, default False
        Precoding at both ends where the clause lets the receiver ask (``jtol_precoding``).
    stimulus : Stimulus, optional
        Default PRBS31Q (802.3), the profile's ``jtol_run_pattern``. Where the clause's pattern is one PRBS31Q does not stand for
        (Clause 162's scrambled idle encoded by FEC), or for any other stimulus, the result's ``provenance.overrides`` say so with
        "no compliance claim" (:func:`~linkelf.system.rx_interference.pattern_overrides`); its verdict and values are unchanged.
    n_symbols, settle_ui, max_symbols : int, optional
        Each case's run (:func:`case_symbols`): the symbols run (default what a proven pass needs after ``settle_ui``), the
        symbols left out at the start while the receiver's loop settles, and a cap.
    seed : int, default 0
    engine : TimeDomainEngine, optional
    profiles : sequence of Profile, optional
        Design profiles to configure the links with.
    pmd, confidence
        As :func:`~linkelf.system.rx_interference.run_interference_tolerance`.

    Returns
    -------
    JitterToleranceRun

    Raises
    ------
    ProfileConflict
        ``precoding=True`` where the clause names none; a calibration made where the clause does not calibrate, or one given for
        every case where the clause has one per case (and the reverse); a case not of the table.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    first = calibration if isinstance(calibration, JitterCalibration) else next(iter(calibration.values()))
    p = _profile(first.profile)
    ip = interference_profile(p)
    if precoding and str(p.value("jtol_precoding")) != "requested by the receiver":
        raise ProfileConflict(f"{p.name}: its jitter tolerance test names no precoding ({p.parameters['jtol_precoding'].source})")
    required = tuple(c.label for c in jitter_cases(p))
    labels = required if cases is None else tuple(jitter_case(p, k).label for k in cases)
    cals = _calibrations(p, calibration, labels)
    engine = TimeDomainEngine() if engine is None else engine
    stimulus = Stimulus("PRBS31Q", convention="802.3") if stimulus is None else stimulus
    receivers, trained = {}, {}
    out, links = {}, {}
    for k in labels:
        cal = cals[k]
        key = id(cal)
        if key not in receivers:
            rx = receiver(cal) if callable(receiver) and not isinstance(receiver, Link) else receiver
            receivers[key] = reference_receiver(cal, seed=seed) if rx is None else rx
            quiet = _link(cal, _NO_JITTER, receivers[key], transmitter, False) if training is not None else None
            if quiet is not None and precoding:
                quiet = with_precoding(quiet, True)
            trained[key] = RI._train(training, configure(quiet, *profiles), stimulus, 20000, seed, engine) if quiet is not None else {}
        c = jitter_case(p, k)
        link = jitter_tolerance_link(cal, c, receiver=receivers[key], transmitter=transmitter)
        with warnings.catch_warnings():             # the stressed transmitter given its precoder and the settings the receiver asked
            warnings.simplefilter("ignore", JitterDoubleCountWarning)     # of it: the test's applied stress again
            if precoding:
                link = with_precoding(link, True)
            if trained[key]:
                link = link.with_settings(trained[key])
        conf = configure(link, *profiles)
        mode = "closed_loop" if link.routes else "open_loop"
        floor = PropagationFloor(conf, stimulus, engine=engine, mode=mode, seed=seed, skip_ui=int(settle_ui))
        n, need = case_symbols(p, c, settle_ui=settle_ui, n_symbols=n_symbols, max_symbols=max_symbols, stimulus=stimulus,
                               floor=floor if n_symbols is None else None)
        res = engine.run(conf, stimulus, int(n), seed=seed, mode=mode, skip_ui=int(settle_ui))
        decided, sent = _decided(res)
        verdict, crit_checks, criterion, held, needed = judge_decisions(          # the criterion the pattern takes
            ip, decided, sent, pmd=pmd, confidence=confidence, stimulus=stimulus,
            estimate=lambda res=res, conf=conf, sent=sent: RI.decision_estimate(res, conf, sent), floor=floor)
        periods = float(sent.size) * c.f_hz / _baud(p)
        enough = periods >= float(p.value("min_periods"))
        checks = list(cal.checks)
        checks.append(Check("jitter_periods_counted", "min", float(p.value("min_periods")), periods,
                            periods - float(p.value("min_periods")), bool(enough), p.parameters["min_periods"].source))
        checks += list(crit_checks)
        if verdict == "pass" and (not enough or not cal.passed):
            verdict = "not proven"                     # a pass needs the whole jitter seen and the calibration met
        needed = dict(needed)
        needed["symbols_for_the_jitter"] = need
        v = res.values
        out[k] = JitterCaseRun(c, verdict, tuple(checks), criterion, dict(held), needed, int(sent.size), periods, int(n), int(settle_ui),
                               float(v.get("ser", float("nan"))), float(v.get("ber", float("nan"))), float(v.get("seconds", float("nan"))),
                               conf)
        links[k] = conf
    verdict = _overall({k: r.verdict for k, r in out.items()}, required)
    values = {"verdict": verdict, "cases": out, "cases_run": labels, "cases_required": required,
              "calibrations": {k: cals[k] for k in labels}, "precoding": bool(precoding),
              "trained": {k: trained[id(cals[k])] for k in labels}, "pattern": stimulus.pattern}
    methods = (("measurement", "rx_jitter_tolerance"), ("calibration", str(p.value("jtol_calibration"))),
               ("sj_injection", "edge"), ("precoding", "on: 1/(1+D) mod 4 at both ends (135.5.7.2)" if precoding else "off"))
    prov = res.provenance
    cal_warnings = tuple(w for cal in {id(c): c for c in cals.values()}.values() for w in cal.warnings)
    overrides = RI.pattern_overrides(p, stimulus, pattern="jtol_pattern", run_pattern="jtol_run_pattern")   # the pattern
    prov = dataclasses.replace(prov, profiles=(p.name, ip.name) + tuple(x.name for x in profiles),
                               warnings=cal_warnings + tuple(prov.warnings), methods=prov.methods + methods,
                               overrides=tuple(prov.overrides) + overrides)
    return JitterToleranceRun(values=values, budget={}, provenance=prov, links=links)
