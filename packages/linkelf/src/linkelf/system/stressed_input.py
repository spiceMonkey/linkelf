"""The stressed input calibration of the 100 Gb/s per lane chip-to-module inputs (IEEE Std 802.3ck-2022 Annex 120G: the host's,
120G.3.3.5.2 and Table 120G-8; the module's, 120G.3.4.3.2 and Table 120G-10), through the eye opening of 120G.5.2.

The stressed signal comes from a pattern generator with sinusoidal, random and bounded uncorrelated jitter, an edge of a given
transition time and a given output equalization; it is calibrated at a test point by the reference receiver of 120G.5.2, adjusting
the generator's amplitude and random jitter (and its equalization) until the smallest eye's height is the table's target and VEC
lies within the table's range. :func:`calibrate_stressed_input` does it in the time-domain engine:

- **the generator** (:func:`stressed_generator`): a :class:`~linkelf.blocks.transmitter.PamTransmitter` whose edge is the Gaussian
  of Equation (93A-46) (the edge's shape is LinkElf's choice) with the T_r at which the transition time of 120G.3.1.4, measured on
  its output with no equalization (steps a)), is the table's 9 ps: 802.3-2022 120E.3.1.5 through the 40 GHz fourth-order
  Bessel-Thomson response of 120G.3.1.4 (:func:`generator_edge_s`; about 7.02 ps at 53.125 GBd, which so measured is about 10.57 ps), random jitter, the sinusoidal jitter of Case F of Table 162-17 (40 MHz, 0.05 UI
  peak to peak: steps b) of both procedures) and the equalization given (``"no equalization"``: c(0) = 1); bounded uncorrelated
  jitter only where the caller gives it (the text allows it to be absent from a generator);
- **the host's calibration** (120G.3.3.5.2): the generator's output stands for the signal at TP4 (the compliance boards are not
  modelled); the eye at TP4 is measured through the reference host channel of the requested mode's far end (Table 120G-5;
  :func:`~linkelf.system.eye_opening.reference_host_channel`) with Table 120G-11's TP4 far-end combinations, and checked at the near
  end (the long mode's 80 mm, the short mode's 0 mm);
- **the module's calibration** (120G.3.4.3.2): the low-loss case is the generator straight to TP1a; the high-loss case puts the test
  channel between (the PCB line of Table 162-21 lengthened to the target loss of Equation (120G-3) at 26.56 GHz, or the attenuator's
  own 296 mm: :func:`~linkelf.profiles.c2m.loss_case_length_mm`), and the reference receiver's g_DC + g_DC2 is limited to -10.5 dB;
  the same VEC with and without that limit is checked (step h));
- **the search**: the measured signal scales with the generator's amplitude through every linear part (the channel, the filters,
  the fit: :func:`~linkelf.core.analysis.eye_opening.eye_samples`), so one run per random jitter value gives the eye at every
  amplitude; the amplitude at which the eye height of the combination with the least VEC is the target is found by bisection, and
  the random jitter by bisection until that VEC lies within the table's range (its middle the aim). Among the equalizations given,
  in order of their far-end VEC at the initial random jitter (Table 120F-1's J_RMS, step c)), the first whose calibration meets
  every check is taken (steps g) and h): the minimization subject to the conditions; ``equalization_rule`` keeps the reading, the least-VEC equalization whatever its checks find). The equalizations searched by default are the profile's
  (:func:`~linkelf.profiles.c2m.generator_equalizations`): Figure 120F-3's five-tap model at six points, no
  equalization, a de-emphasis of 0.1, a pre-shoot of 0.1, a post-cursor of +0.05, and a pre-shoot of 0.025 or 0.05 with a
  post-cursor of +0.05 or +0.1; with the generator's edge by 120G.3.1.4, the host's near end and the module's low-loss case need a
  post-cursor, which the basic set (:data:`BASIC_EQUALIZATIONS`) and the first default (no equalization alone) lack.
- **the checks** (:class:`~linkelf.engines.timedomain.objective.Check`): the eye height at the target, VEC within its range, the
  differential peak-to-peak voltage at the calibration point not above the input's tolerance (Tables 120G-7 and 120G-9; read as the
  record's peak-to-peak on PRBS13Q through the test system's fourth-order Bessel-Thomson response of 40 GHz, 120G.3.1: 120G.5.1's
  signal levels are those of 802.3-2022 120E.3.1.2, which defines the differential voltage and names PRBS13Q but no reading of a
  peak-to-peak value, so 93.8.1.3's record peak-to-peak is taken, LinkElf's reading); the host's near-end VEC and eye height
  within Table 120G-3 (at most 12 dB, at least 15 mV); the module's high-loss VEC with and without the gain limit equal within
  ``vec_tolerance_db``.

**A reading of the host's step g).** 120G.3.3.5.2 g) asks the near-end VEC to be within Table 120G-8's limits (12 dB to 12.5 dB)
and, in the same sentence, the near-end VEC within Table 120G-3's (at most 12 dB): read here as the far-end VEC within Table 120G-8
(the eye being calibrated at the far end) and the near-end VEC and eye height within Table 120G-3.

**The crosstalk** (steps e)): the counter-propagating signals reach the calibrated lane through the compliance boards, whose coupling
LinkElf does not model; a caller's model of the crosstalk at the calibration point is taken (``crosstalk``: a link whose last block
gives it, run on PRBS31Q asynchronous to the generator, not scaled with it), and without one the calibration says it is left out:
the target eye is then reached with more random jitter in place of the crosstalk.

**The test** (:func:`run_stressed_input`; 120G.3.3.5, 120G.3.3.5.3 for the host, 120G.3.4.3, 120G.3.4.3.3 for the module): the calibrated signal, unchanged (the generator the calibration ran, at the amplitude it found, and the
module's high-loss test channel), with each sinusoidal jitter case of Table 162-17 in place of the calibration's Case F, sent on
PRBS31Q into the receiver under test (blocks after the test point, given by the caller; :func:`example_receiver` builds one of
LinkElf's), at the signaling rate range's two ends and its nominal rate (Tables 120G-7 and 120G-9), each run counted for its bit
errors and judged against 120G.1.1's BER (less than 1e-5) by the Clopper-Pearson interval at the profile's confidence
(:func:`~linkelf.system.stressed_rx.ber_check`), widened by the run's own dispersion where a DFE makes errors in bursts (``values["error_clustering"]`` of the time-domain run). The parts of the jitter tolerance test are reused: the case's sinusoid on the
generator's edges (:func:`~linkelf.system.rx_jitter_tolerance.case_transmitter`), its run length rule (at least ``min_periods``
whole periods of the case's jitter, :data:`~linkelf.system.rx_jitter_tolerance.DELAY_MARGIN_UI` for the link's delay) and its
overall verdict. A run's verdict is ``"pass"`` only when the interval proves the BER under the limit and the run spans the case's
jitter; ``"fail"`` when the interval proves it at or above; else ``"not proven"``, with the BER's upper bound and an estimate
extrapolated from the decision variable (labelled an estimate, never a verdict). A case whose calibration was not
met is **not run** (``"not run"``, its reason the checks that failed): a calibration is taken only when every check the profile's
procedure asks for is in it, at the profile's limits, and passed. The test passes when every case at every rate passes in every
calibration the clause requires (the host: the mode or modes it is tested in; the module: both loss cases), fails when one is
proven failing, and is not proven otherwise (a run of some cases, rates or loss cases only is never a pass).

Not modelled in the test: the counter-propagating crosstalk, which the text replaces by the device's own output (the calibration's
crosstalk generator is absent in the test); one lane is run; scrambled idle and the FEC counters are not (PRBS31Q's bit errors are
the text's first method).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.blocks.clock.base import _require_live
from linkelf.blocks.link import Link
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import eye_opening as E
from linkelf.core.operators.filters import bessel_thomson_zpk, zpk_response
from linkelf.core.signal.sources.stimulus import edge_filter
from linkelf.core.signal.sources.symbols import prbs31q
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import Check
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.c2m import MODES, eye_receiver, generator_equalizations, loss_case_length_mm, pcb_model, stressed_input_spec
from linkelf.profiles.jtol import standard_jtol_mask
from linkelf.profiles.rx_jitter_amplitude import JitterCase
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.eye_opening import CROSSTALK_SEED_OFFSET, _profile, capture_pattern, last_output, pcb_line_response, reference_host_channel
from linkelf.system.rx_jitter_tolerance import case_transmitter

__all__ = ["OBSERVATION_BW_GHZ", "NO_EQUALIZATION", "BASIC_EQUALIZATIONS", "EYE_HEIGHT_TOLERANCE_V", "StressedInputCalibration", "calibration_case",
           "generator_edge_s", "stressed_generator",
           "calibration_points", "calibrate_stressed_input", "checks_met",
           "TEST_CHANNEL_BLOCK", "TEST_CHANNEL_UI", "StressedInputTest", "StressedInputCaseRun", "StressedInputRun", "stressed_input_test",
           "stressed_input_cases", "stressed_input_rates_ppm", "calibration_key", "calibration_standing", "stressed_input_generator", "stressed_input_channel",
           "stressed_input_pulse", "stressed_input_link", "stressed_input_symbols", "tail_estimate", "example_receiver",
           "run_stressed_input"]

#: the test system's fourth-order Bessel-Thomson bandwidth for the output voltage (120G.3.1, 120G.3.2), GHz
OBSERVATION_BW_GHZ = 40.0
#: the generator's "no equalization" state (120G.3.3.5.1: c(0) = 1, every other coefficient 0)
NO_EQUALIZATION = (1.0,)
#: the basic equalizations (no equalization, a de-emphasis and a pre-shoot of 0.1), the first set searched: reachable by passing them; the default is the
#: profile's (:func:`~linkelf.profiles.c2m.generator_equalizations`)
BASIC_EQUALIZATIONS = {"no equalization": NO_EQUALIZATION, "de-emphasis 0.1": (0.9, -0.1), "pre-shoot 0.1": (-0.1, 0.9)}
#: how close a calibrated eye height comes to its target, V (LinkElf's choice: 0.5 % of the module's 10 mV)
EYE_HEIGHT_TOLERANCE_V = 5e-5
#: 3 dB frequency of the fourth-order Bessel-Thomson prototype, rad/s
_BT4_3DB = 2.1139176749042154


def calibration_case(profile) -> JitterCase:
    """The sinusoidal jitter of the calibration: Case F of Table 162-17 (steps b) of 120G.3.3.5.2 and 120G.3.4.3.2).

    Examples
    --------
    >>> calibration_case("802.3ck-2022-120G-C2M-host")
    JitterCase(label='F', f_hz=40000000.0, amplitude_pp_ui=0.05, source='IEEE Std 802.3ck-2022 162.9.5.4, Table 162-17')
    """
    spec = stressed_input_spec(_profile(profile))
    m = standard_jtol_mask(spec.jtol_cases)
    i = m.labels.index(spec.calibration_case)
    return JitterCase(m.labels[i], float(m.f_hz[i]), float(m.case_ui[i]), m.source)


@lru_cache(maxsize=32)
def _edge_for(target_s: float, baud_hz: float, samples_per_ui: int, bw_hz: float, edge_reference: str) -> float:
    from scipy import optimize

    from linkelf.core.analysis.transition_time import pam4_transition_times
    from linkelf.core.signal.sources.symbols import prbs13q

    sym = np.asarray(prbs13q())
    m = int(samples_per_ui)
    x = np.repeat(sym / 3.0, m)
    f = np.fft.rfftfreq(x.size, 1.0 / (baud_hz * m))
    obs = zpk_response(f, bessel_thomson_zpk(bw_hz / _BT4_3DB, 4))
    spec = np.fft.rfft(x)

    def measured(t_r):
        h = np.exp(-2.0 * (np.pi * f * t_r / 1.6832) ** 2)              # Equation (93A-46)
        y = np.fft.irfft(spec * h * obs, n=x.size)
        return pam4_transition_times(y, m, sym, edge_reference=edge_reference).time_ui / baud_hz

    if measured(1e-16) >= target_s:
        raise ValueError(f"the observation alone reads {measured(1e-16) * 1e12:.3f} ps, at or above the target {target_s * 1e12:g} ps")
    return float(optimize.brentq(lambda t: measured(t) - target_s, 1e-16, 2.0 * target_s, xtol=1e-17))


def generator_edge_s(profile, timebase: TimeBase | None = None) -> float:
    """The T_r of the pattern generator's Gaussian edge (Equation (93A-46)) at which the transition time of 120G.3.1.4 on its output
    is the table's (Tables 120G-8 and 120G-10, steps a)): 802.3-2022 120E.3.1.5 on PRBS13Q with no equalization, through the 40 GHz
    fourth-order Bessel-Thomson response of 120G.3.1.4, the profile's reading of the edge's place
    (:func:`~linkelf.profiles.c2m.output_transition_time`), solved on the edge alone (no jitter) at the time base's samples per UI.

    Examples
    --------
    >>> round(generator_edge_s("802.3ck-2022-120G-C2M-host") * 1e12, 2)
    7.02
    """
    from linkelf.profiles.c2m import output_transition_time

    p = _profile(profile)
    spec = stressed_input_spec(p)
    baud = float(p.value("baud_gbd")) * 1e9
    m = 32 if timebase is None else int(timebase.samples_per_ui)
    lim = output_transition_time(p, MODES[0] if isinstance(p.value("output_transition_time")["min_ps"], Mapping) else None)
    return _edge_for(float(spec.transition_time_s), baud, m, float(lim.observation_bw_hz), lim.edge_reference)


def stressed_generator(profile, *, rj_ui: float, equalization=NO_EQUALIZATION, amplitude_v: float = 0.5, case=None,
                       timebase: TimeBase | None = None, bounded=None, name: str = "pg") -> PamTransmitter:
    """The pattern generator of the stressed input (the module's notes): the Gaussian edge of Equation (93A-46) whose transition
    time by 120G.3.1.4 is the table's (:func:`generator_edge_s`), random jitter ``rj_ui``, the sinusoidal jitter of ``case`` (default the calibration's, Case F), the output
    equalization ``equalization`` (FFE taps; c(0) = 1 alone is no equalization) and a peak amplitude ``amplitude_v``.

    Parameters
    ----------
    bounded : BoundedJitter, optional
        The bounded uncorrelated jitter, where the generator makes it.
    timebase : TimeBase, optional
        Default the profile's rate at 32 samples per UI.
    """
    p = _profile(profile)
    spec = stressed_input_spec(p)
    baud = float(p.value("baud_gbd")) * 1e9
    tb = TimeBase(ui_s=1.0 / baud, samples_per_ui=32) if timebase is None else timebase
    if not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"the time base runs at {1.0 / tb.ui_s:g} Bd, the profile at {baud:g} Bd")
    if not float(rj_ui) >= 0:
        raise ValueError(f"rj_ui is at least 0, not {rj_ui!r}")
    taps = tuple(float(x) for x in equalization)
    extra = () if bounded is None else (bounded,)
    gen = PamTransmitter(name, tb, n_levels=4, amplitude_v=float(amplitude_v), ffe_taps=taps, jitter_rj_ui=float(rj_ui),
                         jitter_mode="edge", jitter_point="output", jitter_extra=extra,
                         edge=edge_filter("gaussian", generator_edge_s(p, tb), tb.dt_s))
    c = calibration_case(p) if case is None else case
    return case_transmitter(gen, c, max_offset_ui=max(0.5, float(c.amplitude_pp_ui)))


def calibration_points(profile, *, mode=None, loss_case=None, length_rule=None) -> dict:
    """Where a side's stressed signal is calibrated, each eye point's reference receiver and the response the signal at the
    calibration point is convolved with before it: ``{name: (EyeReceiver, response or None, role)}`` with role ``"target"`` (the eye
    the amplitude and jitter are set by), ``"near-end"`` (the host's check) or ``"unlimited"`` (the module's high-loss check without
    the gain limit). Also the response from the generator to the calibration point (``"__path__"``: the module's high-loss test
    channel, or None).

    Raises
    ------
    ProfileConflict
        A host without a mode, or a module without a loss case; a mode or loss case the text does not have.
    """
    p = _profile(profile)
    spec = stressed_input_spec(p)
    out = {}
    if spec.side == "host":
        if mode not in MODES:
            raise ProfileConflict(f"{p.name}: the host's stressed input is calibrated for the requested mode, one of {MODES}, not {mode!r}")
        if loss_case is not None:
            raise ProfileConflict(f"{p.name}: the host's stressed input has no loss cases (the module's has)")
        out["TP4 far-end"] = (eye_receiver(p, "TP4 far-end", eye_height_min_v=spec.eye_height_target_v),
                              reference_host_channel(p, mode, "far-end"), "target")
        out["TP4 near-end"] = (eye_receiver(p, "TP4 near-end", eye_height_min_v=spec.near_end_eye_height_min_v),
                               reference_host_channel(p, mode, "near-end"), "near-end")
        out["__path__"] = None
        return out
    if loss_case not in spec.loss_cases:
        raise ProfileConflict(f"{p.name}: the module's stressed input is calibrated in each of {sorted(spec.loss_cases)}, not {loss_case!r}")
    case = spec.loss_cases[loss_case]
    limit = case["gain_sum_max_db"]
    out["TP1a"] = (eye_receiver(p, "TP1a", eye_height_min_v=spec.eye_height_target_v, gain_sum_max_db=limit), None, "target")
    if limit is not None:
        out["TP1a without the gain limit"] = (eye_receiver(p, "TP1a", eye_height_min_v=spec.eye_height_target_v), None, "unlimited")
    length = loss_case_length_mm(p, loss_case, rule=length_rule)
    if length is None:
        out["__path__"] = None
    else:
        ch = case["channel"]
        out["__path__"] = pcb_line_response(dict(ch["pcb"]), length, c0_f=float(ch["c0_nf"]) * 1e-9, c1_f=float(ch["c1_nf"]) * 1e-9)
    return out


@dataclass(frozen=True)
class StressedInputCalibration(Result):
    """What :func:`calibrate_stressed_input` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``spec`` (the
    :class:`~linkelf.profiles.c2m.StressedInputSpec`), ``side``, ``mode``, ``loss_case``, ``calibrated`` (every check passed),
    ``rj_ui``, ``equalization`` (its label and taps), ``amplitude_v`` (the generator's peak amplitude), ``pp_v`` (the peak-to-peak
    voltage at the calibration point), ``eyes`` (per eye point, the :class:`~linkelf.core.analysis.eye_opening.EyeAtGains` of the
    combination the target eye takes, and each point's own), ``checks``, ``trace`` (each random jitter tried: its amplitude, eye
    height and VEC), ``by_equalization`` (each equalization's VEC at the initial random jitter), ``crosstalk`` and ``notes``; and the
    links it ran."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def calibrated(self) -> bool:
        return bool(self.values["calibrated"])

    @property
    def checks(self) -> tuple:
        return tuple(self.values["checks"])


class _Stage:
    """One run of the generator: every eye point's samples at each of its combinations, the signal at the calibration point (for
    its peak-to-peak), the crosstalk's there."""

    def __init__(self, samples, wave_cal, xt_cal):
        self.samples, self.wave_cal, self.xt_cal = samples, wave_cal, xt_cal


def _periodic(y, fs_hz, response):
    spec = np.fft.rfft(y)
    f = np.fft.rfftfreq(y.size, 1.0 / fs_hz)
    return np.fft.irfft(spec * response(f), n=y.size)


def _best(samples, rx, scale):
    """The reading of the combination with the least VEC at an amplitude scale, and its index."""
    reads = [E.read_samples(s, rx, scale=scale) for s in samples]
    i = min(range(len(reads)), key=lambda k: (reads[k].vec_db, k))
    return i, reads[i]


def checks_met(checks, *, near_end_required: bool = True) -> bool:
    """Whether a calibration's checks are met: every one passed, the host's near-end checks (``near_end_*``) only where they are
    required (``near_end_required``; :func:`calibrate_stressed_input`'s ``near_end``).

    Examples
    --------
    >>> ok, ne = Check("vec_db", "max", 12.5, 12.2, 0.3, True, ""), Check("near_end_vec_db", "max", 12.0, 20.1, -8.1, False, "")
    >>> checks_met([ok, ne]), checks_met([ok, ne], near_end_required=False), checks_met([ok])
    (False, True, True)
    """
    return all(c.passed for c in checks if near_end_required or not c.quantity.startswith("near_end_"))


@runs_already_tracked                     # a clause's stress, already tracked
def calibrate_stressed_input(profile, *, mode: str | None = None, loss_case: str | None = None, crosstalk: Link | None = None,
                             equalizations: Mapping | None = None, rj_bracket_ui=(0.0, 0.06), periods: int = 4,
                             settle_periods: int = 2, seed: int = 0, engine=None, timebase: TimeBase | None = None,
                             length_rule: str | None = None, bounded=None, vec_tolerance_db: float = 0.05,
                             eye_height_tolerance_v: float = EYE_HEIGHT_TOLERANCE_V, max_steps: int = 12,
                             equalization_rule: str = "least_far_end_vec_meeting_all", near_end: str = "every_mode") -> StressedInputCalibration:
    """The stressed input's calibration (the module's notes).

    Parameters
    ----------
    profile : Profile or str
        The host's or the module's chip-to-module profile (:mod:`linkelf.profiles.c2m`).
    mode : {"short", "long"}, optional
        The host's requested mode (needed for the host).
    loss_case : {"low-loss", "high-loss"}, optional
        The module's case (needed for the module; each is calibrated apart).
    crosstalk : Link, optional
        The counter-propagating crosstalk at the calibration point.
    equalizations : mapping of str to taps, optional
        The generator's output equalizations to choose from; default the profile's (:func:`~linkelf.profiles.c2m.generator_equalizations`, six points of Figure 120F-3's model with pre-shoot and post-cursor
        together); the basic set is :data:`BASIC_EQUALIZATIONS`.
    rj_bracket_ui : (float, float), default (0, 0.06)
        The random jitter searched, UI RMS.
    periods, settle_periods : int
        Repetitions of PRBS13Q kept per run, and run first.
    seed : int, default 0
    engine : TimeDomainEngine, optional
    timebase : TimeBase, optional
        The generator's; default the profile's rate at 32 samples per UI.
    length_rule : {"target_il", "attenuator"}, optional
        The module's high-loss test channel (:func:`~linkelf.profiles.c2m.loss_case_length_mm`).
    bounded : BoundedJitter, optional
        Bounded uncorrelated jitter on the generator.
    vec_tolerance_db : float, default 0.05
        How close the module's high-loss VEC with and without the gain limit must be to count as the same.
    eye_height_tolerance_v : float, default :data:`EYE_HEIGHT_TOLERANCE_V`
        How close the eye height must come to its target: the eye height of the combination with the least VEC can step where that
        combination changes with the amplitude, so the amplitude found may leave it a little above the target.
    max_steps : int, default 12
        Bisection steps of the random jitter.
    equalization_rule : {"least_far_end_vec_meeting_all", "least_far_end_vec"}, default "least_far_end_vec_meeting_all"
        How the generator's equalization is chosen among ``equalizations`` (120G.3.3.5.2 g), 120G.3.4.3.2 h): the generator's
        equalization is adjusted to minimize VEC, so that the eye meets the conditions the same sentence lists). Two readings:
        ``"least_far_end_vec_meeting_all"`` (the default): the minimization subject to those conditions; the
        equalizations are calibrated in order of their VEC at the initial random jitter, the first whose calibration meets every check
        taken (none meeting them: the first's, reported not met). ``"least_far_end_vec"`` (kept as a keyword):
        the one with the least VEC at the initial random jitter, then calibrated, its checks reported whatever they find. Neither
        loosens a condition; they differ where the least-VEC equalization fails a check another meets (the host's short mode with
        The generator edge: a pre-shoot of 0.1 failed the near end, one of 0.05 met it).
    near_end : {"every_mode", "long_mode"}, default "every_mode"
        The host's near-end checks: required in every mode (the default, 120G.3.3.5.2 g) states them with no mode), or
        required in the long mode only and reported in the short mode (``"long_mode"``: 120G.3.3.5.1 lists the measurement receiver's
        reference host channel for the far-end calibration in either mode and for the near-end verification in the long mode). The
        module has no near-end check.

    Returns
    -------
    StressedInputCalibration

    Raises
    ------
    ProfileConflict
        As :func:`calibration_points`.
    ValueError
        A bracket that is not two values at least 0, increasing; no equalization.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    spec = stressed_input_spec(p)
    points = calibration_points(p, mode=mode, loss_case=loss_case, length_rule=length_rule)
    path = points.pop("__path__")
    target_name = next(k for k, v in points.items() if v[2] == "target")
    eqs = generator_equalizations(p) if equalizations is None else {str(k): tuple(float(x) for x in v)
                                                                       for k, v in equalizations.items()}
    if not eqs:
        raise ValueError("give at least one equalization")
    if equalization_rule not in ("least_far_end_vec", "least_far_end_vec_meeting_all"):
        raise ValueError(f"equalization_rule is 'least_far_end_vec' or 'least_far_end_vec_meeting_all', not {equalization_rule!r}")
    if near_end not in ("every_mode", "long_mode"):
        raise ValueError(f"near_end is 'every_mode' or 'long_mode', not {near_end!r}")
    near_end_required = not (near_end == "long_mode" and mode == "short")
    lo, hi = (float(x) for x in rj_bracket_ui)
    if not 0 <= lo < hi:
        raise ValueError(f"rj_bracket_ui is two values, at least 0 and increasing, not {rj_bracket_ui!r}")
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    target = spec.eye_height_target_v
    links, notes, warnings = {}, [], []
    tol = spec.input_tolerance_pp_v[mode] if isinstance(spec.input_tolerance_pp_v, Mapping) else spec.input_tolerance_pp_v
    xt_raw = None
    prov = None

    def run_generator(rj, taps, label):
        nonlocal prov
        gen = stressed_generator(p, rj_ui=rj, equalization=taps, timebase=timebase, bounded=bounded)
        conf = configure(Link.chain(gen))
        links[label] = conf
        cap = capture_pattern(engine, conf, periods=periods, settle_periods=settle_periods, seed=seed)
        prov = prov or cap.provenance
        warnings.extend(f"{label}: {w}" for w in cap.provenance.warnings)
        return cap

    def crosstalk_wave(n_samples, m):
        nonlocal xt_raw
        if crosstalk is None:
            return None
        if xt_raw is None:
            xconf = configure(crosstalk)
            links["crosstalk"] = xconf
            n = n_samples // m + int(settle_periods) * 8191
            res = engine.run(xconf, Stimulus("symbols", symbols=np.asarray(prbs31q(n), dtype=int)), n, seed=int(seed) + CROSSTALK_SEED_OFFSET)
            xy = last_output(res, xconf)
            if xy.size < n_samples:
                raise ValueError("the crosstalk's run is shorter than the capture: run it on the generator's time base")
            xt_raw = xy[-n_samples:]
        return xt_raw

    def stage(rj, taps, label) -> _Stage:
        cap = run_generator(rj, taps, label)
        fs = cap.m * baud
        y = cap.y if path is None else _periodic(cap.y, fs, path)              # the signal at the calibration point
        xt = crosstalk_wave(cap.y.size, cap.m)
        samples = {}
        for name, (rx, ch, _) in points.items():
            c = E.prepare_capture(y, cap.symbols, cap.m, rx, channel=ch)
            ex = None if xt is None else E.follow_capture(xt, c, rx, samples_per_ui=cap.m, channel=ch)
            samples[name] = [E.eye_samples(c, rx, a, b, extra=ex) for a, b in rx.gains]
        bt4 = bessel_thomson_zpk(OBSERVATION_BW_GHZ * 1e9 / _BT4_3DB, 4)
        obs = (lambda f: zpk_response(f, bt4))
        return _Stage(samples, _periodic(y, fs, obs), None if xt is None else _periodic(xt, fs, obs))

    def solve_amplitude(st: _Stage):
        rx = points[target_name][0]
        ss = st.samples[target_name]

        def eh(a):
            return _best(ss, rx, a)[1].eye_height_v

        a_lo, a_hi = 1.0, 1.0
        if eh(1.0) < target:
            while eh(a_hi) < target and a_hi < 1e6:
                a_lo, a_hi = a_hi, 2.0 * a_hi
        else:
            while eh(a_lo) >= target and a_lo > 1e-6:
                a_hi, a_lo = a_lo, 0.5 * a_lo
        for _ in range(60):
            mid = 0.5 * (a_lo + a_hi)
            if eh(mid) < target:
                a_lo = mid
            else:
                a_hi = mid
            if a_hi - a_lo <= 1e-7 * a_hi:
                break
        return a_hi

    def assess(st: _Stage, a):
        out = {}
        for name, (rx, _, role) in points.items():
            i, r = _best(st.samples[name], rx, a)
            out[name] = r
        wave = a * st.wave_cal + (0.0 if st.xt_cal is None else st.xt_cal)
        return out, float(wave.max() - wave.min())

    # the equalization: the least far-end VEC at the initial random jitter (Table 120F-1's J_RMS)
    rj0 = min(max(float(spec.initial_jitter["jrms_ui"]), lo), hi)
    by_eq = {}
    for label, taps in eqs.items():
        st = stage(rj0, taps, f"generator, {label}, RJ {rj0:g} UI")
        a = solve_amplitude(st)
        eyes, _ = assess(st, a)
        by_eq[label] = {"rj_ui": rj0, "amplitude_scale": a, "vec_db": eyes[target_name].vec_db}
    # the random jitter: VEC within the table's range, its middle the aim
    aim = 0.5 * (spec.vec_min_db + spec.vec_max_db)

    def inside(v):
        return spec.vec_min_db <= v <= spec.vec_max_db

    def search(eq_label):
        """The random jitter's bisection with one equalization, and the checks of what it reaches."""
        taps = eqs[eq_label]
        trace, found = [], []

        def at(rj):
            st = stage(rj, taps, f"generator, {eq_label}, RJ {rj:g} UI")
            a = solve_amplitude(st)
            eyes, pp = assess(st, a)
            trace.append({"rj_ui": rj, "amplitude_scale": a, "eye_height_v": eyes[target_name].eye_height_v,
                          "vec_db": eyes[target_name].vec_db, "pp_v": pp})
            return rj, st, a, eyes, pp

        r_lo, r_hi = lo, hi
        best = at(r_lo)
        if not inside(best[3][target_name].vec_db) and best[3][target_name].vec_db < spec.vec_min_db:
            top = at(r_hi)
            if top[3][target_name].vec_db < spec.vec_min_db:
                best = top
                found.append(f"VEC stays below {spec.vec_min_db:g} dB up to {r_hi:g} UI of random jitter: widen rj_bracket_ui")
            else:
                best = top if inside(top[3][target_name].vec_db) else best
                for _ in range(int(max_steps)):
                    if inside(best[3][target_name].vec_db) and abs(best[3][target_name].vec_db - aim) < 0.05:
                        break
                    mid = 0.5 * (r_lo + r_hi)
                    cur = at(mid)
                    if cur[3][target_name].vec_db < aim:
                        r_lo = mid
                    else:
                        r_hi = mid
                    if inside(cur[3][target_name].vec_db) and (not inside(best[3][target_name].vec_db) or
                                                               abs(cur[3][target_name].vec_db - aim) < abs(best[3][target_name].vec_db - aim)):
                        best = cur
        elif best[3][target_name].vec_db > spec.vec_max_db:
            found.append(f"VEC is above {spec.vec_max_db:g} dB with no random jitter: the stress is too much for this generator and "
                         "equalization (give other equalizations)")
        rj, st, a, eyes, pp = best
        te = eyes[target_name]
        checks = [Check("eye_height_v", "target", target, te.eye_height_v, -abs(te.eye_height_v - target),
                        bool(abs(te.eye_height_v - target) <= float(eye_height_tolerance_v)), spec.source),
                  Check("vec_db", "min", spec.vec_min_db, te.vec_db, te.vec_db - spec.vec_min_db, bool(te.vec_db >= spec.vec_min_db),
                        spec.source),
                  Check("vec_db", "max", spec.vec_max_db, te.vec_db, spec.vec_max_db - te.vec_db, bool(te.vec_db <= spec.vec_max_db),
                        spec.source),
                  Check("pp_v", "max", tol, pp, tol - pp, bool(pp <= tol), spec.source)]
        for name, (rx, _, role) in points.items():
            r = eyes[name]
            if role == "near-end":
                checks += [Check("near_end_vec_db", "max", spec.near_end_vec_max_db, r.vec_db, spec.near_end_vec_max_db - r.vec_db,
                                 bool(r.vec_db <= spec.near_end_vec_max_db), spec.source),
                           Check("near_end_eye_height_v", "min", spec.near_end_eye_height_min_v, r.eye_height_v,
                                 r.eye_height_v - spec.near_end_eye_height_min_v, bool(r.eye_height_v >= spec.near_end_eye_height_min_v),
                                 spec.source)]
            elif role == "unlimited":
                d = abs(r.vec_db - te.vec_db)
                checks.append(Check("vec_difference_db", "max", float(vec_tolerance_db), d, float(vec_tolerance_db) - d,
                                    bool(d <= vec_tolerance_db), spec.source))
        met = checks_met(checks, near_end_required=near_end_required)
        return {"label": eq_label, "taps": taps, "best": best, "trace": trace, "notes": found, "checks": checks, "met": met}

    # the equalization (120G.3.3.5.2 g), 120G.3.4.3.2 h)): "least_far_end_vec", the least VEC at the initial random jitter;
    # "least_far_end_vec_meeting_all", the least of those whose calibration meets every check, tried in that order
    order = sorted(by_eq, key=lambda k: (by_eq[k]["vec_db"], k))
    tried = []
    chosen = None
    for k in (order if equalization_rule == "least_far_end_vec_meeting_all" else order[:1]):
        res_k = search(k)
        tried.append({"label": k, "met": res_k["met"], "rj_ui": res_k["best"][0], "vec_db": res_k["best"][3][target_name].vec_db})
        if chosen is None:
            chosen = res_k
        if res_k["met"]:
            chosen = res_k
            break
    if equalization_rule == "least_far_end_vec_meeting_all" and not chosen["met"]:
        notes.append("no equalization given meets every check: the one with the least VEC at the initial random jitter is reported")
    eq_label, taps, trace = chosen["label"], chosen["taps"], chosen["trace"]
    notes.extend(chosen["notes"])
    rj, st, a, eyes, pp = chosen["best"]
    checks = chosen["checks"]
    if crosstalk is None:
        notes.append("the counter-propagating crosstalk is left out: LinkElf does not model the compliance boards' coupling; the "
                     "target eye is reached with the generator's random jitter in its place (give crosstalk= to add a model of it)")
    if spec.side == "module" and path is not None:
        notes.append(f"the high-loss test channel: the PCB line of Table 162-21, {loss_case_length_mm(p, loss_case, rule=length_rule):.1f} mm "
                     f"({length_rule or 'target_il'})")
    if spec.side == "host":
        notes.append("120G.3.3.5.2 g) read as the far-end VEC within Table 120G-8 and the near-end VEC and eye height within Table 120G-3")
        if not near_end_required:
            notes.append("the near-end checks reported, not required: 120G.3.3.5.1 names the near-end verification for the long mode "
                         "only (near_end='long_mode')")
    if equalization_rule != "least_far_end_vec":
        notes.append(f"the equalization by {equalization_rule!r}: tried {', '.join(x['label'] for x in tried)}")
    gen_amp = a * 0.5
    values = {"spec": spec, "side": spec.side, "mode": mode, "loss_case": loss_case,
              "calibrated": bool(chosen["met"]), "rj_ui": rj, "equalization": {"label": eq_label, "taps": taps},
              "amplitude_v": gen_amp, "pp_v": pp, "eyes": eyes, "target": target_name, "checks": tuple(checks),
              "trace": tuple(trace), "by_equalization": by_eq, "crosstalk": crosstalk is not None, "notes": tuple(notes),
              "length_rule": length_rule, "vec_tolerance_db": float(vec_tolerance_db), "equalization_rule": equalization_rule,
              "near_end": near_end, "near_end_required": bool(near_end_required), "tried": tuple(tried)}
    methods = (("measurement", "c2m_stressed_input_calibration"), ("crosstalk", "given" if crosstalk is not None else "left out"))
    prov = dataclasses.replace(prov, profiles=(p.name,), warnings=tuple(warnings), methods=prov.methods + methods)
    return StressedInputCalibration(values=values, budget={}, provenance=prov, links=links)


# ================================================================== the test

#: the block name of the module's high-loss test channel in a test link
TEST_CHANNEL_BLOCK = "test channel"
#: the length of the high-loss test channel's impulse response, UI (its line's delay, 142 UI, and its skin-loss tail fit inside)
TEST_CHANNEL_UI = 2048
#: the energy the test channel's impulse response may leave in its last tenth (a longer one is refused)
_TAIL_ENERGY = 1e-7


class StressedInputTest(NamedTuple):
    """A side's stressed input test as the profile states it (:func:`stressed_input_test`): ``side``; ``pattern`` (PRBS31Q);
    ``requires`` (``"modes"``: the host's, each mode it is tested in; ``"loss_cases"``: the module's, both); ``rates`` (the
    rule, ``"ends_and_nominal"``); ``confidence``; ``min_periods``; ``max_offset_ui`` (the generator's jittered hold); ``ber_max``
    (120G.1.1); ``source``."""

    side: str
    pattern: str
    requires: str
    rates: str
    confidence: float
    min_periods: float
    max_offset_ui: float
    ber_max: float
    source: str


def stressed_input_test(profile) -> StressedInputTest:
    """The stressed input test's parameters of a chip-to-module profile.

    Examples
    --------
    >>> t = stressed_input_test("802.3ck-2022-120G-C2M-module")
    >>> t.side, t.pattern, t.requires, t.confidence, t.ber_max
    ('module', 'PRBS31Q', 'loss_cases', 0.99, 1e-05)
    """
    p = _profile(profile)
    v = p.value("stressed_input_test")
    return StressedInputTest(str(p.value("side")), str(v["pattern"]), str(v["requires"]), str(v["rates"]), float(v["confidence"]),
                             float(v["min_periods"]), float(v["max_offset_ui"]), float(p.value("ber_max")),
                             p.parameters["stressed_input_test"].source)


def stressed_input_cases(profile) -> tuple[JitterCase, ...]:
    """The sinusoidal jitter cases of the test, in the table's order: the six of Table 162-17 (120G.3.3.5.3, 120G.3.4.3.3).

    Examples
    --------
    >>> [(c.label, c.f_hz, c.amplitude_pp_ui) for c in stressed_input_cases("802.3ck-2022-120G-C2M-host")][::5]
    [('A', 40000.0, 5.0), ('F', 40000000.0, 0.05)]
    """
    m = standard_jtol_mask(stressed_input_spec(_profile(profile)).jtol_cases)
    return tuple(JitterCase(lab, float(f), float(a), m.source) for lab, f, a in zip(m.labels, m.f_hz, m.case_ui))


def _case(profile, case) -> JitterCase:
    cases = {c.label: c for c in stressed_input_cases(profile)}
    src = next(iter(cases.values())).source
    if isinstance(case, JitterCase):
        known = cases.get(case.label)
        if known is None or (known.f_hz, known.amplitude_pp_ui) != (float(case.f_hz), float(case.amplitude_pp_ui)):
            raise ProfileConflict(f"{case!r} is not a case of {src}")
        return known
    if case not in cases:
        raise ProfileConflict(f"the stressed input test's cases are {sorted(cases)} ({src}), not {case!r}")
    return cases[case]


def stressed_input_rates_ppm(profile) -> tuple[float, ...]:
    """The signaling rates the test runs at, as offsets from the nominal rate, ppm: the range's two ends and its nominal rate
    (Table 120G-7 for the host, Table 120G-9 for the module; LinkElf's reading of "any signaling rate in the range": a receiver
    that holds the BER at both ends and in the middle is taken to hold it between).

    Examples
    --------
    >>> stressed_input_rates_ppm("802.3ck-2022-120G-C2M-host")
    (-100.0, 0.0, 100.0)
    """
    from linkelf.profiles.electrical_limits import signaling_rate_range

    p = _profile(profile)
    rule = stressed_input_test(p).rates
    if rule != "ends_and_nominal":
        raise ProfileConflict(f"{p.name}: a rate rule this builder knows is 'ends_and_nominal', not {rule!r}")
    tol = float(signaling_rate_range(p.name, "receiver").tolerance_ppm)
    return (-tol, 0.0, tol)


def calibration_key(calibration: StressedInputCalibration) -> str:
    """What a calibration is of: the host's mode or the module's loss case."""
    v = calibration.values
    return str(v["mode"] if v["side"] == "host" else v["loss_case"])


def _expected_checks(spec, cal: StressedInputCalibration) -> list:
    """The checks the procedure asks for, (quantity, bound, limit or None): the profile's limits, not the calibration's."""
    v = cal.values
    tol = spec.input_tolerance_pp_v[v["mode"]] if isinstance(spec.input_tolerance_pp_v, Mapping) else spec.input_tolerance_pp_v
    want = [("eye_height_v", "target", spec.eye_height_target_v), ("vec_db", "min", spec.vec_min_db),
            ("vec_db", "max", spec.vec_max_db), ("pp_v", "max", float(tol))]
    if spec.side == "host":
        if v.get("near_end_required", True):
            want += [("near_end_vec_db", "max", spec.near_end_vec_max_db),
                     ("near_end_eye_height_v", "min", spec.near_end_eye_height_min_v)]
    elif spec.loss_cases[v["loss_case"]]["gain_sum_max_db"] is not None:
        want.append(("vec_difference_db", "max", None))
    return want


def calibration_standing(profile, calibration: StressedInputCalibration) -> tuple[bool, tuple[str, ...]]:
    """Whether a calibration is met, by the profile's procedure: ``(met, reasons)``, the reasons naming each check that failed.

    The calibration's checks are read against the profile's own: every check the procedure asks for (Table 120G-8, with the near
    end's of Table 120G-3 where the calibration's reading requires them, and the input tolerance of Table 120G-7, for the host;
    Table 120G-10 and Table 120G-9 for the module, with the high-loss case's VEC with and without the gain limit) must be in it, at
    the profile's limit; the calibration is met when each passed.

    Raises
    ------
    ProfileConflict
        A calibration of the other side (a module's test asked of a host calibration, or the reverse); one another profile made
        (another name, or another stressed input specification); a check the procedure asks for that is missing, or at another
        limit than the profile's.
    """
    p = _profile(profile)
    spec = stressed_input_spec(p)
    if not isinstance(calibration, StressedInputCalibration):
        raise TypeError(f"a calibration is a StressedInputCalibration (calibrate_stressed_input), not {type(calibration).__name__}")
    v = calibration.values
    if v["side"] != spec.side:
        raise ProfileConflict(f"{p.name} tests the {spec.side}'s input; the calibration is of the {v['side']}'s")
    made_by = tuple(calibration.provenance.profiles) if calibration.provenance is not None else ()
    if made_by[:1] != (p.name,) or v["spec"] != spec:
        raise ProfileConflict(f"the calibration was made for {made_by[:1] or 'no profile'} with its own stressed input values, not by "
                              f"{p.name}: calibrate with the profile the test runs on")
    checks = list(v["checks"])
    reasons = []
    for q, bound, limit in _expected_checks(spec, calibration):
        got = [c for c in checks if c.quantity == q and c.bound == bound]
        if len(got) != 1:
            raise ProfileConflict(f"the calibration holds {len(got)} {q} ({bound}) checks; the procedure asks for one ({spec.source})")
        c = got[0]
        if limit is not None and not math.isclose(float(c.limit), float(limit), rel_tol=1e-12, abs_tol=0.0):
            raise ProfileConflict(f"the calibration's {q} ({bound}) is judged against {c.limit:g}, the profile's limit is {limit:g}")
        if not c.passed:
            reasons.append(f"{q} ({bound} {c.limit:g}): {c.measured:g}")
    return not reasons, tuple(reasons)


def _calibrated_generator(calibration: StressedInputCalibration) -> PamTransmitter:
    """The generator the calibration ran at the random jitter and equalization it took, at the amplitude it found, without its
    sinusoid (the calibration's Case F)."""
    from linkelf.core.noise.jitter import PeriodicJitter

    v = calibration.values
    p = _profile(calibration.provenance.profiles[0])
    label = f"generator, {v['equalization']['label']}, RJ {v['rj_ui']:g} UI"
    conf = calibration.links.get(label)
    if conf is not None:
        gen = conf.link.blocks[conf.link.through[0]]
    else:                                            # a calibration without its links: built again from its values
        gen = stressed_generator(p, rj_ui=float(v["rj_ui"]), equalization=v["equalization"]["taps"])
    tone = gen.jitter_extra[-1] if gen.jitter_extra else None
    cal_case = calibration_case(p)
    if not (isinstance(tone, PeriodicJitter) and len(tone.tones) == 1 and math.isclose(tone.tones[0][0], cal_case.peak_ui)
            and math.isclose(tone.tones[0][1], cal_case.f_hz)):
        raise ValueError("the calibration's generator does not end its jitter with the calibration case's sinusoid")
    return dataclasses.replace(gen, amplitude_v=float(v["amplitude_v"]), jitter_extra=tuple(gen.jitter_extra[:-1]))


#: no sinusoid: the test generator built as at every case (its delay the same), for a receiver's design and its detector's S-curve
_NO_SJ = JitterCase("none", 1e6, 0.0, "no sinusoid")


def stressed_input_generator(calibration: StressedInputCalibration, case=None) -> PamTransmitter:
    """The test's pattern generator at a case (120G.3.3.5.3, 120G.3.4.3.3: the test repeated with the sinusoidal jitter set to each
    case of Table 162-17): the calibrated generator unchanged (its random and bounded jitter, edge and output equalization, the
    amplitude the calibration found) with the case's sinusoid in place of Case F's, its jittered hold built for the profile's
    ``max_offset_ui`` at every case, so that its delay is the same. ``case`` None: no sinusoid (a receiver's design).

    Raises
    ------
    ProfileConflict
        A case not of Table 162-17.
    """
    p = _profile(calibration.provenance.profiles[0])
    c = _NO_SJ if case is None else _case(p, case)
    return case_transmitter(_calibrated_generator(calibration), c, max_offset_ui=stressed_input_test(p).max_offset_ui)


def stressed_input_channel(calibration: StressedInputCalibration, *, n_ui: int = TEST_CHANNEL_UI):
    """The module's high-loss test channel as a block (120G.3.4.3.2 f)): the response the calibration put between the generator and
    TP1a as an impulse response of ``n_ui`` UI, a :class:`~linkelf.blocks.linear.ConvolutionFIR` named :data:`TEST_CHANNEL_BLOCK`;
    None where the calibration has none (the host's, and the module's low-loss case).

    Raises
    ------
    ValueError
        An impulse response that has not died out within ``n_ui`` UI.
    """
    from linkelf.blocks.linear import ConvolutionFIR

    v = calibration.values
    if v["side"] != "module":
        return None
    p = _profile(calibration.provenance.profiles[0])
    path = calibration_points(p, loss_case=v["loss_case"], length_rule=v.get("length_rule"))["__path__"]
    if path is None:
        return None
    tb = _calibrated_generator(calibration).timebase
    n = int(n_ui) * tb.samples_per_ui
    h = np.fft.irfft(path(np.fft.rfftfreq(n, tb.dt_s)), n=n)
    tail = float(np.sum(h[int(0.9 * n):] ** 2)) / float(np.sum(h ** 2))
    if tail > _TAIL_ENERGY:
        raise ValueError(f"the test channel's impulse response leaves {tail:.2g} of its energy in its last tenth of {n_ui} UI: give more n_ui")
    return ConvolutionFIR(TEST_CHANNEL_BLOCK, h, tb)


def stressed_input_pulse(calibration: StressedInputCalibration, blocks=()) -> np.ndarray:
    """The response after ``blocks`` (each with a linear view) to one symbol of the generator's peak level, on its sample grid, in a
    test link's time (the generator with no sinusoid and the module's high-loss test channel first): what a receiver under test is
    designed on."""
    gen = stressed_input_generator(calibration)
    chain = [b for b in (stressed_input_channel(calibration),) if b is not None] + list(blocks)
    h0 = float(gen.amplitude_v) * gen.symbol_response()                 # one symbol of the peak level
    m = gen.timebase.samples_per_ui
    span = h0.size + sum(int(np.size(getattr(b, "taps", ()))) for b in chain) + 512 * m
    n = 1 << int(math.ceil(math.log2(span)))
    f = np.fft.rfftfreq(n, gen.timebase.dt_s)
    spec = np.fft.rfft(h0, n=n)
    from linkelf.blocks.linear import ConvolutionFIR

    for b in chain:                                  # an FIR by its taps' transform (its linear view is a dense sum over every tap)
        spec = spec * (np.fft.rfft(b.taps, n=n) if isinstance(b, ConvolutionFIR) else b.linear(f).h)
    return np.fft.irfft(spec, n=n)


def _with_rate(receiver: Link, rate_ppm: float) -> Link:
    """The receiver with every sampler's clock offset from the generator's by ``rate_ppm`` (a generator faster by r ppm is the
    receiver's clock slow by r ppm against it: :class:`~linkelf.core.noise.jitter.FrequencyOffset` of +r)."""
    from linkelf.blocks.receiver import Sampler
    from linkelf.core.noise.jitter import FrequencyOffset

    if not rate_ppm:
        return receiver
    blocks = dict(receiver.blocks)
    for n, b in blocks.items():
        if isinstance(b, Sampler):
            blocks[n] = dataclasses.replace(b, jitter_extra=tuple(b.jitter_extra) + (FrequencyOffset(float(rate_ppm)),))
    return dataclasses.replace(receiver, blocks=blocks, aggressors=list(receiver.aggressors), routes=list(receiver.routes))


def stressed_input_link(calibration: StressedInputCalibration, case, receiver: Link, *, rate_ppm: float = 0.0) -> Link:
    """The test link of a case at a rate: the test generator (:func:`stressed_input_generator`), the module's high-loss test channel where the
    calibration has one (:func:`stressed_input_channel`), and the receiver under test, its samplers' clocks offset by ``rate_ppm`` from
    the generator's. ``case`` None: no sinusoid.

    The receiver is given in a test link's time (its samplers' phases count from the start of the run through the generator's
    delay, the same at every case: :func:`stressed_input_pulse`).

    Raises
    ------
    LinkError
        A receiver that holds a name of the test system's blocks; a receiver whose clock recovery is not live (a
        locked or stated loop has no slew limit or slip, which the test exists to find).
    """
    from linkelf.blocks.link import LinkError

    _require_live(receiver, "a stressed input test")
    gen = stressed_input_generator(calibration, case)
    ch = stressed_input_channel(calibration)
    blocks = {gen.name: gen}
    through = [gen.name]
    if ch is not None:
        blocks[ch.name] = ch
        through.append(ch.name)
    clash = set(receiver.blocks) & set(blocks)
    if clash:
        raise LinkError(f"the receiver holds names of the test system's blocks: {sorted(clash)}")
    rx = _with_rate(receiver, rate_ppm)
    blocks.update(rx.blocks)
    return Link(blocks=blocks, through=tuple(through + list(rx.through)), aggressors=[], routes=list(rx.routes),
                adapters=dict(rx.adapters), feeds=dict(rx.feeds), feed_symbols=dict(rx.feed_symbols))


def stressed_input_symbols(profile, case, *, settle_ui: int, n_symbols: int | None = None,
                           max_symbols: int | None = None, dispersion: float = 1.0) -> tuple[int, int]:
    """How long a case's run is: ``(n_symbols, needed)``, ``needed`` the counted symbols a proven pass needs: the more of
    ``min_periods`` whole periods of the case's jitter and the bits an error-free run needs to prove the BER under 120G.1.1's limit at
    the profile's confidence (:func:`~linkelf.system.stressed_rx.ber_check`), at two bits per PAM4 symbol. ``n_symbols`` default:
    ``settle_ui``, ``needed`` and :data:`~linkelf.system.rx_jitter_tolerance.DELAY_MARGIN_UI` (the link's delay), capped at
    ``max_symbols``. ``dispersion``: the link's, where its errors cluster: the bits are that many times more.

    Examples
    --------
    >>> stressed_input_symbols("802.3ck-2022-120G-C2M-host", "F", settle_ui=20000)
    (252258, 230258)
    >>> stressed_input_symbols("802.3ck-2022-120G-C2M-host", "A", settle_ui=20000)
    (1350125, 1328125)
    """
    from linkelf.system.rx_jitter_tolerance import DELAY_MARGIN_UI
    from linkelf.system.stressed_rx import ber_check

    p = _profile(profile)
    c = _case(p, case)
    t = stressed_input_test(p)
    baud = float(p.value("baud_gbd")) * 1e9
    periods = int(math.ceil(t.min_periods * baud / c.f_hz))
    _, bits = ber_check(0, 1, t.ber_max, confidence=t.confidence, dispersion=dispersion)
    need = max(periods, int(math.ceil(bits / 2)))
    n = int(settle_ui) + need + DELAY_MARGIN_UI if n_symbols is None else int(n_symbols)
    if max_symbols is not None:
        n = min(n, int(max_symbols))
    return n, need


def tail_estimate(slicer_input, sent, levels_v, thresholds_v=None) -> dict:
    """An estimate of the BER from the decision variable (labelled an estimate, never a verdict): each sent level's
    slicer input taken as Gaussian (its mean and deviation as counted), the probability that it crosses each threshold next to it,
    weighted by the level's share of the symbols, summed into a symbol error ratio; one bit error per symbol error (Gray coding: the
    neighbouring level), over the bits per symbol.

    Returns
    -------
    dict
        ``ber`` (the estimate), ``ser``, ``label``.

    Examples
    --------
    >>> rng = np.random.default_rng(1)
    >>> s = rng.integers(0, 4, 400_000); lv = np.array([-3.0, -1.0, 1.0, 3.0])
    >>> e = tail_estimate(lv[s] + rng.normal(0, 0.25, s.size), s, lv)
    >>> round(e["ser"] / (1.5 * 0.5 * math.erfc(4 / math.sqrt(2))), 1)            # Q(4) at 1.5 thresholds per level
    1.0
    """
    from scipy.special import ndtr

    x = np.asarray(slicer_input, dtype=float).ravel()
    s = np.asarray(sent, dtype=np.int64).ravel()
    lv = np.asarray(levels_v, dtype=float).ravel()
    if x.size != s.size or x.size == 0:
        raise ValueError("give one slicer input per symbol sent")
    thr = 0.5 * (lv[1:] + lv[:-1]) if thresholds_v is None else np.asarray(thresholds_v, dtype=float).ravel()
    ser = 0.0
    for k in range(lv.size):
        xs = x[s == k]
        if xs.size < 2:
            continue
        mu, sd = float(xs.mean()), float(xs.std(ddof=1))
        if not sd > 0:
            continue
        w = xs.size / x.size
        if k > 0:
            ser += w * float(ndtr((thr[k - 1] - mu) / sd))
        if k < lv.size - 1:
            ser += w * float(ndtr((mu - thr[k]) / sd))
    return {"ber": ser / math.log2(lv.size), "ser": ser,
            "label": "estimate: the decision variable taken as Gaussian per level; never a verdict"}


def _slicer_values(res, conf: ConfiguredLink, n_sent: int):
    """The deciding block's input for the counted symbols, aligned with them, and its levels and thresholds."""
    v = res.values
    last = conf.link.through[-1]
    blk = conf.link.blocks[last]
    start, values = v["outputs"][last]
    i0 = int(v["counted_from_ui"]) + int(v["delay_ui"]) - int(start)
    x = np.asarray(values)[i0: i0 + int(n_sent)]
    if i0 < 0 or x.size != int(n_sent):
        raise ValueError("the deciding block's input does not cover the counted symbols")
    return x, np.asarray(blk.levels_v, dtype=float), getattr(blk, "thresholds_v", None)


@dataclass(frozen=True)
class StressedInputCaseRun:
    """One run of the test: ``key`` (the host's mode or the module's loss case), ``case`` (the :class:`JitterCase`), ``rate_ppm``;
    ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"`` or ``"not run"``) and ``why`` (a run not made: the calibration's failed
    checks); ``checks`` (the BER against 120G.1.1, with whether the interval proves it, and the jitter's periods counted); ``bits``,
    ``bit_errors``, ``ber`` (as counted), ``ber_interval`` (the Clopper-Pearson bounds, each side at the confidence, widened by the
    run's own dispersion where its errors come in bursts),
    ``bits_needed`` (by an error-free run); ``counted_symbols``, ``periods_counted``, ``n_symbols``, ``settle_ui``; ``estimate``
    (:func:`tail_estimate` where the run is not a pass, or None); ``seconds``; ``link`` (the configured test link, when kept)."""

    key: str
    case: JitterCase
    rate_ppm: float
    verdict: str
    why: str = ""
    checks: tuple = ()
    bits: int = 0
    bit_errors: int = 0
    ber: float = float("nan")
    ber_interval: tuple = (float("nan"), float("nan"))
    bits_needed: int = 0
    counted_symbols: int = 0
    periods_counted: float = 0.0
    n_symbols: int = 0
    settle_ui: int = 0
    estimate: Mapping | None = None
    seconds: float = 0.0
    link: ConfiguredLink | None = field(default=None, repr=False)

    @property
    def label(self) -> str:
        return _unit(self.key, self.case.label, self.rate_ppm)


def _unit(key, case_label, rate_ppm) -> str:
    return f"{key}, Case {case_label}, {float(rate_ppm):+g} ppm"


@dataclass(frozen=True)
class StressedInputRun(Result):
    """What :func:`run_stressed_input` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``verdict`` (``"pass"``
    when every run the clause requires passed, ``"fail"`` when one is proven failing, else ``"not proven"``), ``side``, ``runs`` (a
    :class:`StressedInputCaseRun` per key, case and rate, by its label), ``keys_required`` and ``keys_run``, ``cases_required`` and
    ``cases_run``, ``rates_required`` and ``rates_run`` (ppm), ``calibrated`` (by key: met, and the reasons it is not),
    ``calibrations`` (by key), ``ber_max``, ``confidence``, ``pattern`` and ``notes``."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def verdict(self) -> str:
        return str(self.values["verdict"])


def _calibrations_by_key(calibrations) -> dict:
    if isinstance(calibrations, StressedInputCalibration):
        calibrations = (calibrations,)
    items = list(calibrations.items()) if isinstance(calibrations, Mapping) else [(None, c) for c in calibrations]
    out = {}
    for k, c in items:
        if not isinstance(c, StressedInputCalibration):
            raise TypeError(f"a calibration is a StressedInputCalibration (calibrate_stressed_input), not {type(c).__name__}")
        key = calibration_key(c)
        if k is not None and k != key:
            raise ProfileConflict(f"the calibration given as {k!r} is of {key!r}")
        if key in out:
            raise ProfileConflict(f"two calibrations of {key!r}")
        out[key] = c
    if not out:
        raise ValueError("give at least one calibration")
    return out


def _required_keys(p: Profile, given) -> tuple:
    t = stressed_input_test(p)
    if t.requires == "loss_cases":
        return tuple(sorted(stressed_input_spec(p).loss_cases))      # 120G.3.4.3: both cases, calibrated separately
    if t.requires == "modes":
        return tuple(k for k in MODES if k in given)                 # 120G.3.3.5: the mode the host requests, each one given
    raise ProfileConflict(f"{p.name}: the test requires 'modes' or 'loss_cases', not {t.requires!r}")


def example_receiver(calibration: StressedInputCalibration, *, channel=(), ctle_gains_db=tuple(float(g) for g in range(-12, 1)),
                     n_dfe: int = 4, noise_eta0_v2_per_hz: float = 0.0, bandwidth_hz: float = 8e6, damping: float = 1.0,
                     update_ui: int = 16, latency_ui: int = 1, s_curve_symbols: int = 20000, seed: int = 0, name: str = "rx") -> Link:
    """A receiver under test of LinkElf's design (no clause states one): ``channel`` (the device's own path after the test point,
    blocks with linear views, such as a :class:`~linkelf.blocks.linear.ConvolutionFIR`), an input-referred noise of one-sided density
    ``noise_eta0_v2_per_hz`` through a fourth-order Butterworth low-pass at Table 120G-11's f_r (the reference receiver's form,
    Equations (93A-20) and (93A-35); none by default), a CTLE of the continuous-time filter's form
    (Equation (93A-22) with Table 120G-11's zero and poles, no low-frequency stage) at the DC gain of ``ctle_gains_db`` that opens the
    PAM4 eye of the pulse most by peak distortion with ``n_dfe`` taps, a sampler at the Mueller-Muller lock point of that pulse, a DFE
    whose taps are its postcursors over the cursor, and a second-order Mueller-Muller clock recovery loop of ``bandwidth_hz`` whose
    detector gain and lock point are measured with the loop open on the test link with no sinusoid
    (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`), as the jitter tolerance test's reference receiver is built.

    Returns
    -------
    Link
        The receiver's blocks, in a test link's time, with the loop's route to the sampler.

    Raises
    ------
    ValueError
        A detector with no lock point on the signal.
    """
    from linkelf.blocks.analog import Ctle, CtleStage
    from linkelf.blocks.clock import DigitalCdr
    from linkelf.blocks.receiver import DecisionFeedback, Sampler
    from linkelf.core.operators.distributions import pam_levels
    from linkelf.core.signal.dsp.cdr import loop_gains, mm_lock_point
    from linkelf.engines.timedomain.s_curve import measure_s_curve

    p = _profile(calibration.provenance.profiles[0])
    gen = stressed_input_generator(calibration)
    tb, m = gen.timebase, gen.timebase.samples_per_ui
    r = p.value("eye_receiver")
    stage = CtleStage(float(r["f_z_ghz"]) * 1e9, float(r["f_p1_ghz"]) * 1e9, float(r["f_p2_ghz"]) * 1e9, tuple(ctle_gains_db))
    lv = pam_levels(4)

    def opening(pulse):
        k = int(np.argmax(pulse))
        isi = [pulse[k + j * m] for j in range(-3, 41) if j != 0 and not 1 <= j <= n_dfe and 0 <= k + j * m < pulse.size]
        return float(pulse[k]) * float(lv[1] - lv[0]) / 2 - float(np.sum(np.abs(isi))) * float(lv[-1])

    best = None
    for i in range(len(ctle_gains_db)):
        c = Ctle(f"{name} ctle", tb, stage, index=i)
        pulse = stressed_input_pulse(calibration, list(channel) + [c])
        e = opening(pulse)
        if best is None or e > best[0]:
            best = (e, c, pulse)
    _, ctle, pulse = best
    peak = int(np.argmax(pulse))
    lock = mm_lock_point(pulse, m, peak, float(pulse[peak + m]))
    ts = int(round(lock))
    h0 = float(pulse[ts])
    taps = tuple(float(pulse[ts + j * m] / h0) for j in range(1, int(n_dfe) + 1))
    reach = stressed_input_test(p).max_offset_ui + 0.25
    blocks = {b.name: b for b in channel}
    noise = ()
    if noise_eta0_v2_per_hz:
        from linkelf.blocks.noise import NoiseAdder
        from linkelf.core.types import NoiseSource

        f_r = float(r["f_r_baud"]) / tb.ui_s
        f = np.linspace(0.0, 0.5 / tb.dt_s, 4097)
        psd = float(noise_eta0_v2_per_hz) / (1.0 + (f / f_r) ** 8)
        noise = (NoiseAdder(f"{name} noise", (NoiseSource.voltage(f"{name}.eta0", f_hz=f, psd_v2_per_hz=psd),), tb),)
        blocks[noise[0].name] = noise[0]
    sampler = Sampler(f"{name} sampler", tb, phase_samples=float(ts), timing_input=True, max_offset_ui=reach)
    dfe = DecisionFeedback(f"{name} dfe", h0 * lv, tb, taps=taps)
    blocks.update({ctle.name: ctle, sampler.name: sampler, dfe.name: dfe})
    through = tuple(b.name for b in channel) + tuple(b.name for b in noise) + (ctle.name, sampler.name, dfe.name)
    kp, ki = loop_gains(float(bandwidth_hz), 1.0 / tb.ui_s, int(update_ui), damping=float(damping))
    cdr = DigitalCdr(f"{name} cdr", tb, kp=kp, ki=ki, detector="mm", update_ui=int(update_ui), latency_ui=int(latency_ui), n_levels=4,
                        observe=dfe.name)
    blocks[cdr.name] = cdr
    out = Link(blocks=blocks, through=through, aggressors=[])
    out.add_route(cdr.name, sampler.name, "timing", int(latency_ui))
    probe = stressed_input_link(calibration, None, out)
    probe.blocks[gen.name] = probe.blocks[gen.name].quiet()
    for b in noise:                                            # the detector measured with no noise, as the sinusoid
        probe.blocks[b.name] = b.quiet()
    curve = measure_s_curve(configure(probe), Stimulus("PRBS31Q", convention="802.3"), int(s_curve_symbols),
                            offsets_ui=np.linspace(-0.3, 0.3, 25), seed=seed)
    if not (np.isfinite(curve.gain) and curve.gain > 0):
        raise ValueError("the receiver's detector has no lock point on this signal (its S-curve does not cross zero)")
    out.blocks[cdr.name] = dataclasses.replace(cdr, pd_gain=float(curve.gain), phase0_ui=float(curve.lock_ui))
    return out


@runs_already_tracked                     # a clause's stress, already tracked
def run_stressed_input(profile, calibrations, receiver, *, cases=None, rates_ppm=None, n_symbols: int | None = None,
                       settle_ui: int = 20000, max_symbols: int | None = None, seed: int = 0, engine=None, profiles=(),
                       keep_links: bool = False) -> StressedInputRun:
    """The stressed input test of a chip-to-module input (the module's notes; 120G.3.3.5 and 120G.3.3.5.3 for the host, 120G.3.4.3
    and 120G.3.4.3.3 for the module), through the time-domain engine.

    Parameters
    ----------
    profile : Profile or str
        The side's chip-to-module profile (:mod:`linkelf.profiles.c2m`).
    calibrations : StressedInputCalibration, sequence or mapping of them
        :func:`calibrate_stressed_input`'s, made with ``profile``: the host's for each mode it is tested in, the module's for both
        loss cases (a mapping by mode or loss case, or a sequence). A calibration that is not met (:func:`calibration_standing`)
        is not run: each of its runs is ``"not run"``, its reason the checks that failed.
    receiver : Link or callable
        The receiver under test, its blocks after the test point, in a test link's time (with its clock recovery and the route to
        its sampler, if it has one), its last block deciding; or a function of a calibration giving one (each loss case's signal
        differs; :func:`example_receiver` is one).
    cases : sequence of str, optional
        The cases of Table 162-17 to run (default all six); a run of some only is never a pass.
    rates_ppm : sequence of float, optional
        The rates to run at, offsets from the nominal rate in ppm, each within the profile's range (default
        :func:`stressed_input_rates_ppm`); a run at fewer is never a pass.
    n_symbols, settle_ui, max_symbols : int, optional
        Each run (:func:`stressed_input_symbols`): the symbols run (default what a proven pass needs after ``settle_ui``), the
        symbols left out at the start while the receiver's loop settles, and a cap.
    seed : int, default 0
    engine : TimeDomainEngine, optional
    profiles : sequence of Profile, optional
        Design profiles to configure the links with.
    keep_links : bool, default False
        Keep each run's configured link (in its :class:`StressedInputCaseRun` and in ``links``).

    Returns
    -------
    StressedInputRun
        A calibration not met gives runs ``"not run"`` (never run, never a pass); a count too short to prove the BER gives
        ``"not proven"`` with the BER's bounds and :func:`tail_estimate`'s estimate.

    Raises
    ------
    ProfileConflict
        A calibration of the other side, one another profile made, two of one mode or loss case, or one whose checks are not the
        procedure's (:func:`calibration_standing`); a case not of Table 162-17; a rate outside the range.
    TypeError
        A calibration that is not a :class:`StressedInputCalibration`; a receiver that is not a link.
    """
    from linkelf.core.analysis.measure import clustered_interval, verdict_dispersion
    from linkelf.engines.timedomain.error_propagation import PropagationFloor
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.objective import decided_and_sent
    from linkelf.system.rx_jitter_tolerance import _overall
    from linkelf.system.stressed_rx import ber_check

    p = _profile(profile)
    spec = stressed_input_spec(p)
    t = stressed_input_test(p)
    cals = _calibrations_by_key(calibrations)
    standing = {k: calibration_standing(p, c) for k, c in cals.items()}
    keys_required = _required_keys(p, cals)
    cases_required = tuple(c.label for c in stressed_input_cases(p))
    labels = cases_required if cases is None else tuple(_case(p, k).label for k in cases)
    rates_required = stressed_input_rates_ppm(p)
    lo_r, hi_r = min(rates_required), max(rates_required)
    rates = rates_required if rates_ppm is None else tuple(float(r) for r in rates_ppm)
    for r in rates:
        if not lo_r <= r <= hi_r:
            raise ProfileConflict(f"{p.name}: the test's rates are within {lo_r:+g} to {hi_r:+g} ppm of the nominal, not {r:+g} ppm")
    engine = TimeDomainEngine() if engine is None else engine
    stimulus = Stimulus(t.pattern, convention="802.3")
    baud = float(p.value("baud_gbd")) * 1e9
    runs, links, verdicts, prov, warnings = {}, {}, {}, None, []
    for key, cal in cals.items():
        met, reasons = standing[key]
        rx = None
        for lab in labels:
            c = _case(p, lab)
            for rate in rates:
                unit = _unit(key, c.label, rate)
                if not met:
                    runs[unit] = StressedInputCaseRun(key, c, rate, "not run", "the calibration is not met: " + "; ".join(reasons))
                    verdicts[unit] = "not run"
                    continue
                if rx is None:
                    rx = receiver(cal) if callable(receiver) and not isinstance(receiver, Link) else receiver
                    if not isinstance(rx, Link):
                        raise TypeError("the receiver is a Link, or a function of a calibration giving one")
                link = stressed_input_link(cal, c, rx, rate_ppm=rate)
                conf = configure(link, *profiles)
                mode = "closed_loop" if link.routes else "open_loop"
                floor = PropagationFloor(conf, stimulus, engine=engine, mode=mode, seed=seed, skip_ui=int(settle_ui))
                n, _ = stressed_input_symbols(p, c, settle_ui=settle_ui, n_symbols=n_symbols, max_symbols=max_symbols,
                                              dispersion=floor() if n_symbols is None else 1.0)
                res = engine.run(conf, stimulus, int(n), seed=seed, mode=mode, skip_ui=int(settle_ui))
                prov = prov or res.provenance
                warnings += [f"{unit}: {w}" for w in res.provenance.warnings]
                _, sent = decided_and_sent(res.values)
                count = res.values["errors"]
                bits, errs = int(count.n_bits), int(count.bit_errors)
                if bits < 1:
                    raise ValueError(f"{unit}: the run counted no bits: give more n_symbols")
                spread = verdict_dispersion(res.values, floor)   # errors in bursts prove less than their number
                chk, bits_needed = ber_check(errs, bits, t.ber_max, confidence=t.confidence, source=p.parameters["ber_max"].source,
                                             dispersion=spread)
                periods = float(sent.size) * c.f_hz / baud
                enough = periods >= t.min_periods
                pchk = Check("jitter_periods_counted", "min", t.min_periods, periods, periods - t.min_periods, bool(enough), t.source)
                verdict = ("pass" if chk.passed else "fail") if chk.proven else "not proven"
                if verdict == "pass" and not enough:
                    verdict = "not proven"                 # a pass needs every phase of the jitter seen
                interval = clustered_interval(errs, bits, spread, confidence=2.0 * t.confidence - 1.0)
                est = None
                if verdict != "pass":
                    try:
                        x, lv, thr = _slicer_values(res, conf, sent.size)
                        est = tail_estimate(x, sent, lv, thr)
                    except (KeyError, ValueError, AttributeError) as e:
                        est = {"ber": None, "ser": None, "label": f"no estimate: {e}"}
                runs[unit] = StressedInputCaseRun(key, c, rate, verdict, "", (chk, pchk), bits, errs, errs / bits, tuple(interval),
                                                  int(bits_needed), int(sent.size), periods, int(n), int(settle_ui), est,
                                                  float(res.values.get("seconds", float("nan"))), conf if keep_links else None)
                verdicts[unit] = verdict
                if keep_links:
                    links[unit] = conf
    required = tuple(_unit(k, c, r) for k in keys_required for c in cases_required for r in rates_required)
    verdict = _overall(verdicts, required)
    notes = ["the counter-propagating crosstalk is not modelled in the test (the text replaces the calibration's crosstalk generator "
             "by the device's own output)", "one lane is run; the BER is PRBS31Q's bit errors over the bits received (the text's first "
             "method)", "rates: the range's two ends and its nominal rate (" + ", ".join(f"{r:+g}" for r in rates_required) +
             " ppm), LinkElf's reading of any rate in the range"]
    if spec.side == "host":
        notes.append("the host meets the test in the mode it requests (120G.3.3.5): each mode given is required")
    values = {"verdict": verdict, "side": spec.side, "runs": runs, "keys_required": keys_required, "keys_run": tuple(cals),
              "cases_required": cases_required, "cases_run": labels, "rates_required": rates_required, "rates_run": rates,
              "calibrated": {k: {"met": m_, "reasons": r_} for k, (m_, r_) in standing.items()}, "calibrations": dict(cals),
              "ber_max": t.ber_max, "confidence": t.confidence, "pattern": t.pattern, "notes": tuple(notes)}
    methods = (("measurement", "c2m_stressed_input_test"), ("sj_injection", "edge"), ("rates", t.rates))
    base = prov if prov is not None else next(iter(cals.values())).provenance
    cal_warn = tuple(w for c in cals.values() for w in (c.provenance.warnings if c.provenance is not None else ()))
    prov = dataclasses.replace(base, profiles=(p.name,) + tuple(x.name for x in profiles), warnings=cal_warn + tuple(warnings),
                               methods=tuple(base.methods) + methods)
    return StressedInputRun(values=values, budget={}, provenance=prov, links=links)
