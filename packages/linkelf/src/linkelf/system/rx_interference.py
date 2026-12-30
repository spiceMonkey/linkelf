"""Receiver interference tolerance as a system measurement: the test channel, the noise calibrated to a target COM on the
statistical engine, and the receiver under test run with that noise on the time-domain engine, judged by its clause's error
criterion (IEEE Std 802.3-2022 Annex 93C; IEEE Std 802.3ck-2022 162.9.5.3 and 163.9.3.5; P802.3dj D3.3 178.9.3.4 and
179.9.5.3, an unapproved draft).

A builder of the system catalog, beside :func:`~linkelf.system.tx_characterization.run_tx_characterization`, from a
profile of :mod:`linkelf.profiles.rx_interference` and the clause's COM table (a catalog profile,
:func:`~linkelf.profiles.catalog.catalog_profile`, read from its config sheet). The steps follow 93C.2; Clause 162 has its own
calibration (162.9.5.3.3), and the draft's clauses their own noise (178.9.3.4.2, 179.9.5.3.3):

1. **The test channel** (93C.2 step 5, :func:`tolerance_channel`): a measured network, or the PCB trace model of 802.3ck-2022 162.11.7.1
   (Table 162-21) at the length that puts its insertion loss at the middle of the test's range; its loss at the clause's frequency
   is checked against the range (:class:`~linkelf.core.analysis.interference_tolerance.LossCheck`).
2. **The transmitter's numbers** (steps 3 and 4, :func:`tx_sheet_values`): SNR_TX from the SNDR with the clause's N_p, R_LM where the
   clause takes it, A_DD and sigma_RJ from the measured spread and RMS (:func:`~linkelf.core.analysis.interference_tolerance.dual_dirac_from_jitter`),
   and T_r: from a transmitter characterization (:mod:`linkelf.system.tx_characterization`, run with :func:`tx_profile_for_sheet`) or
   given; T_r given, or measured on the test transmitter as the clause says (``t_r_s="measured"``, or a
   :func:`measure_transition_time` passed through, below).
3. **The noise level** (steps 6 and 7, :func:`calibrate_noise`): the COM table with step 7's exceptions (the measured values; for an
   instrument-grade transmitter the package model left out, an ideal termination and H_t with the measured T_r; the receiver's host
   model of the class), on the reference link of the test channel, and the noise found by the statistical engine:

   - ``"rx_calibration"`` (Clause 163, 93A.2): :class:`~linkelf.engines.statistical.flow.Calibration`, sigma_bn at TPn through the
     noise path S(nc) (Equations (93A-47) to (93A-49));
   - ``"psd"`` (Clauses 178 and 179): the same search on the injected-noise spectrum of the reference receiver, flat to f_b / 2
     through S(n) (178.9.3.4.2), or Equation (179-18)'s high-pass at the Tx test reference through the test channel
     (179.9.5.3.3 f));
   - ``"sigma_tx"`` (Clause 162): COM searched once; at its settings the SNR_TX that gives the target (a bisection,
     ``tolerance_db``), then sigma_ne by Equation (162-11), sigma_bn by Equation (162-12) through H_hp H_21^(0) H_r H_ctf, and sigma_hp
     by Equation (162-14).

   The search lands within :data:`CALIBRATION_TOLERANCE_DB` of the target (the engine's rule); RSS_DFE4 (Equation (93A-50)) is
   judged where the clause asks (Table 163-9).
4. **The test** (steps 1, 2, 8 and 9, :func:`run_interference_tolerance`): the time-domain test system is the COM link the
   calibration chose (its worst package case): the test transmitter (A_v, SNR_TX, A_DD and sigma_RJ of the measurement, the trained
   taps), the test channel with the reference package and termination, and the receiver under test (given, or the reference
   receiver at COM's settings). The transmitter's taps are trained first with no noise (steps 1 and 2: ``training``); then the
   channel noise is added (:data:`NOISE_BLOCK`), its density at the clause's point (:func:`noise_density`) carried to the
   receiver's input through the path the noise takes (:func:`noise_transfer`), and the clause's pattern is run.
5. **The verdict** (:func:`judge_error_criterion`, by the criterion the run's pattern takes, :func:`run_criterion`):
   Clause 163, 93C.2 step 10): the FEC symbol error ratio of the lane under test (its errored symbol counter) below Table 163-9's
   1e-3, here the errored 10-bit groups of the decided bits
   (:func:`~linkelf.core.analysis.interference_tolerance.fec_symbol_errors`), for a run of the clause's scrambled idle; a run of
   PRBS31Q, which 163.9.3.5 j) permits with bit error ratio testing, is judged by the bit error ratio against the FEC symbol error
   ratio's limit divided by 10, a failure of which alone does not fail the test (j): the run reads not proven), the FEC symbol figure
   reported beside it; Annex 120F the same by 120F.3.2.4 i) (Table 120F-5's 1e-4, so 1e-5); Clause 162 the FEC symbol error ratio by
   its own 162.9.5.3.5, PRBS31Q standing in for its scrambled idle encoded by FEC (no alternative permitted). Clauses 178 and 179, Annex 174A by
   :func:`~linkelf.core.analysis.error_ratio.error_ratio_report` with the clause's BERadded, mask and BLER limit, a pass by any method
   the clause allows: for 178 the draft's exception to step 10) governs (Table 178-12 footnote a: the BLER in place of the FEC symbol
   error ratio), and 179 sets its own (179.9.5.2). A short run proves a fail, never a pass: each verdict says what the
   run held and what a verdict needs.

Precoding: where the clause lets the receiver ask for it (P802.3dj D3.3 178.9.3.4.3 b), 179.9.5.3.5: through the start-up
protocol), ``precoding=True`` makes the test transmitter precode and the receiver decode after its decision, both by
IEEE Std 802.3-2022 135.5.7.2 (:func:`~linkelf.system.stressed_rx.with_precoding`); Clauses 162 and 163 name no precoding in their
tests, so it is refused there.

Not built here: the clause's own pattern where it is scrambled idle (IEEE Std 802.3-2022 119.2.4.9: idle control blocks through the PCS's
transcoding, scrambling, alignment marker insertion and FEC encoding, whose subclauses LinkElf does not cover; a run sends PRBS31Q
and says so, as 163.9.3.5 j) and 120F.3.2.4 i) permit, and makes no compliance claim where the clause permits no alternative, Clause 162:
:func:`pattern_overrides`); a transmitter given by its own S-parameters (``tx_model="device"``); the
receiver's own package and termination (the COM table's reference ones stand for them).

**The measured transition time** (:func:`measure_transition_time`): the clause's T_r of H_t measured on the test
transmitter, in place of a given number, by the profile's ``tr_measurement``
(:func:`~linkelf.profiles.rx_interference.tr_measurement`): the transmitter's equalizer at preset 1
(:func:`~linkelf.system.tx_characterization.preset1_link`), PRBS13Q through the time-domain engine, the capture at the link's last
block (the Tx test reference, or TP0v) observed through the clause's fourth-order Bessel-Thomson response, and timed by
IEEE Std 802.3-2022 120E.3.1.5 (:func:`~linkelf.core.analysis.transition_time.pam4_transition_times`). Clauses 162 (162.9.5.3.3 c),
40 GHz) and 179 (179.9.5.3.3 b), 60 GHz) and Annex 176D (176D.8.12.2 c), 60 GHz) name 120E.3.1.5 at the Tx test reference; Clause
163 and Annex 120F (163.9.3.5 e)) name 802.3ck-2022 120G.3.1.4 (40 GHz) and, for a device of unknown S-parameters with the package
model, the T_r of Equation (93A-46) whose reference transition time by 163A.3.1.3 equals the measured one
(:func:`package_transition_time`); the measured side is read by 163A.3.1.3's own method on the linear fit pulse at TP0v by
default (``package_reading="163A.3.1.3"``, :func:`~linkelf.core.analysis.fixture_differences.fit_transition_time`),
or by 120G.3.1.4 as written (``"120G.3.1.4"``, which on the reference device itself finds no T_r). Clause 178 and Annex 176C
name 120G.3.1.4 (178.9.3.4.2, 176C.6.4.5.2) while their test system measures the transmitter's output at 60 GHz (178.9.3.4.1,
176C.6.4.5.1): two readings, the test system's 60 GHz taken when none is given and the cited 40 GHz by
``reading="cited"``. LinkElf's
readings, named in :class:`MeasuredTransitionTime`: the faster of 120E.3.1.5's rise and fall is the one T_r H_t takes; the
transmitter's own random noise and jitter are left out (``quiet``: the waveform a pattern-locked average converges to). Where T_r
is measured, COM and the COM link's time-domain transmitter take it; the generator it was measured on keeps its own edge (give it
as the test's ``transmitter`` to run the test with it). The default stays the given number: nothing moves unless asked.
"""

from __future__ import annotations

import dataclasses
import math
import re
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Mapping

import numpy as np

from linkelf.blocks.channel import PackagedChannel
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.network import BoardNetwork, Network, TouchstoneNetwork, network_section
from linkelf.blocks.noise import NoiseAdder
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis import fixture_differences as D
from linkelf.core.analysis import interference_tolerance as IT
from linkelf.core.analysis.measure import error_clustering, error_free_trials, verdict_dispersion
from linkelf.core.analysis.transition_time import EDGE_REFERENCES, TransitionTimes, pam4_transition_times
from linkelf.core.noise.devices import injected_noise_flat, injected_noise_highpass
from linkelf.core.types import NoiseSource, Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import GridSearch, NoSearch, Optimizer, Result
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.statistical.flow import Calibration
from linkelf.engines.timedomain.objective import Check
from linkelf.io.touchstone import write_touchstone
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.catalog import catalog_profile
from linkelf.profiles.design import design_profile
from linkelf.profiles.error_ratio import error_ratio_arguments, error_ratio_profile
from linkelf.profiles.rx_interference import ToleranceCase, TrMeasurement, rx_interference_profile, tolerance_case, tr_measurement
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system.config import ConfiguredLink, at_settings, configure
from linkelf.system.reference import ChannelFiles, reference_link
from linkelf.system.run import SystemResult, run_system
from linkelf.system.stressed_rx import with_precoding
from linkelf.system.tx_characterization import pcb_trace_fixture
from linkelf.warn import LinkElfWarning

__all__ = ["NOISE_BLOCK", "CALIBRATION_TOLERANCE_DB", "TX_MODELS", "PCB_MODEL_PROFILE", "ToleranceChannel", "TxSheetValues",
           "NoiseCalibration", "InterferenceToleranceRun", "sheet_table", "trace_length_for_loss", "tolerance_channel", "write_channel_s4p",
           "tx_profile_for_sheet", "MeasuredTransitionTime", "UnprofiledDeviceWarning", "measure_transition_time", "package_transition_time", "tx_sheet_values",
           "sheet_exceptions", "calibrate_noise", "noise_density", "noise_transfer",
           "noise_constraint", "tolerance_link", "run_interference_tolerance", "pattern_overrides",
           "PRBS31Q_CRITERIA", "run_criterion", "prbs31q_ber_limit", "judge_error_criterion", "symbols_needed", "decision_estimate"]

#: the block the builder adds for the channel noise
NOISE_BLOCK = "channel_noise"
#: how close the statistical engine's search brings COM to the target, in dB (its rule; 93A.2 states none)
CALIBRATION_TOLERANCE_DB = 0.1
#: the transmitter models a run takes: an instrument-grade transmitter (no package, ideal termination, H_t at the measured T_r) or
#: the COM table's package model with the measured T_r
TX_MODELS = ("instrument", "package")
#: the profile whose PCB trace model (802.3ck-2022 Table 162-21) builds a test channel
PCB_MODEL_PROFILE = "802.3ck-2022-163-KR"
#: the frequency step of a written channel file, Hz (the sheets' Delta_f)
_STEP_HZ = 10e6


def _profile(profile) -> Profile:
    p = rx_interference_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "noise_calibration" not in p.parameters:
        raise ProfileConflict("give a receiver interference tolerance profile (linkelf.profiles.rx_interference) or its name")
    return p


def _case(p: Profile, case, cls=None) -> ToleranceCase:
    if isinstance(case, ToleranceCase):
        return case
    return tolerance_case(p, str(case), cls)


def _baud(p: Profile) -> float:
    return float(p.value("baud_gbd")) * 1e9


# ------------------------------------------------------------------ the test channel

@dataclass(frozen=True)
class ToleranceChannel:
    """A test channel (93C.2 step 5): ``network`` (a two-port network block, TPt to TP5, or between the test references), its
    ``case``, ``il_db`` at the clause's frequency and ``check`` against the case's range, ``length_mm`` (a trace model's) and
    ``source``."""

    network: Network
    case: ToleranceCase
    il_db: float
    check: IT.LossCheck
    length_mm: float | None = None
    source: str = ""


def sheet_table(profile, sheet, cls=None) -> Profile:
    """The clause's COM table: the catalog profile ``com_profile`` read from ``sheet``, one of its config sheets (for a clause with
    classes, the one ``com_sheet`` names for ``cls``; the caller gives its path).

    Examples
    --------
    >>> p = rx_interference_profile("P802.3dj-D3.3-178-KR")
    >>> p.value("com_profile"), dict(p.value("com_sheet"))
    ('802.3dj-200G-KR', {'A': 0, 'B': 1})
    """
    p = _profile(profile)
    return catalog_profile(str(p.value("com_profile")), sheet)


def _il_db(network: Network, f_hz: float) -> float:
    grid = np.array([0.0, f_hz]) if network.measured_f_hz is None else np.asarray(network.measured_f_hz, dtype=float)
    s21 = network.two_port(grid).s21
    return IT.insertion_loss_db(grid, s21, f_hz)


def trace_length_for_loss(target_db, f_hz, *, profile=PCB_MODEL_PROFILE, c0_f=0.0, c1_f=0.0) -> float:
    """The length of the PCB trace model (802.3ck-2022 Table 162-21; :func:`~linkelf.system.tx_characterization.pcb_trace_fixture`)
    whose insertion loss at ``f_hz`` is ``target_db``, by bisection to 1e-6 mm.

    Examples
    --------
    >>> round(trace_length_for_loss(28.0, 26.5625e9), 3)
    713.715
    """
    target = float(target_db)
    if not target > 0:
        raise ValueError("the target loss is positive")

    def loss(z):
        return _il_db(pcb_trace_fixture(profile, z, c0_f=c0_f, c1_f=c1_f), float(f_hz))

    lo, hi = 0.0, 100.0
    while loss(hi) < target:
        lo, hi = hi, hi * 2
        if hi > 1e6:
            raise ValueError(f"no trace length reaches {target} dB at {f_hz:g} Hz")
    while hi - lo > 1e-6:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if loss(mid) < target else (lo, mid)
    return 0.5 * (lo + hi)


def tolerance_channel(profile, case, cls=None, *, network: Network | None = None, length_mm: float | None = None, target_db=None,
                 name="test_channel") -> ToleranceChannel:
    """A test channel for a test case: a network given, or the PCB trace model at ``length_mm`` or at the length that puts its loss at
    ``target_db`` (default the middle of the range, :attr:`~linkelf.profiles.rx_interference.ToleranceCase.target_db`).

    Parameters
    ----------
    profile : Profile or str
    case : ToleranceCase or str
        The test (``"Test 2"``), with ``cls`` where the clause has classes.
    cls : str, optional
    network : Network, optional
        A measured channel (:class:`~linkelf.blocks.network.TouchstoneNetwork`) or any two-port network block.
    length_mm, target_db : float, optional
        The trace model's length, or the loss it is built to.
    name : str, default "test_channel"

    Returns
    -------
    ToleranceChannel
        Its ``check`` says whether the loss is in the test's range; a run refuses a channel outside it.

    Examples
    --------
    >>> ch = tolerance_channel("802.3ck-2022-163-KR", "Test 2")
    >>> round(ch.il_db, 6), ch.check.passed, round(ch.length_mm, 2)
    (28.0, True, 713.72)
    """
    p = _profile(profile)
    c = _case(p, case, cls)
    given = [x is not None for x in (network, length_mm, target_db)]
    if sum(given) > 1:
        raise ValueError("give one of network, length_mm and target_db")
    if network is not None:
        if not isinstance(network, Network) or "two_port" not in network.views:
            raise ValueError(f"the test channel is a two-port network block, not {type(network).__name__}")
        net, length, src = network, getattr(network, "length_mm", None), "given"
    else:
        length = trace_length_for_loss(c.target_db if target_db is None else target_db, c.frequency_hz) if length_mm is None else float(length_mm)
        net = pcb_trace_fixture(PCB_MODEL_PROFILE, length, c0_f=0.0, c1_f=0.0, name=name)
        src = "the PCB trace model of IEEE Std 802.3ck-2022 162.11.7.1 (Table 162-21) with no via capacitance"
    il = _il_db(net, c.frequency_hz)
    return ToleranceChannel(net, c, il, IT.check_loss(il, c.il_min_db, c.il_max_db), length, src)


def write_channel_s4p(network: Network, path, f_max_hz: float, *, step_hz: float = _STEP_HZ) -> Path:
    """A two-port network written as the four-port Touchstone file the statistical engine reads: two uncoupled lines, ports 1 to 2
    and 3 to 4 (the sheets' port order [1 3 2 4]), each line the network's differential response in its single-ended reference, so
    the file's SDD is the network and it converts no mode. A measured network (a ``path``) is not rewritten: its file is returned.

    The file is written by :func:`linkelf.io.touchstone.write_touchstone` (RI in Hz, 17 digits, a frequency a line), on
    ``0, step_hz, ...`` up to the first frequency at or above ``f_max_hz``. Any other N-port network, a measured four-port with its
    coupling and mode conversion for one, is written by that function directly.

    Parameters
    ----------
    network : Network
        A block with a two-port view.
    path : str or Path
        The ``.s4p`` file to write.
    f_max_hz : float
        The highest frequency the file reaches.
    step_hz : float, default 10 MHz
        The frequency step.

    Returns
    -------
    Path
        ``path``, or the measured network's own file.
    """
    if isinstance(network, TouchstoneNetwork) and str(network.path).lower().endswith(".s4p"):
        return Path(network.path)
    n = int(math.ceil(float(f_max_hz) / step_hz)) + 1
    f = np.arange(n) * step_hz
    s = network.two_port(f)
    z0 = float(getattr(network, "z0_ohm", 50.0))
    m = np.zeros((n, 4, 4), dtype=complex)
    for a, b in ((0, 1), (2, 3)):
        m[:, a, a], m[:, a, b], m[:, b, a], m[:, b, b] = s.s11, s.s12, s.s21, s.s22
    return write_touchstone(path, m, f, z0, comments=f"{network.name}: written by linkelf.system.rx_interference.write_channel_s4p",
                            one_line=True)


# ------------------------------------------------------------------ the transmitter's numbers in COM

@dataclass(frozen=True)
class TxSheetValues:
    """The test transmitter in COM (93C.2 steps 3 and 4): ``snr_tx_db``, ``a_dd_ui``, ``sigma_rj_ui``, ``rlm`` (None: the COM table's
    stands), ``t_r_s`` (the measured transition time), ``sources`` (where each came from), and ``t_r_measurement`` (the
    :class:`MeasuredTransitionTime` ``t_r_s`` was read from; None where it was given)."""

    snr_tx_db: float
    a_dd_ui: float
    sigma_rj_ui: float
    rlm: float | None
    t_r_s: float
    sources: Mapping[str, str] = field(default_factory=dict)
    t_r_measurement: "MeasuredTransitionTime | None" = None

    def sheet_values(self) -> dict:
        """The COM sheet's entries these replace."""
        out = {"SNR_TX": float(self.snr_tx_db), "A_DD": float(self.a_dd_ui), "sigma_RJ": float(self.sigma_rj_ui), "T_r": float(self.t_r_s) * 1e9}
        if self.rlm is not None:
            out["R_LM"] = float(self.rlm)
        return out


def tx_profile_for_sheet(profile) -> Profile:
    """The transmitter characterization profile whose SNDR is the one COM takes: the clause's
    (``tx_characterization_profile``) with the linear fit's N_p set to ``sndr_np`` (29 for Clauses 162 and 163, 85 for 178 and 179).

    Examples
    --------
    >>> tx_profile_for_sheet("P802.3dj-D3.3-178-KR").value("fit_np"), tx_profile_for_sheet("802.3ck-2022-162-CR").value("fit_np")
    (85, 29)
    """
    p = _profile(profile)
    base = tx_characterization_profile(str(p.value("tx_characterization_profile")))
    np_ = int(p.value("sndr_np"))
    return base.apply(design_profile(f"{p.name}-sndr", values={"fit_np": (np_, "", p.parameters["sndr_np"].source)}))


def tx_sheet_values(profile, characterization=None, *, t_r_s, snr_tx_db=None, spread_ui=None, rms_ui=None, rlm=None,
                  transmitter=None, t_r_options=None) -> TxSheetValues:
    """The transmitter's numbers in COM, from a characterization or given.

    Parameters
    ----------
    profile : Profile or str
    characterization : TxCharacterization, optional
        :func:`~linkelf.system.tx_characterization.run_tx_characterization`'s, with :func:`tx_profile_for_sheet`'s N_p (refused
        otherwise): SNDR, R_LM and the jitter spread and RMS the profile names (``jitter``).
    t_r_s : float, "measured" or MeasuredTransitionTime
        The transition time T_r of H_t: a number, in s, taken as given (unchanged to the bit); ``"measured"``,
        measured on ``transmitter`` as the clause says (:func:`measure_transition_time` with ``t_r_options``); or a
        :class:`MeasuredTransitionTime` of this profile, passed through. A measured T_r is the measurement's ``t_r_s``, and the
        values keep the measurement (``t_r_measurement``).
    snr_tx_db, spread_ui, rms_ui, rlm : float, optional
        Given in place of the characterization's.
    transmitter : Link or PamTransmitter, optional
        The test transmitter whose T_r is measured; only with ``t_r_s="measured"``.
    t_r_options : mapping, optional
        Keywords of :func:`measure_transition_time` (``reading``, ``tx_model``, ``fixture``, ``package_reading``, ...); only with
        ``t_r_s="measured"``.

    Returns
    -------
    TxSheetValues

    Raises
    ------
    ValueError
        A characterization with another N_p; a quantity neither measured nor given (with the reason where the characterization's
        eye was closed: its jitter not measured, ``closed_eye``); a negative discriminant
        (:func:`~linkelf.core.analysis.interference_tolerance.dual_dirac_from_jitter`); ``"measured"`` with no transmitter, or a
        transmitter or options with a T_r given; a measurement of another profile.

    Examples
    --------
    >>> v = tx_sheet_values("P802.3dj-D3.3-178-KR", t_r_s=4e-12, snr_tx_db=33.5, spread_ui=0.118, rms_ui=0.023, rlm=0.95)
    >>> round(v.a_dd_ui, 4), round(v.sigma_rj_ui, 4), v.sheet_values()["T_r"], v.sources["t_r_s"]
    (0.0205, 0.0103, 0.004, 'given')
    """
    p = _profile(profile)
    jit = dict(p.value("jitter"))
    q = {}
    src = {}
    if characterization is not None:
        n_p = int(characterization.fit.n_p)
        if n_p != int(p.value("sndr_np")):
            raise ValueError(f"{p.name}: SNR_TX is the SNDR with N_p = {p.value('sndr_np')}; the characterization's fit has N_p = {n_p} "
                             "(run it with tx_profile_for_sheet(profile))")
        q = dict(characterization.quantities)
        src = {k: "the transmitter characterization" for k in ("sndr_db", "rlm", jit["spread"], jit["rms"]) if k in q}
    closed = "; ".join(dict(getattr(characterization, "closed_eye", None) or {}).values())

    def pick(key, given, label):
        if given is not None:
            src[key] = "given"
            return float(given)
        if key not in q:
            raise ValueError(f"{p.name}: {label} is neither measured nor given" + (f" ({closed})" if closed else ""))
        return float(q[key])

    snr = pick("sndr_db", snr_tx_db, "SNR_TX (the SNDR)")
    j = pick(jit["spread"], spread_ui, jit["spread"])
    r = pick(jit["rms"], rms_ui, jit["rms"])
    lm = None
    if bool(p.value("rlm_from_measurement")):
        lm = pick("rlm", rlm, "R_LM")
    elif rlm is not None:
        raise ValueError(f"{p.name}: the clause does not replace R_LM with a measurement ({p.parameters['rlm_from_measurement'].source})")
    a_dd, s_rj = IT.dual_dirac_from_jitter(j, r, float(jit["q"]))
    measured = None
    if isinstance(t_r_s, str):
        if t_r_s != "measured":
            raise ValueError(f"t_r_s is a number (given), 'measured' or a MeasuredTransitionTime, not {t_r_s!r}")
        if transmitter is None:
            raise ValueError(f"{p.name}: t_r_s='measured' measures T_r on the test transmitter: give transmitter=")
        measured = measure_transition_time(p, transmitter, **dict(t_r_options or {}))
    elif isinstance(t_r_s, MeasuredTransitionTime):
        if transmitter is not None or t_r_options is not None:
            raise ValueError(f"{p.name}: a measurement passed through takes no transmitter= or t_r_options=")
        measured = t_r_s
    if measured is None:
        if transmitter is not None or t_r_options is not None:
            raise ValueError(f"{p.name}: a T_r given ({t_r_s!r}) is not measured: transmitter= and t_r_options= go with t_r_s='measured'")
        if not float(t_r_s) > 0:
            raise ValueError("t_r_s is positive")
        src["t_r_s"] = "given"
        return TxSheetValues(snr, a_dd, s_rj, lm, float(t_r_s), src)
    if measured.profile != p.name:
        raise ValueError(f"{p.name}: the transition time was measured by {measured.profile}'s rule, not this profile's")
    src["t_r_s"] = measured.label
    return TxSheetValues(snr, a_dd, s_rj, lm, float(measured.t_r_s), src, measured)


# ------------------------------------------------------------------ the measured transition time

class UnprofiledDeviceWarning(LinkElfWarning):
    """Reading (b) of Clause 163's package-model T_r (163A.3.1.3 on the measured linear fit pulse) taken on a device that no design
    profile configures.

    163A.3.1.3's method reads the pulse's step response against v_f^(meas), the level it reaches over N_v UI, so the result rests on
    the device's slow tail. A device's network sections built with no profile are cut at the default threshold and can lose part
    of that tail: Clause 163's reference device then loses about 1.3 % of v_f and a 7.5 ps edge solves to about 2 ps. :func:`measure_transition_time` raises it, beside its note, when a
    device with network sections is given no ``tx_profiles``; the value is returned unchanged.
    """


@dataclass(frozen=True)
class MeasuredTransitionTime:
    """The test transmitter's transition time measured as its clause says (:func:`measure_transition_time`).

    Attributes
    ----------
    profile : str
        The interference tolerance profile whose rule was followed.
    t_r_s : float
        T_r of H_t, in s: the measured value (an instrument-grade transmitter), or the T_r of Equation (93A-46) whose reference
        transition time by 163A.3.1.3 equals ``package_measured_s`` (the package model, :func:`package_transition_time`).
    measured_s : float
        The transition time read by 120E.3.1.5: the faster of ``rise_s`` and ``fall_s`` (LinkElf's reading: the one value H_t
        takes); for the package model read as written (``package_reading="120G.3.1.4"``), the value its T_r reproduces.
    rise_s, fall_s : float
    spec : TrMeasurement
        The profile's rule (method, test point, equalizer, observation filter, reading).
    tx_model : str
        ``"instrument"`` or ``"package"``: the transmitter model of the COM the value is for (:data:`TX_MODELS`).
    quiet : bool
        Whether the transmitter's own random noise and jitter were left out.
    times : TransitionTimes
        The measurement (:func:`~linkelf.core.analysis.transition_time.pam4_transition_times`).
    reference : TxReference or None
        The package model's reference values at ``t_r_s`` (163A.3.1.3); None for an instrument-grade transmitter.
    periods : int
    notes : tuple of str
    package_reading : str or None
        How the package model's measured side was read (:func:`~linkelf.profiles.rx_interference.tr_package_reading`): ``"163A.3.1.3"`` or ``"120G.3.1.4"``; None for an instrument-grade transmitter.
    package_measured_s : float or None
        The measured transition time the package model's T_r reproduces, in s: ``linear_fit``'s under ``"163A.3.1.3"``,
        ``measured_s`` under ``"120G.3.1.4"``; None for an instrument-grade transmitter.
    linear_fit : FitTransitionTime or None
        Under ``"163A.3.1.3"``, the linear fit pulse at TP0v at preset 1 read by 163A.3.1.3's method
        (:func:`~linkelf.core.analysis.fixture_differences.fit_transition_time`); else None.
    """

    profile: str
    t_r_s: float
    measured_s: float
    rise_s: float
    fall_s: float
    spec: TrMeasurement
    tx_model: str
    quiet: bool
    times: TransitionTimes
    reference: D.TxReference | None
    periods: int
    notes: tuple = ()
    package_reading: str | None = None
    package_measured_s: float | None = None
    linear_fit: D.FitTransitionTime | None = None

    @property
    def label(self) -> str:
        """Where the value came from, as :class:`TxSheetValues`' ``sources`` records it."""
        how = (f"measured by {self.spec.method} at {self.spec.test_point}, {self.spec.equalizer}, through a "
               f"{self.spec.observation_bw_hz / 1e9:g} GHz fourth-order Bessel-Thomson response"
               + (f" (reading {self.spec.reading!r})" if self.spec.reading else ""))
        if self.tx_model == "package" and self.package_reading == "163A.3.1.3":
            how = (f"measured at {self.spec.test_point}, {self.spec.equalizer}: the linear fit pulse's step response by 163A.3.1.3, "
                   f"{self.package_measured_s * 1e12:.4f} ps (package reading '163A.3.1.3'), then T_r by {self.spec.package_rule}")
        elif self.tx_model == "package":
            how += (f", {self.measured_s * 1e12:.4f} ps"
                    + (f" (package reading {self.package_reading!r})" if self.package_reading else "")
                    + f", then T_r by {self.spec.package_rule}")
        return how


def _quiet(link: Link) -> Link:
    """The link with each PamTransmitter's own random noise and jitter left out (:meth:`~linkelf.blocks.transmitter.PamTransmitter.quiet`)."""
    blocks = {k: (b.quiet() if isinstance(b, PamTransmitter) else b) for k, b in link.blocks.items()}
    return dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=list(link.routes))


def _tr_profile(profile) -> Profile:
    """An interference tolerance profile, or the one a jitter and amplitude tolerance profile names (``interference_profile``)."""
    p = profile
    if isinstance(p, str):
        try:
            return rx_interference_profile(p)
        except KeyError:
            from linkelf.profiles.rx_jitter_amplitude import rx_jitter_amplitude_profile
            p = rx_jitter_amplitude_profile(p)
    if isinstance(p, Profile) and "noise_calibration" not in p.parameters and "interference_profile" in p.parameters:
        return rx_interference_profile(str(p.value("interference_profile")))
    return _profile(p)


def package_transition_time(profile, measured_s, fixture, *, package_class=None, link: Link | None = None):
    """The T_r of Equation (93A-46) whose reference transition time T_r^(ref) by 163A.3.1.3 equals ``measured_s`` (the package
    model of 802.3ck-2022 163.9.3.5 e), which Annex 120F takes by 120F.3.2.4 d)): the reference transmitter and the longest
    reference package of the clause's transmitter characterization profile through the TP0 to TP0v ``fixture``
    (:func:`~linkelf.core.analysis.fixture_differences.tx_reference`'s steps), solved by Brent's method.

    Parameters
    ----------
    profile : Profile or str
        An interference tolerance profile whose ``tr_measurement`` names ``"163A.3.1.3"``.
    measured_s : float
        The transition time measured at TP0v at preset 1, in s: by 120G.3.1.4 as 163.9.3.5 e) is written, or by 163A.3.1.3's own
        method on the linear fit pulse (LinkElf's default reading; :func:`measure_transition_time`'s
        ``package_reading``). The reference side is the same in both.
    fixture : Network, str or FixtureSparams
        The TP0 to TP0v fixture (:func:`~linkelf.system.tx_characterization.fixture_sparams`; a name is looked up in ``link``).
    package_class : str, optional
    link : Link, optional

    Returns
    -------
    tuple
        ``(t_r_s, reference)``: T_r, and the reference values of 163A.3.1 at it
        (:class:`~linkelf.core.analysis.fixture_differences.TxReference`; its ``t_r_s`` is ``measured_s``).

    Raises
    ------
    ProfileConflict
        A clause with no such rule.
    ValueError
        A measured value at or under what the reference path reads with an ideal edge (no T_r reproduces it).
    """
    from scipy import optimize

    from linkelf.system import tx_characterization as TC

    p = _tr_profile(profile)
    rule = dict(p.value("tr_measurement")).get("package_rule")
    if rule != "163A.3.1.3":
        raise ProfileConflict(f"{p.name}: the clause sets no T_r from the package model's reference transition time (163A.3.1.3)")
    tp = tx_characterization_profile(str(p.value("tx_characterization_profile")))
    fx = fixture if isinstance(fixture, TC.FixtureSparams) else TC.fixture_sparams(fixture, tp, link=link)
    packages = TC.reference_packages(tp, "tx", package_class)
    base = TC.reference_transmitter(tp)
    longest = D.longest_package(list(packages.values()))
    s0 = D.tx_reference_channel(D.device_package_s2p(fx.f_hz, longest, fx.z0_ohm), fx.s)
    target = float(measured_s)

    def reference_t_r(t):
        h0 = D.reference_transfer(s0, fx.f_hz, base.r_d_ohm, t, base.f_r_hz, r0_ohm=base.r0_ohm)
        pulse = D.reference_pulse(h0, fx.f_hz, base.baud_hz, base.samples_per_ui, base.a_v_v)
        ss = D.reference_steady_state(pulse, base.samples_per_ui, base.n_v, base.d_p)
        return D.transition_time(D.step_response(pulse, base.samples_per_ui), base.samples_per_ui, base.baud_hz, ss.vf).t_r_s

    floor = reference_t_r(1e-16)
    if not target > floor:
        raise ValueError(f"{p.name}: the measured {target * 1e12:.4f} ps is at or under the reference path's own "
                         f"{floor * 1e12:.4f} ps (an ideal edge): no T_r of Equation (93A-46) reproduces it")
    hi = 2.0 * target
    while reference_t_r(hi) < target:
        hi *= 2.0
    t_r = float(optimize.brentq(lambda t: reference_t_r(t) - target, 1e-16, hi, xtol=1e-18))
    erl = TC.reference_erl_settings(tp, t_fx_s=TC.fixture_t_fx_s(fx, tp))
    ref = D.tx_reference(fx.f_hz, fx.s, packages, base._replace(t_r_s=t_r), erl, z0_ohm=fx.z0_ohm)
    return t_r, ref


@runs_already_tracked                     # a clause's stress, already tracked
def measure_transition_time(profile, transmitter, *, reading: str | None = None, tx_model: str = "instrument", fixture=None,
                            package_class=None, quiet: bool = True, tx_profiles=(), engine=None, periods: int = 4,
                            settle_periods: int = 2, seed: int = 0, edge_reference: str = "crossing",
                            package_reading: str | None = None) -> MeasuredTransitionTime:
    """The test transmitter's T_r measured as its clause says (the module's notes).

    Parameters
    ----------
    profile : Profile or str
        An interference tolerance profile (:mod:`linkelf.profiles.rx_interference`), or a jitter and amplitude tolerance profile
        (its ``interference_profile``'s rule).
    transmitter : Link or PamTransmitter
        The test transmitter, its last block the clause's test point (the Tx test reference, or TP0v: for the package model the
        device, its package and the TP0 to TP0v fixture). Its equalizer is set to preset 1
        (:func:`~linkelf.system.tx_characterization.preset1_link`, with the clause's transmitter characterization profile's taps).
    reading : str, optional
        Where the text gives two observation filters (Clause 178, Annex 176C): ``"test_system"`` (60 GHz, 178.9.3.4.1 and
        176C.6.4.5.1), taken when none is given, or ``"cited"`` (40 GHz, 120G.3.1.4 as 178.9.3.4.2 and 176C.6.4.5.2
        cite it) (:func:`~linkelf.profiles.rx_interference.tr_measurement`); refused elsewhere.
    tx_model : {"instrument", "package"}, default "instrument"
        The transmitter model of the COM the value is for; ``"package"`` (Clause 163, Annex 120F) takes T_r by 163A.3.1.3 from the
        measured value and ``fixture`` (:func:`package_transition_time`). A device of known S-parameters (``"device"``) is not
        built (its T_r would be read at the input of its S-parameter network with no observation filter).
    package_reading : {"163A.3.1.3", "120G.3.1.4"}, optional
        With ``"package"`` only: how the measured side is read (:func:`~linkelf.profiles.rx_interference.tr_package_reading`; the
        profile's default when not given, ``"163A.3.1.3"``). ``"163A.3.1.3"``: the linear fit pulse p(k) at preset 1
        at the link's last block (TP0v), through the transmitter characterization's own observation filter
        (:func:`~linkelf.system.tx_characterization.run_tx_characterization` with the clause's transmitter characterization
        profile: PRBS13Q, its N_p, D_p and repetitions), read by 163A.3.1.3's method against v_f^(meas) of Equation (163A-7) with
        its N_v (:func:`~linkelf.core.analysis.fixture_differences.fit_transition_time`); the reference side's longest package
        then reads alike. ``"120G.3.1.4"``: 120E.3.1.5's value above, as 163.9.3.5 e) is written. That reading takes the level
        over N_v UI, so a network section's slow tail counts: configure the device with a design profile (``tx_profiles``) so its
        sections keep it (:func:`~linkelf.profiles.design.section_rules`); with none, a device with network sections raises
        :class:`UnprofiledDeviceWarning` and a note says so (no value changes).
    fixture : Network, str or FixtureSparams, optional
        The TP0 to TP0v fixture, for ``"package"`` only (a name is looked up in the transmitter's link).
    package_class : str, optional
    quiet : bool, default True
        Leave the transmitter's own random noise and jitter out (the waveform a pattern-locked average converges to: LinkElf's
        reading); False measures it as given, over ``periods`` repetitions.
    tx_profiles : sequence of Profile, optional
        Profiles the transmitter's link is configured with.
    engine : TimeDomainEngine, optional
    periods, settle_periods : int, default 4 and 2
        Repetitions of PRBS13Q averaged and run first.
    seed : int, default 0
    edge_reference : {"crossing", "boundary"}, default "crossing"
        Where 120E.3.1.5's level windows sit (:mod:`linkelf.core.analysis.transition_time`).

    Returns
    -------
    MeasuredTransitionTime

    Raises
    ------
    ProfileConflict
        As :func:`~linkelf.profiles.rx_interference.tr_measurement` and
        :func:`~linkelf.profiles.rx_interference.tr_package_reading`; ``"package"`` where the clause has no such rule.
    ValueError, LinkError
        A transmitter model the clause does not take, or not built; a fixture or a package reading without the package model, or no
        fixture with it; a measured value at or under what the reference path reads with an ideal edge (no T_r reproduces it: the
        reason and the reading named); a link at another rate or ending in an optical field; as the measurement.

    Examples
    --------
    An ideal edge through Annex 176D's 60 GHz response reads the response's own 20 % to 80 % time, about 3.94 ps:

    >>> from linkelf.blocks import PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> tx = PamTransmitter("tx", TimeBase(ui_s=1 / 106.25e9, samples_per_ui=32), n_levels=4, amplitude_v=0.4)
    >>> m = measure_transition_time("P802.3dj-D3.3-176D-C2M-host", tx)
    >>> round(m.t_r_s * 1e12, 2), m.spec.observation_bw_hz, m.tx_model
    (3.94, 60000000000.0, 'instrument')
    """
    from linkelf.core.analysis import tx_characterization as X
    from linkelf.core.analysis.optical.tdecq import capture as align
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.profiles.rx_interference import tr_package_reading
    from linkelf.system.port_checks import observe
    from linkelf.system.eye_opening import capture_pattern
    from linkelf.system.tx_characterization import preset1_link

    p = _tr_profile(profile)
    spec = tr_measurement(p, reading)
    allowed = tuple(p.value("tx_models"))
    if tx_model not in allowed:
        raise ValueError(f"{p.name}: the clause takes the transmitter models {allowed}, not {tx_model!r}")
    if tx_model not in TX_MODELS:
        raise ValueError(f"tx_model {tx_model!r}: a device of known S-parameters gives T_r at the input of its S-parameter network "
                         f"(120G.3.1.4 with no observation filter); that model is not built: use one of {TX_MODELS}")
    chosen = None
    if tx_model == "package":
        if spec.package_rule is None:
            raise ProfileConflict(f"{p.name}: the clause sets no T_r for the package model from a measurement")
        if fixture is None:
            raise ValueError(f"{p.name}: the package model's T_r is set through the TP0 to TP0v fixture ({spec.package_rule}): "
                             "give fixture=")
        chosen = tr_package_reading(p, package_reading)
    elif fixture is not None:
        raise ValueError(f"{p.name}: a fixture is for the package model's T_r (tx_model='package'), not {tx_model!r}")
    elif package_reading is not None:
        raise ValueError(f"{p.name}: a package reading is for the package model's T_r (tx_model='package'), not {tx_model!r}")
    if edge_reference not in EDGE_REFERENCES:
        raise ValueError(f"edge_reference is one of {EDGE_REFERENCES}, not {edge_reference!r}")
    if int(periods) < 1 or int(settle_periods) < 0:
        raise ValueError("periods is at least 1 and settle_periods at least 0")
    link = Link.chain(transmitter) if isinstance(transmitter, PamTransmitter) else transmitter
    if not isinstance(link, Link):
        raise ValueError(f"the test transmitter is a Link or a PamTransmitter, not {type(transmitter).__name__}")
    baud = _baud(p)
    tb = next((b.timebase for b in link.blocks.values() if getattr(b, "timebase", None) is not None), None)
    if tb is None or not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"{p.name}: the transmitter runs at {None if tb is None else 1.0 / tb.ui_s:g} Bd, the clause at {baud:g} Bd")
    if getattr(link.blocks[link.through[-1]], "output_domain", "V") == "field":
        raise LinkError(f"the link's last block {link.through[-1]!r} gives an optical field: the transition time is of a voltage")
    tp = tx_characterization_profile(str(p.value("tx_characterization_profile")))
    measured_link = preset1_link(link, tp)
    if quiet:
        measured_link = _quiet(measured_link)
    engine = TimeDomainEngine() if engine is None else engine
    cap = capture_pattern(engine, configure(measured_link, *tx_profiles), periods=int(periods), settle_periods=int(settle_periods),
                          seed=int(seed))
    y = observe(cap.y, cap.m, baud, spec.observation_bw_hz)
    y = np.roll(y, -int(align(y, cap.m, cap.symbols).offset - X.central_sample(cap.m)))
    tt = pam4_transition_times(y, cap.m, cap.symbols, edge_reference=edge_reference)
    measured = tt.time_ui / baud
    notes = [f"rise {tt.rise_ui / baud * 1e12:.4f} ps, fall {tt.fall_ui / baud * 1e12:.4f} ps: the faster taken (LinkElf's reading)",
             f"{spec.method} at {spec.test_point} ({spec.equalizer}), observed through {spec.observation_bw_hz / 1e9:g} GHz; "
             + ("the transmitter's own random noise and jitter left out" if quiet else f"{tt.repetitions} repetitions averaged")]
    t_r, ref, target, fit = measured, None, None, None
    if tx_model == "package":
        target = measured
        if chosen == "163A.3.1.3":
            fit = _linear_fit_transition_time(measured_link, tp, tx_profiles, engine, int(seed))
            target = fit.transition.t_r_s
            notes.append(f"the package reading '163A.3.1.3': the linear fit pulse at {spec.test_point} ({spec.equalizer}, through "
                         f"{float(tp.value('observation_bw_ghz')):g} GHz) read by 163A.3.1.3's method, {target * 1e12:.4f} ps "
                         f"(20 % to 80 % of v_f^(meas) = {fit.vf_v:.6g} V over N_v = {int(tp.value('difference_nv'))} UI)")
            if not tx_profiles and any(isinstance(b, Network) for b in link.blocks.values()):
                msg = ("no profile configures the device: its network sections are cut at the default threshold, which may "
                       "drop a slow tail that v_f^(meas) and T_80 count (give tx_profiles=, a design profile)")
                notes.append(msg)
                warnings.warn(f"measure_transition_time ({p.name}, package reading '163A.3.1.3'): {msg}", UnprofiledDeviceWarning,
                              stacklevel=2)
        else:
            notes.append(f"the package reading '120G.3.1.4': the measured side as written, {target * 1e12:.4f} ps by {spec.method}")
        try:
            t_r, ref = package_transition_time(p, target, fixture, package_class=package_class, link=link)
        except ValueError as e:
            raise ValueError(f"{e} (package reading {chosen!r})") from e
        notes.append(f"the package model: T_r {t_r * 1e12:.4f} ps, whose reference transition time by {spec.package_rule} through the "
                     f"fixture and the longest reference package ({ref.package}) is the measured {target * 1e12:.4f} ps")
    return MeasuredTransitionTime(p.name, float(t_r), float(measured), float(tt.rise_ui / baud), float(tt.fall_ui / baud), spec,
                                  tx_model, bool(quiet), tt, ref, int(periods), tuple(notes), chosen,
                                  None if target is None else float(target), fit)


def _linear_fit_transition_time(measured_link: Link, tp: Profile, tx_profiles, engine, seed: int) -> D.FitTransitionTime:
    """The preset-1 link's linear fit pulse at its last block, by the transmitter characterization profile ``tp`` (its observation
    filter, pattern, N_p, D_p, repetitions), read by 163A.3.1.3's method with its N_v."""
    from linkelf.system.tx_characterization import run_tx_characterization

    run = run_tx_characterization(measured_link, tp, tx_profiles=tx_profiles, engine=engine, setting="preset 1", seed=seed)
    fit = run.values["characterization"].fit
    return D.fit_transition_time(fit.pulse, fit.samples_per_ui, float(tp.value("baud_gbd")) * 1e9, int(tp.value("difference_nv")))


# ------------------------------------------------------------------ the noise level (93C.2 steps 6 and 7)

@dataclass(frozen=True)
class NoiseCalibration:
    """What :func:`calibrate_noise` found.

    Attributes
    ----------
    profile : str
    case : ToleranceCase
    sigma_v : float
        The noise source's RMS at the clause's point (93C.2 step 8's setting): sigma_bn at TPn (Clauses 163 and 178), sigma_ns at the
        Tx test reference (Clause 179), sigma_hp at the Tx test reference (Clause 162).
    sigma_bn_v : float
        sigma_bn: the flat source before any high-pass (Clause 162's Equation (162-12); the others' sigma_v, or sigma_ns before
        the high-pass's beta for Clause 179).
    margin_db : tuple of float
        COM per package case at the noise found; ``margin_min_db`` the least, ``target_db``, ``within`` (|COM - target| at most
        ``tolerance_db``).
    rss_dfe4 : tuple of float
        RSS_DFE4 per package case (Equation (93A-50)), and ``checks``: COM within its tolerance, RSS_DFE4 at least the clause's.
    snr_tx_db : float or None
        Clause 162: the SNR_TX that gives the target at COM's settings.
    noise_point, noise_shape, f_hp_hz, f_baud_hz
        How the noise joins and is shaped (:func:`noise_density`).
    tx : TxSheetValues
    tx_model : str
    channel : ToleranceChannel
    noise_path : Network or None
        S(nc) or S(n) (TPn to TP5); None at the Tx test reference.
    result : SystemResult
        The statistical engine's run at the noise found (its ``link``: the worst package case's link at the settings chosen).
    values : mapping
        The COM sheet's entries the exceptions set.
    warnings : tuple of str
    """

    profile: str
    case: ToleranceCase
    sigma_v: float
    sigma_bn_v: float
    margin_db: tuple
    margin_min_db: float
    target_db: float
    tolerance_db: float
    rss_dfe4: tuple
    checks: tuple
    snr_tx_db: float | None
    noise_point: str
    noise_shape: str
    f_hp_hz: float | None
    f_baud_hz: float
    tx: TxSheetValues
    tx_model: str
    channel: ToleranceChannel
    noise_path: Network | None
    result: SystemResult
    values: Mapping[str, object]
    warnings: tuple = ()

    @property
    def within(self) -> bool:
        """Whether the least COM is within ``tolerance_db`` of the target."""
        return bool(abs(self.margin_min_db - self.target_db) <= self.tolerance_db)


def sheet_exceptions(profile, tx: TxSheetValues, *, cls=None, tx_model="instrument", sheet_values=None,
                   table: Profile | None = None) -> dict:
    """The COM sheet's entries 93C.2 step 7's exceptions set (and the clause's own: 162.9.5.3.3, 163.9.3.5, 178.9.3.4.2,
    179.9.5.3.3): the measured SNR_TX, A_DD, sigma_RJ, R_LM and T_r; an instrument-grade transmitter's ideal termination with no
    package (``IDEAL_TX_TERM``); the noise's calibration mode; the clause's ``com_values``, and those of the class ``cls`` where the
    profile names them (``com_values_by_class``: Annex 176C's receiver class B on the one sheet of its catalog entry); Clause 179's
    host model of ``cls``; the COM target as the pass threshold; then ``sheet_values`` given. ``table``, the COM table, gives the host
    package's other line segments (default 2, 1.3 and 1.5 mm, as the draft's sheets have them).

    Raises
    ------
    ValueError
        A transmitter model the clause does not take, or one not built (``"device"``).

    Examples
    --------
    >>> tx = TxSheetValues(33.5, 0.02, 0.01, 0.95, 4e-12)
    >>> v = sheet_exceptions("P802.3dj-D3.3-179-CR", tx, cls="HH")
    >>> v["IDEAL_TX_TERM"], v["PSDRXCAL"], v["RIT_REF_PTR"], v["f_hp"], v["z_bp (RX)"], v["PKG_HiR_CLASSB/z_p (RX)"]
    (1, 1, 'clause_179', 6000000000.0, 74.0, '[45.0; 2; 1.3; 1.5]')
    >>> c2c = sheet_exceptions("P802.3dj-D3.3-176C-C2C", tx, cls="B")
    >>> c2c["PKG_NAME"], c2c["z_p select"], "PKG_NAME" in sheet_exceptions("P802.3dj-D3.3-176C-C2C", tx, cls="A")
    ('PKG_HiR_CLASSB PKG_HiR_CLASSB', '[3 4]', False)
    """
    p = _profile(profile)
    allowed = tuple(p.value("tx_models"))
    if tx_model not in allowed:
        raise ValueError(f"{p.name}: the clause takes the transmitter models {allowed}, not {tx_model!r}")
    if tx_model not in TX_MODELS:
        raise ValueError(f"tx_model {tx_model!r}: a transmitter given by its own S-parameters and T_r is not built; use one of {TX_MODELS}")
    m = getattr(tx, "t_r_measurement", None)
    if m is not None and m.tx_model != tx_model:
        raise ValueError(f"{p.name}: T_r was measured for the {m.tx_model!r} transmitter model, not {tx_model!r} "
                         "(measure_transition_time's tx_model)")
    v = tx.sheet_values()
    v["IDEAL_TX_TERM"] = 1 if tx_model == "instrument" else 0
    mode = str(p.value("noise_calibration"))
    if mode == "rx_calibration":
        v.update({"RX_CALIBRATION": 1, "PSDRXCAL": 0, "f_hp": 0.0})
    elif mode == "psd":
        shape = str(p.value("noise_shape"))
        v.update({"RX_CALIBRATION": 0, "PSDRXCAL": 1, "RIT_REF_PTR": "clause_178" if shape == "flat" else "clause_179"})
        if shape == "highpass":
            v["f_hp"] = float(p.value("f_hp_ghz")) * 1e9
    else:
        v.update({"RX_CALIBRATION": 0, "PSDRXCAL": 0})
    v.update(dict(p.value("com_values")))
    if "com_values_by_class" in p.parameters:            # a class's own entries (Annex 176C's receiver class B on the one sheet)
        v.update(dict(dict(p.value("com_values_by_class")).get(cls, {})))
    if "host_models" in p.parameters:
        hosts = p.value("host_models")
        if cls not in hosts:
            raise ValueError(f"{p.name}: give the host class (cls), one of {sorted(hosts)}")
        h = hosts[cls]
        package = str(h["package"])
        key = f"{package}/z_p (RX)"
        rest = "2; 1.3; 1.5"                                   # the draft's sheets' other segments
        if table is not None and key in table.parameters:
            nums = str(table.value(key)).replace("[", " ").replace("]", " ").replace(";", " ").split()
            rest = "; ".join(nums[1:]) if len(nums) > 1 else rest
        v["z_bp (RX)"] = float(h["z_ph_mm"])
        v["PKG_NAME"] = f"{package} {package}"                # the transmitter's side is left out (S(t) omitted)
        v[key] = f"[{float(h['z_p1_mm'])}; {rest}]"
    v["COM Pass threshold"] = float(p.value("com_target_db"))
    v.update(dict(sheet_values or {}))
    return v


def _noise_file(p: Profile, channel_file: Path, noise_path: Network | None, work: Path, f_max_hz: float):
    point, mode = str(p.value("noise_point")), str(p.value("noise_calibration"))
    if mode == "sigma_tx":
        if noise_path is not None:
            raise ValueError(f"{p.name}: the noise joins at the Tx test reference and passes the test channel; it has no noise path")
        return None
    if point == "tx_test_reference":
        if noise_path is not None:
            raise ValueError(f"{p.name}: the noise joins at the Tx test reference and passes the test channel; it has no noise path")
        return channel_file
    net = noise_path if noise_path is not None else _through("noise_path")
    return write_channel_s4p(net, work / "noise_path.s4p", f_max_hz)


def _through(name, z0_ohm=50.0):
    return BoardNetwork(name, 0.0, 2 * float(z0_ohm), (0.0, 0.0, 0.0), 0.006, z0_ohm=float(z0_ohm))


def _records(res: SystemResult) -> list:
    return [r for r in res.values.get("cases", []) if r is not None]


def _rss(records, n2=None) -> tuple:
    out = []
    for r in records:
        nb = int(np.max(np.atleast_1d(r.par.dfe.n_taps))) if n2 is None else int(n2)
        if nb < 4:
            out.append(float("nan"))
            continue
        out.append(IT.rss_dfe(r.thru["eq_pulse"], int(r.setting.cursor_sample) - 1, r.samples_per_ui, r.A_s, 4, nb))
    return tuple(out)


def _resolve_search(search, conf):
    if search is None:
        return GridSearch()
    if isinstance(search, Optimizer):
        return search
    if callable(search):
        return search(conf)
    raise TypeError("search is an Optimizer, a function of the configured link giving one, or None")


@runs_already_tracked                     # a clause's stress, already tracked
def calibrate_noise(profile, case, channel: ToleranceChannel, tx: TxSheetValues, table: Profile, *, cls=None, noise_path: Network | None = None,
                    tx_model="instrument", search: Optimizer | Callable | None = None, sheet_values=None, workers: int = 1,
                    work_dir=None, tolerance_db: float = 0.01) -> NoiseCalibration:
    """The noise that brings the test system's COM to the clause's target (93C.2 steps 6 and 7; 162.9.5.3.3; 178.9.3.4.2;
    179.9.5.3.3).

    Parameters
    ----------
    profile : Profile or str
        A receiver interference tolerance profile.
    case : ToleranceCase or str
        The test, with ``cls``.
    channel : ToleranceChannel
        :func:`tolerance_channel`; refused when its loss is outside the test's range.
    tx : TxSheetValues
        :func:`tx_sheet_values`.
    table : Profile
        The clause's COM table (:func:`sheet_table`).
    cls : str, optional
    noise_path : Network, optional
        S(nc) (Clause 163) or S(n) (Clause 178), TPn to TP5, a two-port network block; default an ideal through (warned). Refused
        where the noise joins at the Tx test reference (Clauses 162 and 179): there it passes the test channel.
    tx_model : {"instrument", "package"}, default "instrument"
        As the clause allows (``tx_models``).
    search : Optimizer or callable, optional
        What chooses COM's settings at each noise level, or a function of the configured link giving it; default
        :class:`~linkelf.engines.base.GridSearch` over every setting the table permits.
    sheet_values : mapping, optional
        More sheet entries over the exceptions (a narrower search, say), recorded.
    workers : int, default 1
    work_dir : str or Path, optional
        Where the channel files the engine reads are written; default a temporary directory, removed after.
    tolerance_db : float, default 0.01
        Clause 162: how close the bisection on SNR_TX brings COM to the target.

    Returns
    -------
    NoiseCalibration

    Raises
    ------
    ValueError
        A channel outside the test's range; a noise path where there is none; a test system whose COM is under the target with no
        noise (Clause 162: Equation (162-11) has no sigma_ne; the others: the search ends at no noise).
    """
    p = _profile(profile)
    c = _case(p, case, cls)
    if channel.case != c:
        raise ValueError(f"the channel was built for {channel.case.label}, not {c.label}")
    if not channel.check.passed:
        raise ValueError(f"{p.name} {c.label}: the test channel's loss {channel.il_db:.3f} dB is outside "
                         f"{c.il_min_db} to {c.il_max_db} dB at {c.frequency_hz / 1e9:g} GHz")
    values = sheet_exceptions(p, tx, cls=c.cls, tx_model=tx_model, sheet_values=sheet_values, table=table)
    sheet = table.apply(design_profile(f"{p.name}-step7", values=values))
    fb = _baud(p)
    warnings = []
    if noise_path is None and str(p.value("noise_point")) == "tpn":
        warnings.append("no noise path given: an ideal through from TPn to TP5 (93C.2 step 6 measures S(nc))")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) if work_dir is None else Path(work_dir)
        work.mkdir(parents=True, exist_ok=True)
        f_max = 2.0 * fb
        thru = write_channel_s4p(channel.network, work / "test_channel.s4p", f_max).resolve()
        noise_file = _noise_file(p, thru, noise_path, work, f_max)
        link = reference_link(sheet, ChannelFiles(str(thru)))
        conf = configure(link, sheet, on_conflict="replace")
        engine = StatisticalEngine()
        mode = str(p.value("noise_calibration"))
        if mode == "sigma_tx":
            out = _sigma_tx(p, c, conf, sheet, engine, _resolve_search(search, conf), tx, workers, work, tolerance_db)
        else:
            res = run_system(conf, engine, optimizer=Calibration(_resolve_search(search, conf)),
                             noise_file=None if noise_file is None else str(Path(noise_file).resolve()), workers=workers, base_dir=work,
                             keep_records=True)
            sigma = float(res.values.get("sigma_bn", 0.0))
            if sigma == 0.0:
                raise ValueError(f"{p.name} {c.label}: the test system's COM is under the target {p.value('com_target_db')} dB, or "
                                 "within the search's tolerance of it, with no noise added (COM "
                                 + ", ".join(f"{x:.3f}" for x in res.values["margin_db"]) + " dB)")
            bn = sigma
            if str(p.value("noise_shape")) == "highpass":
                bn = sigma / math.sqrt(IT.highpass_power_fraction(fb, float(p.value("f_hp_ghz")) * 1e9))
            out = (res, sigma, bn, None, tuple(float(x) for x in res.values["margin_db"]))
    res, sigma, bn, snr, margin_db = out
    target = float(p.value("com_target_db"))
    tol = CALIBRATION_TOLERANCE_DB if snr is None else float(tolerance_db)
    worst = min(margin_db)
    within = abs(worst - target) <= tol
    src = p.parameters["com_target_db"].source
    checks = [Check("margin_db", "target", target, worst, tol - abs(worst - target), within, src)]
    rss = _rss(_records(res))
    rmin = p.value("rss_dfe4_min")
    if rmin is not None:
        least = float(np.nanmin(rss)) if rss else float("nan")
        checks.append(Check("rss_dfe4", "min", float(rmin), least, least - float(rmin), bool(least >= float(rmin)),
                            p.parameters["rss_dfe4_min"].source))
    f_hp = float(p.value("f_hp_ghz")) * 1e9 if p.value("f_hp_ghz") else None
    shown = dict(values)
    return NoiseCalibration(p.name, c, float(sigma), float(bn), margin_db, float(worst), target, tol, rss, tuple(checks), snr,
                            str(p.value("noise_point")), str(p.value("noise_shape")), f_hp, fb, tx, tx_model, channel, noise_path, res,
                            shown, tuple(warnings + list(res.provenance.warnings)))


@runs_already_tracked                     # a clause's stress, already tracked
def _com_at(conf, engine, settings, snr_db, workers, work):
    over = design_profile("snr_tx", values={"SNR_TX": float(snr_db)})
    prof = conf.profile.apply(over)
    c2 = configure(conf.link, prof, on_conflict="replace")
    res = run_system(c2, engine, optimizer=NoSearch(settings), workers=workers, base_dir=work, keep_records=True)
    return res, min(float(x) for x in res.values["margin_db"])


@runs_already_tracked                     # a clause's stress, already tracked
def _sigma_tx(p, c, conf, sheet, engine, search, tx: TxSheetValues, workers, work, tolerance_db):
    """Clause 162's calibration (162.9.5.3.3 f) to h)): COM's settings at the measured values, the SNR_TX that gives the target at
    them, then sigma_ne, sigma_bn and sigma_hp."""
    first = run_system(conf, engine, optimizer=search, workers=workers, base_dir=work, keep_records=True)
    settings = [s.settings for s in first.scenarios]
    target = float(p.value("com_target_db"))
    com0 = min(float(x) for x in first.values["margin_db"])
    if com0 < target:
        raise ValueError(f"{p.name} {c.label}: the test system's COM {com0:.3f} dB is under the target {target} dB with no noise added")
    hi, lo = float(tx.snr_tx_db), float(tx.snr_tx_db) - 3.0
    res_lo, com_lo = _com_at(conf, engine, settings, lo, workers, work)
    while com_lo > target:
        hi, lo = lo, lo - 6.0
        res_lo, com_lo = _com_at(conf, engine, settings, lo, workers, work)
        if lo < -40:
            raise ValueError(f"{p.name}: no SNR_TX brings COM to the target at these settings")
    best = (res_lo, lo, com_lo)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        res, com = _com_at(conf, engine, settings, mid, workers, work)
        if abs(com - target) < abs(best[2] - target):
            best = (res, mid, com)
        if abs(com - target) <= tolerance_db:
            break
        lo, hi = (lo, mid) if com > target else (mid, hi)
    res, snr, _ = best
    recs = _records(res)
    k = int(np.argmin([r.margin_db for r in recs]))
    rec = recs[k]
    h0 = float(rec.thru["eq_pulse"][int(rec.setting.cursor_sample) - 1])
    sigma_tx = abs(h0) * 10.0 ** (-snr / 20.0)
    sigma_ne = IT.sigma_ne_from_sigma_tx(sigma_tx, h0, tx.snr_tx_db)
    fb = _baud(p)
    f_hp = float(p.value("f_hp_ghz")) * 1e9
    scen = res.scenarios[k].link.link
    f = np.linspace(0.0, fb / 2, 4097)
    h = _channel_transfer(scen, f) * scen.blocks["ctle"].linear(f).h * _highpass(f, f_hp)
    bn = IT.sigma_bn_from_sigma_ne(sigma_ne, f, h, fb)
    hp = IT.highpass_noise_rms(bn, fb, f_hp)
    return res, hp, bn, snr, tuple(float(x) for x in res.values["margin_db"])


def _highpass(f, f_hp):
    s = 1j * np.asarray(f, dtype=float) / float(f_hp)
    return s / (1 + s)


def _com_channel(link: Link) -> PackagedChannel:
    found = [link.blocks[n] for n in link.through if isinstance(link.blocks[n], PackagedChannel)]
    if len(found) != 1:
        raise LinkError("the COM link has one PackagedChannel on its through path")
    return found[0]


def _channel_transfer(link: Link, f_hz) -> np.ndarray:
    """H_21^(0)(f) H_r(f) of the COM link's channel, the path of the noise that joins at the Tx test reference (802.3ck-2022
    162.9.5.3.3, Equation (162-12); P802.3dj D3.3 179.9.5.3.3 and 176D.8.12): the same channel cascaded with no transmitter edge
    H_t (Equation (93A-46)) at its source, the driver's termination and every network kept, extended past its data by the same
    rules. Nothing is divided by H_t, whose Gaussian underflows to 0 at a few hundred GHz to a few THz (above about 1.1 THz with
    T_r = 9 ps): the path is finite at every frequency, whatever T_r and the time-domain grid's Nyquist frequency."""
    ch = _com_channel(link)
    if getattr(ch.source, "edge", None) is not None:
        ch = dataclasses.replace(ch, source=dataclasses.replace(ch.source, edge=None))
    return ch.linear(np.asarray(f_hz, dtype=float)).h


# ------------------------------------------------------------------ the noise in the time domain (93C.2 step 8)

def noise_density(calibration: NoiseCalibration, f_hz) -> np.ndarray:
    """The channel noise's one-sided density at the clause's point, V^2/Hz: 2 sigma^2 / f_b up to f_b / 2 (93A.2; 178.9.3.4.2), or
    the high-pass of Equation (179-18) with sigma_ns (and Equations (162-12) to (162-14): sigma_hp at the Tx test reference has the
    same form).

    Examples
    --------
    >>> import types
    >>> cal = types.SimpleNamespace(noise_shape="flat", sigma_v=0.01, f_baud_hz=1e9, f_hp_hz=None)
    >>> noise_density(cal, [0.0, 0.4e9, 0.6e9]).tolist()
    [2e-13, 2e-13, 0.0]
    """
    f = np.asarray(f_hz, dtype=float)
    if calibration.noise_shape == "flat":
        return injected_noise_flat(f, calibration.f_baud_hz, calibration.sigma_v)
    return injected_noise_highpass(f, calibration.f_baud_hz, calibration.f_hp_hz, calibration.sigma_v)


def noise_transfer(calibration: NoiseCalibration, link: Link, f_hz) -> np.ndarray:
    """The path from the noise's point to the receiver's input on the COM link: at TPn, S(nc) (or S(n)) with the reference receiver's
    package and termination closing it, and H_r (Equations (93A-47) and (93A-18)); at the Tx test reference, the test channel's
    H_21^(0) H_r (:func:`_channel_transfer`)."""
    f = np.asarray(f_hz, dtype=float)
    if calibration.noise_point == "tx_test_reference":
        return _channel_transfer(link, f)
    ch = _com_channel(link)
    rx = [b for b in ch.through if getattr(b, "flip", False)]
    z0 = float(ch.load.z0_ohm)
    net = calibration.noise_path if calibration.noise_path is not None else _through("noise_path", z0)
    if not math.isclose(float(getattr(net, "z0_ohm", z0)), z0):
        raise ValueError(f"the noise path {net.name!r} is in a {net.z0_ohm:g} ohm reference, the COM link's receiver in {z0:g} ohm: "
                         "give the noise path in the receiver's reference")
    h = network_section([net, *rx], source=None, load=ch.load, f_hz=f).h
    return h if ch.rx_filter is None else h * ch.rx_filter.response(f)


def noise_constraint(profile, f_hz, density) -> IT.NsdCheck | None:
    """A noise density held against the clause's constraint (Equations (93C-1) and (93C-2) with f_NSD1, or the mask of Equations
    (162-15) to (162-17) and (179-19) to (179-21)); None where the clause states none (P802.3dj D3.3 176D.8.12.3)."""
    p = _profile(profile)
    if p.value("nsd_constraint") is None:
        return None
    c = dict(p.value("nsd_constraint"))
    fb = _baud(p)
    if c["kind"] == "93C":
        t = IT.nsd_template(fb, float(c["f_nsd1_ghz"]) * 1e9)
    else:
        t = IT.nsd_mask(fb, float(c["f1_ghz"]) * 1e9, float(c["f2_ghz"]) * 1e9, source=p.parameters["nsd_constraint"].source)
    return IT.check_nsd(f_hz, density, t)


def _adder(calibration: NoiseCalibration, link: Link) -> NoiseAdder:
    tb = next(b.timebase for b in link.blocks.values() if getattr(b, "timebase", None) is not None)
    fs = 1.0 / tb.dt_s
    f = np.linspace(0.0, fs / 2, 8193)
    psd = noise_density(calibration, f) * np.abs(noise_transfer(calibration, link, f)) ** 2
    return NoiseAdder(NOISE_BLOCK, (NoiseSource.voltage("channel_noise", f_hz=f, psd_v2_per_hz=psd),), tb)


def tolerance_link(calibration: NoiseCalibration, *, receiver: Link | None = None, noise: bool = True, transmitter: PamTransmitter | None = None) -> Link:
    """The time-domain test system: the COM link the calibration chose (its worst package case), the test transmitter with the
    measured SNR_TX, A_DD and sigma_RJ (or ``transmitter``), the channel noise after the channel (``noise``), and the receiver
    under test (``receiver``, whose blocks replace the reference receiver's after the channel; None: the reference receiver at COM's
    settings).

    Raises
    ------
    LinkError
        A receiver whose first block does not take a waveform, or that holds names of the link's other blocks.
    """
    base = calibration.result.link.link
    names = list(base.through)
    ch = _com_channel(base)
    at = names.index(ch.name)
    blocks = dict(base.blocks)
    tx_name = names[0]
    ref_tx = blocks[tx_name]
    if transmitter is None:
        tx = dataclasses.replace(ref_tx, snr_tx_db=float(calibration.tx.snr_tx_db), jitter_rj_ui=float(calibration.tx.sigma_rj_ui),
                                 jitter_dd_ui=float(calibration.tx.a_dd_ui))
    else:
        tx = dataclasses.replace(transmitter, name=tx_name)
    shift = tx.delay_samples - ref_tx.delay_samples
    blocks[tx_name] = tx
    rest = names[at + 1:]
    if receiver is not None:
        clash = (set(receiver.blocks) & set(names[: at + 1])) | ({NOISE_BLOCK} & set(receiver.blocks))
        if clash:
            raise LinkError(f"the receiver holds names of the test system's blocks: {sorted(clash)}")
        for n in rest:
            blocks.pop(n)
        blocks.update(receiver.blocks)
        rest = list(receiver.through)
    elif shift:
        for n in rest:
            b = blocks[n]
            if hasattr(b, "phase_samples"):
                blocks[n] = b.with_settings(phase_samples=float(b.phase_samples) + shift)
    through = names[: at + 1]
    if noise:
        blocks[NOISE_BLOCK] = _adder(calibration, base)
        through.append(NOISE_BLOCK)
    return Link(blocks=blocks, through=tuple(through + rest), aggressors=[], routes=list(receiver.routes if receiver is not None else base.routes),
                adapters=dict(receiver.adapters) if receiver is not None else dict(base.adapters),
                feeds=dict(receiver.feeds) if receiver is not None else dict(base.feeds),
                feed_symbols=dict(receiver.feed_symbols) if receiver is not None else dict(base.feed_symbols))


# ------------------------------------------------------------------ the test (93C.2 steps 1, 2 and 9) and the verdict

@dataclass(frozen=True)
class InterferenceToleranceRun(Result):
    """What :func:`run_interference_tolerance` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``verdict``
    (``"pass"``, ``"fail"`` or ``"not proven"``), ``checks`` (:class:`~linkelf.engines.timedomain.objective.Check`: the channel's loss,
    the noise's spectral constraint, COM at the target, RSS_DFE4, the error criterion), ``criterion`` (the error criterion's details:
    for Clauses 162 and 163 an :class:`~linkelf.core.analysis.interference_tolerance.ErrorRatioVerdict` of the FEC symbols and one of
    the bits; for 178 and 179 the :class:`~linkelf.core.analysis.error_ratio.ErrorRatioReport` and the methods the clause allows),
    ``held`` and ``needed`` (what the run held and what a proven pass needs, in the criterion's unit), ``counted_symbols`` (the
    PAM4 symbols judged), ``trained`` (the settings training chose), ``sigma_v`` (the noise set), ``ser``, ``ber``, ``n_symbols``,
    ``pattern``, ``precoding``, ``seconds``, and ``calibration`` (the :class:`NoiseCalibration` given: its case and the COM run that set
    the noise, which :mod:`linkelf.system.compliance` reads); ``links``: ``"training"`` and ``"test"``."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


#: Annex 174A's methods by the report's verdict keys
_METHODS = {"174A.9.5": "mask", "174A.9.6": "per_lane", "174A.9.7": "all_lanes"}


@runs_already_tracked                     # a clause's stress, already tracked
def _train(training, conf: ConfiguredLink, stimulus, n_symbols, seed, engine) -> dict:
    """Step 2: the settings the receiver asks of the transmitter, found on the link with no noise."""
    if training is None:
        return {}
    if isinstance(training, Mapping):
        return dict(training)
    if isinstance(training, Optimizer):
        res = run_system(conf, engine, optimizer=training, stimulus=stimulus, n_symbols=int(n_symbols), seed=seed)
        tx = conf.link.through[0]
        return {k: v for k, v in res.settings.items() if k.startswith(f"{tx}.")}
    if callable(training):
        return dict(training(conf))
    raise TypeError("training is None, a mapping of settings, an Optimizer, or a function of the configured link")


def _spread(errors, span=0) -> float:
    """The dispersion of a count of errors given as an array, one entry a trial, not 0 where it is in error:
    errors within ``span`` trials of each other are one event (:func:`~linkelf.core.analysis.measure.error_clustering`)."""
    hit = np.asarray(errors) != 0
    return float(error_clustering(hit, np.zeros(hit.shape, dtype=bool), span_ui=span).dispersion) if hit.size else 1.0


#: bit errors within this many bits of each other are one event, for the dispersion of a bit count: two PAM4 symbols
_BIT_EVENT_SPAN = 4


def _floored(errors, span, unit, floor) -> float:
    """The dispersion of a count in the unit ``unit(decided, sent)`` gives (:func:`_spread`), or the link's in that unit where the
    count holds few events and that is larger (``floor``, a
    :class:`~linkelf.engines.timedomain.error_propagation.PropagationFloor`)."""
    hit = np.asarray(errors) != 0
    if floor is None or not hit.size:
        return _spread(errors, span)
    c = error_clustering(hit, np.zeros(hit.shape, dtype=bool), span_ui=span)
    return verdict_dispersion({"error_clustering": c}, lambda: floor.of(unit, span))


def _fec_criterion(p: Profile, decided, sent, confidence, floor=None):
    crit = dict(p.value("error_criterion"))
    bits = E.pam4_bit_errors(decided, sent)
    per = int(crit.get("bits_per_symbol", IT.FEC_SYMBOL_BITS))
    groups = IT.fec_symbol_errors(bits, per)
    if groups.size == 0:
        raise ValueError("the run holds no whole FEC symbol: give more n_symbols")
    # errors in bursts prove less than their number: each count's own dispersion widens its bounds
    fec = IT.error_ratio_verdict(int(np.count_nonzero(groups)), int(groups.size), float(crit["limit"]), confidence=confidence,
                                 dispersion=_floored(groups, 0, lambda d, s: IT.fec_symbol_errors(E.pam4_bit_errors(d, s), per), floor))
    out = {"judged_by": "fec_symbol_error_ratio", "fec_symbols": fec}
    src = p.parameters["error_criterion"].source
    checks = [Check("fec_symbol_error_ratio", "max", fec.limit, fec.ratio, fec.limit - fec.ratio, fec.ratio < fec.limit, src,
                    fec.verdict != "not proven")]
    if crit.get("ber_alternative") is not None:
        ber = IT.error_ratio_verdict(int(np.count_nonzero(bits)), int(bits.size), float(crit["ber_alternative"]), confidence=confidence,
                                     dispersion=_floored(bits, _BIT_EVENT_SPAN, E.pam4_bit_errors, floor))
        out["bits"] = ber
    return fec.verdict, checks, out, {"fec_symbols": fec.n}, {"fec_symbols": fec.n_needed}


def _either(verdicts) -> str:
    """A clause that lets the receiver meet its requirement by any of several methods (178.9.3.3, 179.9.5.2): a pass by one is a
    pass, a fail needs every one, else not proven.

    Examples
    --------
    >>> _either(["fail", "pass"]), _either(["fail", "fail"]), _either(["fail", "not proven"]), _either([])
    ('pass', 'fail', 'not proven', 'not proven')
    """
    v = list(verdicts)
    return "pass" if "pass" in v else ("fail" if v and all(x == "fail" for x in v) else "not proven")


def _annex_174a(p: Profile, decided, sent, pmd, confidence):
    crit = dict(p.value("error_criterion"))
    name = str(crit["error_ratio_profile"])
    er = error_ratio_profile(name)
    pmd = pmd if pmd is not None else next(iter(er.value("lanes")))
    args = error_ratio_arguments(name, pmd)
    report = E.error_ratio_report([decided], [sent], confidence=confidence, **args)
    methods = tuple(er.value("methods"))
    verdicts = {m: report.verdicts[_METHODS[m]] for m in methods if report.verdicts.get(_METHODS[m]) is not None}
    verdict = _either(verdicts.values())
    src = f"{p.parameters['error_criterion'].source}; {er.parameters['methods'].source}"
    lane = report.lanes[0]
    checks = [Check("bler", "max", float(args["bler_limit"]), float(lane.bler), float(args["bler_limit"]) - float(lane.bler),
                    lane.bler < float(args["bler_limit"]), src, verdict != "not proven")]
    needed = {m: report.blocks_needed.get(_METHODS[m]) for m in methods}
    return (verdict, checks, {"judged_by": "annex_174a", "report": report, "methods": verdicts, "pmd": pmd, "arguments": args},
            {"test_blocks": report.blocks}, needed)


# ------------------------------------------------------------------ the criterion a run's pattern takes

#: the kinds of a clause's PRBS31Q criterion (the profile's ``prbs31q_criterion``): a bit error ratio of its own (IEEE Std
#: 802.3ck-2022 163.9.3.5 j), 120F.3.2.4 i)), the same criterion as the clause's other pattern (the draft's clauses, Annex 174A), or
#: no PRBS31Q permitted (Clause 162)
PRBS31Q_CRITERIA = ("bit_error_ratio", "same", "not permitted")


def _is_prbs31q(stimulus: Stimulus) -> bool:
    return (stimulus.pattern.upper(), stimulus.convention) == ("PRBS31Q", "802.3")


def run_criterion(profile, stimulus: Stimulus | None = None) -> str:
    """The error criterion a run of a receiver test is judged by, from the pattern it sends: ``"bit_error_ratio"``,
    ``"fec_symbol_error_ratio"`` or ``"annex_174a"``.

    The profile's ``error_criterion`` is the clause's criterion for its own pattern; ``prbs31q_criterion`` says what a run of
    PRBS31Q (120.5.11.2.2, as 802.3 generates it) is judged by:

    - ``"bit_error_ratio"`` (IEEE Std 802.3ck-2022 163.9.3.5 j), and 120F.3.2.4 i); the jitter tolerance tests 163.9.3.6 and
      120F.3.2.5 follow those procedures): PRBS31Q with bit error ratio testing is permitted in place of scrambled idle with the FEC
      symbol error ratio, so a PRBS31Q run takes the bit error ratio (:func:`judge_error_criterion`); any other run keeps the FEC
      symbol error ratio;
    - ``"same"`` (P802.3dj D3.3 178.9.3.3, 179.9.5.2, 176C.6.4.4, 176D.8.11: the BLER of Annex 174A whichever pattern the procedure
      sends): the clause's criterion;
    - ``"not permitted"`` (IEEE Std 802.3ck-2022 162.9.5.3.5, Table 162-16): a PRBS31Q run stands in for the clause's
      scrambled idle encoded by FEC and is judged by the clause's FEC symbol error ratio (and makes no compliance claim,
      :func:`pattern_overrides`).

    Parameters
    ----------
    profile : Profile or str
        A receiver interference tolerance profile (:mod:`linkelf.profiles.rx_interference`).
    stimulus : Stimulus, optional
        What the run sends; default PRBS31Q as 802.3 generates it (the builders' default).

    Returns
    -------
    str

    Examples
    --------
    >>> run_criterion("802.3ck-2022-163-KR"), run_criterion("802.3ck-2022-163-KR", Stimulus("PRBS13Q", convention="802.3"))
    ('bit_error_ratio', 'fec_symbol_error_ratio')
    >>> run_criterion("802.3ck-2022-162-CR"), run_criterion("P802.3dj-D3.3-178-KR")
    ('fec_symbol_error_ratio', 'annex_174a')
    """
    p = _profile(profile)
    stimulus = Stimulus("PRBS31Q", convention="802.3") if stimulus is None else stimulus
    kind = str(dict(p.value("prbs31q_criterion"))["kind"])
    if kind not in PRBS31Q_CRITERIA:
        raise ProfileConflict(f"{p.name}: a PRBS31Q criterion is one of {PRBS31Q_CRITERIA}, not {kind!r}")
    if kind == "bit_error_ratio" and _is_prbs31q(stimulus):
        return "bit_error_ratio"
    return str(dict(p.value("error_criterion"))["kind"])


def prbs31q_ber_limit(profile) -> float | None:
    """The bit error ratio a PRBS31Q run must stay below where the clause gives PRBS31Q a criterion of its own: the clause's FEC
    symbol error ratio limit divided by the profile's ``fec_divisor`` (IEEE Std 802.3ck-2022 163.9.3.5 j) and 120F.3.2.4 i): divided
    by 10); None where it has none.

    Examples
    --------
    >>> prbs31q_ber_limit("802.3ck-2022-163-KR"), prbs31q_ber_limit("802.3ck-2022-120F-C2C"), prbs31q_ber_limit("802.3ck-2022-162-CR")
    (0.0001, 1e-05, None)
    """
    p = _profile(profile)
    pc = dict(p.value("prbs31q_criterion"))
    if pc["kind"] != "bit_error_ratio":
        return None
    return float(dict(p.value("error_criterion"))["limit"]) / float(pc["fec_divisor"])


def _ber_criterion(p: Profile, decided, sent, confidence, estimate=None, floor=None):
    """A PRBS31Q run where the clause sets its own criterion: the bit error ratio against :func:`prbs31q_ber_limit` (the verdict),
    the FEC symbol error ratio of the same decisions reported beside it (informative), the estimate where it is not a pass."""
    crit, pc = dict(p.value("error_criterion")), dict(p.value("prbs31q_criterion"))
    limit = prbs31q_ber_limit(p)
    bits = E.pam4_bit_errors(decided, sent)
    if bits.size == 0:
        raise ValueError("the run holds no decided bit: give more n_symbols")
    ber = IT.error_ratio_verdict(int(np.count_nonzero(bits)), int(bits.size), limit, confidence=confidence,
                                 dispersion=_floored(bits, _BIT_EVENT_SPAN, E.pam4_bit_errors, floor))
    per = int(crit.get("bits_per_symbol", IT.FEC_SYMBOL_BITS))
    groups = IT.fec_symbol_errors(bits, per)
    fec = (IT.error_ratio_verdict(int(np.count_nonzero(groups)), int(groups.size), float(crit["limit"]), confidence=confidence,
                                  dispersion=_floored(groups, 0, lambda d, s: IT.fec_symbol_errors(E.pam4_bit_errors(d, s), per), floor))
           if groups.size else None)
    src = p.parameters["prbs31q_criterion"].source
    verdict, note = ber.verdict, ""
    if verdict == "fail" and not bool(pc["failure_fails_the_test"]):
        verdict = "not proven"                         # the stricter PRBS31Q requirement failed: the test itself is not failed
        note = "the bit error ratio's limit is exceeded with PRBS31Q, which alone does not fail the test"
    est = None
    if verdict != "pass" and estimate is not None:
        est = dict(estimate() if callable(estimate) else estimate)
    checks = [Check("bit_error_ratio", "max", limit, ber.ratio, limit - ber.ratio, ber.ratio < limit, src, ber.verdict != "not proven")]
    out = {"judged_by": "bit_error_ratio", "bits": ber, "fec_symbols": fec, "estimate": est, "note": note}
    return verdict, checks, out, {"bits": ber.n}, {"bits": ber.n_needed}


def judge_error_criterion(profile, decided, sent, *, stimulus: Stimulus | None = None, pmd: str | None = None,
                          confidence: float | None = None, estimate=None, floor=None):
    """A receiver test run's decided symbols judged by the criterion its pattern takes (:func:`run_criterion`): the one rule of the
    interference, jitter and amplitude tolerance builders.

    - ``"bit_error_ratio"`` (a PRBS31Q run at Clause 163 or Annex 120F; IEEE Std 802.3ck-2022 163.9.3.5 j), 120F.3.2.4 i), and the
      jitter tolerance tests 163.9.3.6 and 120F.3.2.5 by their procedures): the bit errors of the decided PAM4 symbols (Gray
      coded, two bits each) against the FEC symbol error ratio's limit divided by 10 (:func:`prbs31q_ber_limit`), at the run's
      confidence (:func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict`). A proven pass is a pass; a proven
      fail is ``"not proven"``: the text says the PRBS31Q requirement can be more stringent than the scrambled idle test, so failing
      it does not by itself fail the test (the check says the limit is exceeded); a short count is not proven, with
      ``estimate`` (labelled, never a verdict). The FEC symbol error ratio of the same decisions is reported beside it
      (``criterion["fec_symbols"]``), informative: the FEC symbol error ratio is counted on scrambled idle, not on PRBS31Q.
    - ``"fec_symbol_error_ratio"`` (Clause 162's runs, which stand in for scrambled idle encoded by FEC, 162.9.5.3.5; and a run of
      any other pattern at 163 or 120F): the errored 10-bit groups of the decided bits against the clause's limit (93C.2 step 10),
      the bit error ratio beside it where the profile states the PRBS31Q alternative.
    - ``"annex_174a"`` (178, 179, 176C, 176D, whichever pattern): :func:`~linkelf.core.analysis.error_ratio.error_ratio_report`
      with the clause's methods, a pass by any of them.

    Parameters
    ----------
    profile : Profile or str
        A receiver interference tolerance profile.
    decided, sent : array of int
        The decided and sent PAM4 symbols (0 to 3), aligned.
    stimulus : Stimulus, optional
        What the run sent (default PRBS31Q as 802.3 generates it).
    pmd : str, optional
        Annex 174A: the PMD whose p sets the mask (default the profile's first).
    confidence : float, optional
        Default the profile's.
    estimate : callable or mapping, optional
        The bit error ratio criterion's estimate where the verdict is not a pass: a mapping, or a function of nothing giving one
        (the builders give the decision variable's, :func:`decision_estimate`).
    floor : PropagationFloor, optional
        The link's own dispersion for a count of few error events (:class:`~linkelf.engines.timedomain.error_propagation.PropagationFloor`), taken in the criterion's unit (the bit, the FEC
        symbol). Default none. Annex 174A takes none: its trial is the test block, which holds whole bursts.

    Returns
    -------
    tuple
        ``(verdict, checks, criterion, held, needed)``: the verdict (``"pass"``, ``"fail"``, ``"not proven"``), the criterion's
        :class:`~linkelf.engines.timedomain.objective.Check`, its details (``judged_by`` and the counts; for the bit error ratio
        also ``fec_symbols``, ``estimate`` and ``note``), what the run held and what a proven pass needs (``"bits"``,
        ``"fec_symbols"`` or ``"test_blocks"``).

    Raises
    ------
    ValueError
        A run whose decisions hold no whole FEC symbol, bit or test block.
    """
    p = _profile(profile)
    conf = float(p.value("confidence")) if confidence is None else float(confidence)
    kind = run_criterion(p, stimulus)
    if kind == "annex_174a":
        return _annex_174a(p, decided, sent, pmd, conf)
    if kind == "bit_error_ratio":
        return _ber_criterion(p, decided, sent, conf, estimate, floor)
    return _fec_criterion(p, decided, sent, conf, floor)


def symbols_needed(profile, stimulus: Stimulus | None = None, *, confidence: float | None = None, floor=None) -> int | None:
    """The PAM4 symbols an error-free run must count to prove a pass of the criterion its pattern takes (:func:`run_criterion`):
    the bit error ratio's bits over two, or the FEC symbols times five (ten bits each); None for Annex 174A (a proven
    pass is out of reach). ``floor``: the link's dispersion (:func:`judge_error_criterion`), which scales them.

    Examples
    --------
    >>> symbols_needed("802.3ck-2022-163-KR"), symbols_needed("802.3ck-2022-162-CR"), symbols_needed("P802.3dj-D3.3-179-CR")
    (23025, 23015, None)
    """
    p = _profile(profile)
    conf = float(p.value("confidence")) if confidence is None else float(confidence)
    kind = run_criterion(p, stimulus)
    if kind == "annex_174a":
        return None
    if kind == "bit_error_ratio":
        spread = 1.0 if floor is None else floor.of(E.pam4_bit_errors, _BIT_EVENT_SPAN)
        return (error_free_trials(prbs31q_ber_limit(p), conf, spread) + 1) // 2
    crit = dict(p.value("error_criterion"))
    per = int(crit.get("bits_per_symbol", IT.FEC_SYMBOL_BITS))
    spread = 1.0 if floor is None else floor.of(lambda d, s: IT.fec_symbol_errors(E.pam4_bit_errors(d, s), per))
    return error_free_trials(float(crit["limit"]), conf, spread) * per // 2


def decision_estimate(result, conf: ConfiguredLink, sent) -> dict:
    """The estimate of a run's bit error ratio from the deciding block's input, labelled and never a verdict: each sent level's
    slicer input taken as Gaussian (:func:`~linkelf.system.stressed_input.tail_estimate`, the stressed input test's form); a
    receiver whose last block records no slicer input gives ``{"ber": None, "label": "no estimate: ..."}``."""
    from linkelf.system.stressed_input import _slicer_values, tail_estimate     # the stressed input test's estimate

    try:
        x, lv, thr = _slicer_values(result, conf, int(np.size(sent)))
        return tail_estimate(x, sent, lv, thr)
    except (KeyError, ValueError, AttributeError, TypeError) as e:
        return {"ber": None, "ser": None, "label": f"no estimate: {e}"}


def pattern_overrides(profile: Profile, stimulus: Stimulus, *, pattern: str = "pattern", run_pattern: str = "run_pattern") -> tuple[str, ...]:
    """What a receiver test's run says of the pattern it sent, as overrides of its provenance: the receiver test builders'
    shared rule (interference tolerance, and jitter and amplitude tolerance,
    :mod:`linkelf.system.rx_jitter_tolerance` and :mod:`linkelf.system.rx_amplitude_tolerance`).

    ``profile`` holds the clause's test pattern (the parameter ``pattern``) and the pattern a run sends for it (``run_pattern``),
    each with its source:

    - a stimulus that is not the run pattern as 802.3 generates it: ``"pattern X in place of the profile's Y: no compliance
      claim"``;
    - the run pattern where the clause names one other pattern (not a list joined by "or"): ``"pattern Y in place of the clause's
      Z (source)"``, the run pattern's source saying either that the clause permits it (IEEE Std 802.3ck-2022 163.9.3.5 j) and
      120F.3.2.4 i): PRBS31Q with bit error ratio testing) or that the run makes no compliance claim on the pattern (where the
      clause's pattern is scrambled idle, IEEE Std 802.3-2022 119.2.4.9, which is not generated, and no alternative is permitted:
      IEEE Std 802.3ck-2022 162.9.5.3, Table 162-16, and the tests that follow it);
    - nothing where the run sends the clause's pattern or one of those it allows.

    The run's own verdict and values are not changed; :mod:`linkelf.system.compliance` reads a result whose overrides say "no
    compliance claim" as its rows not proven, never a pass or a fail.

    Parameters
    ----------
    profile : Profile
        A receiver test profile holding the two parameters.
    stimulus : Stimulus
        What the run sent.
    pattern, run_pattern : str, optional
        The names of the two parameters (default the interference tolerance profiles'; the jitter and amplitude tolerance profiles
        hold ``jtol_pattern`` and ``jtol_run_pattern``, ``amplitude_pattern`` and ``amplitude_run_pattern``).

    Returns
    -------
    tuple of str
        Empty, or one override.

    Examples
    --------
    >>> s = Stimulus("PRBS31Q", convention="802.3")
    >>> pattern_overrides(rx_interference_profile("P802.3dj-D3.3-179-CR"), s)
    ()
    >>> "no compliance claim" in pattern_overrides(rx_interference_profile("802.3ck-2022-162-CR"), s)[0]
    True
    >>> "no compliance claim" in pattern_overrides(rx_interference_profile("802.3ck-2022-163-KR"), s)[0]
    False
    >>> pattern_overrides(rx_interference_profile("P802.3dj-D3.3-179-CR"), Stimulus("PRBS13Q", convention="802.3"))
    ("pattern PRBS13Q in place of the profile's PRBS31Q: no compliance claim",)
    """
    run = str(profile.value(run_pattern))
    clause = str(profile.value(pattern))
    if (stimulus.pattern.upper(), stimulus.convention) != (run.upper(), "802.3"):
        return (f"pattern {stimulus.pattern} in place of the profile's {run}: no compliance claim",)
    if clause.upper() != run.upper() and re.search(r"\bor\b", clause) is None:
        return (f"pattern {run} in place of the clause's {clause} ({profile.parameters[run_pattern].source})",)
    return ()


@runs_already_tracked                     # a clause's stress, already tracked
def run_interference_tolerance(calibration: NoiseCalibration, *, receiver: Link | None = None, transmitter: PamTransmitter | None = None,
                               training=None, precoding: bool = False, stimulus: Stimulus | None = None, n_symbols: int = 200_000,
                               seed: int = 0, engine=None, profiles=(), pmd: str | None = None,
                               confidence: float | None = None) -> InterferenceToleranceRun:
    """A receiver's interference tolerance test, through the time-domain engine (93C.2 steps 1, 2, 8 and 9 and the clause's
    criterion).

    Parameters
    ----------
    calibration : NoiseCalibration
        :func:`calibrate_noise`: the test channel, the noise and the COM link of the test system.
    receiver : Link, optional
        The receiver under test, its blocks from the CTLE on (:func:`tolerance_link`); default the reference receiver at COM's settings.
    transmitter : PamTransmitter, optional
        The test transmitter; default the COM link's with the measured SNR_TX, A_DD and sigma_RJ.
    training : mapping, Optimizer or callable, optional
        Step 2, on the link with no noise: the transmitter's settings the receiver asks for (``{"tx.ffe_taps": ...}``), an optimizer
        run on it (by the bit error ratio), or a function of the configured link giving them. None: the taps COM chose.
    precoding : bool, default False
        True: the test transmitter precodes and the receiver decodes after its decision, on both the training link and the test link
        (IEEE Std 802.3-2022 135.5.7.2; :func:`~linkelf.system.stressed_rx.with_precoding`), as the draft's receiver may ask through
        the start-up protocol (178.9.3.4.3 b), 179.9.5.3.5). Only where the profile's ``precoding`` says the receiver requests it.
    stimulus : Stimulus, optional
        Default PRBS31Q, as 802.3 generates it. Its pattern sets the criterion (:func:`run_criterion`): at Clause 163 and Annex
        120F PRBS31Q takes the bit error ratio of 163.9.3.5 j) and 120F.3.2.4 i), any other the FEC symbol error ratio.
    n_symbols : int, default 200,000
    seed : int, default 0
    engine : TimeDomainEngine, optional
    profiles : sequence of Profile, optional
        Design profiles to configure both links with (the receiver's levels, its noise).
    pmd : str, optional
        Clauses 178 and 179: the PMD whose p sets the mask (default the profile's first, p = 1).
    confidence : float, optional
        Default the profile's.

    Returns
    -------
    InterferenceToleranceRun

    Raises
    ------
    ProfileConflict
        ``precoding=True`` for a clause whose test names no precoding (Clauses 162 and 163).
    ValueError
        A run whose decisions hold no whole FEC symbol or test block.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    p = _profile(calibration.profile)
    if precoding and str(p.value("precoding")) != "requested by the receiver":
        raise ProfileConflict(f"{p.name}: its interference tolerance test names no precoding ({p.parameters['precoding'].source})")
    engine = TimeDomainEngine() if engine is None else engine
    conf_level = float(p.value("confidence")) if confidence is None else float(confidence)
    stimulus = Stimulus("PRBS31Q", convention="802.3") if stimulus is None else stimulus
    quiet_link = tolerance_link(calibration, receiver=receiver, transmitter=transmitter, noise=False)
    noisy = tolerance_link(calibration, receiver=receiver, transmitter=transmitter, noise=True)
    if precoding:
        quiet_link, noisy = with_precoding(quiet_link, True), with_precoding(noisy, True)
    quiet = configure(quiet_link, *profiles)
    trained = _train(training, quiet, stimulus, n_symbols, seed, engine)
    if trained:
        noisy = noisy.with_settings(trained)
    conf = configure(noisy, *profiles)
    res = engine.run(conf, stimulus, int(n_symbols), seed=seed)
    v = res.values
    if "decisions" not in v:
        raise ValueError("the run made no decisions: the receiver's last block decides")
    dec_start, dec = v["decisions"]
    sym, delay, first = np.asarray(v["symbols"]), int(v["delay_ui"]), int(v["counted_from_ui"])
    last = min(sym.size, dec_start + np.size(dec) - delay)
    decided = np.asarray(dec)[first + delay - dec_start: last + delay - dec_start]
    sent = sym[first:last]
    verdict, crit_checks, criterion, held, needed = judge_error_criterion(       # the criterion the pattern takes
        p, decided, sent, stimulus=stimulus, pmd=pmd, confidence=conf_level, estimate=lambda: decision_estimate(res, conf, sent),
        floor=PropagationFloor(conf, stimulus, engine=engine, mode="open_loop", seed=seed))
    ch = calibration.channel
    checks = [Check("test_channel_il_db", "range", ch.case.il_max_db if ch.case.il_max_db is not None else ch.case.il_min_db, ch.il_db,
                    ch.check.margin_db, ch.check.passed, p.parameters["tests"].source)]
    f = np.linspace(0.0, calibration.f_baud_hz / 2, 2049)
    nsd = noise_constraint(p, f, noise_density(calibration, f))
    if nsd is not None:                                # a clause with no constraint on the density judges none (176D.8.12.3)
        checks.append(Check("noise_nsd_db", "template", 0.0, nsd.margin_db, nsd.margin_db, nsd.passed,
                            p.parameters["nsd_constraint"].source))
    checks += list(calibration.checks) + crit_checks
    if (any(not c.passed for c in calibration.checks) or (nsd is not None and not nsd.passed)) and verdict == "pass":
        verdict = "not proven"                         # a pass needs the test's own conditions met
    overrides = pattern_overrides(p, stimulus)
    values = {"verdict": verdict, "checks": tuple(checks), "criterion": criterion, "held": held, "needed": needed, "trained": trained,
              "counted_symbols": int(sent.size),
              "sigma_v": calibration.sigma_v, "noise_nsd": nsd, "ser": float(v.get("ser", float("nan"))),
              "ber": float(v.get("ber", float("nan"))), "n_symbols": int(n_symbols), "pattern": stimulus.pattern, "precoding": bool(precoding),
              "seconds": float(v.get("seconds", float("nan")))}
    values["calibration"] = calibration                # read-only: the case and the COM run the noise was set by
    methods = (("measurement", "rx_interference"), ("noise_calibration", str(p.value("noise_calibration"))),
               ("noise_point", calibration.noise_point),
               ("precoding", "on: 1/(1+D) mod 4 at both ends (135.5.7.2)" if precoding else "off"))
    prov = dataclasses.replace(res.provenance, profiles=(p.name,) + tuple(x.name for x in profiles),
                               warnings=tuple(calibration.warnings) + tuple(res.provenance.warnings),
                               overrides=res.provenance.overrides + overrides, methods=res.provenance.methods + methods)
    return InterferenceToleranceRun(values=values, budget={}, provenance=prov, links={"training": quiet, "test": conf})
