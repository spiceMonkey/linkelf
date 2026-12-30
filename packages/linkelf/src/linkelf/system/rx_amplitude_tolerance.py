"""Receiver amplitude tolerance as a system measurement: the clause's test channel, the test transmitter set to the clause's
amplitude (measured back at its test point), and the receiver under test run on the time-domain engine and judged by the
clause's error criterion (IEEE Std 802.3ck-2022 162.9.5.2; P802.3dj D3.3 178.9.3.6 and 179.9.5.5, an unapproved draft).

A builder of the system catalog, beside :func:`~linkelf.system.rx_interference.run_interference_tolerance` and
:func:`~linkelf.system.rx_jitter_tolerance.run_jitter_tolerance`, from a profile of :mod:`linkelf.profiles.rx_jitter_amplitude`
(its interference tolerance profile gives the COM table and its exceptions, the Test L channel and the error criterion):

1. **The channel** (:func:`amplitude_channel`):

   - Clause 162 (``"minimum_loss_cable_assembly"``): a compliant cable assembly with the minimum insertion loss of 162.11.2.
     :func:`minimum_loss_channel` builds the PCB trace model of 162.11.7.1 (Table 162-21, as the interference tolerance test
     channels are built) at the shortest length that meets every minimum of the clause's limits (Table 162-18's 11 dB at 26.56 GHz
     and Equation (162-19) at every frequency; :func:`~linkelf.system.electrical_checks.run_insertion_loss_check` with
     :mod:`linkelf.profiles.electrical_limits`). A channel given is judged so: compliant, and its loss at 26.56 GHz within the
     profile's ``within_db`` of the least compliant loss there.
   - Clauses 178 and 179 (``"interference_test"``): the interference tolerance test's Test L channel
     (:func:`~linkelf.system.rx_interference.tolerance_channel`), refused outside its range.

2. **The amplitude** (:func:`set_amplitude`): the test transmitter (:func:`~linkelf.system.rx_jitter_tolerance.pattern_generator`:
   the COM table's levels, H_t of the measured T_r, at preset 1) is measured at its test point through the test system's
   Bessel-Thomson response and scaled to the level (the transmitter is linear in its amplitude), then measured back:

   - Clause 162: the waveform's peak-to-peak on PRBS13Q at preset 1, its noise and jitter off (:func:`tx_peak_to_peak`; Table 162-11
     footnote b points to 93.8.1.3, which LinkElf does not cover), 1200 mV at TP2 (Table 162-15);
   - Clauses 178 and 179: the steady-state voltage v_f by 179.9.4.2.2 (:func:`tx_steady_state`: the linear fit at preset 1 with
     N_v = 400, :func:`~linkelf.system.tx_characterization.run_tx_characterization`), at least 0.5 V to be tolerated
     (Tables 178-9 and 179-12); the pattern generator's peak-to-peak is checked against the clause's maximum (1 V, Tables 178-6 and
     179-7).

3. **The test system** (:func:`setup_amplitude_tolerance`): COM on the channel with the transmitter at that amplitude and no noise
   (the interference tolerance test's COM table and exceptions, :func:`~linkelf.system.rx_jitter_tolerance.margin_with_no_noise`),
   which gives the reference receiver's settings and the time-domain link.

4. **The test** (:func:`run_amplitude_tolerance`): the transmitter at the amplitude, the channel, no noise (a reading for 178:
   below), and the receiver under test (given, or the COM reference receiver at its settings), judged by the clause's criterion
   (the FEC symbol error ratio for 162, Annex 174A for 178 and 179). A short run proves a fail, never a pass. For 178
   and 179 a proven pass of Annex 174A's BLER needs about 5e11 test blocks: a run proves a fail or is not proven. A
   setup whose own checks are not met (the level measured back, the channel, the pattern generator's peak-to-peak) gives no verdict
   either way: ``"not proven"``.

5. **The search** (:func:`search_amplitude_tolerance`, Clauses 178 and 179 only, whose tolerance is the largest v_f the receiver
   tolerates): the lowest v_f proven failing and the highest not proven failing, by bisection
   (:func:`~linkelf.core.analysis.sensitivity.search_lowest_level` on the negated level, goal ``"not_failing"``). Only a fail is
   provable: the result says so, and the requirement's verdict is ``"fail"`` when a v_f at or below the clause's 0.5 V is proven
   failing, ``"not proven"`` otherwise.

**The noise of 178.9.3.6.** The subclause names the Test L test channel of Table 178-12 and says nothing of its noise source.
Built: no broadband noise, the reading the text's structure supports: 178.9.3.4.1 sets the test channel and the channel noise
source apart, and the sibling 179.9.5.5 names its test channel's own subclause (179.9.5.3.2), which holds no noise. The other
reading, Test L's noise as calibrated by 178.9.3.4.2, is the option ``noise=`` (a
:class:`~linkelf.system.rx_interference.NoiseCalibration` of Test L), recorded beside.

Precoding: the draft's receivers may ask for it through the ILT function (178.9.3.6, 179.9.5.5); Clause 162 names none, so it is
refused there.

**The pattern**. 162.9.5.2 names no test pattern; its FEC symbol error ratio is counted on an FEC-encoded signal (the FEC
sublayer's counters of 162.9.5.3.5) and the clause permits no alternative, so it is read as Table 162-16's scrambled idle encoded by
FEC (IEEE Std 802.3-2022 119.2.4.9), which is not generated: a run sends PRBS31Q and its provenance's overrides say so, naming the
clause's pattern and 119.2.4.9, with "no compliance claim" (:func:`~linkelf.system.rx_interference.pattern_overrides`, the
interference tolerance builder's rule). Its verdict and values are the run's own; :mod:`linkelf.system.compliance` reads its row
``not proven``. The draft's tests measure the BLER by 174A.9 (PRBS31 or PRBS31Q in the PMA) or 174A.11 (178.9.3.6, 179.9.5.5,
176C.6.4.7, 176D.8.14), so their PRBS31Q runs carry no such override.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Callable, Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.network import Network
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import interference_tolerance as IT
from linkelf.core.analysis.channel_fom import loss_db_at
from linkelf.core.analysis.loss_fits import loss_limit_db
from linkelf.core.analysis.sensitivity import LevelSearch, search_lowest_level
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Optimizer, Result
from linkelf.engines.timedomain.objective import Check
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.electrical_limits import insertion_loss_limits
from linkelf.profiles.rx_interference import ToleranceCase, tolerance_case
from linkelf.profiles.rx_jitter_amplitude import amplitude_volts, rx_jitter_amplitude_profile
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system import rx_interference as RI
from linkelf.system import rx_jitter_tolerance as JT
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.electrical_checks import InsertionLossCheck, run_insertion_loss_check
from linkelf.system.run import SystemResult
from linkelf.system.stressed_rx import with_precoding
from linkelf.system.tx_characterization import observation_link, preset1_link, run_tx_characterization

__all__ = ["MINIMUM_LOSS_MODELS", "CURVE_MARGIN_DB", "LEVEL_TOLERANCE", "AmplitudeChannel", "AmplitudeSetup", "AmplitudeToleranceRun", "AmplitudeSearch", "minimum_loss_channel", "amplitude_channel",
           "tx_peak_to_peak", "tx_steady_state", "set_amplitude", "setup_amplitude_tolerance", "amplitude_tolerance_link",
           "run_amplitude_tolerance", "search_amplitude_tolerance", "requirement_verdict"]

#: the frequency step of the grid a channel's loss is judged on, Hz
_GRID_STEP_HZ = 10e6


def _profile(profile) -> Profile:
    p = rx_jitter_amplitude_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "amplitude_kind" not in p.parameters:
        raise ProfileConflict("give a receiver jitter and amplitude tolerance profile (linkelf.profiles.rx_jitter_amplitude) or its name")
    return p


def _kind(p: Profile) -> str:
    kind = p.value("amplitude_kind")
    if kind is None:
        raise ProfileConflict(f"{p.name}: the clause has no amplitude tolerance test ({p.parameters['amplitude_kind'].source})")
    return str(kind)


# ------------------------------------------------------------------ the channel

@dataclass(frozen=True)
class AmplitudeChannel:
    """An amplitude tolerance test channel (:func:`amplitude_channel`): ``network`` (a two-port network block), ``il_db`` at
    ``f_hz``, ``check`` (its loss against the range the test takes: the least compliant loss to ``within_db`` above it for 162,
    the Test L range for 178 and 179), ``minimum_db`` (162: the least compliant loss at 26.56 GHz), ``limits`` (162: the
    clause's insertion-loss check, :class:`~linkelf.system.electrical_checks.InsertionLossCheck`), ``case`` (178 and 179: the Test L
    case), ``length_mm`` (a trace model's) and ``source``."""

    network: Network
    il_db: float
    f_hz: float
    check: IT.LossCheck
    minimum_db: float | None = None
    limits: InsertionLossCheck | None = None
    case: ToleranceCase | None = None
    length_mm: float | None = None
    source: str = ""

    @property
    def passed(self) -> bool:
        """The channel is the test's: its loss in range and, for 162, every requirement of the clause's limits met."""
        return bool(self.check.passed and (self.limits is None or self.limits.passed))


def _grid(f_top_hz: float) -> np.ndarray:
    return np.arange(1, int(math.ceil(f_top_hz / _GRID_STEP_HZ)) + 1) * _GRID_STEP_HZ


def _judge_cable(p: Profile, network: Network, length_mm=None, source="given") -> AmplitudeChannel:
    spec = dict(p.value("amplitude_channel"))
    lp = str(spec["limits_profile"])
    limits = {x.name: x for x in insertion_loss_limits(lp)}
    rows = [limits[r] for r in spec["rows"]]
    f26 = float(spec["frequency_ghz"]) * 1e9
    top = max(s.f_hi_ghz for r in rows for s in r.segments) * 1e9 if any(r.segments for r in rows) else f26
    chk = run_insertion_loss_check(network, lp, f_hz=_grid(top))
    il = float(loss_db_at(chk.f_hz, chk.ports.transmission(), f26))
    least = max(float(r.limit_for()) if r.kind == "at_frequency" else float(loss_limit_db([f26 / 1e9], r.segments)[0]) for r in rows)
    within = float(spec["within_db"])
    return AmplitudeChannel(network, il, f26, IT.check_loss(il, least, least + within), least, chk, None, length_mm, source)


#: the minimum-loss channel's models: the clause's minimum curve itself, or the PCB trace model at its shortest compliant length
MINIMUM_LOSS_MODELS = ("curve", "trace")
#: how far above the minimum curve the ``"curve"`` model's loss is, dB (so that rounding never puts it under)
CURVE_MARGIN_DB = 1e-6


def _curve_db(segments, f_ghz) -> np.ndarray:
    """A limit curve's terms (Equation (93A-51)'s four) at every frequency: each piece where it holds, the first piece's terms
    below the curve's range and the last's above it."""
    f = np.asarray(f_ghz, dtype=float)
    out = loss_limit_db(f, segments)

    def terms(seg, x):
        a0, a1, a2, a4 = seg.coeffs
        return a0 + a1 * np.sqrt(x) + a2 * x + a4 * x * x

    lo, hi = f < segments[0].f_lo_ghz, f > segments[-1].f_hi_ghz
    out = np.where(lo, terms(segments[0], f), out)
    return np.where(hi, terms(segments[-1], f), out)


def minimum_loss_channel(profile, *, model: str = "curve", f_max_hz: float = 120e9, name: str = "cable_assembly") -> AmplitudeChannel:
    """Clause 162's minimum-loss cable assembly, judged as a channel given (its loss at 26.56 GHz against the least compliant loss,
    and every requirement of the clause's insertion-loss limits).

    Parameters
    ----------
    profile : Profile or str
    model : {"curve", "trace"}, default "curve"
        ``"curve"``: a cable whose loss is the clause's minimum at every frequency (the profile's ``amplitude_channel`` rows:
        Equation (162-19) from 0.05 GHz to 40 GHz, its pieces' terms carried below and above, :data:`CURVE_MARGIN_DB` over it),
        minimum phase (:func:`~linkelf.core.operators.transforms.minimum_phase_response`), matched (no reflection), on a 10 MHz grid
        from 0 to ``f_max_hz``. ``"trace"``: the PCB trace model of 802.3ck-2022 162.11.7.1 (Table 162-21, no via capacitance;
        :func:`~linkelf.system.tx_characterization.pcb_trace_fixture`) at the shortest length, to 1e-3 mm, that meets every minimum;
        the curve's shape binds at 40 GHz, so its loss at 26.56 GHz is above the least.
    f_max_hz : float, default 120 GHz
        The curve model's top (the statistical engine reads twice the symbol rate).

    Examples
    --------
    >>> ch = minimum_loss_channel("802.3ck-2022-162-CR")
    >>> ch.limits.passed, ch.check.passed, round(ch.minimum_db, 4), round(ch.il_db - ch.minimum_db, 4)
    (True, True, 11.0212, 0.0)
    """
    from linkelf.core.operators.transforms import minimum_phase_response
    from linkelf.core.signal.analog.sparams import S2p
    from linkelf.blocks.network import S2pNetwork
    from linkelf.system.tx_characterization import pcb_trace_fixture

    p = _profile(profile)
    if _kind(p) != "peak_to_peak" or dict(p.value("amplitude_channel"))["kind"] != "minimum_loss_cable_assembly":
        raise ProfileConflict(f"{p.name}: its amplitude tolerance channel is not a minimum-loss cable assembly")
    if model not in MINIMUM_LOSS_MODELS:
        raise ValueError(f"model is one of {MINIMUM_LOSS_MODELS}, not {model!r}")
    if model == "curve":
        spec = dict(p.value("amplitude_channel"))
        curves = [x for x in insertion_loss_limits(str(spec["limits_profile"])) if x.name in spec["rows"] and x.kind == "curve"]
        if len(curves) != 1:
            raise ProfileConflict(f"{p.name}: the minimum-loss channel's curve is one row of the clause's limits")
        f = np.arange(int(round(float(f_max_hz) / _GRID_STEP_HZ)) + 1) * _GRID_STEP_HZ
        il = _curve_db(curves[0].segments, f / 1e9) + CURVE_MARGIN_DB
        h = minimum_phase_response(f, 10.0 ** (-il / 20.0))
        zero = np.zeros(f.size, dtype=complex)
        net = S2pNetwork(name, f, S2p(zero, h, h, zero))
        return _judge_cable(p, net, None, f"a matched minimum-phase cable whose loss is {curves[0].source}, "
                                          f"{CURVE_MARGIN_DB:g} dB over it")

    def meets(z):
        ch = _judge_cable(p, pcb_trace_fixture(RI.PCB_MODEL_PROFILE, z, c0_f=0.0, c1_f=0.0, name=name), z)
        return all(r.passed for r in ch.limits.rows if r.limit.bound == "min")

    lo, hi = 0.0, 100.0
    while not meets(hi):
        lo, hi = hi, 2 * hi
        if hi > 1e5:
            raise ValueError("no trace length meets the clause's minimum insertion loss")
    while hi - lo > 1e-3:
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if meets(mid) else (mid, hi)
    net = pcb_trace_fixture(RI.PCB_MODEL_PROFILE, hi, c0_f=0.0, c1_f=0.0, name=name)
    return _judge_cable(p, net, hi, "the PCB trace model of IEEE Std 802.3ck-2022 162.11.7.1 (Table 162-21) with no via capacitance, "
                                    "at the shortest length meeting the minimum insertion loss of 162.11.2")


def amplitude_channel(profile, cls=None, *, network: Network | None = None, length_mm=None, target_db=None) -> AmplitudeChannel:
    """The clause's amplitude tolerance test channel: Clause 162's minimum-loss cable assembly (:func:`minimum_loss_channel`, or
    ``network`` judged against it), or the draft's Test L channel (``network``, ``length_mm`` or ``target_db`` as
    :func:`~linkelf.system.rx_interference.tolerance_channel`; ``cls``, the receiver or host class).

    Raises
    ------
    ProfileConflict
        A clause with no amplitude tolerance test.
    ValueError
        As :func:`~linkelf.system.rx_interference.tolerance_channel`.

    Examples
    --------
    >>> ch = amplitude_channel("P802.3dj-D3.3-179-CR", "HL")
    >>> ch.case.label, round(ch.il_db, 6), ch.passed
    ('Test L, class HL', 16.0, True)
    """
    p = _profile(profile)
    _kind(p)
    spec = dict(p.value("amplitude_channel"))
    if spec["kind"] == "minimum_loss_cable_assembly":
        if length_mm is not None or target_db is not None:
            raise ValueError(f"{p.name}: the channel is the minimum-loss cable assembly: give a network or none")
        return minimum_loss_channel(p) if network is None else _judge_cable(p, network, getattr(network, "length_mm", None))
    ip = JT.interference_profile(p)
    ch = RI.tolerance_channel(ip, tolerance_case(ip, str(spec["test"]), cls), network=network, length_mm=length_mm, target_db=target_db)
    return AmplitudeChannel(ch.network, ch.il_db, ch.case.frequency_hz, ch.check, None, None, ch.case, ch.length_mm, ch.source)


# ------------------------------------------------------------------ the amplitude

@runs_already_tracked                     # a clause's stress, already tracked
def _observed(p: Profile, tx: PamTransmitter, pattern_reps: int, seed: int, engine) -> tuple:
    ip = JT.interference_profile(p)
    tp = tx_characterization_profile(str(ip.value("tx_characterization_profile")))
    link = observation_link(Link.chain(tx), tp)
    stim = Stimulus("PRBS13Q", convention="802.3")
    period = pattern_period(stim)
    res = engine.run(configure(link), stim, (pattern_reps + 2) * period, seed=seed)
    y = np.asarray(res.values["outputs"][link.through[-1]][1], dtype=float)
    sym = np.asarray(res.values["symbols"])[:period]
    m = y.size // np.asarray(res.values["symbols"]).size
    return y[-pattern_reps * period * m:], m, sym


def tx_peak_to_peak(profile, transmitter: PamTransmitter, *, seed: int = 0, engine=None) -> float:
    """The transmitter's differential peak-to-peak output (V) as Clause 162's amplitude tolerance takes it: PRBS13Q at preset 1, the
    transmitter's noise and jitter off, through the test system's Bessel-Thomson response (the clause's ``observation_bw_ghz``),
    the largest sample less the smallest over two repetitions after one to settle (Table 162-11 footnote b: 93.8.1.3's method on
    PRBS13Q; 93.8.1.3 is not covered by LinkElf).
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    tx = dataclasses.replace(transmitter.quiet(), ffe_taps=(1.0,)) if transmitter.ffe is None else transmitter.quiet()
    y, _, _ = _observed(p, tx, 2, seed, engine)
    return float(np.max(y) - np.min(y))


def tx_steady_state(profile, transmitter: PamTransmitter, *, seed: int = 0, engine=None) -> float:
    """The transmitter's steady-state voltage v_f (V) by 179.9.4.2.2: the linear fit at PRESET 1 with N_v = 400
    (:func:`~linkelf.system.tx_characterization.run_tx_characterization` with the clause's transmitter characterization profile),
    through the test system's Bessel-Thomson response.
    """
    p = _profile(profile)
    ip = JT.interference_profile(p)
    tp = tx_characterization_profile(str(ip.value("tx_characterization_profile")))
    link = preset1_link(Link.chain(transmitter), tp) if np.asarray(transmitter.ffe_taps).size > 1 else Link.chain(transmitter)
    run = run_tx_characterization(link, tp, seed=seed, engine=engine)
    return float(run.values["characterization"].quantities["vf_v"])


def _measure(p: Profile, tx: PamTransmitter, seed, engine) -> float:
    return tx_peak_to_peak(p, tx, seed=seed, engine=engine) if _kind(p) == "peak_to_peak" else tx_steady_state(p, tx, seed=seed,
                                                                                                                   engine=engine)


def set_amplitude(profile, transmitter: PamTransmitter, level_v: float | None = None, *, seed: int = 0, engine=None) -> tuple:
    """The transmitter's amplitude A_v that puts the clause's quantity at ``level_v`` (default the clause's,
    :func:`~linkelf.profiles.rx_jitter_amplitude.amplitude_volts`): measured once (:func:`tx_peak_to_peak` or
    :func:`tx_steady_state`), scaled (the transmitter is linear in A_v), and measured back.

    Returns
    -------
    tuple
        ``(transmitter, measured_v)``: the transmitter at that A_v and its quantity measured back.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    target = amplitude_volts(p) if level_v is None else float(level_v)
    if not target > 0:
        raise ValueError("the level is a positive voltage")
    first = _measure(p, transmitter, seed, engine)
    tx = dataclasses.replace(transmitter, amplitude_v=float(transmitter.amplitude_v) * target / first)
    return tx, _measure(p, tx, seed, engine)


@dataclass(frozen=True)
class AmplitudeSetup:
    """What :func:`setup_amplitude_tolerance` found.

    Attributes
    ----------
    profile : str
    kind : str
        ``"peak_to_peak"`` or ``"steady_state"``.
    level_v : float
        The level asked; ``measured_v`` the transmitter's measured back; ``amplitude_v`` its A_v; ``peak_to_peak_v`` its
        peak-to-peak at preset 1.
    channel : AmplitudeChannel
    tx : TxSheetValues
        The test transmitter's numbers in COM.
    margin_db : tuple of float
        COM per package case on the test system, no noise (the reference receiver's settings come from it).
    checks : tuple of Check
        The channel, the level measured back, the pattern generator's peak-to-peak limit (178, 179).
    result : SystemResult
    noise : NoiseCalibration or None
        178's other reading: Test L's calibrated noise added (None: none, the reading built).
    values : mapping
    warnings : tuple of str
    """

    profile: str
    kind: str
    level_v: float
    measured_v: float
    amplitude_v: float
    peak_to_peak_v: float
    channel: AmplitudeChannel
    tx: RI.TxSheetValues
    margin_db: tuple
    checks: tuple
    result: SystemResult
    noise: RI.NoiseCalibration | None
    values: Mapping[str, object]
    warnings: tuple = ()

    @property
    def passed(self) -> bool:
        return all(c.passed for c in self.checks)


#: how close the measured-back level is to the one asked, relative (the scaling is exact for a linear transmitter)
LEVEL_TOLERANCE = 1e-3


def setup_amplitude_tolerance(profile, channel: AmplitudeChannel, tx: RI.TxSheetValues, table: Profile, *, level_v: float | None = None,
                              cls=None, search: Optimizer | Callable | None = None, sheet_values=None, noise: RI.NoiseCalibration | None = None,
                              workers: int = 1, seed: int = 0, engine=None) -> AmplitudeSetup:
    """The amplitude tolerance test system: the transmitter set to the level and measured back, COM on the channel at that amplitude
    with no noise (the reference receiver's settings and the time-domain link).

    Parameters
    ----------
    profile : Profile or str
        A receiver jitter and amplitude tolerance profile with an amplitude tolerance test.
    channel : AmplitudeChannel
        :func:`amplitude_channel`; refused when it is not the test's.
    tx : TxSheetValues
        The test transmitter's numbers in COM (:func:`~linkelf.system.rx_interference.tx_sheet_values`).
    table : Profile
        The clause's COM table (:func:`~linkelf.system.rx_interference.sheet_table`).
    level_v : float, optional
        Default the clause's (1.2 V peak to peak, or v_f 0.5 V).
    cls, search, sheet_values, workers
        As :func:`~linkelf.system.rx_jitter_tolerance.margin_with_no_noise`.
    noise : NoiseCalibration, optional
        178's other reading of 178.9.3.6: Test L's noise as :func:`~linkelf.system.rx_interference.calibrate_noise` found it,
        added in the test. Refused where the clause's text puts no noise in the test channel's subclause (162, 179).

    Raises
    ------
    ProfileConflict
        A clause with no amplitude tolerance test; noise where the clause has none.
    ValueError
        A channel that is not the test's.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    kind = _kind(p)
    if not channel.passed:
        raise ValueError(f"{p.name}: the channel is not the amplitude tolerance test's: its loss {channel.il_db:.3f} dB at "
                         f"{channel.f_hz / 1e9:g} GHz against {channel.check.low_db} to {channel.check.high_db} dB"
                         + ("" if channel.limits is None or channel.limits.passed else ", and it does not meet the clause's limits"))
    if noise is not None:
        if p.value("amplitude_noise_reading") is None:
            raise ProfileConflict(f"{p.name}: the clause's amplitude tolerance test adds no noise ({p.parameters['amplitude_noise'].source})")
        want = str(dict(p.value("amplitude_channel"))["test"])
        if noise.profile != JT.interference_profile(p).name or noise.case.test != want:
            raise ValueError(f"{p.name}: the other reading adds {want}'s calibrated noise, not {noise.case.label}'s of {noise.profile}")
    engine = TimeDomainEngine() if engine is None else engine
    gen = JT.pattern_generator(table, tx)
    target = amplitude_volts(p) if level_v is None else float(level_v)
    stx, measured = set_amplitude(p, gen, target, seed=seed, engine=engine)
    pp = measured if kind == "peak_to_peak" else tx_peak_to_peak(p, stx, seed=seed, engine=engine)
    checks = [Check("level_v", "target", target, measured, LEVEL_TOLERANCE * target - abs(measured - target),
                    bool(abs(measured - target) <= LEVEL_TOLERANCE * target), p.parameters["amplitude_measurement"].source)]
    ch = channel.check
    checks.append(Check("channel_il_db", "range", ch.high_db if ch.high_db is not None else ch.low_db, channel.il_db, ch.margin_db,
                        channel.passed, p.parameters["amplitude_channel"].source))
    if kind == "steady_state":
        top = float(p.value("amplitude_pk_pk_max_v"))
        checks.append(Check("pattern_generator_pk_pk_v", "max", top, pp, top - pp, bool(pp <= top),
                            p.parameters["amplitude_pk_pk_max_v"].source))
    a_v = {k: float(stx.amplitude_v) for k in table.parameters if k == "A_v" or k.endswith("/A_v")}   # the draft's sheets per package
    res, values = JT.margin_with_no_noise(JT.interference_profile(p), channel, tx, table, cls=cls, search=search, workers=workers,
                                       sheet_values={**dict(sheet_values or {}), **a_v})
    held = float(res.link.link.blocks[res.link.link.through[0]].amplitude_v)
    if not math.isclose(held, float(stx.amplitude_v), rel_tol=1e-12):
        raise ValueError(f"{p.name}: the COM link's transmitter holds A_v {held:g} V, not the {stx.amplitude_v:g} V set")
    margin_db = tuple(float(x) for x in res.values["margin_db"])
    return AmplitudeSetup(p.name, kind, target, float(measured), float(stx.amplitude_v), float(pp), channel, tx, margin_db, tuple(checks),
                          res, noise, values, tuple(res.provenance.warnings))


# ------------------------------------------------------------------ the test

def amplitude_tolerance_link(setup: AmplitudeSetup, *, receiver: Link | None = None, transmitter: PamTransmitter | None = None) -> Link:
    """The test link: the COM link of the setup (its worst package case at the settings chosen) with its transmitter at the setup's
    A_v (the COM link's, with the test transmitter's SNR_TX, A_DD and sigma_RJ; or ``transmitter``), the noise where the setup has
    it, and the receiver under test (``receiver``, its blocks after the channel; default the reference receiver at COM's settings).

    Raises
    ------
    LinkError
        A receiver that holds names of the test system's blocks.
    """
    base = setup.result.link.link
    names = list(base.through)
    at = names.index(RI._com_channel(base).name)
    ref = base.blocks[names[0]]
    if transmitter is None:
        t = setup.tx
        tx = dataclasses.replace(ref, amplitude_v=float(setup.amplitude_v), snr_tx_db=float(t.snr_tx_db), jitter_rj_ui=float(t.sigma_rj_ui),
                                 jitter_dd_ui=float(t.a_dd_ui))
    else:
        tx = dataclasses.replace(transmitter, name=ref.name)
    shift = tx.delay_samples - ref.delay_samples
    rx = JT._base_receiver(base) if receiver is None else receiver
    blocks = {n: base.blocks[n] for n in names[: at + 1]}
    blocks[names[0]] = tx
    clash = set(rx.blocks) & (set(blocks) | {RI.NOISE_BLOCK})
    if clash:
        raise LinkError(f"the receiver holds names of the test system's blocks: {sorted(clash)}")
    through = names[: at + 1]
    if setup.noise is not None:
        blocks[RI.NOISE_BLOCK] = RI._adder(setup.noise, setup.noise.result.link.link)
        through.append(RI.NOISE_BLOCK)
    rx = JT._shift_phases(rx, shift)
    blocks.update(rx.blocks)
    return Link(blocks=blocks, through=tuple(through + list(rx.through)), aggressors=[], routes=list(rx.routes), adapters=dict(rx.adapters),
                feeds=dict(rx.feeds), feed_symbols=dict(rx.feed_symbols))


@dataclass(frozen=True)
class AmplitudeToleranceRun(Result):
    """What :func:`run_amplitude_tolerance` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``verdict``
    (``"pass"``, ``"fail"`` or ``"not proven"``), ``only_fail_provable`` (178, 179: Annex 174A's pass is beyond a run), ``level_v``, ``measured_v``, ``checks`` (the setup's and the criterion's), ``criterion``, ``held``, ``needed``,
    ``counted_symbols``, ``ser``, ``ber``, ``n_symbols``, ``precoding``, ``trained``, ``noise`` (whether noise was added),
    ``pattern`` and ``setup`` (the :class:`AmplitudeSetup` given: its channel's case and its COM run, which
    :mod:`linkelf.system.compliance` reads); ``links``: ``"test"``."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)


@runs_already_tracked                     # a clause's stress, already tracked
def run_amplitude_tolerance(setup: AmplitudeSetup, *, receiver: Link | None = None, transmitter: PamTransmitter | None = None,
                            training=None, precoding: bool = False, stimulus: Stimulus | None = None, n_symbols: int | None = None,
                            seed: int = 0, engine=None, profiles=(), pmd: str | None = None, confidence: float | None = None
                            ) -> AmplitudeToleranceRun:
    """A receiver's amplitude tolerance at the setup's level, through the time-domain engine.

    Parameters
    ----------
    setup : AmplitudeSetup
        :func:`setup_amplitude_tolerance`.
    receiver : Link, optional
        The receiver under test, its blocks after the channel; default the reference receiver at COM's settings.
    transmitter, training, stimulus, seed, engine, profiles, pmd, confidence
        As :func:`~linkelf.system.rx_interference.run_interference_tolerance` (training on the test link itself: the clause adds
        no noise). The stimulus defaults to PRBS31Q, the profile's ``amplitude_run_pattern``; where the clause's pattern is one
        PRBS31Q does not stand for (Clause 162), or for any other stimulus, the result's ``provenance.overrides`` say so with "no
        compliance claim" (:func:`~linkelf.system.rx_interference.pattern_overrides`), its verdict and values unchanged.
    precoding : bool, default False
        Precoding at both ends where the clause lets the receiver ask (178, 179).
    n_symbols : int, optional
        Default what a proven pass of the FEC symbol error ratio needs (162), or the floor of Annex 174A's runs (178, 179), with the
        link's delay.

    Raises
    ------
    ProfileConflict
        ``precoding=True`` where the clause names none.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    p = _profile(setup.profile)
    ip = JT.interference_profile(p)
    if precoding and str(p.value("amplitude_precoding")) != "requested by the receiver":
        raise ProfileConflict(f"{p.name}: its amplitude tolerance test names no precoding ({p.parameters['amplitude_precoding'].source})")
    engine = TimeDomainEngine() if engine is None else engine
    stimulus = Stimulus("PRBS31Q", convention="802.3") if stimulus is None else stimulus
    link = amplitude_tolerance_link(setup, receiver=receiver, transmitter=transmitter)
    if precoding:
        link = with_precoding(link, True)
    trained = RI._train(training, configure(link, *profiles), stimulus, 20000, seed, engine) if training is not None else {}
    if trained:
        link = link.with_settings(trained)
    conf = configure(link, *profiles)
    crit = dict(ip.value("error_criterion"))
    mode = "closed_loop" if link.routes else "open_loop"
    floor = PropagationFloor(conf, stimulus, engine=engine, mode=mode, seed=seed)
    if n_symbols is None:
        need = RI.symbols_needed(ip, stimulus, floor=floor)         # what a proven pass of the pattern's criterion counts
        n_symbols = (JT.FLOOR_SYMBOLS if need is None else need) + JT.DELAY_MARGIN_UI
    res = engine.run(conf, stimulus, int(n_symbols), seed=seed, mode=mode)
    decided, sent = JT._decided(res)
    verdict, crit_checks, criterion, held, needed = JT.judge_decisions(ip, decided, sent, pmd=pmd, confidence=confidence,
                                                                       stimulus=stimulus,
                                                                       estimate=lambda: RI.decision_estimate(res, conf, sent), floor=floor)
    checks = list(setup.checks) + list(crit_checks)
    if not setup.passed:
        verdict = "not proven"                         # the level asked, the channel or the generator's limit not met: no verdict
    v = res.values
    values = {"verdict": verdict, "only_fail_provable": crit["kind"] == "annex_174a", "level_v": setup.level_v,
              "measured_v": setup.measured_v, "checks": tuple(checks), "criterion": criterion, "held": dict(held), "needed": dict(needed),
              "counted_symbols": int(sent.size), "ser": float(v.get("ser", float("nan"))), "ber": float(v.get("ber", float("nan"))),
              "n_symbols": int(n_symbols), "precoding": bool(precoding), "trained": trained, "noise": setup.noise is not None,
              "pattern": stimulus.pattern}
    values["setup"] = setup                            # read-only: the test channel, its case and the COM run
    methods = (("measurement", "rx_amplitude_tolerance"), ("amplitude", setup.kind),
               ("noise", "Test L's calibrated noise (the other reading)" if setup.noise is not None else "none"),
               ("precoding", "on: 1/(1+D) mod 4 at both ends (135.5.7.2)" if precoding else "off"))
    overrides = RI.pattern_overrides(p, stimulus, pattern="amplitude_pattern", run_pattern="amplitude_run_pattern")
    prov = dataclasses.replace(res.provenance, profiles=(p.name, ip.name) + tuple(x.name for x in profiles),
                               warnings=tuple(setup.warnings) + tuple(res.provenance.warnings), methods=res.provenance.methods + methods,
                               overrides=tuple(res.provenance.overrides) + overrides)
    return AmplitudeToleranceRun(values=values, budget={}, provenance=prov, links={"test": conf})


# ------------------------------------------------------------------ the search (178, 179)

@dataclass(frozen=True)
class AmplitudeSearch:
    """What :func:`search_amplitude_tolerance` found: ``lowest_fail_v`` (the lowest v_f proven failing; None: none in the
    bracket), ``highest_not_failing_v`` (the highest v_f not proven failing: not a pass), ``requirement_v`` (the
    clause's, 0.5 V), ``verdict`` (``"fail"`` when a v_f at or below the requirement is proven failing, else ``"not proven"``),
    ``only_fail_provable`` (True), ``search`` (the :class:`~linkelf.core.analysis.sensitivity.LevelSearch`, on the negated level) and
    ``runs`` (each level's run, by v_f)."""

    lowest_fail_v: float | None
    highest_not_failing_v: float | None
    requirement_v: float
    verdict: str
    only_fail_provable: bool
    search: LevelSearch
    runs: Mapping[float, AmplitudeToleranceRun]


def search_amplitude_tolerance(profile, channel: AmplitudeChannel, tx: RI.TxSheetValues, table: Profile, *, low_v: float, high_v: float,
                               resolution_v: float = 0.01, receiver: Link | Callable | None = None, cls=None,
                               search: Optimizer | Callable | None = None, sheet_values=None, noise: RI.NoiseCalibration | None = None,
                               max_evaluations: int = 12, run_options: Mapping | None = None, seed: int = 0, engine=None) -> AmplitudeSearch:
    """The largest steady-state voltage the receiver is not proven failing at, and the lowest it is proven failing at, by bisection
    (Clauses 178 and 179: the tolerance is the largest v_f tolerated, 178.9.3.6 and 179.9.5.5).

    Each level is :func:`setup_amplitude_tolerance` and :func:`run_amplitude_tolerance` (``run_options``) with ``receiver`` (a Link,
    or a function of the setup giving one; default the reference receiver at each level's COM settings). The search runs
    :func:`~linkelf.core.analysis.sensitivity.search_lowest_level` on -v_f with goal ``"not_failing"``: ``high_v`` must be proven
    failing and ``low_v`` not; the requirement's level is evaluated first. Only a fail is provable (Annex 174A).

    Raises
    ------
    ProfileConflict
        A clause whose amplitude tolerance is one level, not a search (162).
    ValueError
        As :func:`~linkelf.core.analysis.sensitivity.search_lowest_level` (a bracket with no change of verdict).
    """
    p = _profile(profile)
    if not bool(p.value("amplitude_search")):
        raise ProfileConflict(f"{p.name}: its amplitude tolerance is one level, not a search ({p.parameters['amplitude_search'].source})")
    req = amplitude_volts(p)
    runs = {}

    def evaluate(x):
        vf = -float(x)
        setup = setup_amplitude_tolerance(p, channel, tx, table, level_v=vf, cls=cls, search=search, sheet_values=sheet_values, noise=noise,
                                          seed=seed, engine=engine)
        rx = receiver(setup) if callable(receiver) and not isinstance(receiver, Link) else receiver
        run = run_amplitude_tolerance(setup, receiver=rx, seed=seed, engine=engine, **dict(run_options or {}))
        runs[vf] = run
        return run.values["verdict"], {"symbols": run.values["counted_symbols"]}

    seeds = [-req] if low_v < req < high_v else []
    s = search_lowest_level(evaluate, -float(high_v), -float(low_v), resolution=float(resolution_v), goal="not_failing",
                            seed_levels=seeds, max_evaluations=int(max_evaluations))
    fails = [-pt.level for pt in s.points if pt.verdict == "fail"]
    lowest_fail = min(fails) if fails else None
    not_failing = [-pt.level for pt in s.points if pt.verdict != "fail"]
    highest_nf = max(not_failing) if not_failing else None
    return AmplitudeSearch(lowest_fail, highest_nf, req, requirement_verdict(lowest_fail, req), True, s, runs)


def requirement_verdict(lowest_fail_v, requirement_v) -> str:
    """The amplitude tolerance requirement's verdict from a search: ``"fail"`` when a level at or below the requirement is proven
    failing (the receiver's tolerance is below it), else ``"not proven"`` (a pass of Annex 174A is beyond a run;
    a fail above the requirement says nothing of it).

    Examples
    --------
    >>> requirement_verdict(0.45, 0.5), requirement_verdict(0.5, 0.5), requirement_verdict(0.55, 0.5), requirement_verdict(None, 0.5)
    ('fail', 'fail', 'not proven', 'not proven')
    """
    return "fail" if lowest_fail_v is not None and float(lowest_fail_v) <= float(requirement_v) else "not proven"
