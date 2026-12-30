"""The 100 Gb/s per lane chip-to-module requirements that waited for Annex 120E and 86A.5.3.2 (IEEE Std 802.3ck-2022 Annex 120G): the output transition time, the differential termination mismatch and the input voltage
tolerance, as builders of the system catalog beside :func:`~linkelf.system.eye_opening.run_eye_opening` and
:func:`~linkelf.system.stressed_input.run_stressed_input`.

- **The output transition time** (:func:`run_transition_time`; 120G.3.1.4, Tables 120G-1 and 120G-3): a host's or module's output
  run through the time-domain engine on PRBS13Q, captured at its test point, observed through 120G.3.1.4's fourth-order
  Bessel-Thomson response of 40 GHz (applied to the capture as one period) and timed by 802.3-2022 120E.3.1.5
  (:func:`~linkelf.core.analysis.transition_time.pam4_transition_times`): the rise of symbols 1820 to 1825 and the fall of 2086 to
  2091, 20 % to 80 % of the levels in the windows about each edge. The faster of the two must be at least the table's: the host's
  10 ps when it requests short mode and 15 ps when it requests long mode (Table 120G-1, footnote b), the module's 8.5 ps in either
  output mode. No existing measurement does this: the optical transition time of 121.8.7 and 180.9.12
  (:func:`~linkelf.core.analysis.optical.signal_checks.transition_time`) times other sequences against OMA levels, and Annex 163A's
  (:func:`~linkelf.core.analysis.fixture_differences.transition_time`) a step response against v_f.
- **The termination mismatch** (:func:`check_termination_mismatch`; 120G.3.1.3, by 802.3-2022 86A.5.3.2, which 120E.3.1.4 names
  too): a declared property of the port, judged from what can be known: the port's low-frequency impedances to common, Z_p and Z_n
  (Equation (86A-10)), with the series impedance Z_s of Figure 86A-6 where it is given (Equation (86A-11) from the figure's circuit,
  which agrees: Z_s divides out, :mod:`linkelf.core.analysis.termination_mismatch`), or the mismatch measured by 86A.5.3.2. The
  engines model a port as balanced, so a link's blocks never answer it; nothing declared is ``"not run"``, never a pass.
- **The input voltage tolerance** (:func:`run_voltage_tolerance`; 120G.3.3, 120G.3.4, Tables 120G-7 and 120G-9): neither Annex 120G
  nor Annex 120E states a procedure; the signal levels are those of 120E.3.1.2 (by 120G.5.1). Read by the nearest stated procedure,
  the receiver amplitude tolerance of 802.3ck-2022 162.9.5.2: a signal at the tolerance, the receiver's BER met. The signal
  (:func:`voltage_tolerance_signal`) is the stressed input's pattern generator with no equalization (120G.3.3.5.1), its edge by
  120G.3.1.4 and its initial random jitter (Table 120F-1's J_RMS), no sinusoid and no crosstalk, straight to the calibration point
  (the host's TP4; the module's TP1a, as in the low-loss case), its amplitude set so that the record's peak-to-peak on PRBS13Q
  through the 40 GHz response is the tolerance (within the profile's 0.5 %, measured back). The test sends PRBS31Q into the
  receiver under test at the nominal rate and judges 120G.1.1's BER by the Clopper-Pearson interval at the profile's confidence
  (widened by the run's own dispersion where its errors come in bursts):
  a short count is ``"not proven"``, and a signal whose level was not met is ``"not run"``. The host's tolerance is by the mode it
  requests (600 mV short, 845 mV long): one run per mode.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.core.analysis import termination_mismatch as TM
from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis.optical.tdecq import capture as _align
from linkelf.core.analysis.transition_time import EDGE_REFERENCES, pam4_transition_times
from linkelf.core.analysis.tx_voltage import peak_to_peak
from linkelf.core.operators.filters import bessel_thomson_zpk, zpk_response
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import Check
from linkelf.profiles.base import ProfileConflict
from linkelf.profiles.c2m import MODES, output_transition_time, stressed_input_spec, termination_mismatch_spec, voltage_tolerance_spec
from linkelf.system.stressed_input import (_BT4_3DB, _NO_SJ, NO_EQUALIZATION, StressedInputCalibration, _slicer_values,
                                               stressed_generator, stressed_input_link, stressed_input_test, tail_estimate)
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.eye_opening import _profile, capture_pattern
from linkelf.system.rx_jitter_tolerance import case_transmitter

__all__ = ["DEVICES", "TransitionTimeRun", "observe", "run_transition_time", "TerminationMismatchCheck", "check_termination_mismatch",
           "voltage_tolerance_signal", "VoltageToleranceRun", "voltage_tolerance_symbols", "run_voltage_tolerance"]

#: the two ports of a side whose termination mismatch is judged: its output and its input
DEVICES = ("transmitter", "receiver")


def observe(waveform, samples_per_ui, baud_hz, bandwidth_hz) -> np.ndarray:
    """A capture of whole repetitions through a fourth-order Bessel-Thomson response of 3 dB frequency ``bandwidth_hz``, applied in
    frequency over the capture as one period (exact for a periodic waveform)."""
    y = np.asarray(waveform, dtype=float).ravel()
    f = np.fft.rfftfreq(y.size, 1.0 / (float(baud_hz) * int(samples_per_ui)))
    h = zpk_response(f, bessel_thomson_zpk(float(bandwidth_hz) / _BT4_3DB, 4))
    return np.fft.irfft(np.fft.rfft(y) * h, n=y.size)


def _check_link(tx: Link, p, baud):
    tb = next((b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None), None)
    if tb is None or not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"the link runs at {None if tb is None else 1.0 / tb.ui_s:g} Bd, the profile at {baud:g} Bd")
    if getattr(tx.blocks[tx.through[-1]], "output_domain", "V") == "field":
        raise LinkError(f"the link's last block {tx.through[-1]!r} gives an optical field: the transition time is of a voltage")
    return tb


# ================================================================== the output transition time

@dataclass(frozen=True)
class TransitionTimeRun(Result):
    """What :func:`run_transition_time` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``side``, ``mode`` (the
    host's requested mode, or the module's output mode), ``limit`` (:class:`~linkelf.profiles.c2m.TransitionTimeLimit`), ``times``
    (:class:`~linkelf.core.analysis.transition_time.TransitionTimes`), ``rise_s``, ``fall_s``, ``time_s`` (the faster), ``checks``
    (the transition time against its minimum), ``verdict``, ``periods``, ``edge_reference`` and ``notes``; and the link it ran."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        return tuple(self.values["checks"])

    @property
    def verdict(self) -> str:
        return str(self.values["verdict"])


@runs_already_tracked                     # a clause's stress, already tracked
def run_transition_time(tx: Link, profile, *, mode: str | None = None, tx_profiles=(), engine=None, periods: int = 4,
                        settle_periods: int = 2, seed: int = 0, edge_reference: str | None = None) -> TransitionTimeRun:
    """A host's or module's output transition time by 120G.3.1.4 (the module's notes), through the time-domain engine.

    Parameters
    ----------
    tx : Link
        The output, its last block the test point (TP1a for a host, TP4 for a module).
    profile : Profile or str
        The side's chip-to-module profile (:mod:`linkelf.profiles.c2m`).
    mode : {"short", "long"}, optional
        The host's requested mode, which sets its minimum (needed for a host); the module's output mode (needed for a module: its
        output is judged in each mode, at one minimum).
    tx_profiles : sequence of Profile, optional
    engine : TimeDomainEngine, optional
    periods, settle_periods : int, default 4 and 2
        Repetitions of PRBS13Q kept (averaged: the module's notes) and run first.
    seed : int, default 0
    edge_reference : {"crossing", "boundary"}, optional
        Where the level windows sit (:mod:`linkelf.core.analysis.transition_time`); default the profile's reading.

    Returns
    -------
    TransitionTimeRun

    Raises
    ------
    ProfileConflict
        No mode, or an unknown one.
    ValueError, LinkError
        A link at another rate or ending in an optical field; as the measurement.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    side = str(p.value("side"))
    if mode not in MODES:
        raise ProfileConflict(f"{p.name}: give the {'mode the host requests' if side == 'host' else 'module output mode'}, one of {MODES}, "
                              f"not {mode!r}")
    lim = output_transition_time(p, mode if side == "host" else None)
    ref = lim.edge_reference if edge_reference is None else edge_reference
    if ref not in EDGE_REFERENCES:
        raise ValueError(f"edge_reference is one of {EDGE_REFERENCES}, not {edge_reference!r}")
    if int(periods) < 1 or int(settle_periods) < 0:
        raise ValueError("periods is at least 1 and settle_periods at least 0")
    baud = float(p.value("baud_gbd")) * 1e9
    _check_link(tx, p, baud)
    engine = TimeDomainEngine() if engine is None else engine
    conf = configure(tx, *tx_profiles)
    cap = capture_pattern(engine, conf, periods=periods, settle_periods=settle_periods, seed=seed)
    y = observe(cap.y, cap.m, baud, lim.observation_bw_hz)
    found = _align(y, cap.m, cap.symbols).offset
    y = np.roll(y, -int(found - X.central_sample(cap.m)))
    tt = pam4_transition_times(y, cap.m, cap.symbols, edge_reference=ref, low=lim.fractions[0], high=lim.fractions[1])
    t_s = tt.time_ui / baud
    chk = Check("transition_time_s", "min", lim.min_s, t_s, t_s - lim.min_s, bool(t_s >= lim.min_s), lim.source)
    notes = [f"the faster edge judged: rise {tt.rise_ui / baud * 1e12:.3f} ps, fall {tt.fall_ui / baud * 1e12:.3f} ps",
             f"observed through a fourth-order Bessel-Thomson response of {lim.observation_bw_hz / 1e9:g} GHz (120G.3.1.4); the windows "
             f"about the edge's {'midpoint crossing' if ref == 'crossing' else 'nominal boundary'}; {tt.repetitions} repetitions averaged"]
    if side == "host":
        notes.append(f"the minimum of the {mode} mode the host requests (Table 120G-1, footnote b)")
    values = {"side": side, "mode": mode, "limit": lim, "times": tt, "rise_s": tt.rise_ui / baud, "fall_s": tt.fall_ui / baud,
              "time_s": t_s, "checks": (chk,), "verdict": "pass" if chk.passed else "fail", "periods": int(periods),
              "edge_reference": ref, "notes": tuple(notes)}
    methods = (("measurement", "transition_time_120e"), ("edge_reference", ref))
    prov = dataclasses.replace(cap.provenance, profiles=(p.name,) + tuple(x.name for x in tx_profiles),
                               overrides=cap.provenance.overrides + tuple(p.replaced), methods=cap.provenance.methods + methods)
    return TransitionTimeRun(values=values, budget={}, provenance=prov, links={"measured": conf})


# ================================================================== the termination mismatch

@dataclass(frozen=True)
class TerminationMismatchCheck:
    """A port's termination mismatch against its table (:func:`check_termination_mismatch`).

    Attributes
    ----------
    profile : str
    device : str
        ``"transmitter"`` (the output) or ``"receiver"`` (the input).
    test_point : str
    declared : mapping
        ``z_p_ohm``, ``z_n_ohm``, ``z_s_ohm``, ``measured_pct`` as given.
    mismatch_pct : float
        Equation (86A-10)'s (or the measured value); NaN with nothing declared.
    tone_pct : float or None
        Equation (86A-11) from Figure 86A-6's circuit with the given Z_s (None where Z_s is not given or the value was measured).
    checks : tuple of Check
        The mismatch against its maximum; with nothing declared, not measured (its source says so), never a pass.
    notes : tuple of str
    """

    profile: str
    device: str
    test_point: str
    declared: Mapping
    mismatch_pct: float
    tone_pct: float | None
    checks: tuple
    notes: tuple = ()

    @property
    def verdict(self) -> str:
        """``"not run"`` with nothing declared; ``"pass"`` or ``"fail"`` against the maximum."""
        c = self.checks[0]
        if "(not measured:" in c.source:
            return "not run"
        return "pass" if c.passed else "fail"


def check_termination_mismatch(profile, device: str, *, z_p_ohm=None, z_n_ohm=None, z_s_ohm=None,
                               measured_pct=None) -> TerminationMismatchCheck:
    """A port's differential termination mismatch (120G.3.1.3 by 802.3-2022 86A.5.3.2) against Tables 120G-1, 120G-3, 120G-7 and
    120G-9 (the module's notes): from the port's low-frequency impedances to common or from a measured value.

    Parameters
    ----------
    profile : Profile or str
        The side's chip-to-module profile.
    device : {"transmitter", "receiver"}
        The output or the input.
    z_p_ohm, z_n_ohm : float, optional
        The two impedances to common, Z_p and Z_n (both or neither).
    z_s_ohm : float or complex, optional
        The series impedance from the terminations' common node to AC ground (Figure 86A-6): with it, Equation (86A-11) is also
        computed from the figure's circuit (it agrees with Equation (86A-10); Z_s divides out).
    measured_pct : float, optional
        The mismatch measured by 86A.5.3.2, in place of the impedances.

    Returns
    -------
    TerminationMismatchCheck
        With nothing declared, ``"not run"`` and a reason (never a pass).

    Raises
    ------
    ValueError
        An unknown device; one impedance without the other; impedances and a measured value both; a value that cannot apply
        (:mod:`linkelf.core.analysis.termination_mismatch`), or a negative or non-finite measured value; Z_s without Z_p and Z_n.

    Examples
    --------
    >>> c = check_termination_mismatch("802.3ck-2022-120G-C2M-host", "transmitter", z_p_ohm=52.0, z_n_ohm=48.0, z_s_ohm=20.0)
    >>> round(c.mismatch_pct, 9), round(c.tone_pct, 9), c.verdict
    (8.0, 8.0, 'pass')
    >>> check_termination_mismatch("802.3ck-2022-120G-C2M-module", "receiver").verdict
    'not run'
    """
    p = _profile(profile)
    if device not in DEVICES:
        raise ValueError(f"a device is one of {DEVICES}, not {device!r}")
    spec = termination_mismatch_spec(p)
    tp = spec.points[device]
    declared = {"z_p_ohm": z_p_ohm, "z_n_ohm": z_n_ohm, "z_s_ohm": z_s_ohm, "measured_pct": measured_pct}
    legs = (z_p_ohm is not None, z_n_ohm is not None)
    if legs[0] != legs[1]:
        raise ValueError("give both Z_p and Z_n, or neither")
    if z_s_ohm is not None and not legs[0]:
        raise ValueError("Z_s is the series impedance of Z_p and Z_n's node: give Z_p and Z_n with it")
    if legs[0] and measured_pct is not None:
        raise ValueError("give the impedances or the measured mismatch, not both")
    notes, tone = [], None
    src = spec.source
    if legs[0]:
        value = TM.termination_mismatch_pct(z_p_ohm, z_n_ohm)
        how = "Equation (86A-10) from the declared Z_p and Z_n"
        if z_s_ohm is not None:
            c = TM.tone_currents(z_p_ohm, z_n_ohm, z_s_ohm)
            tone = TM.termination_mismatch_from_currents(c.i_p, c.i_n, TM.differential_impedance(z_p_ohm, z_n_ohm))
            how += f"; Equation (86A-11) from Figure 86A-6's circuit with Z_s gives {tone:.6g} %"
        notes.append(how)
    elif measured_pct is not None:
        value = float(measured_pct)
        if not (math.isfinite(value) and value >= 0):
            raise ValueError(f"a measured mismatch is finite and at least 0 %, not {measured_pct!r}")
        notes.append("the mismatch as measured by 86A.5.3.2 (declared)")
    else:
        value = math.nan
        notes.append(f"nothing declared: the port's impedances to common are the device's (the engines model a port as balanced), so the "
                     f"{device}'s termination mismatch is not run, never a pass")
        chk = Check("termination_mismatch_pct", "max", spec.max_pct, math.nan, math.nan, False,
                    f"{src} (not measured: no Z_p and Z_n or measured value declared)")
        return TerminationMismatchCheck(p.name, device, tp, declared, value, None, (chk,), tuple(notes))
    chk = Check("termination_mismatch_pct", "max", spec.max_pct, value, spec.max_pct - value, bool(value <= spec.max_pct), src)
    return TerminationMismatchCheck(p.name, device, tp, declared, float(value), tone, (chk,), tuple(notes))


# ================================================================== the input voltage tolerance

@runs_already_tracked                     # a clause's stress, already tracked
def _measure_level(engine, gen, baud, bw_hz, *, periods, settle_periods, seed):
    conf = configure(Link.chain(gen))
    cap = capture_pattern(engine, conf, periods=periods, settle_periods=settle_periods, seed=seed)
    return peak_to_peak(observe(cap.y, cap.m, baud, bw_hz)).pp_v, cap


def voltage_tolerance_signal(profile, *, mode: str | None = None, engine=None, timebase: TimeBase | None = None, periods: int = 2,
                             settle_periods: int = 1, seed: int = 0) -> StressedInputCalibration:
    """The input voltage tolerance's signal (the module's notes): the stressed input's pattern generator with no equalization and the
    profile's random jitter, no sinusoid, its amplitude set so that the record's peak-to-peak on PRBS13Q through the 40 GHz response
    is the tolerance at the calibration point, then measured back.

    It is given as a :class:`~linkelf.system.stressed_input.StressedInputCalibration` (``values['purpose']`` is
    ``"voltage tolerance"``), so that the stressed input's test link and receivers take it (:func:`~linkelf.system.stressed_input.example_receiver`);
    ``calibrated`` is whether the level measured back is within the profile's tolerance, ``checks`` that one check.

    Raises
    ------
    ProfileConflict
        As :func:`~linkelf.profiles.c2m.voltage_tolerance_spec`.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.profiles.c2m import output_transition_time

    p = _profile(profile)
    side = str(p.value("side"))
    vt = voltage_tolerance_spec(p, mode if side == "host" else None)
    if vt.equalization != "no equalization":
        raise ProfileConflict(f"{p.name}: the voltage tolerance's generator is set with no equalization, not {vt.equalization!r}")
    engine = TimeDomainEngine() if engine is None else engine
    baud = float(p.value("baud_gbd")) * 1e9
    bw = output_transition_time(p, MODES[0] if side == "host" else None).observation_bw_hz
    gen = stressed_generator(p, rj_ui=vt.rj_ui, equalization=NO_EQUALIZATION, amplitude_v=0.5, timebase=timebase)
    plain = dataclasses.replace(gen, jitter_extra=tuple(gen.jitter_extra[:-1]))       # the calibration case's sinusoid left out
    max_off = stressed_input_test(p).max_offset_ui
    pp0, _ = _measure_level(engine, case_transmitter(plain, _NO_SJ, max_offset_ui=max_off), baud, bw, periods=periods,
                            settle_periods=settle_periods, seed=seed)
    amplitude = 0.5 * vt.pp_v / pp0
    pp, cap = _measure_level(engine, case_transmitter(dataclasses.replace(plain, amplitude_v=amplitude), _NO_SJ, max_offset_ui=max_off),
                             baud, bw, periods=periods, settle_periods=settle_periods, seed=seed + 1)
    err = abs(pp / vt.pp_v - 1.0)
    chk = Check("pp_v", "target", vt.pp_v, pp, -abs(pp - vt.pp_v), bool(err <= vt.level_tolerance),
                f"{vt.limit_source}; set within {vt.level_tolerance:.1%} ({vt.source})")
    label = f"generator, no equalization, RJ {vt.rj_ui:g} UI"
    spec = stressed_input_spec(p)
    values = {"spec": spec, "side": side, "mode": mode if side == "host" else None, "loss_case": "low-loss" if side == "module" else None,
              "calibrated": bool(chk.passed), "rj_ui": vt.rj_ui, "equalization": {"label": "no equalization", "taps": NO_EQUALIZATION},
              "amplitude_v": float(amplitude), "pp_v": float(pp), "checks": (chk,), "purpose": "voltage tolerance", "tolerance": vt,
              "length_rule": None, "notes": (f"the level set at {vt.test_point}: {pp * 1e3:.2f} mV for {vt.pp_v * 1e3:g} mV ({err:.3%})",)}
    prov = dataclasses.replace(cap.provenance, profiles=(p.name,), methods=cap.provenance.methods + (("measurement", "c2m_voltage_tolerance_signal"),))
    return StressedInputCalibration(values=values, budget={}, provenance=prov, links={label: configure(Link.chain(gen))})


def voltage_tolerance_symbols(profile, *, settle_ui: int, mode: str | None = None, dispersion: float = 1.0) -> tuple[int, int]:
    """How long the voltage tolerance's run is: ``(n_symbols, needed)``, ``needed`` the symbols an error-free run needs to prove the
    BER under 120G.1.1's limit at the profile's confidence (two bits per PAM4 symbol), ``n_symbols`` that after ``settle_ui`` with
    the link's delay. ``dispersion``: the link's, where its errors cluster: the symbols are that many times more.

    Examples
    --------
    >>> voltage_tolerance_symbols("802.3ck-2022-120G-C2M-module", settle_ui=20000)
    (252258, 230258)
    """
    from linkelf.system.rx_jitter_tolerance import DELAY_MARGIN_UI
    from linkelf.system.stressed_rx import ber_check

    p = _profile(profile)
    vt = voltage_tolerance_spec(p, mode if str(p.value("side")) == "host" else None)
    _, bits = ber_check(0, 1, vt.ber_max, confidence=vt.confidence, dispersion=dispersion)
    need = int(math.ceil(bits / 2))
    return int(settle_ui) + need + DELAY_MARGIN_UI, need


@dataclass(frozen=True)
class VoltageToleranceRun(Result):
    """What :func:`run_voltage_tolerance` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``verdict``
    (``"pass"``, ``"fail"``, ``"not proven"`` or ``"not run"``), ``why`` (a run not made), ``side``, ``mode``, ``tolerance``
    (:class:`~linkelf.profiles.c2m.VoltageToleranceSpec`), ``signal`` (:func:`voltage_tolerance_signal`'s), ``checks`` (the level set
    and the BER against 120G.1.1), ``bits``, ``bit_errors``, ``ber``, ``ber_interval``, ``bits_needed``, ``n_symbols``,
    ``settle_ui``, ``estimate`` (where not a pass) and ``notes``; and the link it ran."""

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        return tuple(self.values["checks"])

    @property
    def verdict(self) -> str:
        return str(self.values["verdict"])


@runs_already_tracked                     # a clause's stress, already tracked
def run_voltage_tolerance(profile, receiver, *, mode: str | None = None, signal: StressedInputCalibration | None = None,
                          n_symbols: int | None = None, settle_ui: int = 20000, seed: int = 0, engine=None,
                          profiles=()) -> VoltageToleranceRun:
    """The input voltage tolerance (the module's notes): the receiver under test on the signal at the tolerance, its BER judged.

    Parameters
    ----------
    profile : Profile or str
        The side's chip-to-module profile.
    receiver : Link or callable
        The receiver under test after the calibration point, in a test link's time, its last block deciding; or a function of the
        signal giving one (as :func:`~linkelf.system.stressed_input.run_stressed_input` takes it).
    mode : {"short", "long"}, optional
        The host's requested mode (its tolerance is by mode); refused for the module.
    signal : StressedInputCalibration, optional
        :func:`voltage_tolerance_signal`'s; default made here.
    n_symbols : int, optional
        Default what an error-free run needs to prove the BER (:func:`voltage_tolerance_symbols`); fewer give at most
        ``"not proven"`` or a fail.
    settle_ui : int, default 20000
    seed : int, default 0
    engine : TimeDomainEngine, optional
    profiles : sequence of Profile, optional

    Returns
    -------
    VoltageToleranceRun

    Raises
    ------
    ProfileConflict
        As :func:`~linkelf.profiles.c2m.voltage_tolerance_spec`; a signal of another profile, mode or purpose.
    TypeError
        A receiver that is not a link.
    """
    from linkelf.core.analysis.measure import clustered_interval, verdict_dispersion
    from linkelf.engines.timedomain.error_propagation import PropagationFloor
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.objective import decided_and_sent
    from linkelf.system.stressed_rx import ber_check

    p = _profile(profile)
    side = str(p.value("side"))
    vt = voltage_tolerance_spec(p, mode if side == "host" else None)
    if side != "host" and mode is not None:
        raise ProfileConflict(f"{p.name}: the module input's voltage tolerance has no mode")
    engine = TimeDomainEngine() if engine is None else engine
    if signal is None:
        signal = voltage_tolerance_signal(p, mode=mode, engine=engine, seed=seed)
    sv = signal.values
    if (sv.get("purpose") != "voltage tolerance" or signal.provenance.profiles[0] != p.name or sv.get("mode") != vt.mode
            or not math.isclose(float(sv["tolerance"].pp_v), vt.pp_v)):
        raise ProfileConflict(f"the signal is not {p.name}'s voltage tolerance signal{' in ' + str(mode) + ' mode' if mode else ''}")
    level = sv["checks"][0]
    base = {"side": side, "mode": vt.mode, "tolerance": vt, "signal": signal, "settle_ui": int(settle_ui)}
    notes = [f"no procedure is stated (120G.3.3, 120G.3.4, 120E.3.1.2): read by 802.3ck-2022 162.9.5.2's ({vt.source})",
             "one lane, the nominal rate, no sinusoid and no crosstalk; the BER is PRBS31Q's bit errors over the bits received"]
    if not level.passed:
        values = {**base, "verdict": "not run", "why": f"the signal's level was not met: {level.measured * 1e3:.2f} mV for "
                                                       f"{level.limit * 1e3:g} mV", "checks": (level,), "notes": tuple(notes)}
        return VoltageToleranceRun(values=values, budget={}, provenance=signal.provenance, links={})
    rx = receiver(signal) if callable(receiver) and not isinstance(receiver, Link) else receiver
    if not isinstance(rx, Link):
        raise TypeError("the receiver is a Link, or a function of the signal giving one")
    link = stressed_input_link(signal, None, rx)
    conf = configure(link, *profiles)
    stimulus, run_mode = Stimulus(vt.pattern, convention="802.3"), "closed_loop" if link.routes else "open_loop"
    floor = PropagationFloor(conf, stimulus, engine=engine, mode=run_mode, seed=seed, skip_ui=int(settle_ui))
    n = (voltage_tolerance_symbols(p, settle_ui=settle_ui, mode=mode, dispersion=floor())[0] if n_symbols is None
         else int(n_symbols))
    res = engine.run(conf, stimulus, int(n), seed=seed, mode=run_mode, skip_ui=int(settle_ui))
    _, sent = decided_and_sent(res.values)
    count = res.values["errors"]
    bits, errs = int(count.n_bits), int(count.bit_errors)
    if bits < 1:
        raise ValueError("the run counted no bits: give more n_symbols")
    spread = verdict_dispersion(res.values, floor)               # errors in bursts prove less than their number
    chk, needed = ber_check(errs, bits, vt.ber_max, confidence=vt.confidence, source=p.parameters["ber_max"].source, dispersion=spread)
    verdict = ("pass" if chk.passed else "fail") if chk.proven else "not proven"
    est = None
    if verdict != "pass":
        try:
            x, lv, thr = _slicer_values(res, conf, sent.size)
            est = tail_estimate(x, sent, lv, thr)
        except (KeyError, ValueError, AttributeError) as e:
            est = {"ber": None, "ser": None, "label": f"no estimate: {e}"}
    values = {**base, "verdict": verdict, "why": "", "checks": (level, chk), "bits": bits, "bit_errors": errs, "ber": errs / bits,
              "ber_interval": tuple(clustered_interval(errs, bits, spread, confidence=2.0 * vt.confidence - 1.0)), "bits_needed": int(needed),
              "n_symbols": int(n), "estimate": est, "notes": tuple(notes)}
    prov = dataclasses.replace(res.provenance, profiles=(p.name,) + tuple(x.name for x in profiles),
                               methods=tuple(res.provenance.methods) + (("measurement", "c2m_voltage_tolerance"),))
    return VoltageToleranceRun(values=values, budget={}, provenance=prov, links={"test": conf})

