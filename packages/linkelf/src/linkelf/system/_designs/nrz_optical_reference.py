"""The optical NRZ reference link's builder: an EML over 10 km of single-mode fiber, a photodiode and a TIA, then the electrical NRZ
reference link's receiver (a CTLE, a 14-tap DFE and a bang-bang clock recovery), built from its profile
(:func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile`, 64 GBd by default, which names this builder) and run end to
end in the time-domain engine, judged against a bit error ratio target.

Private: the public calls are :func:`~linkelf.system.build.build_link` (the link), :func:`~linkelf.system.run.run_system` (which runs
:data:`BUILDER`'s search and report for a link configured with the profile), :func:`~linkelf.system.link_analysis.optical_sensitivity`
(the receiver sensitivity and the power margin, through :func:`_count_at_power`) and the clock recovery's
:func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance`. No
compliance verdict, no optical measure of 802.3 (TDECQ, stressed receiver sensitivity), only the bit error ratio against the
profile's ``DER_0``.

**Why the time domain**. The EML's curve and the photodiode's square law are not linear, so no pulse describes the
link: the statistical engine refuses it, naming those blocks, and the design runs in the time-domain engine, which runs each block's
filter and then its curve on the signal and its noise, closes the clock recovery's loop and counts the errors. The electrical link's
statistical side (the stage walk on a packaged channel) does not carry over; its time-domain side does.

**The link** (:func:`nrz_optical_reference_link`), from blocks that exist, under the electrical link's names where they are its
blocks (``tx``, ``ctle``, ``sampler``, ``dfe``, ``cdr``), so the loop's wiring and the time-domain path carry over:

- ``tx``: a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels, no FFE, driving the EML at +-A about its bias, its
  jitter Table 93-8's sigma_RJ and A_DD placed from the profile. The design's transmitter moves its edges by its jitter
  (:data:`TX_JITTER_MODE` ``"edge"``), as an EML's driver moves its two-level waveform: each transition moved by its offset, so that
  an isolated bit is shortened or lengthened by its two edges' offsets and the drive keeps its two levels, which the EML's curve maps
  to the launch's two powers. Whole pulses (``"pulse"``, the electrical link's and the standard's model: each symbol's one-UI pulse
  moved by its offset, so that neighbours overlap or leave a gap and the drive takes 0 and +-2A there, which the EML's curve maps
  past its swing) stay available: set the transmitter's ``jitter_mode``;
- ``eml``: an :class:`~linkelf.blocks.optical.Eml` whose curve is the profile's absorption curve (:func:`nrz_optical_power_budget`
  gives the swing A that makes the extinction ratio and the laser's power that makes the OMA), its chirp, its electrode's pole, its
  laser's RIN and linewidth;
- ``fiber``: a :class:`~linkelf.blocks.optical.SingleModeFiber` of the profile's length and loss, its dispersion from its
  zero-dispersion wavelength and slope at the laser's wavelength; ``connections``: an
  :class:`~linkelf.blocks.optical.OpticalAttenuator` of the connection loss;
- ``pd``: a :class:`~linkelf.blocks.optical.Photodetector` (its responsivity, pole, dark current and shot noise); ``tia``: a
  :class:`~linkelf.blocks.analog.Tia` whose input noise the profile declares, placed through its transimpedance (the profile's
  ``noise_through``); ``ac``: a :class:`~linkelf.blocks.linear.SlowCorner`, AC coupling at the profile's corner into 100 ohm;
- ``ctle``: the CTLE of Equation (93A-22) with Table 93-8's 13 DC gains, its zero and poles at this rate, discretized as the electrical
  link's (bilinear); ``sampler`` with edge samples and its clock's jitter and offset; ``dfe`` of N_b taps; ``cdr``, bang-bang on the
  DFE's decisions at the profile's bandwidth, update interval, latency and phase interpolator.

The loop and the DFE train on the symbols sent (``train_ui``) over the AC coupling's first eight time constants: a run starts from
rest, and until the coupling has taken out the photocurrent's mean the slicer decides one level, from which a loop on its own
decisions can run away. A receiver acquires before it carries data; every count starts after the training and 20,000 UI more.

**The search** (:func:`_run` with no settings), the loop out: every CTLE setting of the profile's ``g_DC`` (inside its limits) is
counted at one stressed point, where errors are countable (the target, 1e-12, is not), and the setting with the fewest errors is
kept, a tie going to the lower peaking (:data:`STRESS_RULE`; :func:`~linkelf.system._designs._counted.counted_search`). The stressed
point starts where the setting nearest -6 dB of DC gain counts 1e-4 (the laser's power lowered, the receiver's levels with it); there
each candidate's receiver is set from the link itself: the sampler at the peak of the link's small-signal pulse (two noiseless
time-domain passes of a small swing), then a noiseless time-domain run of random symbols with the DFE's taps at 0, whose decision
samples, fitted by least squares to the symbols (:func:`_fit`), give the eye's centre c, its half height b_0 and the post-cursors
(the DFE's taps, b_j / b_0, each limited to b_max: what a DFE that adapts converges to, the linear part of a link that is not
linear), the DFE's levels +-b_0 and its threshold c. Each candidate is counted on the same symbols and noise (one seed), each run
meant to be long enough for 100 errors at 1e-4; where the best candidate holds fewer, the stressed point moves to where it counts
1e-4 and every candidate is counted again. 100 errors is a target, not a guarantee: the search's ``choice`` records the best's
errors, and the run warns where they fall short. The pick is made where the link is short of light, so it is a choice for the
receiver's sensitivity, not for the bit error ratio at the design point, which no count there can rank; ``choice`` also names the
settings whose counts lie within the count's own spread of the best's (the plateau the pick is drawn from;
:func:`~linkelf.system._designs._counted.choice`). Then the loop: its lock and its detector's gain from the time domain's S-curve with the loop open
(:func:`_with_loop`, :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` on the DFE's own decisions), the loop set to them
(``pd_gain`` to the gain, its start to the lock), and the DFE fitted again at the lock.

**The report against the target** (a :class:`~linkelf.system.run.SystemResult` with its ``verdict``, ``target`` and ``search``),
each figure from the time domain:

- the count at the design point: a closed-loop run of PRBS31 counted after the training, its ``bit_errors``, ``n_bits``, ``ber``,
  two-sided 99 % ``interval`` (widened for errors in bursts) and ``statement`` (with no error the one-sided 99 % bound the verdict
  takes: "0 errors in N bits, BER below x at 99 %", never a ratio below the count), the lock and wander, the bursts and, asked, the
  DFE's error propagation;
- the target, 1e-12, lies far below any count, so the verdict is read by extrapolation (``extrapolate``, default True): the received
  power at which the count reads 1e-3, 3e-4 and 1e-4 (each found by counts long enough for 100 errors there, the laser's power and
  the receiver's levels moved together, as a receiver that adapts holds them), the straight line of the Q factor against the
  received power on a linear scale through those three counted points, and that line extended to the target's Q
  (:func:`~linkelf.system._designs._counted.extrapolated`): ``power_margin_extrapolated_db``, the extra loss at which the line
  reaches 1e-12, with ``power_margin_extrapolated_interval_db``, its 99 % interval from the counted points' own spread (the fit's
  covariance, :func:`~linkelf.system._designs._counted.q_line`), and ``ber_extrapolated``, the line's ratio at the design point,
  each labelled an extrapolation (``extrapolation``, with its points and line; ``verdict_basis``). The verdict is a pass where that
  interval lies above 0 dB, a fail where it lies below, and "not proven" where it holds 0. The interval leaves out the line's own
  model: Q is linear in the received power where the receiver's own noise sets it; the laser's relative noise and the photodiode's
  shot noise grow with the light, so Q bends below the line at high power and the extrapolation reads optimistic. Measured once on
  the design by a count where the line reads 1e-6, 6.23 dB below the design's power: 184 errors in 150 million bits, 1.23e-6 (99 %:
  1.00e-6 to 1.48e-6), the line optimistic there by 0.05 dB (99 %: 0.00 to 0.09 dB); a line through the four counted points
  reads the margin 0.07 dB lower than the three points' 4.24 dB (99 %: 4.08 to 4.27 dB), the verdict the same (the step's record,
  ``deep_point``);
- the COM-style margin (the slicer's, at 1e-4; ``margin_db``), read from the time domain's own samples at the slicer's input over the
  count (:func:`~linkelf.system._designs._counted.slicer_margin`): for each level sent, the histogram of its samples, each side's
  distance to the threshold over the distance its tail reaches at 1e-4 of that level's samples, the worse side, in dB; second;
- ``power`` (:func:`nrz_optical_power_budget`: the launch's and the received OMA and average power), and from
  :func:`~linkelf.system.link_analysis.optical_sensitivity` the received OMA and average power at the target (the extrapolation's)
  and the power margin (``sensitivity``, its ``method`` the extrapolation's label).
"""

from __future__ import annotations

import contextlib
import dataclasses
import math
import time
from typing import Mapping

import numpy as np

from linkelf.blocks import (DecisionFeedback, DigitalCdr, Eml, Link, OpticalAttenuator, PamTransmitter, Photodetector, RxPort, Sampler,
                            SingleModeFiber, Tia, TxPort)
from linkelf.blocks.network import _touchstone_cascade
from linkelf.blocks.analog import Ctle, CtleStage, SwitchingDriver
from linkelf.blocks.base import Probe
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.core.operators import distributions as P
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.signal.optical.field import dbm_to_w
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Provenance
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.laser_noise import names_laser_noise, phase_noise_setting, rin_setting
from linkelf.profiles.nrz_reference import nrz_optical_reference_profile, profile_number
from linkelf.system._designs._ctle import at_circuit_level, settle_first
from linkelf.system.config import ConfiguredLink, at_settings
from linkelf.system._designs import Builder
from linkelf.system._designs import _counted as C
from linkelf.system._designs.nrz_reference import CDR, _at, _result, _without_loop
from linkelf.system.link_analysis import error_bursts
from linkelf.system.run import SystemResult

__all__: list[str] = []

#: the AC coupling's load, ohm: its time constant is this times its capacitor
AC_LOAD_OHM = 100.0
#: how the transmitter moves its drive by its jitter in both engines (module notes): "edge", each transition moved by its offset, as an
#: EML's driver moves its two-level waveform; "pulse", each symbol's whole pulse (the electrical link's and the
#: standard's model), stays available as the transmitter's ``jitter_mode``
TX_JITTER_MODE = "edge"
#: the loop and the DFE train over this many of the AC coupling's time constants from a run's start (module notes)
TRAIN_TIME_CONSTANTS = 8.0
#: the time domain's default run: symbols counted, and the symbols after the training before the count (the loop's settling)
_TD_SYMBOLS, _TD_AFTER_TRAINING = 1_000_000, 20_000
#: the small-signal pulse's swing, a fraction of the transmitter's
_SMALL = 1e-4
#: the receiver search's stressed point (module notes, "The search"): the extra optical loss at which the candidate whose DC gain is
#: nearest STRESS_REFERENCE_DB counts the target's ratio, or STRESS_FLOOR where the target is below it (the 1e-12 target is not
#: countable)
STRESS_FLOOR, STRESS_REFERENCE_DB = 1e-4, -6.0
STRESS_RULE = ("the extra optical loss at which the candidate whose DC gain is nearest -6 dB counts the target's ratio, or 1e-4 where "
               "the target is below it; every candidate's receiver solved there and its errors counted on the same symbols and noise, "
               "each run meant to be long enough that the best holds at least 100 errors (a target: the search's choice records the "
               "best's errors and flags them where fewer)")
#: the DFE's fit (:func:`_fit`): the cursors from this many UI before the cursor to this many after it, read over this many UI
#: after the AC coupling has settled, from a pass of random symbols of this seed
_FIT_PRE_UI, _FIT_POST_UI, _FIT_READ_UI, _FIT_SEED = 8, 24, 20_000, 7
#: the search's and the S-curve's seed (common to every candidate), the S-curve's offsets and its UIs read at each
_SEARCH_SEED = 11
_S_CURVE_OFFSETS, _S_CURVE_UI = tuple(np.round(np.linspace(-0.2, 0.2, 11), 6)), 20_000


def _profile(profile) -> Profile:
    return nrz_optical_reference_profile() if profile is None else profile


def _number(profile: Profile, name: str) -> float:
    return float(profile_number(profile, name)[0])


def _value(profile: Profile, name: str):
    return profile.value(name)


def _eml_curve(profile: Profile, levels_v=()):
    """The EML's static curve as a table (v, T): T(V) = 10^(-k V^2 / 10) at or below 0 V, 1 above, every 10 mV over the drive's reach
    and at ``levels_v`` (the drive's two levels about the bias, so that the levels are the curve's own; between the points the table
    is interpolated in dB, within k (10 mV)^2 / 4, 1e-4 dB, of the quadratic)."""
    k = _number(profile, "eml_absorption_db_per_v2")
    v = np.unique(np.r_[np.round(np.arange(-4.0, 0.5 + 1e-9, 0.01), 10), np.asarray(levels_v, dtype=float)])
    return v, 10.0 ** (-k * np.minimum(v, 0.0) ** 2 / 10.0)


def _transmission(profile: Profile, v) -> np.ndarray:
    k = _number(profile, "eml_absorption_db_per_v2")
    v = np.asarray(v, dtype=float)
    return 10.0 ** (-k * np.minimum(v, 0.0) ** 2 / 10.0)


def nrz_optical_power_budget(profile: Profile | None = None) -> dict:
    """The optical link's levels in closed form, from its profile (module notes): the drive, the launch and the received light, the
    photocurrents.

    The swing A that gives the extinction ratio at the bias on the profile's curve (T(bias + A) / T(bias - A) = ER, solved by
    bisection; on the quadratic curve ER in dB is 4 k A at a bias of -1 V), the laser's power P = OMA / (T(bias + A) - T(bias - A))
    that gives the launch's OMA, and the losses: the fiber's alpha L and the connections'.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile`.

    Returns
    -------
    dict
        ``swing_v`` (A), ``laser_w``, ``launch_w`` (the two levels, low first), ``launch_avg_w``, ``launch_oma_w``,
        ``extinction_ratio_db``, ``loss_db`` (the fiber's and the connections'), ``rx_w`` (the two levels at the photodiode),
        ``rx_avg_w``, ``rx_oma_w``, ``rx_avg_dbm``, ``rx_oma_dbm``, ``current_a`` (each level's photocurrent with the dark current).

    Raises
    ------
    ProfileConflict
        A curve and bias on which no swing below the bias's distance from 0 V reaches the extinction ratio.

    Examples
    --------
    >>> b = nrz_optical_power_budget()
    >>> round(b["swing_v"], 6), round(float(10 * np.log10(b["launch_oma_w"] * 1e3)), 6), round(b["loss_db"], 6)
    (0.333333, 2.0, 6.0)
    """
    p = _profile(profile)
    bias = _number(p, "eml_bias_v")
    er = 10.0 ** (_number(p, "eml_extinction_ratio_db") / 10.0)
    ratio = lambda a: float(_transmission(p, bias + a) / _transmission(p, bias - a))   # noqa: E731 - rises with a
    lo, hi = 0.0, abs(bias) if bias < 0 else 4.0
    if ratio(hi) < er:
        raise ProfileConflict(f"{p.name}: no swing up to {hi:g} V about the bias {bias:g} V reaches an extinction ratio of "
                              f"{_number(p, 'eml_extinction_ratio_db'):g} dB on the curve")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ratio(mid) < er else (lo, mid)
    a = 0.5 * (lo + hi)
    t0, t1 = float(_transmission(p, bias - a)), float(_transmission(p, bias + a))
    oma = dbm_to_w(_number(p, "eml_oma_dbm"))
    laser = oma / (t1 - t0)
    launch = laser * np.array([t0, t1])
    loss_db = _number(p, "fiber_attenuation_db_per_km") * _number(p, "fiber_length_m") / 1e3 + _number(p, "connection_loss_db")
    rx = launch * 10.0 ** (-loss_db / 10.0)
    r = _number(p, "pd_responsivity_a_per_w")
    return {"swing_v": a, "laser_w": float(laser), "launch_w": launch, "launch_avg_w": float(launch.mean()),
            "launch_oma_w": float(launch[1] - launch[0]), "extinction_ratio_db": float(10 * np.log10(launch[1] / launch[0])),
            "loss_db": float(loss_db), "rx_w": rx, "rx_avg_w": float(rx.mean()), "rx_oma_w": float(rx[1] - rx[0]),
            "rx_avg_dbm": float(10 * np.log10(rx.mean() * 1e3)), "rx_oma_dbm": float(10 * np.log10((rx[1] - rx[0]) * 1e3)),
            "current_a": r * rx + _number(p, "pd_dark_current_a")}


def _ac_coupling(p: Profile) -> AcCoupling:
    return AcCoupling(1.0 / (2 * math.pi * AC_LOAD_OHM * _number(p, "ac_corner_hz")), AC_LOAD_OHM)


def _train_ui(p: Profile, f_b: float) -> int:
    """The UIs the loop and the DFE train over: :data:`TRAIN_TIME_CONSTANTS` of the AC coupling's time constants."""
    return int(math.ceil(TRAIN_TIME_CONSTANTS * _ac_coupling(p).tau_s * f_b))


def _pole(x):
    return None if x is None or not float(x) > 0 or not math.isfinite(float(x)) else float(x)


def _join(p: Profile, piece: str, source: str, load: str, *, one_leg: bool = False) -> list:
    """An electrical join of the link as Touchstone files (module notes of :mod:`linkelf.profiles.nrz_reference`): the
    profile's ``<piece>_sparams`` cascaded as one block named ``piece`` between a source and a load of ``electrical_port_ohm`` per
    leg; empty (the reference design's), nothing: the join is direct. ``one_leg``: the join is on a single-ended signal (the EML's
    drive), so each file reads as one leg's data unless its entry says how(read
    as the pair's differential mode, a bond's L acted at half its value)."""
    name = f"{piece}_sparams"
    files = _value(p, name) if name in p.parameters else None
    if files is None or (isinstance(files, (list, tuple)) and len(files) == 0):
        return []
    if one_leg:
        from linkelf.system._designs.pam4_pluggable import _one_leg

        files = _one_leg(list(files) if isinstance(files, tuple) else files)
    port = _number(p, "electrical_port_ohm")
    return [TxPort(source, r_ohm=port), _touchstone_cascade(piece, files), RxPort(load, r_ohm=port)]


def nrz_optical_reference_link(profile: Profile | None = None, *, interpolator=None) -> Link:
    """The optical NRZ reference link of the profile, at neutral settings (module notes).

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile` (64 GBd). A pole of 0 or None in the profile
        (``eml_bandwidth_hz``, ``pd_bandwidth_hz``, ``tia_bandwidth_hz``) is none.
    interpolator : PhaseInterpolator, optional
        The clock recovery's phase interpolator with its code-to-phase table, as
        :func:`~linkelf.system.nrz_reference.nrz_reference_link` takes it; its step is the profile's.

    Returns
    -------
    Link
        Blocks ``tx``, ``eml``, ``fiber``, ``connections``, ``pd``, ``tia``, ``ac``, ``ctle``, ``sampler``, ``dfe`` on the through
        path (with ``tx_out``, ``tx_channel``, ``eml_in`` after ``tx`` and ``tia_out``, ``rx_channel``, ``rx_in`` after ``tia`` where
        the profile gives the electrical joins Touchstone files, ``tx_channel_sparams`` and ``rx_channel_sparams``), ``cdr`` routed to the sampler: the CTLE at its first DC gain, the sampler where the link's delays put a symbol's middle,
        the DFE's taps 0 and its levels the received OMA's, the loop's detector gain 1, the loop and the DFE trained over the AC
        coupling's settling. :func:`run_nrz_optical_reference` sets them. Configure it with the profile and the TIA's transfer
        (:func:`nrz_optical_configure`), which places its noise.

    Raises
    ------
    ProfileConflict
        A profile of other than two levels, an interpolator whose step is not the profile's ``cdr_pi_steps_per_ui``, or a curve on
        which the extinction ratio is out of reach (:func:`nrz_optical_power_budget`).

    Examples
    --------
    >>> link = nrz_optical_reference_link()
    >>> link.through
    ('tx', 'eml', 'fiber', 'connections', 'pd', 'tia', 'ac', 'ctle', 'sampler', 'dfe')
    >>> link.blocks["cdr"].detector, link.blocks["cdr"].n_levels, link.blocks["dfe"].train_ui
    ('bb', 2, 40744)
    """
    p = _profile(profile)
    if int(_number(p, "L")) != 2:
        raise ProfileConflict(f"{p.name}: the NRZ reference link has two levels, the profile's L is {_value(p, 'L')}")
    f_b = _number(p, "f_b") * 1e9
    M = int(_number(p, "M"))
    tb = TimeBase(ui_s=1.0 / f_b, samples_per_ui=M)
    fs = f_b * M
    budget = nrz_optical_power_budget(p)
    declared = {d.source_id: d.level for d in (p.value("noise") if "noise" in p.parameters else ())}
    rj = float(declared["tx.rj"].rms) if "tx.rj" in declared else 0.0
    dd = float(declared["tx.dd"].amplitude) if "tx.dd" in declared else 0.0
    tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=float(budget["swing_v"]), jitter_rj_ui=rj, jitter_dd_ui=dd,
                        jitter_mode=TX_JITTER_MODE, jitter_point="symbol")
    lam = _number(p, "eml_wavelength_nm")
    rin, lw = _value(p, "eml_rin_db_per_hz"), _value(p, "eml_linewidth_hz")
    laser = {"rin_db_per_hz": rin_setting(rin, parameter=f"{p.name}: eml_rin_db_per_hz") if names_laser_noise(rin)
             else None if rin is None else float(rin)}           # each a number as before, or a named spectrum
    laser.update(phase_noise_setting(lw, lam, parameter=f"{p.name}: eml_linewidth_hz") if names_laser_noise(lw)
                 else {"linewidth_hz": _number(p, "eml_linewidth_hz")})
    bias = _number(p, "eml_bias_v")
    eml = Eml("eml", tb, curve=_eml_curve(p, (bias - budget["swing_v"], bias + budget["swing_v"])),
              chirp_alpha=_number(p, "eml_chirp_alpha"), bias_v=bias,
              bandwidth_hz=_pole(_value(p, "eml_bandwidth_hz")), power_dbm=float(10 * np.log10(budget["laser_w"] * 1e3)),
              wavelength_nm=lam, **laser)
    fiber = SingleModeFiber("fiber", tb, length_m=_number(p, "fiber_length_m"), attenuation_db_per_km=_number(p, "fiber_attenuation_db_per_km"),
                            zero_dispersion_wavelength_nm=_number(p, "fiber_zero_dispersion_wavelength_nm"),
                            zero_dispersion_slope_ps_per_nm2_km=_number(p, "fiber_zero_dispersion_slope_ps_per_nm2_km"), wavelength_nm=lam)
    pd = Photodetector("pd", tb, responsivity_a_per_w=_number(p, "pd_responsivity_a_per_w"), bandwidth_hz=_pole(_value(p, "pd_bandwidth_hz")),
                       dark_current_a=_number(p, "pd_dark_current_a"), shot_noise=bool(_value(p, "pd_shot_noise")))
    tia = Tia("tia", tb, z_t_ohm=_number(p, "tia_z_t_ohm"), bandwidth_hz=_pole(_value(p, "tia_bandwidth_hz")),
              noise_a_per_rthz=_number(p, "tia_noise_a_per_rthz"))
    g = profile_number(p, "g_DC")
    n = g.size
    ctle = at_circuit_level(Ctle("ctle", tb, main=CtleStage(np.full(n, _number(p, "f_z") * 1e9), np.full(n, _number(p, "f_p1") * 1e9),
                                                            np.full(n, _number(p, "f_p2") * 1e9), g), discretization="bilinear"), p)
    # the sampler at a symbol's middle as the link's delays put it (its hold, the fiber's FIR, the poles' group delays); the search
    # moves it to the pulse's peak
    poles = [x for x in (_pole(_value(p, "eml_bandwidth_hz")), _pole(_value(p, "pd_bandwidth_hz")), _pole(_value(p, "tia_bandwidth_hz")),
                         _number(p, "f_p2") * 1e9) if x]
    start = float(tx.delay_samples + fiber.delay_samples_at(lam * 1e-9) + M // 2 + round(sum(fs / (2 * math.pi * x) for x in poles)))
    train = _train_ui(p, f_b)
    sampler = Sampler("sampler", tb, phase_samples=start, timing_input=True, edge_samples=True, max_offset_ui=0.75)
    h0 = 0.5 * _number(p, "tia_z_t_ohm") * _number(p, "pd_responsivity_a_per_w") * budget["rx_oma_w"]
    n_taps = int(_number(p, "N_b"))
    dfe = DecisionFeedback("dfe", h0 * P.pam_levels(2), tb, taps=(0.0,) * n_taps, train_ui=train)
    link = Link.chain(tx, *_join(p, "tx_channel", "tx_out", "eml_in", one_leg=True), eml, fiber,
                      OpticalAttenuator("connections", loss_db=_number(p, "connection_loss_db")), pd, tia,
                      *_join(p, "rx_channel", "tia_out", "rx_in"), SlowCorner("ac", _ac_coupling(p), tb), ctle, sampler, dfe)
    update, latency = int(_number(p, "cdr_update_ui")), int(_number(p, "cdr_latency_ui"))
    kp, ki = loop_gains(_number(p, "cdr_bandwidth_hz"), f_b, update, damping=_number(p, "cdr_damping"))
    steps = _number(p, "cdr_pi_steps_per_ui")
    if interpolator is not None and not math.isclose(float(interpolator.steps_per_ui), steps, rel_tol=1e-12):
        raise ProfileConflict(f"{p.name}: the interpolator has {interpolator.steps_per_ui:g} steps per UI, the profile's "
                              f"cdr_pi_steps_per_ui {steps:g}")
    link.blocks[CDR] = DigitalCdr(CDR, tb, kp=kp, ki=ki, detector="bb", update_ui=update, latency_ui=latency, n_levels=2,
                                     pi_steps_per_ui=None if interpolator is not None else steps, interpolator=interpolator,
                                     observe="dfe", train_ui=train)
    link.add_route(CDR, "sampler", "timing", latency)
    return link


# ------------------------------------------------------------------ the receiver's settings from the time domain

def _replaced(conf: ConfiguredLink, blocks: Mapping) -> ConfiguredLink:
    out = dict(conf.link.blocks)
    out.update(blocks)
    return dataclasses.replace(conf, link=dataclasses.replace(conf.link, blocks=out, aggressors=list(conf.link.aggressors),
                                                              routes=list(conf.link.routes)))


def _crosstalk_out(link: Link, blocks: Mapping) -> Link:
    """The link with ``blocks`` and no crosstalk, for a noiseless pass: its aggressors out, and each side chain that carries an
    aggressor's own symbols (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`'s ``symbols_of``) silent, its
    transmitter at no swing, so a neighbour's ring on the victim's light sits at its bias (between its two levels, their mean to
    first order); such a link runs under :func:`_quiet_feeds`. A link with no such chain as before, to the bit."""
    blocks = dict(blocks)
    for key in link.feed_symbols:
        first = link.feeds[key][0]
        blocks[first] = blocks[first].small_signal(0.0)
    return dataclasses.replace(link, blocks=blocks, aggressors=[], routes=list(link.routes))


def _quiet_feeds(link: Link):
    """Where a link's side chains carry the symbols of aggressors it no longer has (:func:`_crosstalk_out`), the time domain's own
    hold for them (what its polarity reading runs under: each such chain given its first symbol throughout, its transmitter at no
    swing here, so the symbols move nothing); else no context."""
    from linkelf.engines.timedomain.engine import _symbols_held

    return _symbols_held() if link.feed_symbols else contextlib.nullcontext()


@runs_already_tracked                     # a clause's stress, already tracked
def _small_signal_pulse(conf: ConfiguredLink, n_ui: int = 48, k0: int = 8) -> tuple[np.ndarray, float]:
    """The link's small-signal pulse at the sampler's input per unit of symbol level, and the sampler's phase at its peak: two
    noiseless time-domain passes of a swing :data:`_SMALL` of the transmitter's, one with symbol ``k0`` high, their difference over
    the levels' (a link that is not linear is linear about its bias at a small swing; where the CTLE compresses, each pass runs the AC
    coupling's settling first, :func:`~linkelf.system._designs._ctle.settle_first`). Every block quiet, the crosstalk out
    (:func:`_crosstalk_out`), the loop off; where the transmitter drives a switching driver
    (:class:`~linkelf.blocks.analog.SwitchingDriver`), whose output is its rails whatever its input, the small swing is
    the driver's output's, its input at full swing; the peak's
    sample counted from symbol 0 as the sampler counts its phase, with the transmitter's hold's delay put back, and placed
    between the samples by a parabola through the three about the largest."""
    from linkelf.engines.timedomain import TimeDomainEngine

    link = _without_loop(conf).link
    tx = link.blocks["tx"]
    blocks = {n: b.quiet() for n, b in link.blocks.items()}
    quiet_tx = blocks["tx"]
    limiting = [n for n, b in blocks.items() if isinstance(b, SwitchingDriver)]
    if limiting:                       # a switching driver's output is its rails whatever its input: the small swing at its output
        for n in limiting:
            blocks[n] = blocks[n].small_signal(_SMALL)
    else:
        blocks["tx"] = quiet_tx.small_signal(_SMALL)
    blocks["dfe"] = dataclasses.replace(blocks["dfe"], train_ui=None)
    q = dataclasses.replace(conf, link=_crosstalk_out(link, blocks))
    m = int(tx.timebase.samples_per_ui)
    rec = (Probe("sampler", point="in", kind="waveform"),)
    # a CTLE that compresses: the AC coupling settled first, the samples counted from after it
    pre = settle_first(link, _train_ui(_profile(conf.profile), 1.0 / tx.timebase.ui_s))
    runs = []
    for high in (False, True):
        sym = np.zeros(pre + n_ui, dtype=int)
        if high:
            sym[pre + k0] = 1
        with _quiet_feeds(q.link):
            r = TimeDomainEngine().run(q, Stimulus("symbols", symbols=sym), pre + n_ui, record=rec, seed=0, skip_ui=0)
        first, y = r.values["inputs"]["sampler"]
        cut = max(pre * m - int(first), 0)
        runs.append((int(first) + cut - pre * m, np.asarray(y, dtype=float)[cut:]))
    (s0, y0), (_, y1) = runs
    pulse = (np.asarray(y1, dtype=float) - np.asarray(y0, dtype=float)) / (2.0 * _SMALL)
    shift = int(tx.delay_samples) - int(quiet_tx.delay_samples)
    k = int(np.argmax(pulse))
    frac = 0.0
    if 0 < k < pulse.size - 1:                 # the peak between the samples, a parabola through the three about it
        a, b, c = pulse[k - 1], pulse[k], pulse[k + 1]
        den = a - 2.0 * b + c
        frac = float(np.clip(0.5 * (a - c) / den, -0.5, 0.5)) if den < 0 else 0.0
    return pulse, float(int(s0) + k + shift - k0 * m) + frac


@runs_already_tracked                     # a clause's stress, already tracked
def _fit(conf: ConfiguredLink, settings: Mapping, n_taps: int, b_max: float, offset_ui: float = 0.0) -> dict:
    """The DFE's settings from a noiseless time-domain pass (every block quiet, the crosstalk out, :func:`_crosstalk_out`, the loop out,
    the DFE's taps at 0 and its training off) of random symbols at ``settings``, the sampler moved by ``offset_ui`` (the loop's lock): the slicer's input after the AC
    coupling has settled, fitted by least squares to the symbols' levels, c + sum_j b_j a_(k-j) from :data:`_FIT_PRE_UI` before
    the cursor to :data:`_FIT_POST_UI` after it (what a DFE that adapts converges to, the linear part of a link that is not linear);
    the levels +-b_0, the threshold c, the taps b_j / b_0 each limited to b_max."""
    from linkelf.engines.timedomain import TimeDomainEngine

    at = _at(_without_loop(conf), {**_zero_dfe(n_taps, settings)})
    link = at.link
    tx = link.blocks["tx"]
    m = int(tx.timebase.samples_per_ui)
    blocks = {n: b.quiet() for n, b in link.blocks.items()}
    shift = int(tx.delay_samples) - int(blocks["tx"].delay_samples)          # 0: the hold's delay stays
    blocks["sampler"] = dataclasses.replace(blocks["sampler"], phase_samples=float(link.blocks["sampler"].phase_samples) - shift
                                            + float(offset_ui) * m)
    blocks["dfe"] = dataclasses.replace(blocks["dfe"], train_ui=None)
    q = dataclasses.replace(at, link=_crosstalk_out(link, blocks))
    settle = _train_ui(_profile(conf.profile), 1.0 / tx.timebase.ui_s)
    total = settle + _FIT_READ_UI
    with _quiet_feeds(q.link):
        r = TimeDomainEngine().run(q, Stimulus("random"), total, record=("dfe",), seed=_FIT_SEED, skip_ui=0)
    x0, y = r.values["outputs"]["dfe"]
    y = np.asarray(y, dtype=float)
    a = P.pam_levels(2)[np.asarray(r.values["symbols"], dtype=int)]
    k = np.arange(max(int(x0), settle) + _FIT_POST_UI, min(int(x0) + y.size, a.size) - _FIT_PRE_UI)   # sample of UI k: symbol k's
    lags = np.arange(-_FIT_PRE_UI, _FIT_POST_UI + 1)
    design = np.c_[np.ones(k.size), a[k[:, None] - lags[None, :]]]
    beta = np.linalg.lstsq(design, y[k - int(x0)], rcond=None)[0]
    c, cursors = float(beta[0]), beta[1:]
    b0 = float(cursors[_FIT_PRE_UI])
    post = np.asarray((list(cursors[_FIT_PRE_UI + 1:]) + [0.0] * n_taps)[:n_taps], dtype=float)
    return {"dfe.levels_v": b0 * P.pam_levels(2), "dfe.thresholds_v": (c,),
            "dfe.taps": tuple(float(t) for t in np.clip(post / b0, -b_max, b_max))}


def _zero_dfe(n_taps: int, settings: Mapping) -> dict:
    out = dict(settings)
    out["dfe.taps"] = (0.0,) * n_taps
    out.pop("dfe.thresholds_v", None)
    return out


def _grid(profile: Profile, name: str) -> np.ndarray:
    a = np.round(profile_number(profile, name), 12)
    lim = next((v for k, v in profile.limits.items() if k.lower() == name.lower()), None)
    if lim is not None:
        tol = 1e-12 * max(1.0, abs(lim[0]), abs(lim[1]))
        a = a[(a >= lim[0] - tol) & (a <= lim[1] + tol)]
    if a.size == 0:
        raise ProfileConflict(f"{profile.name}: the limit on {name} leaves none of its values")
    return a


def _at_power(conf: ConfiguredLink, settings: Mapping, x_db: float) -> tuple[ConfiguredLink, dict]:
    """The link with its laser's power moved by ``x_db`` and the receiver's levels and threshold with it (they scale as the
    photocurrent does)."""
    k = 10.0 ** (x_db / 10.0)
    eml = conf.link.blocks["eml"]
    s = dict(settings)
    if "dfe.levels_v" in settings:
        s["dfe.levels_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.levels_v"]))
    if settings.get("dfe.thresholds_v") is not None:
        s["dfe.thresholds_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.thresholds_v"]))
    return _replaced(conf, {"eml": dataclasses.replace(eml, power_dbm=float(eml.power_dbm) + x_db)}), s


def _solved(conf: ConfiguredLink, profile: Profile, ctle_index: int) -> dict:
    """The receiver at a CTLE setting with the loop out (module notes): the sampler at the peak of the link's small-signal pulse, the
    DFE fitted there (:func:`_fit`)."""
    n_taps, b_max = int(_number(profile, "N_b")), _number(profile, "b_max")
    at_g = at_settings(_without_loop(conf), {"ctle.index": int(ctle_index)})
    _, phase = _small_signal_pulse(at_g)
    s = {"ctle.index": int(ctle_index), "sampler.phase_samples": float(phase), "dfe.taps": (0.0,) * n_taps}
    s.update(_fit(at_g, s, n_taps, b_max))
    return s


def _count(conf: ConfiguredLink, settings: Mapping, target: float, n_symbols: int, *, seed: int, loop: bool,
           stimulus: Stimulus | None = None, record=(), settle_ui: int | None = None, verdict: bool = False) -> tuple:
    """A time-domain count at ``settings``, after ``settle_ui`` (default the loop's and the DFE's training and 20,000 UI more): the
    loop out (a search's) or closed (``loop``). ``verdict``: a count of few error events takes the link's own dispersion.
    Returns ``(Count, result, settle_ui)``."""
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    at = _at(conf, settings) if loop else _at(_without_loop(conf), {k: v for k, v in settings.items() if k.partition(".")[0] != CDR})
    trained = max(int(getattr(at.link.blocks.get(CDR), "train_ui", None) or 0), int(getattr(at.link.blocks.get("dfe"), "train_ui", None) or 0))
    settle = trained + _TD_AFTER_TRAINING if settle_ui is None else int(settle_ui)
    r = TimeDomainEngine().run(at, Stimulus("random") if stimulus is None else stimulus, int(n_symbols) + settle,
                               mode="closed_loop" if loop else "open_loop", seed=int(seed), skip_ui=settle, record=tuple(record))
    floor = PropagationFloor(at, stimulus, mode="closed_loop" if loop else "open_loop", seed=int(seed), skip_ui=settle) if verdict else None
    return C.counted(r, target, floor=floor), r, settle


def _search(conf: ConfiguredLink, profile: Profile, der_target: float) -> tuple[dict, dict]:
    """The search over the profile's CTLE DC gains (module notes), the loop out: each candidate's receiver solved at the stressed
    point and its errors counted there on the same symbols and noise; the fewest errors kept, a tie to the lower peaking."""
    t0 = time.perf_counter()
    gains = profile_number(profile, "g_DC")
    allowed = set(np.round(_grid(profile, "g_DC"), 12))
    indices = [k for k in range(gains.size) if round(float(gains[k]), 12) in allowed]
    ratio = max(float(der_target), STRESS_FLOOR)
    ref = min(indices, key=lambda k: abs(float(gains[k]) - STRESS_REFERENCE_DB))

    def solve(k, loss):
        c, _ = _at_power(conf, {}, -float(loss))
        return c, _solved(c, profile, k)

    cs = C.counted_search(solve, lambda st, n: _count(st[0], st[1], ratio, n, seed=_SEARCH_SEED, loop=False)[0], indices, ref,
                          ratio, 1, start_db=-3.0)
    loss = cs["loss_db"]
    rows = [{"ctle_index": int(k), "ctle_db": float(gains[k]), "errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval}
            for k, c in cs["rows"].items()]
    best = _ranked(rows)
    chosen = C.choice(cs["rows"], best["ctle_index"])
    chosen["plateau_ctle_db"] = tuple(float(gains[k]) for k in chosen.pop("plateau"))
    _, phase = _small_signal_pulse(at_settings(_without_loop(conf), {"ctle.index": best["ctle_index"]}))
    found = {"ctle.index": best["ctle_index"], "sampler.phase_samples": float(phase), "dfe.taps": (0.0,) * int(_number(profile, "N_b"))}
    found.update(_fit(conf, found, int(_number(profile, "N_b")), _number(profile, "b_max")))
    return found, {"candidates": rows, "ctle_index": best["ctle_index"], "ctle_db": best["ctle_db"], "choice": chosen,
                   "stressed": {"loss_db": loss, "ratio": ratio, "reference_ctle_db": float(gains[ref]),
                                "points": [{"loss_db": q["loss_db"], "via_ctle_db": float(gains[q["via"]]), "trials": q["search"]["trials"]}
                                           for q in cs["points"]], "n_symbols": cs["n_symbols"], "rule": STRESS_RULE},
                   "seconds": time.perf_counter() - t0}


def _ranked(rows: list) -> dict:
    """The search's pick among its rows (``ctle_index``, ``ctle_db``, ``errors``, all counted on the same symbols and noise): the
    fewest errors, a tie going to the lower peaking (the DC gain nearer 0 dB).

    Examples
    --------
    >>> _ranked([{"ctle_index": 3, "ctle_db": -9.0, "errors": 120}, {"ctle_index": 5, "ctle_db": -7.0, "errors": 120}])["ctle_index"]
    5
    >>> _ranked([{"ctle_index": 3, "ctle_db": -9.0, "errors": 119}, {"ctle_index": 5, "ctle_db": -7.0, "errors": 120}])["ctle_index"]
    3
    """
    return min(rows, key=lambda r: (r["errors"], -r["ctle_db"]))


def _with_loop(conf: ConfiguredLink, profile: Profile, settings: Mapping, der_target: float) -> dict:
    """The loop's lock and its detector's gain from the time domain's S-curve with the loop open
    (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, on the DFE's own decisions, after the AC coupling and the training
    have settled), the loop set to them (``pd_gain`` to the gain, its start to the lock), and the DFE fitted again at the lock."""
    from linkelf.engines.timedomain.s_curve import measure_s_curve

    n_taps, b_max = int(_number(profile, "N_b")), _number(profile, "b_max")
    s = dict(settings)
    at = _at(conf, {**s, f"{CDR}.pd_gain": 1.0, f"{CDR}.phase0_ui": 0.0})
    # the S-curve holds the phase still, so the sampler's drifting levels (a frequency offset, spread spectrum) are left out of it:
    # they move the loop's operating point, not the detector's curve about it
    from linkelf.core.noise import jitter as NS

    smp = at.link.blocks["sampler"]
    still = tuple(lv for lv in smp.jitter_extra if not isinstance(lv, (NS.FrequencyOffset, NS.SpreadSpectrum)))
    if len(still) != len(smp.jitter_extra):
        at = _replaced(at, {"sampler": dataclasses.replace(smp, jitter_extra=still)})
    trained = max(int(getattr(at.link.blocks.get(CDR), "train_ui", None) or 0), int(getattr(at.link.blocks.get("dfe"), "train_ui", None) or 0))
    settle = trained + _TD_AFTER_TRAINING
    curve = measure_s_curve(at, Stimulus("random"), settle + _S_CURVE_UI, offsets_ui=_S_CURVE_OFFSETS, skip_ui=settle,
                            seed=_SEARCH_SEED)
    if not math.isfinite(curve.lock_ui):
        raise ProfileConflict(f"{profile.name}: the bang-bang detector's S-curve has no falling crossing at the settings found")
    s.update({f"{CDR}.pd_gain": float(curve.gain), f"{CDR}.phase0_ui": float(curve.lock_ui)})
    s.update(_fit(conf, s, n_taps, b_max, offset_ui=float(curve.lock_ui)))
    s["_s_curve"] = {"offsets_ui": tuple(float(v) for v in curve.offsets_ui), "mean": tuple(float(v) for v in curve.mean),
                     "lock_ui": float(curve.lock_ui), "gain": float(curve.gain)}
    return s


# ------------------------------------------------------------------ the figures, counted

def _counted_run(conf, profile, settings, search, der_target, stimulus, n_symbols, seed, error_propagation,
                 extrapolate: bool = True, settle_ui: int | None = None) -> SystemResult:
    """The design point in the time domain (module notes, "The report"): the loop closed, the errors counted after the training,
    with their 99 % interval and its statement, the verdict against the target, the COM-style margin (the slicer's) from the run's own
    samples, the lock and wander, the bursts."""
    from linkelf.engines.timedomain import TimeDomainEngine

    s_curve = settings.pop("_s_curve", None) if isinstance(settings, dict) else None
    if "dfe.levels_v" not in settings:
        raise ValueError(f"{profile.name}: the design's run at given settings needs the DFE's levels (dfe.levels_v), which its "
                         "slicer margin reads: give a run's settings whole (such as another run's settings), or none for the search")
    at = _at(conf, settings)
    c, r, settle = _count(conf, settings, der_target, n_symbols, seed=seed, loop=True, stimulus=stimulus,
                          record=("dfe", CDR, Probe("sampler", "timing")), settle_ui=settle_ui, verdict=True)
    t_first, timing = r.values.get("observed", {}).get("sampler", {}).get("timing", (0, np.zeros(0)))
    timing = np.asarray(timing, dtype=float)[max(int(settle) - int(t_first), 0):]
    x, sent = C.slicer_samples(r, settle)
    margin = C.slicer_margin(x, sent, settings["dfe.levels_v"], settings.get("dfe.thresholds_v"))
    span = max(len(at.link.blocks["dfe"].taps), 1)
    values = {"target": der_target, "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval,
              "statement": c.text, "dispersion": c.dispersion, "error_ratio": c.verdict, "margin_db": margin["margin_db"],
              "margin": margin, "lock_ui": float(np.mean(timing)) if timing.size else math.nan,
              "wander_ui": float(np.std(timing)) if timing.size else math.nan, "bursts": error_bursts(r, span),
              "power": nrz_optical_power_budget(profile), "seconds": float(r.values.get("seconds", math.nan))}
    if s_curve is not None:
        values["s_curve"] = s_curve
    if error_propagation:
        from linkelf.system._designs.nrz_reference import _known

        kc, _, _ = _count(_known(at), {}, der_target, n_symbols, seed=seed, loop=True, stimulus=stimulus, settle_ui=settle_ui)
        values["error_propagation"] = {"errors_decisions": c.errors, "errors_known": kc.errors, "n_bits_known": kc.n,
                                       "ratio": c.errors / kc.errors if kc.errors else math.nan, "interval_known": kc.interval}
    verdict = c.verdict.verdict
    plain = {k: v for k, v in settings.items() if not str(k).startswith("_")}
    if extrapolate and der_target < C.COUNT_FLOOR:
        # the target no count reaches: the received power at which the count reads 1e-3, 3e-4 and 1e-4, and the line of Q against
        # the received power through them extended to the target's Q (module notes, "The report"): an extrapolation
        stressed = (search or {}).get("stressed")
        e = C.extrapolated(lambda x, n: _count_at_power(conf, plain, profile, None, x, n, seed), der_target, 1,
                           start_db=-float(stressed["loss_db"]) if stressed else -3.0)
        values["extrapolation"] = e
        if e["converged"]:
            lo, hi = (-float(v) for v in reversed(e["x_interval_db"]))
            values["ber_extrapolated"] = float(e["line"]["ber_at_0"])
            values["power_margin_extrapolated_db"] = -float(e["x_db"])
            values["power_margin_extrapolated_interval_db"] = (lo, hi)
            verdict = C.margin_verdict((lo, hi))
        else:
            verdict = "not proven"
        values["verdict_basis"] = ("extrapolation: the target is below what a count reaches, so the verdict reads the power margin "
                                   "the line of Q against the received power through counted points extends to it, with its 99 % "
                                   "interval from those points' counts: a pass where the interval lies above 0 dB, a fail where it "
                                   "lies below, not proven where it holds 0 (the line's own bend at high power is not in the "
                                   "interval)")
    else:
        values["verdict_basis"] = "the count's 99 % bound against the target"
    said = C.search_warnings(search)
    provenance = dataclasses.replace(r.provenance, warnings=(*r.provenance.warnings, *said)) if said else r.provenance
    return _result(values, {}, provenance, verdict, der_target, plain, at, dict(search))


def _count_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float, n_symbols: int,
                    seed: int = 1) -> C.Count:
    """The time domain's count with the laser's power moved by ``x_db`` and the receiver's levels and threshold with it
    (:func:`_at_power`), the loop closed at the run's settings: how the design's receiver follows a change of the received power,
    which :func:`~linkelf.system.link_analysis.optical_sensitivity` takes."""
    c, s = _at_power(conf, {k: v for k, v in settings.items() if not str(k).startswith("_")}, x_db)
    return _count(c, s, max(_number(profile, "DER_0"), STRESS_FLOOR), n_symbols, seed=seed, loop=True)[0]


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    """The settings the profile's search finds (module notes), then the loop's lock."""
    der_target = _number(profile, "DER_0")
    found, _ = _search(conf, profile, der_target)
    out = _with_loop(conf, profile, found, der_target)
    out.pop("_s_curve", None)
    return out


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = _TD_SYMBOLS, settle_ui: int | None = None, seed: int = 1,
         error_propagation: bool = False, extrapolate: bool = True) -> SystemResult:
    """Run the optical NRZ reference link in the time-domain engine and report against its target (module notes); the design's run
    of :func:`~linkelf.system.run.run_system`.

    ``settings`` None: the search finds them (module notes). ``stimulus``: the pattern, default ``Stimulus("PRBS31")``;
    ``n_symbols`` its counted bits; ``settle_ui`` its bits before the count, default the loop's and the DFE's training (eight of the
    AC coupling's time constants) and 20,000 more; ``error_propagation`` as the electrical link's; ``extrapolate`` (default True)
    the verdict against a target no count reaches by the extrapolation (module notes; False: the count's own verdict, "not proven"
    where it holds no error). The receiver's sensitivity and the power margin are
    :func:`~linkelf.system.link_analysis.optical_sensitivity`'s. The statistical engine refuses the link, whose
    curves are not linear.
    """
    from linkelf.engines.statistical.engine import _refuse_curved_link

    p = profile
    if engine.name == "statistical":
        _refuse_curved_link(conf.link)
    if engine.name != "time_domain":
        raise ValueError(f"the optical NRZ reference link runs in the time-domain engine, not {engine.name!r}")
    der_target = _number(p, "DER_0")
    search: dict = {}
    if settings is None:
        found, search = _search(conf, p, der_target)
        settings = _with_loop(conf, p, found, der_target)
    return _counted_run(conf, p, dict(settings), search, der_target, Stimulus("PRBS31") if stimulus is None else stimulus, n_symbols,
                        seed, bool(error_propagation), bool(extrapolate), settle_ui)


def _build(profile: Profile, *, corner=None, part: str = "link", interpolator=None) -> Link:
    """The link of :data:`BUILDER`, its loop's interpolator as the electrical link's (None, ``"illustrative"`` or a
    :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`)."""
    if interpolator == "illustrative":
        from linkelf.profiles.nrz_reference import nrz_reference_interpolator

        interpolator = nrz_reference_interpolator(profile)
    return nrz_optical_reference_link(profile, interpolator=interpolator)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("nrz_optical_reference", _build, variants={"link": {"interpolator": None}}, run=_run,
                  run_options=("stimulus", "n_symbols", "settle_ui", "seed", "error_propagation", "extrapolate"), settings=_found,
                  count_at_power=_count_at_power)
