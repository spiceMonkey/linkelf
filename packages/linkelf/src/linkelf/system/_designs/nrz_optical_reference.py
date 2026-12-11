"""The optical NRZ reference link's builder: an EML over 10 km of single-mode fiber, a photodiode and a TIA, then the electrical NRZ
reference link's receiver (a CTLE, a 14-tap DFE and a bang-bang clock recovery), built from its profile
(:func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile`, 64 GBd by default, which names this builder) and run end to
end in both engines, judged against a bit error ratio target.

Private: the public calls are :func:`~linkelf.system.build.build_link` (the link), :func:`~linkelf.system.run.run_system` (which runs
:data:`BUILDER`'s search and report for a link configured with the profile), :func:`~linkelf.system.link_analysis.optical_sensitivity`
(the receiver sensitivity and the power margin, by :func:`_ber_at_power`) and the clock recovery's
:func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance`. No
compliance verdict, no optical measure of 802.3 (TDECQ, stressed receiver sensitivity), only the bit error ratio against the
profile's ``DER_0``.

The electrical link's statistical side is the stage walk on a packaged channel with a Tx FFE search; an optical link's curves (the
EML's and the photodiode's square law) are not linear, so the statistical engine takes it by its symbol patterns
(:func:`~linkelf.engines.statistical.patterns.pattern_walk`), with its own search and report here. The time-domain side is the
electrical run's, shared.

**The link** (:func:`nrz_optical_reference_link`), from blocks that exist, under the electrical link's names where they are its
blocks (``tx``, ``ctle``, ``sampler``, ``dfe``, ``cdr``), so the loop's wiring and the time-domain path carry over:

- ``tx``: a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels, no FFE, driving the EML at +-A about its bias, its
  jitter Table 93-8's sigma_RJ and A_DD placed from the profile. The design's transmitter moves its edges by its jitter
  (:data:`TX_JITTER_MODE` ``"edge"``), as an EML's driver moves its two-level waveform: each transition moved by its offset, so that
  an isolated bit is shortened or lengthened by its two edges' offsets and the drive keeps its two levels, which the EML's curve maps
  to the launch's two powers. Whole pulses (``"pulse"``, the electrical link's and the standard's model: each symbol's one-UI pulse
  moved by its offset, so that neighbours overlap or leave a gap and the drive takes 0 and +-2A there, which the EML's curve maps
  past its swing) stay available: set the transmitter's ``jitter_mode``. Both engines move the transmitter's symbols, each by its
  own offset, under its mode (:mod:`~linkelf.engines.statistical.patterns`, "The transmitter's jitter"), so that with either mode
  the two engines' error ratios and the clock's jitter transfer agree at the design's jitter. Under edges a dual-Dirac far above the
  design's (0.2 UI, four times A_DD) moves each crossing by its own offset and leaves the bang-bang detector's curve flat about its
  lock, a dead zone in which a time-domain loop wanders more than the loop's linear model holds;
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
decisions can run away. A receiver acquires before it carries data; the statistical engine reads the steady state.

**The search** (:func:`_run` with no settings) runs on the pattern path. At each CTLE setting of the profile's ``g_DC`` (inside its
limits): the sampler at the peak of the link's small-signal pulse (two noiseless time-domain passes of a small swing, as the pattern
path measures its window), a pattern pass with the DFE's taps at 0 whose decision samples, fitted by least squares to the window's
symbols, give the eye's centre c, its half height b_0 and the post-cursors (the DFE's taps, b_j / b_0, each limited to b_max: what a
DFE that adapts converges to, the linear part of a link that is not linear); then the pattern path at those settings, the DFE's
levels +-b_0 and its threshold c, gives the worst margin at the target, and the highest is kept. Then the loop: its lock and its
detector's gain from the pattern path, the loop set to them (``pd_gain`` to the gain, its start to the lock), and the DFE's taps,
levels and threshold fitted again at the lock. The link is judged on the pattern path at the settings found, and both engines run at
them. On the reference design each pattern walk takes about three seconds with the loop out and six with it (the transmitter's
jitter read from passes with its symbols moved), the search some 70 seconds (``search["seconds"]``).

**The report against the target** (a :class:`~linkelf.system.run.SystemResult` with its ``verdict``, ``target`` and ``search``):

- the statistical engine (the pattern path): ``ber`` at the operating point, ``margin_db`` (the worst side of the eye's margin at the
  target, in dB), the levels and threshold, the loop (``clock``, a :class:`~linkelf.engines.statistical.patterns.PatternClock`: its
  lock, gain and the jitter it leaves), the noise budget per level and ``power`` (:func:`nrz_optical_power_budget`: the launch's and
  the received OMA and average power). :func:`~linkelf.system.link_analysis.optical_sensitivity` adds the received power at which the
  bit error ratio is the target (``sensitivity``: the laser's power moved and the receiver's levels with it, as a receiver that adapts
  holds them, by a secant on the Q factor against the received power; ``rx_power_at_target_dbm``, ``rx_oma_at_target_dbm`` and
  ``power_margin_db``, the received power over it);
- the time domain: as the electrical link's run: the bit errors of a closed-loop run of PRBS31 counted after the loop and the AC
  coupling have settled, their two-sided 99 % interval and verdict, the eye at the sampling instant, the lock and wander, the bursts
  and, asked, the DFE's error propagation.
"""

from __future__ import annotations

import dataclasses
import math
import time
from typing import Mapping

import numpy as np

from linkelf.blocks import (ClockRecovery, DecisionFeedback, Eml, Link, OpticalAttenuator, PamTransmitter, Photodetector, Sampler,
                            SingleModeFiber, Tia)
from linkelf.blocks.analog import Ctle, CtleStage
from linkelf.blocks.base import Probe
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.core.operators import distributions as P
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.signal.optical.field import dbm_to_w
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.base import Provenance
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.nrz_reference import nrz_optical_reference_profile, profile_number
from linkelf.system.config import ConfiguredLink, at_settings
from linkelf.system._designs import Builder
from linkelf.system._designs.nrz_reference import CDR, _at, _result, _time_domain, _without_loop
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
#: the received power's search: the Q factor within this fraction of the target's, at most this many pattern walks
_Q_RTOL, _POWER_WALKS = 1e-3, 10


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
        path, ``cdr`` routed to the sampler: the CTLE at its first DC gain, the sampler where the link's delays put a symbol's middle,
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
    rin = _value(p, "eml_rin_db_per_hz")
    bias = _number(p, "eml_bias_v")
    eml = Eml("eml", tb, curve=_eml_curve(p, (bias - budget["swing_v"], bias + budget["swing_v"])),
              chirp_alpha=_number(p, "eml_chirp_alpha"), bias_v=bias,
              bandwidth_hz=_pole(_value(p, "eml_bandwidth_hz")), power_dbm=float(10 * np.log10(budget["laser_w"] * 1e3)),
              wavelength_nm=lam, linewidth_hz=_number(p, "eml_linewidth_hz"), rin_db_per_hz=None if rin is None else float(rin))
    fiber = SingleModeFiber("fiber", tb, length_m=_number(p, "fiber_length_m"), attenuation_db_per_km=_number(p, "fiber_attenuation_db_per_km"),
                            zero_dispersion_wavelength_nm=_number(p, "fiber_zero_dispersion_wavelength_nm"),
                            zero_dispersion_slope_ps_per_nm2_km=_number(p, "fiber_zero_dispersion_slope_ps_per_nm2_km"), wavelength_nm=lam)
    pd = Photodetector("pd", tb, responsivity_a_per_w=_number(p, "pd_responsivity_a_per_w"), bandwidth_hz=_pole(_value(p, "pd_bandwidth_hz")),
                       dark_current_a=_number(p, "pd_dark_current_a"), shot_noise=bool(_value(p, "pd_shot_noise")))
    tia = Tia("tia", tb, z_t_ohm=_number(p, "tia_z_t_ohm"), bandwidth_hz=_pole(_value(p, "tia_bandwidth_hz")),
              noise_a_per_rthz=_number(p, "tia_noise_a_per_rthz"))
    g = profile_number(p, "g_DC")
    n = g.size
    ctle = Ctle("ctle", tb, main=CtleStage(np.full(n, _number(p, "f_z") * 1e9), np.full(n, _number(p, "f_p1") * 1e9),
                                           np.full(n, _number(p, "f_p2") * 1e9), g), discretization="bilinear")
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
    link = Link.chain(tx, eml, fiber, OpticalAttenuator("connections", loss_db=_number(p, "connection_loss_db")), pd, tia,
                      SlowCorner("ac", _ac_coupling(p), tb), ctle, sampler, dfe)
    update, latency = int(_number(p, "cdr_update_ui")), int(_number(p, "cdr_latency_ui"))
    kp, ki = loop_gains(_number(p, "cdr_bandwidth_hz"), f_b, update, damping=_number(p, "cdr_damping"))
    steps = _number(p, "cdr_pi_steps_per_ui")
    if interpolator is not None and not math.isclose(float(interpolator.steps_per_ui), steps, rel_tol=1e-12):
        raise ProfileConflict(f"{p.name}: the interpolator has {interpolator.steps_per_ui:g} steps per UI, the profile's "
                              f"cdr_pi_steps_per_ui {steps:g}")
    link.blocks[CDR] = ClockRecovery(CDR, tb, kp=kp, ki=ki, detector="bb", update_ui=update, latency_ui=latency, n_levels=2,
                                     pi_steps_per_ui=None if interpolator is not None else steps, interpolator=interpolator,
                                     observe="dfe", train_ui=train)
    link.add_route(CDR, "sampler", "timing", latency)
    return link


# ------------------------------------------------------------------ the search on the pattern path

def _replaced(conf: ConfiguredLink, blocks: Mapping) -> ConfiguredLink:
    out = dict(conf.link.blocks)
    out.update(blocks)
    return dataclasses.replace(conf, link=dataclasses.replace(conf.link, blocks=out, aggressors=list(conf.link.aggressors),
                                                              routes=list(conf.link.routes)))


def _small_signal_pulse(conf: ConfiguredLink, n_ui: int = 48, k0: int = 8) -> tuple[np.ndarray, float]:
    """The link's small-signal pulse at the sampler's input per unit of symbol level, and the sampler's phase at its peak: two
    noiseless time-domain passes of a swing :data:`_SMALL` of the transmitter's, one with symbol ``k0`` high, their difference over
    the levels' (a link that is not linear is linear about its bias at a small swing). Every block quiet, the loop off; the peak's
    sample counted from symbol 0 as the sampler counts its phase, with the transmitter's jittered hold's delay put back, and placed
    between the samples by a parabola through the three about the largest."""
    from linkelf.engines.timedomain import TimeDomainEngine

    link = _without_loop(conf).link
    tx = link.blocks["tx"]
    blocks = {n: b.quiet() for n, b in link.blocks.items()}
    quiet_tx = blocks["tx"]
    blocks["tx"] = quiet_tx.small_signal(_SMALL)
    blocks["dfe"] = dataclasses.replace(blocks["dfe"], train_ui=None)
    q = dataclasses.replace(conf, link=dataclasses.replace(link, blocks=blocks, aggressors=[], routes=list(link.routes)))
    m = int(tx.timebase.samples_per_ui)
    rec = (Probe("sampler", point="in", kind="waveform"),)
    runs = []
    for high in (False, True):
        sym = np.zeros(n_ui, dtype=int)
        if high:
            sym[k0] = 1
        r = TimeDomainEngine().run(q, Stimulus("symbols", symbols=sym), n_ui, record=rec, seed=0, skip_ui=0)
        runs.append(r.values["inputs"]["sampler"])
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


def _fit(result, n_taps: int, b_max: float) -> dict:
    """The DFE's settings from a pattern pass with its taps at 0: the decision samples (the mean over the jitter's instants) fitted by
    least squares to the window's symbols' levels, c + sum_j b_j a_(k-j); the levels +-b_0, the threshold c, the taps b_j / b_0 each
    limited to b_max (beyond the exact part of a split window, the small-signal cursors)."""
    s, w = result.samples, result.window
    a = P.pam_levels(2)[np.asarray(s["symbols"], dtype=int)]
    y = np.mean(np.asarray(s["values"], dtype=float), axis=1)
    beta = np.linalg.lstsq(np.c_[np.ones(y.size), a], y, rcond=None)[0]
    c, cursors = float(beta[0]), beta[1:]
    b0 = float(cursors[w.exact_pre])
    post = list(cursors[w.exact_pre + 1:])
    if len(post) < n_taps:                       # the far cursors, small-signal, of a split window
        ss = np.asarray(w.cursors_v, dtype=float)
        scale = b0 / float(ss[w.pre])
        post += list(ss[w.pre + 1 + len(post): w.pre + 1 + n_taps] * scale)
    post = np.asarray((post + [0.0] * n_taps)[:n_taps], dtype=float)
    return {"dfe.levels_v": b0 * P.pam_levels(2), "dfe.thresholds_v": (c,),
            "dfe.taps": tuple(float(t) for t in np.clip(post / b0, -b_max, b_max))}


def _zero_dfe(n_taps: int, settings: Mapping) -> dict:
    out = dict(settings)
    out["dfe.taps"] = (0.0,) * n_taps
    out.pop("dfe.thresholds_v", None)
    return out


def _walk(conf: ConfiguredLink, settings: Mapping, der_target: float):
    from linkelf.engines.statistical.patterns import pattern_walk

    return pattern_walk(_at(conf, settings), der_target=der_target)


def _grid(profile: Profile, name: str) -> np.ndarray:
    a = np.round(profile_number(profile, name), 12)
    lim = next((v for k, v in profile.limits.items() if k.lower() == name.lower()), None)
    if lim is not None:
        tol = 1e-12 * max(1.0, abs(lim[0]), abs(lim[1]))
        a = a[(a >= lim[0] - tol) & (a <= lim[1] + tol)]
    if a.size == 0:
        raise ProfileConflict(f"{profile.name}: the limit on {name} leaves none of its values")
    return a


def _search(conf: ConfiguredLink, profile: Profile, der_target: float) -> tuple[dict, dict]:
    """The search over the profile's CTLE DC gains on the pattern path (module notes), the loop out: the settings of the highest
    worst margin at the target."""
    t0 = time.perf_counter()
    n_taps, b_max = int(_number(profile, "N_b")), _number(profile, "b_max")
    gains = profile_number(profile, "g_DC")
    allowed = set(np.round(_grid(profile, "g_DC"), 12))
    plain = _without_loop(conf)
    best, rows = (-math.inf, None, None), []
    for g in (k for k in range(gains.size) if round(float(gains[k]), 12) in allowed):
        at_g = at_settings(plain, {"ctle.index": g})
        _, phase = _small_signal_pulse(at_g)
        s = {"ctle.index": g, "sampler.phase_samples": float(phase), "dfe.taps": (0.0,) * n_taps}
        s.update(_fit(_walk(plain, s, der_target), n_taps, b_max))
        r = _walk(plain, s, der_target)
        rows.append({"ctle_db": float(gains[g]), "phase_samples": float(phase), "margin_db": float(r.margin_db), "ber": float(r.ber)})
        if r.margin_db > best[0]:
            best = (float(r.margin_db), s, g)
    com, settings, g = best
    if settings is None:
        raise ProfileConflict(f"{profile.name}: no CTLE setting of its range left an eye")
    return settings, {"candidates": len(rows), "best_margin_db": com, "ctle_db": float(gains[g]), "rows": rows,
                      "seconds": time.perf_counter() - t0}


def _with_loop(conf: ConfiguredLink, profile: Profile, settings: Mapping, der_target: float) -> dict:
    """The loop's lock and its detector's gain from the pattern path, the loop set to them, and the DFE fitted again at the lock."""
    n_taps, b_max = int(_number(profile, "N_b")), _number(profile, "b_max")
    s = dict(settings)
    r = _walk(conf, {**s, f"{CDR}.pd_gain": 1.0, f"{CDR}.phase0_ui": 0.0}, der_target)
    s.update({f"{CDR}.pd_gain": float(r.clock.gain), f"{CDR}.phase0_ui": float(r.clock.lock_ui)})
    s.update(_fit(_walk(conf, _zero_dfe(n_taps, s), der_target), n_taps, b_max))
    return s


# ------------------------------------------------------------------ the statistical figures

def _at_power(conf: ConfiguredLink, settings: Mapping, x_db: float) -> tuple[ConfiguredLink, dict]:
    """The link with its laser's power moved by ``x_db`` and the receiver's levels and threshold with it (they scale as the
    photocurrent does)."""
    k = 10.0 ** (x_db / 10.0)
    eml = conf.link.blocks["eml"]
    s = dict(settings)
    s["dfe.levels_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.levels_v"]))
    if settings.get("dfe.thresholds_v") is not None:
        s["dfe.thresholds_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.thresholds_v"]))
    return _replaced(conf, {"eml": dataclasses.replace(eml, power_dbm=float(eml.power_dbm) + x_db)}), s


def _statistical(conf, profile, settings, search, der_target) -> SystemResult:
    r = _walk(conf, settings, der_target)
    power = nrz_optical_power_budget(profile)
    values = {"target": der_target, "ber": float(r.ber), "ser": float(r.ser), "margin_db": float(r.margin_db), "levels_v": r.levels_v,
              "thresholds_v": r.thresholds_v, "margins": r.margins, "clock": r.clock,
              "jitter_ui": None if r.clock is None else r.clock.jitter_ui, "noise_v": dict(r.budget), "power": power, "patterns": r}
    budget = {k: float(np.max(v)) for k, v in r.budget.items()}
    prov = Provenance(engine="statistical", warnings=tuple(r.warnings), config=_at(conf, settings).record)
    return _result(values, budget, prov, "pass" if r.ber <= der_target else "fail", der_target, dict(settings),
                   _at(conf, settings), dict(search))




def _ber_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float) -> float:
    """The pattern path's bit error ratio with the laser's power moved by ``x_db`` and the receiver's levels and threshold with it
    (:func:`_at_power`), at the profile's target: how the design's receiver follows a change of the received power, which
    :func:`~linkelf.system.link_analysis.optical_sensitivity` takes."""
    c, s = _at_power(conf, settings, x_db)
    return float(_walk(c, s, _number(profile, "DER_0")).ber)


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    """The settings the profile's search finds on the pattern path (module notes), then the loop's lock."""
    der_target = _number(profile, "DER_0")
    found, _ = _search(conf, profile, der_target)
    return _with_loop(conf, profile, found, der_target)


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = _TD_SYMBOLS, settle_ui: int | None = None, seed: int = 1,
         error_propagation: bool = False) -> SystemResult:
    """Run the optical NRZ reference link in an engine and report against its target (module notes); the design's run of
    :func:`~linkelf.system.run.run_system`.

    ``settings`` None: the search on the pattern path finds them (module notes), whichever the engine. ``stimulus``: the time
    domain's pattern, default ``Stimulus("PRBS31")``; ``n_symbols`` its counted bits; ``settle_ui`` its bits before the count,
    default the loop's and the DFE's training (eight of the AC coupling's time constants) and 20,000 more; ``error_propagation`` as
    the electrical link's. The receiver's sensitivity and the power margin are
    :func:`~linkelf.system.link_analysis.optical_sensitivity`'s.
    """
    p = profile
    if engine.name not in ("statistical", "time_domain"):
        raise ValueError(f"the optical NRZ reference link runs in the statistical or the time-domain engine, not {engine.name!r}")
    der_target = _number(p, "DER_0")
    search: dict = {}
    if settings is None:
        found, search = _search(conf, p, der_target)
        settings = _with_loop(conf, p, found, der_target)
    if engine.name == "statistical":
        return _statistical(conf, p, dict(settings), search, der_target)
    if settle_ui is None:
        trained = max(int(getattr(conf.link.blocks.get(CDR), "train_ui", None) or 0),
                      int(getattr(conf.link.blocks.get("dfe"), "train_ui", None) or 0))
        settle_ui = trained + _TD_AFTER_TRAINING
    return _time_domain(conf, dict(settings), search, der_target, engine, Stimulus("PRBS31") if stimulus is None else stimulus,
                        n_symbols, settle_ui, seed, propagation=bool(error_propagation))


def _build(profile: Profile, *, corner=None, part: str = "link", interpolator=None) -> Link:
    """The link of :data:`BUILDER`, its loop's interpolator as the electrical link's (None, ``"illustrative"`` or a
    :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`)."""
    if interpolator == "illustrative":
        from linkelf.profiles.nrz_reference import nrz_reference_interpolator

        interpolator = nrz_reference_interpolator(profile)
    return nrz_optical_reference_link(profile, interpolator=interpolator)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("nrz_optical_reference", _build, variants={"link": {"interpolator": None}}, run=_run,
                  run_options=("stimulus", "n_symbols", "settle_ui", "seed", "error_propagation"), settings=_found,
                  ber_at_power=_ber_at_power)
