"""The NRZ reference link's builder: 25.78125 Gb/s over a backplane with a CTLE, a DFE and a bang-bang clock recovery, built from its
profile (:func:`~linkelf.profiles.nrz_reference.nrz_reference_profile`, which names this builder) and run end to end in both engines,
judged against a bit error ratio target.

Private: the public calls are :func:`~linkelf.system.build.build_link` (the link), :func:`~linkelf.system.run.run_system` (which
runs :data:`BUILDER`'s search and report for a link configured with the profile) and the generic analyses of
:mod:`~linkelf.system.link_analysis`. No compliance verdict: only the bit error ratio against the profile's target, ``DER_0``.

**The link** (:func:`nrz_reference_link`), from blocks that exist, named as a sheet's reference link names them
(:func:`~linkelf.system.reference.reference_link`) so that the profile's noise lands where it is declared:

- ``tx``: a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels at A_v, its Tx FFE of c(-1), c(0), c(1), its jitter
  as a driver's edges move (``jitter_mode="edge"`` at ``jitter_point="symbol"``, stated; ``jitter_mode="pulse"`` is the standard's
  model, a whole pulse moved per symbol) and its noise per symbol, both placed from the profile;
- ``channel``: a :class:`~linkelf.blocks.channel.PackagedChannel` (:func:`nrz_reference_channel`): the device packages of Annex 93A
  closed by the die terminations R_d, the receiver's filter H_r, and between the packages either a synthetic backplane or a
  Touchstone file with its crosstalk files; each crosstalk path its own transmitter at A_fe or A_ne;
- ``ctle``: the CTLE of Equation (93A-22) with Table 93-8's 13 DC gains, discretized as the statistical engine applies it;
- the receiver's noise eta_0 |H_r|^2 at the CTLE's input, placed by :func:`~linkelf.system.config.configure`;
- ``sampler``: a :class:`~linkelf.blocks.receiver.Sampler` whose phase a clock recovery steers, with edge samples, its clock's own
  jitter and offset placed from the profile;
- ``dfe``: a :class:`~linkelf.blocks.receiver.DecisionFeedback` of N_b taps on two levels;
- ``cdr``: a :class:`~linkelf.blocks.clock.digital.DigitalCdr`, bang-bang on the DFE's decisions, two levels, second order, at the
  profile's bandwidth, update interval, latency and phase interpolator (an ideal one of the profile's step, or the profile's
  illustrative table, :func:`~linkelf.profiles.nrz_reference.nrz_reference_interpolator`, the variant ``interpolator="illustrative"``).

**The synthetic channel** (:func:`nrz_reference_channel` with no files): a differential line of the COM sheets' host board model
(:data:`LINE`) :data:`SYNTHETIC_LENGTH_MM` long, between the two packages, so that the link runs anywhere; with the packages of the
Test 2 length (30 mm), the dies and H_r it loses 26.5 dB at f_b / 2, a lossy 100GBASE-KR4 backplane, inside the insertion loss
93.9.2 recommends (Equation (93-6), some 35 dB at 12.89 GHz). Its crosstalk is illustrative, not a measured coupling: a far-end
path of a series capacitor of :data:`FEXT_COUPLING_F` before the same line, and a near-end path of :data:`NEXT_COUPLING_F` before a
:data:`NEXT_LENGTH_MM` line, each a capacitive coupling that rises 20 dB a decade.

**The search** (:func:`_run` with no settings), in the statistical engine, as the annex's search runs: every Tx FFE of the profile's
ranges whose cursor c(0) = 1 - |c(-1)| - |c(1)| is at least the floor c(0), at every CTLE DC gain of g_DC, the link walked at each
(:func:`~linkelf.engines.statistical.walk.walk`) with its loop left out, the sampling instant at the equalized pulse's peak, the
DFE's taps from the pulse there (zero forcing, each limited to b_max) and each far-end aggressor's Tx FFE at the victim's; the setting
of the highest slicer margin is kept (nothing is screened: a figure of merit after Equation (93A-36) ranks this link's settings no
better than chance at DER_0 1e-12). Then the clock recovery: the walk with the loop gives its lock and its detector's gain, the loop's
``pd_gain`` is set to that gain (so it runs at its designed bandwidth) and its start to the lock, the DFE's taps are taken again at
the lock, and each crosstalk path's delay is set so that a time-domain run samples it at its worst phase, the reference link's
worst-case crosstalk phase. The search and the loop read the paths with their delays left out, at their worst, and the delay puts
that phase at the victim's instant, both transmitters' jittered holds counted; the walk at those settings, reading the paths where
the delays put them (``crosstalk_phase="stated"``; the same phases, the worst), is the statistical figure. Both engines run at the
settings found.

**The report against the target** (a :class:`~linkelf.system.run.SystemResult` with its ``verdict``, ``target`` and ``search``):

- the statistical engine: the bit error ratio at the sampling instant (:func:`~linkelf.system.link_analysis.walk_ber`: the walk's
  interference, crosstalk and dual-Dirac jitter as its binned PDF, its Gaussian terms in closed form, both sides of the threshold),
  the eye's height and width at the target from its BER contour (the eye scan of :mod:`~linkelf.engines.statistical.eye` on the
  walked pulse at the loop's jitter), the bathtub (the bit error ratio across the UI at the threshold, and across the threshold at
  the sampling instant), the slicer margin at DER_0, the loop's lock and its jitter as the walk takes them (the orbit under the
  clock's offset), and a verdict: ``"pass"`` when the bit error ratio is at most the target, ``"fail"`` otherwise;
- the time domain: a closed-loop run of PRBS31 (the pattern's period, 2^31 - 1 bits, longer than any run, so its data are as random
  as the link sees them), the bit errors counted after the loop has settled, the bit error ratio with its two-sided 99 % interval
  (widened by the count's own ``dispersion`` where the DFE makes errors in bursts;
  :func:`~linkelf.core.analysis.measure.clustered_interval`) and the verdict of :func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict` against the target (at 1e-12 a run
  proves a fail, never a pass: a pass needs some 4.6e12 bits with no error), the eye at the sampling instant (the slicer's input by
  decided level: its inner edges at the counted ratio), the loop's lock and wander (the mean and the RMS of its phase), its errors'
  bursts (:func:`~linkelf.system.link_analysis.error_bursts`) and, asked (``error_propagation=True``), the DFE's error propagation,
  which the walk does not model.

The transmitter's jitter is read as the time domain moves it (:func:`~linkelf.system.link_analysis.moved_jitter`), each pulse where
its offset puts it, where Annex 93A takes the slope at the unmoved instant; the slicer margin keeps the annex's terms. The clock
recovery's jitter transfer and tolerance on this link are the generic
:func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance`, the
tolerance against the profile's mask (:func:`~linkelf.profiles.nrz_reference.nrz_jtol_mask`, an illustrative one).
"""

from __future__ import annotations

import dataclasses
import math
from typing import Mapping

import numpy as np

from linkelf.blocks.channel import PackagedChannel, Crosstalk
from linkelf.blocks.link import Link
from linkelf.blocks.network import BoardNetwork, NetworkGroup, series_c
from linkelf.blocks.clock import DigitalCdr
from linkelf.blocks.receiver import DecisionFeedback, Sampler
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis.interference_tolerance import error_ratio_verdict
from linkelf.core.operators import distributions as P
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.types import Stimulus
from linkelf.engines.base import Provenance
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import design_profile
from linkelf.profiles.nrz_reference import nrz_reference_profile, profile_number
from linkelf.system._designs._ctle import at_circuit_level
from linkelf.system._designs import Builder
from linkelf.system.config import ConfiguredLink, at_settings
from linkelf.system.link_analysis import error_bursts, walk_ber
from linkelf.system.run import SystemResult
from linkelf.system.reference import (ChannelFiles, _channel_settings, _crosstalk_lead, _ctle, _die_ports, _path, _row_of, _rx_filter,
                                      _sheet_timebase, packaged_channel, sheet_parameters, sheet_rules)

__all__: list[str] = []

#: the synthetic backplane's line: the COM sheets' host board model of 802.3ck and P802.3dj (board_tl_gamma0_a1_a2, board_tl_tau,
#: board_Z_c), ``{"gamma_coeffs_per_mm", "tau_ns_per_mm", "z_c_ohm"}``
LINE = {"gamma_coeffs_per_mm": (0.0, 3.8206e-4, 9.5909e-5), "tau_ns_per_mm": 5.790e-3, "z_c_ohm": 100.0}
#: the synthetic backplane's length, mm (26.5 dB at f_b / 2 with the Test 2 packages, the dies and H_r)
SYNTHETIC_LENGTH_MM = 830.0
#: the series capacitor of the synthetic far-end crosstalk path, F (illustrative)
FEXT_COUPLING_F = 4e-15
#: the series capacitor of the synthetic near-end crosstalk path, F (illustrative)
NEXT_COUPLING_F = 1e-15
#: the near-end crosstalk path's line, mm
NEXT_LENGTH_MM = 50.0
#: the clock recovery block's name
CDR = "cdr"
#: what a sheet's reader needs beside the profile's values, which are not the design's: no board beside the channel, an output folder
_READER = {"Include PCB": 0, "RESULT_DIR": "./"}
#: the time domain's default run: symbols counted, and the symbols before the count (the loop's settling)
_TD_SYMBOLS, _TD_SETTLE = 1_000_000, 20_000


def _profile(profile) -> Profile:
    return nrz_reference_profile() if profile is None else profile


def _parameters(profile: Profile):
    """The profile's values read as a COM sheet reads them (with :data:`_READER`), with what follows from them."""
    try:
        return sheet_parameters(profile.apply(design_profile("reader", values=_READER)))
    except Exception as e:  # noqa: BLE001 - the reader's own message names the entry
        raise ProfileConflict(f"{profile.name}: its values do not read as a COM sheet's: {e}") from e


def _number(profile: Profile, name: str) -> float:
    return float(profile_number(profile, name)[0])


def nrz_reference_channel(profile: Profile | None = None, files: ChannelFiles | None = None, *, package_case: int = 2,
                          length_mm: float = SYNTHETIC_LENGTH_MM, crosstalk: bool = True) -> PackagedChannel:
    """The reference link's channel: the device packages of Annex 93A, the dies, H_r, and a synthetic backplane or Touchstone files.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.nrz_reference.nrz_reference_profile`.
    files : ChannelFiles, optional
        A through file and its crosstalk files (``.s4p``), read as a COM sheet reads them
        (:func:`~linkelf.system.reference.packaged_channel`). None: the synthetic backplane (module notes).
    package_case : int, default 2
        Which of the profile's ``z_p select`` cases, counted from 1: 1 is Table 93-8's Test 1 (12 mm), 2 its Test 2 (30 mm), the
        longer package, at which the design is judged.
    length_mm : float, default :data:`SYNTHETIC_LENGTH_MM`
        The synthetic backplane's length; with ``files``, not used.
    crosstalk : bool, default True
        False: the synthetic backplane alone, no crosstalk path; with ``files``, not used (give no crosstalk files).

    Returns
    -------
    PackagedChannel
        Named ``"channel"``, at the package case, H_r inside it (:class:`~linkelf.blocks.channel.RxFilter`).

    Raises
    ------
    ProfileConflict
        A profile whose values do not read as a COM sheet's.

    Examples
    --------
    >>> ch = nrz_reference_channel()
    >>> round(float(-20 * np.log10(abs(ch.linear([25.78125e9 / 2]).h[0]))), 1), [c.kind for c in ch.crosstalk]
    (26.5, ['fext', 'next'])
    """
    p = _profile(profile)
    par = _parameters(p)
    tb = _sheet_timebase(par)
    row = _row_of(par, package_case)
    if files is not None:
        return packaged_channel(par, files, tb, package_case=row)
    line = dict(gamma_coeffs_per_mm=LINE["gamma_coeffs_per_mm"], tau_ns_per_mm=LINE["tau_ns_per_mm"], z0_ohm=par.file.z0_ohm)
    backplane = BoardNetwork("backplane", float(length_mm), LINE["z_c_ohm"], **line)
    paths = ()
    if crosstalk:
        fext = NetworkGroup("fext_coupling_1", (series_c("fext_c_1", FEXT_COUPLING_F, par.file.z0_ohm),
                                                BoardNetwork("fext_line_1", float(length_mm), LINE["z_c_ohm"], **line)))
        nxt = NetworkGroup("next_coupling_2", (series_c("next_c_2", NEXT_COUPLING_F, par.file.z0_ohm),
                                               BoardNetwork("next_line_2", NEXT_LENGTH_MM, LINE["z_c_ohm"], **line)))
        paths = (Crosstalk(_path(par, fext, "fext", "_1", 2, row), "fext"), Crosstalk(_path(par, nxt, "next", "_2", 2, row), "next"))
    source, load = _die_ports(par)
    rules = sheet_rules(par)
    f_hz = np.arange(0.0, par.signal.f_baud_hz * par.signal.samples_per_ui / 2 + 1.0, float(par.file.delta_f_hz))
    return PackagedChannel("channel", _path(par, backplane, "thru", "", 2, row), paths, source, load, rules=rules, timebase=tb,
                      package_case=row, rx_filter=_rx_filter(par), f_hz=f_hz, **_channel_settings(par, rules))


def nrz_reference_link(profile: Profile | None = None, channel: PackagedChannel | None = None, *, package_case: int = 2,
                       interpolator=None) -> Link:
    """The NRZ reference link of the profile, on a channel, at neutral settings (module notes).

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.nrz_reference.nrz_reference_profile`.
    channel : PackagedChannel, optional
        Default :func:`nrz_reference_channel` of the profile, synthetic, at ``package_case``.
    package_case : int, default 2
        As :func:`nrz_reference_channel`: the transmitters' amplitudes are those of the case.
    interpolator : PhaseInterpolator, optional
        The clock recovery's phase interpolator with its code-to-phase table
        (:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`; :func:`nrz_reference_interpolator` gives an
        illustrative one), in place of the profile's ``cdr_pi_steps_per_ui`` alone, an ideal interpolator of that step; its step is
        the profile's. None, the default: the profile's step alone.

    Returns
    -------
    Link
        Blocks ``tx``, ``channel``, ``ctle``, ``sampler``, ``dfe`` on the through path, ``cdr`` routed to the sampler, and each
        crosstalk path's ``tx_<i>``, ``delay_<i>`` and ``xt_<i>``: the Tx FFE at its cursor alone, the CTLE at its first DC gain, the
        sampler one UI after the channel's delay, the DFE's taps 0, the loop's detector gain 1. :func:`run_nrz_reference` sets them.
        Configure it with the profile (:func:`~linkelf.system.config.configure`), which places its noise.

    Raises
    ------
    ProfileConflict
        As :func:`nrz_reference_channel`, or an interpolator whose step is not the profile's ``cdr_pi_steps_per_ui``.

    Examples
    --------
    >>> link = nrz_reference_link()
    >>> link.through, sorted(a.name for a in link.aggressors)
    (('tx', 'channel', 'ctle', 'sampler', 'dfe'), ['fext_1', 'next_2'])
    >>> link.blocks["cdr"].detector, link.blocks["cdr"].n_levels, link.blocks["tx"].n_levels
    ('bb', 2, 2)
    """
    p = _profile(profile)
    par = _parameters(p)
    tb = _sheet_timebase(par)
    row = _row_of(par, package_case)
    ch = nrz_reference_channel(p, package_case=package_case) if channel is None else channel
    M, L = int(par.signal.samples_per_ui), int(par.signal.n_levels)
    if L != 2:
        raise ProfileConflict(f"{p.name}: the NRZ reference link has two levels, the profile's L is {L}")
    amplitude = float(np.ravel(par.tx.a_v)[0] if np.size(par.tx.a_v) == 1 else np.ravel(par.tx.a_v)[row])
    n_pre = 1
    # built with the jitter the profile declares at its clock, as configure places it; its hold's delay (the same with jitter or
    # without) is in the sampler's phase from the start
    declared = {d.source_id: d.level for d in (p.value("noise") if "noise" in p.parameters else ())}
    rj = float(declared["tx.rj"].rms) if "tx.rj" in declared else 0.0
    dd = float(declared["tx.dd"].amplitude) if "tx.dd" in declared else 0.0
    # a driver's edges moved, stated
    tx = PamTransmitter("tx", tb, n_levels=L, amplitude_v=amplitude, ffe_taps=(0.0, 1.0, 0.0), jitter_rj_ui=rj, jitter_dd_ui=dd,
                        jitter_mode="edge", jitter_point="symbol")
    start = float(tx.delay_samples + int(np.argmax(np.abs(ch.taps))) + n_pre * M + M // 2)
    sampler = Sampler("sampler", tb, phase_samples=start, timing_input=True, edge_samples=True, max_offset_ui=0.75)
    dfe = DecisionFeedback("dfe", P.pam_levels(L) * 0.1, tb, taps=(0.0,) * int(par.dfe.n_taps))
    link = Link.chain(tx, ch, at_circuit_level(_ctle(par, tb), p), sampler, dfe)

    def lead(i, kind):
        return list(_crosstalk_lead(par, row, i, kind))

    link = ch.add_crosstalk(link, lead, "ctle")
    f_b = 1.0 / tb.ui_s
    update, latency = int(_number(p, "cdr_update_ui")), int(_number(p, "cdr_latency_ui"))
    kp, ki = loop_gains(_number(p, "cdr_bandwidth_hz"), f_b, update, damping=_number(p, "cdr_damping"))
    steps = _number(p, "cdr_pi_steps_per_ui")
    if interpolator is not None and not math.isclose(float(interpolator.steps_per_ui), steps, rel_tol=1e-12):
        raise ProfileConflict(f"{p.name}: the interpolator has {interpolator.steps_per_ui:g} steps per UI, the profile's "
                              f"cdr_pi_steps_per_ui {steps:g}")
    link.blocks[CDR] = DigitalCdr(CDR, tb, kp=kp, ki=ki, detector="bb", update_ui=update, latency_ui=latency, n_levels=L,
                                     pi_steps_per_ui=None if interpolator is not None else steps, interpolator=interpolator,
                                     observe="dfe")
    link.add_route(CDR, "sampler", "timing", latency)
    return link


# ------------------------------------------------------------------ the statistical figures

def _walk_par(conf, w, der_target):
    """What the eye scan reads (:func:`~linkelf.engines.statistical.eye.eye_width`): the walk's parameters with its jitter."""
    from linkelf.engines.statistical.walk import walk_parameters

    par = walk_parameters(conf, der_target=der_target)
    par.noise.sigma_rj_ui, par.noise.a_dd_ui = w.jitter_ui
    par.run.delta_y_v = float(w.pdf.bin_v)
    par.report.samples_for_c2m = int(par.signal.samples_per_ui)
    par.report.t_o_mui = 0
    return par


def _eye(conf, w, der_target) -> dict:
    """The statistical eye at the target: its BER contour across the UI, its height and width, and the bathtubs."""
    from linkelf.core.analysis import margin as MG
    from linkelf.engines.statistical import eye as EY
    from linkelf.engines.statistical import noise as SN

    par = _walk_par(conf, w, der_target)
    M = int(par.signal.samples_per_ui)
    thru = w.chans[0]
    eye = EY.eye_width(thru, par.run.delta_y_v, w.cursor + 1, par, w.budget)
    contour = eye.contour                                              # columns: the bottom of the upper level, the top of the lower
    centre = M // 2
    height = float(contour[centre, 0] - contour[centre, 1])
    width_ui = float((eye.left[0] + eye.right[0]) / M)
    offsets = (np.arange(M) - centre) / M
    # the bathtub across the UI: each column's error ratio at the threshold, both levels
    r = MG.resample_pulse(thru.eq_pulse_response, int(w.cursor), M, M)
    cancelled = SN.cancelled_cursors(r.pulse_v, r.cursor, M, par)[1:]
    scan = MG.eye_scan(r.pulse_v, r.cursor, M, cancelled, np.arange(M) - M // 2, 2, par.run.delta_y_v)
    noise_pdfs = [MG.eye_noise_pdf(h, [w.budget.sigma_N, w.budget.sigma_TX], par.noise.sigma_rj_ui, par.noise.a_dd_ui,
                                   par.signal.sigma_x ** 2, w.budget.gaussian_half_span, 2, par.run.delta_y_v)
                  for h in scan.h_j_v_per_ui]
    lo, hi = (MG.level_pdfs(scan, a, w.budget.cci_pdf, noise_pdfs) for a in P.pam_levels(2))
    across = np.array([0.5 * (MG.tail_probability(a, 0.0) + (1.0 - MG.tail_probability(b, 0.0))) for a, b in zip(lo, hi)])
    return {"height_v": height, "width_ui": width_ui, "offsets_ui": offsets, "contour_top_v": contour[:, 0],
            "contour_bottom_v": contour[:, 1], "bathtub_ber": across}


#: the loop's settings that are design values of its block, not knobs: its detector's gain and its start
_LOOP_FIELDS = ("pd_gain", "phase0_ui")


def _at(conf: ConfiguredLink, settings: Mapping[str, object]) -> ConfiguredLink:
    """The configured link at ``settings``: knobs by :func:`~linkelf.system.config.at_settings`, and the loop's detector gain and start,
    which its block holds as design values (:data:`_LOOP_FIELDS`), on a copy of the block."""
    loop = {k.partition(".")[2]: v for k, v in settings.items() if k.partition(".")[0] == CDR and k.partition(".")[2] in _LOOP_FIELDS}
    out = at_settings(conf, {k: v for k, v in settings.items() if not (k.partition(".")[0] == CDR and k.partition(".")[2] in _LOOP_FIELDS)})
    if loop and CDR in out.link.blocks:
        blocks = dict(out.link.blocks)
        blocks[CDR] = dataclasses.replace(blocks[CDR], **{k: float(v) for k, v in loop.items()})
        out = dataclasses.replace(out, link=dataclasses.replace(out.link, blocks=blocks, aggressors=list(out.link.aggressors),
                                                                routes=list(out.link.routes)))
    return out


def _without_loop(conf: ConfiguredLink) -> ConfiguredLink:
    """The configured link with its clock recovery and its route left out, the sampler at a fixed phase."""
    link = conf.link
    blocks = {n: b for n, b in link.blocks.items() if n != CDR}
    blocks["sampler"] = dataclasses.replace(blocks["sampler"], timing_input=False)
    out = dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=[r for r in link.routes if r.source != CDR])
    return dataclasses.replace(conf, link=out)


def _without_delays(conf: ConfiguredLink) -> ConfiguredLink:
    """The configured link with each crosstalk path's delay block left out: a walk reads every path at its worst phase whatever it
    is asked (``crosstalk_phase``), as the search reads crosstalk."""
    from linkelf.blocks.linear import SampleDelay

    link = conf.link
    gone = {n for a in link.aggressors for n in a.blocks if isinstance(link.blocks[n], SampleDelay)}
    if not gone:
        return conf
    aggressors = [dataclasses.replace(a, blocks=tuple(n for n in a.blocks if n not in gone)) for a in link.aggressors]
    blocks = {n: b for n, b in link.blocks.items() if n not in gone}
    return dataclasses.replace(conf, link=dataclasses.replace(link, blocks=blocks, aggressors=aggressors, routes=list(link.routes)))


def _no_delay_settings(settings) -> dict:
    return {k: v for k, v in settings.items() if not (k.partition(".")[0].startswith("delay_") and k.endswith(".n"))}


def _with_ffe(pulse, taps, M):
    """The pulse with a three-tap Tx FFE, from the pulse at its cursor tap alone (the link is linear): c(-1) p(t + T) + c(0) p(t) +
    c(1) p(t - T)."""
    out = taps[1] * pulse
    out[:-M] += taps[0] * pulse[M:]
    out[M:] += taps[2] * pulse[:-M]
    return out


def _dfe_settings(pulse, cursor, phase, M, n_taps, b_max, b_min) -> dict:
    """The sampler at the pulse's sample ``cursor`` and the DFE's taps there by zero forcing, each limited."""
    h0 = float(pulse[cursor])
    post = pulse[cursor + M * np.arange(1, n_taps + 1)] / h0
    return {"sampler.phase_samples": float(phase), "dfe.levels_v": h0 * P.pam_levels(2),
            "dfe.taps": tuple(float(t) for t in np.clip(post, b_min, b_max))}


def _grid(profile: Profile, name: str) -> np.ndarray:
    """A range of the profile's, inside the profile's limit on that name if it has one."""
    a = np.round(profile_number(profile, name), 12)
    lim = next((v for k, v in profile.limits.items() if k.lower() == name.lower()), None)
    if lim is not None:
        tol = 1e-12 * max(1.0, abs(lim[0]), abs(lim[1]))
        a = a[(a >= lim[0] - tol) & (a <= lim[1] + tol)]
    if a.size == 0:
        raise ProfileConflict(f"{profile.name}: the limit on {name} leaves none of its values")
    return a


def _search(conf: ConfiguredLink, profile: Profile, der_target: float) -> tuple[dict, dict]:
    """The statistical search over the profile's Tx FFE and CTLE ranges, inside its limits (module notes): every candidate walked,
    the settings of the highest COM kept."""
    from linkelf.engines.statistical.walk import walk

    par = _parameters(profile)
    M = int(par.signal.samples_per_ui)
    n_taps = int(par.dfe.n_taps)
    b_max, b_min = np.ravel(par.dfe.bmax)[:n_taps], np.ravel(par.dfe.bmin)[:n_taps]
    cm1, cp1, c0_min = _grid(profile, "c(-1)"), _grid(profile, "c(1)"), _number(profile, "c(0)")
    gains = np.ravel(par.ctle.g_dc_db)
    allowed = set(np.round(_grid(profile, "g_DC"), 12))
    plain = _without_delays(_without_loop(conf))                   # every crosstalk path at its worst phase, as a COM search
    phase0 = float(plain.link.blocks["sampler"].phase_samples)
    pairs = [(float(a), float(1.0 - abs(a) - abs(c)), float(c)) for a in cm1 for c in cp1 if 1.0 - abs(a) - abs(c) >= c0_min - 1e-12]
    best, walked = (-math.inf, None, None), 0
    for g in (k for k in range(gains.size) if round(float(gains[k]), 12) in allowed):
        base = at_settings(plain, {"ctle.index": g, "tx.ffe_taps": (0.0, 1.0, 0.0), "dfe.taps": (0.0,) * n_taps})
        w = walk(base, der_target=der_target)
        pulse, cursor = np.asarray(w.pulses["through"], dtype=float), int(w.cursor)
        for taps in pairs:
            q = _with_ffe(pulse, taps, M)
            peak = int(np.argmax(q[: q.size - M * (n_taps + 2)]))
            s = {"ctle.index": g, "tx.ffe_taps": taps, **_fext_ffe(plain.link, taps),
                 **_dfe_settings(q, peak, phase0 + peak - cursor, M, n_taps, b_max, b_min)}
            com = walk(at_settings(plain, s), der_target=der_target).margin_db
            walked += 1
            if com > best[0]:
                best = (com, s, (g, taps))
    com, settings, (g, taps) = best
    return settings, {"candidates": walked, "best_margin_db": float(com), "ctle_db": float(gains[g]), "tx_ffe": taps}


def _with_loop(conf: ConfiguredLink, profile: Profile, settings: dict, der_target: float) -> dict:
    """The loop's lock and its detector's gain from the walk with the loop, the loop set to them (its ``pd_gain`` to that gain, its
    start to the lock), and the DFE's taps taken again from the pulse at the lock."""
    from linkelf.engines.statistical.walk import walk

    par = _parameters(profile)
    M, n_taps = int(par.signal.samples_per_ui), int(par.dfe.n_taps)
    b_max, b_min = np.ravel(par.dfe.bmax)[:n_taps], np.ravel(par.dfe.bmin)[:n_taps]
    s = dict(settings)
    # each crosstalk path at its worst phase (the delays left out), which the delays below then put at the victim's instant
    w = walk(_at(_without_delays(conf), {**_no_delay_settings(s), f"{CDR}.pd_gain": 1.0, f"{CDR}.phase0_ui": 0.0}), der_target=der_target)
    pulse, cursor = np.asarray(w.pulses["through"], dtype=float), int(w.cursor)
    h0 = float(pulse[cursor])
    post = pulse[cursor + M * np.arange(1, n_taps + 1)] / h0
    s.update({f"{CDR}.pd_gain": float(w.clock.gain), f"{CDR}.phase0_ui": float(w.clock.lock_ui), "dfe.levels_v": h0 * P.pam_levels(2),
              "dfe.taps": tuple(float(t) for t in np.clip(post, b_min, b_max))})
    s.update(_aggressor_delays(conf.link, w, M))
    return s


def _fext_ffe(link: Link, taps) -> dict:
    """Each far-end aggressor's Tx FFE at the victim's, as a COM search takes them (the lanes of one transmitter set alike)."""
    return {f"{a.blocks[0]}.ffe_taps": tuple(taps) for a in link.aggressors if a.kind == "fext"}


def _aggressor_delays(link: Link, w, M: int) -> dict:
    """Each crosstalk path's delay, so that a time-domain run samples it at the phase the walk takes, its worst (the walk's
    ``xt_phases``; as a COM search reads crosstalk). A walked pulse counts from its transmitter's start less its hold's
    delay, which a time-domain run has (a transmitter delays its hold by ``delay_samples``, with jitter or without,
    when it was 0 without): the victim's instant,
    ``cursor`` on its pulse, is ``cursor`` plus the victim transmitter's hold delay in the run, and an aggressor's pulse sample ``k``
    is ``k`` plus its own transmitter's and the path's delay there. So a delay of (cursor + d_victim - d_aggressor - phase) mod M
    samples puts that phase at the victim's instant (whole UIs move no phase of independent symbols). The
    walk's worst phase does not depend on the delay."""
    from linkelf.blocks.linear import SampleDelay

    victim = link.blocks[link.through[0]]
    out = {}
    for path, phase in zip(link.aggressors, w.xt_phases):
        delay = next((n for n in path.blocks if isinstance(link.blocks[n], SampleDelay)), None)
        if delay is not None:
            own = int(getattr(link.blocks[path.blocks[0]], "delay_samples", 0))
            out[f"{delay}.n"] = int((int(w.cursor) + int(victim.delay_samples) - own - int(phase)) % M)
    return out


def _statistical(conf, profile, settings, search, der_target) -> SystemResult:
    from linkelf.engines.statistical.walk import walk

    at = _at(conf, settings)
    w = walk(at, der_target=der_target, crosstalk_phase="stated")       # each path where its delay puts it
    ber = walk_ber(w)
    eye = _eye(at, w, der_target)
    values = {"target": der_target, "ber": ber, "margin_db": float(w.margin_db), "A_s": float(w.A_s), "eye": eye, "clock": w.clock,
              "jitter_ui": w.jitter_ui, "walk": w}
    budget = {k: float(np.real(w.budget[k])) for k in ("sigma_N", "sigma_TX", "sigma_rjit", "sigma_G") if k in w.budget}
    prov = Provenance(engine="statistical", warnings=tuple(w.warnings), config=at.record)
    return _result(values, budget, prov, "pass" if ber <= der_target else "fail", der_target, dict(settings), at, dict(search))


def _known(at: ConfiguredLink) -> ConfiguredLink:
    """The configured link with its DFE fed the symbols sent (data-aided: the decisions taken as right, as the walk takes them)."""
    blocks = dict(at.link.blocks)
    blocks["dfe"] = dataclasses.replace(blocks["dfe"], feedback="known")
    return dataclasses.replace(at, link=dataclasses.replace(at.link, blocks=blocks, aggressors=list(at.link.aggressors),
                                                            routes=list(at.link.routes)))


def _time_domain(conf, settings, search, der_target, engine, stimulus, n_symbols, settle_ui, seed, propagation=False) -> SystemResult:
    from linkelf.blocks.base import Probe
    from linkelf.core.analysis.measure import binomial_interval, clustered_interval, verdict_dispersion
    from linkelf.engines.timedomain.error_propagation import PropagationFloor

    at = _at(conf, settings)
    r = engine.run(at, stimulus, int(n_symbols) + int(settle_ui), mode="closed_loop", seed=int(seed), skip_ui=int(settle_ui),
                   record=("dfe", CDR, Probe("sampler", "timing")))
    e = r.values["errors"]
    errors, n = int(e.symbol_errors), int(e.n_symbols)
    # a DFE's bursts prove less than their number; from few of them the link's own dispersion is taken
    spread = verdict_dispersion(r.values, PropagationFloor(at, stimulus, engine=engine, mode="closed_loop", seed=int(seed),
                                                           skip_ui=int(settle_ui)))
    lo, hi = clustered_interval(errors, n, spread, 0.99)
    verdict = error_ratio_verdict(errors, n, der_target, confidence=0.99, dispersion=spread)
    first, phase = r.values["outputs"].get(CDR, (0, np.zeros(0)))
    phase = np.asarray(phase, dtype=float)
    t_first, timing = r.values.get("observed", {}).get("sampler", {}).get("timing", (0, np.zeros(0)))
    timing = np.asarray(timing, dtype=float)[max(int(settle_ui) - int(t_first), 0):]
    span = max(len(at.link.blocks["dfe"].taps), 1)
    values = {"target": der_target, "bit_errors": errors, "n_bits": n, "ber": errors / n if n else math.nan, "interval": (lo, hi),
              "dispersion": spread, "error_ratio": verdict, "eye": _td_eye(r, int(settle_ui), errors / n if n else 0.0),
              "lock_ui": float(np.mean(timing)) if timing.size else math.nan, "wander_ui": float(np.std(timing)) if timing.size else math.nan,
              "phase_ui": phase, "phase_first_ui": int(first), "sampling_offsets_ui": timing, "bursts": error_bursts(r, span)}
    if propagation:                        # the same run with the DFE fed the symbols sent: its error propagation
        rk = engine.run(_known(at), stimulus, int(n_symbols) + int(settle_ui), mode="closed_loop", seed=int(seed), skip_ui=int(settle_ui))
        ek = rk.values["errors"]
        known, nk = int(ek.symbol_errors), int(ek.n_symbols)
        values["error_propagation"] = {"errors_decisions": errors, "errors_known": known, "n_bits_known": nk,
                                       "ratio": errors / known if known else math.nan,
                                       "interval_known": binomial_interval(known, nk, 0.99)}
    return _result(values, {}, r.provenance, verdict.verdict, der_target, dict(settings), at, dict(search))


def _td_eye(r, settle_ui: int, ber: float) -> dict:
    """The time domain's eye at the sampling instant: the slicer's input of each decided level after the loop settled, and its
    inner edges at the counted ratio (the gap between the lower level's upper quantile and the upper level's lower one)."""
    out = r.values.get("outputs", {}).get("dfe")
    dec = r.values.get("decisions")
    if out is None or dec is None:
        return {}
    (x0, x), (d0, symbols) = out, dec
    x, symbols = np.asarray(x, dtype=float), np.asarray(symbols)
    skip = max(int(settle_ui) - int(x0), 0)
    k = min(x.size, symbols.size + int(d0) - int(x0))
    x, symbols = x[skip:k], symbols[skip + int(x0) - int(d0): k + int(x0) - int(d0)]
    p = max(float(ber), 1.0 / max(x.size, 1))
    lo_lv, hi_lv = x[symbols == 0], x[symbols == 1]
    if not lo_lv.size or not hi_lv.size:
        return {}
    top_of_low, bottom_of_high = float(np.quantile(lo_lv, 1 - p)), float(np.quantile(hi_lv, p))
    return {"height_v": bottom_of_high - top_of_low, "at_ber": p, "low_v": lo_lv, "high_v": hi_lv}


def _result(values, budget, provenance, verdict, target, settings, link, search) -> SystemResult:
    """The run's figures as a :class:`~linkelf.system.run.SystemResult`, with its verdict against the target and its search."""
    return SystemResult(values, budget, provenance, settings=settings, link=link, verdict=verdict, target=target, search=search)


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    """The settings the profile's search finds (module notes): the Tx FFE, the CTLE and the DFE, then the loop's lock."""
    der_target = _number(profile, "DER_0")
    found, _ = _search(conf, profile, der_target)
    return _with_loop(conf, profile, found, der_target)


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = _TD_SYMBOLS, settle_ui: int = _TD_SETTLE, seed: int = 1,
         error_propagation: bool = False) -> SystemResult:
    """Run the NRZ reference link in an engine and report against its target (module notes); the design's run of
    :func:`~linkelf.system.run.run_system`.

    ``settings`` None: the statistical search (module notes) finds them, whichever the engine. ``stimulus``: the time domain's
    pattern, default ``Stimulus("PRBS31")``; ``n_symbols`` its counted bits; ``settle_ui`` its bits before the count, while the loop
    settles from its lock; ``error_propagation``: the time domain only, the same bits again with the DFE fed the symbols sent, and
    the ratio of the errors (``values["error_propagation"]``), which doubles the run's time.
    """
    p = profile
    if engine.name not in ("statistical", "time_domain"):
        raise ValueError(f"the NRZ reference link runs in the statistical or the time-domain engine, not {engine.name!r}")
    der_target = _number(p, "DER_0")
    search: dict = {}
    if settings is None:
        found, search = _search(conf, p, der_target)
        settings = _with_loop(conf, p, found, der_target)
    if engine.name == "statistical":
        return _statistical(conf, p, dict(settings), search, der_target)
    return _time_domain(conf, dict(settings), search, der_target, engine, Stimulus("PRBS31") if stimulus is None else stimulus,
                        n_symbols, settle_ui, seed, propagation=bool(error_propagation))


def _build(profile: Profile, *, corner=None, part: str = "link", package_case: int = 2, channels: ChannelFiles | None = None,
           length_mm: float = SYNTHETIC_LENGTH_MM, crosstalk: bool = True, interpolator=None) -> Link:
    """The link of :data:`BUILDER`: its channel (synthetic, of ``length_mm``, with its crosstalk or not; or the Touchstone files of
    ``channels``) at ``package_case``, and its loop's interpolator (None: an ideal one of the profile's step; ``"illustrative"``: the
    profile's illustrative table, :func:`~linkelf.profiles.nrz_reference.nrz_reference_interpolator`; or a
    :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`)."""
    if interpolator == "illustrative":
        from linkelf.profiles.nrz_reference import nrz_reference_interpolator

        interpolator = nrz_reference_interpolator(profile)
    ch = nrz_reference_channel(profile, channels, package_case=package_case, length_mm=length_mm, crosstalk=crosstalk)
    return nrz_reference_link(profile, ch, package_case=package_case, interpolator=interpolator)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("nrz_reference", _build,
                  variants={"link": {"package_case": 2, "channels": None, "length_mm": SYNTHETIC_LENGTH_MM, "crosstalk": True,
                                     "interpolator": None}},
                  run=_run, run_options=("stimulus", "n_symbols", "settle_ui", "seed", "error_propagation"), settings=_found)
