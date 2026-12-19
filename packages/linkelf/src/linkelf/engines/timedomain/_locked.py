"""The time domain's locked and stated clock modes: the loop's model at its lock, built from the
link before a run.

A clock recovery in ``mode="locked"`` or ``"stated"`` (:data:`~linkelf.blocks.clock.base.CLOCK_MODES`) runs in the closed loop as a
live one does, wired the same way, but its process state comes from :meth:`~linkelf.blocks.clock.base.ClockRecovery.locked_state`
with a :class:`~linkelf.blocks.clock.base.LockedClock` this module builds: the detector's gain and lock point (measured on the link
with the loop open, :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, or the block's own), copies of the transmitter's
and the sampler's jitter streams drawn from copies of their generators (so the model reads the same realization the run draws), and
the detector's own noise from the statistical engine's operating point at that gain
(:func:`~linkelf.core.analysis.clock_path.bb_operating_point`, the one calculator: no second one here). It reads the blocks through
their contracts only.
"""

from __future__ import annotations

import copy
import math
import warnings

import numpy as np

from linkelf.blocks.clock.base import LOCKED_GAIN_SHARE, ClockRecovery, LockedClock, LockedClockWarning
from linkelf.blocks.link import LinkError

__all__ = ["locked_clocks", "S_CURVE_UI"]

#: the S-curve's length per offset where the locked mode measures it (``lock_from="measure"``): ``measure_s_curve``'s default
S_CURVE_UI = 40_000
#: the smallest spread of the link's own curve, as a share of the measured one's, where the jitter the measurement held reads as
#: large as the whole (a curve sharper than its jitter: the measurement's own error); reported as ``sharp``
SHARP_SHARE = 0.05
#: the offsets the locked mode measures the S-curve at: the default grid over a UI and a fine one about the lock
S_CURVE_OFFSETS_UI = np.unique(np.round(np.r_[np.linspace(-0.5, 0.5, 41), np.arange(-0.2, 0.2 + 1e-9, 0.01)], 12))
#: the half width of the straight line through the measured curve about its lock (UI): the curve's slope there, its tangent to the
#: grid's resolution (a line over a wider window is a secant, low on a curve as narrow as the window)
LOCAL_UI = 0.02
#: the share of the curve's plateau (the transition density) inside which a point is on the curve's slope, not its plateau
SLOPE_SHARE = 0.9
#: the RMS phase at the lock past which a bang-bang loop slips (an eighth of a UI): its linear model is refused there
SPREAD_MAX_UI = 0.125


def _local_gain(sc, pt):
    """``(gain, lock_ui, on_slope)``: the measured curve's slope at its lock, a straight line through its points within
    :data:`LOCAL_UI` of the readout's lock, and the lock where that line crosses zero; ``on_slope`` the points of the falling
    branch strictly inside :data:`SLOPE_SHARE` of the plateau (fewer than three: a curve sharper than its measurement)."""
    o, z = np.asarray(sc.offsets_ui, dtype=float), np.asarray(sc.mean, dtype=float)
    lo, hi = sc.pull_range_ui
    on = int(np.sum((o >= lo) & (o <= hi) & (np.abs(z) < SLOPE_SHARE * pt) & (np.abs(o - sc.lock_ui) <= 0.25)))
    near = np.abs(o - sc.lock_ui) <= LOCAL_UI + 1e-12
    if int(near.sum()) < 3:
        return float(sc.gain), float(sc.lock_ui), on
    slope, icpt = np.polyfit(o[near], z[near], 1)
    if not slope < 0:
        return float(sc.gain), float(sc.lock_ui), on
    return -float(slope), -float(icpt) / float(slope), on


def _open_variance(tx_lv, smp_lv, f_b) -> float:
    """The variance at the edges the open-loop S-curve's measurement held: the transmitter's and the sampler's jitter, untracked
    (a spectrum to f_b / 2, a tone's mean square)."""
    from linkelf.core.noise.phase_noise import spectrum_variance

    v = 0.0
    for rj, dd, spectra, tones, _ in (tx_lv, smp_lv):
        v += rj ** 2 + dd ** 2 + sum(a ** 2 / 2 for a, _ in tones)
        v += sum(spectrum_variance(s.spectrum.f_hz, s.spectrum.psd, 0.0, f_b / 2) for s in spectra)
    return v


def _transmitter(link, sampler):
    """The through path's transmitter before the sampler (the first block holding a jitter stream of the data), or None."""
    from linkelf.blocks import PamTransmitter

    through = list(link.through)
    for n in through[: through.index(sampler)]:
        if isinstance(link.blocks[n], PamTransmitter):
            return n
    return None


def _levels(block):
    """``(rj, dd, spectra, tones, drifts)`` a clock block states (a transmitter's or a sampler's)."""
    from linkelf.core.noise.jitter import FrequencyOffset, PeriodicJitter, SpreadSpectrum

    extra = tuple(getattr(block, "jitter_extra", ()) or ())
    tones = tuple((float(t[0]), float(t[1])) for lv in extra if isinstance(lv, PeriodicJitter) for t in lv.tones)
    drifts = tuple(type(lv).__name__ for lv in extra if isinstance(lv, (FrequencyOffset, SpreadSpectrum)))
    spectra = tuple(s for s in getattr(block, "jitter_sources", ()) if getattr(s, "spectrum", None) is not None)
    return float(getattr(block, "jitter_rj_ui", 0.0)), float(getattr(block, "jitter_dd_ui", 0.0)), spectra, tones, drifts


def _twin(block, timebase, rng):
    """A copy of a block's jitter stream: its ``init_state`` run on a copy of its generator, so the copy draws what the run's block
    draws, UI by UI (a stream's keys are drawn when it is built, and it reads by index)."""
    if block is None or rng is None:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = block.init_state(timebase, copy.deepcopy(rng))
    return st.get("jitter") if isinstance(st, dict) else None


def _terms(cdr, f_b, eff, tx, smp, tx_levels, smp_levels):
    """The jitter terms the model takes, each with its size, the transfer it goes through and what the loop leaves of it."""
    from linkelf.core.analysis import clock_path as CP
    from linkelf.core.noise.phase_noise import spectrum_variance

    stable = CP.loop_is_stable(eff)
    a = CP.loop_noise_gain(eff) / eff.update_ui if stable else math.nan
    out = []

    def white(source, kind, size, transfer):
        out.append({"source": source, "kind": kind, "size_ui": size, "transfer": transfer,
                    "left_ui": size * math.sqrt(1.0 + a) if stable else math.nan})

    def spectrum(source, s, transfer):
        f, p = s.spectrum.f_hz, s.spectrum.psd
        size = math.sqrt(spectrum_variance(f, p, 0.0, f_b / 2))
        left = math.sqrt(CP.spectrum_residual_ui2(f, p, eff, f_b)) if stable else math.nan
        out.append({"source": source, "kind": "spectrum", "size_ui": size, "transfer": transfer, "left_ui": left})

    def tone(source, amp, f, transfer):
        h = complex(CP.loop_transfer(eff, [f], f_b)[0])
        out.append({"source": source, "kind": "tone", "size_ui": amp, "f_hz": f, "transfer": transfer,
                    "left_ui": amp * abs(1 - h)})

    for who, block, lv, transfer in ((tx, None, tx_levels, "1 - H (the data's own timing, which the clock follows through H)"),
                                     (smp, None, smp_levels, "1 - H (inside the loop)")):
        if who is None:
            continue
        rj, dd, spectra, tones, _ = lv
        if rj:
            white(f"{who}.jitter_rj_ui", "random", rj, transfer)
        if dd:
            white(f"{who}.jitter_dd_ui", "two-point", dd, transfer)
        for s in spectra:
            spectrum(f"{who}.jitter_sources ({s.source_id})", s, transfer)
        for amp, f in tones:
            tone(f"{who}.jitter_extra", amp, f, transfer)
    for t in cdr.clock_terms(f_b):
        src = f"{cdr.name}.{t.source}"
        if t.kind in ("random", "two-point"):
            white(src, t.kind, t.size_ui, "1 - H (inside the loop)")
        elif t.kind == "spectrum":
            spectrum(src, t.spectrum, "1 - H (inside the loop)")
        elif t.kind == "tone":
            tone(src, t.size_ui, t.f_hz, "1 - H (inside the loop)")
        else:
            out.append({"source": src, "kind": t.kind, "size_ui": t.size_ui, "transfer": "static (the lock moves)",
                        "left_ui": t.size_ui})
    for d in out:
        d["share_left"] = (d["left_ui"] / d["size_ui"]) ** 2 if d["size_ui"] else math.nan
    return out


def _code_step(design) -> float:
    """The interpolator's step in UI (a table's steps' RMS), 0 with none."""
    pi = getattr(design, "interpolator", None)
    if pi is not None:
        return float(pi.step_ui)
    steps = getattr(design, "pi_steps_per_ui", None)
    return 1.0 / float(steps) if steps else 0.0


def _check(cdr, mode, why_name):
    """Refusals of the mode on this block (class notes of :class:`~linkelf.blocks.clock.digital.DigitalCdr`, "Its modes")."""
    det = cdr.phase_detector
    if mode == "locked" and not det.edge_samples:
        raise LinkError(f"{why_name}: mode='locked' on a Mueller-Muller detector: its own noise from the transmitter's jitter is a "
                        "recorded gap, so its model at the lock is not built; run it live (mode='live') or stated "
                        "(mode='stated')")
    if mode == "locked" and getattr(cdr.loop_design(), "vote", False):
        raise LinkError(f"{why_name}: mode='locked' with a majority vote: the vote's law is not linear in the error, so the loop's "
                        "linear model does not hold it; run it live (mode='live')")


def locked_clocks(conf, link, rngs: dict, stimulus, seed, timebase, n_levels) -> tuple[dict, list]:
    """The :class:`~linkelf.blocks.clock.base.LockedClock` of each clock recovery of a closed-loop run in a mode other than live, by
    name, and the warnings raised (their texts, also raised as :class:`~linkelf.blocks.clock.base.LockedClockWarning`).

    ``link`` is the run's bound link (its loops' decision delays from the wiring); ``rngs`` the run's generators by block name, before
    any block draws from them. Raises :class:`~linkelf.blocks.link.LinkError` naming the block where the mode cannot run (module
    notes)."""
    from linkelf.core.analysis import clock_path as CP
    from linkelf.core.signal.dsp.cdr import bb_transition_density

    out, said = {}, []
    f_b = 1.0 / timebase.ui_s
    for r in link.routes:
        if r.setting != "timing":
            continue
        cdr = link.loop(r.source)
        if not isinstance(cdr, ClockRecovery) or getattr(cdr, "mode", "live") == "live":
            continue
        mode, name = cdr.mode, r.source
        _check(cdr, mode, name)
        smp_name = r.target
        tx_name = _transmitter(link, smp_name)
        tx = link.blocks[tx_name] if tx_name is not None else None
        smp = link.blocks[smp_name]
        tx_lv = _levels(tx) if tx is not None else (0.0, 0.0, (), (), ())
        smp_lv = _levels(smp)
        curve_read = None
        pt = float(bb_transition_density(int(cdr.n_levels), cdr.phase_detector.transitions))
        if mode == "locked" and cdr.lock_from == "measure":
            from linkelf.engines.timedomain.s_curve import measure_s_curve

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sc = measure_s_curve(conf, stimulus, n_symbols=S_CURVE_UI, offsets_ui=S_CURVE_OFFSETS_UI, seed=seed)
            gain, lock, measured = float(sc.gain), float(sc.lock_ui), True
            if math.isfinite(lock) and math.isfinite(gain):
                gain, lock, on = _local_gain(sc, pt)
                if on < 3:
                    raise LinkError(f"{name}: mode='locked': the detector's curve is sharper than its measurement (fewer than three "
                                    f"points on its slope, inside {SLOPE_SHARE:g} of its plateau, on a grid of 0.01 UI about the lock): "
                                    "a loop on it hunts or dithers by its own step, which its linear model at the lock does not hold; "
                                    "run it live (mode='live')")
                curve_read = {"on_slope": on, "local_ui": LOCAL_UI, "readout_gain": float(sc.gain), "readout_lock_ui": float(sc.lock_ui)}
        else:
            gain, lock, measured = float(cdr.design_gain()), float(cdr.phase0_ui), False
        if not (math.isfinite(lock) and math.isfinite(gain) and gain > 0):
            raise LinkError(f"{name}: mode={mode!r}: the detector's curve has no falling zero crossing (gain {gain!r} at "
                            f"{lock!r} UI): it has no lock point, so its model at the lock does not hold; run it live (mode='live')")
        pd = float(cdr.design_gain())
        rj = math.hypot(tx_lv[0], smp_lv[0])
        dd = math.hypot(tx_lv[1], smp_lv[1])
        spectra = tx_lv[2] + smp_lv[2]
        tones = tx_lv[3] + smp_lv[3]
        open_var = _open_variance(tx_lv, smp_lv, f_b)            # what the curve's measurement already holds at the edges
        for t in cdr.clock_terms(f_b):
            if t.kind == "random":
                rj = math.hypot(rj, t.size_ui)
            elif t.kind == "two-point":
                dd = math.hypot(dd, t.size_ui)
            elif t.kind == "spectrum":
                spectra += (t.spectrum,)
            elif t.kind == "tone":
                tones += ((t.size_ui, t.f_hz),)
        self_rms, op, k_open, sharp = 0.0, None, gain, None
        if mode == "locked":
            # the gain at the lock in the closed loop: the measured curve is the open loop's, its spread the link's own and the
            # jitter the measurement held; the curve with that jitter taken out (Gaussian, its spread in quadrature) goes to the
            # operating point, which puts back what the loop leaves at the edges (the input's residual, its own noise, the tones')
            sigma_m = pt * math.sqrt(2.0 / math.pi) / gain
            sigma_0 = math.sqrt(max(sigma_m ** 2 - open_var, (SHARP_SHARE * sigma_m) ** 2))
            sharp = sigma_m ** 2 - open_var <= (SHARP_SHARE * sigma_m) ** 2
            from linkelf.core.analysis.bb_detector import gaussian_edge_curve

            curve0 = gaussian_edge_curve(pt * math.sqrt(2.0 / math.pi) / sigma_0, lock, int(cdr.n_levels), cdr.phase_detector.transitions)
            op = CP.bb_operating_point(curve0, cdr, pd, f_b, rj_ui=rj, spectra=spectra, tones=tones, dd_ui=dd, lock_ui=lock,
                                       n_levels=int(cdr.n_levels), transitions=cdr.phase_detector.transitions, aliases=True)
            if op.hunting.peak_to_peak_ui > 0 or not op.stable:
                raise LinkError(f"{name}: mode='locked': its loop hunts at the detector's gain {float(op.gain):.6g} (peak to peak "
                                f"{op.hunting.peak_to_peak_ui:.4g} UI), so its linear model at the lock does not hold; run it live "
                                "(mode='live')")
            if float(op.random_ui) > SPREAD_MAX_UI:
                raise LinkError(f"{name}: mode='locked': its phase at the lock spreads {float(op.random_ui):.4g} UI RMS (its own noise "
                                f"{float(op.self_ui):.4g} UI at the detector's gain {float(op.gain):.6g}), past {SPREAD_MAX_UI:g} UI: the loop "
                                "slips, so its linear model at the lock does not hold; run it live (mode='live')")
            gain = float(op.gain)
        d = cdr.loop_design()
        eff = d.scaled(gain / pd)
        if not CP.loop_is_stable(eff):
            raise LinkError(f"{name}: mode={mode!r}: its loop at the detector's gain {gain:.6g} is not stable (it hunts), so its "
                            "linear model at the lock does not hold; run it live (mode='live')")
        if op is not None:
            a = CP.loop_noise_gain(eff) / eff.update_ui
            v_w = gain ** 2 * float(op.self_ui) ** 2 / a if a > 0 else 0.0           # per UI: own = A Var(w) / K^2
            self_rms = math.sqrt(v_w / eff.update_ui)                                 # one update's mean
        # warnings: what the linear model does not hold (the large-signal rule), each naming the live mode
        texts = []
        drifts = tx_lv[4] + smp_lv[4]
        if drifts:
            texts.append(f"{name}: mode={mode!r} with a drift on a clock ({', '.join(sorted(set(drifts)))}): no frequency offset is "
                         "studied in the locked mode yet; its linear model follows the drift with no slew limit and "
                         "no slip; run the loop live (mode='live') for a drift")
        bound = cdr.slew_bound_ui_per_ui(gain, pt) * CP.SLEW_SAFE_SHARE
        curve = None
        for amp, f in tones:
            slope = 2 * math.pi * f * amp / f_b
            if slope > bound:
                texts.append(f"{name}: mode={mode!r}: a tone of {amp:.4g} UI at {f:.6g} Hz slews {slope:.4g} UI per UI, past "
                             f"{CP.SLEW_SAFE_SHARE:g} of the loop's slew bound ({bound:.4g} UI per UI at its transition density "
                             f"{pt:.4g}); its linear model has no slew limit: run the loop live (mode='live')")
            if mode == "locked" and cdr.phase_detector.edge_samples:
                from linkelf.core.analysis.bb_detector import gaussian_edge_curve

                curve = curve or gaussian_edge_curve(gain, lock, int(cdr.n_levels), cdr.phase_detector.transitions)
                left = amp * abs(1 - complex(CP.loop_transfer(eff, [f], f_b)[0]))
                kd = CP.bb_describing_gain(curve, left, lock)
                if abs(kd / gain - 1) > LOCKED_GAIN_SHARE:
                    texts.append(f"{name}: mode='locked': a tone of {amp:.4g} UI at {f:.6g} Hz leaves {left:.4g} UI at the edges, where "
                                 f"the detector's describing gain is {kd:.4g}, {kd / gain - 1:+.0%} off its gain at the lock "
                                 f"({gain:.4g}); its linear model holds the small-signal gain: run the loop live (mode='live')")
        step = _code_step(d)
        if mode == "locked" and step and gain * step > pt:
            texts.append(f"{name}: mode='locked': its interpolator's step ({step:.4g} UI) at the detector's gain {gain:.4g} pulls "
                         f"{gain * step:.3g} per UI at one code from the lock, past the curve's plateau ({pt:.3g}, its transition "
                         "density): the linear model overstates the loop's pull there, so the rounding's dither reads low (13 % in RMS "
                         "on the clock-recovery bench's link at 16 steps per UI, within 3 % at 32); run the loop live (mode='live')")
        if tx is not None and getattr(tx, "ddj_ui", ()):
            texts.append(f"{name}: mode={mode!r}: {tx_name}'s data-dependent jitter (ddj_ui) moves the data's edges, and the loop's "
                         "model reads the transmitter's random jitter only: the loop does not follow that part (a live run's does)")
        for t in texts:
            warnings.warn(t, LockedClockWarning, stacklevel=4)
        said += texts
        terms = _terms(cdr, f_b, eff, tx_name, smp_name, tx_lv, smp_lv)
        try:
            from linkelf.core.signal.dsp.cdr import jitter_transfer_bandwidth

            bw = float(jitter_transfer_bandwidth(f_b, eff.kp, eff.ki, eff.update_ui, eff.latency_ui, eff.decision_delay_ui))
        except ValueError:
            bw = math.nan
        peak_db, f_peak = CP.loop_peaking(eff, f_b)
        report = {"mode": mode, "lock_from": cdr.lock_from if mode == "locked" else "design", "measured": measured,
                  "s_curve": curve_read,
                  "lock_ui": lock, "gain": gain, "gain_open_loop": k_open, "curve_sharper_than_its_jitter": sharp,
                  "pd_gain": pd, "kp": float(eff.kp), "ki": float(eff.ki),
                  "bandwidth_hz": bw, "peaking_db": float(peak_db), "f_peak_hz": float(f_peak), "transition_density": pt,
                  "slew_bound_ui_per_ui": float(cdr.slew_bound_ui_per_ui(gain, pt)),
                  "self_ui": float(op.self_ui) if op is not None else 0.0,
                  "input_ui": float(op.input_ui) if op is not None else math.nan,
                  "detector_noise_per_update": self_rms, "rounding": mode == "locked", "terms": terms,
                  "transmitter": tx_name, "sampler": smp_name,
                  "linear": "the loop's linear model at its lock: no slew limit, no slip, no acquisition (it starts at its lock)"}
        out[name] = LockedClock(mode, gain, lock, _twin(tx, timebase, rngs.get(tx_name)), getattr(tx, "jitter_mode", "edge"),
                                _twin(smp, timebase, rngs.get(smp_name)), self_rms, mode == "locked", report)
    return out, said
