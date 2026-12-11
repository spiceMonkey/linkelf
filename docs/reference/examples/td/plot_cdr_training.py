"""
CDR training: a loop started in a closed eye acquires on known symbols
======================================================================

A decision-directed clock recovery reads the slicer's decisions, and far from its lock point they are wrong. On this PAM4 link
at 26.5625 GBd the eye is closed 0.385 UI from the Mueller-Muller lock point, so a loop started there acquires slowly from the
late side and runs off from the early side (as a bang-bang loop started late does).

A training schedule gives the loop the transmitted symbols for its first stretch, as a receiver reads a link's
training pattern: ``ClockRecovery(train_ui=4000)`` reads them in place of the decisions until UI 4,000, then the decisions. Its
Mueller-Muller detector also reads the slicer input, which a decision-directed DFE corrupts while its decisions are wrong, so the
DFE takes the same schedule (``DecisionFeedback(train_ui=4000)``). Trained, the loop locks in the time of the loop driven by its
detector's mean with correct decisions, the model the CDR validation compares with, and holds its lock across the switch.

The statistical engine reads the loop at its lock and no schedule: a training schedule changes only how a time-domain run gets
there.
"""

import dataclasses

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.cdr import cdr_loop, cdr_new, cdr_timing, loop_gains, mm_lock_point, mm_pd_gain, mm_s_curve
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.blocks import ClockRecovery, ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

f_b, m, nl, U = 26.5625e9, 16, 4, 16
tb = TimeBase(ui_s=1 / f_b, samples_per_ui=m)
profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", nl)})
k = np.arange(400)
h = (k / 6.0) ** 2 * np.exp(-k / 6.0)
h /= h.sum()
kp, ki = loop_gains(f_b / 1500, f_b, U)                    # first order, 17.7 MHz
tx = PamTransmitter("tx", tb, n_levels=nl)
ch = ConvolutionFIR("channel", h, tb, 256)
pulse = np.convolve(tx.symbol_response(), ch.taps)
peak = int(np.argmax(pulse))
b1 = pulse[peak + m] / pulse[peak]
lock = (mm_lock_point(pulse, m, peak, b1 * pulse[peak]) - peak) / m
gain = mm_pd_gain(pulse, int(round(peak + lock * m)), m, nl)
noise = NoiseAdder("noise", (NoiseSource.voltage("rx", f_hz=[0, 1 / tb.dt_s / 2], psd_v2_per_hz=[2 * 0.005**2 * tb.dt_s] * 2),), tb)


def link_from(phase0, train_ui=None):
    link = Link.chain(tx, ch, noise, Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=0.6),
                      DecisionFeedback("dfe", pulse[peak] * pam_levels(nl), tb, taps=(b1,), train_ui=train_ui))
    link.blocks["cdr"] = ClockRecovery("cdr", tb, kp=kp, ki=ki, update_ui=U, latency_ui=1, pd_gain=gain, n_levels=nl,
                                       phase0_ui=phase0, train_ui=train_ui)
    link.add_route("cdr", "sampler", "timing", 1)
    return link


def model(phase0, n):
    """The loop driven by its detector's mean with correct decisions (mm_s_curve on the pulse)."""
    st = cdr_new(kp=kp, ki=ki, update_ui=U, latency_ui=1, phase0_ui=phase0, pd_gain=gain)
    _, ph, st = cdr_timing(st)
    phases, i = [ph], 0
    while i < n:
        stop = min(st.timing_next, n)
        phi = np.concatenate(phases)[i:stop]
        st = cdr_loop(st, mm_s_curve(pulse, m, peak + phi * m, nl, b1 * pulse[peak]), i).state
        i = stop
        _, ph, st = cdr_timing(st)
        phases.append(ph)
    return np.concatenate(phases)[:n]


def lock_time(phase, target, tol=0.02):
    inside = np.flatnonzero(np.abs(phase - target) < tol)
    return int(inside[0]) if inside.size else None


engine, n, train = TimeDomainEngine(), 30000, 4000
fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.4), sharey=True)
for ax, side in zip(axes, (1, -1)):
    start = lock + side * 0.385
    ref = model(start, n)
    print(f"start {start:+.3f} UI (lock {side * 0.385:+.3f}): the model locks at UI {lock_time(ref, lock)}")
    for label, train_ui, colour in (("decision-directed", None, "#eb6834"), ("trained", train, "#2a78d6")):
        r = engine.run(configure(link_from(start, train_ui), profile), Stimulus("random"), n, mode="closed_loop", seed=3,
                       record=("cdr",), skip_ui=train)
        phase = r.values["outputs"]["cdr"][1][:n]
        t = lock_time(phase, lock)
        when = f"locks at UI {t}" if t is not None else f"does not lock in {n} UI"
        print(f"   {label:17s} {when}; after UI {train}: {r.values['errors'].symbol_errors} symbol errors in "
              f"{r.values['errors'].n_symbols}")
        ax.plot(np.arange(n), phase, color=colour, linewidth=0.9, label=f"{label}, {when}")
    ax.plot(np.arange(n), ref, color="#1baf7a", linestyle="--", linewidth=0.9, label=f"model, lock at {lock_time(ref, lock)} UI")
    ax.axhline(lock, color="#52514e", linestyle=":", linewidth=0.8)
    ax.axvline(train, color="#52514e", linestyle=":", linewidth=0.8)
    ax.set_xlim(0, 8000 if side > 0 else 30000)
    ax.set_xlabel("UI")
    ax.set_title(f"Start {side * 0.385:+.3f} UI from the lock")
    ax.legend(fontsize=7)
axes[0].set_ylabel("CDR phase (UI)")
plt.tight_layout()
plt.show()
