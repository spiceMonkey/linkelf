"""
An MLSE receiver in closed loop: its clock recovery on the sequence detector's decisions
========================================================================================

A sequence detector (:class:`~linkelf.blocks.receiver.MlseDetector`, Viterbi on 1 + b1 D) decides each symbol ``depth`` UI after its
input. A clock recovery loop (:class:`~linkelf.blocks.receiver.ClockRecovery`) on its decisions is handed each decision with its own
input, at the UI the decision is made, and the input less the target's post-cursor
(:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`): the Mueller-Muller detector reads the target's error as it reads a DFE's
slicer input, so the loop locks where the DFE receiver's loop does, and the depth is a decision delay in the loop, which the engines
take from the wiring (the loop's ``decision_delay_ui``, None by default: the detector's depth).

Left: a DFE receiver with the tap b1 and an MLSE receiver of target 1 + b1 D, each with a second-order loop of 40 MHz, start a
0.15 UI late and lock at the same point (a sequence detector pulls in from less far than a DFE). Right: their jitter transfer, measured from the sampling phase's response to a sinusoid at
the transmitter, against :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer` with no delay and with the detector's 96 UI: at this
bandwidth the delay raises the peaking from 1.26 to 1.48 dB, and the MLSE loop follows the model with the delay.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import ClockRecovery, ConvolutionFIR, DecisionFeedback, Link, MlseDetector, PamTransmitter, Sampler
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.cdr import jitter_transfer, loop_gains, mm_lock_point, mm_pd_gain
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

F_B, M, DEPTH, BW = 106.25e9, 16, 96, 40e6
TB = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
PROFILE = Profile("pam4", "design", {"n_levels": Parameter("n_levels", 4)})
n = np.arange(60 * M)
h = (n / 6.0) ** 2 * np.exp(-n / 6.0)
h /= h.sum()
pulse = np.convolve(PamTransmitter("tx", TB).symbol_response(), h)
peak = int(np.argmax(pulse))
b1 = pulse[peak + M] / pulse[peak]
lock_ui = (mm_lock_point(pulse, M, peak, b1 * pulse[peak]) - peak) / M
kp, ki = loop_gains(BW, F_B, 16, damping=1.0)


def receiver(kind, phase0=0.0, sj=None):
    tx = PamTransmitter("tx", TB, max_offset_ui=0.5, jitter_extra=() if sj is None else (PeriodicJitter(((sj[0] / 2, sj[1]),)),))
    levels = pulse[peak] * pam_levels(4)
    det = (DecisionFeedback("det", levels, TB, taps=(b1,)) if kind == "DFE" else
           MlseDetector("det", levels, TB, taps=(b1,), depth=DEPTH))
    link = Link.chain(tx, ConvolutionFIR("channel", h, TB), Sampler("sampler", TB, phase_samples=peak + tx.delay_samples, timing_input=True), det)
    link.blocks["cdr"] = ClockRecovery("cdr", TB, kp=kp, ki=ki, update_ui=16, latency_ui=1, n_levels=4, phase0_ui=phase0,
                                       pd_gain=mm_pd_gain(pulse, peak + lock_ui * M, M, 4))
    return link.add_route("cdr", "sampler", "timing", 1)


def run(link, n_ui):
    return TimeDomainEngine().run(configure(link, PROFILE), Stimulus("random"), n_ui, mode="closed_loop", record=("cdr",), seed=3,
                                  skip_ui=n_ui // 2)


fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.0, 3.4))
for kind, color in (("DFE", "#2a78d6"), ("MLSE", "#eb6834")):
    r = run(receiver(kind, phase0=0.15), 30000)
    phase = r.values["outputs"]["cdr"][1][:30000]
    ax.plot(np.arange(phase.size), phase, color=color, label=f"{kind}: {r.values['errors'].symbol_errors} errors after lock")
    print(f"{kind}: mean phase over the last 10,000 UI {np.mean(phase[20000:]):.4f} UI")
ax.axhline(lock_ui, color="#52514e", ls=":", label="Mueller-Muller point, DFE form")
ax.set_xlabel("UI")
ax.set_ylabel("Sampling phase (UI)")
ax.legend(fontsize=7)

f = np.geomspace(BW / 20, BW * 6, 300)
for c, color, label in ((0, "#2a78d6", "model, no decision delay"), (DEPTH, "#eb6834", f"model, {DEPTH} UI decision delay")):
    bx.semilogx(f / 1e6, 20 * np.log10(np.abs(jitter_transfer(f, F_B, kp, ki, 16, 1, c))), color=color, label=label)
for kind, color in (("DFE", "#2a78d6"), ("MLSE", "#eb6834")):
    got = []
    for ratio in (0.35, 1.0, 2.0):
        f_sj = ratio * BW
        n_ui = 8000 + int(10 * F_B / f_sj)
        phase = run(receiver(kind, sj=(0.04, f_sj)), n_ui).values["outputs"]["cdr"][1][:n_ui]
        k = np.arange(8000, n_ui)
        w = 2 * np.pi * f_sj / F_B
        s = np.linalg.lstsq(np.c_[np.sin(w * k), np.cos(w * k), np.ones(k.size)], phase[8000:], rcond=None)[0]
        got.append(abs(complex(s[0], s[1])) / 0.02)
    bx.semilogx(np.array([0.35, 1.0, 2.0]) * BW / 1e6, 20 * np.log10(got), "o", color=color, label=f"{kind}, measured")
    print(f"{kind}: |H| at 0.35, 1 and 2 times the bandwidth: {np.round(got, 3).tolist()}")
bx.set_xlabel("Jitter frequency (MHz)")
bx.set_ylabel("Jitter transfer (dB)")
bx.legend(fontsize=7)
fig.tight_layout()
plt.show()
