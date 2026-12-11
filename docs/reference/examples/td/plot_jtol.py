"""
Jitter tolerance of a PAM4 receiver with a CDR
==============================================

:func:`linkelf.core.analysis.jtol.jtol_sweep` finds, at each sinusoidal-jitter frequency, the largest
amplitude whose symbol error rate stays at or below a target: a bisection on the amplitude in which
each trial runs batches until a Clopper-Pearson interval clears the target. The runs come from
:func:`linkelf.engines.timedomain.jtol.sj_runner`: the transmitter carries the jitter, the
time-domain engine runs the link with its Mueller-Mueller CDR in closed-loop mode.

Below the loop bandwidth the CDR follows the jitter and the tolerance grows (40 dB/decade for this
second-order loop); far above it the tolerance is the eye's timing margin. The linear loop predicts
the curve as margin / abs(1 - H(f)) (:func:`linkelf.core.analysis.jtol.jtol_linear`). The mask is
illustrative (:func:`linkelf.profiles.jtol.illustrative_jtol_mask`), not from a standard. Short runs
(SER 1e-3) keep this example fast.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise import jitter as NS
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.cdr import jitter_transfer, loop_gains, mm_lock_point, mm_pd_gain
from linkelf.core.analysis.jtol import jtol_linear, jtol_sweep
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.blocks import ClockRecovery, ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.engines.timedomain.jtol import sj_runner
from linkelf.profiles.base import Parameter, Profile
from linkelf.profiles.jtol import illustrative_jtol_mask
from linkelf.system import configure

f_b, m, nl, U = 26.5625e9, 16, 4, 16
tb = TimeBase(ui_s=1 / f_b, samples_per_ui=m)
profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", nl)})
f_bw = f_b / 1500
kp, ki = loop_gains(f_bw, f_b, U, damping=1.0)
cap = 3.0                                           # largest SJ tried, UI pp

k = np.arange(400)
h = (k / 6.0) ** 2 * np.exp(-k / 6.0)
# a zero tone reserves the transmitter's jitter path, so its delay is the same for every amplitude
tx = PamTransmitter("tx", tb, n_levels=nl, max_offset_ui=cap / 2, jitter_extra=(NS.PeriodicJitter(((0.0, 1e6),)),))
ch = ConvolutionFIR("channel", h / h.sum(), tb, 256)
pulse = np.convolve(tx.symbol_response(), ch.taps)
peak = int(np.argmax(pulse))
b1 = pulse[peak + m] / pulse[peak]
lock = mm_lock_point(pulse, m, peak, b1 * pulse[peak])
noise = NoiseAdder("noise", (NoiseSource.voltage("rx", f_hz=[0, 1 / tb.dt_s / 2],
                                                 psd_v2_per_hz=[2 * 0.012**2 * tb.dt_s] * 2),), tb)
link = Link.chain(tx, ch, noise, Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=cap),
                  DecisionFeedback("dfe", pulse[peak] * pam_levels(nl), tb, taps=(b1,)))
link.blocks["cdr"] = ClockRecovery("cdr", tb, kp=kp, ki=ki, update_ui=U, latency_ui=1, n_levels=nl,
                                     pd_gain=mm_pd_gain(pulse, int(round(lock)), m, nl), phase0_ui=(lock - peak) / m)
link.add_route("cdr", "sampler", "timing", 1)

run = sj_runner(configure(link, profile), Stimulus("random"), periods=3, min_symbols=12000, skip_ui=4000, seed=7)
mask = illustrative_jtol_mask(f_bw, high_ui=0.1, low_ui=1.0)
f_sj = f_bw * np.array([10.0, 2.0, 0.5, 0.2])
curve = jtol_sweep(run, f_sj, target=1e-3, min_amplitude=0.02, max_amplitude=cap, mask=mask, start=0.2, rtol=0.1,
                   max_batches=3)
H = jitter_transfer(curve.f_hz, f_b, kp, ki, U, 1)
margin = curve.tolerance[0] * abs(1 - H[0])
for p, pred, mk in zip(curve.points, jtol_linear(H, margin), curve.mask):
    print(f"{p.f_hz / 1e6:7.2f} MHz: tolerance {p.tolerance:.3f} UI pp (fails at {p.fail:.3f}), linear loop "
          f"{pred:.3f}, mask {mk:.3f}, {len(p.trials)} trials")

ff = np.logspace(np.log10(f_sj.min() / 1.5), np.log10(f_sj.max() * 1.5), 200)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.loglog(ff / 1e6, jtol_linear(jitter_transfer(ff, f_b, kp, ki, U, 1), margin), color="#eb6834", linestyle="--",
          label="linear loop: margin / |1 - H|")
ax.loglog(ff / 1e6, mask.amplitude_ui(ff), color="#1baf7a", label="illustrative mask (not from a standard)")
ax.loglog(curve.f_hz / 1e6, curve.tolerance, "o", color="#2a78d6", label="measured JTOL, SER 1e-3")
ax.set_xlabel("Sinusoidal jitter frequency (MHz)")
ax.set_ylabel("SJ amplitude (UI pp)")
ax.legend(fontsize=7)
plt.show()
