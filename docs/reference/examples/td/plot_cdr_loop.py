"""
CDR: a Mueller-Mueller loop locks, tracks a frequency offset and follows slow jitter
====================================================================================

The clock and data recovery loop is a block of its own (:class:`linkelf.blocks.ClockRecovery`,
:mod:`linkelf.core.signal.dsp.cdr`): every 16 UI it averages its phase detector over the interval just
ended, updates a second-order loop filter and sends the sampler a new phase, applied 1 UI later. The
engine runs it in closed-loop mode, stepping the receiver at the loop's update indices, so the block
size does not change the result.

Here a PAM4 link at 26.5625 GBd starts 0.15 UI away from the Mueller-Mueller lock point (where IEEE
802.3 Eq. (93A-25) places the sampling time) with a receiver clock 150 ppm slow: the second-order loop
settles on the lock point of the pulse (:func:`linkelf.core.signal.dsp.cdr.mm_lock_point`) and its phase ramps at
-150 ppm. Then sinusoidal jitter at the transmitter, below and above the bandwidth, gives the jitter
transfer, compared with the exact linear model of the sampled loop
(:func:`linkelf.core.signal.dsp.cdr.jitter_transfer`).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise import jitter as NS
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.cdr import (jitter_transfer, jitter_transfer_bandwidth, loop_gains, mm_lock_point,
                                         mm_pd_gain)
from linkelf.core.types import Stimulus, TimeBase
from linkelf.blocks import ClockRecovery, ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Sampler
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

f_b, m, nl, U = 26.5625e9, 16, 4, 16
tb = TimeBase(ui_s=1 / f_b, samples_per_ui=m)
profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", nl)})
k = np.arange(400)
h = (k / 6.0) ** 2 * np.exp(-k / 6.0)
h /= h.sum()
f_bw = f_b / 1500                                    # jitter-transfer bandwidth, 17.7 MHz
kp, ki = loop_gains(f_bw, f_b, U, damping=1.0)


def link_with(tx_jitter=(), rx_jitter=(), phase0=0.0):
    tx = PamTransmitter("tx", tb, n_levels=nl, jitter_extra=tx_jitter)
    ch = ConvolutionFIR("channel", h, tb, 256)
    pulse = np.convolve(tx.symbol_response(), ch.taps)
    peak = int(np.argmax(pulse))
    b1 = pulse[peak + m] / pulse[peak]
    lock = mm_lock_point(pulse, m, peak, b1 * pulse[peak])
    link = Link.chain(tx, ch, Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=0.6,
                                      jitter_extra=rx_jitter),
                      DecisionFeedback("dfe", pulse[peak] * pam_levels(nl), tb, taps=(b1,)))
    link.blocks["cdr"] = ClockRecovery("cdr", tb, kp=kp, ki=ki, update_ui=U, latency_ui=1, n_levels=nl,
                                         pd_gain=mm_pd_gain(pulse, int(round(lock)), m, nl),
                                         phase0_ui=(lock - peak) / m + phase0)
    link.add_route("cdr", "sampler", "timing", 1)
    return link, (lock - peak) / m


engine = TimeDomainEngine()
link, lock_ui = link_with(rx_jitter=(NS.FrequencyOffset(150.0),), phase0=0.15)
n = 30000
r = engine.run(configure(link, profile), Stimulus("random"), n, mode="closed_loop", seed=1, record=("cdr",), skip_ui=10000)
phase = r.values["outputs"]["cdr"][1][:n]
offset = phase + 150e-6 * np.arange(n)               # the sampling instant against the data
print(f"loop: kp {kp:.4f}, ki {ki:.2e}; bandwidth {jitter_transfer_bandwidth(f_b, kp, ki, U, 1) / 1e6:.2f} MHz")
print(f"after lock: sampling offset {np.mean(offset[10000:]):+.4f} UI, MM lock point {lock_ui:+.4f} UI, "
      f"SER {r.values['ser']:.1e}; CDR slope {np.polyfit(np.arange(10000, n), phase[10000:], 1)[0] * 1e6:+.1f} ppm")

rows = []
for f_sj in (f_bw / 3, 3 * f_bw):
    lk, _ = link_with(tx_jitter=(NS.PeriodicJitter(((0.05, f_sj),)),))
    n_sj = int(max(6 * f_b / f_sj, 40000)) + 4000
    rs = engine.run(configure(lk, profile), Stimulus("random"), n_sj, mode="closed_loop", seed=2, record=("cdr",))
    ph = rs.values["outputs"]["cdr"][1][4000:n_sj]
    kk = np.arange(4000, n_sj)
    w = 2 * np.pi * f_sj / f_b
    c = np.linalg.lstsq(np.c_[np.sin(w * kk), np.cos(w * kk), np.ones(kk.size)], ph, rcond=None)[0]
    rows.append((f_sj, np.hypot(c[0], c[1]) / 0.05))
    print(f"SJ at {f_sj / 1e6:6.2f} MHz: |H| measured {rows[-1][1]:.3f}, "
          f"model {abs(jitter_transfer(f_sj, f_b, kp, ki, U, 1)[0]):.3f}")

fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(9.5, 3.4))
ax0.plot(np.arange(n), offset, color="#2a78d6", linewidth=0.8, label="sampling offset (CDR phase + clock drift)")
ax0.axhline(lock_ui, color="#eb6834", linestyle="--", label="Mueller-Mueller lock point")
ax0.set_xlim(0, 12000)
ax0.set_xlabel("UI")
ax0.set_ylabel("UI")
ax0.legend(fontsize=7)
ax0.set_title("Lock from +0.15 UI with a 150 ppm offset")
ff = np.logspace(5.5, 9, 300)
ax1.loglog(ff / 1e6, np.abs(jitter_transfer(ff, f_b, kp, ki, U, 1)), color="#1baf7a", label="linear model")
ax1.loglog([x / 1e6 for x, _ in rows], [y for _, y in rows], "o", color="#eb6834", label="measured (SJ 0.05 UI at Tx)")
ax1.set_xlabel("Jitter frequency (MHz)")
ax1.set_ylabel("|H|")
ax1.legend(fontsize=7)
ax1.set_title("Jitter transfer, second order, zeta 1")
plt.tight_layout()
plt.show()
