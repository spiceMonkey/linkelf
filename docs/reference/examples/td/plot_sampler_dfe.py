"""
Sampling with jitter, then a decision-feedback equalizer
========================================================

A PAM4 waveform with post-cursor ISI (symbol-spaced pulse [0.8, 0.35, -0.12, 0.06], each symbol
held for 32 samples and smoothed by a short ramp) is sampled once per UI at a fixed phase, with Rx
jitter of 0.02 UI rms moving each sampling instant. A 3-tap DFE then removes the post-cursor ISI.
Waveform, jitter and DFE run in chunks of different sizes. Uses
:func:`linkelf.core.signal.ams.sampler.sampler_new`, :func:`linkelf.core.signal.ams.sampler.sampler_chunk`,
:func:`linkelf.core.signal.dsp.detection.dfe_new`, :func:`linkelf.core.signal.dsp.detection.dfe_chunk` and
:func:`linkelf.core.noise.streams.jitter_new`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.noise.streams import jitter_new, noise_read
from linkelf.core.signal.dsp.detection import dfe_chunk, dfe_new
from linkelf.core.signal.ams.sampler import sampler_chunk, sampler_new
from linkelf.core.signal.sources.stimulus import edge_filter, symbol_levels, tx_waveform_chunk, tx_waveform_new

f_baud, m = 53.125e9, 32
rng = np.random.default_rng(7)
symbols = rng.integers(0, 4, 20000)
h = np.array([0.8, 0.35, -0.12, 0.06])                          # symbol-spaced pulse, cursor first
edge = edge_filter("linear", 0.3 / f_baud, 1 / f_baud / m)      # 0.3 UI ramp, delay 7.5 samples
tx = tx_waveform_new(m, ffe_taps=h, edge=edge)                  # the ISI, applied as an FIR at the Tx

sampler = sampler_new(m, phase_samples=m // 2 + edge.delay_samples, max_offset_ui=0.2)
jitter = jitter_new(f_baud, rng, rj_rms_ui=0.02)
dfe = dfe_new(h[1:] / h[0], h[0] * pam_levels(4))
x_all, y_all, decided = [], [], []
for lo in range(0, symbols.size, 1000):                         # chunks of 1000 UI
    wave, tx = tx_waveform_chunk(tx, symbol_levels(symbols[lo: lo + 1000], 4))
    jitter, tau = noise_read(jitter, 1000)
    tau = np.clip(tau, -0.2, 0.2)
    x, first_ui, sampler = sampler_chunk(sampler, wave, tau)
    y, d, dfe = dfe_chunk(dfe, x)
    x_all.append(x)
    y_all.append(y)
    decided.append(d)
x, y, d = map(np.concatenate, (x_all, y_all, decided))
errors = int(np.sum(d != symbols[: d.size]))
print(f"{d.size} UI sampled, {errors} decision errors")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3.2), sharey=True)
bins = np.linspace(-1.5, 1.5, 151)
a1.hist(x, bins, color="#2a78d6")
a1.set_title("sampler output (ISI + jitter)", fontsize=9)
a2.hist(y, bins, color="#1baf7a")
a2.set_title("slicer input after the DFE", fontsize=9)
a1.set_ylabel("Count")
for ax in (a1, a2):
    ax.set_xlabel("Sample (V)")
plt.show()
