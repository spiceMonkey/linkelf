"""
A linear link in the time domain: eye diagram
=============================================

The whole first batch of time-domain functions in one stream, 20 chunks of 1,000 PAM4 symbols at
53.125 GBd and 32 samples per UI: PRBS13Q, 3-tap Tx FFE and Gaussian edge
(:mod:`linkelf.core.signal.sources.stimulus`), a 60 mm 802.3-style trace as an overlap-save FIR
(:mod:`linkelf.core.operators.convolution`), the CTLE discretized with the statistical engine's bilinear
transform (:mod:`linkelf.core.operators.sampled_filters`), receiver noise (:mod:`linkelf.core.noise.streams`), and the
eye histogram (:func:`linkelf.core.analysis.measure.eye_histogram_add`) centred on the chain's pulse peak.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.channel import termination_reflection, voltage_transfer
from linkelf.core.operators.convolution import overlap_save_chunk, overlap_save_init, overlap_save_plan
from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.signal.analog.sparams import tline_s2p
from linkelf.core.operators.sampled_filters import discretize_zpk
from linkelf.core.analysis.measure import eye_histogram_add, eye_histogram_new
from linkelf.core.noise.streams import noise_read, white_noise_new
from linkelf.core.signal.sources.stimulus import (edge_filter, prbs_symbols_new, prbs_symbols_read, symbol_levels,
                                                  tx_waveform_chunk, tx_waveform_new)

f_baud, m = 53.125e9, 32
fs = f_baud * m
nfft = 1 << 14
f = np.arange(nfft // 2 + 1) * fs / nfft
s = tline_s2p(f, 92.0, 50.0, [2.0e-4, 8.0e-4, 1.2e-4], 6.2e-3, 60.0)
ir = np.fft.irfft(voltage_transfer(s, termination_reflection(50.0, 50.0), termination_reflection(50.0, 50.0)), nfft)[:2048]
plan = overlap_save_plan(ir, 4096)
sos = discretize_zpk(ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -8.0), fs)
edge = edge_filter("gaussian", 6e-12, 1 / fs)
ffe = [-0.1, 0.8, -0.1]

# where the pulse peaks: one symbol through the same chain
one = tx_waveform_chunk(tx_waveform_new(m, ffe, edge), np.r_[1.0, np.zeros(ir.size // m)]).waveform
pulse = sos_chunk(sos, overlap_save_chunk(one, plan, overlap_save_init(plan)).y).y
print(f"pulse peak {pulse.max():.3f} V at sample {pulse.argmax()} (UI {pulse.argmax() / m:.2f})")

tx, symbols = tx_waveform_new(m, ffe, edge), prbs_symbols_new(13, 4)
ch, ct, noise = overlap_save_init(plan), None, white_noise_new(4e-3, np.random.default_rng(1))
eye = eye_histogram_new(m, -1.0, 1.0, 200, offset_samples=int(pulse.argmax()) - m // 2)
start = 0
for chunk in range(20):
    symbols, sym = prbs_symbols_read(symbols, 1000)
    w, tx = tx_waveform_chunk(tx, symbol_levels(sym, 4))
    w, ch = overlap_save_chunk(w, plan, ch)
    w, ct = sos_chunk(sos, w, ct)
    noise, v = noise_read(noise, w.size)
    if chunk > 0:                                      # skip the start-up transient
        eye = eye_histogram_add(eye, w + v, start)
    start += w.size
print(f"{eye.counts.sum()} samples in the eye, {eye.outside} outside +-1 V")

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.imshow(np.log10(np.tile(eye.counts, (2, 1)).T + 1), origin="lower", aspect="auto", cmap="Blues",
          extent=[0, 2, -1.0, 1.0])
ax.set_xlabel("Time (UI)")
ax.set_ylabel("Voltage (V)")
ax.set_title("PAM4 eye: Tx FFE, 60 mm trace, CTLE -8 dB, 4 mV noise")
plt.show()
