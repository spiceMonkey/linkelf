"""
Tx jitter: each symbol's pulse moves
====================================

The method of Annex 93A turns random and dual-Dirac jitter into voltage noise through the slope of the
pulse, sigma_X^2 sigma_tau^2 sum h_J^2 (IEEE 802.3 eq. 93A-28). That is exactly the noise of a transmitter
whose symbol pulses move by their own offsets: :func:`linkelf.core.signal.sources.stimulus.jittered_hold_chunk`
with ``mode="pulse"``. Here a PAM4 stream with 0.02 UI rms jitter passes a smooth channel; the
measured voltage-error variance at the cursor phase is compared with that formula, using
:func:`linkelf.core.analysis.jitter_to_voltage.jitter_response` for h_J.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.jitter_to_voltage import jitter_response
from linkelf.core.operators.distributions import pam_power
from linkelf.core.signal.sources.stimulus import edge_filter, jittered_hold_chunk, jittered_hold_new, symbol_levels

m, n, sigma = 32, 1 << 16, 0.02
f_baud = 53.125e9
rng = np.random.default_rng(0)
a = symbol_levels(rng.integers(0, 4, n), 4)
chan = np.convolve(edge_filter("gaussian", 0.45 / f_baud, 1 / (m * f_baud)).taps, np.exp(-np.arange(400) / 60) / 60)

hold = jittered_hold_new(m, max_offset_ui=0.25, mode="pulse")
clean = np.convolve(jittered_hold_chunk(hold, a, np.zeros(n)).waveform, chan)[: n * m]
tau = np.clip(rng.normal(0, sigma, n), -0.25, 0.25)
jittered = np.convolve(jittered_hold_chunk(hold, a, tau).waveform, chan)[: n * m]

pulse = np.convolve(np.r_[np.zeros(hold.delay_samples), np.ones(m)], chan)
c = int(np.argmax(pulse))
err = (jittered - clean)[c + 30 * m:: m]
h_j = jitter_response(pulse, c, m, pulse.size // m)
expected = pam_power(4) * sigma**2 * np.sum(h_j**2)
print(f"voltage error rms: measured {np.std(err) * 1e3:.4f} mV, Eq. (93A-28) {np.sqrt(expected) * 1e3:.4f} mV")

fig, ax = plt.subplots(figsize=(6.5, 3.2))
t = np.arange(40 * m) / m
ax.plot(t, clean[1000 * m: 1040 * m], color="#2a78d6", label="no jitter")
ax.plot(t, jittered[1000 * m: 1040 * m], color="#eb6834", linewidth=1, label=f"Tx jitter {sigma} UI rms")
ax.set_xlabel("Time (UI)")
ax.set_ylabel("Waveform")
ax.legend()
plt.show()
