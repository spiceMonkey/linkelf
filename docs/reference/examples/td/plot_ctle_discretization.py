"""
Streaming CTLE: discretization methods and their error
======================================================

The 802.3 CTLE (g_DC = -6 dB, zero at 10.625 GHz, poles at 26.5625 and 53.125 GHz) on a grid of 32
samples per UI at 53.125 GBd, discretized five ways. The bilinear transform is what the statistical
engine uses, so time-domain and statistical results agree to rounding; its error against the analog
response is below 0.01 dB up to the symbol rate. The filter then runs on a waveform in chunks of
different sizes, carrying its state, and gives the same output as one call. Uses
:func:`linkelf.core.operators.sampled_filters.discretize_zpk`, :func:`linkelf.core.operators.sampled_filters.discretization_error`
and :func:`linkelf.core.operators.filters.sos_chunk`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.operators.sampled_filters import DISCRETIZATIONS, discretization_error, discretize_zpk

f_baud, m = 53.125e9, 32
fs = m * f_baud
ctle = ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0)
f = np.linspace(1e7, f_baud, 400)

fig, ax = plt.subplots(figsize=(7, 3.6))
colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#7a5cc4"]
for color, method in zip(colors, DISCRETIZATIONS):
    e = discretization_error(ctle, fs, f, method, f_match_hz=f_baud / 2,
                             remove_delay_samples=0.5 if method == "zoh" else 0.0)
    print(f"{method:9s} max error up to f_baud: {e.max_mag_db:.2e} dB, {e.max_phase_deg:.2e} deg")
    ax.semilogy(f / 1e9, np.abs(20 * np.log10(np.abs(e.h_discrete / e.h_analog))), color=color, label=method)
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("|magnitude error| (dB)")
ax.set_title("CTLE g_DC = -6 dB at 32 samples per UI: discrete vs analog")
ax.legend()

# filter a random PAM4 waveform in uneven chunks, carrying the state
rng = np.random.default_rng(0)
x = np.repeat(rng.choice([-1.0, -1 / 3, 1 / 3, 1.0], 500), m)
sos = discretize_zpk(ctle, fs)
state, parts = None, []
for a, b in zip([0, 1000, 1037, 9000], [1000, 1037, 9000, x.size]):
    y, state = sos_chunk(sos, x[a:b], state)
    parts.append(y)
print(f"chunks vs one call: max |difference| = {np.max(np.abs(np.concatenate(parts) - sos_chunk(sos, x).y)):.1e}")
plt.show()
