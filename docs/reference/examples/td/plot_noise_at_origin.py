"""
Receiver noise at the Rx input instead of at the slicer
=======================================================

The method of Annex 93A refers its Gaussian noise to the slicer. In the time domain each source is
realized where it physically enters: here the receiver's input noise eta_0 (7.5e-9 V^2/GHz, one-sided) at the Rx input,
carried through the receiver noise filter H_r (4th-order Butterworth at 0.55 f_b), then the CTLE and
the sampler shape and fold it exactly as they do the signal. Its variance at the sampler equals the
folded S_rn (178A-15) and sigma_N (93A-35). Uses :func:`linkelf.core.noise.streams.filtered_noise_source`,
:func:`linkelf.core.noise.streams.noise_source_stream` and :func:`linkelf.core.analysis.slicer_noise.fold_to_ui_rate`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.filters import ctle_zpk, rx_lowpass
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.analysis.slicer_noise import fold_to_ui_rate, psd_rms_v, rx_noise_psd
from linkelf.core.operators.sampled_filters import discretize_zpk, sos_response
from linkelf.core.noise.streams import filtered_noise_source, noise_read, noise_source_stream, psd_estimate

fb, m, num_ui = 106.25e9, 32, 512
fs = fb * m
f = np.arange(num_ui * m // 2 + 1) * fb / num_ui
eta0 = 7.5e-9 / 1e9
h_r = rx_lowpass(f, 0.55 * fb)
sos = discretize_zpk(ctle_zpk(42.5e9, 42.5e9, 106.25e9, -9.0), fs)

src = filtered_noise_source("eta0", f, eta0, h_r)              # at the CTLE input
_, x = noise_read(noise_source_stream(src, fs, np.random.default_rng(3), n_fft=1 << 14), 1 << 21)
y, _ = sos_chunk(sos, x)                                       # through the CTLE
z = y[4096::m]                                                 # sampled once per UI

s_rn = fold_to_ui_rate(rx_noise_psd(eta0, sos_response(sos, f, fs), h_r), num_ui, m)
print(f"sampled rms {np.std(z) * 1e3:.4f} mV, folded S_rn rms {psd_rms_v(s_rn, fb / num_ui) * 1e3:.4f} mV")

fu, pu = psd_estimate(z, fb, 256)
fig, ax = plt.subplots(figsize=(6.4, 3.2))
ax.semilogy(fu / 1e9, pu, color="#2a78d6", label="time domain: sampled at the UI rate (Welch)")
ax.semilogy(f[: num_ui // 2 + 1] / 1e9, 2 * s_rn[: num_ui // 2 + 1], color="#eb6834", linestyle="--",
            label="statistical: S_rn folded to the UI rate (one-sided)")
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("PSD (V^2/Hz)")
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
