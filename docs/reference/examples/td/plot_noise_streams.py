"""
Noise and jitter streams from noise sources
===========================================

A receiver noise source (one-sided PSD eta_0 times the squared CTLE magnitude, a
:class:`~linkelf.core.types.NoiseSource` of quantity voltage) becomes a seeded Gaussian stream on
the 32-samples-per-UI grid, and Rx jitter (random 0.01 UI rms plus dual-Dirac 0.015 UI) a stream of
sampling-time offsets, one per UI. Reads of any sizes give the same samples.
Uses :func:`linkelf.core.noise.streams.noise_source_stream`,
:func:`linkelf.core.noise.streams.jitter_new`, :func:`linkelf.core.noise.streams.noise_read` and
:func:`linkelf.core.noise.streams.psd_estimate`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.operators.filters import zpk_response
from linkelf.core.noise.streams import jitter_new, noise_read, noise_source_stream, psd_estimate
from linkelf.core.types import NoiseSource

f_baud, m = 53.125e9, 32
fs = m * f_baud
f = np.linspace(0, fs / 2, 2049)
psd = 8.2e-18 * np.abs(zpk_response(f, ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0))) ** 2
psd[f > 2 * f_baud] = 0.0                                      # band-limit the example's noise
source = NoiseSource.voltage("rx_thermal", f_hz=f, psd_v2_per_hz=psd)

rng = np.random.default_rng(2026)
stream = noise_source_stream(source, fs, rng)
chunks = []
for n in (100_000, 7, 300_000, 124_281):                       # uneven reads
    stream, x = noise_read(stream, n)
    chunks.append(x)
v = np.concatenate(chunks)
print(f"rms: {np.std(v) * 1e3:.4f} mV, requested {np.sqrt(np.trapezoid(psd, f)) * 1e3:.4f} mV")

jitter = jitter_new(f_baud, rng, rj_rms_ui=0.01, dd_ui=0.015)
jitter, tau = noise_read(jitter, 200_000)
print(f"jitter rms: {np.std(tau):.4f} UI, expected {np.hypot(0.01, 0.015):.4f} UI")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.5, 3.4))
fe, pe = psd_estimate(v, fs, 1024)
a1.semilogy(fe / 1e9, pe, color="#2a78d6", label="Welch estimate")
a1.semilogy(f / 1e9, psd, color="#eb6834", linestyle="--", label="requested")
a1.set_xlim(0, 120)
a1.set_ylim(1e-20, 1e-16)
a1.set_xlabel("Frequency (GHz)")
a1.set_ylabel("PSD (V^2/Hz)")
a1.legend()
a2.hist(tau, bins=120, color="#2a78d6")
a2.set_xlabel("Sampling-time offset (UI)")
a2.set_ylabel("Count")
a2.set_title("RJ 0.01 UI + DD 0.015 UI", fontsize=9)
plt.show()
