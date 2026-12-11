"""
ADC: clip level from P_qc, saturation and uniform quantization
===============================================================

The sampled PAM4 signal at a receiver's ADC (symbol-spaced pulse with pre- and post-cursors, plus
12 mV rms Gaussian noise) is quantized with N_qb = 6 noise-equivalent bits. The clip level comes from
the "Slow" rule of sheet parameter Clip Method: the noiseless signal distribution convolved with the
noise, and the level the sum passes with probability P_qc on the lower tail (the proposed 178A text
uses P_qc / 2 per side). The
step is LSB = 2 CL / (2^N_qb - 1); the error is uniform on +-LSB/2 with variance LSB^2 / 12 while the
input stays inside +-CL. Uses :func:`linkelf.core.analysis.clipping.adc_clip_level`,
:func:`linkelf.core.signal.ams.adc.adc_new` and :func:`linkelf.core.signal.ams.adc.adc_quantize`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.analysis.clipping import adc_clip_level
from linkelf.core.signal.ams.adc import adc_new, adc_quantize

h = np.array([0.02, -0.06, 0.30, 0.12, 0.05, -0.02, 0.01])      # pulse at the ADC, cursor 0.30 V
sigma = 0.012
rng = np.random.default_rng(4)
a = pam_levels(4)[rng.integers(0, 4, 200000 + h.size)]
x = np.convolve(a, h, mode="valid")[:200000] + sigma * rng.standard_normal(200000)

clip = adc_clip_level(h, 4, p_qc=1e-4, sigma_noise_v=sigma, bin_v=1e-5)
adc = adc_new(6, clip.clip_v)
q = adc_quantize(adc, x)
e = q.y - x
print(f"clip level {clip.clip_v * 1e3:.1f} mV, LSB {adc.lsb_v * 1e3:.2f} mV, "
      f"error rms {np.std(e[~q.clipped]) * 1e3:.3f} mV (LSB/sqrt(12) = {adc.lsb_v / np.sqrt(12) * 1e3:.3f} mV), "
      f"clipped {np.count_nonzero(q.clipped)} of {x.size}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 3.2))
a1.hist(x * 1e3, 200, color="#2a78d6")
for s in (-1, 1):
    a1.axvline(s * clip.clip_v * 1e3, color="#eb6834", linestyle="--")
a1.set_xlabel("ADC input (mV); clip level dashed")
a1.set_ylabel("Count")
a2.hist(e[~q.clipped] / adc.lsb_v, 60, color="#1baf7a", density=True)
a2.set_xlabel("Quantization error / LSB")
a2.set_ylabel("Density")
fig.tight_layout()
plt.show()
