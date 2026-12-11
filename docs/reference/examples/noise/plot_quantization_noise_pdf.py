"""
ADC quantization noise after the Rx FFE
=======================================

:func:`linkelf.core.analysis.slicer_noise.quantization_noise_pdf` gives the PDF of ADC quantization noise at the Rx
FFE output: each tap c_i passes the ADC's uniform noise of width one LSB, scaled by the tap's
magnitude, and the terms add independently. Every tap counts, the cursor included, and each uniform
term is binned exactly (:func:`linkelf.core.operators.distributions.pdf_uniform`), so the RMS stays at
LSB sqrt(sum c_i^2 / 12).

The cursor tap is much the largest here, so the sum keeps the flat top of one uniform term, and its
tails end at LSB / 2 times the sum of the tap magnitudes. The Gaussian of the same RMS shows what
carrying this noise as Gaussian would change: a rounder top, and tails that do not end.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.slicer_noise import quantization_noise_pdf
from linkelf.core.operators.distributions import pdf_gaussian, pdf_rms_v

bin_v = 10e-6                                           # PDF bin, 10 uV
lsb_v = 2 * 0.25 / (2**6 - 1)                           # 6-bit ADC clipping at +-250 mV
taps = np.array([0.02, -0.08, 1.0, -0.25, 0.06, -0.01])  # Rx FFE, cursor at index 2

pdf = quantization_noise_pdf(lsb_v, taps, bin_v)
rms = lsb_v * np.sqrt(np.sum(taps**2) / 12)
gauss = pdf_gaussian(rms, 6.0, bin_v)

print(f"RMS of the PDF: {pdf_rms_v(pdf.x_v, pdf.y) * 1e3:.3f} mV")
print(f"LSB sqrt(sum c_i^2 / 12): {rms * 1e3:.3f} mV")
print(f"tails end at {pdf.x_v.max() * 1e3:.3f} mV, LSB / 2 sum |c_i| = {lsb_v / 2 * np.sum(np.abs(taps)) * 1e3:.3f} mV")

fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(pdf.x_v * 1e3, pdf.y, label="quantization noise, every tap")
ax.plot(gauss.x_v * 1e3, gauss.y, "--", label="Gaussian of the same RMS")
ax.set_xlabel("Quantization noise at the slicer (mV)")
ax.set_ylabel("Probability per bin")
ax.grid(True, alpha=0.3)
ax.legend()
plt.show()
