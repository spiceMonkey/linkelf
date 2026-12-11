"""
Counting symbol errors: PAM4 slicer in Gaussian noise
=====================================================

PRBS15 PAM4 symbols plus white Gaussian noise, sliced and counted chunk by chunk, against the
analytic SER 2 (1 - 1/N) Q(d / sigma). Error bars are 99.9 % Clopper-Pearson intervals. Uses
:func:`linkelf.core.analysis.measure.error_count_add`, :func:`linkelf.core.analysis.measure.binomial_interval`,
:func:`linkelf.core.analysis.measure.pam_ser_awgn` and :func:`linkelf.core.signal.dsp.detection.slicer`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.analysis.measure import binomial_interval, error_count_add, error_count_new, pam_ser_awgn
from linkelf.core.noise.streams import noise_read, white_noise_new
from linkelf.core.signal.dsp.detection import slicer
from linkelf.core.signal.sources.stimulus import prbs_symbols_new, prbs_symbols_read, symbol_levels

ratio = np.linspace(1.8, 3.3, 6)                     # half level spacing d over sigma; d = 1/3 for PAM4
measured, bars = [], []
for i, q in enumerate(ratio):
    sigma = (1 / 3) / q
    symbols, noise, count = prbs_symbols_new(15, 4), white_noise_new(sigma, np.random.default_rng(i)), error_count_new()
    for _ in range(8):                                # 8 chunks of 2^16 symbols
        symbols, s = prbs_symbols_read(symbols, 1 << 16)
        noise, v = noise_read(noise, s.size)
        count = error_count_add(count, slicer(symbol_levels(s, 4) + v, pam_levels(4)), s, 4)
    lo, hi = binomial_interval(count.symbol_errors, count.n_symbols, 0.999)
    measured.append(count.ser)
    bars.append((count.ser - lo, hi - count.ser))
    print(f"d/sigma = {q:.2f}: SER {count.ser:.3e} (analytic {pam_ser_awgn(4, 1.0, sigma):.3e}), "
          f"BER {count.ber:.3e}, {count.symbol_errors} errors")

fine = np.linspace(ratio[0], ratio[-1], 200)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.semilogy(fine, pam_ser_awgn(4, 1.0, (1 / 3) / fine), color="#2a78d6", label="2 (1 - 1/N) Q(d / sigma)")
ax.errorbar(ratio, measured, yerr=np.array(bars).T, fmt="o", color="#eb6834", capsize=2,
            label="counted, 2^19 symbols per point")
ax.set_xlabel("d / sigma")
ax.set_ylabel("Symbol error rate")
ax.legend()
plt.show()
