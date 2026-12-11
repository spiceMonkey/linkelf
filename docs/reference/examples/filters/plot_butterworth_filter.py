"""
Receiver noise filter H_r: the coefficients of Eq. (93A-20)
===========================================================

:func:`linkelf.core.operators.filters.butterworth_zpk` gives the 4th-order Butterworth low-pass as Eq. (93A-20)
prints it for the receiver noise filter H_r of 93A.1.4.1: the all-pole response with denominator
1 + 2.613126 s + 3.414214 s^2 + 2.613126 s^3 + s^4, s = j f / f_3db. Those coefficients are the
Butterworth polynomial's, rounded to 7 digits. This plots the filter at a 3 dB frequency of 0.375 f_b
and shows what the rounding changes against the exact polynomial: at most a few parts in 10^7.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

from linkelf.core.operators.filters import allpole_zpk, butterworth_zpk, zpk_response

f_b = 106.25e9
f3db = 0.375 * f_b
f_hz = np.linspace(0, 2.5 * f3db, 1000)
h_r = zpk_response(f_hz, butterworth_zpk(f3db))
exact = zpk_response(f_hz, allpole_zpk(np.real(np.poly(signal.buttap(4)[1])), f3db))
rel = np.abs(h_r - exact) / np.max(np.abs(exact))
print(f"worst relative difference: {rel.max():.2e}")

fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 5), sharex=True)
a1.plot(f_hz / 1e9, 20 * np.log10(np.abs(h_r)), label="Eq. (93A-20)")
a1.plot(f_hz / 1e9, 20 * np.log10(np.abs(exact)), "--", label="exact Butterworth polynomial")
a1.set_ylabel("|H| (dB)")
a1.legend()
a1.grid(True, alpha=0.3)
a2.plot(f_hz / 1e9, rel)
a2.set_ylabel("relative difference")
a2.set_xlabel("Frequency (GHz)")
a2.grid(True, alpha=0.3)
plt.show()
