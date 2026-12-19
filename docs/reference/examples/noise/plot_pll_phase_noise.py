"""
A digital PLL's phase noise: each source through its transfer
=============================================================

A digital PLL of the lecture's design (S. Palermo, ECEN 620, "Digital PLLs", Texas A&M University): a 156.25 MHz reference, a
10 ps time-to-digital converter, a proportional-integral filter and a 14.0625 GHz DCO of 1 MHz per LSB, N = 90, designed for a
2 MHz unity gain and 60 degrees of phase margin by the charge-pump analogy
(:meth:`~linkelf.core.noise.pll.DigitalLoop.from_unity_gain`). :func:`~linkelf.core.noise.pll.pll_noise` refers each source to the
output through its own transfer: the reference times N^2 and the TDC's quantization through the low-pass H, the DCO's own noise
and its word's quantization through the high-pass 1 - H. The breakdown (:meth:`~linkelf.core.noise.pll.PllNoise.breakdown`)
integrates each over 10 kHz to 10 MHz and gives its share; the lecture's are 671, 332, 228 and 217 fs, 812 fs in quadrature.

The reference's and the DCO's levels here are a crystal oscillator's and an LC DCO's of the same order as the lecture's plots;
the TDC's and the word's are the closed forms. ``hold="gain"`` is the lecture's model of the word reaching the DCO; the default,
a zero-order hold, keeps its half period of delay and is read at any offset (``hold="gain"`` only below f_ref / 2). Both are
continuous-time approximations of the loop sampled at f_ref, close well inside f_ref / 2 (here ``|H|`` within 0.12 dB of the
sampled loop's at 10 MHz, 1.1 dB below it at 30 MHz, 8 dB at f_ref / 2 where it is 29 dB down).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.core.noise.pll import DigitalLoop, Tdc, pll_noise

f_ref = 156.25e6
ref = PhaseNoiseProfile.from_points([(1e2, -105), (1e3, -120), (1e4, -129), (1e5, -134), (1e6, -145), (4e6, -151), (2e7, -157)],
                                    f_ref, point="reference")
dco = PhaseNoiseProfile.from_points([(1e5, -65), (1e6, -95), (1e7, -118), (1e8, -141), (1e9, -158), (3e9, -161)], 90 * f_ref,
                                    point="oscillator")

rows = {}
for hold in ("gain", "zoh"):
    loop = DigitalLoop.from_unity_gain(f_ref, 90, Tdc(10e-12), 1e6, 2e6, 60.0, hold=hold)
    pll = pll_noise(loop, ref, dco)
    b = pll.breakdown(1e4, 1e7)
    rows[hold] = (pll, b)
    print(f'hold="{hold}": alpha {loop.alpha:.4f}, beta {loop.beta:.5f}, bandwidth {pll.bandwidth_hz / 1e6:.2f} MHz, '
          f"peaking {pll.peaking_db:.2f} dB")
    print("  " + ", ".join(f"{n} {b.rms[n] * 1e15:.0f} fs ({b.share[n]:.0%})" for n in pll.sources)
          + f"; total {b.total * 1e15:.0f} fs")

pll, b = rows["gain"]
f = np.geomspace(1e3, f_ref / 2, 600)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [3, 2]})
colors = {"reference": "#2a78d6", "oscillator": "#eb6834", "tdc": "#1baf7a", "dco quantization": "#eda100"}
for name in pll.sources:
    ax1.semilogx(f, pll.l_dbc_hz(f, name), color=colors[name], linewidth=1.6, label=f"{name}: {b.rms[name] * 1e15:.0f} fs")
ax1.semilogx(f, pll.l_dbc_hz(f), color="#0b0b0b", linewidth=2.2, label=f"output: {b.total * 1e15:.0f} fs")
ax1.axvspan(1e4, 1e7, color="#52514e", alpha=0.07, linewidth=0)
ax1.set_ylim(-150, -80)
ax1.set_xlabel("Offset from the carrier (Hz)")
ax1.set_ylabel("L(f) (dBc/Hz)")
ax1.set_title("Each source at the output (10 kHz to 10 MHz shaded)", fontsize=10)
ax1.legend(fontsize=8, loc="lower left")
ax1.grid(True, which="both", alpha=0.25)

h = pll.jitter_transfer(f)
ax2.semilogx(f, 20 * np.log10(np.abs(h)), color="#2a78d6", linewidth=2, label="H: reference, TDC")
ax2.semilogx(f, 20 * np.log10(np.abs(1 - h)), color="#eb6834", linewidth=2, label="1 - H: DCO, its word")
ax2.axvline(pll.bandwidth_hz, color="#52514e", linewidth=0.8, linestyle=":")
ax2.set_ylim(-60, 6)
ax2.set_xlabel("Offset (Hz)")
ax2.set_ylabel("dB")
ax2.set_title(f"Transfers: -3 dB at {pll.bandwidth_hz / 1e6:.2f} MHz, {pll.peaking_db:.1f} dB peaking", fontsize=10)
ax2.legend(fontsize=8, loc="lower right")
ax2.grid(True, which="both", alpha=0.25)
fig.tight_layout()
plt.show()
