"""
Passive parts: an AC-coupling capacitor and a pad on a line
===========================================================

R, L and C are network blocks (:class:`linkelf.blocks.SeriesImpedance`, :class:`linkelf.blocks.ShuntAdmittance`), so they
cascade with what is around them and their reflections are kept. The helpers build the usual parts:
:func:`linkelf.blocks.ac_cap` is a capacitor with its ESR and ESL on each leg, and :func:`linkelf.blocks.shunt_c` a pad.

Here one capacitor shows its two ends on a log axis: the corner of a matched path at 1 / (2 pi Z_d C), and its ESL taking
over at the top. The same part and a pad then go on a line. Alone they are small, but they are two reflections
a line apart, and the cascade has what lies between them: a ripple with the period 1 / (2 tau) of the line, which neither
part has. :func:`linkelf.viz.frequency_response` draws both from the section's response.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf import viz
from linkelf.blocks import BoardNetwork, ac_cap, network_section, shunt_c

c_f, esr_ohm, esl_h = 100e-9, 0.02, 400e-12
z_d = 100.0
corner_hz = 1 / (2 * np.pi * z_d * c_f)
resonance_hz = 1 / (2 * np.pi * np.sqrt(esl_h * c_f))
cap = ac_cap("cap", c_f, esr_ohm, esl_h)

f = np.r_[0.0, np.geomspace(1e3, 30e9, 600)]
one = network_section([cap], f_hz=f)
s = cap.two_port([corner_hz, resonance_hz])
print(f"corner {corner_hz / 1e3:.1f} kHz: |S21| {abs(s.s21[0]):.4f}, against sqrt(1/2) = {np.sqrt(0.5):.4f}")
print(f"self-resonance {resonance_hz / 1e6:.1f} MHz: |S21| {abs(s.s21[1]):.6f}, against 2 Z_d / (2 Z_d + 2 ESR) = "
      f"{2 * z_d / (2 * z_d + 2 * esr_ohm):.6f}")
print(f"at DC: S21 = {abs(one.s.s21[0]):.0f}, S11 = {abs(one.s.s11[0]):.0f}")
assert abs(abs(s.s21[0]) - np.sqrt(0.5)) < 1e-3 and one.s.s21[0] == 0   # the ESR moves it a little

with viz.style():
    axes = viz.frequency_response(None, one, logx=True, title="One AC-coupling capacitor")

# %%
# On a line
mm, tau_ns_per_mm = 60.0, 6e-3
tau_s = mm * tau_ns_per_mm * 1e-9
line = BoardNetwork("line", mm, 100.0, [0.0, 3e-4, 3e-5], tau_ns_per_mm)
pad = shunt_c("pad", 150e-15, per_leg=True)

f = np.linspace(1e7, 40e9, 1600)
alone = network_section([line], f_hz=f)
parts = network_section([cap, line, pad], f_hz=f)

ripple = np.abs(parts.h / alone.h)
peaks = np.flatnonzero((ripple[1:-1] > ripple[:-2]) & (ripple[1:-1] >= ripple[2:])) + 1
period = float(np.median(np.diff(f[peaks])))
print(f"ripple period {period / 1e9:.3f} GHz; 1 / (2 tau) = {1 / (2 * tau_s) / 1e9:.3f} GHz")
assert abs(period * 2 * tau_s - 1) < 0.02

with viz.style():
    axes = viz.frequency_response(None, {"the line": alone, "with the capacitor and a pad": parts}, reference="the line",
                                  title="Two reflections a line apart")
plt.show()
