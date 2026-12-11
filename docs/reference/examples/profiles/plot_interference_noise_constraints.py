"""
The channel noise of a receiver interference tolerance test and its constraints
================================================================================

A receiver's interference tolerance test brings a channel's COM to a target with broadband noise, then asks the receiver for its
error ratio on it. Where the noise joins and how it is shaped depend on the clause, and each clause bounds the noise's spectral
density, normalized by its average over a band (:mod:`linkelf.profiles.rx_interference` holds each clause's numbers):

- Annex 93C (IEEE Std 802.3ck-2022 163.9.3.5, P802.3dj D3.3 178.9.3.4): a flat source at TPn, through the noise path to the
  receiver, its density within 3 dB above and -3 (1 - 1.2 f / f_b) dB below its average from f_NSD1 = 1 GHz to f_b / 2
  (Equations (93C-1) and (93C-2), :func:`~linkelf.core.analysis.interference_tolerance.nsd_template`);
- IEEE Std 802.3ck-2022 162.9.5.3.4 and P802.3dj D3.3 179.9.5.3.4: a first-order high-pass at 6 GHz at the Tx test reference,
  through the test channel, its density under a ramp from -12 dB at DC to 3 dB at f_2 = 5 GHz and above the same lower bound
  from f_1 = 8 GHz (Equations (162-15) to (162-17), :func:`~linkelf.core.analysis.interference_tolerance.nsd_mask`).

The left panel normalizes white noise and the high-pass noise (Equation (162-13), and Equation (179-18) at 106.25 GBd) by the
average each template takes, against the templates: white noise meets Annex 93C's and is over the masks' ramp below f_2; the
high-passed noise meets the masks (:func:`~linkelf.core.analysis.interference_tolerance.check_nsd`). The right panel shows why
Clause 162 and 179 state their noise at the Tx test reference: the high-pass keeps beta = 0.6954 of a flat source's power at
53.125 GBd (Equation (162-14), :func:`~linkelf.core.analysis.interference_tolerance.highpass_power_fraction`), and the channel
then takes most of what is left before the receiver (:func:`~linkelf.core.analysis.interference_tolerance.filtered_noise_rms`
through the PCB trace model at Test 2's loss, :func:`linkelf.system.rx_interference.tolerance_channel`).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis import interference_tolerance as IT
from linkelf.core.noise.devices import injected_noise_flat, injected_noise_highpass
from linkelf.profiles.rx_interference import rx_interference_profile
from linkelf.system.rx_interference import tolerance_channel

fb = 53.125e9
f = np.linspace(0.0, fb / 2, 2126)
sigma = 0.01
white = injected_noise_flat(f, fb, sigma)
hp = injected_noise_highpass(f, fb, 6e9, sigma)
t93c = IT.nsd_template(fb, 1e9)
mask = IT.nsd_mask(fb, 8e9, 5e9)
for label, nsd in (("white", white), ("high-pass", hp)):
    for name, t in (("Annex 93C", t93c), ("162 mask", mask)):
        c = IT.check_nsd(f, nsd, t)
        print(f"{label:9s} against {name}: {'meets' if c.passed else 'fails'} it, margin {c.margin_db:+.2f} dB at {c.worst_hz / 1e9:.2f} GHz")
print(f"beta at 53.125 GBd: {IT.highpass_power_fraction(fb, 6e9):.4f}; at 106.25 GBd: {IT.highpass_power_fraction(106.25e9, 6e9):.4f}")

p = rx_interference_profile("802.3ck-2022-162-CR")
ch = tolerance_channel(p, "Test 2")
h = ch.network.two_port(f).s21
print(f"Test 2 channel: the PCB trace model, {ch.length_mm:.0f} mm, {ch.il_db:.3f} dB at 26.56 GHz (range 23.625 to 24.625)")
print(f"sigma at the Tx test reference: flat {sigma * 1e3:.2f} mV, high-passed {IT.highpass_noise_rms(sigma, fb, 6e9) * 1e3:.2f} mV; "
      f"at the receiver: {IT.filtered_noise_rms(sigma, f, h * 1j * f / 6e9 / (1 + 1j * f / 6e9), fb) * 1e3:.2f} mV")

blue, orange, ink, muted = "#2a78d6", "#eb6834", "#3d3d3d", "#8c8c8c"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.8))
x = f / fb
with np.errstate(divide="ignore"):
    ax1.plot(x, 10 * np.log10(white / IT.nsd_average(f, white, 1e9, fb)), color=blue, lw=2, label="white, by 93C's average")
    ax1.plot(x, 10 * np.log10(hp / IT.nsd_average(f, hp, 8e9, fb)), color=orange, lw=2, label="high-pass, by the mask's average")
ax1.plot(x, t93c.upper_db(f), color=ink, lw=1.2, label="Annex 93C (f_NSD1 = 1 GHz)")
ax1.plot(x, t93c.lower_db(f), color=ink, lw=1.2)
ax1.plot(x, mask.upper_db(f), color=muted, lw=1.2, ls="--", label="162 and 179 mask")
ax1.plot(x, mask.lower_db(f), color=muted, lw=1.2, ls="--")
ax1.set_ylim(-15, 6)
ax1.set_xlabel("f / f_b")
ax1.set_ylabel("Normalized NSD (dB)")
ax1.legend(fontsize=7, loc="lower right")
ax1.grid(True, color="#e6e6e6", lw=0.6)

g = f / 1e9
ax2.plot(g, 1e15 * white, color=blue, lw=2, label="flat source")
ax2.plot(g, 1e15 * hp * IT.highpass_power_fraction(fb, 6e9), color=orange, lw=2, label="through the high-pass")
ax2.plot(g, 1e15 * hp * IT.highpass_power_fraction(fb, 6e9) * np.abs(h) ** 2, color=orange, lw=2, ls="--",
         label="and through Test 2's channel")
ax2.set_xlabel("Frequency (GHz)")
ax2.set_ylabel("One-sided NSD (V$^2$/Hz $\\times 10^{15}$)")
ax2.legend(fontsize=7)
ax2.grid(True, color="#e6e6e6", lw=0.6)
fig.tight_layout()
plt.show()
