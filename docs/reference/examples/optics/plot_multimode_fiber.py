"""
Multimode fiber at 1060 nm: what a fiber is made for
====================================================

A graded-index multimode fiber brings its mode groups' delays together at one wavelength. Away from it the glass moves the best profile, and
the groups part. :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber` follows them from the profile and the glass: the left
plot is the modal bandwidth against the wavelength of a worst-case OM4 fiber, held to its grade's guidance at 850 and 953 nm (the circles), and of a
fiber made for 1060 nm at the lower bound its paper gives; the right one the detected response of 50 m at 1060 nm
(:meth:`~linkelf.blocks.optical.MultimodeFiber.intensity_response`), where 32 Gb/s NRZ has its Nyquist frequency at 16 GHz.

A profile's error decides where the bandwidth peaks: this OM4 fiber does so at 796 nm. The curves are averages over fibers with one scatter of their
groups' delays; a single fiber's may be a quarter lower or twice as high. The launches, spots of 40 and 30 um, are assumptions
(:doc:`/blocks/multimode_fiber`).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import MultimodeFiber
from linkelf.core.types import TimeBase
from linkelf.profiles.multimode_fiber import multimode_fiber
from linkelf.viz.theme import PALETTE, style

tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
wavelength = np.linspace(820e-9, 1160e-9, 69)
f = np.linspace(0, 40e9, 201)
with style():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    for color, name, label in zip(PALETTE, ("om4", "made_for_1060nm"), ("OM4, a worst case", "made for 1060 nm")):
        fiber = multimode_fiber(name)
        left.plot(wavelength * 1e9, [fiber.modal_bandwidth_hz_m(w) / 1e12 for w in wavelength], color=color, label=label)
        block = MultimodeFiber("mmf", tb, 50.0, fiber, wavelength_nm=1060.0)
        right.plot(f / 1e9, 20 * np.log10(np.abs(block.intensity_response(f))), color=color, label=label)
        print(f"{label}: {fiber.modal_bandwidth_hz_m(850e-9) / 1e9:.0f} MHz km at 850 nm, {fiber.modal_bandwidth_hz_m(1060e-9) / 1e9:.0f} at 1060 nm; 50 m at 1060 nm: "
              f"{20 * np.log10(abs(block.intensity_response(16e9))):.2f} dB at 16 GHz, its groups {fiber.rms_delay_s_per_m(1060e-9) * 50e12:.1f} ps rms")
    left.plot([850, 953], [4.7, 1.46], "o", mfc="none", color=PALETTE[0], label="OM4's guidance")
    left.set(xlabel="wavelength (nm)", ylabel="modal bandwidth (GHz km)", ylim=(0, 8))
    left.legend()
    right.axvline(16, color="0.6", lw=0.8, ls=":")
    right.annotate("16 GHz", (16.4, -2.7), fontsize=8)
    right.set(xlabel="frequency (GHz)", ylabel="detected response of 50 m (dB, 20 log)", ylim=(-6, 0.3))
    right.legend()
plt.show()
