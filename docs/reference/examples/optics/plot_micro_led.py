"""
A micro-LED's speed: its carriers, its size and its driver
==========================================================

A light-emitting diode has no resonance to ride: it is as fast as its carriers recombine, which is faster the denser they are, and as its junction can be charged. :class:`~linkelf.core.signal.optical.micro_led.MicroLedLaw` solves the two together
(:doc:`/blocks/micro_led`). The left plot is the -3 dB bandwidth against the current density for diodes of one published wafer made for speed. From 50 ohm (lines) each has a least bandwidth: below it the driver holds the voltage and the diode's own resistance no longer slows it. From a current
source (dashes) the carriers alone decide, and the fewer they are the slower. The dots are the published points of the two sizes the wafer's values were fitted to, with its light curve.

The right plot is what a link pays: the light against the current, by size. A small diode is dense and fast, and its light bends first.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.optical.vcsel import VcselPort
from linkelf.profiles.micro_led import micro_led_law
from linkelf.viz.theme import PALETTE, style

# read off B. Pezeshki et al., OFC 2021, Fig. 1a: A/cm^2, GHz
READ = {4: ((20, 1.405), (50, 1.29), (100, 1.165), (300, 0.85), (500, 0.80), (1000, 0.85), (3000, 1.275), (6000, 1.88), (9000, 2.40)),
        8: ((10, 1.51), (30, 1.335), (100, 1.01), (300, 0.725), (500, 0.72), (1000, 0.82), (3000, 1.35), (6000, 2.06), (9000, 2.73))}

density = np.geomspace(10, 1e4, 60) * 1e4                                  # A/m^2
with style():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    for color, um in zip(PALETTE, (4, 8)):
        led = micro_led_law(diameter_m=um * 1e-6)
        i = density * led.area_m2
        left.semilogx(density / 1e4, [led.bandwidth_hz(x, port=VcselPort(r_ohm=50.0)) / 1e9 for x in i], color=color, label=f"{um} µm, from 50 Ω")
        left.plot(*zip(*READ[um]), "o", color=color, markersize=5)
    led = micro_led_law(diameter_m=4e-6)
    left.semilogx(density / 1e4, [led.bandwidth_hz(x) / 1e9 for x in density * led.area_m2], "--", color=PALETTE[2], label="any size, from a current source")
    left.set(xlabel="current density (A/cm²)", ylabel="bandwidth (GHz)", ylim=(0, 3))
    left.legend()
    current = np.linspace(0.01, 1.0, 100) * 1e-3
    for color, um in zip(PALETTE, (4, 8, 16)):
        right.plot(current * 1e3, micro_led_law(diameter_m=um * 1e-6).steady(current).power_w * 1e6, color=color, label=f"{um} µm")
    right.set(xlabel="current (mA)", ylabel="light (µW)")
    right.legend()

fast = micro_led_law().with_bandwidth(1.5e9, 5e-4)
s = fast.steady(5e-4)
print(f"1.5 GHz at 0.5 mA from 50 ohm: {fast.diameter_m * 1e6:.1f} um across, {fast.current_density(5e-4) * 1e-7:.1f} kA/cm^2, {s.voltage_v:.2f} V, {s.power_w * 1e6:.0f} uW, {100 * s.efficiency:.0f} % efficient")
plt.show()
