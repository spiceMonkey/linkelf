"""
A surface-illuminated photodiode's trade: light against speed
=============================================================

A photodiode lit through its face has one thickness to choose. A thicker absorber takes more of the light and holds less charge, and its
carriers take longer to cross it. :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin` follows from its layers and diameter:
the left plot is the bandwidth into 50 ohm against the absorber's thickness at three diameters, each with its best; the right one the
responsivity each bandwidth leaves, with one pass of the light and with two (a reflecting far contact).

:meth:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin.from_response` picks the point: the smallest diameter that catches the spot,
the thickest absorber that meets the bandwidth. The material is InGaAs at 1060 nm; the velocities are the saturated ones, and the
bandwidths are the layers' own, without a pad: published devices differ from them by a few per cent to a half (:doc:`/blocks/photodetector`).
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, NullFormatter

from linkelf.core.signal.optical.pin_photodiode import SurfacePin
from linkelf.profiles.photodiode import pin_photodiode
from linkelf.viz.theme import PALETTE, style

BIAS = 10.0                                                      # V: every thickness here depleted
thickness = np.geomspace(0.15e-6, 3e-6, 60)
with style():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    for color, diameter in zip(PALETTE, (15e-6, 25e-6, 35e-6)):
        one = np.array(SurfacePin(1e-6, diameter, bias_v=BIAS).trade(thickness))
        left.semilogx(one[:, 0] * 1e6, one[:, 4] / 1e9, color=color, label=f"{diameter * 1e6:.0f} µm")
        best = int(np.argmax(one[:, 4]))
        left.plot(one[best, 0] * 1e6, one[best, 4] / 1e9, "o", color=color)
        two = np.array(SurfacePin(1e-6, diameter, bias_v=BIAS, back_reflectance=1.0).trade(thickness))
        right.plot(one[best:, 4] / 1e9, one[best:, 1], color=color, label=f"{diameter * 1e6:.0f} µm, one pass")
        k = int(np.argmax(two[:, 4]))
        right.plot(two[k:, 4] / 1e9, two[k:, 1], "--", color=color, label=f"{diameter * 1e6:.0f} µm, two")
    left.set(xlabel="absorber thickness (µm)", ylabel="bandwidth into 50 Ω (GHz)")
    left.xaxis.set_major_locator(FixedLocator([0.2, 0.5, 1.0, 2.0]))
    left.xaxis.set_major_formatter("{x:g}")
    left.xaxis.set_minor_formatter(NullFormatter())
    left.legend(title="diameter")
    right.set(xlabel="bandwidth into 50 Ω (GHz)", ylabel="responsivity (A/W)")
    right.legend(fontsize=8)

for passes, reflectance in (("one pass", 0.0), ("two passes", 1.0)):
    d = SurfacePin.from_response(bandwidth_hz=25e9, spot_m=14e-6, c_extra_f=10e-15, bias_v=4.0, back_reflectance=reflectance)
    print(f"25 GHz into 50 ohm with a 10 fF pad, a 14 um spot, {passes}: {d.absorber_m * 1e6:.2f} um of absorber, {d.diameter_m * 1e6:.1f} um across, "
          f"{d.c_junction_f * 1e15:.0f} fF, {d.responsivity_a_per_w:.2f} A/W")
published = pin_photodiode()
print(f"a published 1060 nm device: {published.c_junction_f * 1e15:.0f} fF, {published.bandwidth_hz() / 1e9:.0f} GHz, {published.responsivity_a_per_w:.2f} A/W")
plt.show()
