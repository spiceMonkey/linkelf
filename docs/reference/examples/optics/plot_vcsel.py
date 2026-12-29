"""
A directly modulated laser: what its rate equations give at each bias
=====================================================================

A 1060 nm micro-VCSEL with a 3 um aperture (:mod:`linkelf.profiles.vcsel`, ``micro_1060nm_3um``), built from its published light and
voltage curves and small-signal response, behind a 50 ohm driver. Nothing about its speed or its noise is typed in: both follow from the
carriers, the photons and the heat of :class:`~linkelf.core.signal.optical.vcsel.RateEquationLaw`.

Left: the light and the voltage against the current. Middle: the response from the driver to the light at four biases, with the resonance moving up
and its peak flattening as the current grows. Right: the relative intensity noise of the light that leaves, with its shot noise, at the same biases, from the Langevin forces in closed form,
its peak at the same resonance; at 5 and 7 mA and low frequency it is below shot noise, dotted, since a quiet current makes quiet light. The paper does not say whether its response is in optical or electrical dB; this is the optical reading, which fits better, and
``micro_1060nm_3um_electrical`` is the other. It publishes no noise for this laser, so the noise is the model's, on an assumed photon lifetime and injection efficiency.

Below: the optical eye at 32 Gb/s NRZ, 0.4 V peak to peak into 50 ohm about a 5 mA bias, simulated by :class:`~linkelf.blocks.optical.Vcsel` with its own noise,
at the laser's output before any fiber or receiver. The two edges differ: the light overshoots quickly on the rise and dips slowly on the fall, since the resonance is faster
where the laser is bright, which no linear filter does.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from linkelf.blocks import TxPort, Vcsel
from linkelf.core.noise.optical.vcsel import shot_rin
from linkelf.core.signal.optical.vcsel import VcselPort
from linkelf.core.types import Chunk, TimeBase
from linkelf.profiles.vcsel import vcsel_law, vcsel_use
from linkelf.viz.theme import PALETTE, style

law = vcsel_law("micro_1060nm_3um")
port = VcselPort(50.0)
biases = (2e-3, 3e-3, 5e-3, 7e-3)
f = np.linspace(0.05e9, 30e9, 400)

with style():
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.6))
    i = np.linspace(0.05e-3, 7e-3, 120)
    s = law.steady(i)
    axes[0].plot(i * 1e3, s.power_w * 1e3, color=PALETTE[0])
    axes[0].set(xlabel="current (mA)", ylabel="light (mW)", title="Light and voltage")
    volts = axes[0].twinx()
    volts.plot(i * 1e3, s.voltage_v, color=PALETTE[1], linestyle="--")
    volts.set_ylabel("voltage (V), dashed")
    volts.grid(False)
    for bias, color in zip(biases, PALETTE):
        h = np.abs(law.small_signal(f, bias, port=port, thermal=False))
        axes[1].plot(f / 1e9, 20 * np.log10(h / h[0]), color=color, label=f"{bias * 1e3:g} mA")
        at = law.steady(bias)
        shot = shot_rin(at.power_w, at.wavelength_m)
        axes[2].plot(f / 1e9, 10 * np.log10(law.rin(f, bias, port=port) + shot), color=color, label=f"{bias * 1e3:g} mA")
        axes[2].axhline(10 * np.log10(shot), color=color, linestyle=":", linewidth=0.8)
    axes[1].set(xlabel="frequency (GHz)", ylabel="response (dB, 20 log)", title="Response behind 50 ohm", ylim=(-15, 8))
    axes[2].set(xlabel="frequency (GHz)", ylabel="RIN (dB/Hz)", title="RIN with shot noise")
    axes[1].legend(loc="lower left")
    fig.tight_layout()
    plt.show()

# %%
# The eye, in the look of a sampling scope: a persistence density over two symbols.

tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
m, n, skip = tb.samples_per_ui, 12000, 400
laser = Vcsel("vcsel", tb, law, **vcsel_use("micro_1060nm_3um"), langevin=True, drive_port=TxPort("drv", r_ohm=50.0, c_f=20e-15))
bits = np.random.default_rng(3).integers(0, 2, n) * 2.0 - 1.0
edge = np.minimum((np.arange(m) + 0.5) / m * 4, 1.0)                                   # edges of a quarter of a symbol
drive = (np.roll(bits, 1)[:, None] + (bits - np.roll(bits, 1))[:, None] * edge).ravel() * 0.2
field = laser.process(Chunk(drive, 0, tb, "waveform", "V"), laser.init_state(tb, np.random.default_rng(1))).out.values
power = np.abs(field[skip * m:]) ** 2 * 1e3
one = bits[skip:-2] > 0
slots = np.stack([power[k:k + m * one.size:m] for k in range(2 * m)])                 # each symbol's light, up to two symbols after its start
opening = np.percentile(slots[:, one], 1, axis=1) - np.percentile(slots[:, ~one], 99, axis=1)
phase = int(np.argmax(opening))                                                        # where the eye is most open: the laser's delay
levels = slots[phase, ~one].mean(), slots[phase, one].mean()

whole = power[:power.size // (2 * m) * 2 * m]
t = np.tile((np.arange(2 * m) + 0.5) / m, whole.size // (2 * m)) - (phase + 0.5) / m
t = (t + 1) % 2 - 1
pad = 0.06 * np.ptp(whole)
density, tx, py = np.histogram2d(t, whole, bins=(2 * m, 220), range=((-1, 1), (whole.min() - pad, whole.max() + pad)))
z = np.log10(1 + density.T)
z = np.clip(z / np.percentile(z[z > 0], 99.5), 0, 1)
RAMP = ["#0e3d7e", "#0f4a96", "#1757ac", "#1b64be", "#2370cd", "#257de0", "#338ced", "#519ced", "#6aabf1", "#84b9f3", "#9dc8f7", "#b6d5f8", "#cce3fd"]
image = LinearSegmentedColormap.from_list("scope", RAMP)(z)
image[..., 3] = np.where(z > 0, 0.25 + 0.75 * np.sqrt(z), 0.0)

fig, ax = plt.subplots(figsize=(8, 4.4), facecolor="#0b0b0b")
ax.set_facecolor("#0b0b0b")
ax.imshow(image, origin="lower", aspect="auto", extent=(-1, 1, py[0], py[-1]), interpolation="bilinear", zorder=2)
ax.grid(color="#303030", linewidth=0.6)
ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_color("#303030")
ax.tick_params(colors="#9c9c9c")
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel("time (UI)", color="#9c9c9c")
ax.set_ylabel("power (mW)", color="#9c9c9c")
fig.tight_layout()
plt.show()

er = 10 * np.log10(levels[1] / levels[0])
print(f"at {laser.bias_a * 1e3:g} mA: {law.steady(laser.bias_a).power_w * 1e3:.2f} mW, {laser.bandwidth_hz() / 1e9:.1f} GHz behind its driver; "
      f"levels {levels[0]:.2f} and {levels[1]:.2f} mW, extinction ratio {er:.1f} dB")
