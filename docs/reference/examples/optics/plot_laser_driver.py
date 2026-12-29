"""
Three drivers for one laser: how fast each is into a micro-VCSEL's own resistance
==================================================================================

A 1060 nm micro-VCSEL of 312 ohm, modulated by 3.4 mA about 5 mA at 32 Gb/s NRZ through a flip-chip bump, by three circuits built from that request
(:mod:`linkelf.core.signal.analog.laser_driver_circuit`, an example device table). Every one settles the laser at the same two levels, 4.0 dB apart. What differs is what discharges the node between them.

A current-steering stage with no termination leaves it to the laser: its 312 ohm on the driver's drains, the pads and the laser's own capacitance, which this laser's paper does not give and which is assumed to be 40 fF. A back
termination of 75 ohm with a peaking coil opens the eye, for five times the tail. A push-pull stage opens it nearly as far for a little over half that power; its devices are sized to carry the laser's whole current in both levels, and since
the laser's own voltage swing of 1.06 V is more than one of them holds, it is a stack.

Each eye is the light at the laser's output, simulated with the driver's and the laser's own noise, before any fiber or receiver.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from linkelf.blocks import LaserDriver, Vcsel
from linkelf.core.signal.analog.laser_driver_circuit import CurrentSteeringLaserDriver, PushPullLaserDriver
from linkelf.core.signal.analog.laser_driver_contract import LaserDriverResponse, LaserLoad
from linkelf.core.types import Chunk, TimeBase
from linkelf.devices import load_device_table
from linkelf.profiles.vcsel import laser_package, vcsel_law

tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
law, table = vcsel_law("micro_1060nm_3um"), load_device_table("example_finfet")
load, ask = LaserLoad(law, laser_package("flip_chip_bump")), LaserDriverResponse(swing_a=3.4e-3, bias_a=5e-3, f_b_hz=32e9)
steering, push_pull = (t.device_from_table(table) for t in (CurrentSteeringLaserDriver, PushPullLaserDriver))
drivers = {
    "steering, no termination": CurrentSteeringLaserDriver.from_response(ask, load, **steering),
    "steering, 75 ohm and a coil": CurrentSteeringLaserDriver.from_response(ask, load, r_bt_ohm=75.0, peaking_h=3e-10, **steering),
    "push-pull": PushPullLaserDriver.from_response(ask, load, **push_pull),
}
for name, c in drivers.items():
    print(f"{name:28s} supply {c.supply_v:.2f} V, {c.r_port_ohm:6.0f} ohm and {c.c_port_f * 1e15:3.0f} fF of its own, edge {c.edge_exact_s() * 1e12:4.1f} ps, {c.power_w()['total'] / 32e9 * 1e12:.2f} pJ/bit")

m, n, skip = tb.samples_per_ui, 5000, 200
bits = np.random.default_rng(3).integers(0, 2, n)
RAMP = ["#0e3d7e", "#0f4a96", "#1757ac", "#1b64be", "#2370cd", "#257de0", "#338ced", "#519ced", "#6aabf1", "#84b9f3", "#9dc8f7", "#b6d5f8", "#cce3fd"]
fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.9), sharey=True, facecolor="#0b0b0b")
for ax, (name, c) in zip(axes, drivers.items()):
    driver = LaserDriver("driver", tb, c)
    laser = Vcsel("vcsel", tb, law, 5e-3, langevin=True, **driver.laser_port())
    drive = driver.process(Chunk(np.repeat(bits - 0.5, m), 0, tb, "waveform", "V"), driver.init_state(tb, np.random.default_rng(1))).out
    power = np.abs(laser.process(drive, laser.init_state(tb, np.random.default_rng(2))).out.values[skip * m:]) ** 2 * 1e3
    one = bits[skip:-3] > 0
    slots = np.stack([power[k:k + m * one.size:m] for k in range(3 * m)])             # each symbol's light, up to three symbols after its start
    phase = int(np.argmax(slots[:, one].mean(axis=1) - slots[:, ~one].mean(axis=1)))         # where its two levels are furthest apart
    whole = power[:power.size // (2 * m) * 2 * m]
    t = (np.tile((np.arange(2 * m) + 0.5) / m, whole.size // (2 * m)) - (phase + 0.5) / m + 1) % 2 - 1
    density, _, py = np.histogram2d(t, whole, bins=(2 * m, 220), range=((-1, 1), (0.8, 5.8)))
    z = np.log10(1 + density.T)
    z = np.clip(z / np.percentile(z[z > 0], 99.5), 0, 1)
    image = LinearSegmentedColormap.from_list("scope", RAMP)(z)
    image[..., 3] = np.where(z > 0, 0.25 + 0.75 * np.sqrt(z), 0.0)
    ax.set_facecolor("#0b0b0b")
    ax.imshow(image, origin="lower", aspect="auto", extent=(-1, 1, py[0], py[-1]), interpolation="bilinear", zorder=2)
    ax.grid(color="#303030", linewidth=0.6)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#303030")
    ax.tick_params(colors="#9c9c9c")
    ax.set_xticks([-1, -0.5, 0, 0.5, 1])
    ax.set_xlabel("time (UI)", color="#9c9c9c")
    ax.set_title(name, color="#efefef", fontsize=10)
axes[0].set_ylabel("power (mW)", color="#9c9c9c")
fig.tight_layout()
plt.show()
