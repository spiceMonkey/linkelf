"""
A 32 Gb/s lane from a micro-VCSEL, read to 1e-12
================================================

One lane of a parallel optical link, built from device models by its profile (:mod:`linkelf.profiles.vcsel_npo`, :doc:`/guide/vcsel_lane`): a 1060 nm micro-VCSEL behind its driver and a flip-chip bump, 50 m of multimode fiber,
a photodiode, a TIA and a slicer. Its run reads each bit of a PRBS15 at the slicer, its neighbours' interference and its own noise, and gives the light the lane can still lose at a bit error ratio of 1e-12.

The eye is the voltage at the slicer, simulated with every noise and jitter on, at the full received light, with no equalizer. The dashed line is the slicer's threshold.
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from linkelf.blocks import Probe
from linkelf.core.noise.jitter import UntrackedJitterWarning
from linkelf.core.types import Stimulus
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.vcsel_npo import vcsel_npo_profile
from linkelf.system.build import build_link
from linkelf.system.config import configure
from linkelf.system.run import run_system

p = vcsel_npo_profile()
lane = run_system(configure(build_link(p), p), TimeDomainEngine(), n_symbols=2000, check=False, progress=False)
r = lane.values["reading"]
print(f"extinction ratio {r['extinction_db']:.1f} dB, received OMA {r['rx_oma_dbm']:.1f} dBm, sensitivity {r['sensitivity_oma_dbm']:.1f} dBm, margin {r['margin_db']:.1f} dB")
print("pJ/bit: " + ", ".join(f"{k} {v:.2f}" for k, v in r["pj_per_bit"].items()))
print("noise at the slicer, mV RMS: " + ", ".join(f"{k} {v * 1e3:.2f}" for k, v in r["noise_here_v"].items()))

m, n = 32, 9000
settled = configure(build_link(p, ac=False), p)                        # without the loop that takes the mean out, which needs 40,000 symbols to settle
with warnings.catch_warnings():
    warnings.simplefilter("ignore", UntrackedJitterWarning)            # the jitter stated is what a forwarded clock leaves
    run = TimeDomainEngine().run(settled, Stimulus("PRBS15"), n, record=(Probe("sampler", point="in", kind="waveform"),), seed=3)
first, y = run.values["inputs"]["sampler"]
phase = lane.settings["sampler.phase_samples"]
y = np.asarray(y)[300 * m:] * 1e3
t = (np.arange(y.size) + first - phase + 0.5) / m
t = (t + 1) % 2 - 1
y = y - y.mean()

RAMP = ["#0e3d7e", "#0f4a96", "#1757ac", "#1b64be", "#2370cd", "#257de0", "#338ced", "#519ced", "#6aabf1", "#84b9f3", "#9dc8f7", "#b6d5f8", "#cce3fd"]
density, _, edges = np.histogram2d(t, y, bins=(2 * m, 220))
z = np.log10(1 + density.T)
z = np.clip(z / np.percentile(z[z > 0], 99.5), 0, 1)
image = LinearSegmentedColormap.from_list("scope", RAMP)(z)
image[..., 3] = np.where(z > 0, 0.25 + 0.75 * np.sqrt(z), 0.0)
fig, ax = plt.subplots(figsize=(8, 4.4), facecolor="#0b0b0b")
ax.set_facecolor("#0b0b0b")
ax.imshow(image, origin="lower", aspect="auto", extent=(-1, 1, edges[0], edges[-1]), interpolation="bilinear", zorder=2)
ax.axhline(lane.settings["slicer.thresholds_v"][0] * 1e3, color="#efefef", linestyle="--", linewidth=1, zorder=3)
ax.grid(color="#303030", linewidth=0.6)
ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_color("#303030")
ax.tick_params(colors="#9c9c9c")
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel("time (UI)", color="#9c9c9c")
ax.set_ylabel("voltage at the slicer (mV)", color="#9c9c9c")
fig.tight_layout()
plt.show()
