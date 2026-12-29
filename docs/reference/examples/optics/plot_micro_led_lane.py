"""
A 4 Gb/s lane from a micro-LED, read to 1e-12
=============================================

One lane of a wide, slow optical link, built from device models by its profile (:mod:`linkelf.profiles.micro_led_npo`, :doc:`/guide/micro_led_lane`): a blue micro-LED behind a voltage-mode driver, 10 m of multimode fiber, a lateral silicon photodiode behind a lens, a TIA and a slicer, with no equalizer. Its run reads
each bit of a PRBS15 at the slicer, its neighbours' interference and its own noise, and gives the light the lane can still lose at a bit error ratio of 1e-12, a model's estimate that the guide holds against published links; it also prints the energy of a bit, for the lane as it stands and under a light code across the channels, whose diode is driven less.

The eye is the voltage at the slicer, simulated with every noise and jitter on, at the full received light. Its edges are the diode's carriers and the fiber's colours. The dashed line is the slicer's threshold.
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from linkelf.blocks import Probe
from linkelf.core.noise.jitter import UntrackedJitterWarning
from linkelf.core.types import Stimulus
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.micro_led_npo import LIGHT_CODE, corner_values, micro_led_npo_profile
from linkelf.system.build import build_link
from linkelf.system.config import configure
from linkelf.system.run import run_system

p = micro_led_npo_profile()
lane = run_system(configure(build_link(p), p), TimeDomainEngine(), n_symbols=2000)
r = lane.values["reading"]
print(f"extinction ratio {r['extinction_db']:.1f} dB, received OMA {r['rx_oma_dbm']:.1f} dBm, sensitivity {r['sensitivity_oma_dbm']:.1f} dBm, margin {r['margin_db']:.1f} dB")
print("pJ/bit: " + ", ".join(f"{k} {v:.2f}" for k, v in r["pj_per_bit"].items()))
print("noise at the slicer at the target, mV RMS: " + ", ".join(f"{k} {v * 1e3:.2f}" for k, v in r["noise_at_target_v"].items()))

q = micro_led_npo_profile(**corner_values("light_fec"))                # the same lane under a light code across the channels
light = run_system(configure(build_link(q), q), TimeDomainEngine(), n_symbols=2000).values["reading"]
print(f"under the light code: {light['target']:.2g} at the slicer, margin {light['margin_db']:.1f} dB, {light['pj_per_bit']['total']:.2f} pJ/bit, {light['pj_per_bit']['total'] * (1 + LIGHT_CODE['parity'] / LIGHT_CODE['data']):.2f} for a bit of payload")

m, n = 32, 9000
settled = configure(build_link(p, ac=False), p)                        # without the loop that takes the mean out, which needs 51,000 symbols to settle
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
