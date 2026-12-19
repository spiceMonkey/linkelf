"""
Tutorial 2: a link from blocks, in both engines
===============================================

Lesson 1 read a standard's reference link around a channel. Here the link is one's own, built block by block: an NRZ transmitter at
25.78125 GBd with a two-tap FFE and random jitter, a 300 mm board trace, a CTLE, receiver noise, a sampler and a decision block
with a DFE. The same configured link then runs on both engines: the statistical engine walks the blocks' stages to the distribution
at the slicer and from it the bit error ratio, and the time-domain engine runs symbols through them and counts the errors. Where both
can answer, they agree; where the ratio is low, only the statistical engine can.

:doc:`/guide/block_link` is the task page (a PAM4 link, a search of the settings, a link's network sections).
"""

# %%
# Blocks and their stages
# -----------------------
#
# Each block takes a name and the time grid, a :class:`~linkelf.core.types.TimeBase` (the unit interval and the samples per UI).
# What an engine knows of a block is the list of its stages, in order, each of four kinds: a source (symbols, noise, jitter), a
# filter (a response with memory), a transfer curve (linear for these blocks) and a decision (the sampling instant, the slice).

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from linkelf.blocks import BoardNetwork, Ctle, CtleStage, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.core.analysis.interference_tolerance import error_ratio_verdict
from linkelf.core.analysis.measure import binomial_interval
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.statistical.walk import walk
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import at_settings, configure, run_system
from linkelf.system.link_analysis import walk_ber

F_B, M = 25.78125e9, 16
DESIGN_NOISE_V = 0.02                                          # the receiver noise of the design, RMS
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)


def rx_noise(sigma_v):
    """White receiver noise of sigma_v RMS over the grid's band."""
    psd = 2 * sigma_v ** 2 * tb.dt_s
    return NoiseAdder("rx_noise", (NoiseSource.voltage("rx", f_hz=[0.0, 0.5 / tb.dt_s], psd_v2_per_hz=[psd, psd]),), tb)


tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.4, ffe_taps=(-0.1, 0.9), jitter_rj_ui=0.01)
# No clock recovery follows this transmitter's jitter, so each run of this link says so with an UntrackedJitterWarning:
# the run counts all of the jitter, its slow part too, as a receiver without a clock recovery would see it.
trace = BoardNetwork("trace", 300.0, 100.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3)
ctle = Ctle("ctle", tb, CtleStage(F_B / 4, F_B / 4, F_B, tuple(np.arange(-12.0, 1.0, 1.0))), index=6)
arrival = tx.delay_samples + round(trace.length_mm * trace.tau_ns_per_mm * 1e-9 / tb.dt_s)    # the trace's delay, in samples
sampler = Sampler("sampler", tb, phase_samples=float(arrival + M))
slicer = DecisionFeedback("dfe", [-1.0, 1.0], tb)
for block in (tx, trace, ctle, rx_noise(DESIGN_NOISE_V), sampler, slicer):
    print(f"{block.name:9s} {type(block).__name__:17s} " + ", ".join(f"{type(s).__name__} '{s.name}'" for s in block.stages()))

# %%
# A link, and a link as data
# --------------------------
#
# :meth:`Link.chain <linkelf.blocks.link.Link.chain>` connects the blocks in signal order. A link is data: a setting is changed by
# its key ``"block.knob"`` (the result is a new link), a block is replaced by name, and the whole is written as plain JSON and read
# back.

link = Link.chain(tx, trace, ctle, rx_noise(DESIGN_NOISE_V), sampler, slicer)
spec = link.to_spec()
again = Link.from_spec(json.loads(json.dumps(spec)))
print("through path:", " -> ".join(link.through))
print(f"as JSON: {len(json.dumps(spec)):,} characters; read back, the same blocks: {again.through == link.through}")
print("CTLE index held:", link.blocks["ctle"].index, "; after with_settings:",
      link.with_settings({"ctle.index": 3}).blocks["ctle"].index, "; the original keeps", link.blocks["ctle"].index)

# %%
# Configure
# ---------
#
# :func:`~linkelf.system.config.configure` puts profiles on a link and gives a configured link, which is what an engine runs. Here a
# design profile says only that the link has two levels. The configured link's record says what the profiles changed.

NRZ = design_profile("nrz", values={"n_levels": 2})
conf = configure(link, NRZ)
print(f"profiles {conf.record.names}; blocks changed: {len(conf.record.changes)}; values unused: {conf.record.unused}")

# %%
# The walk evaluates; it does not solve
# -------------------------------------
#
# ``run_system(conf, StatisticalEngine())`` walks the link at the settings its blocks hold. The sampler waits one UI past the
# trace's delay so that the first walk reads the pulse; the walk returns the pulse at the sampler and the sample it read
# (``cursor``), from which the sampler moves to the pulse's peak. The decision block's levels and its DFE taps are settings it holds:
# here they are set from the walk's pulse (two taps cancelling the first two post-cursors). An adapter would set them in the time
# domain (lesson 3). Each walk gives the signal at the slicer, ``A_s``, and the distribution of the noise and interference around it.

stat, td = StatisticalEngine(), TimeDomainEngine()
held = conf
first = run_system(held, stat)
pulse, cursor = first.values["pulses"]["through"], first.values["cursor"]
peak = conf.link.blocks["sampler"].phase_samples + (int(np.argmax(pulse)) - cursor)
conf = at_settings(conf, {"sampler.phase_samples": float(peak)})
w = run_system(conf, stat)
h, c = w.values["pulses"]["through"], w.values["cursor"]
dfe_taps = tuple(h[c + M * np.arange(1, 3)] / h[c])
conf = at_settings(conf, {"dfe.levels_v": h[c] * np.array([-1.0, 1.0]), "dfe.taps": dfe_taps})
print(f"held phase: signal {first.values['A_s'] * 1e3:.1f} mV, bit error ratio {walk_ber(walk(held)):.1e}; "
      f"at the peak with the DFE set: signal {run_system(conf, stat).values['A_s'] * 1e3:.1f} mV, "
      f"bit error ratio {walk_ber(walk(conf)):.1e}")
print(f"cursor {h[c] * 1e3:.1f} mV; DFE taps {np.round(dfe_taps, 3).tolist()}")

# %%
# Both engines on the same link
# -----------------------------
#
# The walk gives the distribution and, through :func:`~linkelf.system.link_analysis.walk_ber`, the bit error ratio at the sampling instant: the
# interference's distribution with the Gaussian noise in closed form, so that its tail is read however far out. The time domain runs
# random symbols (independent of each other, as the walk takes them) and counts. At the design's noise the walk's ratio is far below
# anything a run can count, and the time domain's count of no errors proves nothing at a target of 1e-12
# (:func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict` says how many error-free bits a proof needs). This is
# why the statistical engine is the one for low error ratios.

N_SYMBOLS = 200_000
ber_walk = walk_ber(walk(conf))
count = run_system(conf, td, stimulus=Stimulus("random"), n_symbols=N_SYMBOLS, seed=1).values["errors"]
proof = error_ratio_verdict(count.bit_errors, count.n_bits, 1e-12)
print(f"walk: BER {ber_walk:.2e};  time domain: {count.bit_errors} errors in {count.n_bits:,} bits")
print(f"against 1e-12 the count is '{proof.verdict}': a pass needs {proof.n_needed:.2g} bits with no error")

# %%
# Where both can answer, they agree
# ---------------------------------
#
# Raise the receiver's noise until the walk predicts ratios a run can count: for each target, the noise at which the walk's ratio is
# that target, found by root finding on the walk (a walk takes a fraction of a second). Then the time domain counts a million
# bits at that noise, with the count's two-sided 99 % interval. The walk's prediction falls inside the count's interval.


def at_noise(sigma_v):
    """The configured link with the receiver's noise at sigma_v."""
    return configure(conf.link.replace("rx_noise", rx_noise(sigma_v)), NRZ)


def walk_at(sigma_v):
    return walk_ber(walk(at_noise(sigma_v)))


rows = []
for target in (1e-2, 1e-3, 1e-4):
    sigma = brentq(lambda s: np.log10(walk_at(s)) - np.log10(target), 5e-3, 0.2, xtol=1e-6)
    counted = run_system(at_noise(sigma), td, stimulus=Stimulus("random"), n_symbols=1_000_000, seed=2).values["errors"]
    lo, hi = binomial_interval(counted.bit_errors, counted.n_bits, 0.99)
    rows.append((sigma, walk_at(sigma), counted.bit_errors / counted.n_bits, lo, hi))
    print(f"noise {sigma * 1e3:5.2f} mV: walk {rows[-1][1]:.2e}; time domain {rows[-1][2]:.2e} "
          f"({counted.bit_errors} errors, 99 % interval {lo:.2e} to {hi:.2e}); inside: {lo <= rows[-1][1] <= hi}")

fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.2))
ui = (np.arange(h.size) - c) / M
keep = (ui > -2) & (ui < 10)
ax[0].plot(ui[keep], h[keep] * 1e3, color="#2a78d6")
ax[0].plot([0, 1, 2], h[c + M * np.arange(3)] * 1e3, "o", color="#eb6834", label="cursor and the DFE's two taps")
ax[0].set(xlabel="UI from the cursor", ylabel="mV", title="The pulse at the sampler (walk)")
ax[0].legend(fontsize=7, frameon=False)
sigmas = [row[0] for row in rows]
sig = np.linspace(min(sigmas) * 0.9, max(sigmas) * 1.1, 25)
ax[1].semilogy(sig * 1e3, [walk_at(s) for s in sig], color="#2a78d6", label="statistical engine (walk)")
for s, _, ber, lo, hi in rows:
    ax[1].errorbar(s * 1e3, ber, yerr=[[ber - lo], [hi - ber]], fmt="o", color="#eb6834", capsize=3)
ax[1].plot([], [], "o", color="#eb6834", label="time domain, 99 % interval")
ax[1].set(xlabel="receiver noise (mV RMS)", ylabel="bit error ratio", title="The two engines")
ax[1].legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/block_link`: a PAM4 link from blocks, a search of its settings, its network sections.
# - :doc:`/guide/objects`: the main objects (a block, a link, ``configure``, profiles, an engine and its result).
# - :doc:`/blocks/index`: a page per block. :doc:`/api/engines.statistical.walk`, :doc:`/api/engines.timedomain.engine`.
# - The next lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_3_inside_time_domain.py`, looks inside the time-domain run.
