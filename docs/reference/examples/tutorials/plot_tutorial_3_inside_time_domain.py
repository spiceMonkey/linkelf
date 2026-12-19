"""
Tutorial 3: inside the time-domain run
======================================

Lesson 2 counted the time domain's errors. Here is what happens on the way: the waveform after each block, the eye where the
sampler reads it, the decisions against the symbols sent, and a loop that runs while the symbols flow, an adaptation that sets the
DFE's taps from the slicer's error as a receiver does.

The link is lesson 2's, built again (each lesson runs on its own): NRZ at 25.78125 GBd over a 300 mm board trace, a CTLE, receiver
noise, a sampler at the pulse's peak and a DFE, this time with more receiver noise, the CTLE at its flattest setting (0 dB, no
peaking), so that the DFE has post-cursors to take out, and DFE taps that start at zero.
"""

# %%
# The waveform after each block
# -----------------------------
#
# A time-domain run keeps the output of each block named in ``record``. The run's ``values["outputs"]`` holds, per block, where the
# record starts and the samples (16 per UI here; the sampler's one per UI). :func:`~linkelf.viz.observe.recorded` reads any of them
# on a common time axis in UI.

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import BoardNetwork, Ctle, CtleStage, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines.adapters import EqualizerAdaptation
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import at_settings, configure, run_system
from linkelf.viz.eye import eye_density
from linkelf.viz.observe import recorded

F_B, M = 25.78125e9, 16
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
NRZ = design_profile("nrz", values={"n_levels": 2})
sigma = 0.05                                                                     # receiver noise, V RMS
psd = 2 * sigma ** 2 * tb.dt_s                                                   # white, over the grid's band
noise = NoiseAdder("rx_noise", (NoiseSource.voltage("rx", f_hz=[0.0, 0.5 / tb.dt_s], psd_v2_per_hz=[psd, psd]),), tb)
tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.4, ffe_taps=(-0.1, 0.9), jitter_rj_ui=0.01)
# No clock recovery follows this transmitter's jitter, so each run of this link says so with an UntrackedJitterWarning:
# the run counts all of the jitter, its slow part too, as a receiver without a clock recovery would see it.
trace = BoardNetwork("trace", 300.0, 100.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3)
ctle = Ctle("ctle", tb, CtleStage(F_B / 4, F_B / 4, F_B, tuple(np.arange(-12.0, 1.0, 1.0))), index=12)
arrival = tx.delay_samples + round(trace.length_mm * trace.tau_ns_per_mm * 1e-9 / tb.dt_s)


def link_with(dfe_taps, taps_input=False, phase=float(arrival + M)):
    """The link, its DFE at the taps given; with ``taps_input`` the DFE takes its taps from a loop."""
    return Link.chain(tx, trace, ctle, noise, Sampler("sampler", tb, phase_samples=phase),
                      DecisionFeedback("dfe", [-1.0, 1.0], tb, taps=tuple(dfe_taps), taps_input=taps_input))


# the sampler at the pulse's peak and the slicer's levels at the cursor, from the walk's pulse (lesson 2)
stat, td = StatisticalEngine(), TimeDomainEngine()
w = run_system(configure(link_with((0.0, 0.0)), NRZ), stat)
peak = float(arrival + M + int(np.argmax(w.values["pulses"]["through"])) - w.values["cursor"])
w = run_system(configure(link_with((0.0, 0.0), phase=peak), NRZ), stat)
h, c = w.values["pulses"]["through"], w.values["cursor"]
levels = h[c] * np.array([-1.0, 1.0])
zf = h[c + M * np.arange(1, 4)] / h[c]                                           # the taps that cancel the first three post-cursors


def configured(dfe_taps, taps_input=False):
    return at_settings(configure(link_with(dfe_taps, taps_input, peak), NRZ), {"dfe.levels_v": levels})


run = run_system(configured((0.0, 0.0, 0.0)), td, stimulus=Stimulus("PRBS13"), n_symbols=20_000, seed=1,
                 record=("tx", "trace", "ctle", "rx_noise", "sampler"))
fig, ax = plt.subplots(5, 1, figsize=(7.6, 6.4), sharex=True)
for a, name in zip(ax, ("tx", "trace", "ctle", "rx_noise", "sampler")):
    rec = recorded(run, name)
    keep = (rec.x_ui >= 1000) & (rec.x_ui < 1040)
    a.plot(rec.x_ui[keep], rec.y[0][keep] * 1e3, ".-" if name == "sampler" else "-", lw=0.9, ms=3, color="#2a78d6")
    a.set_ylabel(f"{name}\n(mV)", fontsize=8)
ax[-1].set_xlabel("UI")
fig.suptitle("40 UI of the same symbols after each block")
fig.tight_layout()
plt.show()

# %%
# The eye
# -------
#
# Fold the waveform before the sampler into one UI around the sampling instant and count where it goes: the eye. Its opening at
# the sampling instant is what the slicer has to work with; its spread is the noise, the jitter and the intersymbol interference
# the DFE has not yet taken out.

def traces(name, first_ui=2000, n=400):
    """Two-UI windows of a block's recorded output, each centred on a sampling instant, and their time axis in UI."""
    rec = recorded(run, name)
    n0 = int(round(rec.x_ui[0] * M))                                             # the record's first sample
    centres = (peak + M * np.arange(first_ui, first_ui + n)).astype(int) - n0
    return np.arange(-M, M + 1) / M, np.array([rec.y[0][c - M: c + M + 1] for c in centres])


fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.2), sharey=True)
for a, name, title in ((ax[0], "ctle", "after the CTLE"), (ax[1], "rx_noise", "with the receiver's noise")):
    t, windows = traces(name)
    a.plot(t, windows.T * 1e3, color="#2a78d6", lw=0.5, alpha=0.08)
    a.axvline(0.0, color="#eb6834", lw=1, ls=":")
    a.set(xlabel="UI from the sampling instant", title=f"The eye {title}")
ax[0].set_ylabel("mV")
fig.tight_layout()
plt.show()

# %%
# The same samples as a density, the form :func:`~linkelf.viz.eye.eye_density` draws, at the sampler's input: where the traces
# crowd, the colour is dark.

t, windows = traces("rx_noise", n=2000)
fig, ax = plt.subplots(figsize=(5.6, 3.2))
span = ((-1 - 0.5 / M, 1 + 0.5 / M), (float(windows.min()), float(windows.max())))      # a time bin centred on each sample
eye_density(ax, np.tile(t, windows.shape[0]), windows.ravel(), bins=(2 * M + 1, 120), range=span, cmap="Blues", alpha=0.9)
ax.axvline(0.0, color="#eb6834", lw=1, ls=":")
ax.set(xlabel="UI from the sampling instant", title="The eye at the sampler's input, as a density")
fig.tight_layout()
plt.show()

# %%
# The decisions and the errors
# ----------------------------
#
# The engine aligns its decisions with the symbols sent (``delay_ui`` is the delay it found) and counts from where the record is
# settled (``counted_from_ui``). ``errors`` holds the count.

start, decided = run.values["decisions"]
sent = run.values["symbols"][start: start + decided.size]
e = run.values["errors"]
print(f"delay {run.values['delay_ui']} UI; counted from UI {run.values['counted_from_ui']}; "
      f"{e.bit_errors} bit errors in {e.n_bits:,} bits (BER {run.values['ber']:.2e})")
wrong = np.flatnonzero(decided != sent)
print(f"the first wrong decisions at UI {(start + wrong[:5]).tolist()}")

# %%
# An adaptation that runs
# -----------------------
#
# A loop is a block of its own off the through path, joined to the block it drives by a route with a latency (here 1 UI).
# :class:`~linkelf.engines.adapters.EqualizerAdaptation` with ``rule="lms"`` moves the DFE's taps by the slicer's error on its own
# decisions, every 16 UI. Its ``mode="live"`` needs the engine's closed-loop mode, in which every update lands at an absolute symbol
# index, so the result does not depend on how the run is cut into chunks. The DFE starts from zero; the taps it reaches are close to
# the ones that cancel the pulse's post-cursors, read from the walk's pulse, and on the same 200,000 bits the errors fall.

adaptive = link_with((0.0, 0.0, 0.0), taps_input=True, phase=peak)
adaptive.adapters["adapt"] = EqualizerAdaptation("adapt", tb, mode="live", rule="lms", mu_dfe=0.02, update_ui=16)
adaptive.add_route("adapt", "dfe", "taps", 1)
conf = at_settings(configure(adaptive, NRZ), {"dfe.levels_v": levels})
adapted = td.run(conf, Stimulus("PRBS13"), 200_000, mode="closed_loop", seed=1, skip_ui=100_000)
updates = adapted.values["loops"]["adapt"]["updates"]                            # rows: UI, MSE, then the taps
final = updates[-1, -3:]
print(f"taps after {updates.shape[0]} updates: {np.round(final, 3).tolist()}; from the pulse: {np.round(zf, 3).tolist()}")
for name, taps in (("the DFE off", (0.0, 0.0, 0.0)), ("the adapted taps", final)):
    count = run_system(configured(taps), td, stimulus=Stimulus("PRBS13"), n_symbols=200_000, seed=1).values["errors"]
    print(f"with {name:16s}: {count.bit_errors:4d} errors in {count.n_bits:,} bits")

fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.0))
for k in range(3):
    ax[0].plot(updates[:, 0] / 1e3, updates[:, -3 + k], lw=0.8, label=f"tap {k + 1}")
    ax[0].axhline(zf[k], color="#9aa4b1", ls=":", lw=1)
ax[0].set(xlabel="kUI", ylabel="tap weight", title="DFE taps, LMS from zero (dotted: from the pulse)")
ax[0].legend(fontsize=7, frameon=False)
window = 128                                                                     # updates averaged per point
mse = np.convolve(updates[:, 1], np.ones(window) / window, mode="valid")
ax[1].plot(updates[window - 1:, 0] / 1e3, mse * 1e6, lw=0.9, color="#2a78d6")
ax[1].set(xlabel="kUI", ylabel="mV²", title=f"Slicer error, mean square of {window} updates")
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/objects`, its section on when to use the time domain; :doc:`/guide/block_link`, a link's run in both engines.
# - :doc:`/blocks/equalizer_adaptation` and :doc:`/blocks/ctle_adaptation`: the loops that set an equalizer's taps and a CTLE's
#   setting; :doc:`/blocks/decision_feedback`, :doc:`/blocks/sampler`.
# - :doc:`/api/engines.timedomain.engine` (modes, chunks, what a run records), :doc:`/api/viz.observe`, :doc:`/api/viz.eye`.
# - The gallery's :ref:`sphx_glr_auto_examples_td_plot_adaptation.py` (the fit rule, a CTLE's loop) and
#   :ref:`sphx_glr_auto_examples_td_plot_td_engine.py` (crosstalk, chunks).
# - The next lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_4_clock_recovery.py`, closes a clock recovery loop.
