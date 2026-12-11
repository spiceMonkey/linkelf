"""
Tap weights and observables: what a run leaves to look at
=========================================================

A plot reads a run's result and changes nothing in it. :func:`linkelf.viz.tap_weights` draws an equalizer's taps against
their delay from the cursor, with floating banks shaded and limits marked. :func:`linkelf.viz.observable` draws anything the
run recorded, by time or by frequency: a block's output, kept with ``record=``, or a loop's updates.

Here a PAM4 link with an exponential tail adapts an Rx FFE and a DFE with a floating bank, by LMS, from cursor-only taps. The
DFE's bank sits on a reflection 12 UI after the cursor. The first plot shows the three equalizers of the link with the limits a
profile would give, and the next two show how the run got there, and the waveform in both domains.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf import viz
from linkelf.blocks import (ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Probe, Sampler, SymbolFFE)
from linkelf.engines.adapters import EqualizerAdaptation
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

F_B, M, NL = 26.5625e9, 16, 4
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", NL)})

n = np.arange(60 * M)
h = (n / 6.0) ** 2 * np.exp(-n / 6.0)
h = h / h.sum()
h[12 * M:] += 0.12 * h[:-12 * M]                                     # a reflection 12 UI later

tx = PamTransmitter("tx", tb, n_levels=NL, ffe_taps=(-0.08, 0.84, -0.08))
ch = ConvolutionFIR("channel", h, tb, 256)
pulse = np.convolve(tx.symbol_response(), ch.taps)
peak = int(np.argmax(pulse))
level = float(pulse[peak])

n_ffe, cursor, n_fixed, bank = 5, 1, 2, (11, 3)
n_dfe = bank[0] + bank[1]
link = Link.chain(tx, ch, Sampler("smp", tb, phase_samples=float(peak)),
                  SymbolFFE("ffe", np.eye(n_ffe)[cursor], tb, cursor=cursor, taps_input=True),
                  DecisionFeedback("dfe", level * pam_levels(NL), tb, taps=tuple(np.zeros(n_dfe)), taps_input=True,
                                   floating_banks=(bank,), n_fixed=n_fixed))
link.adapters["adapt"] = EqualizerAdaptation("adapt", tb, mode="live", rule="lms", mu_ffe=0.3, update_ui=16)
link.add_route("adapt", "ffe", "taps", 1)
link.add_route("adapt", "dfe", "taps", 1)

n_ui = 60000
run = TimeDomainEngine().run(configure(link, profile), Stimulus("random"), n_ui, mode="closed_loop", seed=3, skip_ui=n_ui // 2,
                             record=("channel", "smp"))
print(f"{run.values['errors'].symbol_errors} symbol errors in the second half")

columns = [*(f"ffe{i}" for i in range(n_ffe)), *(f"dfe{i}" for i in range(n_dfe))]
ffe, dfe = np.split(viz.recorded(run, ("adapt", "updates"), column=columns).y[:, -1], [n_ffe])
print("Rx FFE", ffe.round(3).tolist())
print("DFE fixed", dfe[:n_fixed].round(3).tolist(), "bank", dfe[bank[0]:].round(3).tolist())
assert np.count_nonzero(dfe[n_fixed:bank[0]]) == 0                   # the gap stays zero
assert dfe[bank[0]] > 0.03 > abs(dfe[bank[0] + 2])                   # the bank found the reflection

with viz.style():
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3), layout="constrained")
    viz.tap_weights(axes[0], tx.ffe_taps, title="Tx FFE")
    viz.tap_weights(axes[1], ffe, cursor=cursor, limits=(-0.5, 0.5), relative=True, title="Rx FFE")
    viz.tap_weights(axes[2], dfe, cursor=-1, banks=(bank,), n_fixed=n_fixed, limits=(-0.8, 0.8), legend="center",
                    title="DFE")

# %%
# How the run got there: a loop's updates are a recorded observable, and by default a tap loop shows the taps that moved.
# There are more of those here than a legend can tell apart, so ``column`` picks four.
with viz.style():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.3), layout="constrained")
    viz.observable(axes[0], run, Probe("adapt", "updates"), column=["ffe1", "ffe2", "dfe0", f"dfe{bank[0]}"], label="tap weight",
                   title="Four taps over the run")
    viz.observable(axes[1], run, ("adapt", "updates"), column="mse", unit="V²", title="The error it reads")

# %%
# A block's output, by time and by frequency. The nulls of the spectrum are the multiples of the symbol rate.
with viz.style():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.3), layout="constrained")
    viz.observable(axes[0], run, "channel", window_ui=(40000, 40060), title="The channel's output")
    viz.observable(axes[1], run, "channel", domain="frequency", timebase=tb, window_ui=(1000, None), title="Its spectrum")
plt.show()
