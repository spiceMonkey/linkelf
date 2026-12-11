"""
A run at the settings given
===========================

:func:`linkelf.system.run_system` is the public entry: an engine runs a configured link, and a search happens only when an optimizer is
passed. With none, the run is :class:`linkelf.engines.base.NoSearch`, one evaluation at the settings the blocks hold.
A link built from blocks is walked through their stages, so a setting changed on the link is what the next run evaluates:
:func:`linkelf.system.at_settings` gives the same configuration at another sampling phase, and the figure follows it. The record says
what ran and whether it searched.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, Sampler
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import TimeBase
from linkelf.engines.base import BayesianSearch, GridSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.system import at_settings, configure, run_system

M = 16
tb = TimeBase(ui_s=1e-10, samples_per_ui=M)
t = np.arange(10 * M, dtype=float)
channel = (1 - 0.3 ** (1 / M)) * 0.3 ** (t / M)                  # the channel's impulse response, a short decay
tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.5)
link = Link.chain(tx, ConvolutionFIR("channel", channel, tb), Sampler("sampler", tb, phase_samples=M + tx.delay_samples), DecisionFeedback("dfe", pam_levels(2), tb))
conf = configure(link)

# %%
# One run: no optimizer, so no search. The result carries the settings it ran at and the link at them.
one = run_system(conf, StatisticalEngine())
print("margin at the target:", round(one.values["margin_db"][0], 2), "dB")
print("optimizer:", one.provenance.search.optimizer, " evaluated:", one.provenance.search.evaluated)
print("sampler phase:", one.settings["sampler.phase_samples"])

# %%
# The sampling phase across a UI, each a run at the setting given. Nothing here chooses: this loop only reads the figure.
phases = np.arange(0, 2 * M) + tx.delay_samples + M / 2
margin = [run_system(at_settings(conf, {"sampler.phase_samples": float(p)}), StatisticalEngine()).values["margin_db"][0] for p in phases]

# %%
# A search is an optimizer passed by name. :class:`~linkelf.engines.base.GridSearch` runs every listed phase and keeps the first best by
# the default objective, the margin the distribution at the slicer leaves at the target; :class:`~linkelf.engines.base.BayesianSearch`
# runs a few, chosen as it goes, and its record says the result is an estimate.
knobs = {"sampler.phase_samples": [float(p) for p in phases]}
grid = run_system(conf, StatisticalEngine(), optimizer=GridSearch(knobs))
guess = run_system(conf, StatisticalEngine(), optimizer=BayesianSearch(knobs, n_init=4, n_iter=6, seed=1))
for res in (grid, guess):
    s = res.provenance.search
    print(f"{s.optimizer:15s} phase {res.settings['sampler.phase_samples']:.0f}  margin {res.values['margin_db'][0]:.3f} dB  runs {s.evaluated}  estimate {s.estimate}")

fig, ax = plt.subplots(figsize=(7.2, 2.8))
ax.plot((phases - tx.delay_samples) / M, margin, ".-", color="#2a78d6", label="each phase")
for res, marker in ((grid, "o"), (guess, "x")):
    ax.plot((res.settings["sampler.phase_samples"] - tx.delay_samples) / M, res.values["margin_db"][0], marker, ms=9, color="#eb6834",
            label=res.provenance.search.optimizer)
ax.set_xlabel("Sampling phase (UI)")
ax.set_ylabel("Margin at the target (dB)")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
