"""
A link from blocks, through both engines, then a search
=======================================================

The user guide's second workflow (:doc:`/guide/block_link`). A PAM4 link at 53.125 GBd is built from blocks: a transmitter with a three-tap FFE and random
jitter, a 250 mm board trace (an S-parameter block, which a run turns into one network section), a CTLE with a table of seven DC
gains, receiver noise, a sampler and a decision block. :func:`~linkelf.system.config.configure` gives the configured link, and
:func:`~linkelf.system.run.run_system` runs it on either engine at the settings its blocks hold: the statistical engine walks the
blocks' stages to the distribution of the noise and interference at the slicer, and the margin it leaves at the target (the signal
over the noise and interference at DER_0, 1e-4 by default, in dB), and the time-domain engine runs symbols through them and counts
errors.

A search is an optimizer passed by name. :class:`~linkelf.engines.base.GridSearch` runs every listed point of the CTLE's index and the
sampling phase and keeps the first best by that margin, the default objective. Its result holds the chosen settings and the link at them, ready for the next
run. A block's taps are a setting the block holds: a walk evaluates them and does not solve them, so the DFE's taps are set here from
the walk's pulse at the chosen point.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import BoardNetwork, Ctle, CtleStage, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines.base import GridSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile, section_rules
from linkelf.system import at_settings, configure, run_system

M = 16
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)
tx = PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, ffe_taps=(-0.08, 0.84, -0.08), jitter_rj_ui=0.01)
trace = BoardNetwork("trace", 250.0, 100.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3)
gains = np.arange(-12.0, 1.0, 2.0)                                            # seven DC gains, -12 to 0 dB
ctle = Ctle("ctle", tb, CtleStage(21.25e9, 21.25e9, 53.125e9, tuple(gains)), index=6)
noise = NoiseAdder("rx_noise", (NoiseSource.voltage("rx_thermal", f_hz=[0.0, 1 / tb.dt_s / 2], psd_v2_per_hz=[1e-18, 1e-18]),), tb)
delay = trace.length_mm * trace.tau_ns_per_mm * 1e-9                         # the trace's delay, 1.45 ns
link = Link.chain(tx, trace, ctle, noise, Sampler("sampler", tb, phase_samples=float(tx.delay_samples + round(delay / tb.dt_s) + M)),
                  DecisionFeedback("dfe", pam_levels(4), tb))
# No clock recovery follows this transmitter's jitter, so each run says so with an UntrackedJitterWarning: the run counts all
# of the jitter, its slow part too, as a receiver without a clock recovery would see it.
PAM4 = design_profile("pam4", values={"n_levels": 4})
conf = configure(link, PAM4)
stat, td = StatisticalEngine(), TimeDomainEngine()

# %%
# The sampler starts one UI after the trace's delay, so that the first walk reads the pulse: a walk sampled before the signal
# arrives reads a signal near zero and takes seconds (its provenance warnings say why). The first walk gives the pulse at the
# sampler, and its peak sets the sampling phase: the walk's ``cursor`` is the pulse's sample it read.
walk = run_system(conf, stat)
pulse, cursor = walk.values["pulses"]["through"], walk.values["cursor"]
peak = conf.link.blocks["sampler"].phase_samples + (int(np.argmax(pulse)) - cursor)
conf = at_settings(conf, {"sampler.phase_samples": float(peak)})


def with_slicer(conf, n_taps=0):
    """The decision block set from the walk's pulse: its levels at the cursor, and ``n_taps`` DFE taps that cancel the first
    post-cursors (zero forcing)."""
    w = run_system(conf, stat)
    h, c = w.values["pulses"]["through"], w.values["cursor"]
    return at_settings(conf, {"dfe.levels_v": h[c] * pam_levels(4), "dfe.taps": tuple(h[c + M * np.arange(1, n_taps + 1)] / h[c])})


def both(name, conf):
    """The margin at the target from the walk, and the time domain's count of errors, of one configured link."""
    w = run_system(conf, stat)
    e = run_system(conf, td, stimulus=Stimulus("PRBS13Q"), n_symbols=20_000, seed=1).values["errors"]
    print(f"{name:20s} margin {w.values['margin_db'][0]:6.2f} dB;  time domain: {e.symbol_errors} symbol errors in {e.n_symbols}")
    return w


# %%
# Both engines at the settings the blocks hold: a slicer, no DFE taps.
held = both("held, no DFE", with_slicer(conf))

# %%
# A grid over the CTLE's index and the sampling phase across one UI, by the margin at the target. The search's record says what ran.
phases = [float(peak + k) for k in range(-M // 2, M // 2, 2)]
best = run_system(conf, stat, optimizer=GridSearch({"ctle.index": list(range(gains.size)), "sampler.phase_samples": phases}))
s = best.provenance.search
print(f"{s.optimizer}: {s.evaluated} points by {s.objective}; CTLE {gains[best.settings['ctle.index']]:.0f} dB, "
      f"phase {best.settings['sampler.phase_samples'] - peak:+.0f} samples from the peak")
both("chosen, no DFE", with_slicer(best.link))
chosen = both("chosen, 2 DFE taps", with_slicer(best.link, n_taps=2))

# %%
# The trace's network section, built by hand. A run builds it with the profile's truncation (``section_rules``): this
# design profile keeps the slow tail to 1e-5 of the peak. With no ``rules``, ``with_sections`` truncates as with no profile, at 1e-3,
# and a link that holds that section runs with it. At the settings the search chose:
run_margin = run_system(best.link, stat).values["margin_db"][0]
for name, sectioned in (("the profile's rules", best.link.link.with_sections(rules=section_rules(PAM4))),
                        ("no rules", best.link.link.with_sections())):
    cut = sectioned.blocks["trace"].truncation
    margin = run_system(configure(sectioned, PAM4), stat).values["margin_db"][0]
    print(f"with_sections, {name:20s} {cut.length_ui:6.0f} UI of response kept; margin {margin:.3f} dB (the run's: {run_margin:.3f} dB)")
    assert (margin == run_margin) == (name != "no rules")

# %%
# The pulse at the sampler, held and chosen, with the sample each reads and the two DFE taps' instants.
fig, ax = plt.subplots(figsize=(6.4, 2.8))
for w, name, color in ((held, "held", "#9aa4b1"), (chosen, "chosen", "#2a78d6")):
    h, c = w.values["pulses"]["through"], w.values["cursor"]
    ui = (np.arange(h.size) - c) / M
    keep = (ui > -3) & (ui < 8)
    ax.plot(ui[keep], h[keep] * 1e3, color=color, label=name)
    ax.plot(0.0, h[c] * 1e3, "o", color=color)
ax.axvline(1.0, color="#eb6834", ls=":", lw=1)
ax.axvline(2.0, color="#eb6834", ls=":", lw=1)
ax.set_xlabel("UI from the cursor")
ax.set_ylabel("Pulse at the sampler (mV)")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
