"""
The receiver's clock in three modes: live, locked and stated
============================================================

The guide's receiver clock page (:doc:`/guide/receiver_clock`) in one run. A 5 GBd NRZ link, the transmitter's edges jittered by
0.03 UI RMS, a channel one UI long, a sampler with edge samples and a slicer, timed by a second-order bang-bang loop
(:class:`~linkelf.blocks.clock.digital.DigitalCdr`, update every 4 UI, latency 16 UI, about 45 MHz of bandwidth) whose interpolator
takes a reference clock of 0.005 UI RMS (:class:`~linkelf.blocks.clock.base.ReferenceClock`). The same link and seed run three
times, the clock recovery's ``mode`` the only change:

- ``"live"``: the loop closes on its own decisions, UI by UI;
- ``"locked"``: the loop's linear model at its lock steps the same arithmetic, its detector replaced by its slope plus its own noise;
- ``"stated"``: the same stepping at the loop's design, with no noise of its own.

A sinusoid of 0.01 UI at the loop's bandwidth rides on the transmitter's jitter, so each mode's sampling instants show how much of it
they follow. Every number is illustrative.
"""

import math
import warnings

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (ConvolutionFIR, DecisionFeedback, DigitalCdr, Link, PamTransmitter, Probe, ReferenceClock,
                            Sampler)
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.signal.dsp.cdr import jitter_transfer_bandwidth
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

f_b, m, sigma = 5e9, 16, 0.03
tb = TimeBase(ui_s=1 / f_b, samples_per_ui=m)
k0 = 0.5 * math.sqrt(2 / math.pi) / sigma            # the detector's gain at the lock, per UI: p_t sqrt(2 / pi) / sigma
kp = 4 * k0 * 0.5 * 2.0 ** -8
ki = kp / 512
bw = float(jitter_transfer_bandwidth(f_b, kp, ki, 4, 16))
print(f"the loop's bandwidth {bw / 1e6:.1f} MHz")


def link_in(mode):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                       # the tone beside the RJ is the stress applied
        tx = PamTransmitter("tx", tb, n_levels=2, jitter_rj_ui=sigma, jitter_mode="edge",
                            jitter_extra=(PeriodicJitter(((0.01, bw),)),))
    box = ConvolutionFIR("ch", np.ones(m) / m, tb, m)
    pulse = np.convolve(tx.symbol_response(), box.taps)
    peak = int(np.argmax(pulse))
    smp = Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=0.6, edge_samples=True)
    link = Link.chain(tx, box, smp, DecisionFeedback("dfe", pulse[peak] * np.array([-1.0, 1.0]), tb, taps=()))
    link.blocks["cdr"] = DigitalCdr("cdr", tb, kp=kp, ki=ki, detector="bb", update_ui=4, latency_ui=16, pd_gain=k0, n_levels=2,
                                    decision_delay_ui=0, reference_clock=ReferenceClock(rj_ui=0.005), mode=mode,
                                    lock_from="given")
    link.add_route("cdr", "sampler", "timing", 16)
    return link


nrz = Profile("receiver-clock-example", "design", {"n_levels": Parameter("n_levels", 2)})
n, skip = 60_000, 5_000
runs = {}
for mode in ("live", "locked", "stated"):
    r = TimeDomainEngine().run(configure(link_in(mode), nrz), Stimulus("random"), n, mode="closed_loop", seed=1,
                               record=(Probe("sampler", "timing"),))
    tau = np.asarray(r.values["observed"]["sampler"]["timing"][1][:n])
    runs[mode] = tau
    model = r.values["loops"]["cdr"].get("locked")
    extra = f", the closed loop's gain {model['gain']:.2f} per UI" if model else ""
    print(f"{mode:>7}: RMS at the sampler {tau[skip:].std():.5f} UI, bit errors {r.values['errors'].bit_errors}{extra}")

# %%
# The locked mode's report: each jitter term with the transfer it goes through and what the loop leaves of it.

r = TimeDomainEngine().run(configure(link_in("locked"), nrz), Stimulus("random"), 5_000, mode="closed_loop", seed=1)
for t in r.values["loops"]["cdr"]["locked"]["terms"]:
    print(f"{t['source']:>28}: {t['size_ui']:.4f} UI through {t['transfer']}, {t['left_ui']:.4f} UI left")

# %%
# The sampling instants of the three runs over a few periods of the tone: live and locked follow it alike, with the loop's own
# noise about it; the stated clock follows it with none.

k = np.arange(skip, skip + 1_500)
fig, ax = plt.subplots(figsize=(8, 3.2))
for mode, c in (("live", "C0"), ("locked", "C1"), ("stated", "C2")):
    ax.plot(k, runs[mode][k], color=c, lw=0.8, label=mode)
ax.set_xlabel("UI")
ax.set_ylabel("sampling instant (UI)")
ax.legend(loc="upper right")
fig.tight_layout()
