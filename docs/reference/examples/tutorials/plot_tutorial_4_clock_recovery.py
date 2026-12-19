"""
Tutorial 4: clock recovery and jitter
=====================================

The links so far sampled at a phase they were given. A receiver has no such phase: it recovers its clock from the data. A
bang-bang clock recovery compares each edge between two decisions with the sample taken there and nudges the sampling phase early
or late; a loop filter turns the nudges into a phase that follows the transmitter's clock, its frequency offset, and the slow part
of its jitter, and leaves the fast part for the eye to absorb.

This lesson uses the NRZ reference link (:func:`~linkelf.profiles.nrz_reference.nrz_reference_profile`): 25.78125 Gb/s NRZ with the
reference values of IEEE Std 802.3-2022 Table 93-8 over a synthetic backplane with crosstalk, a CTLE, a 14-tap DFE and a second-order
bang-bang loop, judged against a bit error ratio of 1e-12. Its functions run the loop in both engines: its lock and the random
jitter it leaves, its jitter transfer, and its jitter tolerance. To keep the lesson short the search of the transmitter's FFE is
narrowed to the CTLE's most peaking gain, where the full search lands on this channel. The loop's operating point is the slow part:
expect some seconds.

The lesson's link is the design with a shorter backplane: 600 mm of the synthetic line in place of the design's 830 mm, some 5.2 dB
less loss at f_b / 2 (about 21.3 dB in place of 26.5 dB, the packages the same), the profile itself unchanged. The design's
transmitter moves its edges by its jitter (``jitter_mode="edge"``). On its own 830 mm the link keeps 0.32 dB of slicer margin at
1e-12 and tolerates about 0.08 UI peak to peak of sinusoidal jitter from the mask's corner up, short of the illustrative mask; on
700 mm it meets the mask from the corner up but misses it by 1.5 dB at a quarter of the corner, where the bang-bang loop slews; on
600 mm it keeps about 2.5 dB of slicer margin and meets the mask at every frequency, so the plots below show a loop with room to
work. :doc:`/guide/nrz_link` gives the design's own figures.

:doc:`/guide/nrz_link` is the task page.
"""

# %%
# The link and its loop
# ---------------------
#
# The reference link's loop is a :class:`~linkelf.blocks.clock.digital.DigitalCdr` block, off the through path, routed to the sampler's timing
# input. Its design values are in the profile, as data: the loop's bandwidth and damping, how often it updates and how late an update
# lands, the phase interpolator's steps, and the receiver clock's own random jitter and frequency offset.

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.jtol import jtol_linear
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.engines.base import NoSearch
from linkelf.profiles.nrz_reference import nrz_jtol_mask, nrz_reference_profile
from linkelf.system import build_link, configure, link_jitter_tolerance, link_jitter_transfer, run_system

profile = nrz_reference_profile()
narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-12.0, -12.0)}))
link = build_link(narrow, length_mm=600.0)                  # the link the profile describes, its backplane 600 mm (the notes above)
conf = configure(link, narrow)
print("through path:", " -> ".join(link.through), "; crosstalk:", [p.name for p in link.aggressors])
routes = [f"{r.source} -> {r.target}.{r.setting}, {r.latency_ui:g} UI" for r in link.routes]
print("loop block:", type(link.blocks["cdr"]).__name__, "; routes:", routes)
for name in ("cdr_bandwidth_hz", "cdr_damping", "cdr_update_ui", "cdr_latency_ui", "cdr_pi_steps_per_ui", "rx_clock_rj_ui",
             "rx_clock_offset_ppm"):
    print(f"  {name:20s} {profile.parameters[name].value:g}")

# %%
# The lock and the jitter left, in each engine
# --------------------------------------------
#
# :func:`~linkelf.system.run.run_system` searches the settings as the profile says, sets the DFE from the pulse and the loop at
# its lock, and reports; at the settings found (:class:`~linkelf.engines.base.NoSearch`) it runs the time domain. The statistical engine reads the loop in its steady state: the phase where the detector's curve, taken with the
# loop's own decisions, crosses zero (the lock), the curve's slope there (the detector's gain, which sets the loop's real bandwidth)
# and the random jitter the loop leaves at the sampling instants. The time domain runs the loop closed, from its lock, while the
# symbols flow, and measures the sampling instant's offset: its mean and its RMS wander.

stat = run_system(conf, StatisticalEngine())
td = run_system(conf, TimeDomainEngine(), optimizer=NoSearch(stat.settings), n_symbols=100_000)
op, t = stat.values["clock"], td.values
print(f"search: CTLE {stat.search['ctle_db']:g} dB, Tx FFE ({', '.join(f'{c:g}' for c in stat.search['tx_ffe'])}); BER {stat.values['ber']:.2e} against "
      f"{stat.target:g}: {stat.verdict}; slicer margin {stat.values['margin_db']:.2f} dB")
print(f"statistical: lock {op.lock_ui:+.4f} UI, detector gain {op.gain:.2f} per UI, random jitter {op.random_ui:.4f} UI RMS")
print(f"time domain: lock {t['lock_ui']:+.4f} UI, wander {t['wander_ui']:.4f} UI RMS over {t['n_bits']:,} bits "
      f"({t['bit_errors']} errors)")

# %%
# Jitter transfer
# ---------------
#
# Put a sinusoidal jitter on the transmitter and read how much of it reaches the sampling instant: the loop follows slow jitter (a
# transfer near 1) and filters fast jitter (a transfer falling past the loop's bandwidth). The statistical engine gives the
# sampled loop's transfer at its detector's gain; the time domain measures it with a sinusoid of 0.02 UI (short runs here; the
# validation's runs are longer and pooled over seeds). :func:`~linkelf.system.link_analysis.link_jitter_transfer` takes any link
# with a clock recovery.

f = np.geomspace(1e6, 1e8, 13)
walk_h = link_jitter_transfer(conf, StatisticalEngine(), settings=stat.settings, f_hz=f)
td_h = link_jitter_transfer(conf, TimeDomainEngine(), settings=stat.settings, f_hz=f[::6], amplitude_ui=0.02, seeds=(1,),
                            n_symbols=120_000, periods=16)
designed = profile.parameters["cdr_bandwidth_hz"].value
print(f"statistical: -3 dB at {walk_h.bandwidth_hz / 1e6:.2f} MHz (designed {designed / 1e6:g} MHz), "
      f"peaking {walk_h.peaking_db:.2f} dB")
for fk, h_td, h_walk in zip(td_h.f_hz, np.abs(td_h.h), np.abs(walk_h.h[::6])):
    print(f"  {fk / 1e6:6.1f} MHz: time domain |H| {h_td:.3f}, statistical {h_walk:.3f}")

# %%
# Jitter tolerance
# ----------------
#
# The other side: how large a sinusoidal jitter the link tolerates before its error ratio reaches the target. Where the loop tracks
# the jitter, the link tolerates far more than a UI; past the loop's bandwidth it tolerates what the eye's jitter margin allows.
# :func:`~linkelf.system.link_analysis.link_jitter_tolerance` finds the statistical engine's tolerance at the target, here at the
# corner of the mask the profile holds, an illustrative one (:func:`~linkelf.profiles.nrz_reference.nrz_jtol_mask`; no clause sets
# one for this link). Through the transfer the tolerance at one frequency gives an estimate at the others (:func:`~linkelf.core.analysis.jtol.jtol_linear`): the
# margin the eye leaves, divided by the part of the jitter the loop does not follow, :math:`|1 - H|`. Below the loop's bandwidth the
# estimate reads high: there the bang-bang loop slews, and its gain falls as the jitter it follows grows.
#
# To keep the lesson short the walk runs at the corner only: the curve through its point is the linear estimate, not the walk, and
# below the loop's bandwidth it reads higher than the walk would. Run at the mask's frequencies from 1.5 to 124 MHz, the walk on this
# lesson's 600 mm backplane meets the mask at every one, by 0.75 dB at the least, at 2.7 and 3.9 MHz (a sixth to a quarter of the
# corner, where the loop slews), and by 7.5 dB from the corner up. On the design's own 830 mm it tolerates about 0.08 UI from the
# corner up at 1e-12, less than the mask's 0.1 UI, a result of that link and the illustrative mask (:doc:`/guide/nrz_link`).

mask = nrz_jtol_mask(narrow)
corner = mask.f_hz[-1]
jt = link_jitter_tolerance(conf, StatisticalEngine(), settings=stat.settings, f_hz=[corner], target=stat.target, rtol=0.1)
print(f"at {corner / 1e6:.2f} MHz the link tolerates {jt.tolerance[0]:.3f} UI peak to peak at {stat.target:g} "
      f"({jt.margin_db[0]:+.1f} dB against the mask)")
f_tol = np.geomspace(corner / 20, 8 * corner, 41)
h_tol = link_jitter_transfer(conf, StatisticalEngine(), settings=stat.settings, f_hz=np.r_[corner, f_tol]).h
linear = jtol_linear(h_tol[1:], jt.tolerance[0] * abs(1 - h_tol[0]))

fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.2))
first, phase = t["phase_first_ui"], t["phase_ui"]
ax[0].plot((first + np.arange(phase.size)) / 1e3, phase, color="#2a78d6", lw=0.6)
ax[0].set(xlabel="kUI", ylabel="loop phase (UI)", title="The loop follows the clock's offset")
ax[1].semilogx(f / 1e6, 20 * np.log10(np.abs(walk_h.h)), color="#2a78d6", label="statistical")
ax[1].semilogx(td_h.f_hz / 1e6, 20 * np.log10(np.abs(td_h.h)), "o", color="#eb6834", label="time domain")
ax[1].axhline(-3, color="#9aa4b1", ls=":")
ax[1].set(xlabel="jitter frequency (MHz)", ylabel="|H| (dB)", title="Jitter transfer")
ax[1].legend(fontsize=7, frameon=False)
ax[2].loglog(f_tol / 1e6, mask.amplitude_ui(f_tol), color="#9aa4b1", ls="--", label="illustrative mask")
ax[2].loglog(f_tol / 1e6, linear, color="#2a78d6", lw=0.8, label="linear estimate (high below the bandwidth)")
ax[2].loglog(jt.f_hz / 1e6, jt.tolerance, "o", color="#2a78d6", label=f"statistical, at {stat.target:g}")
ax[2].set(xlabel="jitter frequency (MHz)", ylabel="UI peak to peak", title="Jitter tolerance")
ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/nrz_link`: the NRZ reference link end to end, and where its two engines agree.
# - :doc:`/blocks/clock_recovery`: the loop block, its detectors, its training, what each engine does with it.
# - :doc:`/api/system.build`, :doc:`/api/system.link_analysis`, :doc:`/api/core.analysis.clock_path`, :doc:`/api/core.analysis.jtol`.
# - The gallery's :ref:`sphx_glr_auto_examples_guide_plot_guide_nrz_cdr.py` (both engines' transfer and tolerance) and
#   :ref:`sphx_glr_auto_examples_td_plot_cdr_loop.py` (a loop on its own).
# - The next lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_5_optical_link.py`, puts light between the transmitter and
#   the receiver.
