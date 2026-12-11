"""
A clock recovery on an optical link: its lock from the patterns
===============================================================

A PAM4 transmitter at 53.125 GBd drives a Mach-Zehnder at quadrature (its carrier from a laser with RIN and a linewidth) over 2 km of
fiber into a photodiode, a TIA and a slicer: the modulator's cosine and the photodiode's square law are not linear, so the
statistical engine takes the link by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`). A
Mueller-Muller :class:`~linkelf.blocks.receiver.ClockRecovery` drives the sampler, wired as the time-domain engine runs it:
the sampler starts a quarter UI late, and the loop pulls it back.

The pattern path reads the loop from its noiseless pass: the detector's mean output at each sampling offset, over every pattern,
on the slicer's input and the decisions, is its S-curve; the falling zero is the lock and the slope there the detector's gain
(:class:`~linkelf.engines.statistical.patterns.PatternClock`). Every decision is then read at the lock, and the sampler's random
jitter goes through the loop's error transfer. The time domain measures the same S-curve with the loop open
(:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`), and runs the loop closed and counts the errors.

The numbers of every block are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (ClockRecovery, CwLaser, DecisionFeedback, Link, MachZehnder, OpticalAttenuator, PamTransmitter,
                            Photodetector, Sampler, SingleModeFiber, Tia)
from linkelf.core.noise import declarations as NS
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.statistical.patterns import pattern_walk
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.engines.timedomain.s_curve import measure_s_curve
from linkelf.profiles.design import design_profile
from linkelf.system import configure

M, F_B = 8, 53.125e9
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
tia = Tia("tia", tb, z_t_ohm=1000.0, bandwidth_hz=35e9, noise_a_per_rthz=15e-12)


def link_of(phase, levels=None, *, loop=False, pd_gain=1.0):
    """The link at a sampling phase; with ``levels`` a slicer at them; with ``loop`` a Mueller-Muller clock recovery wired to the
    sampler: a first-order loop at f_b / 2000, updated every 16 UI."""
    smp = Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01, timing_input=loop, max_offset_ui=0.6)
    blocks = [PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
              MachZehnder("mzm", tb, v_pi_v=2.0, bias_v=-1.0, insertion_loss_db=4.0, bandwidth_hz=40e9),
              SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35), OpticalAttenuator("voa", loss_db=8.0),
              Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia, smp]
    blocks += [] if levels is None else [DecisionFeedback("dfe", np.asarray(levels), tb)]
    link = Link.chain(*blocks, feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=7.0, wavelength_nm=1311.0, linewidth_hz=1e6,
                                                               rin_db_per_hz=-150.0)]})
    if loop:
        kp, ki = loop_gains(F_B / 2000, F_B, 16)
        link.blocks["cdr"] = ClockRecovery("cdr", tb, kp=kp, ki=ki, detector="mm", update_ui=16, latency_ui=1, pd_gain=pd_gain, n_levels=4)
        link.add_route("cdr", "smp", "timing", 1)
    return configure(link, PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)), noise_options={"transfers": {tia.name: tia.transfer}})


# %%
# The phase where the samples follow the symbols best (a short time-domain probe), the slicer's levels from a pattern pass there,
# then the sampler started a quarter UI late with the loop on. The loop runs at its gains times the detector's gain over ``pd_gain``,
# in either engine: the patterns give that gain, and ``pd_gain`` is set to it, so that the loop runs at its design, as
# a designer sets it from the time domain's measurement.
probe = TimeDomainEngine().run(link_of(0.0), Stimulus("random"), 3000, seed=1, record=("tia",))
y, sym = probe.values["outputs"]["tia"][1], probe.values["symbols"]
k = np.arange(500, 2500)
best = max(range(M * 100), key=lambda p: np.corrcoef(y[k * M + p], sym[k])[0, 1] if k[-1] * M + p < y.size else -1)
levels = pattern_walk(link_of(float(best))).levels_v
late = best + 0.25 * M
gain = pattern_walk(link_of(late, levels, loop=True)).clock.gain
conf = link_of(late, levels, loop=True, pd_gain=gain)
r = pattern_walk(conf)
c = r.clock
held = pattern_walk(link_of(late, levels))                     # the sampler at its own phase, with no loop
print(f"lock {c.lock_ui:+.4f} UI from the sampler's phase, detector gain {c.gain:.4g} V per UI, "
      f"random jitter left {c.jitter_ui[0]:.4g} UI of {c.input_ui[0]:.4g}")
print(f"pattern path: SER {r.ser:.3g} at the lock, {held.ser:.3g} at the sampler's own phase")

# %%
# The time domain: the S-curve with the loop open (the transmitted symbols as the decisions, 40,000 UI), and the loop closed
# (100,000 UI): its mean phase after lock and the errors it counts.
measured = measure_s_curve(conf, Stimulus("random"), 40_000, offsets_ui=c.offsets_ui, decisions="known", seed=3)
td = TimeDomainEngine().run(conf, Stimulus("random"), 100_000, mode="closed_loop", record=("cdr",), seed=3, skip_ui=20_000)
phase = td.values["outputs"]["cdr"][1][40_000:100_000]
print(f"time domain: S-curve zero {measured.lock_ui:+.4f} UI, gain {measured.gain:.4g}; loop's mean phase {np.mean(phase):+.4f} UI; "
      f"SER {td.values['ser']:.3g} ({td.values['errors'].symbol_errors} errors)")

fig, ax = plt.subplots(figsize=(6.4, 3.0))
ax.plot(c.offsets_ui, c.mean * 1e3, lw=1.6, label="pattern path (every pattern, noiseless)")
ax.plot(measured.offsets_ui, measured.mean * 1e3, "o", ms=3, label="time domain, loop open")
ax.axhline(0.0, color="0.6", lw=0.8)
ax.axvline(c.lock_ui, color="C3", lw=1.0, ls="--", label=f"lock {c.lock_ui:+.3f} UI")
ax.set_xlabel("Sampling offset from the sampler's phase (UI)")
ax.set_ylabel("Mean detector output (mV)")
ax.set_title("A Mueller-Muller detector's S-curve on an optical link")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
