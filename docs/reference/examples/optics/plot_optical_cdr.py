"""
A clock recovery on an optical link, in the time domain
=======================================================

A PAM4 transmitter at 53.125 GBd drives a Mach-Zehnder at quadrature (its carrier from a laser with RIN and a linewidth) over 2 km of
fiber into a photodiode, a TIA and a slicer. The modulator's cosine and the photodiode's square law are not linear, so the link runs
in the time domain (:doc:`/guide/time_domain`; the statistical engine refuses it). A Mueller-Muller
:class:`~linkelf.blocks.clock.digital.DigitalCdr` drives the sampler in closed-loop mode: the sampler starts a quarter UI late, and the
loop pulls it back.

The loop runs at its gains times the detector's gain over ``pd_gain``. The detector's gain is measured first with the loop open
(:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, on the symbols sent): its mean output at each sampling offset is its
S-curve, the falling zero the lock and the slope there the gain, and ``pd_gain`` is set to it, as a designer sets it from a
measurement, so the loop runs at its design. Then the loop runs closed, reading the symbols sent for its first 20,000 UI (a training
schedule, ``train_ui``: a quarter UI late the eye is closed, and a loop on its own decisions there does not pull in) and its own
decisions after: its phase after lock, its wander and the errors it counts, against the sampler held at its late phase with no loop.

The numbers of every block are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (DigitalCdr, CwLaser, DecisionFeedback, Link, MachZehnder, OpticalAttenuator, PamTransmitter,
                            Photodetector, Sampler, SingleModeFiber, Tia)
from linkelf.core.analysis.measure import clustered_interval, count_dispersion
from linkelf.core.noise import declarations as NS
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.engines.timedomain.s_curve import measure_s_curve
from linkelf.profiles.design import design_profile
from linkelf.system import configure

M, F_B = 32, 53.125e9
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
tia = Tia("tia", tb, z_t_ohm=1000.0, bandwidth_hz=35e9, noise_a_per_rthz=15e-12)


def link_of(phase, levels=None, *, loop=False, pd_gain=1.0):
    """The link at a sampling phase; with ``levels`` a slicer at them; with ``loop`` a Mueller-Muller clock recovery wired to the
    sampler: a loop at f_b / 2000, updated every 16 UI, which reads the symbols sent for its first 20,000 UI (a training schedule)."""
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
        link.blocks["cdr"] = DigitalCdr("cdr", tb, kp=kp, ki=ki, detector="mm", update_ui=16, latency_ui=1, pd_gain=pd_gain, n_levels=4,
                                           train_ui=20_000)
        link.add_route("cdr", "smp", "timing", 1)
    return configure(link, PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)), noise_options={"transfers": {tia.name: tia.transfer}})


# %%
# The phase where the samples follow the symbols best (a short run), and there the slicer's levels, the mean of the TIA's output for
# each symbol sent; then the sampler started a quarter UI late, and the detector's S-curve measured with the loop open on the symbols
# sent, as the loop reads them while it trains, which gives the gain ``pd_gain`` is set to.
td = TimeDomainEngine()
probe = td.run(link_of(0.0), Stimulus("random"), 3000, seed=1, record=("tia",))
y, sym = probe.values["outputs"]["tia"][1], probe.values["symbols"]
k = np.arange(500, 2500)
best = max(range(M * 100), key=lambda p: np.corrcoef(y[k * M + p], sym[k])[0, 1] if k[-1] * M + p < y.size else -1)
levels = [float(y[k * M + best][sym[k] == s].mean()) for s in range(4)]
late = best + 0.25 * M
curve = measure_s_curve(link_of(late, levels, loop=True), Stimulus("random"), 20_000, offsets_ui=np.linspace(-0.5, 0.2, 15),
                        decisions="known", seed=3)
conf = link_of(late, levels, loop=True, pd_gain=curve.gain)
print(f"S-curve: lock {curve.lock_ui:+.4f} UI from the sampler's phase, detector gain {curve.gain:.4g} per UI")

# %%
# The loop closed over 200,000 UI, the first 20,000, its training, left out of the count: its mean phase and wander after lock and the
# errors it counts on its own decisions, with their 99 % interval; then the sampler at its late phase with no loop.
run = td.run(conf, Stimulus("random"), 200_000, mode="closed_loop", record=("cdr",), seed=4, skip_ui=20_000)
phase = run.values["outputs"]["cdr"][1]
locked = phase[40_000:200_000]
e = run.values["errors"]
lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(run.values), 0.99)
print(f"loop closed: phase {np.mean(locked):+.4f} UI, wander {np.std(locked):.4f} UI RMS; "
      f"{e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.3g} (99 %: {lo:.3g} to {hi:.3g})")
held = td.run(link_of(late, levels), Stimulus("random"), 50_000, seed=4).values["errors"]
print(f"no loop, a quarter UI late: {held.bit_errors} errors in {held.n_bits:,} bits, BER {held.ber:.3g}")

fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.0))
ax.plot(curve.offsets_ui, curve.mean * 1e3, "o-", ms=3, lw=1.2)
ax.axhline(0.0, color="0.6", lw=0.8)
ax.axvline(curve.lock_ui, color="C3", lw=1.0, ls="--", label=f"lock {curve.lock_ui:+.3f} UI")
ax.set_xlabel("Sampling offset from the sampler's phase (UI)")
ax.set_ylabel("Mean detector output (mV)")
ax.set_title("S-curve, loop open", fontsize=9)
ax.legend(fontsize=7, frameon=False)
bx.plot(np.arange(phase.size)[:60_000:50] / 1e3, phase[:60_000:50], lw=0.8)
bx.set_xlabel("UI (thousands)")
bx.set_ylabel("Loop phase (UI)")
bx.set_title("The loop pulling the sampler in", fontsize=9)
fig.tight_layout()
plt.show()
