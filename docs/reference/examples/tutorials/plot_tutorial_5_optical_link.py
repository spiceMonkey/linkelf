"""
Tutorial 5: an optical link
===========================

An optical lane of IEEE 802.3 (intensity modulation, direct detection) turns the driver's voltage into light, carries the light
over fiber, and turns it back into a current. Two of its blocks are not linear: a Mach-Zehnder modulator's transmission is a
cosine of its drive, and a photodiode's current follows the light's power, the square of its field. A single pulse response no
longer describes such a link, so the statistical engine refuses it and the time-domain engine runs it: each block's filter, then
its curve, on the signal and its noise together, and a count of the errors (:doc:`/guide/time_domain`). This lesson builds a PAM4
link at 53.125 GBd, looks at the modulator's curve, runs the link in the time domain, finds how much light the receiver needs, and
judges the transmitter by TDECQ.

The numbers of every block are illustrative, not a product's. :doc:`/guide/optical_link` is the task page.
"""

# %%
# The blocks and their domains
# ----------------------------
#
# Each block says what it takes and gives: a voltage (V), a current (A) or an optical field. A
# :class:`~linkelf.blocks.optical.CwLaser` feeds the modulator's carrier through a side chain (``feeds``); the
# :class:`~linkelf.blocks.optical.MachZehnder` is biased at the quadrature of its cosine, halfway up its rising side. Then 2 km of
# :class:`~linkelf.blocks.optical.SingleModeFiber`, an :class:`~linkelf.blocks.optical.OpticalAttenuator` that sets the received
# power, a :class:`~linkelf.blocks.optical.Photodetector` with shot noise, a :class:`~linkelf.blocks.analog.Tia` whose input noise
# :func:`~linkelf.system.config.configure` places through its transimpedance (as a noise block after it, ``noise@tia.output``), a
# sampler and a slicer.

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (CwLaser, DecisionFeedback, Link, MachZehnder, OpticalAttenuator, PamTransmitter, Photodetector, Probe,
                            Sampler, SingleModeFiber, Tia)
from linkelf.core.analysis.measure import clustered_interval, count_dispersion
from linkelf.core.analysis.optical.measure import optical_levels, symbol_alignment
from linkelf.core.noise import declarations as NS
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import Stimulus, TimeBase
from linkelf.blocks.paths import nonlinear_blocks
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.system.tdecq import run_tdecq

M = 32
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)
tia = Tia("tia", tb, z_t_ohm=1000.0, bandwidth_hz=35e9, noise_a_per_rthz=15e-12)


def transmitter(tb, *receiver):
    """The driver into the modulator, its laser on the carrier's side chain, and a receiver's blocks after it."""
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                      MachZehnder("mzm", tb, v_pi_v=2.0, bias_v=-1.0, insertion_loss_db=4.0, bandwidth_hz=40e9), *receiver,
                      feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=7.0, wavelength_nm=1311.0, linewidth_hz=1e6,
                                                     rin_db_per_hz=-150.0)]})


def link_of(phase, loss_db, levels=None):
    """The whole link, configured, at a sampling phase and an attenuation; with ``levels``, a slicer at them."""
    rx = [SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35), OpticalAttenuator("voa", loss_db=loss_db),
          Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
          Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01)]
    rx += [] if levels is None else [DecisionFeedback("dfe", np.asarray(levels), tb)]
    return configure(transmitter(tb, *rx), PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                     noise_options={"transfers": {tia.name: tia.transfer}})


conf = link_of(0.0, 8.0)
for name in [*conf.link.feeds["mzm.carrier"], *conf.link.through]:
    b = conf.link.blocks[name]
    print(f"{name:6s} {type(b).__name__:18s} takes {b.input_domain or '-':5s} gives {b.output_domain}")

# %%
# The modulator's curve and the light
# -----------------------------------
#
# The modulator's transfer curve is its field's transmission against its drive (:meth:`MachZehnder.transmission
# <linkelf.blocks.optical.MachZehnder.transmission>`); the power is its square times the laser's. The driver's four levels come out
# of it unevenly spaced, the outer ones squeezed by the cosine. A short time-domain run records the light's power after the
# modulator and at the photodiode (every optical block observes ``"power_w"``):
# :func:`~linkelf.core.analysis.optical.measure.optical_levels` reads each symbol's level from a record (where
# :func:`~linkelf.core.analysis.optical.measure.symbol_alignment` finds the symbols in it), and from them the optical modulation
# amplitude (OMA), the extinction ratio and the average power. The same run gives the sampling phase where the received samples
# follow the symbols best.

mzm, laser, driver = conf.link.blocks["mzm"], conf.link.blocks["laser"], conf.link.blocks["tx"]
laser_w = 1e-3 * 10 ** (laser.power_dbm / 10)
drive_levels = driver.amplitude_v * pam_levels(4)
curve_w = laser_w * np.abs(mzm.transmission(drive_levels)) ** 2
print(f"drive levels {np.round(drive_levels, 3).tolist()} V -> {np.round(curve_w * 1e3, 3).tolist()} mW on the curve; "
      f"steps {np.round(np.diff(curve_w) * 1e3, 3).tolist()} mW")

probe = TimeDomainEngine().run(conf, Stimulus("random"), 3000, seed=1, record=("tia", Probe("mzm", "power_w"), Probe("pd", "power_w")))
symbols = probe.values["symbols"]


def levels_of(power_w):
    """The levels of a recorded power, each symbol's mean at the centre of its UI."""
    return optical_levels(power_w, symbols, M, offset_samples=symbol_alignment(power_w, symbols, M))


launched = levels_of(probe.values["observed"]["mzm"]["power_w"][1])
received = levels_of(probe.values["observed"]["pd"]["power_w"][1])
print(f"after the modulator, from the run: {np.round(np.asarray(launched.levels_w) * 1e3, 3).tolist()} mW")
print(f"at the photodiode, after 8 dB of attenuation: levels {np.round(np.asarray(received.levels_w) * 1e3, 3).tolist()} mW, "
      f"OMA {10 * np.log10(received.oma_w / 1e-3):.1f} dBm, average {10 * np.log10(received.average_w / 1e-3):.1f} dBm, "
      f"extinction ratio {received.extinction_ratio_db:.1f} dB")
y = probe.values["outputs"]["tia"][1]
k = np.arange(500, 2500)
phase = max(range(M * 100), key=lambda p: np.corrcoef(y[k * M + p], symbols[k])[0, 1] if k[-1] * M + p < y.size else -1)
print(f"sampling phase: sample {phase}")

# %%
# The time domain
# ---------------
#
# The modulator's and the photodiode's curves are not linear (:func:`~linkelf.blocks.paths.nonlinear_blocks` names them), so the
# statistical engine refuses the link and names the time-domain engine. The slicer's levels are where the received samples sit for
# each symbol, read from the short run above at the sampling phase; the time domain then runs the link with its noise drawn and
# counts its errors against the symbols sent, with their 99 % interval, widened where the errors come in bursts.

td = TimeDomainEngine()
print("curves that are not linear:", nonlinear_blocks(conf.link))
try:
    StatisticalEngine().run(conf)
except NotImplementedError as e:
    print("the statistical engine refuses the link:", e)
levels8 = np.array([y[k * M + phase][symbols[k] == s].mean() for s in range(4)])


def with_slicer(loss_db):
    """The link at an attenuation, its slicer at the levels read at 8 dB moved with the light (the photocurrent follows the power)."""
    return link_of(float(phase), loss_db, levels8 * 10 ** (-(loss_db - 8.0) / 10))


def counted(loss_db, n, seed):
    """The time domain's count at an attenuation: (SER, low, high, errors), the interval at 99 %."""
    r = td.run(with_slicer(loss_db), Stimulus("random"), n, seed=seed)
    e = r.values["errors"]
    lo, hi = clustered_interval(e.symbol_errors, e.n_symbols, count_dispersion(r.values), 0.99)
    return e.symbol_errors / e.n_symbols, lo, hi, e.symbol_errors


ser8, lo, hi, n_err = counted(8.0, 200_000, 3)
print(f"time domain at 8 dB: SER {ser8:.2e}, 99 % interval {lo:.2e} to {hi:.2e} ({n_err} errors in 200,000 symbols)")

# %%
# How much light the receiver needs
# ---------------------------------
#
# Sweep the attenuator: less light, a smaller signal against the TIA's noise, more errors. Each point is a count of 100,000 symbols;
# where it holds no error it gives only a bound, the ratio below the interval's upper end, and is drawn so. A lower ratio needs a
# longer count: about 100 errors make a ratio good to some 25 %.

losses = np.arange(6.0, 9.51, 0.5)
oma_dbm = 10 * np.log10(received.oma_w / 1e-3) - (losses - 8.0)               # the received OMA moves dB for dB with the attenuator
points = [counted(x, 100_000, 4) for x in losses]
for x, (r, lo, hi, n_err) in zip(losses, points):
    print(f"{x:.1f} dB: " + (f"SER {r:.2e} (99 %: {lo:.2e} to {hi:.2e}, {n_err} error{'s' * (n_err > 1)})" if n_err else
                              f"0 errors in 100,000 symbols, SER below {hi:.1e} at 99 %"))

# %%
# TDECQ: judging the transmitter
# ------------------------------
#
# An optical PMD judges its transmitter by the transmitter and dispersion eye closure for PAM4 (TDECQ): the transmitter's waveform
# through the clause's compliance channel and reference receiver, against an ideal transmitter's.
# :func:`~linkelf.system.tdecq.run_tdecq` runs the transmitter alone (the driver, the modulator and its laser), at 32 samples per UI
# as the rest of this lesson, and judges every quantity of the clause's transmit table it reads, here IEEE Std 802.3-2022 Clause 140, 100GBASE-DR.

tdecq = run_tdecq(transmitter(tb), "802.3-2022-140-100GBASE-DR", tx_profiles=(PAM4,))
rep = tdecq.values["tdecq"]
print(f"100GBASE-DR transmitter: {rep.verdict}")
for c in rep.checks:
    print(f"  {c.quantity:22s} {c.bound:3s} {c.limit:7.2f}  measured {c.measured:7.3f}  margin {c.margin:+.3f}")

fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.2))
v = np.linspace(-1.0, 1.0, 201)
ax[0].plot(v, laser_w * np.abs(mzm.transmission(v)) ** 2 * 1e3, color="#9aa4b1", label="the curve")
ax[0].plot(drive_levels, curve_w * 1e3, "o", color="#2a78d6", label="the drive's levels on it")
ax[0].plot(drive_levels, np.asarray(launched.levels_w) * 1e3, "x", color="#eb6834", ms=8, label="the run's levels")
ax[0].set(xlabel="drive (V)", ylabel="power after the modulator (mW)", title="The modulator's curve")
ax[0].legend(fontsize=7, frameon=False)
for o, (r, lo, hi, n_err) in zip(oma_dbm, points):
    if n_err:
        ax[1].errorbar(o, r, yerr=[[r - lo], [hi - r]], fmt="s", color="#2a78d6", capsize=3)
    else:
        ax[1].plot(o, hi, "v", color="#eb6834")
ax[1].plot([], [], "s", color="#2a78d6", label="counted, 99 % interval")
ax[1].plot([], [], "v", color="#eb6834", label="no error: the bound at 99 %")
ax[1].set(xlabel="received OMA (dBm)", ylabel="symbol error ratio", title="How much light the receiver needs", yscale="log")
ax[1].legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/optical_link`: the same kind of link in the time domain and TDECQ, as a task; :doc:`/guide/time_domain`: how the
#   time domain runs a link.
# - :doc:`/guide/nrz_optical_link` and :doc:`/guide/pam4_pluggable`: reference designs held as profiles, each built by
#   :func:`~linkelf.system.build.build_link` (a design's transmitter alone with ``part="transmitter"``, for TDECQ), run by
#   :func:`~linkelf.system.run.run_system` and read for its receiver sensitivity and power margin by
#   :func:`~linkelf.system.link_analysis.optical_sensitivity`.
# - :doc:`/blocks/mach_zehnder`, :doc:`/blocks/cw_laser`, :doc:`/blocks/single_mode_fiber`, :doc:`/blocks/photodetector`,
#   :doc:`/blocks/tia`; :doc:`/api/engines.timedomain.engine`, :doc:`/api/system.tdecq`.
# - The next lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_6_judging_a_pmd.py`, judges a whole PMD.
