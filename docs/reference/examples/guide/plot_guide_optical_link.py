"""
An optical link: the time domain and TDECQ
==========================================

The user guide's optical workflow (:doc:`/guide/optical_link`). A PAM4 transmitter at 53.125 GBd drives a push-pull
:class:`~linkelf.blocks.optical.MachZehnder`, biased at the quadrature on its rising side, whose carrier comes from a side chain: a
:class:`~linkelf.blocks.optical.CwLaser` at 1311 nm with a 1 MHz linewidth and -150 dB/Hz of RIN (``feeds={"mzm.carrier": [laser]}``).
Then 2 km of :class:`~linkelf.blocks.optical.SingleModeFiber`, an :class:`~linkelf.blocks.optical.OpticalAttenuator` of 9 dB that
brings the received power down to where errors are counted, a :class:`~linkelf.blocks.optical.Photodetector` with shot noise, a
:class:`~linkelf.blocks.analog.Tia` whose input noise :func:`~linkelf.system.config.configure` places, a sampler with
random jitter and a slicer.

The modulator's cosine and the photodiode's square law are transfer curves that are not linear, so the link has no pulse response:
the statistical engine refuses it and names the time-domain engine, which runs each block's filter and then its curve on the signal
and its noise, and counts the errors (:doc:`/guide/time_domain`). :func:`~linkelf.system.tdecq.run_tdecq` judges the transmitter
alone (the driver, the modulator and its laser) against a TDECQ profile, here IEEE Std 802.3-2022 Clause 140, 100GBASE-DR, through
the profile's compliance channel and reference receiver. Everything runs at 32 samples per UI.

The numbers of every block are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (CwLaser, DecisionFeedback, Link, MachZehnder, OpticalAttenuator, PamTransmitter, Photodetector, Sampler,
                            SingleModeFiber, Tia)
from linkelf.core.analysis.measure import clustered_interval, count_dispersion
from linkelf.core.noise import declarations as NS
from linkelf.core.types import Stimulus, TimeBase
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
    """The driver into the Mach-Zehnder, with its laser on the carrier's side chain, and a receiver's blocks after it."""
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                      MachZehnder("mzm", tb, v_pi_v=2.0, bias_v=-1.0, insertion_loss_db=4.0, bandwidth_hz=40e9), *receiver,
                      feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=7.0, wavelength_nm=1311.0, linewidth_hz=1e6,
                                                     rin_db_per_hz=-150.0)]})


def link_of(phase, levels=None):
    """The whole link at a sampling phase; with ``levels``, a slicer at them."""
    rx = [SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35), OpticalAttenuator("voa", loss_db=9.0),
          Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
          Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01)]
    rx += [] if levels is None else [DecisionFeedback("dfe", np.asarray(levels), tb)]
    return configure(transmitter(tb, *rx), PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                     noise_options={"transfers": {tia.name: tia.transfer}})


# %%
# The sampling phase where the received samples follow the symbols best (a short time-domain run), and there the slicer's levels: the
# mean of the TIA's output for each symbol sent. The statistical engine refuses the link, naming its curved blocks.
td = TimeDomainEngine()
probe = td.run(link_of(0.0), Stimulus("random"), 3000, seed=1, record=("tia",))
y, sym = probe.values["outputs"]["tia"][1], probe.values["symbols"]
k = np.arange(500, 2500)
phase = max(range(M * 100), key=lambda p: np.corrcoef(y[k * M + p], sym[k])[0, 1] if k[-1] * M + p < y.size else -1)
levels = [float(y[k * M + phase][sym[k] == s].mean()) for s in range(4)]
conf = link_of(float(phase), levels)
try:
    StatisticalEngine().run(conf)
except NotImplementedError as e:
    print("the statistical engine refuses the link:", e)

# %%
# The count: the errors over 100,000 symbols against the symbols sent, with the interval widened by the count's own dispersion where
# its errors come in bursts; the slicer's input is kept for the histogram below.
run = td.run(conf, Stimulus("random"), 100_000, seed=3, record=("dfe",))
e = run.values["errors"]
lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(run.values), 0.99)
print(f"time domain: {e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.3g} (99 %: {lo:.3g} to {hi:.3g}); "
      f"SER {run.values['ser']:.3g}")

# %%
# TDECQ of the transmitter alone, with every quantity of the clause's transmit table it reads.
tdecq = run_tdecq(transmitter(tb), "802.3-2022-140-100GBASE-DR", tx_profiles=(PAM4,))
rep = tdecq.values["tdecq"]
print(f"100GBASE-DR transmitter: {rep.verdict}")
for c in rep.checks:
    print(f"  {c.quantity:22s} {c.bound:3s} {c.limit:7.2f}  measured {c.measured:7.3f}  margin {c.margin:+.3f}")

start, x = run.values["outputs"]["dfe"]
sent = run.values["symbols"][start + np.arange(x.size) - run.values["delay_ui"]]
keep = start + np.arange(x.size) >= run.values["counted_from_ui"]
fig, ax = plt.subplots(figsize=(6.4, 2.8))
for j in range(4):
    ax.hist(x[keep & (sent == j)] * 1e3, bins=120, histtype="step", lw=1.4, log=True, label=f"level {j}")
ax.set_xlabel("Sample at the slicer (mV)")
ax.set_ylabel("Count")
ax.set_title("The time domain's samples at the slicer, by the symbol sent")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
