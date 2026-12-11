"""
An optical link: the pattern path, the time domain and TDECQ
============================================================

The user guide's fourth workflow (:doc:`/guide/optical_link`). A PAM4 transmitter at 53.125 GBd drives a push-pull
:class:`~linkelf.blocks.optical.MachZehnder`, biased at the quadrature on its rising side, whose carrier comes from a side chain: a
:class:`~linkelf.blocks.optical.CwLaser` at 1311 nm with a 1 MHz linewidth and -150 dB/Hz of RIN (``feeds={"mzm.carrier": [laser]}``).
Then 2 km of :class:`~linkelf.blocks.optical.SingleModeFiber`, an :class:`~linkelf.blocks.optical.OpticalAttenuator` of 8 dB that
brings the received power down to where errors are counted, a :class:`~linkelf.blocks.optical.Photodetector` with shot noise, a
:class:`~linkelf.blocks.analog.Tia` whose input noise :func:`~linkelf.system.config.configure` places, a sampler with
random jitter and a slicer.

The modulator's cosine and the photodiode's square law are transfer curves that are not linear, so the statistical engine takes the
link by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): a noiseless pass of the blocks over every
pattern of a window, then each pattern's own noise. The time-domain engine runs the same link with its noise drawn and counts the
errors. :func:`~linkelf.system.tdecq.run_tdecq` judges the transmitter alone (the driver, the modulator and its laser) against a
TDECQ profile, here IEEE Std 802.3-2022 Clause 140, 100GBASE-DR, through the profile's compliance channel and reference receiver,
at 32 samples per UI.

The numbers of every block are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import (CwLaser, DecisionFeedback, Link, MachZehnder, OpticalAttenuator, PamTransmitter, Photodetector, Sampler,
                            SingleModeFiber, Tia)
from linkelf.core.noise import declarations as NS
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.system.tdecq import run_tdecq

M = 8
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
    rx = [SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35), OpticalAttenuator("voa", loss_db=8.0),
          Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
          Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01)]
    rx += [] if levels is None else [DecisionFeedback("dfe", np.asarray(levels), tb)]
    return configure(transmitter(tb, *rx), PAM4, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                     noise_options={"transfers": {tia.name: tia.transfer}})


# %%
# The sampling phase where the received samples follow the symbols best (a short time-domain probe), a first pattern pass for the
# slicer's levels, then the link with its slicer in both engines.
probe = TimeDomainEngine().run(link_of(0.0), Stimulus("random"), 3000, seed=1, record=("tia",))
y, sym = probe.values["outputs"]["tia"][1], probe.values["symbols"]
k = np.arange(500, 2500)
phase = max(range(M * 100), key=lambda p: np.corrcoef(y[k * M + p], sym[k])[0, 1] if k[-1] * M + p < y.size else -1)
stat = StatisticalEngine()
conf = link_of(float(phase), stat.run(link_of(float(phase))).values["levels_v"])

pat = stat.run(conf)
td = TimeDomainEngine().run(conf, Stimulus("random"), 100_000, seed=3)
print(f"pattern path: SER {pat.values['ser']:.3g}, slicer margin {pat.values['margin_db'][0]:.2f} dB "
      f"({pat.values['window'].n_samples} decisions in its window)")
print(f"time domain:  SER {td.values['ser']:.3g} ({td.values['errors'].symbol_errors} errors in {td.values['errors'].n_symbols})")

# %%
# TDECQ of the transmitter alone, at 32 samples per UI, with every quantity of the clause's transmit table it reads.
run = run_tdecq(transmitter(TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)), "802.3-2022-140-100GBASE-DR", tx_profiles=(PAM4,))
rep = run.values["tdecq"]
print(f"100GBASE-DR transmitter: {rep.verdict}")
for c in rep.checks:
    print(f"  {c.quantity:22s} {c.bound:3s} {c.limit:7.2f}  measured {c.measured:7.3f}  margin {c.margin:+.3f}")

fig, ax = plt.subplots(figsize=(6.4, 2.8))
for j, pdf in enumerate(pat.values["level_pdfs"]):
    dens = pdf.y / pdf.y.sum() / pdf.bin_v
    keep = dens > 1e-9 * dens.max()
    ax.semilogy(pdf.x_v[keep] * 1e3, dens[keep], lw=1.4, label=f"level {j}")
ax.set_xlabel("Sample at the slicer (mV)")
ax.set_ylabel("Density (1/V)")
ax.set_title("The pattern path's PDF of each level")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
