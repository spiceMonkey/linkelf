"""
A micro-ring-modulated link with reflections: the optical eye, and what multipath interference does to it
=========================================================================================================

The external-laser architecture with a silicon-photonics modulator, run by
:class:`~linkelf.engines.timedomain.engine.TimeDomainEngine`: a PAM4 transmitter at 53.125 GBd drives a
:class:`~linkelf.blocks.optical.MicroRing` through its junction's 50 GHz pole; the ring, 5 um in radius with a loaded Q of
about 5,300, sits 16 GHz below the laser, and a volt of drive moves its resonance by -8 GHz, further away, so the levels climb
the resonance's flank. Its carrier comes from a :class:`~linkelf.blocks.optical.CwLaser` at 1310 nm, 10 MHz wide, through a
:class:`~linkelf.blocks.optical.Coupler`. The field crosses 2 km of :class:`~linkelf.blocks.optical.SingleModeFiber`, then
:class:`~linkelf.blocks.optical.Reflections`: two connector pairs, -20 dB each, 20 m and 31 m apart, round trips of 196 and
303 ns, much longer than the laser's 32 ns coherence time, so the incoherent regime. A
:class:`~linkelf.blocks.optical.Photodetector` receives it, and the probe ``Probe("pd", "power_w")`` keeps the power it
receives, from which :mod:`linkelf.core.analysis.optical.measure` reads the levels, the OMA, the extinction ratio and the eye.

Left: the received optical eye without the reflections. The ring's memory, a photon lifetime of 3.7 ps against a 19 ps
symbol, and its curved flank show in the uneven levels and their edges. Middle: the same link with the two pairs: the levels
lose the (1 - R) of four points, 4 %, and the beat of each copy with the signal widens them, the top one most, since the beat
grows with the power. Right: the variance the reflections add to each level. Both runs have the same seed, so the same laser
field, and the received power with the reflections less the power without them, scaled by those losses, is the MPI alone; its
variance at the centres of the UIs is set against the incoherent regime's sum_k 2 R1k R2k P_i <P>
(:func:`~linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2` per pair, P_i the level and <P> the average power the delayed light
carries). The beat varies over about 1 / (2 pi linewidth) = 16 ns, so the 180,000 symbols kept hold some 200 independent values
of it, and the bars agree to a few per cent; a run of 60,000 symbols falls 25 % short, which is the run, not the model.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Coupler, CwLaser, Link, MicroRing, PamTransmitter, Photodetector, Probe, ReflectionPair, Reflections, SingleModeFiber
from linkelf.core.analysis.optical.measure import optical_eye, optical_levels, rin_oma_db_per_hz, symbol_alignment
from linkelf.core.noise.optical.mpi import mpi_intensity_variance_w2
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.viz.eye import eye_density
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
m = tb.samples_per_ui
PAIRS = (ReflectionPair(-20.0, -20.0, 20.0, phase_rad="random"), ReflectionPair(-20.0, -20.0, 31.0, phase_rad="random"))


def link(with_reflections):
    laser = CwLaser("laser", tb, power_dbm=10.0, wavelength_nm=1310.0, linewidth_hz=10e6, rin_db_per_hz=-150.0)
    ring = MicroRing("ring", tb, radius_m=5e-6, power_coupling=0.05, round_trip_loss_db=0.3, detuning_hz=-16e9,
                     resonance_shift_hz_per_v=-8e9, bandwidth_hz=50e9)
    blocks = [PamTransmitter("tx", tb, n_levels=4, amplitude_v=2.0), ring, SingleModeFiber("smf", tb, length_m=2e3, attenuation_db_per_km=0.35)]
    if with_reflections:
        blocks.append(Reflections("mpi", tb, PAIRS))
    blocks.append(Photodetector("pd", tb, responsivity_a_per_w=0.8, shot_noise=False))
    return Link.chain(*blocks, feeds={"ring.carrier": [laser, Coupler("cpl", loss_db=1.5)]})


engine = TimeDomainEngine()
n_symbols, skip = 200000, 20000                                         # the first 303 ns have no copy yet: 16,100 symbols
runs = {}
for name, mpi in (("without", False), ("with", True)):
    conf = configure(link(mpi), design_profile("ring-mpi", values={"n_levels": 4}))
    r = engine.run(conf, Stimulus("random"), n_symbols, seed=5, record=(Probe("pd", "power_w"), Probe("laser", "power_w")))
    p = r.values["observed"]["pd"]["power_w"][1]
    s = r.values["symbols"]
    centre = symbol_alignment(p, s, m)
    keep = slice(skip * m, None)
    lv = optical_levels(p[keep], s[skip:], m, offset_samples=centre, window_ui=0.1)
    runs[name] = dict(p=p[keep], centre=centre, levels=lv, laser=r.values["observed"]["laser"]["power_w"][1], levels_symbols=s[skip:],
                      offset=centre)

base, mpi_levels = runs["without"]["levels"], runs["with"]["levels"]
t2 = float(np.prod([p.main_transmission for p in PAIRS])) ** 2                 # the (1 - R) losses of the four points
beat = runs["with"]["p"] - t2 * runs["without"]["p"]                           # the same laser in both runs: the MPI alone
added = optical_levels(beat, runs["with"]["levels_symbols"], m, offset_samples=runs["with"]["offset"], window_ui=0.1).spread_w ** 2
want = sum(mpi_intensity_variance_w2(mpi_levels.levels_w, p.reflectance1_db, p.reflectance2_db, delayed_power_w=mpi_levels.average_w)
           for p in PAIRS)
rin_oma = rin_oma_db_per_hz(runs["without"]["laser"] * 10 ** (-1.5 / 10), 1 / tb.dt_s, base.oma_w)

with style():
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.7), gridspec_kw={"width_ratios": [1.0, 1.0, 0.9]})
    top = 1.05 * max(float(np.max(runs[k]["p"])) for k in runs)
    for ax, name in zip(axes[:2], ("without", "with")):
        p, centre = runs[name]["p"], runs[name]["centre"]
        eye = optical_eye(p, m, offset_samples=(centre - m // 2) % m, n_bins=200, power_range_w=(0.0, top), start_sample=skip * m)
        eye_density(ax, histogram=eye._replace(v_edges=eye.v_edges * 1e3), cmap="Blues", alpha=0.9, unit="V")
        ax.set_ylabel("received power (mW)")
        lv = runs[name]["levels"]
        ax.set_title(f"{name} reflections: OMA {lv.oma_w * 1e3:.2f} mW, ER {lv.extinction_ratio_db:.2f} dB")
    x = np.arange(4)
    axes[2].bar(x - 0.18, added * 1e12, width=0.36, color=PALETTE[0], label="measured")
    axes[2].bar(x + 0.18, want * 1e12, width=0.36, color=REFERENCE_COLOR, label="2 R1 R2 P_i <P>, summed")
    axes[2].set_xticks(x, [f"level {i}" for i in x])
    axes[2].set_ylabel("variance added (uW^2)")
    axes[2].set_title("MPI per level, incoherent regime")
    axes[2].legend(loc="upper left")
    fig.tight_layout()
    plt.show()


print(f"levels without reflections {np.round(base.levels_w * 1e3, 4).tolist()} mW, average {base.average_w * 1e3:.4f} mW, "
      f"RIN_OMA of the laser {rin_oma:.1f} dB/Hz")
print("variance added per level (uW^2): measured", np.round(added * 1e12, 3).tolist(), "predicted", np.round(want * 1e12, 3).tolist())
