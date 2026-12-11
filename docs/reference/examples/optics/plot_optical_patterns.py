"""
An optical link through both engines: the statistical engine's patterns over the time-domain histogram
======================================================================================================

The integrated-source architecture: a PAM4 transmitter at 53.125 GBd drives an :class:`~linkelf.blocks.optical.Eml`
at 1271 nm, linear in power across its drive with a 5 dB extinction ratio, a 2 MHz linewidth and -145 dB/Hz of RIN; 10 km of
:class:`~linkelf.blocks.optical.SingleModeFiber` (D about -4 ps/(nm km)); a PIN :class:`~linkelf.blocks.optical.Photodetector`
with shot noise; a :class:`~linkelf.blocks.analog.Tia` whose input noise :func:`~linkelf.system.config.configure` places;
a sampler with 0.01 UI of random jitter, and a slicer at the link's own levels.

The photodiode squares the dispersed field, so the link is not a sum of pulses: the statistical engine takes it by its symbol
patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`). It reads the noiseless sample of every pattern of
the window from one pass of the time-domain engine over a de Bruijn sequence, gives each pattern its own noise (shot noise from its
current, the laser's RIN and phase noise riding on its field through the fiber, the TIA's thermal noise, the jitter through its
slope) and mixes the patterns' Gaussians into one PDF per level.

Left: each level's PDF on a log scale (lines) over the histogram of a time-domain run of the same link with its noise drawn
(dots), and the error ratios of both. The brighter levels are wider: shot noise and RIN grow with the light. Right: the same PDFs
about their own centres, beside the linearized screen (``nonlinear="linearized"``,
:func:`~linkelf.engines.statistical.patterns.linearized_walk`), which puts the small-signal response through the pulse path. It
gives every level one width, and its result is labelled approximate.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import DecisionFeedback, Eml, Link, PamTransmitter, Photodetector, Sampler, SingleModeFiber, Tia
from linkelf.core.noise import declarations as NS
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
v = np.linspace(-1.0, 1.0, 41)
eml = Eml("eml", tb, curve=(v, 0.2 + 0.43 * (v + 1) / 2), power_dbm=3.0, wavelength_nm=1271.0, bandwidth_hz=40e9, linewidth_hz=2e6,
          rin_db_per_hz=-145.0)
tia = Tia("tia", tb, z_t_ohm=1000.0, bandwidth_hz=35e9, noise_a_per_rthz=18e-12)


def link_of(phase, levels=None):
    blocks = [PamTransmitter("tx", tb, amplitude_v=0.5), eml, SingleModeFiber("smf", tb, length_m=10e3, attenuation_db_per_km=0.35),
              Photodetector("pd", tb, responsivity_a_per_w=0.8, bandwidth_hz=40e9, dark_current_a=1e-8), tia,
              Sampler("smp", tb, phase_samples=phase, jitter_rj_ui=0.01)]
    if levels is not None:
        blocks.append(DecisionFeedback("dfe", np.asarray(levels), tb))
    return configure(Link.chain(*blocks), design_profile("optical", values={"n_levels": 4}),
                     noise=NS.NoiseSet(blocks=(tia.block_noise(),)), noise_options={"transfers": {tia.name: tia.transfer}})


# the sampling phase: where the received samples follow the symbols best (the fiber's FIR delays the field by half its length)
probe = TimeDomainEngine().run(link_of(4.0), Stimulus("random"), 4000, seed=1, record=("tia",))
y, sym = probe.values["outputs"]["tia"][1], probe.values["symbols"]
k = np.arange(500, 3500)
phase = max(range(8 * 300), key=lambda p: np.corrcoef(y[k * 8 + p], sym[k])[0, 1] if (k[-1] * 8 + p) < y.size else -1)

# a first pass for the slicer's levels, then the link with its slicer
engine = StatisticalEngine()
levels = engine.run(link_of(float(phase))).values["levels_v"]
conf = link_of(float(phase), levels)
pat = engine.run(conf)
lin = engine.run(conf, nonlinear="linearized")
td = TimeDomainEngine().run(conf, Stimulus("random"), 300_000, seed=3, record=("dfe",))
s0, z = td.values["outputs"]["dfe"]
k = np.arange(5000, z.size - 10) + s0
z, level = z[k - s0], td.values["symbols"][k - td.values["delay_ui"]]
print(f"sampling phase {phase} samples; window {pat.values['window'].method}, {pat.values['window'].n_samples} decisions")
print(f"SER: patterns {pat.values['ser']:.3g}, time domain {td.values['ser']:.3g} ({td.values['errors'].symbol_errors} errors), "
      f"linearized {lin.values['ser']:.3g} ({lin.values['label']})")
print(f"figure: patterns {pat.values['margin_db'][0]:.2f} dB (the worst eye side), linearized {lin.values['margin_db'][0]:.2f} dB")

with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.2))
    for j, q in enumerate(pat.values["level_pdfs"]):
        dens = q.y / q.y.sum() / q.bin_v
        keep = dens > 1e-6 * dens.max()
        ax.semilogy(q.x_v[keep] * 1e3, dens[keep], color=PALETTE[j % len(PALETTE)], lw=1.4)
        h, e = np.histogram(z[level == j], bins=120)
        c = (e[:-1] + e[1:]) / 2
        hd = h / h.sum() / (e[1] - e[0])
        ax.semilogy(c[h > 0] * 1e3, hd[h > 0], ".", color=PALETTE[j % len(PALETTE)], ms=3)
        centre = pat.values["levels_v"][j]
        bx.semilogy((q.x_v[keep] - centre) * 1e3, dens[keep], color=PALETTE[j % len(PALETTE)], lw=1.2, label=f"level {j}")
    for t in pat.values["thresholds_v"]:
        ax.axvline(t * 1e3, color=REFERENCE_COLOR, lw=0.8, ls=":")
    w = lin.values["pdf"]
    wd = w.y / w.y.sum() / w.bin_v
    keep = wd > 1e-6 * wd.max()
    bx.semilogy(w.x_v[keep] * 1e3, wd[keep], color=REFERENCE_COLOR, lw=1.6, ls="--", label="linearized screen")
    ax.set(xlabel="slicer input (mV)", ylabel="density (1/V)", title="each level: patterns (lines), time domain (dots)",
           ylim=(1e-1, None))
    bx.set(xlabel="about the level's centre (mV)", title="the levels' widths, and the screen's one", ylim=(1e-1, None))
    bx.legend(fontsize=8)
    fig.tight_layout()
    plt.show()
