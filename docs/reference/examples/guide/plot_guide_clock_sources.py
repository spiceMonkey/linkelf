"""
A clock's jitter from its PLL, its supply and its clock path
============================================================

The guide's clock page (:doc:`/guide/clock_sources`) in one run. A PLL is composed from the profile data's components
(:mod:`linkelf.profiles.clock_components`): a 156.25 MHz crystal oscillator and an LC VCO at 26.5625 GHz, the half-rate clock of a
53.125 GBd link, locked by a type-II charge-pump loop of 4 MHz with its zero at 800 kHz
(:class:`~linkelf.core.noise.pll.ChargePumpLoop`, :func:`~linkelf.core.noise.pll.pll_noise`). The VCO sits on a buck converter's
output through an on-chip regulator, and so do the two CMOS inverters at the end of its clock path
(:class:`~linkelf.core.noise.supply.Rail`): the supply's ripple reaches the sampling instants by both routes, and they add
coherently (:func:`~linkelf.core.noise.supply.supply_jitter`). The clock path (:class:`~linkelf.core.noise.clock_distribution.ClockPathCircuit`)
then gives the per-phase offsets, the duty-cycle distortion, the stages' random jitter and the supply's jitter, in UI
(:func:`~linkelf.core.noise.clock_distribution.clock_path_jitter`).

Every number is illustrative: the components' values are cited in their data file, each marked as read or assumed.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.clock_recovery import reference_cru_transfer
from linkelf.core.noise.clock_distribution import ClockPathCircuit, clock_path_jitter
from linkelf.core.noise.pll import ChargePumpLoop, pll_noise
from linkelf.core.noise.supply import Rail
from linkelf.profiles.clock_components import (clock_stage, oscillator, oscillator_pushing, reference_oscillator, regulator,
                                               supply_noise)

f_b = 53.125e9                                    # symbols per second
ref, vco = reference_oscillator(), oscillator()   # point="reference" at 156.25 MHz, point="oscillator" at 26.5625 GHz

# %%
# The PLL: a type-II loop with its zero at 800 kHz and a -3 dB bandwidth of 4 MHz (damping 1.0: f_n = 2 zeta f_z), N = 170.
# The VCO's supply is a buck's output through an on-chip regulator; ``rail`` is one object, shared below by the clock path.
# The charge pump's current and the VCO's gain (illustrative) set the filter's R and C1, so the resistor's thermal noise.

buck = supply_noise("buck_2p2mhz")
rail = Rail(buck, regulator("on_chip_ldo"), name="clock rail")
loop = ChargePumpLoop.from_natural_frequency(156.25e6, 170, i_cp_a=1e-3, k_vco_hz_per_v=2e9, natural_hz=1.6e6, damping=1.0)
pll = pll_noise(loop, ref, vco, vco_supply=oscillator_pushing(rail))
print(f"bandwidth {pll.bandwidth_hz / 1e6:.2f} MHz, peaking {pll.peaking_db:.2f} dB, sources {pll.sources}")
b = pll.breakdown(1e4, 1e8)
for name in pll.sources:
    print(f"  {name:12s} {b.rms[name] * 1e15:7.1f} fs  {b.share[name]:6.1%}  (10 kHz to 100 MHz)")
print(f"  total        {b.total * 1e15:7.1f} fs")

# %%
# The RJ a link sees needs a band and a tracking, both stated: here 100 Hz to f_baud / 2 after a 4 MHz first-order clock
# recovery. One radian of a clock at f_clk is f_baud / (2 pi f_clk) UI: 1 / (2 pi) at full rate, 1 / pi at half rate, 2 / pi at
# quarter rate, so the same seconds are the same UI whatever the rate, and the same radians are not.

tracking = lambda f: reference_cru_transfer(f, 4e6).error   # noqa: E731
tj = pll.tracked_jitter(100.0, f_b / 2, tracking, f_b, exclude=("vco supply",))     # the supply's part: with the clock path
print(f"tracked RJ {tj.rj_ui * 1e3:.3f} mUI = {tj.rj_s * 1e15:.1f} fs")
rad = pll.breakdown(100.0, f_b / 2, unit="rad", exclude=("vco supply",)).total
print(f"untracked: {rad * 1e3:.3f} mrad of this half-rate clock = {rad / np.pi * 1e3:.3f} mUI; the same radians would be "
      f"{rad * 2 / np.pi * 1e3:.3f} mUI on a quarter-rate clock and {rad / (2 * np.pi) * 1e3:.3f} mUI on a full-rate one")

# %%
# The clock path: two CML stages, then two CMOS inverters on the PLL's rail; a 5 mV threshold offset at the samplers, phase
# 0 0.2 ps late of phase 1 by layout, the edge sampler 0.3 ps off its data sampler. The PLL's coupling to the rail is passed in,
# and its supply term was left out of the PLL's RJ above, so the ripple is counted once and coherently. Like every timing
# source, the supply's jitter here is untracked: a clock recovery's tracking applies where the link reads it.

stages = (*clock_stage("cml").repeat(2), *clock_stage("cmos", rail=rail, name="inv").repeat(2))
path = ClockPathCircuit(f_b / 2, f_b, n_phases=2, stages=stages, threshold_offset_v=5e-3, phase_skews_s=(0.2e-12, 0.0),
                        edge_sampler_skew_s=0.3e-12, logic="cmos")
r = clock_path_jitter(path, extra_couplings=pll.supply_couplings())
print(f"offsets {[round(v, 5) for v in r.offsets_ui]} UI about a mean of {r.mean_offset_ui:.5f} UI; DCD {r.dcd_ui:.5f} UI")
print(f"stages' RJ {r.rj_ui * 1e3:.3f} mUI; edge sampler {r.edge_sampler_skew_ui:.4f} UI")
print(f"supply's jitter {r.psij.rms_ui() * 1e3:.4f} mUI RMS, tone {r.psij.tones.tones[0][0] * 1e6:.3f} uUI peak at "
      f"{r.psij.tones.tones[0][1] / 1e6:.1f} MHz, from {list(r.psij.per_supply.values())[0][2]}")

# %%
# The PLL's output by source, and the clock path's static and random terms per phase.

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [3, 2]})
f = np.geomspace(1e3, 1e10, 800)
colors = {"reference": "#2a78d6", "oscillator": "#eb6834", "resistor": "#1baf7a", "vco supply": "#eda100"}
for name in pll.sources:
    ax1.semilogx(f, pll.l_dbc_hz(f, name), color=colors.get(name, "#52514e"), linewidth=1.5, label=name)
ax1.semilogx(f, pll.l_dbc_hz(f), color="#0b0b0b", linewidth=2.2, label="output")
ax1.semilogx(f, ref.l_dbc_hz(f) + 20 * np.log10(170), ":", color="#2a78d6", linewidth=1.2, label="reference x N, open loop")
ax1.semilogx(f, vco.l_dbc_hz(f), ":", color="#eb6834", linewidth=1.2, label="VCO, free running")
ax1.set_ylim(-170, -60)
ax1.set_xlabel("Offset from the carrier (Hz)")
ax1.set_ylabel("L(f) (dBc/Hz)")
ax1.set_title(f"PLL at 26.5625 GHz: {b.total * 1e15:.0f} fs over 10 kHz to 100 MHz", fontsize=10)
ax1.legend(fontsize=8, loc="lower left")
ax1.grid(True, which="both", alpha=0.25)

x = np.arange(r.n_phases)
w = 0.25
for i, (name, vals) in enumerate(r.static_terms.items()):
    ax2.bar(x + (i - 1) * w, np.asarray(vals) * 1e3, w, label=name, color=("#2a78d6", "#1baf7a", "#eb6834")[i])
ax2.errorbar(x, np.asarray(r.offsets_ui) * 1e3, yerr=np.asarray(r.rj_ui_per_phase) * 1e3, fmt="o", color="#0b0b0b",
             label="offset about the mean, +-RJ")
ax2.axhline(0, color="#52514e", linewidth=0.8)
ax2.set_xticks(x, [f"phase {k}\n({path.phase_edge(k)})" for k in x])
ax2.set_ylabel("mUI")
ax2.set_title(f"Half-rate clock path: DCD {r.dcd_ui * 1e3:.1f} mUI", fontsize=10)
ax2.legend(fontsize=8)
fig.tight_layout()
plt.show()
