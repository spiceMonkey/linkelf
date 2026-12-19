"""
A quarter-rate clock path: per-phase offsets, stage jitter and one supply's jitter
==================================================================================

A clock path's circuit (:class:`~linkelf.core.noise.clock_distribution.ClockPathCircuit`) at a 53.125 GBd receiver with four phases at
13.28125 GHz from a polyphase filter: UI k is sampled on phase k mod 4, phases 0 and 1 on the clock's rising edges and 2 and 3 on
its falling ones. Its static terms per phase (:func:`~linkelf.core.noise.clock_distribution.clock_path_jitter`): a threshold offset moves
a rising crossing by +V_os / S_r and a falling one by -V_os / S_f; a stage's rise-fall mismatch moves its output's rising edge by
half of it and its falling edge by the other half, so an even chain of identical inverters cancels it; the generator's own
quadrature skews. The mean of the four is a plain shift, kept apart; the offsets about it are what a link sees.

Each stage's voltage noise over its slope is a random jitter, the stages' added in power. The stages that share a supply move
together: their delays per supply volt add as amplitudes, so two stages on one supply give twice one's jitter, not sqrt(2)
times (:func:`~linkelf.core.noise.supply.supply_jitter`); a regulator's PSRR divides what reaches them
(:class:`~linkelf.core.noise.supply.Rail`). With a corrector, its residual replaces the three static terms.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise.clock_distribution import ClockPathCircuit, ClockStage, clock_path_jitter
from linkelf.core.noise.supply import Rail, Regulator, SupplyNoise

f_b = 53.125e9
supply = SupplyNoise([1e3, 1e9], [1e-16, 1e-16], tones=[(5e-3, 50e6)], name="core supply")   # 10 nV/rtHz and a 5 mV tone
ldo = Regulator([(1e5, 60.0), (1e7, 30.0), (1e9, 10.0)], name="LDO")
inv = ClockStage(0.75, 10e-12, fall_s=12e-12, noise_v=0.6e-3, delay_per_v_s=-25e-12, rise_fall_mismatch_s=0.8e-12, inverts=True,
                 rail=Rail(supply, ldo), name="inv")
path = ClockPathCircuit(f_b / 4, f_b, 4, stages=inv.repeat(4), threshold_offset_v=4e-3, phase_skews_s=(0.0, 0.3e-12, -0.2e-12, 0.1e-12),
                        phase_generator="polyphase filter", logic="cmos")
r = clock_path_jitter(path)
print("offsets (mUI):", [round(v * 1e3, 2) for v in r.offsets_ui], f"about a mean of {r.mean_offset_ui * 1e3:.2f} mUI")
for cause, vals in r.static_terms.items():
    print(f"  {cause:20s}", [round(v * 1e3, 2) for v in vals])
print(f"random jitter {r.rj_ui * 1e3:.3f} mUI RMS; per phase {[round(v * 1e3, 3) for v in r.rj_ui_per_phase]}")
print(f"supply's jitter {r.psij.rms_ui() * 1e3:.3f} mUI RMS, tone {r.psij.tones.tones[0][0] * 1e3:.3f} mUI peak")

one = clock_path_jitter(ClockPathCircuit(f_b / 4, f_b, 4, stages=(inv,))).psij
own = [ClockStage(0.75, 10e-12, noise_v=0.6e-3, delay_per_v_s=-25e-12, inverts=True,
                  rail=Rail(SupplyNoise([1e3, 1e9], [1e-16, 1e-16], tones=[(5e-3, 50e6)]), ldo), name=f"inv{k}") for k in range(4)]
apart = clock_path_jitter(ClockPathCircuit(f_b / 4, f_b, 4, stages=own)).psij
print(f"four stages on one supply: {r.psij.rms_ui() / one.rms_ui():.3f} x one stage; on four supplies: "
      f"{apart.rms_ui() / one.rms_ui():.3f} x")
fixed = clock_path_jitter(ClockPathCircuit(f_b / 4, f_b, 4, stages=inv.repeat(4), threshold_offset_v=4e-3,
                                           phase_skews_s=(0.0, 0.3e-12, -0.2e-12, 0.1e-12), corrector_residual_s=(0.05e-12,) * 2
                                           + (-0.05e-12,) * 2))
print(f"with a corrector: offsets {[round(v * 1e3, 2) for v in fixed.offsets_ui]} mUI, replaced {fixed.replaced}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
x = np.arange(4)
w = 0.25
for i, (cause, vals) in enumerate(r.static_terms.items()):
    ax1.bar(x + (i - 1) * w, np.asarray(vals) * 1e3, w, label=cause, color=("#2a78d6", "#1baf7a", "#eb6834")[i])
ax1.plot(x, np.asarray(r.offsets_ui) * 1e3, "o", color="#0b0b0b", label="offset about the mean")
ax1.axhline(0, color="#52514e", linewidth=0.8)
ax1.set_xticks(x, [f"phase {k}\n({path.phase_edge(k)})" for k in x])
ax1.set_ylabel("mUI")
ax1.set_title("Static terms by phase", fontsize=10)
ax1.legend(fontsize=8)
sp = r.psij.source.spectrum
sp1 = one.source.spectrum
ax2.loglog(sp.f_hz, sp.psd, color="#2a78d6", linewidth=2, label="four stages, one supply")
ax2.loglog(sp1.f_hz, sp1.psd, color="#eb6834", linewidth=1.5, label="one stage")
ax2.loglog(apart.source.spectrum.f_hz, apart.source.spectrum.psd, "--", color="#1baf7a", linewidth=1.5, label="four supplies")
ax2.set_xlabel("Frequency (Hz)")
ax2.set_ylabel("Timing density (UI²/Hz)")
ax2.set_title("The supply's jitter through the LDO", fontsize=10)
ax2.legend(fontsize=8)
ax2.grid(True, which="both", alpha=0.25)
fig.tight_layout()
plt.show()
