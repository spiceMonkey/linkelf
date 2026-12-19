"""
The phase interpolator's table: its INL and DNL, and its tones through CDRs
===========================================================================

A clock recovery loop steers its phase interpolator by a code; the interpolator applies that code's phase from a code-to-phase table
(:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`). Here the interpolator is a quadrature one
of 128 codes per turn on a quarter-rate clock (4 UI per turn, 32 codes per UI), with linear weights on sinusoidal clocks: its error
follows the exact geometry, up to 4.075 degrees of the turn between codes, and repeats every quadrant.
A second table adds random DNL of 0.2 LSB to it.

The first panel is the INL of both tables, the second their DNL: the geometry's steps are short at the quadrant's ends and long in its
middle, and its INL is a fourth harmonic of the turn with smaller ones at 8, 12 and so on.

Under a frequency offset the loop's phase drifts, the code turns, and each harmonic k of the table is a tone of the applied phase at
k f_rot: at 100 ppm and 53.125 GBd f_rot is 1.33 MHz and the quadrant's tone is at 5.31 MHz. The loop leaves each tone through its
error transfer :math:`1 - H` (:func:`~linkelf.core.analysis.clock_path.interpolator_jitter`). The third panel draws :math:`|1 - H|` for second-order
CDRs of a few bandwidths (proportional plus integral, updated every 16 UI, 8 UI of latency) and for IEEE 802.3's reference clock
recovery unit (:func:`~linkelf.core.analysis.clock_recovery.reference_cru_transfer`, first order, a 4 MHz corner), with the table's
tones marked at their amplitudes. The quadrant tone sits just above that corner, where a loop neither tracks nor filters it: the case
to watch.

The fourth panel is what each CDR leaves of the table at its sampling instants, against its bandwidth: the quadrant tone to first order
(:math:`a_4 |1 - H|`), and the peak of the waveform the loop leaves with the table inside it, which the statistical engine adds as a dual-Dirac
term. The loop's own phase indexes the table, so a tone the loop partly tracks moves where the table is read and makes more of its
neighbours: the waveform's peak is above the first-order sum. The reference unit's first-order residual is the dashed line. The rounding
adds the step squared over 12 besides (0.009 UI RMS at 1/32 UI), in the random jitter, as it does for a Mueller-Muller loop with
``pi_steps_per_ui`` alone, an ideal interpolator of that step with no tones.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.clock_path import interpolator_jitter, loop_design, loop_transfer
from linkelf.core.analysis.clock_recovery import reference_cru_transfer
from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator, quadrature_peak, rotation_hz

f_b, ppm = 53.125e9, 100.0
pi = PhaseInterpolator.quadrature(32, ui_per_turn=4)                 # 128 codes per turn, 4 UI per turn
rough = pi.with_dnl(0.2, seed=3)
lo, hi, deg = quadrature_peak()
print(f"T26: the geometry's error peaks at {deg:.3f} degrees ({deg / 360:.3%} of the turn) at weights {lo:.3f} and {hi:.3f}")
for name, p in (("quadrature geometry", pi), ("with random DNL of 0.2 LSB", rough)):
    lin = p.linearity()
    print(f"{name}: INL {lin.inl_peak_lsb:.2f} LSB peak, {lin.inl_rms_lsb:.2f} RMS; DNL {lin.dnl_peak_lsb:.2f} LSB peak, "
          f"{lin.dnl_rms_lsb:.2f} RMS")
f_rot = rotation_hz(ppm, f_b, pi.ui_per_turn)
print(f"T27: at {ppm:g} ppm f_rot is {f_rot / 1e6:.4f} MHz, the quadrant tone at {4 * f_rot / 1e6:.4f} MHz")

# the tones through CDRs of a few bandwidths, and through the 802.3 reference unit (the sampler's clock slow: the loop falls)
bandwidths = np.array([0.5, 1.0, 2.0, 4.0, 8.0, 16.0]) * 1e6
designs = [loop_design(b, f_b, 16, damping=0.707, latency_ui=8) for b in bandwidths]
left = [interpolator_jitter(pi, d, f_b, -ppm) for d in designs]
tones = pi.rotation_tones(ppm, f_b).tones
a4 = tones[0][0]
cru = reference_cru_transfer(np.array([t[1] for t in tones]), 4e6)
cru_left = a4 * abs(cru.error[0])
for b, j in zip(bandwidths, left):
    print(f"{b / 1e6:4.1f} MHz CDR: the quadrant tone left {j.residual_ui[0]:.4f} UI to first order; with the table inside the loop "
          f"{j.left_ui[0]:.4f} UI, the waveform's peak {j.peak_ui:.4f} UI ({j.peak_ui / f_b * 1e15:.0f} fs)")
print(f"802.3 reference unit, 4 MHz corner: the quadrant tone left {cru_left:.4f} UI ({abs(cru.error[0]):.2f} of it)")

colors = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8b5cf6", "#52514e")
fig, axes = plt.subplots(4, 1, figsize=(7.5, 13.5))
codes = np.arange(pi.codes_per_turn)
ax = axes[0]
ax.plot(codes, rough.inl_lsb, color=colors[1], linewidth=1.5, label="with random DNL of 0.2 LSB")
ax.plot(codes, pi.inl_lsb, color=colors[0], linewidth=2, label="quadrature geometry (T26)")
for q in range(1, 4):
    ax.axvline(32 * q, color="#52514e", linewidth=1, alpha=0.3)
ax.set_xlabel("Code (one turn: 4 UI, 4 quadrants)")
ax.set_ylabel("INL (LSB)")
ax.set_title("INL of a 128-code quadrature interpolator", fontsize=10)
ax.grid(True, alpha=0.25)
ax.legend(loc="lower right", fontsize=9)

ax = axes[1]
ax.step(codes, rough.dnl_lsb, where="post", color=colors[1], linewidth=1.2, label="with random DNL of 0.2 LSB")
ax.step(codes, pi.dnl_lsb, where="post", color=colors[0], linewidth=2, label="quadrature geometry")
ax.axhline(-1.0, color="#52514e", linewidth=1, alpha=0.5)
ax.set_ylim(-1.1, 1.0)
ax.set_xlabel("Code")
ax.set_ylabel("DNL (LSB)")
ax.set_title("DNL: monotonic while every step is above -1 LSB", fontsize=10)
ax.grid(True, alpha=0.25)
ax.legend(loc="lower right", fontsize=9)

ax = axes[2]
f = np.geomspace(1e5, 1e9, 600)
for b, d, c in zip(bandwidths[1::2], designs[1::2], colors):
    ax.loglog(f, np.abs(1 - loop_transfer(d, f, f_b)), color=c, linewidth=2, label=f"{b / 1e6:g} MHz CDR")
ax.loglog(f, np.abs(reference_cru_transfer(f, 4e6).error), color="#52514e", linewidth=2, linestyle="--",
          label="802.3 reference unit, 4 MHz")
ax.plot([t[1] for t in tones[:4]], [t[0] / a4 for t in tones[:4]], "v", color=colors[3], markersize=9, markeredgecolor="white",
        label="table's tones at k f_rot (relative to the quadrant's)")
ax.set_ylim(1e-3, 2)
ax.set_xlabel("Jitter frequency (Hz)")
ax.set_ylabel("|1 - H(f)|")
ax.set_title(f"Error transfer and the table's tones at {ppm:g} ppm: the quadrant's at {4 * f_rot / 1e6:.2f} MHz", fontsize=10)
ax.grid(True, which="both", alpha=0.25)
ax.legend(loc="lower right", fontsize=8)

ax = axes[3]
ui_fs = 1e15 / f_b
ax.semilogx(bandwidths, [j.peak_ui * ui_fs for j in left], "o-", color=colors[0], linewidth=2, markersize=8, markeredgecolor="white",
            label="the waveform's peak, the table inside the loop")
ax.semilogx(bandwidths, [j.linear_peak_ui * ui_fs for j in left], "s--", color=colors[2], linewidth=2, markersize=7,
            markeredgecolor="white", label="first order: the tones' summed peak")
ax.semilogx(bandwidths, [j.residual_ui[0] * ui_fs for j in left], "^:", color=colors[1], linewidth=2, markersize=7,
            markeredgecolor="white", label="first order: the quadrant tone")
ax.axhline(cru_left * ui_fs, color="#52514e", linewidth=1.5, linestyle="--", label="the quadrant tone through the 802.3 unit")
ax.axvline(4e6, color="#52514e", linewidth=1, alpha=0.3)
ax.set_xlabel("CDR bandwidth (Hz)")
ax.set_ylabel("Left at the sampling instants (fs peak)")
ax.set_title("What a CDR leaves of the table against its bandwidth", fontsize=10)
ax.grid(True, which="both", alpha=0.25)
ax.legend(loc="lower left", fontsize=8)
fig.tight_layout()
plt.show()
