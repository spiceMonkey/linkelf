"""
The dual-loop study: a supplied PLL spectrum against CDR designs
================================================================

The clock path is a dual loop: the PLL makes the clock phases and enters only as its output phase noise, supplied as a profile;
the CDR loop steers the phase interpolator and is designed here (:mod:`linkelf.core.analysis.clock_path`). The profile is the
reference-clock-like table of the profile example, on the half-rate clock of a 53.125 GBd NRZ link.

The first panel is the jitter transfer :math:`|H(f)|` of second-order CDRs (proportional plus integral, updated every 16 UI, 8 UI of
latency) at 4 MHz with three dampings: a lower damping peaks more (:func:`~linkelf.core.analysis.
clock_path.loop_peaking`), and its error transfer :math:`1 - H` passes more of the PLL's noise near the peak.

The second panel is the residual jitter at the sampling instants against the CDR's bandwidth, for a bang-bang CDR whose detector
sees the pulse of a short channel with 20 mV of noise (:func:`~linkelf.core.analysis.bb_detector.bb_edge_curve`). Its gain depends
on the jitter at its edges, which includes what the loop leaves, so for each design the gain, the residual and the hunting are solved
together (:func:`~linkelf.core.analysis.clock_path.bb_operating_point`). A wider loop tracks more of the PLL's close-in noise, down
to its floor, which no CDR tracks; but the loop's own motion (its detector's noise, a sign once per transition averaged over 16 UI,
and any hunting) passes a wider band: the total has a minimum. Here the PLL's jitter at the edges keeps the detector linear, so
there is no hunting; a loop whose phase step exceeds the jitter at its edges hunts (T20), and its cycle joins the bounded jitter.

The third panel is the linear jitter tolerance (:func:`~linkelf.core.analysis.jtol.jtol_linear`) of the same bang-bang loops
against an illustrative mask (:func:`linkelf.profiles.jtol.illustrative_jtol_mask`, not from a standard), with a margin of 0.3 UI
peak to peak reduced by the dual-Dirac budget of each loop's own residual at Q = 7. For a bang-bang loop the tolerance is read at the
describing-function gain of the margin itself (:func:`~linkelf.core.analysis.clock_path.bb_describing_gain`): at the tolerance the
residual at its edges is the margin, and a sign detector's gain falls as that amplitude grows.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.bb_detector import bb_edge_curve, bb_readout
from linkelf.core.analysis.clock_path import clock_path_study, clock_path_sweep, loop_design
from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.profiles.jtol import illustrative_jtol_mask

f_b, M, n_levels = 53.125e9, 16, 2
points = [(1e3, -75.0), (1e4, -90.0), (1e5, -100.0), (1e6, -110.0), (1e7, -130.0), (1e8, -145.0)]
pll = PhaseNoiseProfile.from_points(points, f_b / 2, source="PLL")
ui_fs = 1e15 / f_b
print(f"the PLL's jitter, 0 to f_baud / 2: {pll.rms(0.0, f_b / 2, 'UI', f_b) * ui_fs:.0f} fs")

# 1. the jitter transfer and its peaking, ideal detection
f = np.geomspace(1e4, f_b / 32, 600)
dampings = (0.5, 0.707, 2.0)
designs = [loop_design(4e6, f_b, 16, damping=z, latency_ui=8) for z in dampings]
transfer = clock_path_sweep(designs, f_b, rx=pll, f_hz=f)
for z, s in zip(dampings, transfer.studies):
    print(f"zeta {z}: bandwidth {s.bandwidth_hz / 1e6:.2f} MHz, peaking {s.peaking_db:.2f} dB, PLL left {s.residual_ui * ui_fs:.0f} fs")

# 2. a bang-bang CDR: its detector's curve from a short channel's pulse with 20 mV of noise at the edge
n = np.arange(8 * M)
channel = np.exp(-n / (0.25 * M))
pulse = 0.4 * np.convolve(np.ones(M), channel / channel.sum())
peak = int(np.argmax(pulse))
curve = bb_edge_curve(pulse, M, n_levels, cursor=peak, noise_v=0.02)
pd_gain = bb_readout(curve, rj_ui=pll.rms(0.0, f_b / 2, "UI", f_b)).gain     # the gain the designs are normalized by
bandwidths = np.geomspace(0.25e6, 64e6, 9)
bb = clock_path_sweep([loop_design(b, f_b, 16, damping=0.707, latency_ui=8) for b in bandwidths], f_b, rx=pll, detector=curve,
                      pd_gain=pd_gain)
pll_left = np.array([s.residual_by_source["rx PLL"] for s in bb.studies])
own = np.array([s.residual_by_source["detector"] for s in bb.studies])
for s in bb.studies[::4]:
    print(f"bang-bang, designed {s.design.name}: gain {s.bb.gain:.3f} per UI, runs at {s.bandwidth_hz / 1e6:.2f} MHz, "
          f"{s.residual_ui * ui_fs:.0f} fs left, hunting {s.bb.hunting.peak_to_peak_ui:.3g} UI")
best = int(np.argmin(bb.residual_ui))
print(f"least residual at {bb.bandwidth_hz[best] / 1e6:.2f} MHz: {bb.residual_ui[best] * ui_fs:.0f} fs")

# 3. the linear tolerance against an illustrative mask, at the describing gain of the margin
mask = illustrative_jtol_mask(4e6)
fj = np.geomspace(1e4, 1e8, 300)
picks = (0, 4, 8)
tol = [clock_path_study(bb.studies[i].design, f_b, rx=pll, detector=curve, pd_gain=pd_gain, f_hz=fj, mask=mask, margin_ui=0.3, q=7.0)
       for i in picks]
for i, s in zip(picks, tol):
    print(f"tolerance of the {bb.studies[i].design.name} loop: {s.jtol_margin_db:+.1f} dB against the mask (worst at "
          f"{s.worst_hz / 1e6:.2f} MHz)")

colors = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")
fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(7.5, 10.5))
for z, s, c in zip(dampings, transfer.studies, colors):
    ax1.semilogx(f, 20 * np.log10(np.abs(s.transfer)), color=c, linewidth=2,
                 label=f"damping {z}: {s.bandwidth_hz / 1e6:.1f} MHz, peaking {s.peaking_db:.2f} dB")
    if s.peaking_db > 0.05:
        ax1.plot(s.peak_hz, s.peaking_db, "o", color=c, markersize=8, markeredgecolor="white")
ax1.axhline(-3.0, color="#52514e", linewidth=1, alpha=0.5)
ax1.set_ylim(-30, 6)
ax1.set_xlabel("Jitter frequency (Hz)")
ax1.set_ylabel("|H(f)| (dB)")
ax1.set_title("Jitter transfer of 4 MHz CDRs: peaking against damping", fontsize=10)
ax1.grid(True, which="both", alpha=0.25)
ax1.legend(loc="lower left", fontsize=9)

ax2.semilogx(bb.bandwidth_hz, bb.residual_ui * ui_fs, "o-", color=colors[0], linewidth=2, markersize=8, markeredgecolor="white",
           label="total at the sampling instants")
ax2.semilogx(bb.bandwidth_hz, pll_left * ui_fs, "s--", color=colors[1], linewidth=2, markersize=8, markeredgecolor="white",
           label="the PLL's, through 1 - H")
ax2.semilogx(bb.bandwidth_hz, own * ui_fs, "^--", color=colors[2], linewidth=2, markersize=8, markeredgecolor="white",
           label="the loop's own motion: its detector's noise, its hunting")
ax2.annotate(f"least: {bb.residual_ui[best] * ui_fs:.0f} fs at {bb.bandwidth_hz[best] / 1e6:.1f} MHz",
             (bb.bandwidth_hz[best], bb.residual_ui[best] * ui_fs), textcoords="offset points", xytext=(0, -22), ha="center",
             fontsize=9, color="#52514e")
ax2.set_ylim(0, 1.15 * max(bb.residual_ui.max(), pll_left.max()) * ui_fs)
ax2.set_xlabel("Bandwidth the bang-bang CDR runs at (Hz)")
ax2.set_ylabel("Residual jitter (fs RMS)")
ax2.set_title("Residual against bandwidth: the PLL's noise tracked, the detector's own let in", fontsize=10)
ax2.grid(True, which="both", alpha=0.25)
ax2.legend(loc="center left", fontsize=9)

ax3.loglog(fj, mask.amplitude_ui(fj), color="#52514e", linewidth=2, label="illustrative mask (not from a standard)")
for i, s, c in zip(picks, tol, colors[1:]):
    ax3.loglog(fj, s.jtol_ui, color=c, linewidth=2, label=f"{bb.studies[i].design.name}: {s.jtol_margin_db:+.1f} dB")
ax3.set_ylim(0.05, 100)
ax3.set_xlabel("Sinusoidal jitter frequency (Hz)")
ax3.set_ylabel("Tolerated SJ (UI peak to peak)")
ax3.set_title("Linear tolerance of three bang-bang CDRs against a mask", fontsize=10)
ax3.grid(True, which="both", alpha=0.25)
ax3.legend(loc="upper right", fontsize=9)
fig.tight_layout()
plt.show()
