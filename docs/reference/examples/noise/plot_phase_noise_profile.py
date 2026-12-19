"""
A clock's phase-noise profile: its jitter, and what a CDR leaves of it
======================================================================

A clock's phase noise enters as a profile (:class:`linkelf.core.noise.phase_noise.PhaseNoiseProfile`): single-sideband L(f) in
dBc/Hz at anchor points, here a table shaped like a reference clock's from 1 kHz to 100 MHz, on the half-rate clock of a
53.125 GBd link (f_0 = 26.5625 GHz). Between the points the profile is a straight line in dB against log frequency. Beyond them
it is flat, a noise floor, by default; the flicker-FM rule for a phase-noise mask (``beyond="flicker_fm"``) instead rises at 30 dB
per decade below the first point, which the first panel draws dashed.

The RMS jitter comes from the closed form segment by segment (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.rms`):
over the 12 kHz to 20 MHz band of clock datasheets, and over the whole band a link reads, 0 to f_baud / 2, where the floor
beyond the last point carries a large share (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.share_beyond`).

A CDR tracks the slow part: what reaches the sampling instants is the timing density through the loop's error transfer
:math:`|1 - H(f)|^2` (:func:`linkelf.core.signal.dsp.cdr.jitter_transfer`, gains from :func:`linkelf.core.signal.dsp.cdr.loop_gains`),
which is what the statistical engine integrates when the profile is on a link
(:func:`linkelf.engines.statistical.walk.clock_jitter`). The second panel shows the density before and after loops of 1, 4 and
16 MHz: the close-in noise goes, the floor stays.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise.phase_noise import PhaseNoiseProfile, spectrum_variance
from linkelf.core.signal.dsp.cdr import jitter_transfer, loop_gains

f_b = 53.125e9
f0 = f_b / 2
points = [(1e3, -75.0), (1e4, -90.0), (1e5, -100.0), (1e6, -110.0), (1e7, -130.0), (1e8, -145.0)]
profile = PhaseNoiseProfile.from_points(points, f0, source="a reference-clock-like table")
flicker = PhaseNoiseProfile.from_points(points, f0, beyond="flicker_fm")

ui_fs = 1e15 / f_b                                       # fs per UI
dc = profile.rms(12e3, 20e6, "UI", f_b)
whole = profile.rms(0.0, f_b / 2, "UI", f_b)
print(f"RMS jitter, 12 kHz to 20 MHz: {dc:.5f} UI = {dc * ui_fs:.1f} fs")
print(f"RMS jitter, 0 to f_baud / 2:  {whole:.5f} UI = {whole * ui_fs:.1f} fs, "
      f"{profile.share_beyond(0.0, f_b / 2):.0%} of its variance from beyond the points")
print(f"Flicker-FM rule, 12 kHz to 20 MHz: {flicker.rms(12e3, 20e6, 'UI', f_b):.5f} UI (the same: the band is inside the points)")

# the profile as a link reads it, and through CDRs of three bandwidths (second order, damping 0.707, updated every 16 UI)
src = profile.timing_source("refclk", f_b)
f_tab, s_tab = src.spectrum.f_hz, src.spectrum.psd
U = 16
rows = []
for bw in (1e6, 4e6, 16e6):
    kp, ki = loop_gains(bw, f_b, U, damping=0.707)

    def error(f, kp=kp, ki=ki):
        return np.abs(1 - jitter_transfer(f, f_b, kp, ki, U, 1)) ** 2

    left = np.sqrt(spectrum_variance(f_tab, s_tab, 0.0, f_b / 2, error))
    rows.append((bw, error, left))
    print(f"CDR at {bw / 1e6:4.0f} MHz: {left:.5f} UI = {left * ui_fs:.1f} fs left at the sampling instants")

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 7.5), sharex=True)
f = np.geomspace(10.0, f_b / 2, 1200)
ax1.semilogx(f, profile.l_dbc_hz(f), color="#2a78d6", linewidth=2, label='beyond="flat" (default): a floor')
low = f < points[0][0]
ax1.semilogx(f[low], flicker.l_dbc_hz(f[low]), "--", color="#eb6834", linewidth=2, label='beyond="flicker_fm": 1/f³ below')
ax1.semilogx(*zip(*points), "o", color="#2a78d6", markersize=7, markeredgecolor="white", label="anchor points")
ax1.axvspan(12e3, 20e6, color="#52514e", alpha=0.08, linewidth=0)
ax1.text(np.sqrt(12e3 * 20e6), -48, "12 kHz to 20 MHz", ha="center", color="#52514e", fontsize=9)
ax1.set_ylim(-160, -40)
ax1.set_ylabel("L(f) (dBc/Hz)")
ax1.set_title(f"Phase noise of a {f0 / 1e9:.4g} GHz clock: {dc * ui_fs:.0f} fs in the band, {whole * ui_fs:.0f} fs to f_baud / 2",
              fontsize=10)
ax1.grid(True, which="both", alpha=0.25)
ax1.legend(loc="upper right", fontsize=9)

colors = ("#eb6834", "#1baf7a", "#eda100")
ax2.loglog(f, profile.timing_psd(f, f_b), color="#2a78d6", linewidth=2, label=f"no CDR: {whole * ui_fs:.0f} fs")
for (bw, error, left), color in zip(rows, colors):
    ax2.loglog(f, profile.timing_psd(f, f_b) * error(f), color=color, linewidth=2,
               label=f"after a {bw / 1e6:.0f} MHz CDR: {left * ui_fs:.0f} fs")
ax2.set_ylim(1e-22, 1e-8)
ax2.set_xlabel("Offset from the carrier (Hz)")
ax2.set_ylabel("Timing density (UI²/Hz)")
ax2.grid(True, which="both", alpha=0.25)
ax2.legend(loc="upper right", fontsize=9)
fig.tight_layout()
plt.show()
