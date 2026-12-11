"""
IEEE 802.3 jitter-tolerance masks and the reference clock recovery unit
=======================================================================

The single-mode PAM4 PMDs test their receivers with sinusoidal jitter whose amplitude follows a mask:
IEEE Std 802.3-2022 Table 121-12 for Clause 121 (and, through the method they reuse, Clauses 122, 124, 140 and 151, and
P802.3dj D3.3 Clauses 180 and 181), and P802.3dj D3.3 Table 182-17 for the 113.4375 GBd PMDs of Clauses 182 and 183. The
masks are profile data (:func:`linkelf.profiles.jtol.standard_jtol_mask`), carried by the TDECQ profiles as ``jtol_mask``
beside the corner of the reference clock recovery unit (CRU) their measurements use.

The left panel sets a design CDR's jitter transfer H and error transfer 1 - H (a second-order loop of 10 MHz at
106.25 GBd, :func:`linkelf.core.signal.dsp.cdr.jitter_transfer`) beside the reference unit's: first order, 4 MHz
(:func:`linkelf.profiles.jtol.cru_transfer`, :func:`linkelf.core.analysis.clock_recovery.reference_cru_transfer`). The
right panel draws the Clause 121 and Clause 180 masks (the same table: they coincide), Table 182-17 for contrast, and the
tolerance each loop predicts, margin / abs(1 - H) (:func:`linkelf.core.analysis.jtol.jtol_linear`), with an
illustrative timing margin of 0.15 UI pp far above the loop. The masks start at their first frequency (no requirement
below it) and run to at least 10 times the design loop's bandwidth. The design CDR and its margin are illustrative, not
from a standard.

The electrical PMDs state their receiver jitter tolerance as test cases instead (IEEE Std 802.3ck-2022 Table 162-17, six;
IEEE P802.3dj D3.3 Table 179-16, seven; :class:`linkelf.profiles.jtol.JtolCases`), drawn as points with no line: nothing
is stated between them. They lie on Table 121-12's shape, but the cases are the requirement, and a sweep against them runs
at exactly the cases (:func:`~linkelf.core.analysis.jtol.jtol_sweep` with no frequencies). Their transmitter
measurements' reference clock recovery unit is the same first-order 4 MHz unit
(:func:`linkelf.profiles.jtol.jtol_parameters`).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.jtol import jtol_linear
from linkelf.core.signal.dsp.cdr import jitter_transfer, jitter_transfer_bandwidth, loop_gains
from linkelf.profiles.jtol import cru_transfer, standard_jtol_mask
from linkelf.profiles.tdecq import tdecq_profile

p121 = tdecq_profile("802.3-2022-121-200GBASE-DR4")
p180 = tdecq_profile("P802.3dj-D3.3-180-DR1")
p182 = tdecq_profile("P802.3dj-D3.3-182-DR1-2")
m121, m180, m182 = (p.value("jtol_mask") for p in (p121, p180, p182))
print("Clause 121:", m121.source)
print("Clause 180:", m180.source)
print("Clause 182:", m182.source)

f_b, U = float(p180.value("baud_gbd")) * 1e9, 16
kp, ki = loop_gains(10e6, f_b, U, damping=1.0)                   # the design CDR: illustrative
lb = jitter_transfer_bandwidth(f_b, kp, ki, U, 1)
f = np.geomspace(1e4, 1e9, 400)
h_design = jitter_transfer(f, f_b, kp, ki, U, 1)
ref = cru_transfer(p180, f)                                      # 4 MHz, first order (P802.3dj D3.3 180.9.2)
margin = 0.15                                                    # UI pp tolerated far above the loop: illustrative
tol_design, tol_ref = jtol_linear(h_design, margin), jtol_linear(ref.jitter, margin)

top = m180.sweep_top_hz(lb)
inside = (f >= m180.f_hz[0]) & (f <= top)
worst = np.min(20 * np.log10(tol_design[inside] / m180.amplitude_ui(f[inside])))
print(f"design CDR: -3 dB at {lb / 1e6:.2f} MHz; mask swept to {top / 1e6:.0f} MHz (10 LB)")
print(f"least margin of the design CDR's linear tolerance over the Clause 180 mask: {worst:.1f} dB")
at = np.array([m180.f_hz[0], 4e6, 40e6])
print("reference CRU |1 - H| at", (at / 1e6).round(2).tolist(), "MHz:", np.abs(cru_transfer(p180, at).error).round(4).tolist())

blue, orange, green, ink, muted = "#2a78d6", "#eb6834", "#1baf7a", "#3d3d3d", "#8c8c8c"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.8))
ax1.semilogx(f / 1e6, 20 * np.log10(np.abs(h_design)), color=blue, lw=2, label="design CDR: H")
ax1.semilogx(f / 1e6, 20 * np.log10(np.abs(1 - h_design)), color=blue, lw=2, ls="--", label="design CDR: 1 - H")
ax1.semilogx(f / 1e6, 20 * np.log10(np.abs(ref.jitter)), color=orange, lw=2, label="reference CRU, 4 MHz: H")
ax1.semilogx(f / 1e6, 20 * np.log10(np.abs(ref.error)), color=orange, lw=2, ls="--", label="reference CRU: 1 - H")
ax1.axhline(-3.0, color=muted, lw=0.8)
ax1.set_ylim(-40, 6)
ax1.set_xlabel("Jitter frequency (MHz)")
ax1.set_ylabel("Transfer (dB)")
ax1.legend(fontsize=7, loc="lower left")
ax1.grid(True, which="major", color="#e6e6e6", lw=0.6)

ff = np.geomspace(m121.f_hz[0], top, 300)
ax2.loglog(ff / 1e6, m121.amplitude_ui(ff), color=ink, lw=2, label="Table 121-12: Clause 121")
fm = np.geomspace(m180.f_hz[0], top, 9)
ax2.loglog(fm / 1e6, m180.amplitude_ui(fm), "o", color=ink, mfc="white", ms=8, label="Clause 180 (the same table)")
fg = np.geomspace(m182.f_hz[0], top, 300)
ax2.loglog(fg / 1e6, m182.amplitude_ui(fg), color=green, lw=1.5, ls="--", label="Table 182-17: Clauses 182, 183")
c162, c179 = standard_jtol_mask("802.3ck-2022-162"), standard_jtol_mask("P802.3dj-D3.3-179")
print("Table 162-17 cases:", c162.labels, [f / 1e6 for f in c162.f_hz], "MHz", c162.case_ui, "UI pp")
print("Table 179-16 cases:", c179.labels, [f / 1e6 for f in c179.f_hz], "MHz", c179.case_ui, "UI pp")
ax2.loglog(np.asarray(c179.f_hz) / 1e6, c179.case_ui, "s", color=muted, ms=9, mfc="none", label="Table 179-16 cases: 178, 179")
ax2.loglog(np.asarray(c162.f_hz) / 1e6, c162.case_ui, "x", color=ink, ms=7, label="Table 162-17 cases: 162, 163")
ax2.loglog(f / 1e6, tol_design, color=blue, lw=2, label="design CDR: margin / |1 - H|")
ax2.loglog(f / 1e6, tol_ref, color=orange, lw=2, ls=":", label="reference CRU: margin / |1 - H|")
ax2.set_ylim(0.02, 200)
ax2.set_xlabel("Sinusoidal jitter frequency (MHz)")
ax2.set_ylabel("SJ amplitude (UI pp)")
ax2.legend(fontsize=7, loc="upper right")
ax2.grid(True, which="major", color="#e6e6e6", lw=0.6)
fig.tight_layout()
plt.show()
