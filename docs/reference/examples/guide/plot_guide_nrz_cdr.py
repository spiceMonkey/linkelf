"""
The NRZ reference link's clock recovery: jitter transfer and jitter tolerance
=============================================================================

The user guide's NRZ workflow (:doc:`/guide/nrz_link`), its clock recovery characterized: the reference link of
:func:`~linkelf.profiles.nrz_reference.nrz_reference_profile` on its synthetic backplane (25.78125 Gb/s NRZ, a CTLE, a 14-tap DFE and
a second-order bang-bang loop of 10 MHz), at the settings :func:`~linkelf.system.run.run_system` finds by the profile's search.

- The jitter transfer (:func:`~linkelf.system.link_analysis.link_jitter_transfer`): the walk's, the sampled loop at its detector's
  gain at the operating point, and the time domain's, a sinusoid of 0.02 UI on the transmitter read back in the sampling instants
  (short runs here; the package's own validation runs six seeds of at least 160 periods at three amplitudes).
- The jitter tolerance (:func:`~linkelf.system.link_analysis.link_jitter_tolerance`) against the illustrative mask the profile holds
  (:func:`~linkelf.profiles.nrz_reference.nrz_jtol_mask`, its corner at f_b / 1667; not a standard's, no clause sets one for this link):
  the walk's amplitude at which its bit error ratio reaches 1e-4, at the mask's corner, beside the linear estimate from the walk's
  transfer (margin over :math:`|1 - H|`, :func:`~linkelf.core.analysis.jtol.jtol_linear`). A margin below 0 dB against the mask would be a
  result, not a failure.

The example narrows the search to the CTLE's three most peaking settings, as the NRZ link's example does, and takes about a minute;
the package's own validation runs the time domain's tolerance at seven frequencies on both links, against which the walk's lies
within 10 %.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.jtol import jtol_linear
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.nrz_reference import nrz_jtol_mask, nrz_reference_profile
from linkelf.system import build_link, configure, link_jitter_tolerance, link_jitter_transfer, run_system

profile = nrz_reference_profile()
narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-12.0, -10.0)}))
conf = configure(build_link(narrow), narrow)
settings = run_system(conf, StatisticalEngine()).settings                              # the profile's search

# %%
# The jitter transfer: the walk's at eleven frequencies from a tenth of the loop's bandwidth to ten times it, the time domain's at
# three of them.
f = np.geomspace(1e6, 1e8, 11)
walk_h = link_jitter_transfer(conf, StatisticalEngine(), settings=settings, f_hz=f)
td_h = link_jitter_transfer(conf, TimeDomainEngine(), settings=settings, f_hz=f[::5], amplitude_ui=0.02, seeds=(1,), n_symbols=120_000,
                            periods=16)
print(f"walk: -3 dB at {walk_h.bandwidth_hz / 1e6:.2f} MHz, peaking {walk_h.peaking_db:.2f} dB, detector gain {walk_h.gain:.3f} per UI")
print("time domain |H|: " + ", ".join(f"{x:.3f}" for x in np.abs(td_h.h)) + "; walk: " + ", ".join(f"{x:.3f}" for x in np.abs(walk_h.h[::5])))

# %%
# The jitter tolerance against the profile's illustrative mask: the walk at 1e-4 at the mask's corner (above it the mask and the walk's
# tolerance are flat), and the linear estimate from the walk's transfer through it.
mask = nrz_jtol_mask(narrow)
corner = mask.f_hz[-1]
jt = link_jitter_tolerance(conf, StatisticalEngine(), settings=settings, f_hz=[corner], target=1e-4, rtol=0.1)
for p, m in zip(jt.points, jt.margin_db):
    print(f"{p.f_hz / 1e6:.2f} MHz: the walk tolerates {p.tolerance:.3f} UI pp at 1e-4 ({m:+.1f} dB against the mask)")
margin = jt.tolerance[-1] * abs(1 - link_jitter_transfer(conf, StatisticalEngine(), settings=settings, f_hz=[corner]).h[0])
f_tol = np.geomspace(corner / 8, 8 * corner, 41)
linear = jtol_linear(link_jitter_transfer(conf, StatisticalEngine(), settings=settings, f_hz=f_tol).h, margin)

# %%
# The transfer of both engines, and the tolerance against the mask.
fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.6))
ax[0].semilogx(f / 1e6, 20 * np.log10(np.abs(walk_h.h)), color="#2a78d6", label="walk (linearized gain)")
ax[0].semilogx(td_h.f_hz / 1e6, 20 * np.log10(np.abs(td_h.h)), "o", color="#eb6834", label="time domain, 0.02 UI")
ax[0].axhline(-3, color="#9aa4b1", ls=":")
ax[0].set(xlabel="jitter frequency (MHz)", ylabel="|H| (dB)", title="Jitter transfer")
ax[0].legend(fontsize=7, frameon=False)
ax[1].loglog(f_tol / 1e6, mask.amplitude_ui(f_tol), color="#9aa4b1", ls="--", label="illustrative mask")
ax[1].loglog(f_tol / 1e6, linear, color="#2a78d6", lw=0.8, label="linear estimate")
ax[1].loglog(jt.f_hz / 1e6, jt.tolerance, "o", color="#2a78d6", label="walk, 1e-4")
ax[1].set(xlabel="jitter frequency (MHz)", ylabel="UI peak to peak", title="Jitter tolerance")
ax[1].legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()
