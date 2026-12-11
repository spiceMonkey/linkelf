"""
The NRZ reference link, end to end in both engines
==================================================

The user guide's NRZ workflow (:doc:`/guide/nrz_link`). The reference link of
:func:`~linkelf.profiles.nrz_reference.nrz_reference_profile` (25.78125 Gb/s NRZ, IEEE Std 802.3-2022 Table 93-8's reference values, a CTLE,
a 14-tap DFE and a bang-bang clock recovery) on its synthetic backplane, 26.5 dB at f_b / 2, judged against its target bit error ratio
of 1e-12. :func:`~linkelf.system.build.build_link` builds the link the profile describes, and :func:`~linkelf.system.run.run_system`
runs it by the profile's own search: the Tx FFE and the CTLE as Annex 93A's search does, the DFE set from the pulse and the loop at its
lock; it reports in each engine the statistical engine's bit error ratio, eye and bathtub at the
target, the time domain's count of a closed-loop run with what it proves.

To build in well under a minute the example narrows the search to the CTLE's three most peaking settings (8.17 to 10.13 dB of
peaking, g_DC -10 to -12 dB), where the full search lands on this channel (the full search walks 2,015 settings, about a minute), and counts 300,000 bits; a run of 10 million bits takes some
two and a half minutes and, with no error counted, brings the interval's upper end from 1.8e-5 to about 5e-7, still far above the
target.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.nrz_reference import nrz_reference_profile
from linkelf.engines.base import NoSearch
from linkelf.system import build_link, configure, run_system

profile = nrz_reference_profile()
narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-12.0, -10.0)}))
conf = configure(build_link(narrow), narrow)

# %%
# The search, the loop at its lock, and the statistical report; then the time domain at the settings found.
stat = run_system(conf, StatisticalEngine())                                         # the profile's search, then its report
td = run_system(conf, TimeDomainEngine(), optimizer=NoSearch(stat.settings), n_symbols=300_000)

# %%
# What each engine says against the target.
s, v, t = stat.search, stat.values, td.values
ctle = conf.link.blocks["ctle"].with_setting(dc_gain_db=s["ctle_db"])              # the setting found: its peaking, g_DC beside
print(f"search: {s['candidates']} settings walked; CTLE {ctle.peaking_db:.2f} dB of peaking (g_DC {s['ctle_db']:.0f} dB), Tx FFE "
      f"{tuple(round(c, 2) for c in s['tx_ffe'])}")
print(f"statistical: BER {v['ber']:.2e} at the sampling instant, slicer margin {v['margin_db']:.2f} dB at DER_0 {stat.target:g}; eye "
      f"{v['eye']['height_v'] * 1e3:.1f} mV by {v['eye']['width_ui']:.3f} UI at the target; loop lock {v['clock'].lock_ui:+.4f} UI, "
      f"random jitter {v['clock'].random_ui:.4f} UI RMS; verdict {stat.verdict}")
print(f"time domain: {t['bit_errors']} errors in {t['n_bits']} bits, 99 % interval {t['interval'][0]:.1e} to {t['interval'][1]:.1e}; "
      f"verdict {td.verdict} (a pass at {td.target:g} needs {t['error_ratio'].n_needed:.2g} bits with no error); "
      f"sampling instant at {t['lock_ui']:+.4f} UI, wander {t['wander_ui']:.4f} UI RMS")

# %%
# The statistical eye's contour at the target and the bathtub across the UI; the loop's phase over the run (it follows the clock's
# 100 ppm offset); the bit error ratios against the target.
eye = v["eye"]
fig, ax = plt.subplots(2, 2, figsize=(8.0, 5.6))
ax[0, 0].plot(eye["offsets_ui"], eye["contour_top_v"] * 1e3, color="#2a78d6", label="upper level's lower edge")
ax[0, 0].plot(eye["offsets_ui"], eye["contour_bottom_v"] * 1e3, color="#eb6834", label="lower level's upper edge")
ax[0, 0].set(xlabel="UI from the sampling instant", ylabel="mV", title=f"Eye contour at {stat.target:g}")
ax[0, 0].legend(fontsize=7, frameon=False)
ax[0, 1].semilogy(eye["offsets_ui"], np.maximum(eye["bathtub_ber"], 1e-30), color="#2a78d6")
ax[0, 1].axhline(stat.target, color="#9aa4b1", ls=":")
ax[0, 1].set(xlabel="UI from the sampling instant", ylabel="BER", title="Bathtub (statistical)", ylim=(1e-30, 1))
first, phase = t["phase_first_ui"], t["phase_ui"]
ax[1, 0].plot((first + np.arange(phase.size)) / 1e3, phase, color="#2a78d6", lw=0.8)
ax[1, 0].set(xlabel="kUI", ylabel="loop phase (UI)", title="Clock recovery (time domain)")
lo, hi = t["interval"]
ax[1, 1].semilogy([0], [max(v["ber"], 1e-30)], "o", color="#2a78d6")
if t["bit_errors"]:
    ax[1, 1].errorbar([1], [t["ber"]], yerr=[[t["ber"] - lo], [hi - t["ber"]]], fmt="o", color="#eb6834", capsize=3)
else:                                                       # no error counted: the interval's upper end, the ratio below it
    ax[1, 1].plot([1], [hi], "v", color="#eb6834")
ax[1, 1].axhline(stat.target, color="#9aa4b1", ls=":")
ax[1, 1].set(xticks=[0, 1], xticklabels=["statistical", "time domain (99 %)"], ylabel="BER", title="Against the target", xlim=(-0.5, 1.5))
fig.tight_layout()
plt.show()
