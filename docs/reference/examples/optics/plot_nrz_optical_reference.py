"""
The optical NRZ reference link at 64 GBd, in both engines
=========================================================

The optical NRZ reference design (:func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile`): NRZ
at 64 GBd from an EML at 1310 nm (5 dB extinction, +2 dBm OMA, a chirp factor of 1) over 10 km of single-mode fiber at its worst-case
dispersion for that chirp, a 50 GHz photodiode and a 45 GHz TIA, AC coupling, then the electrical NRZ reference link's receiver: the
CTLE of IEEE 802.3 Equation (93A-22) with its poles at this rate, a 14-tap DFE and a bang-bang clock recovery. Every optical value is
the design's own, and its transmitter's jitter moves the driver's edges; it is judged against a bit error ratio of
1e-12 only.

:func:`~linkelf.system.build.build_link` builds the link its profile describes, and
:func:`~linkelf.system.link_analysis.optical_sensitivity` runs it (:func:`~linkelf.system.run.run_system`: the profile's search of the
CTLE on the statistical engine's pattern path, the DFE fitted to a pattern pass, the loop set at its lock) and reports the bit error
ratio, the worst margin at the target, the loop, and the received power at which the link meets the target. To build near a minute the example narrows the search to three of the
CTLE's settings about where the full search lands (6.24 to 8.17 dB of peaking, g_DC -8 to -10 dB). The time domain then counts a closed-loop run at the settings found.

Left: each level's PDF at the decision from the pattern path at the design's operating point (a mixture over the symbol patterns,
each with its own shot noise, RIN and the TIA's noise), over the time domain's slicer input. Right: the pattern path's bit error ratio
against the received average power, from the search for the power at the target.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.engines.base import NoSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.nrz_reference import nrz_optical_reference_profile
from linkelf.system import build_link, configure, optical_sensitivity, run_system
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = nrz_optical_reference_profile()
narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (-10.0, -8.0)}))
conf = configure(build_link(narrow), narrow)
stat = optical_sensitivity(conf, StatisticalEngine())
v = stat.values
s = v["sensitivity"]
ctle = conf.link.blocks["ctle"].with_setting(dc_gain_db=stat.search["ctle_db"])      # the setting found: its peaking, g_DC beside
print(f"CTLE {ctle.peaking_db:.2f} dB of peaking (g_DC {stat.search['ctle_db']:g} dB); bit error ratio {v['ber']:.3g} "
      f"({stat.verdict} at {stat.target:g}), slicer margin {v['margin_db']:.2f} dB (the worst side)")
print(f"loop: lock {v['clock'].lock_ui:+.4f} UI, random jitter {v['clock'].jitter_ui[0]:.4f} UI RMS")
print(f"received {v['power']['rx_avg_dbm']:.2f} dBm (OMA {v['power']['rx_oma_dbm']:.2f} dBm); the target at "
      f"{s['rx_power_at_target_dbm']:.2f} dBm, a margin of {s['power_margin_db']:.2f} dB")

# %%
# The time domain at the settings found: a closed-loop run of PRBS31 after the loop and the AC coupling have settled.
td = run_system(conf, TimeDomainEngine(), optimizer=NoSearch(stat.settings), n_symbols=300_000)
t = td.values
print(f"time domain: {t['bit_errors']} errors in {t['n_bits']} bits ({td.verdict}), lock {t['lock_ui']:+.4f} UI, "
      f"wander {t['wander_ui']:.4f} UI RMS")

with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0))
    for j, q in enumerate(v["patterns"].pdfs):
        dens = q.y / q.y.sum() / q.bin_v
        keep = dens > 1e-9 * dens.max()
        ax.semilogy(q.x_v[keep] * 1e3, dens[keep], color=PALETTE[j], lw=1.4, label=f"level {j}, pattern path")
        x = t["eye"]["low_v" if j == 0 else "high_v"]
        h, e = np.histogram(x, bins=80)
        c = (e[:-1] + e[1:]) / 2
        ax.semilogy(c[h > 0] * 1e3, (h / h.sum() / (e[1] - e[0]))[h > 0], ".", color=PALETTE[j], ms=3)
    ax.axvline(float(v["thresholds_v"][0]) * 1e3, color=REFERENCE_COLOR, lw=0.8, ls=":")
    ax.set(xlabel="slicer input (mV)", ylabel="density (1/V)", title="each level: patterns (lines), time domain (dots)",
           ylim=(1e-6, None))
    ax.legend(fontsize=7)
    tr = np.array(sorted(s["trials"]))
    p_dbm = v["power"]["rx_avg_dbm"] + tr[:, 0]
    bx.semilogy(p_dbm, np.maximum(tr[:, 1], 1e-60), "o-", color=PALETTE[0], lw=1.2, ms=4)
    bx.axhline(stat.target, color=REFERENCE_COLOR, lw=0.8, ls=":")
    bx.axvline(s["rx_power_at_target_dbm"], color=PALETTE[1], lw=1.0, ls="--",
               label=f"target at {s['rx_power_at_target_dbm']:.2f} dBm")
    bx.axvline(v["power"]["rx_avg_dbm"], color=PALETTE[2], lw=1.0, label=f"design {v['power']['rx_avg_dbm']:.2f} dBm")
    bx.set(xlabel="received average power (dBm)", ylabel="bit error ratio", title="the pattern path against the received power")
    bx.legend(fontsize=7)
    fig.tight_layout()
    plt.show()
