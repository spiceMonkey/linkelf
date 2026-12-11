"""
The 100G PAM4 pluggable: its transmitter by TDECQ and the link end to end
=========================================================================

The 100G PAM4 pluggable reference design (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`): PAM4 at
53.125 GBd from a host SerDes (its Tx FFE, a 6-bit DAC and IEEE 802.3ck's transmitter jitter) through its package, board and connector
to a module's linear driver (a fourth-order Bessel-Thomson at 45 GHz, 2 % THD at full swing), a bond wire and a short package to an EML
calibrated to the literature (a threshold-cubic curve biased at its inflection, -1.45 V, its chirp following the bias), 2 km of fiber,
the module's photodiode and TIA (its input noise the design's nominal, 30 pA/rtHz), and the host's channel, AC
coupling, CTLE, a sampler on a clock of 0.01 UI RMS of jitter, a 5-bit ADC, a receiver FFE of three pre-cursor and ten post-cursor
taps and a slicer with a DFE of two taps. Every value carries its source and status in
the profile.

The transmitter's settings come from the link: the host's five-tap Tx FFE zero-forced at the driver's output (Table 163-11's ranges),
the driver's gain for 0.6 Vpp at the junction, and a level table solved through the driver's compression and the EML's curve together.
The transmitter is judged by TDECQ through the 100GBASE-DR reference receiver; the link end to end by the figures optical engineers
read: its bit error ratio against the target of 2.4e-4 and the received OMA (outer) and average power at the
photodiode. The host's receiver is searched on the statistical engine's pattern path, its FFE solved at each CTLE setting by minimum
mean-square error for the link's small-signal pulse and the noise at the sampler, and the setting of the highest slicer margin
(at 1e-4) kept: each level's distance to its threshold over its tail's reach at 1e-4, the worst side, in dB,
the slicer margin at the detector error ratio, kept to compare receiver choices. To build in about a minute the example walks three of the CTLE's settings
(3.44 to 5.29 dB of peaking, g_DC -5 to -7 dB) and
runs both engines with the transmitter's jitter and the laser's RIN and phase noise off: on this link the pattern path takes them in
minutes a walk, where without them it takes seconds; and it does not search the receiver's sensitivity, five to seven walks more
(:func:`~linkelf.system.link_analysis.optical_sensitivity`). The package's own validation runs the full model in both engines.

:func:`~linkelf.system.build.build_link` builds both from the profile: the transmitter alone to the EML's light
(``part="transmitter"``, on the profile's TDECQ grid) and the link end to end (``part="link"``, the default), its corner and its
variants (``tx_jitter``, ``laser_noise``) as keywords; :func:`~linkelf.system.build.build_options` lists them.

Left: the EML's curve and its alpha(V), with its bias. Right: each level's PDF at the decision from the pattern path, with the
thresholds.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.engines.base import NoSearch
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.pam4_pluggable import eml_alpha_curve, eml_curve, pam4_pluggable_profile
from linkelf.system import build_link, configure, run_system, run_tdecq
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = pam4_pluggable_profile()
tx = build_link(profile, part="transmitter")                  # the transmitter to the EML's light, its settings solved by the builder
print("Tx FFE c(-3)..c(1):", np.round(tx.blocks["tx"].ffe_taps, 3).tolist(), f"driver gain {tx.blocks['driver'].gain:.3f}")
print("level table:", np.round(tx.blocks["tx"].levels, 4).tolist(), f"EML bias {tx.blocks['eml'].bias_v:.2f} V")

# %%
# The transmitter by TDECQ, through the 100GBASE-DR reference receiver at 32 samples per UI.
tdecq = run_tdecq(tx, "802.3-2022-140-100GBASE-DR")
q = tdecq.values["tdecq"].quantities
print(f"TDECQ {q['tdecq_db']:.2f} dB, outer OMA {q['oma_outer_dbm']:.2f} dBm, extinction {q['extinction_ratio_db']:.2f} dB, "
      f"average {q['average_power_dbm']:.2f} dBm ({'pass' if tdecq.values['tdecq'].passed else 'fail'})")

# %%
# The link end to end, the transmitter's jitter and the laser's noise off: the host's receiver searched on the pattern path (three of
# the CTLE's settings, by a design profile's limits on its DC gain), then the time domain at the settings found.
narrow = profile.apply(design_profile("three CTLE settings", limits={"g_DC": (-7.0, -5.0)}))
conf = configure(build_link(narrow, tx_jitter=False, laser_noise=False), narrow)
stat = run_system(conf, StatisticalEngine())                                       # the profile's receiver search, then its report
v = stat.values
w = v["power"]
print(f"bit error ratio {v['ber']:.3g} ({stat.verdict} at {stat.target:g}); received OMA {w['rx_oma_dbm']:+.2f} dBm, average "
      f"{w['rx_avg_dbm']:+.2f} dBm (launch {w['launch_oma_dbm']:+.2f} dBm OMA less {w['loss_db']:.1f} dB of fiber)")
ctle = conf.link.blocks["ctle"].with_setting(dc_gain_db=stat.search["ctle_db"])            # the setting found: its peaking, g_DC beside
print(f"CTLE {ctle.peaking_db:.2f} dB of peaking (g_DC {stat.search['ctle_db']:g} dB); slicer margin (at 1e-4) "
      f"{float(np.min(v['margin_db'])):.2f} dB")
print("Rx FFE (cursor tap 3):", np.round(stat.settings["ffe.taps"], 3).tolist())
print(f"DAC {conf.link.blocks['tx'].dac.n_bits:g} bits over +-{conf.link.blocks['tx'].dac.full_scale_v:.3f} V; ADC "
      f"{conf.link.blocks['adc'].n_bits:g} bits over +-{stat.settings['adc.full_scale_v'] * 1e3:.0f} mV; sampler jitter "
      f"{conf.link.blocks['sampler'].jitter_rj_ui:g} UI RMS")
td = run_system(conf, TimeDomainEngine(), optimizer=NoSearch(stat.settings), n_symbols=300_000)
lo, hi = td.values["interval"]
print(f"time domain: {td.values['bit_errors']} errors in {td.values['n_bits']} bits, 99 % interval [{lo:.2g}, {hi:.2g}]")

with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0))
    vt, t = eml_curve(profile)
    ax.plot(vt, t, color=PALETTE[0], lw=1.5, label="T(V)")
    bias = tx.blocks["eml"].bias_v
    ax.plot([bias], [np.interp(bias, vt, t)], "o", color=PALETTE[1], ms=5, label=f"bias {bias:.2f} V")
    ax.set(xlabel="junction voltage (V)", ylabel="power transmission", title="the EML's curve at its bias")
    ax2 = ax.twinx()
    va, a = eml_alpha_curve(profile)
    ax2.plot(va, a, color=PALETTE[3], lw=1.0, ls="--", label="alpha(V)")
    ax2.set_ylabel("chirp factor alpha")
    ax.legend(loc="upper left", fontsize=7)
    ax2.legend(loc="lower right", fontsize=7)
    for j, pdf in enumerate(v["level_pdfs"]):
        dens = pdf.y / pdf.y.sum() / pdf.bin_v
        keep = dens > 1e-12 * dens.max()
        bx.semilogy(pdf.x_v[keep] * 1e3, dens[keep], color=PALETTE[j], lw=1.3, label=f"level {j}")
    for th in v["thresholds_v"]:
        bx.axvline(float(th) * 1e3, color=REFERENCE_COLOR, lw=0.8, ls=":")
    bx.set(xlabel="slicer input (mV)", ylabel="density (1/V)", title="each level at the decision, pattern path")
    bx.legend(fontsize=7)
    fig.tight_layout()
    plt.show()
