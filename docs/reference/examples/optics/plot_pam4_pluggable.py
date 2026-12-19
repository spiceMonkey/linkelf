"""
The 100G PAM4 pluggable: its transmitter by TDECQ and the link end to end
=========================================================================

The 100G PAM4 pluggable reference design (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`): PAM4 at
53.125 GBd from a host SerDes (its Tx FFE, a 6-bit DAC and IEEE 802.3ck's transmitter jitter) through its package, board and connector
to a module's linear driver (a fourth-order Bessel-Thomson at 45 GHz, 2 % THD at full swing), a bond wire and a short package to an EML
calibrated to the literature (a threshold-cubic curve biased at its inflection, -1.45 V, its chirp following the bias), 2 km of fiber,
the module's photodiode and TIA (its circuit referred to its pin, its noise the circuit's own calibrated to the design's nominal,
30 pA/rtHz averaged with its quoted source), and the host's channel, AC
coupling, CTLE, a sampler on a clock of 0.01 UI RMS of jitter, a 5-bit ADC, a receiver FFE of three pre-cursor and ten post-cursor
taps and a slicer with a DFE of two taps. Every value carries its source and status in
the profile.

The transmitter's settings come from the link: the host's five-tap Tx FFE zero-forced at the driver's output (Table 163-11's ranges),
the driver's gain for 0.6 Vpp at the junction, and a level table solved through the driver's compression and the EML's curve together.
The transmitter is judged by TDECQ through the 100GBASE-DR reference receiver; the link end to end by the figures optical engineers
read: its bit error ratio against the target of 2.4e-4, the received OMA (outer) and average power at the photodiode, the receiver's
sensitivity and the power margin. The EML's curve, the driver's compression and the photodiode's square law are not linear, so the
link runs in the time-domain engine (the statistical engine refuses it), and every figure is counted:
:func:`~linkelf.system.link_analysis.optical_sensitivity` runs the profile's search of the host's receiver (each CTLE setting's FFE
solved by minimum mean-square error for the link's small-signal pulse and the noise at the sampler, then every setting counted on the
same symbols and noise at one stressed point, the fewest errors kept), counts the design point, and finds the extra optical loss at
which the count reads the target. Beside them, the COM-style margin (the slicer's, at 1e-4), read from the count's own samples at the
slicer. To build in about a minute and a half the example counts three of the CTLE's settings about where the full search lands
(5.29 to 7.20 dB of peaking, g_DC -7 to -9 dB).

:func:`~linkelf.system.build.build_link` builds both from the profile: the transmitter alone to the EML's light
(``part="transmitter"``, on the profile's TDECQ grid) and the link end to end (``part="link"``, the default), its corner and its
variants (``tx_jitter``, ``laser_noise``) as keywords; :func:`~linkelf.system.build.build_options` lists them.

Left: the EML's curve and its alpha(V), with its bias. Right: each level's histogram at the slicer's input from a time-domain run at
the settings found, with the thresholds.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.types import Stimulus
from linkelf.engines.statistical import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.pam4_pluggable import eml_alpha_curve, eml_curve, pam4_pluggable_profile
from linkelf.system import build_link, configure, optical_sensitivity, run_tdecq
from linkelf.system.config import at_settings
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = pam4_pluggable_profile()
tx = build_link(profile, part="transmitter")                  # the transmitter to the EML's light, its settings solved by the builder
print("Tx FFE c(-3)..c(1):", np.round(tx.blocks["tx"].ffe_taps, 3).tolist(), f"driver gain {tx.blocks['driver'].gain:.3f}")
print("level table:", np.round(tx.blocks["tx"].levels, 4).tolist(), f"EML bias {tx.blocks['eml'].bias_v:.2f} V")

# %%
# The transmitter by TDECQ, through the 100GBASE-DR reference receiver on the profile's TDECQ grid of 64 samples per UI.
tdecq = run_tdecq(tx, "802.3-2022-140-100GBASE-DR")
q = tdecq.values["tdecq"].quantities
print(f"TDECQ {q['tdecq_db']:.2f} dB, outer OMA {q['oma_outer_dbm']:.2f} dBm, extinction {q['extinction_ratio_db']:.2f} dB, "
      f"average {q['average_power_dbm']:.2f} dBm ({'pass' if tdecq.values['tdecq'].passed else 'fail'})")

# %%
# The link end to end, in the time domain: the host's receiver searched by counts (three of the CTLE's settings, by a design profile's
# limits on its DC gain), the design point counted, and the receiver's sensitivity counted at the target.
narrow = profile.apply(design_profile("three CTLE settings", limits={"g_DC": (-9.0, -7.0)}))
conf = configure(build_link(narrow), narrow)
try:
    StatisticalEngine().run(conf)
except NotImplementedError as refused:
    print("statistical engine:", str(refused)[:150], "...")
run = optical_sensitivity(conf)                                    # the time domain by default: search, count, sensitivity
v, w, s = run.values, run.values["power"], run.values["sensitivity"]
print(f"design point: {v['statement']} ({run.verdict} at {run.target:g})")
print(f"received OMA {w['rx_oma_dbm']:+.2f} dBm, average {w['rx_avg_dbm']:+.2f} dBm (launch {w['launch_oma_dbm']:+.2f} dBm OMA less "
      f"{w['loss_db']:.1f} dB); sensitivity {s['rx_oma_at_target_dbm']:.2f} dBm OMA, power margin {s['power_margin_db']:.2f} dB "
      f"({s['power_margin_interval_db'][0]:.2f} to {s['power_margin_interval_db'][1]:.2f} dB, counted)")
ctle = conf.link.blocks["ctle"].with_setting(dc_gain_db=run.search["ctle_db"])             # the setting found: its peaking, g_DC beside
print(f"CTLE {ctle.peaking_db:.2f} dB of peaking (g_DC {run.search['ctle_db']:g} dB); COM-style margin (the slicer's, at 1e-4, from the "
      f"samples) {v['margin_db']:.2f} dB")
print("the search's counts:", [(r["ctle_db"], r["errors"]) for r in run.search["candidates"]], f"in {run.search['candidates'][0]['n_bits']:,} "
      f"bits at {run.search['stressed']['loss_db']:.2f} dB of extra loss")
print("Rx FFE (cursor tap 3):", np.round(run.settings["ffe.taps"], 3).tolist())
print(f"DAC {conf.link.blocks['tx'].dac.n_bits:g} bits over +-{conf.link.blocks['tx'].dac.full_scale_v:.3f} V; ADC "
      f"{conf.link.blocks['adc'].n_bits:g} bits over +-{run.settings['adc.full_scale_v'] * 1e3:.0f} mV; sampler jitter "
      f"{conf.link.blocks['sampler'].jitter_rj_ui:g} UI RMS")

# %%
# The slicer's input at the settings found: a time-domain run of random symbols, each sample with the symbol sent (the run's
# ``delay_ui`` aligns them).
at = at_settings(conf, {k: x for k, x in run.settings.items() if not str(k).startswith("_")})
settle = 30_000
# The design's receiver has no clock recovery: this run, made directly, raises an UntrackedJitterWarning and counts all the jitter.
r = TimeDomainEngine().run(at, Stimulus("random"), settle + 300_000, seed=2, skip_ui=settle, record=("dfe",))
x0, x = r.values["outputs"]["dfe"]
k = int(x0) + np.arange(len(x)) - int(r.values["delay_ui"])
keep = (k >= settle) & (k < len(r.values["symbols"]))
x, sent = np.asarray(x)[keep], np.asarray(r.values["symbols"])[k[keep]]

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
    edges = np.linspace(np.min(x), np.max(x), 161)
    for j in range(4):
        h, _ = np.histogram(x[sent == j], bins=edges)
        c = 0.5 * (edges[1:] + edges[:-1])
        bx.semilogy(c[h > 0] * 1e3, (h / x.size / np.diff(edges))[h > 0], color=PALETTE[j], lw=1.3, label=f"level {j}")
    for th in v["margin"]["thresholds_v"]:
        bx.axvline(float(th) * 1e3, color=REFERENCE_COLOR, lw=0.8, ls=":")
    bx.set(xlabel="slicer input (mV)", ylabel="density (1/V)", title="each level at the slicer, time domain")
    bx.legend(fontsize=7)
    fig.tight_layout()
    plt.show()
