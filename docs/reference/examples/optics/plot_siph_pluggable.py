"""
The 200G PAM4 silicon-photonics pluggable: its modulator, its transmitter by TDECQ and the link end to end
==========================================================================================================

The 200G PAM4 silicon-photonics pluggable reference design (:func:`~linkelf.profiles.siph_pluggable.siph_pluggable_profile`), one lane
of an 800GBASE-DR4 module: PAM4 at 106.25 GBd from the module's DSP (its Tx FFE, DAC and jitter) through its package, the module's
board trace and a flip-chip bump to a silicon Mach-Zehnder modulator driven directly at 1.8 Vppd, 90 ohm differential from end to end.
The modulator is a series push-pull pair of depletion phase shifters on a travelling-wave electrode that the junctions load
(:class:`~linkelf.blocks.DepletionMachZehnder`): 2.75 mm, V_pi 5.45 V. A 100 mW laser is shared by the module's four lanes; 500 m of
fiber; the module's photodiode and TIA, then its DSP's receiver: AC coupling, a CTLE, a sampler on a jittered clock, an ADC, a
receiver FFE and a DFE. Every value carries its source and status in the profile.

The transmitter is judged by TDECQ through IEEE P802.3dj's reference receiver for 800GBASE-DR4 with its limits; the link end to end by
its bit error ratio against the target, 2.281e-4, the received OMA, the receiver's sensitivity and the power margin. The modulator's
curve and the photodiode's square law are not linear, so the link runs in the time-domain engine (the statistical engine refuses it)
and every figure is counted (:func:`~linkelf.system.link_analysis.optical_sensitivity`: the receiver searched by counts at a stressed
point, the design point counted, the sensitivity counted at the target). To build in about two minutes the example counts three of
the CTLE's settings about where the full search lands.

Left: the modulator's static curve, the light's transmission against the drive, with the junctions' voltages it sets; the levels
the transmitter's table puts on it. Right: each level's histogram at the slicer's input from a time-domain run at the settings found, with the thresholds.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.types import Stimulus
from linkelf.engines.statistical import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.siph_pluggable import siph_pluggable_profile
from linkelf.system import build_link, configure, optical_sensitivity, run_tdecq
from linkelf.system.config import at_settings
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = siph_pluggable_profile()
#: three of the CTLE's settings about where the full search lands
GDC_LIMITS = (-6.0, -4.0)
tx = build_link(profile, part="transmitter")                  # the transmitter to the module's fiber, its settings solved by the builder
mzm = tx.blocks["mzm"]
print(f"modulator {mzm.length_m * 1e3:.2f} mm, V_pi {mzm.v_pi_v:.2f} V, on-chip loss {mzm.on_chip_loss_db:.2f} dB at the bias")
print("Tx FFE c(-2)..c(6):", np.round(tx.blocks["tx"].ffe_taps, 3).tolist())
print("level table:", np.round(tx.blocks["tx"].levels, 4).tolist())

# %%
# The transmitter by TDECQ, through the 800GBASE-DR4 reference receiver on the profile's TDECQ grid of 64 samples per UI,
# with the clause's limits.
tdecq = run_tdecq(tx, "P802.3dj-D3.3-180-DR2-DR4-DR8")
report = tdecq.values["tdecq"]
q = report.quantities
print(f"TDECQ {q['tdecq_db']:.2f} dB, outer OMA {q['oma_outer_dbm']:.2f} dBm, extinction {q['extinction_ratio_db']:.2f} dB, "
      f"average {q['average_power_dbm']:.2f} dBm ({'pass' if report.passed else 'fail'})")

# %%
# The link end to end, in the time domain: the receiver searched by counts (three of the CTLE's settings, by a design profile's limits
# on its DC gain), the design point counted, and the receiver's sensitivity counted at the target.
narrow = profile.apply(design_profile("three CTLE settings", limits={"g_DC": GDC_LIMITS}))
conf = configure(build_link(narrow), narrow)
try:
    StatisticalEngine().run(conf)
except NotImplementedError as refused:
    print("statistical engine:", str(refused)[:150], "...")
run = optical_sensitivity(conf)
v, w, s = run.values, run.values["power"], run.values["sensitivity"]
print(f"design point: {v['statement']} ({run.verdict} at {run.target:g})")
print(f"received OMA {w['rx_oma_dbm']:+.2f} dBm, average {w['rx_avg_dbm']:+.2f} dBm (launch {w['launch_oma_dbm']:+.2f} dBm OMA less "
      f"{w['loss_db']:.2f} dB); sensitivity {s['rx_oma_at_target_dbm']:.2f} dBm OMA, power margin {s['power_margin_db']:.2f} dB "
      f"({s['power_margin_interval_db'][0]:.2f} to {s['power_margin_interval_db'][1]:.2f} dB, counted)")
ctle = conf.link.blocks["ctle"].with_setting(dc_gain_db=run.search["ctle_db"])
print(f"CTLE {ctle.peaking_db:.2f} dB of peaking (g_DC {run.search['ctle_db']:g} dB); COM-style margin (the slicer's, at 1e-4, from the "
      f"samples) {v['margin_db']:.2f} dB")
print("Rx FFE:", np.round(run.settings["ffe.taps"], 3).tolist(), "DFE:", np.round(run.settings["dfe.taps"], 3).tolist())

# %%
# The slicer's input at the settings found: a time-domain run of random symbols, each sample with the symbol sent.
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
    drive = np.linspace(-0.5 * mzm.v_pi_v, 0.5 * mzm.v_pi_v, 401)
    t = np.abs(mzm.transmission(drive)) ** 2
    ax.plot(drive, t, color=PALETTE[0], lw=1.5, label="|t|^2")
    swing = 0.5 * profile.value("driver_swing_vppd")
    ax.axvspan(-swing, swing, color=PALETTE[2], alpha=0.12, label=f"+-{swing:.2f} V, the drive")
    va, vb = mzm.junction_voltages(drive)
    ax2 = ax.twinx()
    ax2.plot(drive, va, color=PALETTE[3], lw=1.0, ls="--", label="junction a")
    ax2.plot(drive, vb, color=PALETTE[4], lw=1.0, ls="--", label="junction b")
    ax2.set_ylabel("reverse bias (V)")
    ax.set(xlabel="differential drive (V)", ylabel="power transmission", title="the modulator's curve at quadrature")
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
