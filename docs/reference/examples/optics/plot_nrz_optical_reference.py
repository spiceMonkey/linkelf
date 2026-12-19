"""
The optical NRZ reference link at 64 GBd, in the time domain
============================================================

The optical NRZ reference design (:func:`~linkelf.profiles.nrz_reference.nrz_optical_reference_profile`): NRZ
at 64 GBd from an EML at 1310 nm (5 dB extinction, +2 dBm OMA, a chirp factor of 1) over 10 km of single-mode fiber at its worst-case
dispersion for that chirp, a 50 GHz photodiode and a 45 GHz TIA, AC coupling, then the electrical NRZ reference link's receiver: the
CTLE of IEEE 802.3 Equation (93A-22) with its poles at this rate, a 14-tap DFE and a bang-bang clock recovery. Every optical value is
the design's own, and its transmitter's jitter moves the driver's edges; it is judged against a bit error ratio of 1e-12 only.

The EML's curve and the photodiode's square law are not linear, so the link runs in the time-domain engine (the statistical engine
refuses it, naming those blocks). :func:`~linkelf.system.build.build_link` builds the link its profile describes, and
:func:`~linkelf.system.link_analysis.optical_sensitivity` runs it (:func:`~linkelf.system.run.run_system`: the profile's search of the
CTLE by counted errors at a stressed point, the DFE fitted to a noiseless time-domain pass, the loop set at the lock of its measured
S-curve), counts the design point with the loop closed, and reads the target, which no count reaches, by extrapolation: the received
power at which the count reads 1e-3, 3e-4 and 1e-4, and the straight line of the Q factor against the received power through those
counted points, extended to 1e-12. To build in about two minutes the example narrows the search to the setting the full search keeps
(no peaking, g_DC 0 dB), which then holds no ranking: the full search counts all 13.

Left: the three counted points with their 99 % intervals, as Q against the received power, and the line through them extended to the
target's Q (an extrapolation); the margin's interval is the line's from those counts, the line's own bend at high power not in it. Right: the same as bit error ratios against the received average power, with the design point's count.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr, ndtri

from linkelf.engines.statistical import StatisticalEngine
from linkelf.profiles.design import design_profile
from linkelf.profiles.nrz_reference import nrz_optical_reference_profile
from linkelf.system import build_link, configure, optical_sensitivity
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = nrz_optical_reference_profile()
narrow = profile.apply(design_profile("narrow search", limits={"g_DC": (0.0, 0.0)}))
conf = configure(build_link(narrow), narrow)
try:
    StatisticalEngine().run(conf)
except NotImplementedError as refused:
    print("statistical engine:", str(refused)[:150], "...")

run = optical_sensitivity(conf)                     # the time domain by default
v = run.values
s = v["sensitivity"]
e = v["extrapolation"]
print(f"CTLE g_DC {run.search['ctle_db']:g} dB; design point: {v['statement']}")
print(f"loop: lock {v['lock_ui']:+.4f} UI, wander {v['wander_ui']:.4f} UI RMS; COM-style margin (the slicer's, at 1e-4, from the "
      f"samples) {v['margin_db']:.2f} dB")
lo, hi = s["power_margin_interval_db"]
print(f"{e['method']}: the target at {s['rx_power_at_target_dbm']:.2f} dBm received (OMA {s['rx_oma_at_target_dbm']:.2f} dBm), "
      f"a power margin of {s['power_margin_db']:.2f} dB ({lo:.2f} to {hi:.2f} dB from the counts; {run.verdict})")

with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0))
    avg = v["power"]["rx_avg_dbm"]
    pts = np.array([(x, k, n) for x, k, n, _ in e["points"]], dtype=float)
    p_dbm = avg + pts[:, 0]
    ber = pts[:, 1] / pts[:, 2]
    lo, hi = np.array([interval for *_, interval in e["points"]]).T              # each count's own 99 % interval
    q = -ndtri(ber)
    line = e["line"]
    x = np.linspace(pts[:, 0].min() - 0.5, max(0.5, line["x_db"] + 0.5), 200)
    q_line = line["slope_per_unit_power"] * 10 ** (x / 10) + line["intercept"]
    ax.errorbar(p_dbm, q, yerr=[q - (-ndtri(hi)), (-ndtri(lo)) - q], fmt="o", color=PALETTE[0], ms=5, capsize=3,
                label="counted (99 %)")
    ax.plot(avg + x, q_line, color=PALETTE[1], lw=1.2, ls="--", label="extrapolation")
    ax.axhline(-ndtri(run.target), color=REFERENCE_COLOR, lw=0.8, ls=":")
    ax.axvline(s["rx_power_at_target_dbm"], color=PALETTE[1], lw=0.8, ls=":")
    ax.set(xlabel="received average power (dBm)", ylabel="Q factor", title="Q against the received power")
    ax.legend(fontsize=7)
    bx.errorbar(p_dbm, ber, yerr=[ber - lo, hi - ber], fmt="o", color=PALETTE[0], ms=5, capsize=3, label="counted (99 %)")
    bx.semilogy(avg + x, ndtr(-q_line), color=PALETTE[1], lw=1.2, ls="--", label="extrapolation")
    bx.errorbar([avg], [max(v["interval"][1], 1e-12)], yerr=[[0.0], [0.0]], uplims=True, fmt="v", color=PALETTE[2], ms=6,
                label=f"design point: {v['bit_errors']} errors in {v['n_bits']:,} bits")
    bx.axhline(run.target, color=REFERENCE_COLOR, lw=0.8, ls=":")
    bx.set(xlabel="received average power (dBm)", ylabel="bit error ratio", title="counted points and the line to the target",
           ylim=(1e-14, 1e-2))
    bx.legend(fontsize=7)
    fig.tight_layout()
    plt.show()
