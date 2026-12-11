"""
TDECQ compliance of an EML transmitter, run by a standard profile
=================================================================

The same transmitter, a PAM4 driver into an externally modulated laser (:class:`~linkelf.blocks.optical.Eml`), is checked
against two TDECQ profiles (:mod:`linkelf.profiles.tdecq`): IEEE 802.3-2022 Clause 140, 100GBASE-DR at 53.125 GBd, and
P802.3dj D3.3 Clause 180, 200GBASE-DR1 at 106.25 GBd (an unapproved draft). :func:`~linkelf.system.tdecq.run_tdecq` builds
each capture's link from blocks: the transmitter, the compliance channel of the profile (the return loss at TP2 against the
transmitter's reflectance, the test fiber at the minimum and the maximum dispersion for the laser's wavelength, the mean DGD
at its bound), a photodetector and a flat O/E, and the fourth-order Bessel-Thomson reference receiver, then the trial
noise's adder, which the scoring solves. It runs one link per dispersion corner and one without the test fiber (TECQ, where
the outer OMA and the extinction ratio are read), for one period of SSPRQ after one period of settling, reads each capture
on the clock recovered at the profile's corner, and scores them with the profile's reference equalizer: ``min_tdecq`` for
the Clause 121 family, ``mmse_phase_scan`` for the Clause 180 family.

**The table** gives every quantity with its limit from the profile's transmit table, and the margin (positive: inside). A
dash is a quantity the clause sets no limit on. The OMA minimum of Clause 180 grows with the larger of TDECQ and TECQ.

**The eyes** are the worst corner's capture through its reference equalizer: the histogram family's two windows and three
thresholds (left), the MMSE family's two regions and thresholds at the sampling phase of its minimum, the feedback symbol
changing half a UI before it (right).

The transmitter's numbers are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Eml, Link, PamTransmitter
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.system.tdecq import run_tdecq
from linkelf.viz.eye import eye_density
from linkelf.viz.theme import PALETTE, style

M = 32
CURVE = ([-2.0, -1.5, -1.0, -0.5, 0.0], [0.04, 0.10, 0.25, 0.5, 0.8])     # the EML's power transmission T(V)
LEVELS = design_profile("pam4", values={"n_levels": 4})


def transmitter(baud):
    """A PAM4 driver of 0.5 V peak into an EML at 1311 nm, its electrode's pole at half the symbol rate."""
    tb = TimeBase(ui_s=1 / baud, samples_per_ui=M)
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                      Eml("eml", tb, curve=CURVE, chirp_alpha=0.6, bias_v=-1.0, bandwidth_hz=0.5 * baud, power_dbm=6.0, wavelength_nm=1311.0))


runs = {"100GBASE-DR (802.3-2022 Clause 140)": run_tdecq(transmitter(53.125e9), "802.3-2022-140-100GBASE-DR", tx_profiles=(LEVELS,), tecq=True),
        "200GBASE-DR1 (P802.3dj D3.3 Clause 180)": run_tdecq(transmitter(106.25e9), "P802.3dj-D3.3-180-DR1", tx_profiles=(LEVELS,))}

NAMES = (("tdecq_db", "TDECQ (dB)"), ("tdecq_less_ceq_db", "TDECQ - 10log10(Ceq) (dB)"), ("tecq_db", "TECQ (dB)"),
         ("tdecq_minus_tecq_db", "|TDECQ - TECQ| (dB)"), ("ceq", "Ceq"), ("oma_outer_dbm", "OMA outer (dBm)"),
         ("oma_minus_tdecq_dbm", "OMA outer - TDECQ (dBm)"), ("extinction_ratio_db", "Extinction ratio (dB)"),
         ("average_power_dbm", "Average power (dBm)"))
for title, run in runs.items():
    rep = run.values["tdecq"]
    print(f"\n{title}: {rep.verdict.upper()}; worst corner {rep.worst}, dispersion "
          + ", ".join(f"{k} {v:+.3f} ps/nm" for k, v in run.values["dispersion_ps_per_nm"].items()))
    print(f"  {'quantity':28s} {'value':>8s}   {'limit':>14s} {'margin':>8s}")
    for key, label in NAMES:
        checks = [c for c in rep.checks if c.quantity == key]
        value = rep.quantities[key]
        if not checks:
            print(f"  {label:28s} {value:8.3f}   {'-':>14s} {'':>8s}")
        for c in checks:
            print(f"  {label:28s} {value:8.3f}   {c.bound:>4s} {c.limit:9.3f} {c.margin:+8.3f}")
    print("  reference equalizer: " + rep.solver[1] + "".join(f", {k}={v}" for k, v in rep.solver[2]))


def draw(ax, c, r, width, title):
    """The equalized eye over two UI centred on the sampling instant, the thresholds (dashed) and the windows (solid)."""
    u, y = T.equalized_waveform(c, r.taps, r.main, float(r.dfe[0]) if r.dfe.size else 0.0, r.phase_ui)
    t = ((u + 1.0 + 0.5 / M) % 2.0) - 1.0 - 0.5 / M
    eye_density(ax, t, y * 1e3, bins=(2 * M, 220), range=((-1.0 - 0.5 / M, 1.0 - 0.5 / M), (y.min() * 1e3, y.max() * 1e3)),
                cmap="Blues", alpha=0.9, unit="V")
    for th in r.thresholds:
        ax.axhline(th * 1e3, color=PALETTE[1], lw=1.0, ls="--")
    for centre in r.windows_ui:
        for side in (-1, 1):
            ax.axvline(centre - r.phase_ui + side * width / 2, color=PALETTE[2], lw=1.0)
    ax.set_xlabel("Time (UI from the sampling instant)")
    ax.set_ylabel("Optical power (mW)")
    ax.set_title(title)


with style():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
    for ax, (title, run) in zip(axes, runs.items()):
        rep = run.values["tdecq"]
        r = rep.results[rep.worst]
        draw(ax, run.values["captures"][rep.worst], r, 0.04, f"{title.split(' (')[0]}: TDECQ {r.tdecq_db:.2f} dB ({rep.worst} dispersion)")
    fig.tight_layout()
    plt.show()
