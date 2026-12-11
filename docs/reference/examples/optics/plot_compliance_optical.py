"""
A compliance report of an optical PMD, from its transmitter and its channel
===========================================================================

:func:`~linkelf.system.compliance.compliance_report` matches each builder's result to the rows of a PMD's requirement list
(:mod:`linkelf.profiles.compliance`) and copies its values, limits, margins and sources; the PMD's verdict follows stated rules (a
proven fail fails; a pass needs every required row in LinkElf's present scope passing, proven; else *incomplete* or *not proven*).

Here P802.3dj D3.3 Clause 180 (``P802.3dj-D3.3-180-DR1``, 200GBASE-DR1, an unapproved draft), with the builders that run in seconds
at 16 samples per UI: TDECQ and its transmit-table rows (:func:`~linkelf.system.tdecq.run_tdecq`), the transition time, the OFF
power, the wavelength and the declared SMSR (:func:`~linkelf.system.optical_tx.run_transmitter_checks`), and a 500 m channel against
the clause's cabling table, with its illustrative link budget (:mod:`linkelf.system.optical_channel`). The transmitter is a PAM4
driver into an EML at 1311 nm, illustrative, not a product's.

The functional test, the stressed receiver test and the receiver sensitivity are not run (a calibrated conformance signal takes
minutes): the report is *incomplete* and names them, and with them the rows no builder judges yet (the transmitter's RIN, the
transmitter's and the receiver's reflectance). The plot shows each transmit row's margin as a fraction of its limit's size.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Eml, Link, PamTransmitter
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.system.compliance import compliance_report
from linkelf.system.optical_channel import Connection, FiberSection, OpticalChannel, run_cabling_check, run_link_budget
from linkelf.system.optical_tx import run_transmitter_checks
from linkelf.system.tdecq import run_tdecq
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

DR1 = "P802.3dj-D3.3-180-DR1"
PAM4 = design_profile("pam4", values={"n_levels": 4})
BAUD = 106.25e9
tb = TimeBase(ui_s=1 / BAUD, samples_per_ui=16)


def transmitter():
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5, jitter_rj_ui=0.01, noise_rms_v=0.004),
                      Eml("eml", tb, curve=lambda v: np.clip(0.5 + 0.8 * np.asarray(v), 0.0, 1.0), power_dbm=3.0, wavelength_nm=1311.0,
                          bandwidth_hz=0.7 * BAUD))


tdecq = run_tdecq(transmitter(), DR1, tx_profiles=(PAM4,))
checks = run_transmitter_checks(transmitter(), DR1, smsr_db=35.0, tx_profiles=(PAM4,))
fiber = FiberSection(500.0, zero_dispersion_wavelength_nm=1310.0, zero_dispersion_slope_ps_per_nm2_km=0.09, attenuation_db_per_km=0.4)
channel = OpticalChannel((Connection(0.5, -45.0), fiber, Connection(0.5, -50.0)), dgd_max_ps=0.1)
q = tdecq.values["tdecq"].quantities
results = [tdecq, checks, run_cabling_check(DR1, channel),
           run_link_budget(DR1, channel, oma_dbm=q["oma_outer_dbm"], tdecq_db=q["tdecq_db"], extinction_ratio_db=q["extinction_ratio_db"])]
rep = compliance_report(DR1, results, commit="", date="")
print(rep.verdict.text, "\n")
for r in rep.rows:
    value = "" if r.measured is None else f"{r.measured:.4g} {r.unit}".strip()
    margin = "" if r.margin is None else f"{r.margin:+.3g}"
    print(f"{r.key:20s} {r.subclause:8s} {r.status:12s} {value:>12s} {margin:>8s}")

# %%
# Each transmit row's margin against its limit (positive inside), as a fraction of the limit's size: the rows that passed in green,
# a fail would show in red; rows not run have no bar.
rows = [r for r in rep.rows if r.part == "transmitter" and r.margin is not None and r.limit not in (None, 0) and np.isfinite(r.margin)]
with style():
    fig, ax = plt.subplots(figsize=(7.5, 0.32 * len(rows) + 1.2))
    frac = [r.margin / abs(r.limit) for r in rows]
    ax.barh([r.key for r in rows], frac, color=[PALETTE[2] if r.status == "pass" else PALETTE[7] for r in rows], height=0.6)
    ax.axvline(0.0, color=REFERENCE_COLOR, lw=1)
    ax.invert_yaxis()
    ax.set_xlabel("margin / |limit|")
    ax.set_title(f"200GBASE-DR1 (draft): {rep.parts['transmitter'].verdict} transmitter, the report {rep.verdict.verdict}")
    fig.tight_layout()
    plt.show()
