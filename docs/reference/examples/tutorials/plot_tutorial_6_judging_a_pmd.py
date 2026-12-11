"""
Tutorial 6: judging a PMD
=========================

A PMD of IEEE 802.3 is a list of requirements, each with its subclause, its limit and the method that measures it. LinkElf holds
each PMD's list as data, a *builder* judges each requirement on a link or a measurement, and
:func:`~linkelf.system.compliance.compliance_report` gathers the builders' results into the rows of the list and gives the PMD's
verdict by stated rules: a proven failure fails it; a pass needs every required row within scope passing, proven; anything else is
*incomplete* (a row not run) or *not proven*, and the report names the rows that keep it from a verdict.

This lesson judges the transmitter of lesson 5 against IEEE Std 802.3-2022 Clause 140, 100GBASE-DR: the requirement list, two
builders, a builder that refuses, the report, a transmitter that fails, and the report's files. :doc:`/guide/judge_pmd` is the task
page, on an electrical PMD.
"""

# %%
# What the PMD asks
# -----------------
#
# :func:`~linkelf.profiles.compliance.compliance_list` gives the PMD's requirements. Each row names its part (transmitter, receiver,
# channel), its subclause, the builder that judges it, and its standing: built, waiting for the clause's text, or outside the
# framework's present scope. Limits are not repeated there: each builder reads them from its own profile of the clause, so the list
# and the builder cannot disagree.

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import CwLaser, Link, MachZehnder, PamTransmitter
from linkelf.core.types import TimeBase
from linkelf.profiles.base import ProfileConflict
from linkelf.profiles.compliance import compliance_list
from linkelf.profiles.design import design_profile
from linkelf.system.compliance import ComplianceReport, compliance_report
from linkelf.system.optical_channel import Connection, FiberSection, OpticalChannel, run_cabling_check
from linkelf.system.optical_tx import run_transmitter_checks
from linkelf.system.tdecq import run_tdecq

DR = "802.3-2022-140-100GBASE-DR"
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)

requirements = compliance_list(DR)
print(f"{DR}: {requirements.counts()}")
for r in requirements.rows[:6]:
    print(f"  {r.key:22s} {r.part:12s} {r.subclause:14s} {r.standing:12s} {r.builder or ''}")
print("  ...")

# %%
# Two builders
# ------------
#
# The transmitter is lesson 5's: a PAM4 driver into a Mach-Zehnder modulator with its laser. :func:`~linkelf.system.tdecq.run_tdecq`
# measures TDECQ and every quantity of the clause's transmit table it reads (OMA, extinction ratio, average power);
# :func:`~linkelf.system.optical_tx.run_transmitter_checks` measures the transition time, the power with the transmitter off and the
# wavelength, and takes the side-mode suppression ratio as declared. Each result carries its checks: the quantity, the limit and
# where it comes from, the value measured and the margin.


def transmitter(laser_dbm):
    """The driver, the modulator and its laser at laser_dbm."""
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5, jitter_rj_ui=0.01),
                      MachZehnder("mzm", tb, v_pi_v=2.0, bias_v=-1.0, insertion_loss_db=4.0, bandwidth_hz=40e9),
                      feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=laser_dbm, wavelength_nm=1311.0, linewidth_hz=1e6,
                                                     rin_db_per_hz=-150.0)]})


tdecq = run_tdecq(transmitter(7.0), DR, tx_profiles=(PAM4,))
checks = run_transmitter_checks(transmitter(7.0), DR, smsr_db=35.0, tx_profiles=(PAM4,))
for result in (tdecq.values["tdecq"], checks):
    for c in result.checks[:4]:
        print(f"  {c.quantity:22s} {c.bound:3s} {c.limit:8.2f}  measured {c.measured:8.3f}  margin {c.margin:+.3f}")

# %%
# A builder that refuses
# ----------------------
#
# A builder judges only what its profile holds. Clause 140's fiber optic cabling table is not in the text this framework has at
# hand, so the cabling check refuses, and says what is missing, rather than judge against limits it does not have. In the report
# that row waits for the text.

fiber = FiberSection(500.0, zero_dispersion_wavelength_nm=1310.0, zero_dispersion_slope_ps_per_nm2_km=0.09, attenuation_db_per_km=0.4)
channel = OpticalChannel((Connection(0.5, -45.0), fiber, Connection(0.5, -50.0)), dgd_max_ps=0.1)
try:
    run_cabling_check(DR, channel)
except ProfileConflict as refused:
    print("refused:", str(refused)[:160], "...")

# %%
# The report
# ----------
#
# :func:`~linkelf.system.compliance.compliance_report` matches each result's checks to the rows and copies their values, limits,
# margins and sources. Every row the two builders judged passes; the rows no result here judges (the transmitter's RIN and
# reflectance, the receiver's tests) are not run, so the PMD's verdict is *incomplete*, and the verdict's text names what keeps it
# from one.

report = compliance_report(DR, [tdecq, checks], commit="", date="")
print(report.verdict.text, "\n")
for r in report.rows:
    value = "" if r.measured is None else f"{r.measured:.4g} {r.unit}".strip()
    margin = "" if r.margin is None else f"{r.margin:+.3g}"
    print(f"{r.key:22s} {r.status:12s} {value:>14s} {margin:>9s}")

# %%
# A transmitter that fails
# ------------------------
#
# The same transmitter with its laser 8 dB weaker. Its light is too faint for the clause's minimum OMA and average power, its
# result says so with margins below zero, and a proven failure fails the PMD whatever else is missing.

weak = run_tdecq(transmitter(-1.0), DR, tx_profiles=(PAM4,))
failing = compliance_report(DR, [weak, checks], commit="", date="")
print(failing.verdict.text)
for key in failing.verdict.failed:
    r = failing.row(key)
    print(f"  {key:22s} measured {r.measured:.3g} {r.unit}, limit {r.limit:g}, margin {r.margin:+.3g}")

# %%
# The report's files
# ------------------
#
# A report writes itself as JSON (for tools) and as an HTML page (for people), one per PMD, and the JSON reads back.

json_path, html_path = report.write(Path(tempfile.mkdtemp()))
again = ComplianceReport.from_json(json_path.read_text(encoding="utf-8"))
print(json_path.name, html_path.name, "; read back:", again.verdict.verdict, len(again.rows), "rows")

fig, ax = plt.subplots(figsize=(7.2, 2.8))
statuses = sorted(set(report.counts()) | set(failing.counts()))
y = np.arange(len(statuses))
for shift, rep, color, name in ((-0.2, report, "#2a78d6", "7 dBm laser"), (0.2, failing, "#eb6834", "-1 dBm laser")):
    ax.barh(y + shift, [rep.counts().get(s, 0) for s in statuses], height=0.4, color=color, label=f"{name}: {rep.verdict.verdict}")
ax.set_yticks(y, statuses)
ax.invert_yaxis()
ax.set(xlabel="rows", title="100GBASE-DR: the rows of each report by status")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
plt.show()

# %%
# Where next
# ----------
#
# - :doc:`/guide/judge_pmd`: an electrical PMD (Clause 163) judged by its builders, its channel included.
# - :doc:`/api/profiles.compliance`, :doc:`/api/system.compliance`, :doc:`/api/system.tdecq`, :doc:`/api/system.optical_tx`.
# - The gallery's :ref:`sphx_glr_auto_examples_optics_plot_compliance_optical.py` (a draft PMD of 200 Gb/s per lane, its channel and
#   link budget) and :ref:`sphx_glr_auto_examples_profiles_plot_compliance_electrical.py`.
# - The last lesson, :ref:`sphx_glr_auto_examples_tutorials_plot_tutorial_7_your_design.py`, writes a design of one's own as a profile.
