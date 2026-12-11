"""
Judging a PMD: the builders, the report and its page
====================================================

The user guide's third workflow (:doc:`/guide/judge_pmd`). A PMD's requirements are profile data (:mod:`linkelf.profiles.compliance`): each row names its
subclause and table, the builder that judges it and its standing. The builders (:mod:`linkelf.system`) each take a link or a
measured network and a profile name, and return a result with its values, limits, margins and sources;
:func:`~linkelf.system.compliance.compliance_report` gathers the results into the rows and gives the PMD's verdict by stated rules.
The report writes itself as JSON and as an HTML page (:meth:`~linkelf.system.compliance.ComplianceReport.write`).

Here IEEE Std 802.3ck-2022 Clause 163 (``802.3ck-KR``), with the builders that run in seconds, on an illustrative transmitter and
channel, not a product's: the transmitter characterization at TP0v (:func:`~linkelf.system.tx_characterization.run_tx_characterization`),
both signaling rates (:func:`~linkelf.system.electrical_checks.check_signaling_rate`), and a channel of board traces: its insertion loss
and its ERL (:func:`~linkelf.system.electrical_checks.run_insertion_loss_check`, :func:`~linkelf.system.electrical_checks.run_erl_check`).
The channel's COM row (a run of its sheet, :func:`~linkelf.system.compliance.margin_run`) and the receiver's tests are not run, so the
report says *incomplete* and names what keeps it from a verdict. Then the same tests through the one compliance call,
:func:`~linkelf.system.compliance.check_compliance`, which reads the PMD's list and runs each test it names on what is under test.
"""

import tempfile
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, PamTransmitter
from linkelf.blocks.network import S2pNetwork
from linkelf.core.signal.analog.channel import board_s2p
from linkelf.core.signal.analog.sparams import cascade_s2p
from linkelf.core.types import TimeBase
from linkelf.profiles.compliance import compliance_list
from linkelf.profiles.design import design_profile
from linkelf.system.compliance import ComplianceInputWarning, ComplianceReport, check_compliance, compliance_report, compliance_tests
from linkelf.system.electrical_checks import check_signaling_rate, run_erl_check, run_insertion_loss_check
from linkelf.system.tx_characterization import run_tx_characterization

PMD, KR = "802.3ck-KR", "802.3ck-2022-163-KR"
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
tx = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.45, jitter_mode="edge", jitter_rj_ui=0.004))

f = np.arange(0, 7001) * 10e6                                                     # 0 to 70 GHz
pcb = [0.0, 3.8206e-4, 9.5909e-5]
ends = board_s2p(f, 20.0, 0.8e-13, 0.0, 95.0, 50.0, pcb, 5.79e-3), board_s2p(f, 20.0, 0.0, 0.8e-13, 95.0, 50.0, pcb, 5.79e-3)
channel = S2pNetwork("channel", f, cascade_s2p(cascade_s2p(ends[0], board_s2p(f, 300.0, 0.0, 0.0, 100.0, 50.0, pcb, 5.79e-3)), ends[1]))

# %%
# What the PMD asks, row by row: its requirement list, and the builder of each row.
rows = compliance_list(PMD).rows
print(f"{PMD}: {len(rows)} rows, {sum(r.builder is not None for r in rows)} with a builder")

# %%
# The builders, each with the profile of its clause.
results = [run_tx_characterization(tx, KR, tx_profiles=(PAM4,), periods=6),
           check_signaling_rate(KR, "transmitter", 53.125e9, offset_ppm=20),
           check_signaling_rate(KR, "receiver", 53.125e9, offset_ppm=-60),
           run_insertion_loss_check(channel, KR),
           run_erl_check(channel, KR, "channel")]

# %%
# A builder refuses what its clause does not allow, and names the table that says so.
try:
    run_erl_check(channel, KR, "channel", fixture_delay_s=0.2e-9)
except ValueError as refused:
    print("refused:", refused)

# %%
# The report: each row's status, value and margin, copied from the results, and the PMD's verdict.
rep = compliance_report(PMD, results, commit="", date="")
print(rep.verdict.text, "\n")
for r in rep.rows:
    if r.status not in ("not run", "text needed", "not covered"):
        value = "" if r.measured is None else f"{r.measured:.4g} {r.unit}".strip()
        margin = "" if r.margin is None else f"{r.margin:+.3g}"
        print(f"{r.key:22s} {r.subclause:12s} {r.status:12s} {value:>14s} {margin:>9s}")

# %%
# The report as files: JSON (schema ``linkelf.compliance_report``) and an HTML page, one per PMD; the JSON reads back.
json_path, html_path = rep.write(Path(tempfile.mkdtemp()))
again = ComplianceReport.from_json(json_path.read_text(encoding="utf-8"))
print(json_path.name, html_path.name, f"{html_path.stat().st_size // 1024} kB;", "read back:", again.verdict.verdict)

# %%
# One call: the PMD's list read, each test it names run on the subject (what is under test, by role), and the report. ``tests``
# runs a subset by the list's own names; a test whose input the subject lacks is not run, and a warning says what it lacks.
subject = {"transmitter": tx, "transmitter_rate": {"baud_hz": 53.125e9, "offset_ppm": 20},
           "receiver_rate": {"baud_hz": 53.125e9, "offset_ppm": -60}, "channel": channel}
for t in compliance_tests(PMD, subject):
    print(f"{t.method:28s} {', '.join(t.rows)[:48]:48s} {'needs ' + ', '.join(t.missing) if t.missing else 'ready'}")
with warnings.catch_warnings(record=True) as said:
    warnings.simplefilter("always", ComplianceInputWarning)
    checked = check_compliance(PMD, subject, commit="", date="",
                               tests=["run_tx_characterization", "check_signaling_rate", "run_insertion_loss_check", "run_erl_check",
                                      "ch.com"],
                               options={"run_tx_characterization": {"tx_profiles": (PAM4,), "periods": 6}})
print(f"\n{checked.verdict.text}")
print("warned:", "; ".join(str(w.message) for w in said))
same = [(r.key, r.status, r.measured, r.margin) for r in rep.rows]
assert [(r.key, r.status, r.measured, r.margin) for r in checked.rows] == same      # the report of the same results, row by row

counts = rep.counts()
fig, ax = plt.subplots(figsize=(6.4, 2.6))
ax.barh(list(counts), list(counts.values()), color="#2a78d6", height=0.6)
ax.invert_yaxis()
ax.set_xlabel("rows")
ax.set_title(f"{PMD}: {rep.verdict.verdict}")
fig.tight_layout()
plt.show()
