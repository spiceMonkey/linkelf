"""
A compliance report of an electrical PMD, with the slow rows not run
====================================================================

:func:`~linkelf.system.compliance.compliance_report` gathers the results of the builders run for a PMD into its requirement list
(:mod:`linkelf.profiles.compliance`: every row of the clause, its subclause and table, the builder that judges it and its standing) and gives one verdict, by stated rules: a fail when a required row in LinkElf's present scope fails, proven; a pass only when every one passes,
proven; else *incomplete* (a row not run) or *not proven*. Rows that wait for text, rows not covered and informative rows are listed and
never counted.

Here IEEE Std 802.3ck-2022 Clause 162 (``802.3ck-CR``): the fast builders only, a few seconds in all, on an illustrative host and cable
assembly, not a product's:

- the transmitter characterization of a PAM4 transmitter at TP2 (:func:`~linkelf.system.tx_characterization.run_tx_characterization`)
  and its equalizer's presets (:func:`~linkelf.system.tx_equalizer.run_tx_equalizer_checks`);
- the signaling rates, the transmitter's and the receiver's ERL on a modelled reflection, and a cable assembly of board traces: its
  insertion loss and ERL (:mod:`linkelf.system.electrical_checks`).

The channel's COM and the interference, jitter and amplitude tolerance tests are left out (minutes each with the clause's config sheet): the report
says *incomplete* and names them. The transmitter equalizer's rows are not run either: only its presets were measured, not
OUT_OF_SYNC, its steps or its limit states, and a row the measured states do not cover is not run. The plot counts the rows of each
part by status.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, PamTransmitter
from linkelf.blocks.network import S2pNetwork
from linkelf.core.signal.analog.channel import board_s2p
from linkelf.core.signal.analog.sparams import cascade_s2p
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system.compliance import compliance_report
from linkelf.system.electrical_checks import check_signaling_rate, run_erl_check, run_insertion_loss_check
from linkelf.system.tx_characterization import run_tx_characterization
from linkelf.system.tx_equalizer import TxEqualizerState, run_tx_equalizer_checks
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

CR = "802.3ck-2022-162-CR"
PAM4 = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
tx = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.45, jitter_mode="edge", jitter_rj_ui=0.004))

results = [run_tx_characterization(tx, CR, tx_profiles=(PAM4,), periods=6)]
presets = tx_characterization_profile(CR).value("presets")["values"]
states = [TxEqualizerState(k, {"tx.ffe_taps": tuple(v)}) for k, v in presets.items()]
results.append(run_tx_equalizer_checks(tx, CR, states, tx_profiles=(PAM4,), periods=2))
results += [check_signaling_rate(CR, "transmitter", 53.125e9, offset_ppm=20), check_signaling_rate(CR, "receiver", 53.125e9, offset_ppm=-80)]

f = np.arange(0, 7001) * 10e6                                     # 0 to 70 GHz
host = np.full(f.size, 0.08 + 0j) * np.exp(-2j * np.pi * f * 0.3e-9)   # a host port's reflection, a small step 0.3 ns in
results += [run_erl_check(host, CR, "transmitter", f_hz=f, fixture_delay_s=0.2e-9),
            run_erl_check(host, CR, "receiver", f_hz=f, fixture_delay_s=0.2e-9)]
pcb = [0.0, 3.8206e-4, 9.5909e-5]
ends = board_s2p(f, 20.0, 0.8e-13, 0.0, 95.0, 50.0, pcb, 5.79e-3), board_s2p(f, 20.0, 0.0, 0.8e-13, 95.0, 50.0, pcb, 5.79e-3)
cable = S2pNetwork("cable", f, cascade_s2p(cascade_s2p(ends[0], board_s2p(f, 420.0, 0.0, 0.0, 100.0, 50.0, pcb, 5.79e-3)), ends[1]))
results += [run_erl_check(cable, CR, "cable_assembly", fixture_delay_s=0.2e-9), run_insertion_loss_check(cable, CR)]

rep = compliance_report("802.3ck-CR", results, commit="", date="")
print(rep.verdict.text, "\n")
for r in rep.rows:
    value = "" if r.measured is None else f"{r.measured:.4g} {r.unit}".strip()
    limit = "" if r.limit is None else f"{r.limit:.4g}"
    print(f"{r.key:22s} {r.subclause:12s} {r.status:12s} {value:>14s} {limit:>9s}")

# %%
# The rows of each part by status: what passed, what failed, what was not run, and what the report lists without counting.
order = ("pass", "fail", "not proven", "not run", "informative", "text needed", "not covered")
colors = {"pass": PALETTE[2], "fail": PALETTE[7], "not proven": PALETTE[3], "not run": REFERENCE_COLOR, "informative": "#cfcdc6",
          "text needed": "#e3e1db", "not covered": "#efeee9"}
parts = list(rep.parts)
with style():
    fig, ax = plt.subplots(figsize=(8.0, 2.6))
    left = np.zeros(len(parts))
    for s in order:
        n = np.array([sum(1 for r in rep.rows if r.part == p and r.status == s) for p in parts])
        if n.any():
            ax.barh(parts, n, left=left, color=colors[s], edgecolor=ax.get_facecolor(), linewidth=2, label=s, height=0.6)
            left += n
    ax.invert_yaxis()
    ax.set_xlabel("rows of the requirement list")
    ax.set_title(f"802.3ck-CR (Clause 162): {rep.verdict.verdict} within LinkElf's coverage, by part")
    ax.legend(ncol=4, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.35), frameon=False)
    fig.tight_layout()
    plt.show()
