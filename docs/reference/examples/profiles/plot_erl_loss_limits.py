"""
A channel's ERL and insertion loss judged by their clauses
==========================================================

A channel modelled from board traces (300 mm of 100-ohm trace between two 15 mm ends: a 95-ohm end at TP0 with 0.06 pF, an
80-ohm end at TP5 with 0.15 pF) is judged three ways (:mod:`linkelf.system.electrical_checks`):

- its ERL at TP0 and at TP5 by IEEE P802.3dj D3.3 178.10.3.1 (a draft): Annex 93A.5 with Table 178-16's and Table 178-15's
  values, in a differential reference of 92.5 ohm, at least 11 dB at each end
  (:func:`~linkelf.system.electrical_checks.run_erl_check`; the numbers from
  :func:`linkelf.profiles.electrical_limits.erl_spec`);
- its insertion loss by IEEE Std 802.3ck-2022 163.10.2, a recommendation: at most Equation (163-5) from 0.01 GHz to 40 GHz and
  28 dB at 26.56 GHz (:func:`~linkelf.system.electrical_checks.run_insertion_loss_check`);
- the same loss against 802.3ck-2022's cable assembly requirements of 162.11.2, for contrast: at most 19.75 dB and at least
  11 dB at 26.56 GHz, and at least Equation (162-19) at every frequency.

The left panel draws the effective reflection R_eff(t) at each end, the reflected one-UI pulse weighted by G_rr (Equations
(93A-60) and (93A-61)): a reflection inside the first N_bx + 1 UI is weighted down, everything later counts in full. The TP5
end's larger step and capacitance fail the limit; the TP0 end passes. The right panel draws the loss and the two clauses'
curves. The channel is illustrative, not a measured one.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.analysis.loss_fits import loss_limit_db
from linkelf.core.signal.analog.channel import board_s2p
from linkelf.core.signal.analog.sparams import cascade_s2p
from linkelf.profiles.electrical_limits import insertion_loss_limits
from linkelf.system.electrical_checks import run_erl_check, run_insertion_loss_check

f = np.arange(0, 7001) * 10e6                                    # 0 to 70 GHz, 10 MHz steps
pcb = [0.0, 3.8206e-4, 9.5909e-5]                                 # loss per mm (802.3ck-2022 Table 162-21's trace)
tp0_end = board_s2p(f, 15.0, 0.6e-13, 0.0, 95.0, 50.0, pcb, 5.79e-3)
middle = board_s2p(f, 300.0, 0.0, 0.0, 100.0, 50.0, pcb, 5.79e-3)
tp5_end = board_s2p(f, 15.0, 0.0, 1.5e-13, 80.0, 50.0, pcb, 5.79e-3)
channel = cascade_s2p(cascade_s2p(tp0_end, middle), tp5_end)    # in 50 ohm single-ended (100 ohm differential)

erl = run_erl_check(channel, "P802.3dj-D3.3-178-KR", "channel", f_hz=f, renormalize=True)  # the draft judges it in 92.5 ohm
for e in erl.ends:
    print(f"ERL at {e.test_point}: {e.erl_db:.2f} dB (limit {e.limit_db} dB, margin {e.margin_db:+.2f} dB)")
print("Clause 178 channel ERL:", "pass" if erl.passed else "fail")

kr = run_insertion_loss_check(channel, "802.3ck-2022-163-KR", f_hz=f)
ca = run_insertion_loss_check(channel, "802.3ck-2022-162-CR", f_hz=f)
for c in (kr, ca):
    for r in c.rows:
        kind = "requirement" if r.normative else "recommendation"
        print(f"{c.profile} {r.limit.name} ({kind}): {r.value_db:.2f} dB against {r.limit_db:.2f} dB at {r.f_hz / 1e9:.2f} GHz:",
              "met" if r.passed else "not met")
print("Clause 163 recommendations met:", kr.recommendations_met, "| Clause 162 requirements met:", ca.passed)

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8))
ui = 1 / erl.spec.settings.baud_hz
for e in erl.ends:
    a.plot(e.erl.t_s / ui, e.erl.weighted * 1e3, lw=0.8, label=f"{e.test_point}: ERL {e.erl_db:.1f} dB")
a.set_xlim(0, 40)
a.set_xlabel("time (UI)")
a.set_ylabel("R_eff (thousandths)")
a.set_title("Effective reflection at each end (Clause 178)")
a.legend()
g = f[f > 0] / 1e9
b.plot(g, kr.il_db[f > 0], color="k", lw=1.2, label="channel")
for name, lim, ls in (("Eq. (163-5), max", insertion_loss_limits("802.3ck-2022-163-KR")[1], "--"),
                      ("Eq. (162-19), min", insertion_loss_limits("802.3ck-2022-162-CR")[2], ":")):
    b.plot(g, loss_limit_db(g, lim.segments), ls, label=name)
b.set_xlim(0, 40)
b.set_ylim(0, 60)
b.invert_yaxis()
b.set_xlabel("frequency (GHz)")
b.set_ylabel("insertion loss (dB)")
b.set_title("Insertion loss against the clauses' curves")
b.legend()
fig.tight_layout()
plt.show()
