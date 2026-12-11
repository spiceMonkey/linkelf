"""
TP0v differences: a KR transmitter judged against the reference through the same fixture
=========================================================================================

IEEE Std 802.3ck-2022 Clause 163 measures a KR transmitter at TP0v, after a test fixture, and takes the fixture out of the
verdict with Annex 163A: the reference transmitter of Table 163-11 (A_v = 0.413 V behind R_d = 50 ohm, the Gaussian edge of
T_r = 7.5 ps, the reference package) is computed through the measured fixture, and the transmitter is judged by the
difference (:mod:`linkelf.core.analysis.fixture_differences`). Here the fixture is the example of Annex 163B: the PCB trace
model of 162.11.7.1, 71 mm, 2.8 dB at 26.5625 GHz.

The reference side: for each package of Table 163-11 (Test 1, 12 mm; Test 2, 31 mm) the channel cascade(S^(tp), S^(fixt))
and its reflection at TP0v with the die in R_d give ERL^(ref), the least of the two; the longest gives the pulse h(t) of the
path H_t H_21 H_BT, v_peak^(ref), v_f^(ref) (the mean of N_v = 200 UI starting D_p + 1/2 UI before the peak, Equation
(163A-3)) and T_r^(ref) from the step response (Equations (163A-4) and (163A-5)).

The measured side: the same reference transmitter built from blocks (a PamTransmitter, its port with R_d and the edge, the
package, the fixture, a 50-ohm load) and run by the time-domain engine through
:func:`linkelf.system.tx_characterization.run_tx_characterization` with ``fixture="fixture"``: the linear fit at preset 1
gives v_f^(meas) and v_peak^(meas). With its own reflection at TP0v the three differences are near zero: what is left is
what the time domain's sampled filters and the fit add. (The test system's filter is set to the reference's f_r here, 39.84
GHz, so that the two paths are the same; the clause's 40 GHz moves v_peak by a little.)
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, PamTransmitter
from linkelf.blocks.network import GaussianEdge, RxPort, TxPort
from linkelf.core.analysis import fixture_differences as D
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.profiles.tx_characterization import tx_characterization_profile
from linkelf.system.tx_characterization import (example_fixture, fixture_sparams, package_network, reference_packages,
                                               reference_transmitter, run_tx_characterization, tx_fixture_reference)

profile = tx_characterization_profile("802.3ck-2022-163-KR")
t = reference_transmitter(profile)
fixture = fixture_sparams(example_fixture(profile), profile)
ref = tx_fixture_reference(profile, fixture)
print(f"reference through the fixture: v_f {ref.vf_v:.4f} V, v_peak {ref.vpeak_v:.4f} V (R_peak {ref.rpeak:.3f}), "
      f"T_r {ref.t_r_s * 1e12:.2f} ps from {ref.package}")
print("ERL^(ref) per package:", {k: round(v.erl_db, 2) for k, v in ref.erl.items()}, f"-> {ref.erl_db:.2f} dB")

tb = TimeBase(ui_s=1 / t.baud_hz, samples_per_ui=32)
package = reference_packages(profile)[ref.package]
tx = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=t.a_v_v, jitter_mode="edge", ffe_taps=(0.0, 0.0, -0.1, 0.72, -0.18)),
                TxPort("port", r_ohm=t.r_d_ohm, edge=GaussianEdge(t.t_r_s * 1e9)), package_network(package, "pkg"),
                example_fixture(profile, "fixture"), RxPort("load", r_ohm=50.0))
worst = reference_packages(profile)[ref.worst_erl_package]
reflection = D.terminated_reflection(D.tx_reference_channel(D.device_package_s2p(fixture.f_hz, worst), fixture.s), t.r_d_ohm)
at_fr = profile.apply(design_profile("at_fr", values={"observation_bw_ghz": t.f_r_hz / 1e9}))
run = run_tx_characterization(tx, at_fr, tx_profiles=(design_profile("pam4", values={"n_levels": 4}),), setting="custom",
                              periods=6, fixture="fixture", tp0v_reflection=reflection)
c = run.values["characterization"]
d = c.differences
print(f"measured at preset 1: v_f {d.vf_meas_v:.4f} V, v_peak {d.vpeak_meas_v:.4f} V")
print(f"dv_f {d.dvf_v * 1e3:+.3f} mV, dR_peak {d.drpeak:+.5f}, dERL {d.derl_db:+.2f} dB")
for ch in c.checks:
    if ch.limit.quantity in ("dvf_v", "drpeak", "derl_db"):
        print(f"  {ch.limit.quantity:8s} {ch.limit.bound} {ch.limit.value:<4g} measured {ch.measured:+.5f}  margin {ch.margin:+.5f}")

m = 32
ui = np.arange(ref.steady.window.size) / m - (t.d_p + 0.5)          # UI from the peak
p = c.reference_fit.pulse[: ref.steady.window.size]
k = np.arange(p.size) / m - (np.argmax(p) / m)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.2))
show = ui < 8
ax1.plot(ui[show], ref.steady.window[show], color="#2a78d6", label="h(t), the reference (Equation (163A-3)'s window)")
ax1.plot(k[k < 8], p[k < 8], color="#eb6834", linestyle="--", label="p(k), measured at preset 1")
ax1.set_xlabel("UI from the peak")
ax1.set_ylabel("V")
ax1.legend(fontsize=7, loc="upper right")
dt = 1e12 / (t.baud_hz * m)
tt = np.arange(ref.step.size) * dt
i0 = int(ref.transition.t20_s * 1e12 / dt) - 3 * m
span = slice(max(i0, 0), i0 + 6 * m)
ax2.plot(tt[span], ref.step[span] / ref.vf_v, color="#2a78d6")
for level, when in ((0.2, ref.transition.t20_s), (0.8, ref.transition.t80_s)):
    ax2.plot(when * 1e12, level, "o", markersize=5, color="#0b0b0b")
ax2.annotate(f"T_r^(ref) = {ref.t_r_s * 1e12:.1f} ps", (ref.transition.t80_s * 1e12, 0.8), xytext=(10, -20),
             textcoords="offset points", fontsize=8)
ax2.set_xlabel("ps")
ax2.set_ylabel("u(t) / v_f^(ref)")
fig.tight_layout()
plt.show()
