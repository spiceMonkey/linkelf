"""
Transmitter characterization: what is measured against what was put in
=======================================================================

A PAM4 transmitter at 53.125 GBd with random jitter, duty-cycle distortion and white noise is measured as IEEE Std 802.3ck-2022
Clause 162 measures it at TP2 (:func:`linkelf.system.tx_characterization.run_tx_characterization` with the profile
``802.3ck-2022-162-CR``): the time-domain engine captures PRBS13Q through the test system's 40 GHz Bessel-Thomson response; the
reference clock recovery unit (first order, 4 MHz) gives the clock the capture is read on; the linear fit of 802.3-2022
85.8.3.3.5 (N_p = 200, D_p = 4, M = 32) gives the pulse, and from it v_f, R_LM and SNDR; the twelve transitions of Table 120D-4
give J_RMS, J3u and the even-odd jitter. At preset 1 (no equalization) what was put in comes back: each transition's even-odd
jitter is the duty-cycle distortion, and J_RMS is the random jitter with the even-odd offset's share (each transition's set
holds both parities) and a little of the noise, through the edges' slope. Two quantities show how long a capture they need.
EOJ is the largest of the twelve transitions' values, each a difference of means over half the repetitions less the period
estimated on one transition (120D.3.1.8.2), so over 60 repetitions their spread lifts the largest above the offset; the mean
side of the offset (the even UIs' mean time less the odd UIs', no period estimate) shows the offset itself. J3u is printed
with the warning the run gives: some seven hundred transitions leave its tails empty, so it is the sample's extent and
understates the quantile.

The same transmitter at an FFE setting gives the normalized coefficients of Equations (162-1) to (162-4), against its pulse at
preset 1: they are the FFE's taps.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, PamTransmitter
from linkelf.core.noise.jitter import DutyCycle
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.system.tx_characterization import run_tx_characterization

rj, dcd, noise = 0.008, 0.02, 0.003                    # UI rms, UI peak to peak, V rms per UI
levels = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)


def transmitter(taps):
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, ffe_taps=taps, jitter_rj_ui=rj, jitter_mode="edge",
                                     jitter_extra=(DutyCycle(dcd),), noise_rms_v=noise))


c = run_tx_characterization(transmitter((1.0,)), "802.3ck-2022-162-CR", tx_profiles=(levels,), periods=60).values["characterization"]
q = c.quantities
print(f"v_f {q['vf_v']:.4f} V (amplitude 0.4), R_peak {q['rpeak']:.3f}, R_LM {q['rlm']:.4f}, ES {c.linearity.es:.4f}")
print(f"SNDR {q['sndr_db']:.2f} dB (sigma_e {c.sndr.sigma_e * 1e3:.3f} mV, sigma_n {c.sndr.sigma_n * 1e3:.3f} mV)")
print(f"J_RMS {q['jrms_ui']:.4f} UI (random {rj}, with the even-odd share {np.hypot(rj, dcd / 2):.4f})")
eoj = c.jitter["PRBS13Q"]["eoj"][4e6]
print(f"even-odd offset, the twelve's mean side {eoj.signed.mean():.4f} UI (put in {dcd}); per transition median "
      f"{np.median(eoj.per_transition):.4f} UI; EOJ, the largest of twelve, {q['eoj_ui']:.4f} UI")
print(f"J3u {q['j3u_ui']:.3f} UI, J3u03 {q['j3u03_ui']:.3f} UI")
for ch in c.checks:
    print(f"  {ch.limit.quantity:9s} {ch.limit.bound} {ch.limit.value:<6g} measured {ch.measured:.4f}  {'pass' if ch.passed else 'FAIL'}")
print(*c.warnings, sep="\n")

taps = (0.0, 0.05, -0.15, 0.7, -0.1)                   # c(-3) to c(1)
e = run_tx_characterization(transmitter(taps), "802.3ck-2022-162-CR", tx_profiles=(levels,), setting="custom",
                            periods=24).values["characterization"]
print("coefficients", np.round(e.coefficients.coefficients, 4).tolist(), "put in", list(taps))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.2), gridspec_kw={"width_ratios": [1.6, 1]})
k = np.arange(e.fit.pulse.size) / 32
show = k < 10
ax1.plot(k[show], e.reference_fit.pulse[show], color="#2a78d6", label="r(k), preset 1")
ax1.plot(k[show], e.fit.pulse[show], color="#eb6834", label="p(k), the FFE's setting")
ax1.set_xlabel("Linear fit pulse (UI)")
ax1.set_ylabel("V per unit symbol")
ax1.legend()
i = np.arange(-3, 2)
ax2.axhline(0, color="#d9d8d4", linewidth=0.8)
ax2.plot(i, taps, "o", markersize=9, markerfacecolor="none", markeredgecolor="#2a78d6", label="put in")
ax2.plot(i, e.coefficients.coefficients, "o", markersize=4, color="#eb6834", label="measured")
ax2.set_xticks(i, [f"c({x})" for x in i])
ax2.set_ylabel("Normalized coefficient")
ax2.legend()
fig.tight_layout()
plt.show()
