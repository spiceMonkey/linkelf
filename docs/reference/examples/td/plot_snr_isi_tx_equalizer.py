"""
SNR_ISI and the transmit equalizer's checks
===========================================

A PAM4 transmitter at 53.125 GBd whose output carries an echo: a copy of its pulse, a few percent of it, ten UI later, as a
reflection between the package and the board would leave. IEEE Std 802.3ck-2022 162.9.4.3 judges such residual interference by
SNR_ISI (the method of 802.3-2022 120D.3.1.7): the linear fit pulse through the receiver's continuous-time filter of 93A.1.4.3
(Table 162-20's values), its two gains set for the largest SNR_ISI; the filtered pulse's peak against what is left one UI apart
past a decision feedback equalizer of six taps, with the sampling instant moved over a whole UI and the worst instant kept
(:func:`linkelf.system.tx_characterization.run_tx_characterization` with the profile ``802.3ck-2022-162-CR``). An echo past the
DFE's span is left whole: SNR_ISI follows -20 log10 of its amplitude, a little above it, as the filter's slow shelf takes a
little of the echo away. The left plot crosses Clause 162's limit (26.7 dB) and Clause 163's (28 dB, Table 163-5).

The right plot is the filter search for the 4.5 % echo: each setting's SNR_ISI (the worst over the time offsets), the best
marked.

The same transmitter's equalizer is then judged state by state (:func:`linkelf.system.tx_equalizer.run_tx_equalizer_checks`):
each state is captured, fitted, and its normalized coefficients measured against the pulse at preset 1, as a test set reads
them; presets 2 and 3 of Table 162-12, two steps (one of 0.02, one of 0.004, too small for 162.9.4.1.4), and the limit state of
c(1) of 162.9.4.1.5.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, PamTransmitter
from linkelf.blocks.linear import ConvolutionFIR
from linkelf.core.types import TimeBase
from linkelf.profiles.design import design_profile
from linkelf.system.tx_characterization import run_tx_characterization
from linkelf.system.tx_equalizer import TxEqualizerState, run_tx_equalizer_checks

levels = design_profile("pam4", values={"n_levels": 4})
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)


def transmitter(echo, delay_ui=10):
    taps = np.zeros(32 * delay_ui + 1)
    taps[0], taps[-1] = 1.0, echo
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, jitter_mode="edge", ffe_taps=(0, 0, 0, 1.0, 0)),
                      ConvolutionFIR("echo", taps, tb))


echoes = np.array([0.01, 0.02, 0.03, 0.045, 0.06])
runs = [run_tx_characterization(transmitter(a), "802.3ck-2022-162-CR", tx_profiles=(levels,), periods=6).values["characterization"]
        for a in echoes]
snr = np.array([c.quantities["snr_isi_db"] for c in runs])
for a, c in zip(echoes, runs):
    s = c.snr_isi
    print(f"echo {a:.3f}: SNR_ISI {s.snr_isi_db:.2f} dB (-20 log10 a = {-20 * np.log10(a):.2f}), g_DC {s.g_dc_db:g} dB, "
          f"g_DC2 {s.g_dc2_db:g} dB, worst offset {s.offset} / 32 UI")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.4), gridspec_kw={"width_ratios": [1.3, 1]})
ax1.plot(echoes * 100, -20 * np.log10(echoes), color="#d9d8d4", linewidth=1.2, label="-20 log10(echo)")
ax1.plot(echoes * 100, snr, "o-", color="#2a78d6", label="SNR_ISI measured")
ax1.axhline(26.7, color="#eb6834", linewidth=1, linestyle="--", label="Clause 162: 26.7 dB")
ax1.axhline(28.0, color="#1baf7a", linewidth=1, linestyle=":", label="Clause 163: 28 dB")
ax1.set_xlabel("Echo 10 UI after the pulse (%)")
ax1.set_ylabel("SNR_ISI (dB)")
ax1.legend(fontsize=7)
s = runs[3].snr_isi
ctf_g1 = np.arange(-20, 1)
ctf_g2 = np.arange(-6, 1)
grid = s.by_setting.reshape(ctf_g1.size, ctf_g2.size)
im = ax2.imshow(grid.T, origin="lower", aspect="auto", cmap="viridis", extent=(-20.5, 0.5, -6.5, 0.5))
ax2.plot(s.g_dc_db, s.g_dc2_db, "o", markerfacecolor="none", markeredgecolor="white", markersize=10)
ax2.set_xlabel("g_DC (dB)")
ax2.set_ylabel("g_DC2 (dB)")
fig.colorbar(im, ax=ax2, label="SNR_ISI (dB), echo 4.5 %")
fig.tight_layout()


def state(request, taps, **kw):
    return TxEqualizerState(request, {"tx.ffe_taps": taps}, **kw)


states = [state("preset 1", (0, 0, 0, 1.0, 0)), state("preset 2", (0, 0, 0, 0.5, 0)), state("preset 3", (0, 0, -0.075, 0.75, 0)),
          state("preset 1", (0, 0, 0, 1.0, 0), label="back to preset 1"),
          state("decrement", (0, 0, 0, 0.98, 0), tap=0, label="c(0) -0.02"),
          state("decrement", (0, 0, 0, 0.98, -0.004), tap=1, label="c(1) -0.004"),
          state("hold", (0, 0, 0, 0.5, -0.25), condition="c(1)", label="c(0), c(1) at their minima")]
eq = run_tx_equalizer_checks(transmitter(0.02), "802.3ck-2022-162-CR", states, tx_profiles=(levels,), periods=2).values["checks"]
for st in eq.states:
    print(f"{st.label or st.request:28s} measured {np.round(st.coefficients, 4).tolist()}")
v = eq.verdict
print("presets:", [(c.name, c.passed) for c in v.initial_conditions])
print("steps:", [(s.label, round(s.change, 4), s.passed) for s in v.steps])
print("range:", [(g.condition.name, round(g.measured, 4), g.passed) for g in v.ranges])
print("verdict:", v.passed, "| not shown:", ", ".join(v.missing))
plt.show()
