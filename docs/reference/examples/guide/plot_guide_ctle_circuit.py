"""
A CTLE from its circuit
=======================

The guide's CTLE page (:doc:`/guide/ctle_circuit`) in one run. A CTLE is built from a source-degenerated differential pair
(:meth:`Ctle.from_source_degenerated <linkelf.blocks.analog.Ctle.from_source_degenerated>`): g_m = 20 mS per side,
R_S = 200 ohm with C_S = 159 fF between the two sources (the zero at 5 GHz), and R_D = 250 ohm with C_L = 15.9 fF at each drain (the
second pole at 40 GHz). Its transfer is the circuit's exact one
(:class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`), its noise comes from its sources, each through its own
transfer (:func:`~linkelf.core.noise.devices.ctle_noise`), and with a tail current its pair limits its current, harder at high
frequency where C_S has bypassed the degeneration.

Every value is illustrative, a CTLE of the kind the lectures on equalizers describe, not a product's.
"""

import math

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Ctle
from linkelf.core.noise.devices import CTLE_NOISE_SOURCES, ctle_noise
from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle, pair_output, pair_sections
from linkelf.core.types import TimeBase

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)

# %%
# The circuit alone: the textbook's zero, poles, DC gain and peaking, against the exact response's. With r_o infinite the
# poles and the DC gain are the textbook's to rounding; the peak falls short of the ideal 1 + g_m R_S / 2 because the two poles
# are close.

circuit = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15, g_m_tail_s=10e-3)
t = circuit.textbook()
print(f"zero {t.f_zero_hz / 1e9:.3f} GHz, poles {t.f_pole1_hz / 1e9:.3f} and {t.f_pole2_hz / 1e9:.3f} GHz, "
      f"DC gain {20 * math.log10(t.dc_gain):.3f} dB, ideal peaking {20 * math.log10(t.ideal_peaking):.3f} dB, "
      f"actual {circuit.peaking_db:.3f} dB")

# %%
# Tuned by R_S, with C_S keeping the zero where it is: each value a table, one entry per setting. More degeneration lowers the DC
# gain and moves the first pole up, so the peaking grows.

tuned = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=(100.0, 200.0, 400.0), c_s_f=(318.3e-15, 159.15e-15, 79.58e-15), r_d_ohm=250.0,
                              c_l_f=15.9e-15)
for i in range(tuned.n_settings):
    s = tuned.at(i)
    print(f"setting {i}: R_S {s.r_s_ohm:.0f} ohm, DC gain {20 * math.log10(s.dc_gain):.3f} dB, peaking {s.peaking_db:.3f} dB")

# %%
# Its noise, per source: the input pair's channel noise 4kT gamma g_m, the degeneration's 4kT / R_S, the tail current sources'
# (here a tail of 10 mS; the default is an ideal tail) and the loads' 4kT / R_D, each through its own transfer to the output. The
# input pair's is flat when referred to the input; the others are not.

f = np.linspace(0.0, 4 * 53.125e9, 8001)
noise = ctle_noise(circuit, f)
print({k: round(v, 3) for k, v in noise.shares().items()})
print(f"output {math.sqrt(noise.output_variance_v2()['total']) * 1e3:.3f} mV RMS to {f[-1] / 1e9:.1f} GHz; input-referred "
      f"{math.sqrt(ctle_noise(circuit, [26.5625e9]).input_v2_per_hz[0]) * 1e9:.3f} nV/rtHz at f_b / 2")

# %%
# As a block: its transfer is the circuit's, prewarped at f_b / 2, and its noise the block's own output-referred form, which the
# block draws in a time-domain run and a walk weighs at its output. Given a tail current, the block compresses, and the statistical
# engine refuses it (a curve that is not linear); the time domain runs it.

ctle = Ctle.from_source_degenerated("ctle", tb, g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15,
                                    g_m_tail_s=10e-3)
print(f"block: DC gain {ctle.dc_gain_db:.3f} dB, peaking {ctle.peaking_db:.3f} dB, noise sources "
      f"{[s.source_id for s in ctle.linear([1e9]).noise]}, compresses {ctle.compresses}")
limited = Ctle.from_source_degenerated("ctle", tb, g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15,
                                       i_tail_a=4e-3)
big_circuit = limited.circuit
print(f"with a 4 mA tail: compresses {limited.compresses}, V* = {limited.circuit.pair_law().v_star_v * 1e3:.0f} mV")

# %%
# From the system's response: a family setting's f_z, f_p1, f_p2 and g_DC with the load capacitance C_L give the
# pair whose transfer is that setting's, so the system's figures give the noise. Here the 100G pluggable's table (f_z = f_p1 =
# f_b / 4, f_p2 = f_b) on 59.917 fF, the load that makes R_D 50.000 ohm: R_D and g_m shared by every setting, R_S and C_S per
# setting.

derived = Ctle.from_response("ctle", tb, f_zero_hz=53.125e9 / 4, f_pole1_hz=53.125e9 / 4, f_pole2_hz=53.125e9,
                             dc_gain_db=np.arange(0.0, -12.5, -1.0), c_l_f=59.917e-15, index=11)
at = derived.circuit.at(11)
print(f"from the response: R_D {at.r_d_ohm:.1f} ohm, g_m {at.g_m_s * 1e3:.2f} mS, at g_DC {derived.dc_gain_db:.0f} dB R_S "
      f"{at.r_s_ohm:.1f} ohm and C_S {at.c_s_f * 1e15:.0f} fF, peaking {derived.peaking_db:.2f} dB")

# %%
# The block's two switches: ``circuit_noise=False`` draws and weighs none of the circuit's noise, the same to the bit as
# the circuit at 0 K; ``compression=False`` runs the circuit linear, the tail current kept for its power figure.

print(f"circuit_noise off: noise sources {[s.source_id for s in derived.quiet().linear([1e9]).noise]}; compression off: "
      f"compresses {Ctle('ctle', tb, circuit=big_circuit, compression=False).compresses}, power "
      f"{big_circuit.power_w(1.0) * 1e3:.0f} mW at 1 V")

# %%
# The pair's compression: a tone's fundamental at the output against its amplitude at the input, at 1 GHz (below the zero, where
# the degeneration linearizes the pair) and at 20 GHz (where C_S has bypassed it). The law sits on the pair's current, inside the
# degeneration's loop and before the load, solved sample by sample (:func:`~linkelf.core.signal.analog.ctle_circuit.pair_output`).

big = SourceDegeneratedCtle(g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15, i_tail_a=4e-3)
fs = 1 / tb.dt_s
sections = pair_sections(big, fs)
amplitudes = np.geomspace(0.01, 1.0, 25)
curves = {}
for f_tone in (1e9, 20e9):
    n = int(round(12 / f_tone * fs))
    k = np.arange(n)
    fund = []
    for a in amplitudes:
        y, _, _ = pair_output(sections, a * np.sin(2 * np.pi * f_tone * k / fs))
        last = slice(n // 3, n)                                  # past the start
        ref = np.exp(-2j * np.pi * f_tone * k[last] / fs)
        fund.append(2 * abs(np.mean(y[last] * ref)))
    curves[f_tone] = np.asarray(fund)
    small = abs(big.h([f_tone])[0])
    one_db = amplitudes[np.argmax(curves[f_tone] < small * amplitudes * 10 ** (-1 / 20))]
    print(f"{f_tone / 1e9:g} GHz: small-signal gain {20 * math.log10(small):.2f} dB, 1 dB compression near {one_db * 1e3:.0f} mV peak")

# %%
# A design's CTLE at its circuit level: the 100G PAM4 pluggable's profile names the topology, and its builder derives the pair from
# the CTLE's response and loading (V* 0.3 V by default; every device value illustrative). The tail current, the
# power at a 1 V supply, the input-referred noise to f_b / 2 and the input 1 dB point at f_z, at g_DC -12, -6 and 0 dB.

from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile
from linkelf.system import build_link, configure

p = pam4_pluggable_profile(ctle_topology="source_degenerated")
conf = configure(build_link(p), p)
f_z = 53.125e9 / 4
fig_design = conf.link.blocks["ctle"].figures(supply_v=1.0, tone_hz=(f_z,))
names = {n.split(" at ")[0]: n for n in fig_design.names}
for i in (0, 6, 12):
    print(f"g_DC {i - 12:+d} dB: tail {fig_design['i_tail_a'].value[i] * 1e3:.2f} mA, "
          f"power {fig_design['power_w'].value[i] * 1e3:.2f} mW, "
          f"input noise {fig_design['input_noise_rms_v'].value[i] * 1e3:.3f} mV rms, "
          f"1 dB point at f_z {fig_design[names['input_1db_v']].value[i] * 1e3:.0f} mV")

# %%
# The transfer of three settings, exact and the textbook's asymptotes for one; the output noise density by source; and the
# compression at the two tones.

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13, 4.2))
fz = np.geomspace(1e8, 200e9, 600)
for i, color in zip(range(tuned.n_settings), ("#2a78d6", "#0b0b0b", "#eb6834")):
    s = tuned.at(i)
    ax1.semilogx(fz, 20 * np.log10(np.abs(s.h(fz))), color=color, linewidth=2 if i == 1 else 1.4,
                 label=f"R_S {s.r_s_ohm:.0f} ohm, peaking {s.peaking_db:.1f} dB")
asym = t.dc_gain * np.abs((1 + 1j * fz / t.f_zero_hz) / ((1 + 1j * fz / t.f_pole1_hz) * (1 + 1j * fz / t.f_pole2_hz)))
ax1.semilogx(fz, 20 * np.log10(asym), ":", color="#52514e", linewidth=1.2, label="textbook form (the middle)")
for fx in (t.f_zero_hz, t.f_pole1_hz, t.f_pole2_hz):
    ax1.axvline(fx, color="#52514e", linewidth=0.6, alpha=0.4)
ax1.set_xlabel("Frequency (Hz)")
ax1.set_ylabel("|H| (dB)")
ax1.set_title("Transfer, three settings", fontsize=10)
ax1.legend(fontsize=7, loc="lower left")
ax1.grid(True, which="both", alpha=0.25)

colors = dict(zip(CTLE_NOISE_SOURCES, ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")))
fn = np.geomspace(1e8, 200e9, 600)
nn = ctle_noise(circuit, fn)
for name in CTLE_NOISE_SOURCES:
    ax2.loglog(fn, np.sqrt(nn.output[name]) * 1e9, color=colors[name], linewidth=1.5, label=name.replace("_", " "))
ax2.loglog(fn, np.sqrt(nn.output_v2_per_hz) * 1e9, color="#0b0b0b", linewidth=2.2, label="total")
ax2.set_xlabel("Frequency (Hz)")
ax2.set_ylabel("Output noise (nV/rtHz)")
ax2.set_title("Output noise by source", fontsize=10)
ax2.legend(fontsize=8, loc="lower left")
ax2.grid(True, which="both", alpha=0.25)

for f_tone, color in ((1e9, "#2a78d6"), (20e9, "#eb6834")):
    small = abs(big.h([f_tone])[0])
    ax3.loglog(amplitudes * 1e3, curves[f_tone] * 1e3, color=color, linewidth=2, label=f"{f_tone / 1e9:g} GHz")
    ax3.loglog(amplitudes * 1e3, small * amplitudes * 1e3, ":", color=color, linewidth=1.2)
ax3.set_xlabel("Input amplitude (mV peak)")
ax3.set_ylabel("Output fundamental (mV peak)")
ax3.set_title("Compression: 4 mA tail (dotted: small signal)", fontsize=10)
ax3.legend(fontsize=8, loc="upper left")
ax3.grid(True, which="both", alpha=0.25)
fig.tight_layout()
plt.show()
