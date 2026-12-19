"""
A TIA from its circuit
======================

The guide's TIA page (:doc:`/guide/tia_circuit`) in one run. A shunt-feedback TIA is built from its circuit
(:meth:`Tia.from_shunt_feedback <linkelf.blocks.analog.Tia.from_shunt_feedback>`): an amplifier of DC gain 8 with
its pole at 45 GHz, R_F = 400 ohm with C_F = 2 fF, and 100 fF at the summing node (a 60 fF photodiode and the amplifier's 40 fF).
Its transimpedance is second order (:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`), and its noise
(:func:`~linkelf.core.noise.devices.tia_noise`) comes from its sources, each through its own transfer: R_F's thermal noise, the amplifier's input current, its input voltage e_n (whose share rises
as f^2 with the summing node's capacitance) and its output stage. The block takes that noise as its output-referred form, and
``configure`` places it as it places every block's noise.

Every value is illustrative, a high-speed design of the kind the lectures on TIAs describe, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Link, Tia, place_noise
from linkelf.core.noise import declarations as NS
from linkelf.core.noise.devices import TIA_NOISE_SOURCES, tia_noise
from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia, feedback_capacitance_for_q
from linkelf.core.types import TimeBase

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)

# %%
# The circuit alone: its transimpedance, Q and bandwidth, and C_F for a maximally flat (Butterworth) response.

circuit = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15, e_n_v_per_rthz=0.58e-9,
                           i_n_a_per_rthz=2e-12, e_out_v_per_rthz=1e-9)
print(f"R_T {circuit.dc_transimpedance_ohm:.1f} ohm, f0 {circuit.natural_frequency_hz / 1e9:.2f} GHz, Q {circuit.q:.3f}, "
      f"-3 dB at {circuit.bandwidth_hz / 1e9:.2f} GHz, peaking {circuit.peaking_db:.4f} dB, R_in {circuit.input_resistance_ohm:.1f} ohm")
c_f = feedback_capacitance_for_q(2 ** -0.5, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_t_f=circuit.c_t_f)
print(f"C_F for Q = 0.7071: {c_f * 1e15:.3f} fF")

# %%
# Its noise per source: the output densities, each source's share of the output variance to twice the bandwidth, and the
# input-referred noise as a receiver quotes it (the output's RMS over R_T, and that over the root of the bandwidth).

f = np.linspace(0.0, 2 * circuit.bandwidth_hz, 4001)
noise = tia_noise(circuit, f)
rms_in = np.sqrt(noise.output_variance_v2()["total"]) / circuit.dc_transimpedance_ohm
print({k: round(v, 3) for k, v in noise.shares().items()})
print(f"input-referred: {rms_in * 1e6:.2f} uA RMS, {rms_in / np.sqrt(circuit.bandwidth_hz) * 1e12:.2f} pA/rtHz averaged")

# %%
# As a block: its transfer is the circuit's, sampled by the bilinear transform, and its noise the block's output-referred form,
# ``tia.output_noise``, placed once after it. A link gives it to ``configure(link, profile, noise=...)`` the same way.

tia = Tia.from_shunt_feedback("tia", tb, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15,
                              e_n_v_per_rthz=0.58e-9, i_n_a_per_rthz=2e-12, e_out_v_per_rthz=1e-9)
placed = place_noise(Link.chain(tia), NS.NoiseSet(blocks=(tia.block_noise(),)))
print(placed.record[0]["source_id"], "at", placed.record[0]["node"], "->", list(placed.link.through))

# %%
# The one-pole stand-in of the same DC transimpedance and -3 dB bandwidth: for a white input current it reads the output noise
# high by the ratio of the two noise bandwidths, pi / 2 against the circuit's.

one_pole = Tia("one_pole", tb, circuit.dc_transimpedance_ohm, circuit.bandwidth_hz)
g = np.linspace(0.0, 0.5 / tb.dt_s, 16385)
ratio = np.trapezoid(np.abs(one_pole.z_t(g)) ** 2, g) / np.trapezoid(np.abs(tia.z_t(g)) ** 2, g)
print(f"one pole / circuit, a white current's output variance on this grid: {ratio:.3f}")

# %%
# The transimpedance of the circuit and of its one-pole stand-in, and the output noise density by source.

colors = dict(zip(TIA_NOISE_SOURCES, ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
fz = np.geomspace(1e8, 200e9, 600)
ax1.semilogx(fz, 20 * np.log10(np.abs(tia.z_t(fz))), color="#0b0b0b", linewidth=2, label="circuit (block)")
ax1.semilogx(fz, 20 * np.log10(np.abs(one_pole.z_t(fz))), "--", color="#52514e", linewidth=1.5, label="one pole, same R_T and -3 dB")
ax1.axvline(circuit.bandwidth_hz, color="#52514e", linewidth=0.8, alpha=0.5)
ax1.set_ylim(20 * np.log10(circuit.dc_transimpedance_ohm) - 30, 20 * np.log10(circuit.dc_transimpedance_ohm) + 5)
ax1.set_xlabel("Frequency (Hz)")
ax1.set_ylabel("|Z_T| (dB ohm)")
ax1.set_title(f"Z_T: Q {circuit.q:.2f}, -3 dB at {circuit.bandwidth_hz / 1e9:.1f} GHz", fontsize=10)
ax1.legend(fontsize=8, loc="lower left")
ax1.grid(True, which="both", alpha=0.25)

fn = np.geomspace(1e8, 200e9, 600)
n = tia_noise(circuit, fn)
for name in TIA_NOISE_SOURCES:
    ax2.loglog(fn, np.sqrt(n.output[name]) * 1e9, color=colors[name], linewidth=1.5, label=name.replace("_", " "))
ax2.loglog(fn, np.sqrt(n.output_v2_per_hz) * 1e9, color="#0b0b0b", linewidth=2.2, label="total")
ax2.axvline(circuit.bandwidth_hz, color="#52514e", linewidth=0.8, alpha=0.5)
ax2.set_xlabel("Frequency (Hz)")
ax2.set_ylabel("Output noise (nV/rtHz)")
ax2.set_title("Output noise by source, each through its own transfer", fontsize=10)
ax2.legend(fontsize=8, loc="lower left")
ax2.grid(True, which="both", alpha=0.25)
fig.tight_layout()
plt.show()
