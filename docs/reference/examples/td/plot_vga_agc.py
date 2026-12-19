"""
VGA and gain control: Fixed by a rule, Live by an AGC
======================================================

A VGA sits in front of an ADC of fixed full scale. Its gain can be solved once by the clip rule
(:func:`linkelf.core.analysis.clipping.vga_solve_gain`, the Fixed mode of gain control), which puts the rule's level on
the full scale, so the step referred to the VGA's input is the rule's at any full scale. Or an AGC
(:class:`linkelf.engines.adapters.GainControl`, Live) measures the level at the ADC input every ``update_ui`` UI
and moves the gain, ``latency_ui`` UI later, in the engine's closed-loop mode.

The link here is NRZ with no intersymbol interference, so the level at the sampler is constant and the
measured gain follows the linear model :func:`linkelf.core.signal.dsp.agc.agc_settling` exactly when the latency is a
whole number of update intervals.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.agc import agc_settling
from linkelf.core.signal.analog.vga import vga_gain
from linkelf.core.analysis.clipping import vga_solve_gain
from linkelf.core.types import Stimulus, TimeBase
from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler, Vga
from linkelf.engines.adapters import GainControl
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

# %%
# Fixed: the solved gain does not depend on the range, the level does not move
h = np.array([0.02, -0.06, 0.30, 0.12, 0.05, -0.02, 0.01])                  # pulse at the ADC with the VGA at 0 dB
for full_scale in (0.25, 0.5, 1.0):
    s = vga_solve_gain(h, 4, full_scale, p_qc=1e-5, sigma_noise_v=0.012, bin_v=1e-4)
    print(f"F = {full_scale:.2f} V: gain {s.gain.gain_db:6.2f} dB, level at the VGA's input {s.clip_v * 1e3:.2f} mV, "
          f"clip probability {s.clip_probability:.2e}")

print("the knob: 7.3 dB asked of a 0.5 dB step, limited to 6 dB:", vga_gain(7.3, max_db=6.0, step_db=0.5))

# %%
# Live: an AGC from 6 dB under its target
F_B, M, U = 26.5625e9, 16, 64
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
tx = PamTransmitter("tx", tb, n_levels=2)
level = float(tx.symbol_response()[M // 2 + tx.delay_samples])        # mid-UI, after the transmitter's half-UI hold
profile = Profile("nrz", "design", {"n_levels": Parameter("n_levels", 2)})

fig, ax = plt.subplots(figsize=(6.4, 3.2))
for i, (kp, latency, color) in enumerate([(0.2, U, "#2a78d6"), (0.1, 3 * U, "#eb6834")]):
    link = Link.chain(tx, Vga("vga", tb, gain_db=-6.0, gain_input=True), Sampler("s", tb, phase_samples=M // 2 + tx.delay_samples),
                      DecisionFeedback("dfe", level * pam_levels(2), tb))
    link.adapters["agc"] = GainControl("agc", tb, mode="live", target=level, kp=kp, update_ui=U, latency_ui=latency)
    link.add_route("agc", "vga", "gain", latency)
    r = TimeDomainEngine().run(configure(link, profile), Stimulus("random"), 6000, mode="closed_loop", skip_ui=3000)
    rows = r.values["loops"]["agc"]["updates"]
    model = agc_settling(6.0, kp, 0.0, U, latency, rows.shape[0]).gain_db - 6.0
    print(f"kp {kp}, latency {latency} UI: largest difference from the model {np.max(np.abs(rows[:, 4] - model)):.1e} dB")
    ax.plot(rows[:, 0], model, color=color, label=f"Model, kp {kp}, latency {latency} UI")
    ax.plot(rows[:, 0], rows[:, 4], "x", color=color, markersize=5, label="Measured")
ax.set_xlabel("Symbol index (UI)")
ax.set_ylabel("VGA gain (dB)")
ax.legend()
fig.tight_layout()
plt.show()
