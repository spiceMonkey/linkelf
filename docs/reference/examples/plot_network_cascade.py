"""
Network cascade: the ripple a product per block cannot have
===========================================================

Reflections belong to a network, not to a block. Two blocks with a capacitor each, the capacitors
100 mm apart on a matched line, have no ripple of their own: each block's S21 falls smoothly. Between them lies the
round trip of the line, and that is in neither block. The cascade
(:func:`linkelf.core.signal.analog.network.cascade_network`) has it, with period 1 / (2 tau), and the product of the two S21 does
not.

So S-parameter blocks have no transfer function of their own. Adjacent ones cascade first, and only then
:func:`linkelf.blocks.network_section` converts, once, with IEEE 802.3 Eq. (93A-18) and the terminations at the two
ends. The second plot closes the same line with a mismatched source and load, and the third shows the same in time:
the reflection arrives two line delays after the first edge. The last two take the same step to both modes of a
pair: a skew in one block undone in the next, which a cascade of the differential part alone cannot see.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.sparams import mixed_s4p
from linkelf.core.types import Chunk, TimeBase
from linkelf.blocks import BoardNetwork, NetworkSection, RxPort, S4pNetwork, TxPort, network_section
from linkelf.io.touchstone import mixed_mode

f = np.linspace(0.0, 30e9, 3001)
tb = TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=32)
tau_ns_per_mm, mm, c_f = 0.0064, 100.0, 300e-15
tau_s = mm * tau_ns_per_mm * 1e-9
lossy = [0.0, 3e-4, 3e-5]

left = BoardNetwork("left", mm / 2, 100.0, lossy, tau_ns_per_mm, c_near_f=c_f)
right = BoardNetwork("right", mm / 2, 100.0, lossy, tau_ns_per_mm, c_far_f=c_f)

cascade = network_section([left, right], f_hz=f).s.s21
product = left.two_port(f).s21 * right.two_port(f).s21


def db(x):
    return 20 * np.log10(np.abs(x))


peaks = np.flatnonzero((db(cascade)[1:-1] > db(cascade)[:-2]) & (db(cascade)[1:-1] >= db(cascade)[2:])) + 1
period = np.median(np.diff(f[peaks]))
print(f"ripple period {period / 1e6:.0f} MHz; 1 / (2 tau) = {1 / (2 * tau_s) / 1e6:.0f} MHz")
print(f"largest |cascade / product| {np.ptp(db(cascade / product)):.2f} dB peak to peak")
assert abs(period * 2 * tau_s - 1) < 0.02
assert np.all(np.diff(db(product)) <= 1e-9)                                # the product falls with no ripple at all

fig, ax = plt.subplots(figsize=(6.5, 3.6), constrained_layout=True)
ax.plot(f / 1e9, db(product), label="product of each block's S21")
ax.plot(f / 1e9, db(cascade), label="cascade")
ax.set(xlabel="f (GHz)", ylabel="|S21| (dB)", title="Two capacitors, one in each block")
ax.legend()

# %%
# The ends of the section
# -----------------------
# A source and a load are terminations of the section, not blocks of their own. Here a 30 ohm source and a 90 ohm
# load per leg close the same line. A transfer function per end would be flat; the network has a ripple at the same
# period, because the line now has a reflection at each end.

source, load = TxPort("tx_out", r_ohm=30.0), RxPort("rx_in", r_ohm=90.0)
closed = network_section([left, right], source, load, f)
print(f"unit {closed.unit}, DC gain {abs(closed.h[0]):.3f}: 2 R_L / (R_s + R_L) = {2 * 90 / 120:.3f}")
assert abs(abs(closed.h[0]) - 1.5) < 1e-3

fig, ax = plt.subplots(figsize=(6.5, 3.6), constrained_layout=True)
ax.plot(f / 1e9, db(cascade), label="matched ends")
ax.plot(f / 1e9, db(closed.h), label="30 ohm source, 90 ohm load")
ax.set(xlabel="f (GHz)", ylabel="|H| (dB)", title="The same network, closed by its terminations")
ax.legend()

# %%
# The same in time
# ----------------
# One block per section, :class:`linkelf.blocks.NetworkSection`: H(f) becomes one FIR, and the time-domain engine
# runs it. A fast edge shows the line's first arrival and, two line delays later, the reflection from the mismatched
# ends: the second step that a per-block product would not have.

section = NetworkSection("section", [left, right], tb, source, load)
step = np.r_[np.zeros(64), np.ones(2000)]
out = section.process(Chunk(step, 0, tb), section.init_state(tb, None)).out.values
t_ns = (np.arange(step.size) - 64) * tb.dt_s * 1e9
arrival = t_ns[np.argmax(out > 0.5 * out[np.searchsorted(t_ns, 1.5 * tau_s * 1e9)])]
print(f"first arrival at {arrival:.3f} ns; line delay {tau_s * 1e9:.3f} ns")
assert abs(arrival - tau_s * 1e9) < 0.05

fig, ax = plt.subplots(figsize=(6.5, 3.6), constrained_layout=True)
ax.plot(t_ns, out)
ax.axvline(tau_s * 1e9, ls=":", color="0.5")
ax.axvline(3 * tau_s * 1e9, ls=":", color="0.5")
ax.set(xlabel="t (ns)", ylabel="output per input (V/V)", xlim=(-0.2, 2.2), title="Step through the section: tau and 3 tau")

# %%
# Both modes: conversion and back
# -------------------------------
# One differential port per side is physically four pins, and a pair has two modes. SDD is one quarter of what the
# pins hold. Here are two blocks, each a matched through of 300 ps per leg. In the first the + leg is 12 ps late, and
# in the second the - leg is. Each block alone loses signal to the common mode, because its legs disagree.
#
# Together the legs meet again, so the pair is a plain line of 612 ps with no loss at all. That takes both modes: the
# signal goes to common mode in the first block and comes back in the second. :func:`linkelf.core.signal.analog.sparams.cascade_mixed`
# has that path, and the cascade of the differential part alone has not, so it reports a loss that is not there. The
# gap is exactly the term SDC21 of the second block times SCD21 of the first. ``ports=2`` on the section takes that
# cascade from the same blocks, so the two are one keyword apart.


def skewed(late_plus_s, late_minus_s, delay_s=300e-12):
    """A matched through per leg, on the pins (in+, in-, out+, out-), taken to both modes."""
    pins = np.zeros((f.size, 4, 4), dtype=complex)
    pins[:, 2, 0] = pins[:, 0, 2] = np.exp(-2j * np.pi * f * (delay_s + late_plus_s))
    pins[:, 3, 1] = pins[:, 1, 3] = np.exp(-2j * np.pi * f * (delay_s + late_minus_s))
    return mixed_s4p(mixed_mode(pins))


skew_s = 12e-12
first = S4pNetwork("first", f, skewed(skew_s, 0.0))
second = S4pNetwork("second", f, skewed(0.0, skew_s))
both_modes = network_section([first, second])
sdd_only = network_section([first, second], ports=2)
gap = both_modes.h - sdd_only.h
print(f"at 30 GHz: both modes {db(both_modes.h)[-1]:.2f} dB, SDD alone {db(sdd_only.h)[-1]:.2f} dB")
print(f"largest |gap - SDC21 SCD21|: {np.max(np.abs(gap - second.s.sdc.s21 * first.s.scd.s21)):.1e}")
assert np.max(np.abs(np.abs(both_modes.h) - 1)) < 1e-12
assert np.max(np.abs(gap - second.s.sdc.s21 * first.s.scd.s21)) < 1e-12

fig, ax = plt.subplots(figsize=(6.5, 3.6), constrained_layout=True)
ax.plot(f / 1e9, db(both_modes.h), label="both modes, ports=4")
ax.plot(f / 1e9, db(sdd_only.h), label="SDD alone, ports=2")
ax.set(xlabel="f (GHz)", ylabel="|H| (dB)", ylim=(-30, 1), title="A skew undone in the next block")
ax.legend()

# %%
# What stays in common mode
# -------------------------
# A section gives the through, and the transfers between the modes as separate results. A skew that is not undone
# leaves a common-mode voltage at the load, ``modes.cd``, which is half of SCD21 because V_c is the mean of the legs,
# with its first peak at 1 / (2 skew). The time-domain engine runs the through. A receiver here reads only the
# differential mode, so what stays in common mode is a result for analysis and no waveform carries it.

kept = network_section([first, BoardNetwork("line", 30.0, 100.0, lossy, tau_ns_per_mm, ports=4, z_cm_ohm=25.0)])
print(f"|cd| at 30 GHz {abs(kept.modes.cd[-1]):.3f}; first block's |SCD21| / 2 {abs(first.s.scd.s21[-1]) / 2:.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.6), constrained_layout=True)
ax.plot(f / 1e9, np.abs(kept.modes.dd), label="dd, the through")
ax.plot(f / 1e9, np.abs(kept.modes.cd), label="cd, common mode per differential input")
ax.set(xlabel="f (GHz)", ylabel="|V at the load| per V", title="One skewed block: where the signal goes")
ax.legend()
plt.show()
