"""
Phase interpolator circuits: summed currents and blended inverters
==================================================================

A clock recovery's phase interpolator makes each code's phase from its clock's phases. Two circuits do it
(:mod:`~linkelf.core.signal.analog.interpolator_circuit`), both built here from their output's time constant on a 10 fF load, for a
quarter-rate clock at 53.125 GBd and 128 codes per turn:

- **summed currents** (:class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator`): four differential pairs on
  quadrature clocks share a load, and their tail currents are the weights: linear, 1 - x and x, which need only equal current elements,
  or sinusoidal, cos and sin, which follow the circle;
- **blended inverters** (:class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`): inverter segments of two
  neighbouring clock phases, here of eight, share a node, and the code sets how many follow each.

The first panel is the integral nonlinearity of each, the summed currents' clocks at the pairs' V*.

The second is what sets the summed currents' besides the weights: how hard the clocks drive the pairs. With pairs whose transconductance
went as their tail, linear weights would miss by 1.45 LSB here and sinusoidal ones by nothing. A pair of one width follows the square law
instead: driven gently, its transconductance goes as the square root of its tail, which bends both codes toward the quadrant's middle.
Near V* that bend nearly undoes the linear weights' own error, and the linear code is the straighter of the two. That holds with only the
quadrant's two tails on, as drawn. With all four pairs always on (``always_on=True``, twice the current) a weight is the difference of two
pairs, which bends far less, and the sinusoidal code is the straighter: the dotted lines. Well past V* the pairs switch, the clocks reach
the load as square waves, and only the load's time constant rounds them.

The third is what sets the inverters': the spacing of the two phases over the node's time constant, and the ramp of the clocks' own edges,
which straightens the blend.

The last lines print each circuit's jitter and power. The jitter is the circuit's own noise over the slope at its crossing; the table a
clock recovery reads (:meth:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator.from_circuit`) carries the nonlinearity alone.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator
from linkelf.core.signal.analog.interpolator_circuit import CmosInterpolator, CurrentSummingInterpolator
from linkelf.core.signal.analog.interpolator_contract import InterpolatorLoading, InterpolatorResponse
from linkelf.devices import load_device_table

table = load_device_table("example_finfet")
n, f_clk = 128, 53.125e9 / 4
period, load = 1 / f_clk, InterpolatorLoading(10e-15)


def summing(weights, drive=1.0, tau=0.2, always_on=False):
    """Summed currents at a clock amplitude of ``drive`` V*, the load's time constant ``tau`` of a period."""
    return CurrentSummingInterpolator.from_response(InterpolatorResponse(n, f_clk, tau * period, swing_v=0.05), load, weights=weights,
                                                    v_in_v=0.2 * drive, always_on=always_on, **CurrentSummingInterpolator.device_from_table(table))


def inverters(ratio=1.0, ramp=0.0):
    """Blended inverters, the phases' spacing ``ratio`` time constants, the clocks' edges ramping for ``ramp`` spacings."""
    return CmosInterpolator.from_response(InterpolatorResponse(n, f_clk, period / 8 / ratio), load, rise_s=ramp * period / 8,
                                          **CmosInterpolator.device_from_table(table))


circuits = {"summed currents, linear weights": summing("linear"), "summed currents, sinusoidal weights": summing("sinusoidal"),
            "blended inverters, 8 phases": inverters(1.0, 1.0)}
colors = ("#2a78d6", "#eb6834", "#1baf7a", "#8b5cf6")
fig, axes = plt.subplots(3, 1, figsize=(7.5, 10.5))
for (name, c), color in zip(circuits.items(), colors):
    p = c.performance()
    pi = PhaseInterpolator.from_circuit(c, ui_per_turn=4)
    axes[0].plot(np.arange(n), pi.inl_lsb, color=color, linewidth=2, label=name)
    print(f"{name}: INL {p.inl_peak_lsb:.2f} LSB peak, own jitter {1e15 * np.max(c.jitter_rms_s()):.0f} fs RMS at its worst code, "
          f"{1e3 * np.max(c.power_w()):.2f} mW at most")
axes[0].set_xlabel("Code (one turn: 4 UI)")
axes[0].set_ylabel("INL (LSB)")
axes[0].set_title("Integral nonlinearity over a turn, 128 codes", fontsize=10)

drive = np.linspace(0.6, 4, 18)
for weights, color in (("linear", colors[0]), ("sinusoidal", colors[1])):
    for tau, always_on, style in ((0.2, False, "-"), (0.4, False, "--"), (0.2, True, ":")):
        axes[1].plot(drive, [summing(weights, d, tau, always_on).performance().inl_peak_lsb for d in drive], color=color, linestyle=style,
                     linewidth=2, label=f"{weights}, {tau:g} of a period" + (", always on" if always_on else ""))
axes[1].set_xlabel("Clock amplitude at the pairs over their V*")
axes[1].set_ylabel("Peak INL (LSB)")
axes[1].set_title("Summed currents: a clock past V* switches the pairs", fontsize=10)

ratio = np.linspace(0.4, 3, 14)
for ramp, color in ((0.0, colors[3]), (1.0, colors[2]), (2.0, colors[0])):
    axes[2].plot(ratio, [inverters(r, ramp).performance().inl_peak_lsb for r in ratio], color=color, linewidth=2,
                 label=f"edges ramping for {ramp:g} spacings" if ramp else "steps")
axes[2].set_xlabel("Phase spacing over the node's time constant")
axes[2].set_ylabel("Peak INL (LSB)")
axes[2].set_title("Blended inverters: a slower node and slower edges are straighter", fontsize=10)
for ax in axes:
    ax.grid(True, alpha=0.25)
    ax.set_ylim(bottom=None if ax is axes[0] else 0)
    ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
