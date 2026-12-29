"""
A receive FFE's delays: coils or buffers
========================================

An FFE before the sampler needs analog delays. Two circuits make them (:mod:`~linkelf.core.signal.analog.rx_ffe_circuit`), both attached to an
:class:`~linkelf.blocks.receiver.AnalogFfe` by its :meth:`~linkelf.blocks.receiver.AnalogFfe.with_circuit`, here for three taps a UI apart on the
example device table:

- **a line of coils** (:class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`): sections of a series coil and a shunt capacitance, the
  taps' gates part of it. More sections, more bandwidth, and no current;
- **a line of buffers** (:class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`): stages whose poles are the delay. More stages widen
  a cell only as the root of their number, and past some number a stage cannot drive the next in its share of the delay, whatever its current.

The first panel is each line's response from tap 1 to tap 2 for a delay of one UI at 53.125 GBd. The second is the widest cell of buffers against the baud
rate, at one UI and at half of one, beside half the baud rate, the edge of what the signal needs: a cell of buffers a UI long is already 3 dB down
there near 60 GBd at its most stages, with little to spare below it. The third is the input at which each tap's pair compresses, against its weight: a weight set by slices of the pair keeps the
pair's V*, one set by turning down its tail loses it with the weight (by the square law, which a real pair leaves for weak inversion below about a third
of its range).

The lines print each circuit's power and noise at 25.78 GBd, where both exist.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import AnalogFfe
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.rx_ffe_circuit import BufferLineFfe, LcLineFfe
from linkelf.core.signal.analog.rx_ffe_contract import RxFfeLoading, RxFfeResponse
from linkelf.core.types import TimeBase
from linkelf.devices import load_device_table

table, load, full = load_device_table("example_finfet"), RxFfeLoading(10e-15), (0.2, 1.0, 0.3)
dev = LcLineFfe.device_from_table(table)
coils = dict(coil_q=15, coil_q_f_hz=26.6e9)


def cells(delay_s, n, topology=LcLineFfe, **kw):
    """Two cells of ``delay_s`` with ``n`` sections or stages each."""
    part = {"sections" if topology is LcLineFfe else "stages": n}
    return topology.from_response(RxFfeResponse((delay_s, delay_s), full, 3e-12), load, **dev, **part, **kw)


ui = 1 / 53.125e9
f = np.linspace(0, 100e9, 801)
colors = ("#2a78d6", "#eb6834", "#1baf7a", "#8b5cf6")
fig, axes = plt.subplots(3, 1, figsize=(7.5, 10.5))
ax = axes[0]
for c, name, color, style in ((cells(ui, 4, **coils), "coils, 4 sections", colors[0], "-"), (cells(ui, 8, **coils), "coils, 8 sections", colors[2], "-"),
                              (cells(ui, 4, BufferLineFfe), "buffers, 4 stages", colors[1], "--"), (cells(ui, 16, BufferLineFfe), "buffers, 16 stages", colors[3], "--")):
    h = np.abs(c.line_response(f))
    ax.plot(f / 1e9, 20 * np.log10(np.maximum(h[2] / h[1], 1e-6) * h[1, 0] / h[2, 0]), color=color, linestyle=style, linewidth=2, label=name)
ax.axvline(26.5625, color="#52514e", linewidth=1, alpha=0.5)
ax.set_ylim(-20, 6)
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("A cell's response (dB)")
ax.set_title("A delay of one UI at 53.125 GBd", fontsize=10)

ax = axes[1]
baud = np.linspace(5e9, 60e9, 23)
for share, color in ((1.0, colors[1]), (0.5, colors[3])):
    widest = []
    for b in baud:
        best = 0.0
        for n in range(1, 65):
            try:
                best = float(np.min(cells(share / b, n, BufferLineFfe).cell_bandwidths_hz()))
            except UnrealizableResponse:
                break
        widest.append(best)
    ax.plot(baud / 1e9, np.array(widest) / 1e9, color=color, linewidth=2, label=f"widest cell of buffers, {share:g} UI")
ax.plot(baud / 1e9, baud / 2e9, color="#52514e", linestyle="--", linewidth=1.5, label="half the baud rate")
ax.set_xlabel("Baud rate (GBd)")
ax.set_ylabel("Bandwidth (GHz)")
ax.set_title("What a line of buffers can pass", fontsize=10)

ax = axes[2]
weight = np.linspace(0.05, 1.0, 20)
for how, color in (("sliced", colors[0]), ("tail", colors[1])):
    c = cells(ui, 4, weighting=how, **coils)
    x = np.linspace(1e-3, 0.4, 4000)
    at = []
    for w in weight:
        law = c.tap_laws((0.0, w, 0.0))[1]
        at.append(x[np.argmax(law(x) / (w * x) < 10 ** (-1 / 20))])
    ax.plot(weight, 1e3 * np.array(at), color=color, linewidth=2, label={"sliced": "slices of pair and tail", "tail": "the tail turned down"}[how])
ax.set_xlabel("The tap's weight over its largest")
ax.set_ylabel("Input 1 dB point (mV)")
ax.set_title("How a tap's pair compresses", fontsize=10)
for ax in axes:
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8)
fig.tight_layout()

tb = TimeBase(ui_s=1 / 25.78125e9, samples_per_ui=32)
ffe = AnalogFfe("rx_ffe", tb, taps=(-0.1, 1.0, -0.25), cell_bandwidth_hz=15e9, summer_bandwidth_hz=25e9, loading=load)
for topology, kw in ((LcLineFfe, coils), (BufferLineFfe, {})):
    got = ffe.with_circuit(topology, **dev, **kw).figures()
    print(f"{topology.__name__} at 25.78 GBd: cells of {got['cell_bandwidth_hz'].value / 1e9:.1f} GHz, {1e3 * got['line_power_w'].value:.2f} mW in the line and "
          f"{1e3 * got['summer_power_w'].value:.2f} mW in the summer, {1e3 * got['noise_rms_v'].value:.2f} mV RMS of its own noise")
plt.show()
