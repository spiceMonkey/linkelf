"""
A CTLE and a TIA: the system, then its circuit
==============================================

A circuit block is first a system level: the response per setting, the capacitance its output drives, and the noise and
compression stated with where they came from. :meth:`linkelf.blocks.Ctle.with_circuit` then derives a topology from that response
and loading: here a source-degenerated pair, whose drain resistor, transconductance and degeneration per setting follow in
closed form. The derived circuit gives the stated response back at every setting, and its own noise and swing replace the stated
ones, which stay beside them for comparison (:meth:`linkelf.blocks.Ctle.figures`).

A TIA's system level here is second order, a Butterworth response with an averaged noise figure, which with no circuit runs as the
flat density whose RMS over the bandwidth is the figure. :meth:`linkelf.blocks.Tia.with_circuit` derives a shunt-feedback loop
with the same response and calibrates its amplifier's noise to the same figure. A one-pole response is refused: no shunt-feedback
circuit gives a single exact pole.
"""

import warnings

import matplotlib.pyplot as plt
import numpy as np

from linkelf import viz
from linkelf.blocks import Ctle, CtleStage, Tia
from linkelf.blocks.stages import TransferCurve
from linkelf.core.operators.filters import zpk_response
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle
from linkelf.core.signal.analog.ctle_contract import CtleLoading
from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia
from linkelf.core.signal.analog.tia_contract import TiaLoading
from linkelf.core.types import FigureSource, TimeBase
from linkelf.warn import NotFromCircuitWarning

f_b = 53.125e9
tb = TimeBase(ui_s=1 / f_b, samples_per_ui=32)

# the system level: three settings of one family, the load, a stated noise and its source
system = Ctle("ctle", tb, CtleStage(f_b / 4, f_b / 4, f_b, (-12.0, -9.0, -6.0)), index=1, loading=CtleLoading(40e-15),
              noise_v_per_rthz=8e-9, noise_source=FigureSource("design", "the receiver's budget"))
# the circuit level: a pair derived from that response and load, with V* = 0.2 V for its tail current
circuit = system.with_circuit(SourceDegeneratedCtle, v_star_v=0.2)
fig = circuit.figures(supply_v=0.9)
print(fig.table())

f = np.geomspace(1e8, 2 * f_b, 400)
stated = [zpk_response(f, z) for z in system.filter.zpk]
for k, g in enumerate((-12.0, -9.0, -6.0)):
    h = circuit.circuit.at(k).transfer(f)
    want = zpk_response(f, Ctle("c", tb, CtleStage(f_b / 4, f_b / 4, f_b, g)).filter.zpk[0])
    assert np.allclose(h, want, rtol=1e-12, atol=0.0)                  # the response back, at every setting
print(f"stated noise {fig.stated_value('input_noise_v_per_rthz') * 1e9:.1f} nV/rtHz, the pair's own averaged to f_b / 2 "
      f"{fig['input_noise_v_per_rthz'].value[1] * 1e9:.2f} nV/rtHz (setting 1)")

# %%
# The TIA: a second-order system level, then its shunt-feedback loop
tia = Tia("tia", tb, 400.0, 40e9, q=2 ** -0.5, loading=TiaLoading(105.9e-15, 40e-15), averaged_noise_a_per_rthz=20e-12,
          noise_source=FigureSource("measurement", "a data sheet"))
loop = tia.with_circuit(ShuntFeedbackTia)
print(loop.figures().table())
try:
    Tia("tia", tb, 400.0, 40e9, loading=TiaLoading(105.9e-15)).with_circuit(ShuntFeedbackTia)
except UnrealizableResponse as e:
    print("refused:", str(e).split(":")[0])

# a stated curve no TIA topology models yet stays in the run, and is said
with warnings.catch_warnings(record=True) as said:
    warnings.simplefilter("always")
    tia.__class__("tia", tb, 400.0, 40e9, q=2 ** -0.5, loading=TiaLoading(105.9e-15, 40e-15),
                  transfer_curve=TransferCurve.saturation(output_swing_v=0.6, source="data sheet")).with_circuit(ShuntFeedbackTia)
print([type(w.message).__name__ for w in said if issubclass(w.category, NotFromCircuitWarning)])

with viz.style():
    fig_, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6))
    for k, g in enumerate((-12.0, -9.0, -6.0)):
        a.semilogx(f / 1e9, 20 * np.log10(np.abs(circuit.circuit.at(k).transfer(f))), label=f"circuit, g_DC {g:g} dB")
    a.semilogx(f / 1e9, 20 * np.log10(np.abs(np.prod(stated, axis=0))), "k:", label="stated, setting 1")
    a.set(xlabel="frequency (GHz)", ylabel="gain (dB)", title="CTLE: the derived pair per setting")
    a.legend(fontsize=8)
    ft = np.geomspace(1e8, 200e9, 400)
    b.semilogx(ft / 1e9, 20 * np.log10(np.abs(np.prod([zpk_response(ft, z) for z in tia.filter.zpk], axis=0))), "k:",
               label="stated, Q = 0.707")
    b.semilogx(ft / 1e9, 20 * np.log10(np.abs(loop.circuit.transfer(ft))), label="shunt-feedback loop")
    b.set(xlabel="frequency (GHz)", ylabel="Z_T (dB ohm)", title="TIA: the loop and its buffer")
    b.legend(fontsize=8)
    fig_.tight_layout()
