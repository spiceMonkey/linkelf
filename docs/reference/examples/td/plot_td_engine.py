"""
The time-domain engine: a link with crosstalk, noise and jitter
===============================================================

Blocks (:mod:`linkelf.blocks`) connected as a :class:`~linkelf.blocks.Link` and run by
:class:`~linkelf.engines.timedomain.TimeDomainEngine` in chunks: a PAM4 transmitter with Tx FFE and
Tx jitter, a channel FIR, a FEXT aggressor from its own seed, a CTLE, receiver noise, a sampler at the
pulse peak with Rx jitter, and a slicer with a 2-tap DFE. The engine aligns the decisions with the
transmitted symbols and counts errors. The same run in chunks of 300 UI gives the same decisions.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.blocks import (ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, RationalFilter,
                              Sampler)
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
n = np.arange(600)
h = (n / 10.0) ** 2 * np.exp(-n / 10.0)
h /= h.sum()                                                    # a simple low-pass channel, unit DC gain

tx = PamTransmitter("tx", tb, ffe_taps=(-0.08, 0.84, -0.08), jitter_rj_ui=0.01, jitter_dd_ui=0.02)
channel = ConvolutionFIR("channel", h, tb)
ctle = RationalFilter("ctle", ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0), tb)
pulse = sos_chunk(ctle.sos, np.convolve(tx.symbol_response(), h)).y
c = int(np.argmax(pulse))                                       # cursor of symbol 0
rx_noise = NoiseSource.voltage("rx_thermal", f_hz=[0.0, 1 / tb.dt_s / 2], psd_v2_per_hz=[2e-18, 2e-18])
link = Link.chain(tx, channel, ctle, NoiseAdder("rx_noise", (rx_noise,), tb),
                  Sampler("sampler", tb, phase_samples=c, jitter_rj_ui=0.01, max_offset_ui=0.2),
                  DecisionFeedback("dfe", pulse[c] * pam_levels(4), tb,
                                   taps=tuple(pulse[c + 32 * np.arange(1, 3)] / pulse[c])))
link.add_aggressor("fext", [PamTransmitter("tx_fext", tb), ConvolutionFIR("xt", 0.15 * np.diff(np.r_[0, h]), tb)],
                   join_before="ctle")

profile = Profile("example", "design", {"n_levels": Parameter("n_levels", 4)})
engine = TimeDomainEngine()
# No clock recovery follows this transmitter's jitter, so each run says so with an UntrackedJitterWarning: the run counts all
# of the jitter, its slow part too, as a receiver without a clock recovery would see it.
r = engine.run(configure(link, profile), Stimulus("PRBS13Q"), 40_000, seed=1, record=("sampler",))
r300 = engine.run(configure(link, profile), Stimulus("PRBS13Q"), 40_000, seed=1, chunk_size=300)
e = r.values["errors"]
print(f"chunks: {r.provenance.chunk_ui} UI ({r.provenance.chunk_choice}); delay {r.values['delay_ui']} UI")
print(f"{e.symbol_errors} symbol errors in {e.n_symbols} (SER {e.ser:.2e}); "
      f"300-UI chunks give the same decisions: {np.array_equal(r.values['decisions'][1], r300.values['decisions'][1])}")

start, x = r.values["outputs"]["sampler"]
sym = r.values["symbols"].astype(int)[start: start + x.size]
fig, ax = plt.subplots(figsize=(6.5, 3.4))
colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
for lev in range(4):
    ax.hist(x[2000:][sym[2000:] == lev] * 1e3, bins=120, histtype="step", color=colors[lev], label=f"symbol {lev}")
ax.set_xlabel("Sample at the slicer, before the DFE (mV)")
ax.set_ylabel("Count")
ax.legend()
plt.show()
