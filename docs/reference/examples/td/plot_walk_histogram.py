"""
One link, two analyses: a histogram against the PDF
===================================================

The same blocks through both engines. :func:`linkelf.engines.statistical.walk.walk` reads the link's stages and builds the PDF of what
the decision sees, less the cursor; the time-domain engine runs random symbols and counts the same quantity. One is a probability and
the other a realization, so they meet within counting error, shown here as the two curves' tails.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import ConvolutionFIR, Ctle, CtleStage, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines.statistical.walk import walk
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.system import configure

M = 8
tb = TimeBase(ui_s=1e-10, samples_per_ui=M)
t = np.arange(12 * M, dtype=float)
channel = (1 - 0.35 ** (1 / M)) * 0.35 ** (t / M)                # the channel's impulse response, a short decay
f = np.linspace(0.0, 5e9, 65)
noise = NoiseSource.voltage("n", f_hz=f, psd_v2_per_hz=np.full(f.size, 0.02 ** 2 / 5e9))

tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.5)
link = Link.chain(tx, ConvolutionFIR("channel", channel, tb), Ctle("ctle", tb, CtleStage(1e9, 4e9, 2e10, -3.0)),
                  Sampler("sampler", tb, phase_samples=M + 1 + tx.delay_samples),       # after the transmitter's half-UI hold
                  NoiseAdder("n", (noise,), tb, kind="samples"), DecisionFeedback("dfe", 0.5 * pam_levels(2), tb, taps=()))
conf = configure(link)

r = walk(conf)
run = TimeDomainEngine().run(conf, Stimulus("random"), 200000, seed=1, record=("n",))
start, y = run.values["outputs"]["n"]
symbols = pam_levels(2)[np.asarray(run.values["symbols"], dtype=int)]
n = min(y.size, symbols.size) - 200
delay = max(range(80), key=lambda d: abs(np.dot(y[d: d + n], symbols[:n])))             # the link's delay, in UI
error = y[delay + 100: delay + n] - float(r.fom.sbr[r.cursor]) * symbols[100: n]

edges = np.linspace(r.pdf.x_v[0], r.pdf.x_v[-1], 91)
counted, edges = np.histogram(error, edges)
centres = (edges[:-1] + edges[1:]) / 2
tail = np.interp(edges, r.pdf.x_v, np.cumsum(r.pdf.y / np.sum(r.pdf.y)))
expected = np.diff(tail) * error.size

fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.semilogy(centres * 1e3, expected, color="#2a78d6", label="the walk's PDF, as counts per bin")
ax.semilogy(centres * 1e3, counted, ".", color="#eb6834", label="time-domain run, 200000 symbols")
ax.set_ylim(0.5, None)
ax.set_xlabel("what the decision sees, less the cursor (mV)")
ax.set_ylabel("Count")
ax.legend()
plt.show()
