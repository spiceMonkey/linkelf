"""
How the time domain runs a link: one block's filter, then its curve
===================================================================

The user guide's page on the time-domain engine (:doc:`/guide/time_domain`). A PAM4 transmitter at 53.125 GBd, 32 samples per UI,
drives a :class:`~linkelf.blocks.analog.TxDriver` whose 30 GHz Bessel-Thomson response is followed by a compressing transfer curve
(:meth:`TransferCurve.compression <linkelf.blocks.stages.TransferCurve.compression>`, 1 dB down at 0.3 V), then a sampler and a
slicer. The transmitter adds noise to each UI's level (``noise_rms_v``), before the driver, so the curve acts on the signal and its
noise together, as a device does.

A curve that is not linear has no pulse response, so the statistical engine refuses the link and names the time-domain engine. The
time-domain engine runs each block's stages in their order: here the driver's filter on the sampled waveform, then its curve sample by
sample. The plot shows one stretch of the waveform before the driver, after its filter and after its curve; the filter's output is
read from the same link with the curve set to the identity, and the curve applied to it gives the link's own output to rounding. Then
the link with its slicer at its own levels counts its errors, with their 99 % interval.

The numbers of every block are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler, TxDriver
from linkelf.blocks.base import Probe
from linkelf.blocks.stages import TransferCurve
from linkelf.core.analysis.measure import clustered_interval, count_dispersion
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure

M = 32
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)
PAM4 = design_profile("pam4", values={"n_levels": 4})
CURVE = TransferCurve.compression(gain=1.0, input_1db_v=0.3, source="illustrative")
td = TimeDomainEngine()


def link_of(curve, phase, levels):
    """The transmitter, the driver with ``curve``, a sampler at ``phase`` and a slicer at ``levels``."""
    return configure(Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, noise_rms_v=0.04),
                                TxDriver("drv", tb, bandwidth_hz=30e9, kind="waveform", response="bessel-thomson").with_curve(curve),
                                Sampler("smp", tb, phase_samples=phase), DecisionFeedback("dfe", np.asarray(levels), tb)), PAM4)


# %%
# The sampling phase where the driver's output follows the symbols best (a short run), then the slicer's levels: the mean of the
# slicer's input for each symbol sent, the run's ``delay_ui`` pairing each decision with its symbol.
nominal = 0.4 * np.array([-1.0, -1 / 3, 1 / 3, 1.0])
probe = td.run(link_of(CURVE, 0.0, nominal), Stimulus("random"), 4000, seed=1, record=("drv",))
y, sym = probe.values["outputs"]["drv"][1], probe.values["symbols"]
k = np.arange(500, 3500)
phase = float(max(range(2 * M), key=lambda p: np.corrcoef(y[k * M + p], sym[k])[0, 1]))
first = td.run(link_of(CURVE, phase, nominal), Stimulus("random"), 20_000, seed=2, record=("dfe",))
start, x = first.values["outputs"]["dfe"]
sent = first.values["symbols"][start + np.arange(x.size) - first.values["delay_ui"]]
levels = [float(x[sent == s].mean()) for s in range(4)]
print("sampling phase", phase, "samples; levels at the slicer", np.round(levels, 4), "V")

conf = link_of(CURVE, phase, levels)
try:
    StatisticalEngine().run(conf)
except NotImplementedError as e:
    print("the statistical engine refuses the link:", e)

# %%
# The waveform before the driver, after its filter (the same link, the same seed, with the identity for a curve) and after its curve.
# The curve applied to the filter's output is the link's own output: the engine runs the filter, then the curve.
record = (Probe("drv", point="in", kind="waveform"), "drv")
bent = td.run(conf, Stimulus("random"), 400, seed=5, record=record)
flat = td.run(link_of(TransferCurve.linear(), phase, levels), Stimulus("random"), 400, seed=5, record=record)
before = bent.values["inputs"]["drv"][1]
filtered = flat.values["outputs"]["drv"][1]
after = bent.values["outputs"]["drv"][1]
print(f"the curve on the filter's output against the link's output: largest difference "
      f"{np.max(np.abs(CURVE.output(filtered) - after)):.1e} V")

# %%
# The count: errors against the symbols sent, after the delay the run found, with the interval widened by the count's own dispersion
# where its errors come in bursts. A count meant to state a ratio holds at least 100 errors; one with none states only a bound.
run = td.run(conf, Stimulus("random"), 200_000, seed=3)
e = run.values["errors"]
lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(run.values), 0.99)
if e.bit_errors:
    print(f"{e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.3g} (99 %: {lo:.3g} to {hi:.3g})")
else:
    print(f"0 errors in {e.n_bits:,} bits, BER below {hi:.2g} at 99 %")

fig, ax = plt.subplots(figsize=(6.4, 3.3))
n = np.arange(80 * M, 104 * M)
t_ui = n / M
ax.plot(t_ui, before[n], lw=1.0, color="0.6", label="before the driver (held levels and noise)")
ax.plot(t_ui, filtered[n], lw=1.4, label="after its filter")
ax.plot(t_ui, after[n], lw=1.4, label="after its curve")
ax.set_xlabel("Time (UI)")
ax.set_ylabel("Voltage (V)")
ax.set_title("One block in the time domain: its filter, then its curve")
ax.legend(fontsize=7, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.2))
fig.tight_layout()
plt.show()
