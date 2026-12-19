"""
An interleaved 7-bit ADC: its SNDR and its cost on a PAM4 link
===============================================================

A 100 GBd receiver's ADC is many slower converters that take the samples in turn. Here 32 lanes of 7 bits, each with an offset, a gain
and a timing skew of its own, drawn once for the part, and level errors from unit elements that do not match. First the converter
alone: a full-scale sine through it gives the SNDR a data sheet states. Then the same part on a PAM4 link, where what it costs is the
error ratio: the statistical walk takes each lane's own pulse and shift, and the time domain counts errors through the same blocks.

Uses :class:`~linkelf.blocks.receiver.AdcQuantizer`'s ``errors``, :class:`~linkelf.core.noise.jitter.LaneSkew` on the
:class:`~linkelf.blocks.receiver.Sampler`, and :func:`~linkelf.core.analysis.converter_test.sine_test`.
"""

import dataclasses

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import AdcQuantizer, ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler, SymbolFFE
from linkelf.core.analysis.converter_test import sine_test
from linkelf.core.noise.jitter import LaneSkew
from linkelf.core.signal.ams.converter import drawn_lanes, unit_element_inl
from linkelf.core.types import Chunk, NoiseSource, Stimulus, TimeBase
from linkelf.engines.statistical.walk import walk
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.system import configure

M, LANES = 32, 32
tb = TimeBase(ui_s=10e-12, samples_per_ui=M)                             # 100 GBd, an illustrative part
part = dataclasses.replace(drawn_lanes(LANES, offset_rms_v=4e-3, gain_rms=0.015, seed=1),
                           inl_lsb=tuple(unit_element_inl(7, 0.02, thermometer_bits=3, seed=1)[1:]))
skew = LaneSkew.drawn(LANES, 0.015, seed=1)                              # 150 fs RMS

# %%
# The converter alone: a sine near full scale, sampled by the lanes' own instants and quantized by the lanes' own errors.

n = 2**13


def sndr(cycles, errors, levels):
    t = np.arange((n + 8) * M) / M
    sampler = Sampler("sampler", tb, phase_samples=8, jitter_extra=levels)
    adc = AdcQuantizer("adc", tb, n_bits=7, full_scale_v=0.4, errors=errors)
    x = sampler.forward(Chunk(0.38 * np.sin(2 * np.pi * cycles / n * t), 0, tb, "waveform"), sampler.init_state(tb, np.random.default_rng(0)))
    return sine_test(adc.forward(x.out, None).out.values[:n], cycles, full_scale=0.4)


tones = np.array([101, 401, 1009, 2003, 3001, 4001])
real = [sndr(int(c), part, (skew,)) for c in tones]
ideal = [sndr(int(c), None, ()) for c in tones]
print(f"ENOB of the part: {real[0].enob:.2f} at {tones[0] / n * 100:.1f} GHz, {real[-1].enob:.2f} at {tones[-1] / n * 100:.1f} GHz")

# %%
# On a link: PAM4 through a one-pole channel, noise, the same sampler and ADC, and a 3-tap FFE. Each error ratio is the walk's; the
# time domain counts the errors of the last point.

a = 0.35 ** (1 / M)
taps = np.array([-0.02, 1.0, -0.34])


def link(noise_v, errors, levels, main=0.2):
    tx = PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.45)
    source = NoiseSource.voltage("front", f_hz=[0.0, 100e9], psd_v2_per_hz=[noise_v**2 / 100e9] * 2)
    return Link.chain(tx, ConvolutionFIR("channel", (1 - a) * a ** np.arange(8 * M), tb), NoiseAdder("noise", (source,), tb),
                      Sampler("sampler", tb, phase_samples=M - 1 + tx.delay_samples, jitter_extra=levels),
                      AdcQuantizer("adc", tb, n_bits=7, full_scale_v=0.4, errors=errors), SymbolFFE("ffe", taps, tb, cursor=1),
                      DecisionFeedback("dfe", np.linspace(-main, main, 4), tb, taps=()))


noise = np.array([0.016, 0.019, 0.022, 0.026, 0.031])
with_errors = [walk(configure(link(s, part, (skew,))), placement="physical") for s in noise]
without = [walk(configure(link(s, None, ())), placement="physical") for s in noise]
main = 3 * with_errors[-1].A_s
counted = float(TimeDomainEngine().run(configure(link(noise[-1], part, (skew,), main)), Stimulus("random"), 300000, seed=2).values["ser"])
print(f"at {noise[2] * 1e3:.0f} mV of noise: SER {without[2].ser:.2g} with the ideal 7-bit part, {with_errors[2].ser:.2g} with this one")
print(f"at {noise[-1] * 1e3:.0f} mV: the walk {with_errors[-1].ser:.3g}, the time domain {counted:.3g}")

# %%
# The SNDR falls with the frequency, where the skew counts; the link's error ratio rises most where its noise is low.

fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
left.plot(tones / n * 100, [r.sndr_db for r in ideal], "o-", color="0.55", label="ideal 7 bits")
left.plot(tones / n * 100, [r.sndr_db for r in real], "o-", color="C0", label="32 lanes, with their errors")
left.set(xlabel="sine frequency, GHz", ylabel="SNDR, dB", title="The converter alone")
left.legend(frameon=False)
right.semilogy(noise * 1e3, [w.ser for w in without], "o-", color="0.55", label="ideal 7 bits")
right.semilogy(noise * 1e3, [w.ser for w in with_errors], "o-", color="C0", label="with its errors, walk")
right.semilogy(noise[-1:] * 1e3, [counted], "x", color="C3", ms=9, mew=2, label="with its errors, time domain")
right.set(xlabel="noise ahead of the sampler, mV RMS", ylabel="symbol error ratio", title="On a PAM4 link")
right.legend(frameon=False)
plt.show()
