"""
Transmit DPD on a Mach-Zehnder link: the level table, the memoryless DPD and the DPD FFE
========================================================================================

A PAM4 transmitter at 53.125 GBd drives a :class:`~linkelf.blocks.optical.MachZehnder` at quadrature (V_pi 2.5 V) over 80 % of V_pi
peak to peak, through a 2nd-order Bessel filter or none; its light reaches a :class:`~linkelf.blocks.optical.Photodetector`, a
:class:`~linkelf.blocks.analog.Tia` and a second 2nd-order Bessel filter, or none. Two places for the bandwidth: after the curve only
(0.30 of the baud rate), and on both sides of it (0.40 on each). The transmit DSP is made of the blocks
(:mod:`linkelf.blocks.tx_dsp`), inside the reference transmitter:

- **FFE**: the linear Tx FFE, 4 taps (one before the main one, two after) fitted by least squares through the link;
- **level table**: the inner levels moved toward those that invert the modulator's curve
  (:func:`~linkelf.core.signal.dsp.mapper.levels_from_curve`), by a fraction fitted with the FFE's taps;
- **memoryless DPD**: a 1D LUT of 257 codes between the identity and the curve's inverse
  (:meth:`MemorylessDpd.from_curve <linkelf.blocks.tx_dsp.MemorylessDpd.from_curve>`), by a fraction fitted with the taps;
- **Volterra form**: the DPD FFE (a 2D LUT over 4 symbols, 256 entries) filled from a Volterra form of orders 1 and 3 (24
  coefficients, :func:`~linkelf.core.operators.volterra.lut2d_from_volterra`) fitted through the link;
- **DPD FFE (2D LUT)**: the same table, every entry then adapted between runs by the output error through the response
  (:class:`~linkelf.engines.adapters.DpdAdaptation`).

Each is measured on the noiseless link by its residual distortion (the RMS distance of the samples from their level after the best
gain and offset, in % of the level spacing), through the time-domain engine (bars) and through the statistical engine's pattern path
(dots), which reads every pattern of its window from one noiseless pass; the two agree to about 0.1 % of the spacing, what the
cursors below the window's tolerance and the time domain's own record leave. After the curve the memoryless
DPD is exact (its fitted fraction is 1: the curve's inverse, which needs no training) and the level table is not; with bandwidth on
both sides neither memoryless form is (the whole inverse would over-correct, so the fit takes part of it), and the DPD FFE does best.
"""

import dataclasses

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
from scipy.optimize import least_squares

from linkelf.blocks import (ConvolutionFIR, CwLaser, Link, MachZehnder, MemorylessDpd, PamTransmitter, Photodetector, Probe, Sampler, Tia,
                            TxFfe)
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.operators.volterra import VolterraForm, lut2d_from_volterra
from linkelf.core.signal.dsp.mapper import levels_from_curve
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.adapters import DpdAdaptation
from linkelf.engines.statistical import patterns as PP
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.system import configure
from linkelf.system.adapt import between_runs
from linkelf.viz.theme import PALETTE, style

M = 16
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)
VPI = 2.5
FS = 0.4 * VPI                                                     # the DAC's full scale: 80 % of V_pi peak to peak
T = pam_levels(4)
mzm = MachZehnder("mzm", tb, v_pi_v=VPI)                           # at quadrature, no electrode pole: the filters are blocks of their own
laser = CwLaser("laser", tb, power_dbm=6.0, wavelength_nm=1310.0)


def power(v):
    """The modulator's curve, relative power against drive (falling at quadrature: the link inverts)."""
    return np.abs(mzm.transmission(v)) ** 2


def bessel(f3db_per_baud):
    b, a = signal.bessel(2, f3db_per_baud / (M / 2), norm="mag")
    imp = np.zeros(4096)
    imp[0] = 1.0
    return signal.lfilter(b, a, imp)[:600]


def link_of(tx, pre, post, phase=0.0):
    blocks = [tx]
    if pre:
        blocks.append(ConvolutionFIR("driver", bessel(pre), tb))
    blocks += [mzm, Photodetector("pd", tb, shot_noise=False), Tia("tia", tb, z_t_ohm=1000.0, bandwidth_hz=400e9)]
    if post:
        blocks.append(ConvolutionFIR("rx", bessel(post), tb))
    blocks.append(Sampler("smp", tb, phase_samples=phase))
    return Link.chain(*blocks, feeds={"mzm.carrier": [laser]})


def run(tx, pre, post, symbols, phase=0.0):
    """A noiseless time-domain run: the waveform at the sampler's input."""
    r = TimeDomainEngine().run(configure(link_of(tx, pre, post, phase)), Stimulus("symbols", symbols=symbols), symbols.size,
                               record=(Probe("smp", point="in", kind="waveform"),), seed=0, skip_ui=0)
    return np.asarray(r.values["inputs"]["smp"][1])


def distortion(y, levels):
    """The residual distortion in % of the level spacing, after the best straight line through the levels."""
    a, b = np.polyfit(levels, y, 1)
    return 100 * float(np.sqrt(np.mean(((y - a * levels - b) / (2 * a / 3)) ** 2)))


def best_phase(w, sym, skip=40):
    """The sampling phase, within the first 4 UI, with the least distortion: (distortion, phase)."""
    n = sym.size - 8
    return min((distortion(w[p::M][skip:n], T[sym[skip:n]]), p) for p in range(4 * M))


fit = np.random.default_rng(7).integers(0, 4, 3000)
test = np.random.default_rng(12).integers(0, 4, 20000)


def through_the_link(tx_of, x0, pre, post):
    """The parameters of a transmit DSP by least squares through the link: the distortion at the best phase."""
    def resid(p):
        w = run(tx_of(p), pre, post, fit)
        _, ph = best_phase(w, fit)
        y, lv = w[ph::M][40:fit.size - 8], T[fit[40:fit.size - 8]]
        a, b = np.polyfit(lv, y, 1)
        return (y - a * lv - b) / (2 * a / 3)

    return least_squares(resid, x0, x_scale=0.1, max_nfev=80).x


def taps_of(p):
    return np.r_[p[0], 1.0, p[1:3]]


def with_taps(p, **dsp):
    """An FFE of 4 taps (1 pre, the main, 2 post), its output's peak at the DAC's full scale, with the DSP blocks given."""
    taps = taps_of(p)
    return PamTransmitter("tx", tb, amplitude_v=FS / np.sum(np.abs(taps)), ffe_taps=tuple(taps), **dsp)


def forms(pre, post):
    inverse_table = levels_from_curve(power, 4, -FS, FS) / FS       # the drive levels that make the light equally spaced
    inverse_dpd = MemorylessDpd.from_curve("tx.dpd", tb, power, -FS, FS, 257).table
    out = {}
    out["FFE"] = with_taps(through_the_link(with_taps, np.zeros(3), pre, post))

    # each memoryless form a fraction f of the curve's inverse away from the identity, f fitted with the taps (f = 1: the inverse)
    def table_tx(p):
        return with_taps(p[1:], levels=tuple(T + p[0] * (inverse_table - T)))

    def dpd_tx(p):
        dpd = MemorylessDpd("tx.dpd", tb, inverse_dpd.with_values(inverse_dpd.codes + p[0] * (inverse_dpd.values - inverse_dpd.codes)))
        return with_taps(p[1:], dpd=dpd)

    c = through_the_link(with_taps, np.zeros(3), pre, post)
    for name, make in (("level table", table_tx), ("memoryless DPD", dpd_tx)):
        x = through_the_link(make, np.r_[1.0, c], pre, post)
        out[name] = make(x)
        print(f"  {name}: the fraction of the curve's inverse fitted: {x[0]:.2f}")

    # the Volterra form over 4 symbols, orders 1 and 3 (4 + 20 coefficients), fitted through the link; its table at the full scale
    def volterra_tx(p):
        lut = lut2d_from_volterra(VolterraForm(4, (1, 3), np.r_[p[0], 1.0, p[1:]]), T, main=1)
        return PamTransmitter("tx", tb, amplitude_v=FS, ffe=TxFfe("tx.ffe", tb, form="2d_lut",
                                                                 table=lut.with_values(FS * lut.values / np.max(np.abs(lut.values)))))
    out["Volterra form"] = volterra_tx(through_the_link(volterra_tx, np.r_[c, np.zeros(20)], pre, post))

    # the DPD FFE: the same table, every one of its 256 entries then adapted between runs by the output error, through the
    # response from each drive to the decisions it reaches (a Gauss-Newton step with the Jacobian's diagonal)
    tx = out["Volterra form"]
    _, ph = best_phase(run(tx, pre, post, fit), fit)
    lk = link_of(tx, pre, post, float(ph))
    lk.adapters["dpd"] = DpdAdaptation("dpd", tb, mode="live", rule="output_error", mu=0.7)
    lk.add_route("dpd", "tx", "ffe", 1)
    done = between_runs(configure(lk), "dpd", TimeDomainEngine(), Stimulus("random"), 40000, runs=10)
    out["DPD FFE (2D LUT)"] = done.conf.link.blocks["tx"]
    return out


rows = {}
for scenario, (pre, post) in {"after the curve": (None, 0.30), "both sides": (0.40, 0.40)}.items():
    rows[scenario] = {}
    for name, tx in forms(pre, post).items():
        w = run(tx, pre, post, test)
        td, ph = best_phase(w, test)
        r = PP.pattern_walk(configure(link_of(tx, pre, post, float(ph))))     # no noise: each pattern's sample exactly
        pat = distortion(r.samples["values"][:, 0], T[r.samples["level"]])
        rows[scenario][name] = (td, pat)
        print(f"{scenario:16s} {name:18s} time domain {td:5.2f} %   patterns {pat:5.2f} %   ({r.window.method}, {r.window.n_samples})")

with style():
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, (scenario, row) in zip(axes, rows.items()):
        names = list(row)
        x = np.arange(len(names))
        ax.bar(x, [row[n][0] for n in names], color=[PALETTE[i % len(PALETTE)] for i in range(len(names))], alpha=0.85,
               label="time domain")
        ax.plot(x, [row[n][1] for n in names], "o", color="black", ms=5, label="pattern path")
        ax.set_xticks(x, names, rotation=25, ha="right", fontsize=8)
        ax.set_title(f"bandwidth {scenario}")
    axes[0].set_ylabel("residual distortion (% of the level spacing)")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    plt.show()
