"""A link's paths to the decision: their stages, what they do to a pulse, and the noise they carry.

Both engines read a link through these, so that they see the same signal path and the same noise. A block is known here only by its
stages (:mod:`linkelf.blocks.stages`):

- a **Filter** shapes a pulse, and the spectrum of whatever enters before it. Its analytical form is the model: a pulse
  takes the block's sampled form, and a spectrum takes H(f);
- a **Source** of voltage noise is carried through the Filters after it to the sampler; a Source of jitter goes through the pulse's
  slope;
- a **TransferCurve** that is linear changes nothing; any other is refused here, since a pulse does not describe the path: such a link is
  taken by its symbol patterns (:mod:`linkelf.engines.statistical.patterns`; :func:`nonlinear_blocks` names its blocks). So is a Filter
  that is not linear, a DPD FFE's 2D LUT whose entries are not a linear FFE's.

The four terms of :func:`noise_spectra` are those of 802.3 Annex 178A at the input of the Rx FFE (receiver, Eq. (178A-19); crosstalk,
Tx and jitter, Eqs. (178A-20), (178A-21), (178A-24)), for sources a link declares. :func:`noise_autocorrelation` takes them to the UI lags a
solve of the taps reads (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`), so that a time-domain run solved open loop sees the noise of
the statistical run. A receiver calibration's injected noise is not a block and is not here.

Examples
--------
>>> import numpy as np
>>> from linkelf.blocks import ConvolutionFIR, Link, PamTransmitter, Sampler
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), ConvolutionFIR("channel", np.array([1.0]), tb), Sampler("sampler", tb, phase_samples=4))
>>> [s.block.name for s in path_stages(link)[0].steps if isinstance(s.stage, Filter)]
['tx', 'channel']
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.blocks.stages import Decision, Filter, Source, TransferCurve
from linkelf.core.signal.dsp import taps as E
from linkelf.core.operators import filters as F
from linkelf.core.operators import transforms as R
from linkelf.core.analysis import slicer_noise as SLN
from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.noise.phase_noise import spectrum_variance
from linkelf.core.operators.filters import Zpk, zpk_response
from linkelf.core.operators.distributions import pam_power

__all__ = ["Step", "Path", "NoiseSpectra", "path_stages", "nonlinear_blocks", "path_pulse", "carried_psd", "sampling_sample",
           "sampling_instant", "clock_spectra", "clock_tones", "noise_spectra", "noise_autocorrelation"]

#: at least this many UI of pulse, for a link with no FIR to say how long its response is
_MIN_UI = 64


class Step(NamedTuple):
    """One stage of one block on a path."""

    block: object
    stage: object


class Path(NamedTuple):
    """One path of a link to the decision: ``kind`` is ``"THRU"``, ``"FEXT"`` or ``"NEXT"``."""

    name: str
    kind: str
    steps: tuple


class NoiseSpectra(NamedTuple):
    """Two-sided densities in V^2/Hz at the UI rate, at a link's sampler, on ``k f_b / N``, k = 0..N-1."""

    receiver: np.ndarray
    tx: np.ndarray
    crosstalk: np.ndarray
    jitter: np.ndarray
    f_baud_hz: float

    @property
    def total(self) -> np.ndarray:
        """Their sum: what an MMSE solve of the Rx FFE works against."""
        return self.receiver + self.tx + self.crosstalk + self.jitter


def _bent(stage) -> bool:
    """A stage a pulse does not describe: a curve, or a 2D LUT, that is not linear."""
    return isinstance(stage, (TransferCurve, Filter)) and not stage.is_linear


def _check(block, stage) -> None:
    if _bent(stage):
        what = "transfer curve" if isinstance(stage, TransferCurve) else "2D LUT"
        raise NotImplementedError(f"{block.name}: its {what} is not linear, so a pulse does not describe the link: it is taken "
                                  "by its symbol patterns (linkelf.engines.statistical.patterns, which StatisticalEngine.run chooses)")


def nonlinear_blocks(link) -> tuple:
    """The blocks of a link whose curve is not linear, or whose 2D LUT is not, through path and side
    chains, in signal order. A bypassed block is a through and counts for none.

    Parameters
    ----------
    link : Link

    Returns
    -------
    tuple of str
        Their names. Empty: the link is taken by its pulse.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler, TxDriver
    >>> from linkelf.blocks.stages import TransferCurve
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> drv = TxDriver("drv", tb, bandwidth_hz=20e9, kind="waveform")
    >>> link = Link.chain(PamTransmitter("tx", tb), drv, Sampler("smp", tb, phase_samples=4))
    >>> nonlinear_blocks(link)
    ()
    >>> squeezed = drv.with_curve(TransferCurve.compression(input_1db_v=0.6, source="data sheet"))
    >>> nonlinear_blocks(link.replace("drv", squeezed))
    ('drv',)
    """
    names = [*(n for chain in link.feeds.values() for n in chain), *link.through]
    return tuple(n for n in names if not link.blocks[n].bypass and any(_bent(s) for s in link.blocks[n].stages()))


def path_stages(link, *, curves: str = "linear") -> tuple:
    """The paths of a link, each its steps in signal order up to and including the decision. A bypassed block has none.

    Parameters
    ----------
    link : Link
    curves : {"linear", "any"}, default "linear"
        ``"linear"``: a curve that is not linear is refused, since a pulse does not describe the path. ``"any"``: every curve is
        listed, for the pattern path (:mod:`linkelf.engines.statistical.patterns`), which runs the blocks themselves.

    Returns
    -------
    tuple of Path
        The through path, then the crosstalk paths.

    Raises
    ------
    NotImplementedError
        A transfer curve that is not linear, with ``curves="linear"``.
    """
    through = list(link.through)

    def steps(names):
        out = []
        for n in names:
            block = link.blocks[n]
            if block.bypass:
                continue
            for stage in block.stages():
                if curves == "linear":
                    _check(block, stage)
                out.append(Step(block, stage))
        return tuple(out)

    paths = [Path("through", "THRU", steps(through))]
    for a in link.aggressors:
        paths.append(Path(a.name, a.kind.upper(), steps([*a.blocks, *through[through.index(a.join_before):]])))
    return tuple(paths)


def is_sampler(step) -> bool:
    return isinstance(step.stage, Decision) and step.stage.acts == "sample"


def before_sampler(path) -> tuple:
    out = []
    for step in path.steps:
        if is_sampler(step):
            break
        out.append(step)
    return tuple(out)


def after_sampler(path) -> tuple:
    for i, step in enumerate(path.steps):
        if is_sampler(step):
            return path.steps[i + 1:]
    return ()


def pulse_filters(steps, *, aggressor=False) -> list:
    """The Filters of some steps that shape a pulse, past the transmitter. A delay on a crosstalk path only says when its symbols arrive, and a
    statistical run reads a crosstalk path at its own phase, so it takes no such delay. A slow corner is longer than any pulse: it is noise."""
    return [s for s in steps if isinstance(s.stage, Filter) and "symbols" not in s.block.input_kinds and not s.stage.slow
            and not (aggressor and s.stage.name == "delay")]


def _zpks(stage) -> tuple:
    return (stage.form,) if isinstance(stage.form, Zpk) else tuple(stage.form)


def _is_rational(stage) -> bool:
    return stage.form_name == "analytical"


def transmitter(steps):
    """The block that takes symbols, or None."""
    return next((s.block for s in steps if isinstance(s.stage, Filter) and "symbols" in s.block.input_kinds), None)


def main_tap(tx) -> int:
    """The transmitter FFE's largest tap, or 0 with no transmitter."""
    return int(np.argmax(np.abs(tx.ffe_taps))) if tx is not None else 0


def rx_ffe(after) -> object:
    """The Rx FFE among the steps after the sampler, or None."""
    return next((s.block for s in after if isinstance(s.stage, Filter) and hasattr(s.block, "taps")), None)


def _own_sections(block):
    """The second-order sections a block's rational Filter runs in the time domain when it discretizes the filter otherwise than by
    the bilinear transform; None with the bilinear transform. The sections are the block's own (a
    :class:`~linkelf.blocks.linear.RationalFilter`'s ``sos``) or those of the filter it holds (a
    :class:`~linkelf.blocks.analog.Ctle`'s ``filter``, prewarped by default)."""
    if getattr(block, "discretization", "bilinear") == "bilinear":
        return None
    own = getattr(block, "filter", None)
    own = block if own is None else own
    return getattr(own, "sos", None)


def _apply(y, f_b, m, step):
    """One Filter on a sampled response: a sampled rational filter, a FIR, or the block's H(f) on the response's own grid. A rational
    filter is the bilinear transform at the sample rate, the statistical engine's operator, unless its block discretizes it another way
    (a :class:`~linkelf.blocks.analog.Ctle` prewarped; a :class:`~linkelf.blocks.linear.RationalFilter` by any rule of
    its ``discretization``): then the block's own sections, what the time domain runs (:func:`_own_sections`)."""
    if _is_rational(step.stage):
        sos = _own_sections(step.block)
        if sos is not None:
            return F.sos_chunk(sos, y).y
        for z in _zpks(step.stage):
            y = F.sos_chunk(F.zpk_to_sos(z, f_b * m), y).y
        return y
    n = 2 * y.size
    f = np.arange(n // 2 + 1) * f_b * m / n
    return np.fft.irfft(np.fft.rfft(y, n) * step.block.linear(f).h, n)[: y.size]


def _impulse(tx, steps, m, aggressor=False) -> np.ndarray:
    """The path's FIRs, at the transmitter's amplitude."""
    firs = [s.block.taps for s in pulse_filters(steps, aggressor=aggressor) if hasattr(s.block, "taps") and not _is_rational(s.stage)]
    if tx is not None and tx.edge.taps.size > 1:
        firs.append(tx.edge.taps)
    amplitude = 1.0 if tx is None else tx.amplitude_v
    if not firs:
        ir = np.zeros(_MIN_UI * m)
        ir[0] = amplitude
        return ir
    ir = firs[0] * amplitude
    for fir in firs[1:]:
        ir = np.convolve(ir, fir)
    return np.r_[ir, np.zeros(max(0, _MIN_UI * m - ir.size))]


def _on_pulse(taps, main, m, pulse) -> np.ndarray:
    """A symbol-spaced FFE on a sampled pulse, lined up with its main tap."""
    y = E.ffe(taps, pulse, step=m)
    start = int(main) * m
    return np.r_[y, np.zeros(max(0, start + pulse.size - y.size))][start: start + pulse.size]


def path_pulse(path, f_baud_hz, m, *, length=None, lead=0, ffe=_on_pulse) -> tuple:
    """A path's pulse before the sampler, by cost: FIRs, then rational and other filters, then the hold and the Tx FFE.

    Parameters
    ----------
    path : Path
    f_baud_hz : float
        Symbol rate in Hz.
    m : int
        Samples per UI.
    length : int, optional
        Pad the impulse response to at least this many samples.
    lead : int, default 0
        Zeros at the start, so that what an FFE's precursor taps put before the channel's first sample is not cut off.
    ffe : callable, optional
        ``ffe(taps, main, m, pulse)``: how the Tx FFE is applied.

    Returns
    -------
    tuple
        ``(impulse response, pulse, transmitter)``.
    """
    steps = before_sampler(path)
    tx = transmitter(steps)
    aggressor = path.kind != "THRU"
    ir = _impulse(tx, steps, m, aggressor)
    ir = np.r_[np.zeros(lead), ir] if lead else ir
    if length is not None and length > ir.size:
        ir = np.r_[ir, np.zeros(length - ir.size)]
    for s in pulse_filters(steps, aggressor=aggressor):
        if _is_rational(s.stage) or not hasattr(s.block, "taps"):
            ir = _apply(ir, f_baud_hz, m, s)
    pulse = R.boxcar_pulse(ir, m)
    if tx is not None and tx.ffe_taps.size > 1:
        pulse = ffe(tx.ffe_taps, main_tap(tx), m, pulse)
    return ir, pulse, tx


def sampling_sample(sampler, tx, lead) -> int:
    """The sample of a walked pulse that a sampler takes: it counts from the transmitter's own start, which leads the pulse by its FFE's
    main tap, and its delay, and a pulse carries ``lead`` zeros. A phase between grid samples gives the nearest
    (:func:`sampling_instant` gives the fraction too)."""
    return int(round(float(sampler.phase_samples))) - main_tap(tx) * sampler.timebase.samples_per_ui - int(tx.delay_samples) + lead


def sampling_instant(sampler, tx, lead) -> tuple[int, float]:
    """The instant of a walked pulse that a sampler takes: :func:`sampling_sample`, the grid sample nearest its phase, and the
    fraction, where the phase lies from it, in samples, in [-1/2, 1/2] (a setting carries the instant).

    Examples
    --------
    >>> from linkelf.blocks import PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> sampling_instant(Sampler("s", tb, phase_samples=12.25), PamTransmitter("tx", tb), 0)
    (12, 0.25)
    >>> sampling_instant(Sampler("s", tb, phase_samples=12.75), PamTransmitter("tx", tb), 0)
    (13, -0.25)
    """
    phase = float(sampler.phase_samples)
    return sampling_sample(sampler, tx, lead), phase - round(phase)


def lead_of(tx, rxffe, m) -> int:
    """The zeros a pulse needs for the FFEs' precursors."""
    return (main_tap(tx) + (0 if rxffe is None else int(rxffe.cursor))) * m


def analog_response(steps, f) -> np.ndarray:
    """The response of Filters on ``f``: the analytical form of a rational one, the model's, and the block's for any other."""
    h = np.ones(f.size, dtype=complex)
    for s in pulse_filters(steps):
        if _is_rational(s.stage):
            h = h * np.prod([zpk_response(f, z) for z in _zpks(s.stage)], axis=0)
        else:
            h = h * s.block.linear(f).h
    return h


def rational_response(steps, f) -> np.ndarray:
    """The analytical response of the rational Filters alone."""
    h = np.ones(f.size, dtype=complex)
    for s in pulse_filters(steps):
        if _is_rational(s.stage):
            for z in _zpks(s.stage):
                h = zpk_response(f, z) * h
    return h


def _voltage_sources(path) -> list:
    """Voltage noise on a path: (index in the path, source) for what is not the transmitter's per-UI noise. A block that declares noise for
    its own code to draw holds it referred to its output, so that noise joins after the block's Filter."""
    out = []
    for i, step in enumerate(path.steps):
        if isinstance(step.stage, Source) and step.stage.what == "noise" and "symbols" not in step.block.input_kinds:
            voltage = [d for d in step.stage.declares if getattr(d, "quantity", None) == "voltage"]
            if all(hasattr(d, "spectrum") for d in voltage):
                out += [(i, d) for d in voltage]
            else:
                out += [(i + 1, d) for d in step.block.noise]
    return out


def _coherence_of(block) -> np.ndarray | None:
    """A noise adder's coherence between its sources (:class:`~linkelf.blocks.noise.NoiseAdder`), None when they are independent."""
    c = getattr(block, "coherence", None)
    return None if c is None else np.asarray(c, dtype=float)


def _coherent_psd(spectra, coherence, f) -> np.ndarray:
    """The density of a sum of Gaussian sources whose white inputs are correlated, on ``f``: sum_ij C_ij sqrt(S_i(f) S_j(f)).

    The time domain makes each source from the white inputs ``coherence`` correlates, each shaped by its own zero-phase filter of
    magnitude sqrt(S_i) (:func:`~linkelf.core.noise.streams.correlated_noise_new`), so the cross density of sources i and j is
    C_ij sqrt(S_i S_j) and their sum's density is the sum of every cross density. Independent sources (the identity)
    give the sum of the densities; two of one density fully correlated four times it, anticorrelated none.

    Parameters
    ----------
    spectra : sequence of (f_hz, psd)
        Each source's one-sided density, read on ``f`` linearly and 0 beyond its last frequency.
    coherence : array_like
        One row per source, as the noise adder holds it.
    f : numpy.ndarray
        Frequencies in Hz.

    Returns
    -------
    numpy.ndarray
        One-sided density in V^2/Hz.

    Examples
    --------
    >>> f = np.array([0.0, 1e9])
    >>> one = (f, np.array([1e-12, 1e-12]))
    >>> [(_coherent_psd([one, one], c, f) / 1e-12).round(12).tolist() for c in ([[1.0, 1.0], [1.0, 1.0]], [[1.0, -1.0], [-1.0, 1.0]])]
    [[4.0, 4.0], [0.0, 0.0]]
    """
    root = np.sqrt(np.array([np.maximum(np.interp(f, fs, s, right=0.0), 0.0) for fs, s in spectra]))
    return np.maximum(np.einsum("if,ij,jf->f", root, np.asarray(coherence, dtype=float), root), 0.0)


def carried_psd(path, f) -> tuple:
    """The sources of a path on ``f``, each through what follows it to the sampler; and the variance of per-UI sources at the slicer.

    The sources of a noise adder that correlates them (its ``coherence``) join as one density, :func:`_coherent_psd`'s, as the time
    domain draws them; independent sources add.

    Parameters
    ----------
    path : Path
    f : numpy.ndarray
        Frequencies in Hz.

    Returns
    -------
    tuple
        ``(one-sided density in V^2/Hz, variance in V^2)``.
    """
    total = np.zeros(f.size)
    at_slicer = 0.0
    n_steps = len(before_sampler(path))
    sources = _voltage_sources(path)
    done = set()
    for i, d in sources:
        coherence = _coherence_of(path.steps[i].block)
        at_samples = path.steps[i].block.input_kinds == frozenset({"samples"}) or i >= n_steps
        if coherence is not None:                       # a noise adder's correlated sources, as one density
            if i in done:
                continue
            done.add(i)
            spectra = [(e.spectrum.f_hz, e.spectrum.psd) for j, e in sources if j == i]
            if at_samples:
                grid = np.unique(np.concatenate([np.asarray(fs, dtype=float) for fs, _ in spectra]))
                at_slicer += float(np.trapezoid(_coherent_psd(spectra, coherence, grid), grid))
            else:
                total = total + _coherent_psd(spectra, coherence, f) * np.abs(analog_response(path.steps[i + 1: n_steps], f)) ** 2
            continue
        if d.spectrum is None:
            at_slicer += float(d.distribution.std_v) ** 2 if hasattr(d.distribution, "std_v") else 0.0
            continue
        s = np.interp(f, d.spectrum.f_hz, d.spectrum.psd, right=0.0)
        if at_samples:
            at_slicer += float(np.trapezoid(d.spectrum.psd, d.spectrum.f_hz))
            continue
        total = total + s * np.abs(analog_response(path.steps[i + 1: n_steps], f)) ** 2
    return total, at_slicer


def jitter_levels(path) -> tuple:
    """RJ and dual-Dirac levels on a path's clocks, in UI: both add over the transmitter and the sampler."""
    rj2 = dd = 0.0
    for step in path.steps:
        if hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision)) and step.stage.name in ("tx jitter", "sample"):
            rj2 += float(step.block.jitter_rj_ui) ** 2
            dd += float(step.block.jitter_dd_ui)
    return float(np.sqrt(rj2)), dd


def _clock_blocks(path) -> list:
    """The blocks of a path's clocks, the transmitter and the sampler, read where :func:`jitter_levels` reads them."""
    return [step.block for step in path.steps if hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision))
            and step.stage.name in ("tx jitter", "sample")]


def clock_spectra(path) -> tuple:
    """The timing sources a path's clocks list in ``jitter_sources`` (a phase-noise profile's, say), the transmitter's and the
    sampler's, in path order.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> pll = NoiseSource.timing("pll", f_hz=[0.0, 5e9], psd_ui2_per_hz=[1e-14, 1e-14])
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4, jitter_sources=(pll,)))
    >>> [s.source_id for s in clock_spectra(path_stages(link)[0])]
    ['pll']
    """
    return tuple(src for block in _clock_blocks(path) for src in getattr(block, "jitter_sources", ()))


def clock_tones(path) -> tuple:
    """The tones ``(amplitude_ui, f_hz)`` of the periodic jitter levels a path's clocks hold in ``jitter_extra``, in path order.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> tx = PamTransmitter("tx", tb, n_levels=2, jitter_extra=(PeriodicJitter(((0.01, 1e6), (0.02, 3e6, 0.5))),))
    >>> clock_tones(path_stages(Link.chain(tx, Sampler("smp", tb, phase_samples=4)))[0])
    ((0.01, 1000000.0), (0.02, 3000000.0))
    """
    return tuple((float(t[0]), float(t[1])) for block in _clock_blocks(path) for lv in getattr(block, "jitter_extra", ())
                 if isinstance(lv, PeriodicJitter) for t in lv.tones)


def receiver_spectrum(path, num_ui, m, f_b) -> np.ndarray:
    """A path's carried sources at the UI rate: Eq. (178A-19) for what the blocks declare. A density is one-sided on a block and two-sided here."""
    psd, slicer = carried_psd(path, np.arange(num_ui * m // 2 + 1) * f_b / num_ui)
    return SLN.fold_to_ui_rate(psd / 2, num_ui, m) + slicer / f_b


def tx_spectrum(tx, tx_pulse, phase, num_ui, m, f_b, *, rms_v=None) -> np.ndarray:
    """The transmitter's noise per symbol through its pulse at the cursor's phase, at the UI rate. ``rms_v``: the noise per symbol
    (default the transmitter's Tx noise; a walk adds its DAC's quantization noise)."""
    rms = (0.0 if tx is None else float(tx.tx_noise_rms_v)) if rms_v is None else float(rms_v)
    if not rms:
        return np.zeros(num_ui)
    samples = np.zeros(num_ui)
    taken = tx_pulse[phase::m][:num_ui] / tx.amplitude_v
    samples[: taken.size] = taken
    return SLN.response_psd(samples, rms ** 2, f_b)


def noise_spectra(link, *, num_ui: int = 2 ** 12) -> NoiseSpectra:
    """The noise of a link at its sampler, from the sources its blocks declare, before an Rx FFE.

    Parameters
    ----------
    link : Link
    num_ui : int, default 4096
        UIs of the spectra.

    Returns
    -------
    NoiseSpectra

    Raises
    ------
    ValueError
        A link with no sampler, or a sampling instant outside the pulse.
    NotImplementedError
        A transfer curve.

    Examples
    --------
    White noise of 10 mV RMS at the slicer, on a link with no other source:

    >>> from linkelf.blocks import Link, NoiseAdder, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> f = np.linspace(0.0, 5e9, 9)
    >>> white = NoiseSource.voltage("n", f_hz=f, psd_v2_per_hz=np.full(9, 1e-4 / 5e9))
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("sampler", tb, phase_samples=4), NoiseAdder("n", (white,), tb))
    >>> s = noise_spectra(link, num_ui=8)
    >>> s.total.round(16).tolist() == [1e-14] * 8
    True
    """
    link = link.with_sections() if hasattr(link, "with_sections") else link
    paths = path_stages(link)
    sampler = next((s.block for s in paths[0].steps if is_sampler(s)), None)
    if sampler is None:
        raise ValueError("a link needs a sampler to reach a decision")
    m, f_b = int(sampler.timebase.samples_per_ui), 1 / sampler.timebase.ui_s
    receiver = receiver_spectrum(paths[0], num_ui, m, f_b)
    tx = transmitter(before_sampler(paths[0]))
    none = np.zeros(num_ui)
    if tx is None:
        return NoiseSpectra(receiver, none, none, none, f_b)
    lead = lead_of(tx, rx_ffe(after_sampler(paths[0])), m)
    walked = [path_pulse(p, f_b, m, lead=lead) for p in paths]
    ir, pulse, _ = walked[0]
    cursor = sampling_sample(sampler, tx, lead)
    if not 0 <= cursor < pulse.size:
        raise ValueError(f"the sampling instant is sample {cursor}, outside a pulse of {pulse.size}")
    power = pam_power(int(tx.n_levels))
    rj_ui, dd_ui = jitter_levels(paths[0])
    spectra, tones = clock_spectra(paths[0]), clock_tones(paths[0])
    if spectra or tones:                                   # a clock's spectra add to RJ, its tones to the dual-Dirac bound; no loop here
        variance = sum(spectrum_variance(s.spectrum.f_hz, s.spectrum.psd, 0.0, f_b / 2) for s in spectra if s.spectrum is not None)
        rj_ui, dd_ui = float(np.sqrt(rj_ui ** 2 + variance)), dd_ui + sum(abs(a) for a, _ in tones)
    jitter = JV.jitter_to_voltage_psd(JV.jitter_response(pulse, cursor, m, num_ui), np.hypot(dd_ui, rj_ui), power, f_b)
    crosstalk = none
    for w in walked[1:]:
        crosstalk = crosstalk + SLN.xtalk_psd(w[1], m, num_ui, power, f_b).psd_v2_per_hz
    return NoiseSpectra(receiver, tx_spectrum(tx, R.boxcar_pulse(ir, m), cursor % m, num_ui, m, f_b), crosstalk, jitter, f_b)


def noise_autocorrelation(link, *, n_lags: int, num_ui: int = 2 ** 12) -> np.ndarray:
    """The noise autocorrelation at a link's sampler, in V^2 at UI lags 0, 1, ...: what an open-loop solve of its taps needs.

    Parameters
    ----------
    link : Link
    n_lags : int
        At least the Rx FFE's length.
    num_ui : int, default 4096
        UIs of the spectra, as for :func:`noise_spectra`.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> from linkelf.blocks import Link, NoiseAdder, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> f = np.linspace(0.0, 4e10, 9)
    >>> white = NoiseSource.voltage("n", f_hz=f, psd_v2_per_hz=np.full(9, 1e-14))
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), NoiseAdder("n", (white,), tb), Sampler("sampler", tb, phase_samples=4))
    >>> r = noise_autocorrelation(link, n_lags=3)
    >>> round(float(r[0] / (1e-14 * 4e10)), 3), abs(float(r[1] / r[0])) < 1e-6
    (1.0, True)
    """
    s = noise_spectra(link, num_ui=num_ui)
    return E.psd_to_autocorr(s.total, s.f_baud_hz)[: int(n_lags)]
