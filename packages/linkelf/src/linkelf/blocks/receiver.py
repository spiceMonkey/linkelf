"""Receiver blocks after the analog front end: the analog FFE in the continuous-time path before the sampler (a tapped delay line), the sampler (fixed phase or a CDR's phase, clock
jitter, an optional edge phase), the ADC (saturation and uniform quantization), the symbol-spaced FFE,
the slicer with its DFE, the MLSE (Viterbi) detector that replaces the DFE, the clock and data
recovery loop (a block of its own, off the through path, wired by the engine's closed-loop mode), and the decoder of a precoded lane
after the decision.

The sampler turns the waveform into ``"samples"`` (one per UI); jitter stays a timing quantity until
here, where its own seeded stream moves each sampling instant.
The DFE block is noise dependent: it
decides on the realized signal; its decisions are reported as the observable ``"symbols"``.
"""

from __future__ import annotations

import dataclasses
import math
import os

from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np

from scipy.signal import lfilter

from linkelf.core.noise import jitter as NS
from linkelf.core.signal.dsp.taps import check_banks, check_tap_mask, fir_sparse, fir_stream
from linkelf.core.signal.dsp.adapt import fir_varying, pulse_at_phase
from linkelf.core.signal.ams.adc import AdcChunk, adc_levels, adc_new, adc_quantize
from linkelf.core.signal.ams.converter import ConverterErrors, lane_index, lane_transform
from linkelf.core.signal.dsp.viterbi import viterbi_chunk, viterbi_new
from linkelf.core.noise.devices import summer_noise_psd
from linkelf.core.noise.streams import iid_noise_new, jitter_new, noise_read, noise_source_stream, slicer_offset_draw
from linkelf.core.operators.convolution import overlap_save_chunk, overlap_save_init, overlap_save_plan
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.signal.ams.analog_ffe import decision_delay_ui, delay_line, ffe_fir, noise_paths, pole_sos, summed_paths, tap_paths
from linkelf.core.signal.ams.tap_dac import RealizedTaps, TapDac, tap_dac_realize
from linkelf.core.signal.analog.circuit_contract import Figure, UnrealizableResponse
from linkelf.core.signal.analog.rx_ffe_contract import RxFfeCircuit, RxFfeFigures, RxFfeLoading, RxFfeResponse
from linkelf.core.signal.dsp.basis import FfeBasis
from linkelf.core.signal.dsp.detection import Dfe, DfeChunk, check_thresholds, dfe_chunk, dfe_new
from linkelf.core.signal.dsp.precoding import decode
from linkelf.core.signal.ams.sampler import offset_dfe_chunk, sampler_chunk, sampler_new, slicer_offsets, track_coefficients
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.equalizer import TapEqualizer
from linkelf.blocks.stages import Decision, Filter, Source, Stage, TransferCurve
from linkelf.warn import LevelDoubleCountWarning, LinkElfWarning, NotFromCircuitWarning, _warn_outside

__all__ = ["Sampler", "AdcQuantizer", "SymbolFFE", "MlseDetector", "DecisionFeedback", "RxPrecodingDecoder", "AnalogFfe", "StatedRxFfe"]


def _named(name, make, *args, **kwargs):
    """``make(*args, **kwargs)``, a ValueError it raises naming the block ``name`` (a DFE's or a sequence detector's levels, say)."""
    try:
        return make(*args, **kwargs)
    except ValueError as e:
        raise ValueError(str(e) if str(e).startswith(f"{name}: ") else f"{name}: {e}") from None


def _known_take(block, st, settings, first, n, delay):
    """The transmitted symbols of UIs ``first`` .. ``first + n - 1``, UI k's being symbol k - ``delay``, -1 before the first symbol.

    ``st`` holds the symbols given and not used yet (``known``, from symbol ``known_start``); each ``"known"`` setting extends them,
    from the symbol after the last given. What the last UI needs is used and dropped. A data-aided DFE's feedback and a clock
    recovery's training read their symbols through here, so both align them and refuse them alike."""
    for s in settings:
        if s.name != "known":
            continue
        if s.apply_at_symbol != st["known_start"] + st["known"].size:
            raise ValueError(f"{block}: known symbols must continue at symbol {st['known_start'] + st['known'].size}")
        st["known"] = np.r_[st["known"], np.asarray(s.value, dtype=np.int64)]
    k = first + np.arange(n) - int(delay)
    if n and k[-1] >= st["known_start"] + st["known"].size:
        raise ValueError(f"{block}: UI {first + n - 1} needs known symbol {k[-1]}, which has not come "
                         "(SettingUpdate('known', symbols, apply_at_symbol=first_symbol))")
    out = np.full(n, -1, dtype=np.int64)
    out[k >= 0] = st["known"][k[k >= 0] - st["known_start"]]
    used = max(int(k[-1]) + 1 - st["known_start"], 0) if n else 0
    st.update(known=st["known"][used:], known_start=st["known_start"] + used)
    return out


def _joined(head: ProcessResult, tail: ProcessResult) -> ProcessResult:
    """Two stretches of one chunk, in order, as the one call over the chunk gives them: the outputs end to end, the
    state the second's, the observables joined (an array's values end to end; a ``(first_ui, values)`` pair's values end to end from
    the first's UI, or the one that has it). What a stretch fed back (``"fed"``) where only one reports it (a training schedule that
    ends in the first) is the other's decisions, as one call reports it."""
    if head.out.start + head.out.n != tail.out.start:
        raise ValueError(f"the two stretches do not join: the first ends at {head.out.start + head.out.n}, the second starts at "
                         f"{tail.out.start}")
    obs = {}
    for k in dict.fromkeys((*head.observables, *tail.observables)):
        a, b = head.observables.get(k), tail.observables.get(k)
        if k == "fed" and (a is None) != (b is None):                  # past its training a stretch feeds back its decisions
            a = head.observables["symbols"] if a is None else a
            b = tail.observables["symbols"] if b is None else b
        if a is None or b is None:
            obs[k] = a if b is None else b
        elif isinstance(a, tuple):
            if int(a[0]) + np.size(a[1]) != int(b[0]):
                raise ValueError(f"the two stretches' {k!r} do not join: UI {int(a[0]) + np.size(a[1])} then {int(b[0])}")
            obs[k] = (a[0], np.r_[np.asarray(a[1]), np.asarray(b[1])])
        else:
            obs[k] = np.r_[np.asarray(a), np.asarray(b)]
    out = dataclasses.replace(head.out, values=np.r_[np.asarray(head.out.values), np.asarray(tail.out.values)])
    return ProcessResult(out=out, state=tail.state, consumed=head.consumed + tail.consumed, observables=obs)


def _held_new(n_taps):
    """What a block with ``taps_input`` holds: input with no taps yet, taps with no input yet, one column per UI."""
    return {"held": np.zeros(0), "taps": np.zeros((n_taps, 0)), "start": 0}


def _held_take(block, st, chunk, settings, mask=None):
    """The input and taps of the UIs that have both, and the rest kept for later. ``mask``: the block's
    :func:`~linkelf.core.signal.dsp.taps.tap_mask`, which new taps must keep."""
    held = np.r_[st["held"], np.asarray(chunk.values, dtype=float)]
    taps = st["taps"]
    for s in settings:
        if s.name != "taps":
            continue
        if s.apply_at_symbol != st["start"] + taps.shape[-1]:
            raise ValueError(f"{block}: taps must continue at UI {st['start'] + taps.shape[-1]}")
        check_tap_mask(s.value, mask, block)
        taps = np.concatenate((taps, np.asarray(s.value, dtype=float)), axis=-1)
    n = min(held.size, taps.shape[-1])
    start = st["start"]
    st.update(held=held[n:], taps=taps[..., n:], start=start + n)
    return start, held[:n], taps[..., :n]


@dataclass
class Sampler(Block):
    """Samples the waveform once per UI at ``k M + phase_samples`` plus clock jitter, and the phase of a
    clock recovery loop when one drives it.

    ``phase_samples`` counts from the start of the run, so it includes every delay before the sampler
    (the cursor sample of the pulse response). Clock jitter: random (rms) and dual-Dirac, in UI, and
    ``jitter_extra`` (declared levels, :mod:`linkelf.core.noise.jitter`: duty-cycle distortion,
    bounded uncorrelated, periodic tones, a frequency offset of the receiver's clock); the total offset
    is clipped to +-``max_offset_ui`` (``observables["clipped"]`` counts the clipped UIs, a UI whose edge sample's own offset, a
    clock path's second row, is clipped among them). The random and dual-Dirac jitter are the
    lumped level, the specification's view, and ``jitter_extra`` and ``jitter_sources`` the mechanisms: both are supported and every
    level given is applied, so a dual-Dirac beside the mechanisms it lumps warns (Warns; :mod:`linkelf.core.noise.jitter`, "Two
    levels of jitter").

    Between grid samples the instant is read by ``interp`` (4-point Lagrange or linear), a filter on what the waveform holds, noise
    included: a noise white to half the sample rate keeps 0.641 of its variance half-way between samples and 0.776 over an instant
    anywhere between them (linear: 0.5 and 0.667), which no statistical path cuts. A noise meant as white at the decision is
    band-limited (flat to f_b / 2 it keeps all but 2e-4 at any instant) or given at the slicer; the sampler's and the noise adder's
    block pages have the factors.

    ``jitter_sources``: shaped phase noise, timing :class:`~linkelf.core.types.NoiseSource` values (UI^2/Hz or
    UI, the one-sided PSD from 0 to f_baud / 2), realized at one value per UI
    (:func:`~linkelf.core.noise.streams.jitter_new`) on top of the rest. Each has its own seeded stream, so adding
    one leaves the others as they were. A table past f_baud / 2 is folded into the band, and two sources that hold one PLL's
    oscillator supply are refused with a ValueError (:func:`~linkelf.core.noise.jitter.supply_counted_twice`).

    ``timing_input=True``: the sampling phase comes from a CDR (:class:`~linkelf.blocks.clock.base.ClockRecovery`; where its clock path
    skews the edge samples it hands out two rows, the data samples' offsets and the edge samples'), routed by the
    engine in closed-loop mode as ``SettingUpdate("timing", phases, apply_at_symbol=first_ui)``; the
    sampler emits a UI only once it has that UI's phase, and adds its own clock jitter to it. Without a
    CDR (the default) the phase is fixed, the simple form of the loop.

    ``edge_samples=True``: a second sampling phase half a UI before each data sample, with the same
    timing (``phase_samples`` must be at least M / 2); ``observables["edges"]`` is ``(first_ui,
    values)``, the edge before data UI ``first_ui`` first, for a bang-bang phase detector.

    ``observables["timing"]``, when the phase moves at all: ``(first_ui, offsets)``, the offsets taken in
    this call, in UI.

    ``track_bandwidth_hz``: the track-and-hold's bandwidth, one value, or one per interleaved lane, UI k sampled by lane k mod M. Each
    lane's sample is the waveform through its own pole (:func:`~linkelf.core.signal.ams.sampler.track_coefficients`), read at the
    instant; None, the default, samples the waveform itself. Lanes of unequal bandwidth differ in gain and in delay at high frequency,
    which no gain or skew setting corrects at every frequency. The statistical walk takes each lane's own pulse and noise. The edge
    samples are the clock recovery's own comparators' and do not go through it.

    ``offset_wrap=True``: the total offset wraps modulo one UI into [-1/2, 1/2) about ``phase_samples``, as a phase
    rotator's phase does, instead of being clipped at +-``max_offset_ui``: a loop that runs away then slips cycles, its instant
    sweeping through the eye, and does not freeze at the clip. UI k is always sampled within its own UI, so the decisions stay
    paired with the symbols they were paired with before (a slip costs the errors of the instants near the crossing, as a checker
    that re-synchronizes at once counts them, not a stream one symbol off). With ``edge_samples``, the edge sample of the UI in which
    the offset wraps is out of order: it is taken half a UI before that UI's data sample, so
    where the offset jumps from about +1/2 to about -1/2 it falls before the previous UI's data sample, not between the two data
    samples; one bang-bang output per wrap is read on it (a dither about the wrap's point gives one per crossing, a small share of
    a loop's updates). An edge row of its own (a clock path's second row) is
    moved by the same whole UIs and clipped at ``max_offset_ui`` as before. ``observables["slips"]``: ``(first_ui, steps)``, per UI
    the change in the whole UIs taken off the offset since the UI before (0, or +-1 where the instant crossed the point half a UI
    from its phase; a dither about that point counts each crossing, where a clock recovery's lock report counts net slips with
    hysteresis). ``max_offset_ui`` must then be 0.5 or more (the buffer holds the reach). False, the default: the clip, as before.

    Warns
    -----
    JitterDoubleCountWarning
        When built with a dual-Dirac at the lumped level (``jitter_dd_ui`` not 0) and, in ``jitter_extra``, sources a dual-Dirac
        lumps (a duty-cycle distortion, a bounded jitter, periodic tones), naming the block, its A_DD and those sources: the lumped
        term may already hold them, and both are applied. Keep one level.
        A frequency offset, a spread spectrum and ``jitter_sources`` do not warn. A warning only: nothing is refused
        and nothing applied changes. Also (:func:`~linkelf.core.noise.jitter.overlapping_inputs`): random jitter
        beside a white or profile timing source, a dual-Dirac beside a timing spectrum, and two duty-cycle distortions, one warning
        each.
    JitterBandWarning
        A timing source in ``jitter_sources`` runs past f_baud / 2 with variance above it, naming the source and the share
        (:class:`~linkelf.core.noise.jitter.JitterBandWarning`): every engine folds it into the band.
    """

    name: str
    timebase: TimeBase
    phase_samples: float
    interp: str = "cubic"
    jitter_rj_ui: float = 0.0
    jitter_dd_ui: float = 0.0
    max_offset_ui: float = 0.5
    jitter_extra: tuple = ()
    jitter_sources: tuple = ()
    timing_input: bool = False
    edge_samples: bool = False
    offset_wrap: bool = False
    track_bandwidth_hz: float | tuple | None = None
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("phase_samples", "value", "samples"), Knob("jitter_rj_ui", "value", "UI"),
             Knob("jitter_dd_ui", "value", "UI"))
    observables = frozenset({"clipped", "edges", "slips", "timing"})
    output_kind = "samples"
    _noise: tuple = field(init=False, repr=False)

    def __post_init__(self):
        from linkelf.blocks.transmitter import _check_homes, _extra_jitter_sources, _warn_two_levels

        self.jitter_extra = tuple(self.jitter_extra)
        _warn_two_levels(self)                                     # the two levels of jitter: a warning only
        NS.jitter_keywords(self.jitter_extra)                      # checks the levels
        self.jitter_sources = tuple(self.jitter_sources)
        for src in self.jitter_sources:
            if src.quantity != "timing":
                raise ValueError(f"{self.name}: {src.source_id} is {src.quantity}; jitter sources are timing sources")
        if self.edge_samples and self.phase_samples < self.timebase.samples_per_ui / 2:
            raise ValueError(f"{self.name}: edge samples need phase_samples >= M / 2")
        if self.offset_wrap and not float(self.max_offset_ui) >= 0.5:
            raise ValueError(f"{self.name}: a wrapped offset reaches half a UI either way, so offset_wrap needs max_offset_ui >= 0.5, "
                             f"not {self.max_offset_ui!r}")
        if self.track_bandwidth_hz is not None:
            if np.ndim(self.track_bandwidth_hz):
                self.track_bandwidth_hz = tuple(float(b) for b in self.track_bandwidth_hz)
            try:
                self._track()
            except ValueError as e:
                raise ValueError(f"{self.name}: {e}") from None
        f_b = 1 / self.timebase.ui_s
        srcs = []
        if self.jitter_rj_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.rj", f_hz=[0.0, f_b / 2],
                                           psd_ui2_per_hz=[2 * self.jitter_rj_ui**2 / f_b] * 2))
        if self.jitter_dd_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.dd", x_ui=[-self.jitter_dd_ui, self.jitter_dd_ui],
                                           p=[0.5, 0.5]))
        srcs += _extra_jitter_sources(self.name, self.jitter_extra)
        self._noise = tuple(srcs) + self.jitter_sources
        _check_homes(self)                                         # one home per jitter, the band rule

    @property
    def has_jitter(self) -> bool:
        return bool(self.jitter_rj_ui or self.jitter_dd_ui or self.jitter_extra or self.jitter_sources)

    def _track(self) -> tuple:
        """Each lane's track filter ``(b, a)``, one pair where the lanes are equal; empty with none."""
        if self.track_bandwidth_hz is None:
            return ()
        rows = np.atleast_1d(np.asarray(self.track_bandwidth_hz, dtype=float))
        if not rows.size:
            raise ValueError("track_bandwidth_hz holds no value: give one, or one per lane, or None")
        rows = rows[:1] if np.all(rows == rows[0]) else rows
        return tuple(track_coefficients(b, self.timebase.samples_per_ui / self.timebase.ui_s) for b in rows)

    def quiet(self) -> "Sampler":
        """The same sampler with no clock jitter: it samples at its phase."""
        if not self.has_jitter:
            return self
        return dataclasses.replace(self, jitter_rj_ui=0.0, jitter_dd_ui=0.0, jitter_extra=(), jitter_sources=())

    def stages(self) -> tuple:
        return (Source("jitter", what="jitter", declares=self._noise),           # drawn by the code of the decision
                self.curve_stage(), Decision("sample", self.forward, acts="sample"))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self._noise,
                          note="sampling: the statistical engine samples the pulse at its own cursor")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        m = timebase.samples_per_ui
        timed = self.has_jitter or self.timing_input
        reach = self.max_offset_ui if timed else 0.0
        st = {"sampler": sampler_new(m, self.phase_samples, interp=self.interp, max_offset_ui=reach)}
        st["edge"] = sampler_new(m, self.phase_samples - m / 2, interp=self.interp,
                                 max_offset_ui=reach) if self.edge_samples else None
        st["jitter"] = jitter_new(1 / timebase.ui_s, rng, rj_rms_ui=self.jitter_rj_ui, dd_ui=self.jitter_dd_ui,
                                  sources=self.jitter_sources, **NS.jitter_keywords(self.jitter_extra)) if self.has_jitter else None
        st["timing_next"] = 0
        if self.track_bandwidth_hz is not None:                    # each lane's own pole, and the sampler that reads it
            st["track"] = [(np.zeros(1), st["sampler"]) for _ in self._track()]
        if self.offset_wrap:
            st["wrap_ui"] = 0                                      # the whole UIs taken off the last UI's offset
        return st

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk")
        st = dict(state)
        tau = None
        tau_e = None
        if self.timing_input:
            given = [np.asarray(s.value, dtype=float) for s in settings if s.name == "timing"]
            tau = np.concatenate([v[0] if v.ndim == 2 else v for v in given]) if given else np.zeros(0)
            if any(v.ndim == 2 for v in given):                       # a second row: the edge samples' own
                tau_e = np.concatenate([v[1] if v.ndim == 2 else v for v in given])
            if st["jitter"] is not None and tau.size:
                st["jitter"], own = noise_read(st["jitter"], tau.size)
                tau = tau + own
                tau_e = None if tau_e is None else tau_e + own
        elif st["jitter"] is not None:
            # offsets for the UIs this waveform can complete (one per UI of input is always enough)
            n_new = int(np.ceil(chunk.n / self.timebase.samples_per_ui))
            st["jitter"], tau = noise_read(st["jitter"], n_new)
        observables = {}
        if tau is not None and self.offset_wrap:                 # a rotator's phase: modulo one UI, each crossing a slip
            whole = np.floor(tau + 0.5)
            steps = np.diff(np.r_[float(st["wrap_ui"]), whole]).astype(np.int64)
            if whole.size:
                st["wrap_ui"] = int(whole[-1])
            tau = tau - whole
            clipped = 0
            if tau_e is not None:                                 # an edge row of its own: the same whole UIs, then its clip
                tau_e = tau_e - whole[:tau_e.size]
                if st["edge"] is not None:
                    clipped = int(np.count_nonzero(np.abs(tau_e) > self.max_offset_ui))
            observables["clipped"] = clipped
            observables["slips"] = (st["timing_next"], steps)
            observables["timing"] = (st["timing_next"], tau)
            st["timing_next"] += tau.size
        elif tau is not None:
            clipped = int(np.count_nonzero(np.abs(tau) > self.max_offset_ui))
            if tau_e is not None and st["edge"] is not None:     # an edge row of its own: its clipped UIs too
                clipped += int(np.count_nonzero((np.abs(tau_e) > self.max_offset_ui) & ~(np.abs(tau[:tau_e.size]) > self.max_offset_ui)))
            tau = np.clip(tau, -self.max_offset_ui, self.max_offset_ui)
            observables["clipped"] = clipped
            observables["timing"] = (st["timing_next"], tau)
            st["timing_next"] += tau.size
        if "track" in st:
            samples, states = None, []
            for l, ((b, a), (z, sampler)) in enumerate(zip(self._track(), st["track"])):
                y, z = lfilter(b, a, chunk.values, zi=z)
                r = sampler_chunk(sampler, y, tau)
                states.append((z, r.state))
                samples = np.empty(r.samples.size) if samples is None else samples
                mine = lane_index(r.first_ui, r.samples.size, len(st["track"])) == l
                samples[mine] = r.samples[mine]
            st["track"] = states
            r = r._replace(samples=samples)
        else:
            r = sampler_chunk(st["sampler"], chunk.values, tau)
            st["sampler"] = r.state
        if st["edge"] is not None:
            te = tau if tau_e is None else np.clip(tau_e, -self.max_offset_ui, self.max_offset_ui)
            e = sampler_chunk(st["edge"], chunk.values, te)
            st["edge"] = e.state
            observables["edges"] = (e.first_ui, e.samples)
        out = Chunk(r.samples, r.first_ui, chunk.timebase, "samples", chunk.unit)
        return ProcessResult(out=out, state=st, consumed=chunk.n, observables=observables)


@dataclass
class AdcQuantizer(Block):
    """ADC on the sampler output: saturation at a clip level and a uniform quantizer of ``n_bits``
    noise-equivalent bits (:func:`~linkelf.core.signal.ams.adc.adc_quantize`), placed before the Rx FFE.

    ``full_scale_v`` is the ADC's full scale F: the range is +-F and
    LSB = 2 F / (2^N - 1). It is required when ``n_bits`` is given: there is no default range. It is a
    voltage at this block's input. Behind a :class:`~linkelf.blocks.gain.Vga` of realized gain g, the
    same ADC seen from the VGA's input has full scale F / g and LSB 2 F / (g (2^N - 1)). Give the volts of
    the circuit, or a level from a rule (:func:`~linkelf.core.analysis.clipping.adc_clip_level`).

    ``clip_backoff_db`` sets where the input saturates: at +-F 10^(-backoff / 20), at or below the full
    scale. The default 0 saturates at the full scale, the proposed text's one number. With a backoff the LSB and
    the quantization noise stay those of F, and the codes above the clip level go unused.

    **An ideal quantizer, unless ``errors`` says otherwise.** The block rounds each sample to the nearest level of a uniform grid and
    saturates: it has no nonlinearity (INL, DNL) and no interleaving spurs until ``errors`` gives them (below), no aperture jitter
    (that is the :class:`Sampler`'s) and no noise of its own (a :class:`~linkelf.blocks.noise.NoiseAdder` of ``kind="samples"``
    between the sampler and the ADC is its input-referred noise). ``n_bits`` is therefore
    the number of bits of that ideal grid, not a measured effective number of bits: an ENOB from a converter's measured SINAD
    counts every one of those impairments as if it were quantization, and it is stated for a full-scale sine, which a PAM
    signal at the clip level is not. Giving a measured ENOB as ``n_bits`` stands for all of them by one uniform error of
    LSB^2 / 12, the annex's reading (below); to see them apart, give the converter's resolution here, its static errors in ``errors``,
    and its noise and jitter as their own sources. A fractional ``n_bits`` is taken as it is: the grid has LSB = 2 F / (2^N - 1), the same formula, so
    its levels are not a whole number between -F and F, the outermost level lies up to half an LSB inside the full scale, and
    a sample beyond it saturates there and counts as clipped.

    ``n_bits=None`` is a through (no ADC, and neither setting is used), so a run with and without the ADC
    can keep the same block names (and so the same seeded streams in every other block). Observable
    ``"clipped"``: the number of samples saturated at the clip level in the chunk. Linear view: a through
    with the uniform quantization noise as a flat source, LSB^2 / 12 at the symbol rate (178A-28, 178A-29), valid
    while the input does not saturate. The statistical engine's walk of a linear link takes that source; the time domain rounds each
    sample to its codes.

    **A real converter's static errors**: ``errors``, a :class:`~linkelf.core.signal.ams.converter.ConverterErrors` (None, or one whose
    errors are all zero: the ideal part, to the bit). Its M interleaved lanes take the samples in turn, the sample k by lane k mod M,
    counted by the sample's own index. Each lane's gain and offset act at its input, ahead of the quantizer and its saturation:
    the quantizer sees g x + o. The level errors move its decision thresholds, in LSB, 2^N - 1 of them on the mid-rise grid (2^N - 2 on
    the mid-tread one, which has one level fewer) and the same on every lane or a row per lane; the code is the number of thresholds at
    or below the sample, so a pair that has crossed reads as a thermometer code does. They need whole bits. The lanes' timing skew
    and track bandwidth belong to the instant the sample is taken, so to the :class:`Sampler` (its ``jitter_extra`` and
    ``track_bandwidth_hz``). Without bits there is no converter, and errors are refused.

    In the statistical engine's walk each phase of the lanes has its own pulse and shift, and the error ratio is their mean. The level
    errors enter by their variance, LSB^2 times their mean square, beside the LSB^2 / 12 of the steps (the exact mean-square error of an
    input spread evenly over the range); the pattern they leave, the same error at the same voltage, only the time domain holds, and the
    walk says so.

    P802.3dj D3.3 states the reference receiver's converter as noise only: the noise-equivalent bits N_qb and the clipping
    probability P_qc of Table 178A-9 set a uniform quantization noise (178A.1.7.6). The annex names no interleaving, so a reference
    receiver's ``n_bits`` stands for every impairment of the converter, interleaving included, and takes no ``errors``.

    Examples
    --------
    >>> import numpy as np
    >>> from linkelf.core.types import Chunk, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> adc = AdcQuantizer("adc", tb, n_bits=3, full_scale_v=0.35, errors=ConverterErrors(lanes=2, offset_v=(0.0, 0.1)))
    >>> adc.forward(Chunk(np.array([0.04, 0.04, 0.04]), 1, tb, "samples"), None).out.values.round(3).tolist()     # lanes 1, 0, 1
    [0.15, 0.05, 0.15]
    """

    name: str
    timebase: TimeBase
    n_bits: float | None
    full_scale_v: float | None = None
    clip_backoff_db: float = 0.0
    mode: str = "mid-rise"
    errors: ConverterErrors | None = None
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("n_bits", "value", "bits"), Knob("full_scale_v", "value", "V"),
             Knob("clip_backoff_db", "value", "dB"))
    observables = frozenset({"clipped"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    through_observables = {"clipped": 0}
    _noise: tuple = field(init=False, repr=False)
    adc: object = field(init=False, repr=False)

    def __post_init__(self):
        if self.n_bits is not None and self.full_scale_v is None:
            raise ValueError(f"{self.name}: an ADC needs its full scale full_scale_v (+-volts at its input)")
        self.adc = None if self.n_bits is None else adc_new(self.n_bits, self.full_scale_v,
                                                            clip_backoff_db=self.clip_backoff_db, mode=self.mode)
        if self.errors is not None and not isinstance(self.errors, ConverterErrors):
            raise ValueError(f"{self.name}: errors is a ConverterErrors or None, not {type(self.errors).__name__}")
        self._thresholds_v = None
        square = 0.0
        if self.errors is not None and not self.errors.none:
            if self.adc is None:
                raise ValueError(f"{self.name}: n_bits=None is no converter, and it was given a converter's errors: give it bits, or "
                                 "errors=None")
            if len(self.errors.inl_lsb) and np.any(np.asarray(self.errors.inl_lsb)):
                if int(self.n_bits) != self.n_bits:
                    raise ValueError(f"{self.name}: a threshold's error needs whole bits, not n_bits={self.n_bits:g}, whose levels are "
                                     "not a converter's codes")
                levels = adc_levels(self.adc)
                inl = self.errors.inl_rows(levels.size - 1)
                self._thresholds_v = np.sort((levels[1:] + levels[:-1]) / 2 + inl * self.adc.lsb_v, axis=1)
                square = float(np.mean(inl ** 2))
        f_b = 1 / self.timebase.ui_s
        self._noise = () if self.adc is None else (NoiseSource.voltage(
            f"{self.name}.quantization", f_hz=[0.0, f_b / 2],
            psd_v2_per_hz=[(self.adc.lsb_v**2 / 12 + square * self.adc.lsb_v**2) / (f_b / 2)] * 2),)

    def quantize(self, x, start: int) -> AdcChunk:
        """The samples ``x``, the first of index ``start``, through their lanes and the quantizer: ``(y, clipped)``, as
        :func:`~linkelf.core.signal.ams.adc.adc_quantize` gives them."""
        if self.errors is None or self.errors.none:
            return adc_quantize(self.adc, x)
        x = lane_transform(x, start, self.errors)
        if self._thresholds_v is None:
            return adc_quantize(self.adc, x)
        xc, levels = np.clip(x, -self.adc.clip_v, self.adc.clip_v), adc_levels(self.adc)
        lane, y = lane_index(start, x.size, self.errors.lanes), np.empty(x.size)
        for l in range(self.errors.lanes):
            mine = lane == l
            y[mine] = levels[np.searchsorted(self._thresholds_v[l], xc[mine], side="right")]
        return AdcChunk(y, np.abs(x) > self.adc.clip_v)

    def stages(self) -> tuple:
        return (Source("quantization", declares=self._noise),                   # the linear view's; the code quantizes
                self.curve_stage(), Decision("quantize", self.forward, acts="quantize"))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self._noise,
                          note="linearized ADC: uniform quantization noise LSB^2/12, valid without saturation")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        if self.adc is None:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables={"clipped": 0})
        q = self.quantize(chunk.values, chunk.start)
        return ProcessResult(out=Chunk(q.y, chunk.start, chunk.timebase, "samples", chunk.unit), state=state,
                             consumed=chunk.n, observables={"clipped": int(np.count_nonzero(q.clipped))})


@dataclass
class SymbolFFE(TapEqualizer, Block):
    """Symbol-spaced FFE on samples, ``y[k] = sum_i c[i] x[k - i]``.

    The delay of the data is in the taps. ``cursor`` says which tap is the cursor and has no effect in the filter:
    only the engine and the loops read it, as the delay of the decisions after this block (a bang-bang CDR's check,
    a known symbol's alignment) and the cursor of a solve (:class:`~linkelf.engines.adapters.EqualizerAdaptation`). Bypassed, the
    block passes its input and delays nothing, so no delay counts its cursor.

    ``taps_input=True``: the taps come from a Live :class:`~linkelf.engines.adapters.EqualizerAdaptation`, routed
    by the engine in closed-loop mode as ``SettingUpdate("taps", columns, apply_at_symbol=first_ui)``, one
    column per UI, shape (n_taps, n). The block holds its current values and takes updates, nothing else:
    input it has no taps for waits. New taps act on the input history at once. ``taps``
    are then the first taps, and ``observables["input"]`` is the input of the UIs emitted.

    ``floating_banks``: banks of taps far from the others, each ``(start, length)`` with ``start`` an index into
    ``taps`` (:func:`~linkelf.core.signal.dsp.taps.tap_mask`). ``taps`` stays the flat line, tap i being i UI of delay, and
    it must be zero outside the fixed part and the banks; ``n_fixed`` is the length of the fixed part, by default
    everything before the first bank. Given, the banks are used as they are; not given, there are none, and nothing
    selects them. A loop that drives this block keeps the zeros: ``tap_mask``, None with no banks,
    is what it reads. The cursor must be one of the taps that may be non-zero.

    The equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`): the receiver's FFE (role ``"ffe"``) with
    the ideal hardware's answers, its taps applied as asked and the ideal basis, so the same solve and adapter drive it and a
    mixed-signal FFE alike.
    """

    name: str
    taps: np.ndarray
    timebase: TimeBase
    cursor: int = 0
    taps_input: bool = False
    floating_banks: tuple = ()
    n_fixed: int | None = None
    noise: tuple = ()
    equalizer_role = "ffe"
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("taps", "taps"), Knob("cursor", "index"), Knob("floating_banks", "index"))
    observables = frozenset({"input"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    tap_mask: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
        self._refuse_noise()
        self.taps = np.atleast_1d(np.asarray(self.taps, dtype=float)).ravel()
        self.floating_banks, self.tap_mask = check_banks(self.taps, self.floating_banks, self.n_fixed, what=self.name)
        if self.tap_mask is not None and not (0 <= self.cursor < self.taps.size and self.tap_mask[self.cursor]):
            raise ValueError(f"{self.name}: the cursor, tap {self.cursor}, is outside the fixed part and the floating banks")

    def stages(self) -> tuple:
        return (Filter("taps", self.forward, h=self._h),)

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        k = np.arange(self.taps.size)
        h = np.exp(-2j * np.pi * f_hz[:, None] * k[None, :] * self.timebase.ui_s) @ self.taps
        return LinearView(f_hz=f_hz, h=h, noise=self.noise, note="symbol-spaced: periodic in f_baud")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if self.taps_input:
            return {"history": np.zeros(self.taps.size - 1), **_held_new(self.taps.size)}
        return np.zeros(self.taps.size - 1)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        if self.taps_input:
            st = dict(state)
            start, x, taps = _held_take(self.name, st, chunk, settings, self.tap_mask)
            y, st["history"] = fir_varying(taps, x, st["history"], mask=self.tap_mask)
            return ProcessResult(out=Chunk(y, start, chunk.timebase, "samples", chunk.unit), state=st, consumed=chunk.n,
                                 observables={"input": x})
        if not chunk.n:                                               # a closed-loop chain's turn with nothing new
            return ProcessResult(out=chunk, state=state, consumed=0)
        fir = fir_stream if self.tap_mask is None else fir_sparse
        r = fir(self.taps, np.asarray(chunk.values, dtype=float), state=state if self.taps.size > 1 else None)
        return ProcessResult(out=Chunk(r.y, chunk.start, chunk.timebase, "samples", chunk.unit), state=r.state,
                             consumed=chunk.n)


#: the grid of an analog FFE's summer noise and the shaper that draws it in a time-domain run, as a CTLE's own noise has
_SUMMER_NOISE_POINTS = (1 << 12) + 1
_SUMMER_NOISE_FFT = 4096
#: the frames a warning raised while a block is built skips, so that it names the caller's line
_SKIP_FRAMES = (os.path.join(str(Path(__file__).parents[1]), ""), os.path.splitext(dataclasses.__file__)[0])


def _misses(has: RxFfeResponse, ask: RxFfeResponse, *, lossy: bool, roomy: bool) -> list:
    """What of a block's ask a circuit's response does not give, by name, to rounding: its delays, its taps' range (at least it, where ``roomy``),
    its summer's settling, its cells' gains (on a ``lossy`` line no less than those asked below 1), the least bandwidth asked."""
    near = lambda a, b: len(a) == len(b) and bool(np.allclose(a, b, rtol=1e-9, atol=0.0))                              # noqa: E731
    out = [] if near(has.cell_delay_s, ask.cell_delay_s) else ["cell delays"]
    if len(has.tap_full_scale) != len(ask.tap_full_scale) or not (
            np.all(np.asarray(has.tap_full_scale) >= np.asarray(ask.tap_full_scale) * (1 - 1e-9)) if roomy else near(has.tap_full_scale, ask.tap_full_scale)):
        out.append("taps' range")
    if not near((has.summer_tau_s,), (ask.summer_tau_s,)):
        out.append("summer_bandwidth_hz")
    if len(has.cell_gain) == len(ask.cell_gain):
        g, want = np.asarray(has.cell_gain), np.asarray(ask.cell_gain)
        if not (np.all((g >= want * (1 - 1e-9)) | (want == 1.0)) if lossy else near(g, want)):
            out.append("cell_loss_db")
    if ask.cell_bandwidth_hz is not None and has.cell_bandwidth_hz < ask.cell_bandwidth_hz * (1 - 1e-9):
        out.append("cell_bandwidth_hz")
    return out


def _same_curve(a, b) -> bool:
    """Whether two curves are one: the same object, or alike by what they say and what they give."""
    if a is b:
        return True
    x = np.linspace(-2.0, 2.0, 41)
    return a is not None and a == b and np.array_equal(a.output(x), b.output(x))


def _dtft(fir: np.ndarray, f_hz, dt_s: float) -> np.ndarray:
    """sum_k fir[k] exp(-j 2 pi f k dt) on ``f_hz``: over the non-zero taps, or by Horner's rule for a long FIR."""
    f = np.asarray(f_hz, dtype=float)
    nz = np.flatnonzero(fir)
    if nz.size <= 64:
        h = np.exp(-2j * np.pi * f.ravel()[:, None] * nz[None, :] * dt_s) @ fir[nz]
    else:
        h = np.polyval(fir[::-1].astype(complex), np.exp(-2j * np.pi * f.ravel() * dt_s))
    return h.reshape(f.shape)


class StatedRxFfe(NamedTuple):
    """The stated figures an :class:`AnalogFfe`'s circuit took over (:meth:`AnalogFfe.with_circuit`): compared in
    :meth:`AnalogFfe.figures`; the noise and the curve run where the circuit models none, or its switch is off.

    Attributes
    ----------
    cell_bandwidth_hz : float or sequence of float, optional
        The stated ``cell_bandwidth_hz``: the least a cell of the circuit may have.
    cell_loss_db : float or sequence of float, default 0
        The stated ``cell_loss_db``: a line of buffers has it; a line of coils, where it is above 0, loses no more.
    noise_v_per_rthz : float, default 0
        The stated ``summer_noise_v_per_rthz``.
    transfer_curve : TransferCurve, optional
        The stated linear range, the block's ``transfer_curve``, where it is not linear.
    """

    cell_bandwidth_hz: object = None
    cell_loss_db: object = 0.0
    noise_v_per_rthz: float = 0.0
    transfer_curve: TransferCurve | None = None


@dataclass
class AnalogFfe(TapEqualizer, Block):
    """An FFE in the continuous-time path before the sampler: a tapped delay line whose taps are weighted and summed, at its system
    level.

    The signal enters a line of n - 1 delay cells; tap 0 takes the line's input and tap i cell i's output, each weighted by its
    coefficient (``taps``, V/V) and summed, and the sum drives the sampler. Built with its defaults it is the ideal line, three taps a
    UI apart (one before the cursor, the cursor, one after), and runs as the FIR on the waveform with the taps M samples apart, to the
    bit: the same filter, the same code (``scipy.signal.lfilter``), as a :class:`~linkelf.blocks.fir.FIRBlock` holding that FIR. Its
    system level is behavioural values, each defaulting to the ideal, whose law is :mod:`~linkelf.core.signal.ams.analog_ffe`:

    - ``tap_spacing_ui``: the cells' delay, one UI or a fraction of one (a fractionally spaced line);
    - ``cell_bandwidth_hz``, ``cell_loss_db``, ``cell_delay_error_ui``: each cell's pole, loss and delay error, once for every cell
      or once per cell. A cell's delay toward DC is the spacing plus its error, its pole's own delay included (what a cell measures);
    - ``tap_dac``: the taps' DAC (:class:`~linkelf.core.signal.ams.tap_dac.TapDac`), its step and range: the block applies the taps
      it realizes (:meth:`realized_taps`) in both views and reports both (:meth:`tap_report`);
    - ``summer_bandwidth_hz``: the summer's pole, on the summed signal and on the summer's own noise;
    - ``summer_noise_v_per_rthz``: the summer's input-referred white noise, through its pole
      (:func:`~linkelf.core.noise.devices.summer_noise_psd`), drawn by the block in a time-domain run and declared at its output for a
      statistical one; independent of the taps;
    - the summer's linear range: the block's ``transfer_curve`` (:meth:`~linkelf.blocks.stages.TransferCurve.saturation`,
      :meth:`~linkelf.blocks.stages.TransferCurve.compression`), on its output after the summer and its noise, as an amplifier's
      output compression is. Not linear, the time domain runs it and the statistical engine refuses the link, naming this block.

    Both engines run the same discrete line, one FIR on the waveform's grid (:func:`~linkelf.core.signal.ams.analog_ffe.ffe_fir`):
    the time domain filters with it, by ``lfilter`` where the line is a sparse FIR and by overlap-save otherwise, and a statistical
    walk takes it among the path's FIRs (:meth:`waveform_taps`); its linear view is that FIR's response. The cells' and the summer's
    poles are the bilinear transform's at the grid's rate, a fraction of a sample of delay the cubic interpolation a sampler uses.

    **Its circuit**. :meth:`with_circuit` derives a topology of
    :mod:`~linkelf.core.signal.analog.rx_ffe_contract` from this block's own cell delays, its taps' range (the tap DAC's, or the taps
    themselves), its summer's pole and ``loading``. The cells' and the summer's settling then run as the circuit has them, each
    tap's path from the line's own response; its noise, at the taps applied, and its power follow, and its pairs compress the signal each on its
    own tap, before the sum (``circuit_compression``: not linear, so the time domain alone runs it). A stated ``cell_bandwidth_hz`` is the least
    a cell may have. When a delay, the taps' range, the summer's pole or the loading moves, the circuit is derived again with the same devices.
    Its noise depends on the taps, and a solve's basis does not hold it: the taps solved are the best without it.

    The equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`): a receiver's FFE (role ``"ffe"``). An
    :class:`~linkelf.engines.adapters.EqualizerAdaptation` in Fixed mode sets its taps, given or solved; a solve with ``solve_on``
    ``"hardware"`` (the default) solves on this block's basis (:meth:`tap_basis`): each tap's path read at the
    sampler, the decided symbol where the cursor tap's path puts it, the line's input noise through each path. The ideal line's basis
    is the ideal one (None), on which the solve is the solve as it was, to the bit. No Live loop drives it (its taps
    come from a direct solve), so ``taps_input`` and ``floating_banks`` are refused. The cursor is where the decisions are, for a
    solve; the delay of the decisions after the sampler is the time domain's delay search's, as for any delay before the sampler.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    taps : array_like, default (0.0, 1.0, 0.0)
        The coefficients asked for, V/V, one per tap (one more than the cells).
    cursor : int, default 1
        The cursor tap.
    tap_spacing_ui : float, default 1
        The cells' delay, UI, above 0.
    cell_bandwidth_hz : float or sequence of float, optional
        Each cell's pole (one real pole), once for all or once per cell; None: none. Below the grid's half rate, and with its own
        delay toward DC, 1 / (2 pi f), no longer than the cell's delay.
    cell_loss_db : float or sequence of float, default 0
        Each cell's loss, dB: tap i's path carries the losses of the cells before it.
    cell_delay_error_ui : float or sequence of float, default 0
        Each cell's delay error, UI.
    tap_dac : TapDac, optional
        The taps' DAC; None: the taps applied as asked.
    summer_bandwidth_hz : float, optional
        The summer's pole; None: none. Below the grid's half rate.
    summer_noise_v_per_rthz : float, default 0
        The summer's input-referred white noise density, V/sqrt(Hz); it needs ``summer_bandwidth_hz``.
    taps_input : bool, default False
        Kept for the equalizer contract's adapters, which set it False; True is refused.
    floating_banks : tuple, default ()
        Kept for the contract; a bank is refused.
    loading : RxFfeLoading, optional, keyword only
        What each side of the summer drives, required to attach a circuit.
    circuit : RxFfeCircuit, optional, keyword only
        The circuit it is built from, any topology of the contract; :meth:`with_circuit` derives it. It gives the cells' poles and losses, so
        ``cell_bandwidth_hz`` and ``cell_loss_db`` are not given beside it.
    circuit_noise : bool, default True, keyword only
        With a circuit, whether its own noise is drawn. Off, the stated noise answers (none where none was stated).
    circuit_compression : bool, default True, keyword only
        With a circuit whose pairs have a law, whether they compress the signal. Off, its small-signal response and the stated curve (none where
        none was stated).
    stated : StatedRxFfe, optional, keyword only
        The stated figures its circuit took over.
    bypass, transfer_curve, latency_samples : keyword only
        As every block (:class:`~linkelf.blocks.base.Block`).

    Raises
    ------
    ValueError
        The cursor is not one of the taps; ``taps_input`` or a floating bank; a negative summer noise, or one with no summer pole; a
        cell value neither one nor one per cell; a pole at or past the grid's half rate, or one whose own delay is longer than its
        cell's, or a cell whose delay is not above 0; a tap delayed by a fraction of a sample under one sample (the grid's interpolation needs
        the sample after it: more samples per UI); a tap DAC whose per-tap values are not one per tap (each naming the block). In a
        run: a timebase other than the block's, or a chunk that is not a waveform. With a circuit: one not of the contract, a cell's pole or
        loss given beside it, no summer pole, one given by its own values whose response is not this block's; stated figures with none; a
        loading not above 0.
    UnrealizableResponse
        A setting for which no circuit of its topology exists.

    Warns
    -----
    LinkElfWarning
        A tap asked for outside the tap DAC's range, saturated at its end: once, when the block is built, naming the taps.
    LevelDoubleCountWarning
        A ``summer_noise_v_per_rthz``, or a ``transfer_curve`` that is not linear, given beside a circuit whose own noise, or law, runs: both do.
    NotFromCircuitWarning
        A stated noise or curve that runs because the circuit's topology models none.

    Examples
    --------
    The ideal line is the UI-spaced FIR on the waveform:

    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
    >>> ffe = AnalogFfe("rx_ffe", tb, taps=(-0.1, 1.0, -0.25))
    >>> ffe.equalizer_level, ffe.waveform_taps().tolist(), ffe.tap_basis() is None
    ('ideal', [-0.1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -0.25], True)

    Its system level: cells with a pole, a loss and a delay error, a summer with a pole and noise, and a 5-bit tap DAC:

    >>> from linkelf.core.signal.ams.tap_dac import tap_dac
    >>> sys_ = AnalogFfe("rx_ffe", TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32), taps=(-0.1, 1.0, -0.25), cell_bandwidth_hz=80e9,
    ...                  cell_loss_db=0.5, cell_delay_error_ui=(0.0, 0.03), summer_bandwidth_hz=60e9, summer_noise_v_per_rthz=2e-9,
    ...                  tap_dac=tap_dac(5, 1.2))
    >>> sys_.equalizer_level, sys_.realized_taps().round(4).tolist(), sys_.tap_report().codes.tolist()
    ('system', [-0.08, 1.04, -0.24], [-1, 13, -3])
    >>> [s.source_id for s in sys_.linear([1e9]).noise], round(float(abs(sys_.linear([0.0]).h[0])), 4)
    (['rx_ffe.summer_noise'], 0.6879)
    """

    name: str
    timebase: TimeBase
    taps: np.ndarray = (0.0, 1.0, 0.0)
    cursor: int = 1
    tap_spacing_ui: float = 1.0
    cell_bandwidth_hz: object = None
    cell_loss_db: object = 0.0
    cell_delay_error_ui: object = 0.0
    tap_dac: TapDac | None = None
    summer_bandwidth_hz: float | None = None
    summer_noise_v_per_rthz: float = 0.0
    taps_input: bool = False
    floating_banks: tuple = ()
    loading: RxFfeLoading | None = field(default=None, kw_only=True)
    circuit: RxFfeCircuit | None = field(default=None, kw_only=True)
    circuit_noise: bool = field(default=True, kw_only=True)
    circuit_compression: bool = field(default=True, kw_only=True)
    stated: StatedRxFfe | None = field(default=None, kw_only=True)
    equalizer_role = "ffe"
    views = frozenset({"linear", "process"})
    noise_dependent = False
    #: its process view draws its summer's noise (as a CTLE draws its own): a time-domain run takes it
    realizes_noise = True
    KNOBS = (Knob("taps", "taps"), Knob("cursor", "index"), Knob("tap_spacing_ui", "value", "UI"),
             Knob("cell_bandwidth_hz", "value", "Hz"), Knob("cell_loss_db", "value", "dB"), Knob("cell_delay_error_ui", "value", "UI"),
             Knob("summer_bandwidth_hz", "value", "Hz"), Knob("summer_noise_v_per_rthz", "value", "V/rtHz"),
             Knob("circuit_noise", "flag"), Knob("circuit_compression", "flag"))
    input_kinds = frozenset({"waveform"})
    output_kind = "waveform"
    tap_mask: None = field(init=False, repr=False, default=None)

    def __post_init__(self):
        self.taps = np.atleast_1d(np.asarray(self.taps, dtype=float)).ravel()
        n = self.taps.size
        if not (isinstance(self.cursor, (int, np.integer)) and 0 <= int(self.cursor) < n):
            raise ValueError(f"{self.name}: the cursor is one of its {n} taps, 0 to {n - 1}, not {self.cursor!r}")
        if self.taps_input:
            raise ValueError(f"{self.name}: an analog FFE takes its taps as given or from a fixed solve (no Live loop "
                             "drives it); taps_input=True is not built")
        if self.floating_banks:
            raise ValueError(f"{self.name}: an analog FFE's taps are one delay line; floating banks are not built for it")
        noise = float(self.summer_noise_v_per_rthz)
        if not (math.isfinite(noise) and noise >= 0):
            raise ValueError(f"{self.name}: the summer's noise density is 0 or more, not {self.summer_noise_v_per_rthz!r}")
        if noise and self.summer_bandwidth_hz is None:
            raise ValueError(f"{self.name}: the summer's noise is white at its input and band-limited by its pole: give "
                             "summer_bandwidth_hz (a white noise up to the grid's half rate would change with the samples per UI)")
        try:
            self._line = delay_line(n, self.timebase.samples_per_ui, self.timebase.ui_s, spacing_ui=self.tap_spacing_ui,
                                    cell_bandwidth_hz=self.cell_bandwidth_hz, cell_loss_db=self.cell_loss_db,
                                    cell_delay_error_ui=self.cell_delay_error_ui, summer_bandwidth_hz=self.summer_bandwidth_hz)
            report = None if self.tap_dac is None else tap_dac_realize(self.tap_dac, self.taps)
        except ValueError as e:
            raise ValueError(f"{self.name}: {e}") from None
        if report is not None and np.any(report.clipped):
            at = np.flatnonzero(report.clipped)
            _warn_outside(f"{self.name}: tap{'s' if at.size > 1 else ''} {', '.join(str(int(i)) for i in at)} asked "
                          f"{', '.join(f'{report.requested[i]:.6g}' for i in at)}, outside the tap DAC's range: applied "
                          f"{', '.join(f'{report.taps[i]:.6g}' for i in at)}", LinkElfWarning, stacklevel=3,
                          skip_file_prefixes=_SKIP_FRAMES)
        self._take_circuit()
        if self._level_notes:
            from linkelf.blocks.analog import _rebuilt_from

            before = _rebuilt_from(self)                                              # a copy at another setting does not warn again
            for text, twice in self._level_notes:
                if isinstance(before, AnalogFfe) and (text, twice) in before._level_notes:
                    continue
                if twice:
                    _warn_outside(text, LevelDoubleCountWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
                else:
                    _warn_outside(text, NotFromCircuitWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
        self._paths = tap_paths(self._line) if self.circuit is None else summed_paths(self._line_firs, self._line)
        self._fir = ffe_fir(self._paths, self.realized_taps())
        self._plan = None if self._line.sparse and self.circuit is None else overlap_save_plan(self._fir)
        density = self.noise_in_run_v_per_rthz
        if np.any(density):
            f = np.linspace(0.0, 0.5 / self.timebase.dt_s, _SUMMER_NOISE_POINTS)
            psd = summer_noise_psd(f, 1.0, self.summer_bandwidth_hz, fs_hz=1.0 / self.timebase.dt_s) * density ** 2
            self._noise = (NoiseSource.voltage(f"{self.name}.summer_noise", f_hz=f, psd_v2_per_hz=psd),)
        else:
            self._noise = ()

    # its circuit
    def _asked_response(self) -> RxFfeResponse:
        """What this block asks of its circuit: its cells' delays and gains, its taps' range, its summer's time constant and the least
        bandwidth a cell may have (the least of those stated)."""
        n, ui, st = self.taps.size, self.timebase.ui_s, self.stated or StatedRxFfe(self.cell_bandwidth_hz, self.cell_loss_db)
        if self.tap_dac is None:
            full = np.abs(self.taps)
        else:
            lsb, lo, hi = (np.broadcast_to(np.asarray(v, dtype=float), (n,)) for v in self.tap_dac)
            full = lsb * np.maximum(np.abs(lo), np.abs(hi))
        gain = 10.0 ** (-np.broadcast_to(np.asarray(st.cell_loss_db, dtype=float), (n - 1,)) / 20.0)
        least = None if st.cell_bandwidth_hz is None else float(np.min(st.cell_bandwidth_hz))
        return RxFfeResponse(tuple(float(d) * ui for d in self._line.cell_delay_ui), tuple(float(v) for v in full),
                             None if self.summer_bandwidth_hz is None else 1.0 / (2.0 * math.pi * float(self.summer_bandwidth_hz)),
                             tuple(float(g) for g in gain), None if least is None or math.isinf(least) else least)

    def _take_circuit(self):
        """Its circuit at this block's settings: as it is where it gives them, derived again where one moved."""
        self._laws, self._line_firs, self._level_notes = None, None, ()
        if self.loading is not None:
            c = getattr(self.loading, "c_l_f", None)
            if c is None or not (np.isfinite(c) and c > 0):
                raise ValueError(f"{self.name}: loading is an RxFfeLoading of a capacitance above 0, not {self.loading!r}")
        if self.circuit is None:
            if self.stated is not None:
                raise ValueError(f"{self.name}: stated figures are a circuit's comparison; this block has no circuit")
            return
        if not isinstance(self.circuit, RxFfeCircuit):
            raise ValueError(f"{self.name}: circuit is an RxFfeCircuit, a topology of the contract (an LcLineFfe, a BufferLineFfe or another), not "
                             f"{type(self.circuit).__name__}")
        if self.cell_bandwidth_hz is not None or np.any(np.asarray(self.cell_loss_db, dtype=float)):
            raise ValueError(f"{self.name}: a circuit's cells have their own bandwidth and loss: leave cell_bandwidth_hz and cell_loss_db out (with_circuit "
                             "keeps the stated ones in stated)")
        if self.summer_bandwidth_hz is None:
            raise ValueError(f"{self.name}: a circuit's summer settles: give summer_bandwidth_hz")
        self.stated = self.stated or StatedRxFfe()
        ask, has, on = self._asked_response(), self.circuit.response, self.circuit.loading
        moved = self.loading is not None and not math.isclose(self.loading.c_l_f, on.c_l_f, rel_tol=1e-9)
        own = not getattr(self.circuit, "derived", True)                              # given by its values: its pairs may be larger than the taps
        off = (["loading"] if moved else []) + _misses(has, ask, lossy=self.circuit.stage_laws() is None, roomy=own and self.tap_dac is None)
        if off and own:
            raise UnrealizableResponse(f"{self.name}: its {type(self.circuit).__name__} is given by its own values, so nothing derives it again, and it "
                                       f"does not give this block's {', '.join(off)}")
        if off:
            self.circuit = self._derived(self.circuit.with_response, ask, self.loading)
        try:
            self._line_firs = self.circuit.line_firs(self.timebase.samples_per_ui, self.timebase.ui_s)
        except ValueError as e:
            raise ValueError(f"{self.name}: {e}") from None
        laws = self.circuit.tap_laws(self.realized_taps())
        if self.circuit_compression and laws is not None and any(x is not None for x in laws):
            self._laws = laws
            self._plan_curved()
        st = self.stated
        if st.transfer_curve is not None:                                             # the system level's curve, where the circuit's law does not run
            if self.compresses and _same_curve(self.transfer_curve, st.transfer_curve):
                self.transfer_curve = None
            elif not self.compresses and self.transfer_curve is None:
                self.transfer_curve = st.transfer_curve
        bent = self.transfer_curve is not None and not self.transfer_curve.is_linear
        kind, notes = type(self.circuit).__name__, []
        for on, models, given, stated, name in (
                (self.circuit_noise, self.circuit.has_noise, self.summer_noise_v_per_rthz > 0, st.noise_v_per_rthz > 0, "summer_noise_v_per_rthz"),
                (self.circuit_compression, laws is not None, self.compresses and bent, st.transfer_curve is not None, "transfer_curve")):
            if on and models and given:
                notes.append((f"{self.name}: {name} is given beside a circuit ({kind}) that models it: both run, so it may be counted twice; drop one, or "
                              "switch the circuit's off", True))
            if on and not models and stated:
                notes.append((f"{self.name}: {name} is the stated one, not from the circuit: its topology ({kind}) models none", False))
        self._level_notes = tuple(notes)

    def _derived(self, make, *args, **kwargs):
        """``make(*args, **kwargs)``, a refusal naming the block and keeping its class."""
        try:
            return make(*args, **kwargs)
        except UnrealizableResponse as e:
            raise UnrealizableResponse(f"{self.name}: {e}") from None
        except ValueError as e:
            raise ValueError(f"{self.name}: {e}") from None

    def with_circuit(self, topology, **device) -> "AnalogFfe":
        """The same line and summer as a circuit of ``topology``, derived from this block's delays, its taps' range and its summer's pole on
        its ``loading``.

        A stated cell bandwidth is asked of the circuit as the least a cell may have, and moves with the stated loss, noise and curve to ``stated``:
        the circuit's own run in their place, and :meth:`figures` shows both.

        Parameters
        ----------
        topology : type
            A class meeting :class:`~linkelf.core.signal.analog.rx_ffe_contract.RxFfeCircuit`:
            :class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`,
            :class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`, or another.
        **device
            What the topology needs beside: its devices' figures and its supply (``topology.device_from_table`` reads them from a device
            table), its biases, a line of coils' ``z0_ohm`` and ``coil_q``, ``sections`` or ``stages`` a cell where no bandwidth is stated.

        Returns
        -------
        AnalogFfe

        Raises
        ------
        ValueError
            A block with a circuit already, with no ``loading`` or no ``summer_bandwidth_hz``, or a topology that is not a class of the contract.
        UnrealizableResponse
            No circuit of the topology gives the response on the loading (the topology's reason).

        Examples
        --------
        >>> from linkelf.core.signal.analog.rx_ffe_circuit import LcLineFfe
        >>> from linkelf.core.types import TimeBase
        >>> from linkelf.devices import load_device_table
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> ffe = AnalogFfe("rx_ffe", tb, taps=(-0.1, 1.0, -0.25), cell_bandwidth_hz=40e9, summer_bandwidth_hz=50e9,
        ...                 summer_noise_v_per_rthz=2e-9, loading=RxFfeLoading(10e-15))
        >>> dev = LcLineFfe.device_from_table(load_device_table("example_finfet"))
        >>> c = ffe.with_circuit(LcLineFfe, coil_q=15, coil_q_f_hz=26.6e9, **dev)
        >>> c.equalizer_level, c.circuit.sections, round(c.figures()["noise_rms_v"].value * 1e3, 2), c.stated.noise_v_per_rthz
        ('circuit', 3, 1.31, 2e-09)
        """
        if self.circuit is not None:
            raise ValueError(f"{self.name}: it has a circuit already; with_circuit attaches one to an FFE of its system level")
        if self.loading is None or self.summer_bandwidth_hz is None:
            raise ValueError(f"{self.name}: a circuit is derived from the summer's settling and the node's loading, which sets its impedance level, and "
                             "so its noise and power: give summer_bandwidth_hz and loading=RxFfeLoading(c_l_f=...)")
        if not (isinstance(topology, type) and issubclass(topology, RxFfeCircuit)):
            raise ValueError(f"{self.name}: a topology is a class of the contract (RxFfeCircuit), not {topology!r}")
        circuit = self._derived(topology.from_response, self._asked_response(), self.loading, **device)
        bent = self.transfer_curve is not None and not self.transfer_curve.is_linear
        return dataclasses.replace(self, circuit=circuit, cell_bandwidth_hz=None, cell_loss_db=0.0, summer_noise_v_per_rthz=0.0, transfer_curve=None,
                                   stated=StatedRxFfe(self.cell_bandwidth_hz, self.cell_loss_db, float(self.summer_noise_v_per_rthz),
                                                      self.transfer_curve if bent else None))

    @property
    def compresses(self) -> bool:
        """Whether its circuit's pairs' laws run (``circuit_compression`` on)."""
        return self._laws is not None

    @property
    def noise_in_run_v_per_rthz(self) -> np.ndarray:
        """The density a run draws at the summer's output ahead of its pole, V/sqrt(Hz), from 0 to the grid's half rate: ``summer_noise_v_per_rthz``
        with its circuit's (the line's and the summer's, at the taps applied), or with the stated one where the circuit's is off."""
        own = float(self.summer_noise_v_per_rthz) ** 2 * np.ones(_SUMMER_NOISE_POINTS)
        if self.circuit is not None:
            if not (self.circuit_noise and self.circuit.has_noise):
                own = own + (self.stated.noise_v_per_rthz if self.stated else 0.0) ** 2
            else:
                f = np.linspace(0.0, 0.5 / self.timebase.dt_s, _SUMMER_NOISE_POINTS)
                own = own + sum(self.circuit.noise_v2_per_hz(f, self.realized_taps()).values())
        return np.sqrt(own)

    def figures(self) -> RxFfeFigures:
        """Its circuit's figures, each given or derived, beside the stated ones it took over: the circuit's values, its cells' bandwidth and gain,
        its noise at the output (its parts and their sum, V RMS), its power by part at the taps applied, and the input at which its largest
        tap's share of the output is 1 dB down, held there: through the line to that tap, its stages' laws and losses with it, and its pair.

        Raises
        ------
        ValueError
            A block with no circuit, or bypassed.
        """
        if self.circuit is None:
            raise ValueError(f"{self.name}: figures() reads a circuit's figures; attach one first (with_circuit)")
        if self.bypass:
            raise ValueError(f"{self.name}: bypassed, no circuit runs, so it has no figures")
        c, taps = self.circuit, self.realized_taps()
        given, has = set(c.given()), c.response
        out = [Figure(n, v, u, "given" if n in given else "derived") for n, v, u in c.values()]
        out.append(Figure("cell_bandwidth_hz", float(has.cell_bandwidth_hz), "Hz", "derived"))
        out += [Figure(f"cell{k + 1}_gain", float(g), "V/V", "derived") for k, g in enumerate(has.cell_gain)]
        if c.has_noise:
            f = np.linspace(0.0, 0.5 / self.timebase.dt_s, _SUMMER_NOISE_POINTS)
            pole = summer_noise_psd(f, 1.0, self.summer_bandwidth_hz, fs_hz=1.0 / self.timebase.dt_s)
            v2 = {k: float(np.trapezoid(x * pole, f)) for k, x in c.noise_v2_per_hz(f, taps).items()}
            out += [Figure(f"{k}_noise_rms_v", math.sqrt(v), "V", "derived") for k, v in v2.items()]
            out.append(Figure("noise_rms_v", math.sqrt(sum(v2.values())), "V", "derived"))
        try:
            power = c.power_w(taps)
        except NotImplementedError:                                                          # a topology that models none
            power = {}
        out += [Figure(f"{k}_power_w", float(v), "W", "derived") for k, v in power.items()]
        laws = c.tap_laws(taps)
        if laws is not None:
            at = int(np.argmax(np.abs(taps)))
            if laws[at] is not None:
                from linkelf.blocks.analog_dfe import _one_db_input

                out.append(Figure("input_1db_v", _one_db_input(lambda x: abs(laws[at](self._held_at(at, x)))), "V", "derived"))
        st = self.stated or StatedRxFfe()
        stated = [] if st.cell_bandwidth_hz is None else [Figure("cell_bandwidth_hz", float(np.min(st.cell_bandwidth_hz)), "Hz", "stated")]
        if np.any(np.asarray(st.cell_loss_db, dtype=float)):
            stated.append(Figure("cell_loss_db", float(np.max(st.cell_loss_db)), "dB", "stated"))
        if st.noise_v_per_rthz:
            stated.append(Figure("noise_v_per_rthz", float(st.noise_v_per_rthz), "V/rtHz", "stated"))
        if st.transfer_curve is not None:
            from linkelf.blocks.analog_dfe import _one_db_input

            try:
                stated.append(Figure("curve_input_1db_v", _one_db_input(st.transfer_curve.output), "V", "stated"))
            except ValueError:                                                                # a curve that never falls 1 dB
                pass
        return RxFfeFigures(out, stated)

    def _held_at(self, tap: int, x):
        """An input held at ``x``, V, as it reaches ``tap``'s pair: through a line's stages' laws, or its loss."""
        stages = self.circuit.stage_laws()
        if stages is None:
            return float(np.sum(self._line_firs[tap])) * x
        if not tap:
            return x
        for law, _, feeds in stages:
            x = law(x)
            if feeds == tap:
                break
        return x

    # the equalizer contract
    def realized_taps(self, taps=None) -> np.ndarray:
        """The taps the line applies for ``taps`` (None: its own): through its tap DAC, else as asked, to the bit.

        Parameters
        ----------
        taps : array_like, optional

        Returns
        -------
        numpy.ndarray
        """
        asked = np.asarray(self.taps if taps is None else taps, dtype=float)
        return asked if self.tap_dac is None else tap_dac_realize(self.tap_dac, asked).taps

    def tap_report(self) -> RealizedTaps:
        """The taps asked for and applied: the tap DAC's codes and which requests saturated; with no DAC, the taps as asked, no codes
        (None) and nothing saturated.

        Returns
        -------
        RealizedTaps
        """
        if self.tap_dac is not None:
            return tap_dac_realize(self.tap_dac, self.taps)
        return RealizedTaps(self.taps.copy(), None, self.taps.copy(), np.zeros(self.taps.size, dtype=bool))

    @property
    def line_is_ideal(self) -> bool:
        """Whether the delay line is the ideal one: UI-spaced, no pole, no loss and no delay error in any cell, no summer pole."""
        line = self._line
        return (self.circuit is None and line.spacing_ui == 1.0 and line.sparse and all(g == 1.0 for g in line.cell_gain)
                and all(d == 1.0 for d in line.cell_delay_ui))

    @property
    def equalizer_level(self) -> str:
        """``"off"`` bypassed; ``"ideal"`` with the ideal line, no tap DAC, no summer noise and no curve that is not linear; else
        ``"system"``; ``"circuit"`` with one."""
        if self.bypass:
            return "off"
        if self.circuit is not None:
            return "circuit"
        curved = self.transfer_curve is not None and not self.transfer_curve.is_linear
        plain = self.tap_dac is None and not self.summer_noise_v_per_rthz and not curved
        return "ideal" if self.line_is_ideal and plain else "system"

    def tap_basis(self, pulse=None):
        """What each tap does at the decision, for a solve (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`): row i
        the solve's pulse through tap i's path, read UI-spaced at the sampler's phase; the decided symbol the one the cursor tap's
        path puts nearest the sampler's instant (:func:`~linkelf.core.signal.ams.analog_ffe.decision_delay_ui`); the line's input
        noise through each path (:func:`~linkelf.core.signal.ams.analog_ffe.noise_paths`). The summer's noise is not in it: a stated one
        does not depend on the taps, so it does not move a solve; a circuit's does, and the solve is without it. None for the ideal line (and bypassed): the ideal basis.

        Parameters
        ----------
        pulse : SolvePulse
            The pulse at the sampler's input with this block taken out
            (:meth:`~linkelf.engines.adapters.EqualizerAdaptation.solve_pulse`); needed unless the line is ideal.

        Returns
        -------
        FfeBasis or None

        Raises
        ------
        ValueError
            No pulse, or a pulse on another grid than the block's.
        """
        if self.bypass or self.line_is_ideal:
            return None
        m = self.timebase.samples_per_ui
        if pulse is None:
            raise ValueError(f"{self.name}: its basis puts the solve's pulse through each tap's path: give it (SolvePulse)")
        if int(pulse.samples_per_ui) != m:
            raise ValueError(f"{self.name}: the solve's pulse has {pulse.samples_per_ui} samples per UI, the block {m}")
        n_g = int(pulse.n_p) + -(-max(p.size for p in self._paths) // m) + 2
        rows = np.array([pulse_at_phase(np.convolve(np.asarray(pulse.pulse_v, dtype=float), p), m, pulse.phase_samples, n_g,
                                        pulse.d_p, interp=pulse.interp) for p in self._paths])
        return FfeBasis(rows, int(pulse.d_p) + decision_delay_ui(self._line, int(self.cursor)), noise_paths(self._paths, m))

    def waveform_taps(self) -> np.ndarray:
        """The line as one FIR on the waveform's grid, for the realized taps: what both engines run.

        Returns
        -------
        numpy.ndarray
        """
        return self._fir

    # the views
    def quiet(self) -> "AnalogFfe":
        """The same line with no summer noise; the same response and curve."""
        if not self._noise:
            return self
        if self.circuit is None:
            return dataclasses.replace(self, summer_noise_v_per_rthz=0.0)
        return dataclasses.replace(self, summer_noise_v_per_rthz=0.0, circuit_noise=False, stated=(self.stated or StatedRxFfe())._replace(noise_v_per_rthz=0.0))

    def stages(self) -> tuple:
        noise = (Source("noise", declares=self._noise),) if self._noise else ()      # drawn by its own code, at the summer's output
        if self.compresses:                                                           # each tap's pair on its own tap, run by the one forward
            taps = self.realized_taps()
            main = int(np.argmax(np.abs(taps)))
            return (TransferCurve(f"tap {main}'s pair", self.forward, curve=self._laws[main], takes="the tap's signal at its gates, V",
                                  gives="its share of the summer's output, V"), Filter("delay_line", h=self._h), *noise, self.curve_stage())
        return (Filter("delay_line", self.forward, h=self._h), *noise, self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        note = ("the taps M samples apart: periodic in the sample rate" if self._line.sparse else
                "the delay line on the sample grid: its poles by the bilinear transform, a fraction of a sample by cubic interpolation")
        return LinearView(f_hz=f_hz, h=_dtft(self._fir, f_hz, self.timebase.dt_s), noise=self._noise, note=note)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        if self.compresses:
            state = self._curved_state()
        else:
            state = np.zeros(max(self._fir.size - 1, 0)) if self._plan is None else overlap_save_init(self._plan)
        if not self._noise:                                       # no noise: the filter's state alone, and nothing drawn (to the bit)
            return state
        return {"filter": state, "noise": noise_source_stream(self._noise[0], 1.0 / timebase.dt_s, rng, n_fft=_SUMMER_NOISE_FFT)}

    def _plan_curved(self) -> None:
        """What a run whose pairs compress filters with: the line's stages, or each tap's FIR, and the summer's pole."""
        fs = 1.0 / self.timebase.dt_s
        self._summer_sos = pole_sos(self.summer_bandwidth_hz, fs)
        stages = self.circuit.stage_laws()
        if stages is None:
            self._stages = None
            self._tap_plans = [None if law is None else overlap_save_plan(fir) for law, fir in zip(self._laws, self._line_firs)]
        else:
            self._stages = [(law, pole_sos(1.0 / (2.0 * math.pi * tau), fs), tap) for law, tau, tap in stages]

    def _curved_state(self) -> tuple:
        """The states of a run whose pairs compress: the line's (each stage's filter, or each tap's), then the summer's filter."""
        if self._stages is None:
            return tuple(None if p is None else overlap_save_init(p) for p in self._tap_plans), None
        return (None,) * len(self._stages), None

    def _curved_run(self, x: np.ndarray, state: tuple) -> tuple:
        """One chunk through the line, each tap's pair's law on its own tap, their sum and the summer's pole."""
        line, summer = state
        kept, total = [], np.zeros(x.size)
        if self._stages is None:
            for law, plan, st in zip(self._laws, self._tap_plans, line):
                if law is not None:
                    u, st = overlap_save_chunk(x, plan, st)
                    total += law(u)
                kept.append(st)
        else:
            if self._laws[0] is not None:
                total += self._laws[0](x)
            u = x
            for (law, sos, tap), st in zip(self._stages, line):
                r = sos_chunk(sos, law(u), st)
                u = r.y
                kept.append(r.state)
                if tap is not None and self._laws[tap] is not None:
                    total += self._laws[tap](u)
        r = sos_chunk(self._summer_sos, total, summer)
        return r.y, (tuple(kept), r.state)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """The weighted taps summed through the summer, then the summer's noise; its curve, after, is the block's. With a circuit whose pairs
        compress, each tap's law on its own signal before the sum."""
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk")
        noisy = isinstance(state, dict)
        filt = state["filter"] if noisy else state
        if self.compresses:
            y, filt = self._curved_run(np.asarray(chunk.values, dtype=float), filt)
        elif self._plan is None:
            y, filt = lfilter(self._fir, [1.0], chunk.values, zi=filt)
        else:
            y, filt = overlap_save_chunk(chunk.values, self._plan, filt)
        if not noisy:
            return ProcessResult(out=Chunk(values=y, start=chunk.start, timebase=chunk.timebase, kind="waveform", unit=chunk.unit),
                                 state=filt, consumed=chunk.n)
        st = dict(state, filter=filt)
        st["noise"], v = noise_read(st["noise"], np.size(y))
        return ProcessResult(out=Chunk(values=y + v, start=chunk.start, timebase=chunk.timebase, kind="waveform", unit=chunk.unit),
                             state=st, consumed=chunk.n)


@dataclass
class MlseDetector(Block):
    """Maximum-likelihood sequence detector (Viterbi, :mod:`linkelf.core.signal.dsp.viterbi`) on the Rx FFE output
    for the target ``1 + taps[0] D + ...`` (the MLSD reference receiver's: ``1 + b1 D``), in place of the DFE.

    ``levels_v``: the levels at its input (``h0 * pam_levels(n)``); ``depth``: decision delay in UI.
    Output: its input (``"samples"``); observable ``"symbols"``: the decisions, which lag the input by
    ``depth`` UI and start at ``out.start`` (the engine aligns them with the transmitted symbols). The
    last ``depth`` UIs of a run stay undecided.

    A :class:`~linkelf.blocks.clock.base.ClockRecovery` may observe it: the time-domain engine hands the loop each decision with its own
    input, at the UI the decision is made, and the input less the target's post-cursors times the decisions before it
    (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`), so its detector reads the target's error as it reads a DFE's slicer
    input; the loop's ``decision_delay_ui`` is ``depth`` plus the Rx FFE's cursor. While a loop with a training schedule trains
    (:class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``train_ui``), the transmitted symbols stand for its decisions there, in the target's error
    too; its own decisions are unchanged. The statistical walk reads it as the MLSD
    reference receiver of IEEE P802.3dj D3.3 178A.1.10 (a draft): COM_DFE with its one tap as a DFE's, and the modification of
    Equation (178A-49) for its error events, in the ``"physical"`` noise definitions
    (:func:`~linkelf.engines.statistical.walk.walk`); ``depth`` is not in that figure.
    """

    name: str
    levels_v: np.ndarray
    timebase: TimeBase
    taps: tuple = (0.5,)
    depth: int = 64
    noise: tuple = ()
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("taps", "taps"), Knob("levels_v", "value", "V"))
    observables = frozenset({"symbols"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"

    def __post_init__(self):
        self._refuse_noise()

    def no_through(self) -> str:
        return "it makes the decisions"

    def stages(self) -> tuple:
        return (Decision("detect", self.forward, acts="slice"),)

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise,
                          note="sequence detection is not a frequency response: the statistical engine models "
                               "it by its error events (178A MLSE)")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return _named(self.name, viterbi_new, self.levels_v, np.asarray(self.taps, dtype=float), depth=self.depth)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        r = viterbi_chunk(state, chunk.values)
        return ProcessResult(out=chunk, state=r.state, consumed=chunk.n, observables={"symbols": r.symbols})


def wired_decision_delay(link, sampler: str, observe: str) -> int:
    """How many UI the decisions a clock recovery observes reach it after their samples, as the wiring gives it: the
    cursors of the Rx FFEs (:class:`SymbolFFE`; a bypassed one passes its input and delays nothing) on ``link``'s through path after the
    block ``sampler`` and before the block ``observe``, plus ``observe``'s ``depth`` when it is a sequence detector
    (:class:`MlseDetector`). Every engine takes a :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``decision_delay_ui`` from here when it is None, and refuses
    a given value that is not this one (:func:`decision_delay_refusal`).

    Examples
    --------
    >>> from linkelf.blocks.link import Link
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> lv = np.array([-1.0, -1 / 3, 1 / 3, 1.0])
    >>> link = Link.chain(Sampler("smp", tb, phase_samples=4), SymbolFFE("ffe", [0.1, 1.0, -0.2], tb, cursor=1),
    ...                   MlseDetector("det", lv, tb, depth=32))
    >>> wired_decision_delay(link, "smp", "det")
    33
    """
    through = list(link.through)
    between = through[through.index(sampler) + 1: through.index(observe)]
    delay = sum(int(link.blocks[n].cursor) for n in between if isinstance(link.blocks[n], SymbolFFE) and not link.blocks[n].bypass)
    if isinstance(link.blocks[observe], MlseDetector):
        delay += int(link.blocks[observe].depth)
    return int(delay)


def decision_delay_refusal(cdr, link, sampler: str, observe: str) -> str:
    """Why an engine refuses a clock recovery's declared ``decision_delay_ui``: "" when it is None or the wiring's
    (:func:`wired_decision_delay`), else what the decisions' delay is and the value to give. Each engine raises it as its own error
    (a time-domain run a :class:`~linkelf.blocks.link.LinkError`, a walk a ``ValueError``).

    Examples
    --------
    >>> from linkelf.blocks.link import Link
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(Sampler("smp", tb, phase_samples=4), SymbolFFE("ffe", [0.1, 1.0], tb, cursor=1),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> from linkelf.blocks.clock import DigitalCdr
    >>> decision_delay_refusal(DigitalCdr("cdr", tb, kp=0.01), link, "smp", "dfe")
    ''
    >>> decision_delay_refusal(DigitalCdr("cdr", tb, kp=0.01, decision_delay_ui=0), link, "smp", "dfe")
    'the Rx FFE delays decisions by 1 UI; give the CDR decision_delay_ui=1'
    """
    if cdr.decision_delay_ui is None:
        return ""
    total = wired_decision_delay(link, sampler, observe)
    if int(cdr.decision_delay_ui) == total:
        return ""
    det = link.blocks[observe]
    if isinstance(det, MlseDetector):                      # its decisions come depth UI after their inputs
        delay = total - int(det.depth)
        ffe = f", and the Rx FFE delays decisions by {delay} UI" if delay else ""
        return (f"the CDR observes the sequence detector {observe!r}, which decides {int(det.depth)} UI after its input{ffe}: the loop "
                f"sees each decision {total} UI after its sample; give the CDR decision_delay_ui={total}")
    if total:
        return f"the Rx FFE delays decisions by {total} UI; give the CDR decision_delay_ui={total}"
    return f"no Rx FFE between the sampler and {observe!r} delays its decisions; give the CDR decision_delay_ui=0"


@dataclass
class DecisionFeedback(TapEqualizer, Block):
    """Slicer with a DFE (no taps: a plain slicer), decision-directed unless told otherwise.

    ``levels_v``: slicer levels (``h0 * pam_levels(n)``); ``taps``: feedback relative to the cursor,
    b[j] = h[j + 1] / h[0]. Output: the slicer input (``"samples"``); observable ``"symbols"``: the
    decisions, for UIs ``out.start`` on.

    ``taps_input=True``: the taps come from a Live :class:`~linkelf.engines.adapters.EqualizerAdaptation`, as
    :class:`SymbolFFE`'s: ``taps`` are the first taps, and ``observables["input"]`` is the input of the
    UIs emitted.

    ``feedback="known"``: data-aided, the genie-aided baseline. The feedback is the transmitted
    symbols, so errors do not propagate: this is the statistical engine's assumption, and error propagation and
    bursts are studied by comparing a run against the default, ``"decisions"``. Only the feedback is known: the slicer
    still decides, and the decisions are what the engine counts and the loops read. The engine gives the block
    each chunk's symbols as ``SettingUpdate("known", symbols, apply_at_symbol=first_symbol)``.
    ``known_delay_ui``: the transmitted symbol of slicer UI k is symbol k - this, and UIs before the first
    symbol feed back nothing; default (the engine sets it): the delay of its decisions as the wiring gives it, the cursors of the Rx
    FFEs before this block that are not bypassed (a bypassed one passes its input and delays nothing, the rule a
    :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``decision_delay_ui`` follows). A run warns when the symbols it fed back are not those its decisions are
    paired with, where a sampler's phase past the link's own delay makes the decisions lead their symbols (a delay below 0, which this
    cannot be), and when the lane's transmitter precodes the symbols, so that the slicer decides other symbols than those it is fed.
    ``observables["fed"]`` is what it fed back, symbols, -1 for nothing. This is also the feedback tap of the reference
    equalizer of P802.3dj D3.3 180.9.6.3, fed the test pattern's symbols, so its decisions are always correct: with levels
    ``g * pam_levels(4)`` and ``taps = (b / g,)`` it subtracts ``b`` times the previous symbol's level, the core's
    correct-decision feedback (:func:`~linkelf.core.analysis.optical.tdecq.equalized_waveform`).

    ``train_ui``: a training schedule. Until this symbol index the feedback is the transmitted symbols, as with
    ``feedback="known"`` and at the same ``known_delay_ui``, and from it the decisions, the feedback's history carried across the
    switch; ``observables["fed"]`` is the symbols, then the decisions. None, the default: no schedule; with ``feedback="known"`` it
    changes nothing. It is the pair of a :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``train_ui``: given the same index, the loop's Mueller-Muller
    detector reads while it trains the slicer input of correct decisions, the curve its model takes, where the decisions a closed eye
    makes wrong would change it. Refused, as the loop's, on a lane whose transmitter precodes. The statistical engine reads the
    steady state and no schedule.

    ``floating_banks``: as :class:`SymbolFFE`'s, ``start`` an index into ``taps``, so a bank at ``start`` covers
    post-cursors ``start + 1`` on. ``n_fixed`` is N_b, the fixed taps.

    ``thresholds_v``: the slicer's thresholds, a setting of the receive DSP, each between its two levels
    (:func:`~linkelf.core.signal.dsp.detection.check_thresholds`). None, the default: midway between ``levels_v``, today's
    numbers to the last bit. Set by hand, searched by an optimizer, or moved off the midpoints where the noise differs from level
    to level (:func:`~linkelf.core.signal.dsp.detection.balanced_thresholds`). The statistical engine reads them too.

    The slicer's comparators (:mod:`linkelf.core.signal.ams.sampler`): an analog slicer is a comparator per
    threshold in each of ``slicer_interleave`` interleaved groups (UI k to group k mod ``slicer_interleave``), each with its own
    input-referred offset, which shifts its threshold. ``slicer_offsets_v`` gives them, a row per group and a column per threshold
    (a measured die); or ``slicer_offset_rms_v`` draws them per run from the run's seed, Gaussian of that RMS before
    calibration, and ``slicer_trim_lsb_v`` trims each draw to the nearest step of an offset DAC of that LSB, leaving the
    calibration residual (:func:`~linkelf.core.noise.streams.slicer_offset_draw`). ``min_overdrive_v``: a comparator whose input
    is within this of its shifted threshold resolves at random, a fair coin per UI from its own seeded stream. The decision is the
    count of comparators that read high. Defaults (no offset, no overdrive): the slicer above to the last bit. A block with any of
    them is a time-domain block: the statistical engine refuses it (it has no linear view) until the walk takes offsets per
    group. Not with ``taps_input``.

    The equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`): the decision feedback (role ``"dfe"``) with
    the ideal hardware's answers, its taps applied as asked and the ideal basis (each tap cancels its own post-cursor). ``bypass``
    is its plain slicer: a slicer has no through, so a DFE switched off keeps deciding with no taps (``taps``, ``floating_banks`` and
    ``n_fixed`` cleared, ``bypass`` reading False, ``equalizer_level`` ``"off"``), the block every engine already reads as a slicer.

    A step in the levels: from slicer UI ``levels_step_ui`` on, the levels are ``levels_after_v``
    (rising, as many as ``levels_v``), as a receiver's level tracking follows a received power that a test's attenuator steps at that
    UI (:class:`~linkelf.blocks.OpticalAttenuator`'s ``step_ui``); before it, ``levels_v``. The thresholds are ``thresholds_v`` either
    side (each between its two levels in both sets), or with None the midpoints of each set. The feedback already given keeps the
    levels it was given at, as the post-cursors of symbols received before the step keep their amplitude. The switch is at the slicer's
    UI index, the run's own count: the few UIs the signal takes from the attenuator to the slicer are not counted. A block with a step
    is a time-domain block (stage ``"slice_levels_step"``): the statistical engine and :func:`~linkelf.system.lower.lower` refuse it, as
    a stepped attenuator, since one set of levels would misstate the run either side of the step. None, the default: no step, the
    block as before, to the bit. Not with ``taps_input``.
    """

    name: str
    levels_v: np.ndarray
    timebase: TimeBase
    taps: tuple = ()
    taps_input: bool = False
    feedback: str = "decisions"
    known_delay_ui: int | None = None
    floating_banks: tuple = ()
    n_fixed: int | None = None
    noise: tuple = ()
    thresholds_v: tuple | None = None
    train_ui: int | None = None
    slicer_offsets_v: tuple | None = field(default=None, kw_only=True)
    slicer_interleave: int | None = field(default=None, kw_only=True)
    slicer_offset_rms_v: float = field(default=0.0, kw_only=True)
    slicer_trim_lsb_v: float | None = field(default=None, kw_only=True)
    min_overdrive_v: float = field(default=0.0, kw_only=True)
    levels_step_ui: int | None = field(default=None, kw_only=True)
    levels_after_v: tuple | None = field(default=None, kw_only=True)
    equalizer_role = "dfe"
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("taps", "taps"), Knob("floating_banks", "index"), Knob("levels_v", "value", "V"), Knob("thresholds_v", "value", "V"))
    observables = frozenset({"symbols", "input", "fed"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    tap_mask: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
        self._refuse_noise()
        if self.bypass:                      # off: its plain slicer, a slicer having no through
            self.taps, self.floating_banks, self.n_fixed, self.bypass = (), (), None, False
        if self.feedback not in ("decisions", "known"):
            raise ValueError(f"{self.name}: feedback must be 'decisions' or 'known'")
        if self.train_ui is not None and not (isinstance(self.train_ui, (int, np.integer)) and self.train_ui >= 0):
            raise ValueError(f"{self.name}: train_ui is a symbol index, 0 or more, not {self.train_ui!r} (None: no training)")
        if self.known_delay_ui is not None and self.known_delay_ui < 0:
            raise ValueError(f"{self.name}: known_delay_ui must not be negative, not {self.known_delay_ui}: slicer UI k decides the "
                             "transmitted symbol k - known_delay_ui, which a run gives with that UI or before it (None, the default: the "
                             "engine sets it to the cursors of the Rx FFEs before this block that are not bypassed)")
        self.floating_banks, self.tap_mask = check_banks(self.taps, self.floating_banks, self.n_fixed, what=self.name)
        if self.thresholds_v is not None:
            self.thresholds_v = tuple(float(t) for t in _named(self.name, check_thresholds, self.thresholds_v, self.levels_v))
        self._check_comparators()
        self._check_levels_step()

    def _check_levels_step(self):
        """A step in the levels: ``levels_step_ui`` and ``levels_after_v`` together, the UI a whole number of 0 or more,
        the levels after it rising and as many as ``levels_v``, the thresholds between them; a time-domain block then."""
        if self.levels_step_ui is None:
            if self.levels_after_v is not None:
                raise ValueError(f"{self.name}: levels_after_v needs the slicer UI of its step, levels_step_ui")
            return
        if isinstance(self.levels_step_ui, bool) or not isinstance(self.levels_step_ui, (int, np.integer)) or int(self.levels_step_ui) < 0:
            raise ValueError(f"{self.name}: levels_step_ui is a slicer UI, a whole number of 0 or more, not {self.levels_step_ui!r}")
        if self.levels_after_v is None:
            raise ValueError(f"{self.name}: a step in the levels at UI {int(self.levels_step_ui)} needs the levels after it, levels_after_v")
        if self.taps_input:
            raise ValueError(f"{self.name}: a step in the levels is not built with taps_input")
        after = np.asarray(self.levels_after_v, dtype=float).ravel()
        if after.size != np.size(self.levels_v):
            raise ValueError(f"{self.name}: levels_after_v has {after.size} levels, levels_v {np.size(self.levels_v)}")
        _named(self.name, dfe_new, (), after)                     # rising, as the slicer's levels are
        if self.thresholds_v is not None:
            _named(self.name, check_thresholds, self.thresholds_v, after)
        self.levels_step_ui, self.levels_after_v = int(self.levels_step_ui), tuple(float(v) for v in after)
        self.views = frozenset({"process"})                       # no one set of levels describes the run

    @property
    def levels_step(self) -> bool:
        """Whether its levels step during the run (``levels_step_ui`` given)."""
        return self.levels_step_ui is not None

    def _levels_from(self, first_ui: int) -> np.ndarray:
        """The levels of slicer UIs from ``first_ui`` on, in a stretch that does not cross the step: ``levels_after_v`` from the
        step on, else ``levels_v``."""
        if self.levels_step and int(first_ui) >= int(self.levels_step_ui):
            return np.asarray(self.levels_after_v, dtype=float)
        return np.asarray(self.levels_v, dtype=float)

    def _levels_switched(self, state):
        """The process state with the levels after the step: the slicer's state's levels and thresholds where it holds
        them (the feedback's history keeps the levels it was given at); a state that holds no levels (the analog DFE's summer, which
        reads :meth:`_levels_from`) unchanged. Switching twice is switching once."""
        lv = np.asarray(self.levels_after_v, dtype=float)
        th = None if self.thresholds_v is None else np.asarray(self.thresholds_v, dtype=float)
        if isinstance(state, Dfe):
            return state._replace(levels_v=lv, thresholds_v=th)
        if isinstance(state, dict) and isinstance(state.get("dfe"), Dfe):
            return {**state, "dfe": state["dfe"]._replace(levels_v=lv, thresholds_v=th)}
        return state

    @property
    def comparators(self) -> bool:
        """Whether its comparators carry offsets or a minimum overdrive: a time-domain slicer."""
        return self.slicer_offsets_v is not None or self.slicer_offset_rms_v > 0.0 or self.min_overdrive_v > 0.0

    def _check_comparators(self):
        n_t = int(np.size(self.levels_v)) - 1
        if self.slicer_offsets_v is not None:
            if self.slicer_offset_rms_v > 0.0 or self.slicer_trim_lsb_v is not None:
                raise ValueError(f"{self.name}: give the slicer's offsets (slicer_offsets_v) or draw them (slicer_offset_rms_v, "
                                 "slicer_trim_lsb_v), not both")
            o = _named(self.name, slicer_offsets, self.slicer_offsets_v, n_t).offsets_v
            if self.slicer_interleave is not None and int(self.slicer_interleave) != o.shape[0]:
                raise ValueError(f"{self.name}: slicer_offsets_v has {o.shape[0]} groups, slicer_interleave says {self.slicer_interleave}")
            self.slicer_offsets_v = tuple(tuple(float(v) for v in row) for row in o)
        if self.slicer_interleave is not None and not (isinstance(self.slicer_interleave, (int, np.integer)) and self.slicer_interleave >= 1):
            raise ValueError(f"{self.name}: slicer_interleave is a count of slicer groups, 1 or more, not {self.slicer_interleave!r}")
        if not (np.isfinite(self.slicer_offset_rms_v) and self.slicer_offset_rms_v >= 0.0):
            raise ValueError(f"{self.name}: slicer_offset_rms_v must be 0 or more, not {self.slicer_offset_rms_v!r}")
        if self.slicer_trim_lsb_v is not None and not (self.slicer_offset_rms_v > 0.0 and self.slicer_trim_lsb_v > 0.0):
            raise ValueError(f"{self.name}: slicer_trim_lsb_v is the step that trims drawn offsets: above 0, with slicer_offset_rms_v above 0")
        if not (np.isfinite(self.min_overdrive_v) and self.min_overdrive_v >= 0.0):
            raise ValueError(f"{self.name}: min_overdrive_v must be 0 or more, not {self.min_overdrive_v!r}")
        if self.comparators:
            if self.taps_input:
                raise ValueError(f"{self.name}: the slicer's comparators (offsets, overdrive) are not built with taps_input")
            self.views = frozenset({"process"})

    def _comparators_state(self, rng):
        """The comparators of a run: their offsets, given or drawn from ``rng``, and the coins of a minimum overdrive."""
        n_t = int(np.size(self.levels_v)) - 1
        if self.slicer_offsets_v is not None:
            o = self.slicer_offsets_v
        else:
            o = slicer_offset_draw(self.slicer_interleave or 1, n_t, self.slicer_offset_rms_v, rng, trim_lsb_v=self.slicer_trim_lsb_v)
        coins = iid_noise_new([0.0, 1.0], [0.5, 0.5], rng) if self.min_overdrive_v > 0.0 else None
        return {"offsets": slicer_offsets(o, n_t, min_overdrive_v=self.min_overdrive_v), "coins": coins}

    def _decide(self, st, dfe, x, first, known=None, taps=None) -> DfeChunk:
        """One stretch of the slicer and its feedback: :func:`~linkelf.core.signal.dsp.detection.dfe_chunk`, or with the
        comparators' offsets :func:`~linkelf.core.signal.ams.sampler.offset_dfe_chunk` (its coins read from ``st``)."""
        if not self.comparators:
            return dfe_chunk(dfe, x, known_symbols=known, taps_ui=taps)
        coins = None
        if st["coins"] is not None:
            n_t = int(np.size(self.levels_v)) - 1
            st["coins"], coins = noise_read(st["coins"], int(np.size(x)) * n_t)
        return offset_dfe_chunk(dfe, x, first, st["offsets"], coins=coins, known_symbols=known)

    def no_through(self) -> str:
        return "it makes the decisions"

    def with_settings(self, **values) -> "DecisionFeedback":
        """The same block with these knobs changed (:meth:`~linkelf.blocks.base.Block.with_settings`); ``bypass=True`` is its plain
        slicer, with no taps, the knobs given with it set first."""
        off = bool(values.pop("bypass", False))
        b = super().with_settings(**values)
        return dataclasses.replace(b, taps=(), floating_banks=(), n_fixed=None) if off else b

    @property
    def equalizer_level(self) -> str:
        """``"off"`` with no taps (a plain slicer, or bypassed), ``"ideal"`` otherwise."""
        return "ideal" if np.size(self.taps) else "off"

    def _slice_stage(self) -> Decision:
        """Its decision: ``"slice"``, or ``"slice_levels_step"`` where its levels step during the run, a stage only a
        time-domain run takes."""
        return Decision("slice_levels_step" if self.levels_step else "slice", self.forward, acts="slice")

    def stages(self) -> tuple:
        return (self._slice_stage(),)

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise,
                          note="decision feedback is not a frequency response: the statistical engine "
                               "cancels the post-cursors it covers in the peak-distortion PDF")

    @property
    def trains(self) -> bool:
        """Whether its feedback switches from the transmitted symbols to its decisions at ``train_ui``."""
        return self.train_ui is not None and self.feedback == "decisions"

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        dfe = _named(self.name, dfe_new, np.asarray(self.taps, dtype=float), self.levels_v, mask=self.tap_mask, thresholds_v=self.thresholds_v)
        if not self.taps_input and self.feedback == "decisions" and not self.trains and not self.comparators:
            return dfe
        st = {"dfe": dfe, "known": np.zeros(0, np.int64), "known_start": 0}
        if self.comparators:
            st.update(self._comparators_state(rng))
        return {**st, **_held_new(dfe.taps.size)} if self.taps_input else st

    def _known(self, st, settings, first, n):
        """The transmitted symbols of slicer UIs ``first`` on, -1 before the first symbol."""
        return _known_take(self.name, st, settings, first, n, int(self.known_delay_ui or 0))

    def _trained(self, st, settings, first, x, taps):
        """One chunk under a training schedule: the transmitted symbols fed back for slicer UIs before ``train_ui``, the decisions
        from it on (the feedback's history carried across the switch). Returns the chunk's result and what it fed back."""
        if first >= self.train_ui:                                 # training is over: what still comes is not read
            if st["known"].size:
                st["known"] = np.zeros(0, np.int64)
            r = self._decide(st, st["dfe"], x, first, taps=taps)
            return r, r.symbols
        n_t = min(int(self.train_ui) - int(first), np.size(x))
        known = self._known(st, settings, first, n_t)
        a = self._decide(st, st["dfe"], x[:n_t], first, known=known, taps=None if taps is None else taps[:, :n_t])
        if n_t == np.size(x):
            return a, known
        b = self._decide(st, a.state, x[n_t:], first + n_t, taps=None if taps is None else taps[:, n_t:])
        return DfeChunk(np.r_[a.slicer_in, b.slicer_in], np.r_[a.symbols, b.symbols], b.state), np.r_[known, b.symbols]

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if not self.levels_step:
            return self._forward(chunk, state, settings)
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        at = int(self.levels_step_ui) - int(chunk.start)              # the step's place in this chunk
        if at >= chunk.n:
            return self._forward(chunk, state, settings)
        if at <= 0:
            return self._forward(chunk, self._levels_switched(state), settings)
        head = self._forward(dataclasses.replace(chunk, values=chunk.values[:at]), state, settings)
        tail = self._forward(dataclasses.replace(chunk, values=chunk.values[at:], start=int(chunk.start) + at),
                             self._levels_switched(head.state), ())      # what the settings gave is held in the state already
        return _joined(head, tail)

    def _forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """One stretch of the slicer at one set of levels (the levels its state holds)."""
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        if self.taps_input or self.feedback == "known" or self.trains or self.comparators:
            st = dict(state)
            start, x, taps = _held_take(self.name, st, chunk, settings, self.tap_mask) if self.taps_input \
                else (chunk.start, chunk.values, None)
            if self.trains:
                r, known = self._trained(st, settings, start, np.asarray(x, dtype=float), taps)
            else:
                known = self._known(st, settings, start, np.size(x)) if self.feedback == "known" else None
                r = self._decide(st, st["dfe"], x, start, known=known, taps=taps)
            st["dfe"] = r.state
            observables = {"symbols": r.symbols}
            if self.taps_input:
                observables["input"] = x
            if known is not None:
                observables["fed"] = known
            out = Chunk(r.slicer_in, start, chunk.timebase, "samples", chunk.unit)
            return ProcessResult(out=out, state=st, consumed=chunk.n, observables=observables)
        r = dfe_chunk(state, chunk.values)
        out = Chunk(r.slicer_in, chunk.start, chunk.timebase, "samples", chunk.unit)
        return ProcessResult(out=out, state=r.state, consumed=chunk.n, observables={"symbols": r.symbols})


@dataclass
class RxPrecodingDecoder(Block):
    """The receive decoder of a precoded lane: (1+D) mod M on the decisions, after the block that decides (IEEE Std 802.3-2022
    135.5.7.2, Equations (135-3) and (135-4); P802.3dj D3.3 176.7.1.2; :func:`~linkelf.core.signal.dsp.precoding.decode`).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    n_levels : int, default 4
    enabled : bool, default False
        Whether it decodes (the lane's receive-input enable of 176.7.1.2). Off, its decisions are those of the block before it.

    Notes
    -----
    It goes right after a block that decides (a :class:`DecisionFeedback` or an :class:`MlseDetector`), last on the through path.
    The time-domain engine gives it that block's decisions each step, as ``SettingUpdate("decisions", symbols, first UI)``, and
    its own ``"symbols"`` are the decoded ones, which the engine counts against the symbols sent. Its output is its input, the
    decision block's. A loop (a clock recovery, an adaptation) reads the slicer's decisions, not these: name the slicer as what
    the loop observes.

    Its state is the last decision, 0 before the first. One decision error becomes two decoded ones, and a burst of decision
    errors that alternate in sign two, at its ends (:func:`~linkelf.core.signal.dsp.precoding.decoded_errors`). The statistical
    engine takes an enabled decoder as off, as it takes a precoder (:class:`~linkelf.blocks.tx_dsp.TxPrecoder`): its
    error ratios are the detector's, and it gives no decoded one.

    Examples
    --------
    >>> from linkelf.core.signal.dsp.precoding import precode
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
    >>> dec = RxPrecodingDecoder("dec", tb, enabled=True)
    >>> sent = np.array([1, 3, 2, 0, 3])
    >>> x = Chunk(np.zeros(5), 0, tb, "samples", "V")
    >>> r = dec.process(x, dec.init_state(tb, None), (SettingUpdate("decisions", precode(sent).symbols, 0),))
    >>> r.observables["symbols"].tolist()
    [1, 3, 2, 0, 3]
    """

    name: str
    timebase: TimeBase
    n_levels: int = 4
    enabled: bool = False
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"process"})
    KNOBS = (Knob("enabled", "flag"),)
    observables = frozenset({"symbols"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    #: the engine gives it the decisions of the block before it (``SettingUpdate("decisions", ...)``)
    takes_decisions = True

    def __post_init__(self):
        if isinstance(self.n_levels, bool) or int(self.n_levels) != self.n_levels or int(self.n_levels) < 2:
            raise ValueError(f"{self.name}: n_levels is an integer of 2 or more, not {self.n_levels!r}")
        if not isinstance(self.enabled, (bool, np.bool_)):
            raise ValueError(f"{self.name}: enabled is True or False, not {self.enabled!r}")
        self.n_levels, self.enabled = int(self.n_levels), bool(self.enabled)

    @property
    def precodes(self) -> bool:
        """Whether it decodes: enabled and not bypassed."""
        return self.enabled and not self.bypass

    def no_through(self) -> str:
        return "it passes on decisions, which a through would lose: leave it in and turn it off (enabled=False)"

    def stages(self) -> tuple:
        return (Stage("precoding decoder" if self.precodes else "precoding decoder, off", self.forward),)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None):
        return 0

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        given = [s for s in settings if s.name == "decisions"]
        if len(given) != 1:
            raise ValueError(f"{self.name}: a precoding decoder takes the decisions of the block before it, once per step "
                             f"(SettingUpdate('decisions', symbols, first_ui)); it got {len(given)}")
        d = np.asarray(given[0].value, dtype=np.int64)
        if not self.precodes:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables={"symbols": d})
        r = decode(d, n_levels=self.n_levels, state=state)
        return ProcessResult(out=chunk, state=r.state, consumed=chunk.n, observables={"symbols": r.symbols})


def __getattr__(name):
    """``ClockRecovery`` and ``DigitalCdr`` by their old address: they live in ``linkelf.blocks.clock``."""
    if name in ("ClockRecovery", "DigitalCdr"):
        from linkelf.blocks import clock

        return getattr(clock, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
