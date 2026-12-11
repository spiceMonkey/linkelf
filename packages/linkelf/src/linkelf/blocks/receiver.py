"""Receiver blocks after the analog front end: the sampler (fixed phase or a CDR's phase, clock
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

from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise import jitter as NS
from linkelf.core.signal.dsp.taps import check_banks, check_tap_mask, fir_sparse, fir_stream
from linkelf.core.signal.dsp.adapt import fir_varying
from linkelf.core.signal.ams.adc import adc_new, adc_quantize
from linkelf.core.signal.dsp.cdr import cdr_chunk, cdr_new, cdr_timing
from linkelf.core.signal.dsp.viterbi import viterbi_chunk, viterbi_new
from linkelf.core.noise.streams import jitter_new, noise_read
from linkelf.core.signal.dsp.detection import DfeChunk, check_thresholds, dfe_chunk, dfe_new
from linkelf.core.signal.dsp.precoding import decode
from linkelf.core.signal.ams.sampler import sampler_chunk, sampler_new
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Decision, Filter, Source, Stage

__all__ = ["Sampler", "AdcQuantizer", "SymbolFFE", "MlseDetector", "ClockRecovery", "DecisionFeedback", "RxPrecodingDecoder"]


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
    is clipped to +-``max_offset_ui`` (``observables["clipped"]`` counts the clipped UIs). The random and dual-Dirac jitter are the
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
    one leaves the others as they were.

    ``timing_input=True``: the sampling phase comes from a CDR (:class:`ClockRecovery`), routed by the
    engine in closed-loop mode as ``SettingUpdate("timing", phases, apply_at_symbol=first_ui)``; the
    sampler emits a UI only once it has that UI's phase, and adds its own clock jitter to it. Without a
    CDR (the default) the phase is fixed, the simple form of the loop.

    ``edge_samples=True``: a second sampling phase half a UI before each data sample, with the same
    timing (``phase_samples`` must be at least M / 2); ``observables["edges"]`` is ``(first_ui,
    values)``, the edge before data UI ``first_ui`` first, for a bang-bang phase detector.

    ``observables["timing"]``, when the phase moves at all: ``(first_ui, offsets)``, the offsets taken in
    this call, in UI.

    Warns
    -----
    JitterDoubleCountWarning
        When built with a dual-Dirac at the lumped level (``jitter_dd_ui`` not 0) and, in ``jitter_extra``, sources a dual-Dirac
        lumps (a duty-cycle distortion, a bounded jitter, periodic tones), naming the block, its A_DD and those sources: the lumped
        term may already hold them, and both are applied. Keep one level.
        A frequency offset, a spread spectrum and ``jitter_sources`` do not warn. A warning only: nothing is refused
        and nothing applied changes.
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
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("phase_samples", "value", "samples"), Knob("jitter_rj_ui", "value", "UI"),
             Knob("jitter_dd_ui", "value", "UI"))
    observables = frozenset({"clipped", "edges", "timing"})
    output_kind = "samples"
    noise: tuple = field(init=False)

    def __post_init__(self):
        from linkelf.blocks.transmitter import _extra_jitter_sources, _warn_two_levels

        self.jitter_extra = tuple(self.jitter_extra)
        _warn_two_levels(self)                                     # the two levels of jitter: a warning only
        NS.jitter_keywords(self.jitter_extra)                      # checks the levels
        self.jitter_sources = tuple(self.jitter_sources)
        for src in self.jitter_sources:
            if src.quantity != "timing":
                raise ValueError(f"{self.name}: {src.source_id} is {src.quantity}; jitter sources are timing sources")
        if self.edge_samples and self.phase_samples < self.timebase.samples_per_ui / 2:
            raise ValueError(f"{self.name}: edge samples need phase_samples >= M / 2")
        f_b = 1 / self.timebase.ui_s
        srcs = []
        if self.jitter_rj_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.rj", f_hz=[0.0, f_b / 2],
                                           psd_ui2_per_hz=[2 * self.jitter_rj_ui**2 / f_b] * 2))
        if self.jitter_dd_ui:
            srcs.append(NoiseSource.timing(f"{self.name}.dd", x_ui=[-self.jitter_dd_ui, self.jitter_dd_ui],
                                           p=[0.5, 0.5]))
        srcs += _extra_jitter_sources(self.name, self.jitter_extra)
        self.noise = tuple(srcs) + self.jitter_sources

    @property
    def has_jitter(self) -> bool:
        return bool(self.jitter_rj_ui or self.jitter_dd_ui or self.jitter_extra or self.jitter_sources)

    def quiet(self) -> "Sampler":
        """The same sampler with no clock jitter: it samples at its phase."""
        if not self.has_jitter:
            return self
        return dataclasses.replace(self, jitter_rj_ui=0.0, jitter_dd_ui=0.0, jitter_extra=(), jitter_sources=())

    def stages(self) -> tuple:
        return (Source("jitter", what="jitter", declares=self.noise),           # drawn by the code of the decision
                self.curve_stage(), Decision("sample", self.forward, acts="sample"))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise,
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
        return st

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk")
        st = dict(state)
        tau = None
        if self.timing_input:
            given = [s for s in settings if s.name == "timing"]
            tau = np.concatenate([np.asarray(s.value, dtype=float) for s in given]) if given else np.zeros(0)
            if st["jitter"] is not None and tau.size:
                st["jitter"], own = noise_read(st["jitter"], tau.size)
                tau = tau + own
        elif st["jitter"] is not None:
            # offsets for the UIs this waveform can complete (one per UI of input is always enough)
            n_new = int(np.ceil(chunk.n / self.timebase.samples_per_ui))
            st["jitter"], tau = noise_read(st["jitter"], n_new)
        observables = {}
        if tau is not None:
            clipped = int(np.count_nonzero(np.abs(tau) > self.max_offset_ui))
            tau = np.clip(tau, -self.max_offset_ui, self.max_offset_ui)
            observables["clipped"] = clipped
            observables["timing"] = (st["timing_next"], tau)
            st["timing_next"] += tau.size
        r = sampler_chunk(st["sampler"], chunk.values, tau)
        st["sampler"] = r.state
        if st["edge"] is not None:
            e = sampler_chunk(st["edge"], chunk.values, tau)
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

    ``n_bits=None`` is a through (no ADC, and neither setting is used), so a run with and without the ADC
    can keep the same block names (and so the same seeded streams in every other block). Observable
    ``"clipped"``: the number of samples saturated at the clip level in the chunk. Linear view: a through
    with the uniform quantization noise as a flat source, LSB^2 / 12 at the symbol rate (178A-28, 178A-29), valid
    while the input does not saturate. The statistical engine's walk of a linear link takes that source; its pattern path takes the
    error by its own distribution, uniform on +-LSB / 2 per sample through the Rx FFE's taps, and leaves the source out (:mod:`~linkelf.engines.statistical.patterns`).

    **One converter**. One quantizer, with one full scale, clip level and level grid, takes every sample, at the
    one sampling phase of the :class:`Sampler` before it. A time-interleaved ADC is not modelled and cannot be expressed: there is
    no lane count, and no lane's own gain, offset, timing skew or bandwidth. P802.3dj D3.3 states the reference receiver's
    converter as noise only: the noise-equivalent bits N_qb and the clipping probability P_qc of Table 178A-9 set a uniform
    quantization noise (178A.1.7.6), and the annex names no interleaving, so ``n_bits`` stands for every impairment of the converter,
    interleaving included, as a lower N_qb. The one stand-in for a two-way interleaver's timing skew is the sampler's
    :class:`~linkelf.core.noise.jitter.DutyCycle` jitter level, the alternation of a half-rate clock: the time-domain engine draws
    it, and the statistical walk leaves it out and says so in its warnings.
    """

    name: str
    timebase: TimeBase
    n_bits: float | None
    full_scale_v: float | None = None
    clip_backoff_db: float = 0.0
    mode: str = "mid-rise"
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("n_bits", "value", "bits"), Knob("full_scale_v", "value", "V"),
             Knob("clip_backoff_db", "value", "dB"))
    observables = frozenset({"clipped"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    through_observables = {"clipped": 0}
    noise: tuple = field(init=False)
    adc: object = field(init=False, repr=False)

    def __post_init__(self):
        if self.n_bits is not None and self.full_scale_v is None:
            raise ValueError(f"{self.name}: an ADC needs its full scale full_scale_v (+-volts at its input)")
        self.adc = None if self.n_bits is None else adc_new(self.n_bits, self.full_scale_v,
                                                            clip_backoff_db=self.clip_backoff_db, mode=self.mode)
        f_b = 1 / self.timebase.ui_s
        self.noise = () if self.adc is None else (NoiseSource.voltage(
            f"{self.name}.quantization", f_hz=[0.0, f_b / 2], psd_v2_per_hz=[self.adc.lsb_v**2 / 12 / (f_b / 2)] * 2),)

    def stages(self) -> tuple:
        return (Source("quantization", declares=self.noise),                   # the linear view's; the code quantizes
                self.curve_stage(), Decision("quantize", self.forward, acts="quantize"))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise,
                          note="linearized ADC: uniform quantization noise LSB^2/12, valid without saturation")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        if self.adc is None:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables={"clipped": 0})
        q = adc_quantize(self.adc, chunk.values)
        return ProcessResult(out=Chunk(q.y, chunk.start, chunk.timebase, "samples", chunk.unit), state=state,
                             consumed=chunk.n, observables={"clipped": int(np.count_nonzero(q.clipped))})


@dataclass
class SymbolFFE(Block):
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
    """

    name: str
    taps: np.ndarray
    timebase: TimeBase
    cursor: int = 0
    taps_input: bool = False
    floating_banks: tuple = ()
    n_fixed: int | None = None
    noise: tuple = ()
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("taps", "taps"), Knob("cursor", "index"), Knob("floating_banks", "index"))
    observables = frozenset({"input"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    tap_mask: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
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


@dataclass
class MlseDetector(Block):
    """Maximum-likelihood sequence detector (Viterbi, :mod:`linkelf.core.signal.dsp.viterbi`) on the Rx FFE output
    for the target ``1 + taps[0] D + ...`` (the MLSD reference receiver's: ``1 + b1 D``), in place of the DFE.

    ``levels_v``: the levels at its input (``h0 * pam_levels(n)``); ``depth``: decision delay in UI.
    Output: its input (``"samples"``); observable ``"symbols"``: the decisions, which lag the input by
    ``depth`` UI and start at ``out.start`` (the engine aligns them with the transmitted symbols). The
    last ``depth`` UIs of a run stay undecided.

    A :class:`ClockRecovery` may observe it: the time-domain engine hands the loop each decision with its own
    input, at the UI the decision is made, and the input less the target's post-cursors times the decisions before it
    (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`), so its detector reads the target's error as it reads a DFE's slicer
    input; the loop's ``decision_delay_ui`` is ``depth`` plus the Rx FFE's cursor. While a loop with a training schedule trains
    (:class:`ClockRecovery`'s ``train_ui``), the transmitted symbols stand for its decisions there, in the target's error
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


@dataclass
class ClockRecovery(Block):
    """Clock and data recovery: a loop block of its own (:mod:`linkelf.core.signal.dsp.cdr`), off the through path.

    It observes the decision block (``observe``, default the last block of the through path):
    its output (the slicer input) and its ``"symbols"``, plus the sampler's edge samples for a
    bang-bang detector; every ``update_ui`` UI it updates the loop and sends the sampler its phase,
    applied ``latency_ui`` UI after the update. The engine wires it in closed-loop mode from a route
    ``link.add_route(cdr, sampler, "timing", latency_ui)`` to a ``Sampler(timing_input=True)``; the
    route's latency is the CDR's (at least 1 UI, the link contract's positive latency). With no timing route the time domain does not
    run it, in either mode, and says so; a walk takes it as wired, and the pattern path refuses it.

    Process view: input a ``"samples"`` chunk (the observed slicer input) with ``settings``
    ``SettingUpdate("symbols", decisions, apply_at_symbol=start)`` and, for ``detector="bb"``,
    ``SettingUpdate("edges", values, apply_at_symbol=first_ui)``, and with ``train_ui`` the transmitted symbols as
    ``SettingUpdate("known", symbols, apply_at_symbol=first_symbol)``, each continuing the last; output a ``"timing"`` chunk: the
    phases (UI) of the UIs the loop has now decided, from the first not handed out before. Observable
    ``"updates"``: rows ``(ui, error_ui, phase_ui, integral_ui)`` of the updates done. A decision of -1 is a UI with no decision
    yet, which gives no detector output.

    Observing a sequence detector (an :class:`MlseDetector`), whose decisions come ``depth`` UI after their inputs:
    the engine hands the loop each decision with its own input at the UI the decision is made, and as the slicer input the target's
    error, the input less the target's post-cursors times the decisions before it
    (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`), so the Mueller-Muller detector locks where a DFE with the target's
    taps does and a bang-bang detector pairs each decision with its own edge sample. The first ``depth`` UIs carry no decision. The
    loop's decisions then reach it ``depth`` plus the cursors of the Rx FFEs before it UI after their samples, which the engines take
    from the wiring (``decision_delay_ui``, below). The delay is in the loop, so any route latency runs; a faster loop shows it as a
    higher peaking.

    ``decision_delay_ui``: how many UI the decisions the loop reads reach it after their samples. None, the default: every engine
    takes it from the wiring, as the sum of the cursors of the Rx FFEs (:class:`SymbolFFE`, a bypassed one delays
    nothing) on the through path between the sampler and the observed block, plus the observed block's ``depth`` when it is a
    sequence detector; the time-domain engine, its S-curve measurement, the statistical walk, the pattern path and the linearized
    screen alike. A value given must be that one: every engine refuses another, naming the value needed. A bang-bang detector pairs
    each decision with the edge sample of that many UI before; the linear model of the loop
    (:func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`) and the statistical engine take it as a delay in the loop; a
    Mueller-Muller detector in the time domain reads each decision with its own slicer input, so nothing it computes depends on it.
    Run by itself, outside an engine's closed loop, the block has no wiring and takes None as 0.

    ``n_levels`` is the levels of the decisions it reads, its lane's transmitter's: :func:`~linkelf.system.config.configure` refuses
    a link whose clock recovery and through path disagree.

    ``pd_gain`` is a design value for scaling the gains, not a detector setting: it turns the mean detector
    output into a phase error, so that ``kp`` and ``ki`` mean what :func:`~linkelf.core.signal.dsp.cdr.loop_gains`
    designed. The tool :func:`linkelf.engines.timedomain.s_curve.measure_s_curve` supplies it, with the
    lock point, from the link with the loop open, above the blocks; the
    block holds no selection logic. A gain can still be given directly. The loop then runs at ``kp`` and ``ki`` times the
    detector's own gain over ``pd_gain`` (the slope of its S-curve at the lock), so a ``pd_gain`` that is not that gain moves the
    loop's bandwidth off its design, in every engine alike: the statistical engine takes the detector's gain from the pulse or the
    patterns at the lock and the loop at those gains, as the time domain runs it.

    ``start_ui``: a mode schedule for start-up: before this symbol index the loop sees no
    detector output, so it holds ``phase0_ui``. The updates keep their schedule.

    ``freeze_ui``: a mode schedule as for the other loops: Live until that symbol index, then Fixed at
    the phase reached, not the ideal one. The updates keep their schedule and change nothing, and the integral
    holds too, so a frozen loop no longer tracks a frequency offset.

    Acquisition: the loop starts at ``phase0_ui`` with no integral, so under a frequency offset of the sampler's clock a
    second-order loop pulls in with a phase transient while its integral builds. A transient past half a UI slips a cycle: the
    detector's curve repeats each UI, so past that point it pulls toward the next symbol and its integral turns the other way, and a
    loop that does not catch the next lock point runs off, its offset then held at the sampler's reach (``max_offset_ui``, whose
    clipped UIs the engine warns of). Whether a pull-in holds depends on the noise as well as on the loop and the offset: on the noisy
    bang-bang validation link at 100 ppm some seeds slip within the first few thousand UI, and an interpolator's table error adds to
    the transient, so its quadrature table slips at more seeds than an ideal interpolator. A run that measures the locked loop skips the pull-in and checks that
    it held (its symbol errors, the clipped UIs).

    Decision-directed, the loop reads the slicer's decisions, which a phase far from the lock point makes wrong: on the CDR validation's
    PAM4 link the eye is closed 0.385 UI from the lock, where a Mueller-Muller loop started late takes about 2.3 times the time the
    loop driven by its detector's mean takes (1,521 against 657 UI); started early it
    runs off, its offset held at the sampler's reach, and so does a bang-bang loop started late.

    ``train_ui``: a training schedule. Until this symbol index the detector reads the transmitted symbols in place of the
    decisions, as a receiver reads a link's training pattern, and from it the decisions; the updates keep their schedule, and the
    decisions the run counts are the slicer's throughout. None, the default: no training, decision-directed from the start. The
    symbol of the observed UI k is symbol k - ``known_delay_ui``; None, the default: the engine sets it to the delay of the decisions
    the loop reads, as the wiring gives it (``decision_delay_ui`` above: the cursors of the Rx FFEs between the sampler and the
    observed block, a bypassed one delaying nothing, and on a sequence detector its ``depth`` as well), as a data-aided DFE's feedback
    is aligned. A value may be given,
    below 0 too: where the sampler's ``phase_samples`` is past
    the link's own delay, its UIs decide later symbols (the run's ``delay_ui`` is below 0), and the loop reads the symbol of a UI only
    once the sampler has taken that UI, so it has been sent; a symbol that has not been given is refused. A run whose count pairs the
    decisions with other symbols than the schedule read warns, naming the value to give. On a sequence detector the engine takes the
    target's error with the transmitted symbols too while the loop trains. Refused: a transmitter that precodes (the slicer then decides
    other symbols than those sent). From 0.385 UI on the validation link a trained loop locks in its model's time, where the
    decision-directed one does not.

    The Mueller-Muller detector reads the slicer input, and a decision-directed DFE fed wrong decisions while the eye is closed changes
    it: give the DFE the same schedule (:class:`DecisionFeedback`'s ``train_ui``) and the loop reads, while it trains, the slicer input
    of correct decisions, the curve the model takes (:func:`~linkelf.engines.timedomain.s_curve.measure_s_curve` with ``"known"``). A
    bang-bang detector reads the edge samples and the levels alone, so a DFE's schedule changes nothing for it.

    The statistical engine reads the loop at its lock: the walk, the pattern path and the linearized screen take its lock point and
    its jitter transfer, steady state, and none reads its start (``phase0_ui``, ``start_ui``, ``train_ui``). A training schedule changes
    only how a time-domain run reaches the lock, and how long its first UIs take. A Mueller-Muller loop is taken as the time domain
    runs it: its lock is the falling zero of its detector's S-curve on what it reads, the slicer's input after the Rx
    FFE and the DFE's first tap (the walk: the pulse through the Rx FFE's taps, read between its samples as the sampler reads a
    waveform; the pattern path: the noiseless pass), every decision is read at that instant itself, between grid samples too, and the
    loop runs at the detector's gain there over ``pd_gain``.

    The phase interpolator: ``pi_steps_per_ui`` rounds the applied phase to its step (an integer or not), or
    ``interpolator``, a :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`, applies the phase of the code
    the loop's phase rounds to, from its code-to-phase table: one lookup per update, the table indexed modulo its turn. Not both:
    the interpolator holds its own resolution. The statistical engine counts what an ``interpolator`` adds at the sampling
    instants (its table's tones under a frequency offset and its rounding, :func:`~linkelf.core.analysis.clock_path.interpolator_jitter`).
    ``pi_steps_per_ui`` alone is an ideal interpolator of that step: the statistical engine counts its rounding for a Mueller-Muller
    loop as for ``PhaseInterpolator(steps_per_ui=pi_steps_per_ui)`` (the step squared over 12 or over 6, no tones), and
    a bang-bang loop holds it in its hunting, the loop's orbit with no drift, and under a drift in the loop's orbit under the drift,
    which the walk runs with the interpolator looked up inside (:func:`~linkelf.core.analysis.clock_path.bb_orbit`).
    A bang-bang loop's S-curve in the statistical engine is on the loop's own decisions, their error ratio at each offset.

    No linear view: its linearized model is :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`, a transfer
    on timing, not on the signal.
    """

    name: str
    timebase: TimeBase
    kp: float
    ki: float = 0.0
    detector: str = "mm"
    update_ui: int = 16
    latency_ui: int = 1
    pd_gain: float = 1.0
    n_levels: int = 4
    phase0_ui: float = 0.0
    pi_steps_per_ui: float | None = None
    transitions: str = "symmetric"
    decision_delay_ui: int | None = None
    observe: str | None = None
    start_ui: int = 0
    freeze_ui: int | None = None
    noise: tuple = ()
    interpolator: object = None
    train_ui: int | None = None
    known_delay_ui: int | None = None
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"process"})
    noise_dependent = True
    KNOBS = (Knob("kp", "value"), Knob("ki", "value"), Knob("update_ui", "value", "UI"),
             Knob("latency_ui", "value", "UI"))
    observables = frozenset({"updates"})
    input_kinds = frozenset({"samples"})
    output_kind = "timing"

    def __post_init__(self):
        if self.train_ui is not None and not (isinstance(self.train_ui, (int, np.integer)) and self.train_ui >= 0):
            raise ValueError(f"{self.name}: train_ui is a symbol index, 0 or more, not {self.train_ui!r} (None: no training)")
        if self.known_delay_ui is not None and not isinstance(self.known_delay_ui, (int, np.integer)):
            raise ValueError(f"{self.name}: known_delay_ui is a whole number of UI, not {self.known_delay_ui!r}")
        if self.interpolator is not None:
            from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator

            if not isinstance(self.interpolator, PhaseInterpolator):
                raise TypeError(f"{self.name}: interpolator is a PhaseInterpolator, not {type(self.interpolator).__name__}")
            if self.pi_steps_per_ui:
                raise ValueError(f"{self.name}: give the resolution once: the interpolator holds its own, so pi_steps_per_ui is not "
                                 "given with it")

    def stages(self) -> tuple:
        return (Decision("clock", self.forward, acts="clock"),)

    def _linear(self, f_hz) -> LinearView:
        raise NotImplementedError(f"{self.name}: a CDR has no linear view (see core.signal.dsp.cdr.jitter_transfer)")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        cdr = cdr_new(self.detector, kp=self.kp, ki=self.ki, update_ui=self.update_ui, latency_ui=self.latency_ui,
                      pd_gain=self.pd_gain, n_levels=self.n_levels, phase0_ui=self.phase0_ui,
                      pi_steps_per_ui=self.pi_steps_per_ui, transitions=self.transitions,
                      decision_delay_ui=int(self.decision_delay_ui or 0), freeze_ui=self.freeze_ui,
                      interpolator=self.interpolator)
        if self.train_ui is None:
            return cdr
        return {"cdr": cdr, "known": np.zeros(0, np.int64), "known_start": 0}

    def _trained(self, st, settings, first, sym):
        """The symbols the detector reads for UIs ``first`` on: the transmitted ones before ``train_ui``, the decisions from it (only
        the UIs before ``train_ui`` read a transmitted symbol)."""
        if first >= self.train_ui:                                 # training is over: what still comes is not read
            if st["known"].size:
                st["known"] = np.zeros(0, np.int64)
            return sym
        n_t = min(int(self.train_ui) - int(first), sym.size)
        return np.r_[_known_take(self.name, st, settings, first, n_t, int(self.known_delay_ui or 0)), sym[n_t:]]

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed slicer input (a samples chunk)")
        given = {s.name: s for s in settings}
        trained = self.train_ui is not None
        st = dict(state) if trained else None
        if trained:
            state = st["cdr"]
            if not chunk.n and "known" in given:                    # symbols that come before their UIs: kept for them
                self._trained(st, settings, chunk.start, np.zeros(0, np.int64))
        updates = np.zeros((0, 4))
        edges = given.get("edges")
        if chunk.n or (edges is not None and np.size(edges.value)):
            if chunk.n and "symbols" not in given:
                raise ValueError(f"{self.name}: decisions come as SettingUpdate('symbols', ...)")
            sym = np.asarray(given["symbols"].value) if "symbols" in given else np.zeros(0, np.int64)
            if trained and chunk.n:
                sym = self._trained(st, settings, chunk.start, np.asarray(sym, dtype=np.int64))
            y, e = chunk.values, None if edges is None else edges.value
            e_first = None if edges is None else edges.apply_at_symbol
            delay = int(self.decision_delay_ui or 0)
            if self.detector == "bb" and delay and e_first == 0:
                # the first decisions belong to sampler UIs before 0, which have no edge
                e, e_first = np.r_[np.full(delay, np.nan), e], -delay
            if self.start_ui:                                         # NaN: no detector output (cdr_loop)
                y = np.where(chunk.start + np.arange(chunk.n) < self.start_ui, np.nan, y)
                if edges is not None:
                    e = np.where(e_first + np.arange(np.size(e)) < self.start_ui, np.nan, e)
            r = cdr_chunk(state, y, sym, chunk.start, e, e_first)
            state, updates = r.state, r.updates
        first, phases, state = cdr_timing(state)
        out = Chunk(phases, first, chunk.timebase, "timing", "UI")
        if trained:
            st["cdr"], state = state, st
        return ProcessResult(out=out, state=state, consumed=chunk.n, observables={"updates": updates})


def wired_decision_delay(link, sampler: str, observe: str) -> int:
    """How many UI the decisions a clock recovery observes reach it after their samples, as the wiring gives it: the
    cursors of the Rx FFEs (:class:`SymbolFFE`; a bypassed one passes its input and delays nothing) on ``link``'s through path after the
    block ``sampler`` and before the block ``observe``, plus ``observe``'s ``depth`` when it is a sequence detector
    (:class:`MlseDetector`). Every engine takes a :class:`ClockRecovery`'s ``decision_delay_ui`` from here when it is None, and refuses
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
    (a time-domain run a :class:`~linkelf.blocks.link.LinkError`, a walk and the pattern path a ``ValueError``).

    Examples
    --------
    >>> from linkelf.blocks.link import Link
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> link = Link.chain(Sampler("smp", tb, phase_samples=4), SymbolFFE("ffe", [0.1, 1.0], tb, cursor=1),
    ...                   DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb))
    >>> decision_delay_refusal(ClockRecovery("cdr", tb, kp=0.01), link, "smp", "dfe")
    ''
    >>> decision_delay_refusal(ClockRecovery("cdr", tb, kp=0.01, decision_delay_ui=0), link, "smp", "dfe")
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
class DecisionFeedback(Block):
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
    :class:`ClockRecovery`'s ``decision_delay_ui`` follows). A run warns when the symbols it fed back are not those its decisions are
    paired with, where a sampler's phase past the link's own delay makes the decisions lead their symbols (a delay below 0, which this
    cannot be), and when the lane's transmitter precodes the symbols, so that the slicer decides other symbols than those it is fed.
    ``observables["fed"]`` is what it fed back, symbols, -1 for nothing. This is also the feedback tap of the reference
    equalizer of P802.3dj D3.3 180.9.6.3, fed the test pattern's symbols, so its decisions are always correct: with levels
    ``g * pam_levels(4)`` and ``taps = (b / g,)`` it subtracts ``b`` times the previous symbol's level, the core's
    correct-decision feedback (:func:`~linkelf.core.analysis.optical.tdecq.equalized_waveform`).

    ``train_ui``: a training schedule. Until this symbol index the feedback is the transmitted symbols, as with
    ``feedback="known"`` and at the same ``known_delay_ui``, and from it the decisions, the feedback's history carried across the
    switch; ``observables["fed"]`` is the symbols, then the decisions. None, the default: no schedule; with ``feedback="known"`` it
    changes nothing. It is the pair of a :class:`ClockRecovery`'s ``train_ui``: given the same index, the loop's Mueller-Muller
    detector reads while it trains the slicer input of correct decisions, the curve its model takes, where the decisions a closed eye
    makes wrong would change it. Refused, as the loop's, on a lane whose transmitter precodes. The statistical engine reads the
    steady state and no schedule.

    ``floating_banks``: as :class:`SymbolFFE`'s, ``start`` an index into ``taps``, so a bank at ``start`` covers
    post-cursors ``start + 1`` on. ``n_fixed`` is N_b, the fixed taps.

    ``thresholds_v``: the slicer's thresholds, a setting of the receive DSP, each between its two levels
    (:func:`~linkelf.core.signal.dsp.detection.check_thresholds`). None, the default: midway between ``levels_v``, today's
    numbers to the last bit. Set by hand, searched by an optimizer, or moved off the midpoints where the noise differs from level
    to level (:func:`~linkelf.core.signal.dsp.detection.balanced_thresholds`). The statistical engine reads them too.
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
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})
    noise_dependent = True
    KNOBS = (Knob("taps", "taps"), Knob("floating_banks", "index"), Knob("levels_v", "value", "V"), Knob("thresholds_v", "value", "V"))
    observables = frozenset({"symbols", "input", "fed"})
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    tap_mask: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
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

    def no_through(self) -> str:
        return "it makes the decisions"

    def stages(self) -> tuple:
        return (Decision("slice", self.forward, acts="slice"),)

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
        if not self.taps_input and self.feedback == "decisions" and not self.trains:
            return dfe
        st = {"dfe": dfe, "known": np.zeros(0, np.int64), "known_start": 0}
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
            r = dfe_chunk(st["dfe"], x, taps_ui=taps)
            return r, r.symbols
        n_t = min(int(self.train_ui) - int(first), np.size(x))
        known = self._known(st, settings, first, n_t)
        a = dfe_chunk(st["dfe"], x[:n_t], known_symbols=known, taps_ui=None if taps is None else taps[:, :n_t])
        if n_t == np.size(x):
            return a, known
        b = dfe_chunk(a.state, x[n_t:], taps_ui=None if taps is None else taps[:, n_t:])
        return DfeChunk(np.r_[a.slicer_in, b.slicer_in], np.r_[a.symbols, b.symbols], b.state), np.r_[known, b.symbols]

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        if self.taps_input or self.feedback == "known" or self.trains:
            st = dict(state)
            start, x, taps = _held_take(self.name, st, chunk, settings, self.tap_mask) if self.taps_input \
                else (chunk.start, chunk.values, None)
            if self.trains:
                r, known = self._trained(st, settings, start, np.asarray(x, dtype=float), taps)
            else:
                known = self._known(st, settings, start, np.size(x)) if self.feedback == "known" else None
                r = dfe_chunk(st["dfe"], x, known_symbols=known, taps_ui=taps)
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
