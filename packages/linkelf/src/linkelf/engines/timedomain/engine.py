"""The time-domain engine, open-loop mode: the link's process views run chunk by chunk.

The engine runs a configured link (:func:`~linkelf.system.config.configure`): it reads the blocks and resolved options, and
no profile. Each block runs from its declared stages: the stage that holds its code is found once per run
(:meth:`~linkelf.blocks.base.Block.runner`).

How a link runs, in short (the user guide's "How the time domain runs a link" has it at length). The transmitter turns symbols into a
sampled waveform, ``samples_per_ui`` samples a UI (32 by default; a run on a link with jitter below 32 warns): its levels, its FFE,
the hold of each UI and its jitter, which moves each transition (``jitter_mode="edge"``) or each whole pulse (``"pulse"``). Each
block then runs its stages in order on that waveform: its filter, then its transfer curve sample by sample, so a curve that is not
linear acts on the signal and its noise as the device does; this is where a link the statistical engine refuses is judged.
Noise is drawn where its block puts it, as a stream shaped by what follows: a photodiode's shot noise from its own current, a
laser's RIN on its field, a TIA's input noise referred to its output, thermal noise, the clocks' jitter. The receiver samples at its
phase or a clock recovery's, equalizes and decides, and the decisions are counted against the symbols sent, after the delay the run
finds (``values["delay_ui"]``) and after ``skip_ui`` symbols of settling: ``values["errors"]`` with the count's dispersion beside it
(``values["error_clustering"]``), from which :func:`~linkelf.core.analysis.measure.clustered_interval` gives the 99 % interval. A
count with no error proves only a bound: so many bits with no error, the ratio below the interval's upper end.

Each chunk of ``chunk_size`` UI: the through path's symbols (and each aggressor's, from independent
seeds) enter the first block of their path; every block processes the chunk and passes its
output on; an aggressor's output is added to the through path's input of the block it joins before
(the chunks must line up sample for sample). Blocks keep all memory in their state, so the result
does not depend on the chunk size (exact mode); ``chunk_size="auto"`` only picks an efficient one.

Noise: noise declarations (:mod:`linkelf.core.noise.declarations`) are realized by placing them in the link
(:func:`linkelf.blocks.noise.place_noise`), which :func:`~linkelf.system.config.configure` does: there is no engine-level
noise mode; a standard's slicer-referred definitions and a design's physical sources are two sets of declarations
(:mod:`linkelf.profiles.noise`).

Closed-loop mode (``mode="closed_loop"``): loops send settings back up the chain, with chunk-delayed
feedback. A loop is off the through path, joined by routes: it observes a block's output and sends a setting
to a target. The clock and data recovery loop is a block,
:class:`~linkelf.blocks.clock.base.ClockRecovery`, routed to a ``Sampler(timing_input=True)`` by
``link.add_route(cdr, sampler, "timing", latency_ui)``; it observes the block that decides, a DFE or a sequence detector
(:class:`~linkelf.blocks.receiver.MlseDetector`), whose decisions come ``depth`` UI after their inputs: the engine
then hands the loop each decision with its own input at the UI the decision is made, less the target's post-cursors
(:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`). The loop's decisions reach it after their samples by the cursors of the
Rx FFEs between its sampler and the observed block, and a sequence detector's ``depth``: the engine takes that delay from the wiring
(the loop's ``decision_delay_ui``, None by default), a bang-bang detector pairing each decision with the edge sample
that many UI before, and refuses a declared value that is not it, for every detector. The
others are adapters of the link
(:mod:`linkelf.engines.adapters`), and the engine steps them all through one interface: the Live gain control,
:class:`~linkelf.engines.adapters.GainControl`, routed to a ``Vga(gain_input=True)`` by
``link.add_route(agc, vga, "gain", latency_ui)``, the Live equalizer adaptation,
:class:`~linkelf.engines.adapters.EqualizerAdaptation`, routed to a ``SymbolFFE(taps_input=True)`` and a
``DecisionFeedback(taps_input=True)`` by ``link.add_route(adapt, ffe, "taps", latency_ui)``, and the Live CTLE
adaptation, :class:`~linkelf.engines.adapters.CtleAdaptation`, routed to a ``Ctle(setting_input=True)`` by
``link.add_route(loop, ctle, "setting", latency_ui)``. One link may have them all. Everything before the first
target on the through path runs as in open-loop mode (nothing feeds back to it). From that block on the
chain is stepped by the loops: each target emits only what its loop has decided (a sampler the UIs with a
phase, a VGA the samples with a gain, a CTLE the samples with a setting, an FFE or a DFE the UIs with taps,
up to the next update's symbol index plus its latency), the blocks after it process that, every
loop reads what it observes, its next update extends what is decided, and so on until the chunk's
waveform is used up. The processing is thus cut at the loops' update indices, absolute symbol indices, so
``chunk_size`` stays a performance choice: the result does not depend on it. Open-loop mode, the default,
is unchanged.

A loop that is not Live has no feedback, so it is settled before the run in either mode: Off leaves its
blocks as they are, Fixed gives them the value, given or solved once. Configure settles the gain controls,
and the run the adaptation loops, at its start.

A data-aided DFE (``DecisionFeedback(feedback="known")``) is given each chunk's transmitted
symbols, in either mode. They reach only its feedback: its decisions are what is counted and what the loops read. Its
``known_delay_ui`` left to the engine is bound to its decisions' delay from the wiring: the cursors of the Rx FFEs before it that are
not bypassed, a bypassed one passing its input and delaying nothing (a clock recovery loop follows the same rule).

Training schedules. A clock recovery with ``train_ui`` is given each chunk's transmitted symbols, which its detector
reads in place of the decisions before that index; the engine binds its ``known_delay_ui`` to its decisions' delay from the wiring (the
cursors of the Rx FFEs between the sampler and the observed block, and a sequence detector's ``depth``), and on a sequence detector
takes the target's error with the
symbols while the loop trains. A DFE with ``train_ui`` is given them as a data-aided DFE is, at the same delay, and feeds them back
before that index.
Neither changes a decision that is counted, only what the loop and the feedback read. A schedule on a lane whose transmitter precodes
is refused, and a run whose count pairs the decisions with other symbols than a schedule read (a sampler's phase past the link's own
delay) warns, naming the value.

An inverting link. The receiver reads the link's polarity before the run, as a receiver does in training (IEEE
P802.3dj D3.3 178B.7.7, a draft), and corrects it: the through path up to the decision device's input (the last DFE or sequence
detector) runs once on its own, noiseless, over a random sequence of its own seed (its blocks quiet, each at its own setting, no
crosstalk and no loop), and the response fitted there at the largest correlation with the symbols, the delay where the run's count
pairs the decisions, gives the cursor; where it is below 0 the link inverts (a transmitter of negative amplitude, a stage of negative
gain, a pair swapped, a Mach-Zehnder at its default bias), and from the input of the receiver's first digital stage on (the first block
after the sampler that is not an ADC) the DSP reads the signal negated, a bang-bang detector's edge samples too, so the decisions, a
DFE's feedback, a sequence detector and a clock recovery's detector all see the corrected signal. The run's warnings say so. The pass
runs the blocks themselves, so a curve is taken as it acts; it draws nothing from the run's streams, and on a link that does not invert
nothing of the run changes. On a noiseless inverse the decisions are the link's to the bit (the negation is exact, and the signal before
the sampler is the link's negated); the noise enters before the negation, so on a noisy one the corrected signal holds the link's
noise negated, the same statistics in another realization. Not served: a bang-bang loop behind an Rx FFE whose own cursor tap is
negative. The reading sees that FFE's inversion at the device's input and negates from the FFE's input on, edges too, but the edge
samples do not cross the FFE: the decisions then come out right and the edges negated against them, so the detector's curve is turned
over and the loop locks, if anywhere, where the right curve rises (an FFE that inverts its own cursor is not a receiver's design). Levels that fall are refused, as
before (the slicer's levels rise). Whatever
the reading said, a run whose decisions read as symbol L - 1 - s err at less than half the direct count's ratio warns that they are
mirrored against the symbols sent.

Precoding (P802.3dj D3.3 176.7.1.2): a transmitter's precoder (:class:`~linkelf.blocks.tx_dsp.TxPrecoder`) precodes the
symbols before their levels; a decoder (:class:`~linkelf.blocks.receiver.RxPrecodingDecoder`), last on the through path right
after the block that decides, is given that block's decisions each step (``SettingUpdate("decisions", symbols, first UI)``) and
its decoded symbols are what is counted. A loop reads the slicer's own decisions, so a clock recovery that would observe the
decoder is refused. A run whose transmitter precodes and whose receiver does not decode (or the other way round) warns.

Side chains: a block with a second input, such as an external modulator's ``"carrier"``, is fed by a side
chain of the link (:meth:`~linkelf.blocks.link.Link.add_feed`). Each time the block takes a chunk, its side chains run first,
over the samples that chunk holds: the source, a laser, is stepped with a chunk of that window (its values unused), the
rest of the chain with what comes before, and the block gets the chain's output as a
:class:`~linkelf.core.types.SettingUpdate` named after the input. The blocks of a side chain have their own random streams
and can be recorded as any block. Optical fields travel as ``"field"`` chunks (:mod:`linkelf.blocks.optical`).

Network sections: S-parameter blocks run as one block per section,
:class:`~linkelf.blocks.network.NetworkSection`, built from them after the settling above
(:meth:`~linkelf.blocks.link.Link.with_sections`). So a setting held by Off or Fixed is what the section
cascades. A Live setting on a block inside a section is refused, because the section would have to cascade
again during the run.
"""

from __future__ import annotations

import contextlib
import contextvars
import dataclasses
import time
import warnings as _warn
from importlib.metadata import PackageNotFoundError, version
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.analysis.measure import (alignment_correlation, error_clustering, error_count_add, error_count_new,
                                           symbol_delay)
from linkelf.core.analysis.sampling import hold_jitter_error, interpolation_error
from linkelf.core.noise.phase_noise import shaper_note
from linkelf.core.noise.streams import StreamRampWarning, ramp_left, shaped_streams
from linkelf.core.operators.sampled_filters import discretization_error
from linkelf.core.operators.transforms import WRAP_TAPER_FRACTION
from linkelf.core.signal.dsp.cdr import mlse_observer_chunk, mlse_observer_new
from linkelf.core.types import Chunk, SettingUpdate, Stimulus
from linkelf.blocks.gain import Vga
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import ConvolutionFIR, SlowCorner
from linkelf.blocks.network import (_DC_NULL_NOTE, _DC_SHELF_NOTE, SECTION_DC_LIMIT, SECTION_HALF_RATE_LIMIT,
                                    SECTION_HALF_RATE_SEARCH, SECTION_RESONANCE_OVER_BAND, SECTION_TAIL_LIMIT, NetworkSection,
                                    _band_reads)
from linkelf.blocks.noise import (_SAID_BY_THE_CALLER, NoiseAdder, _noise_said_by_the_caller, _unplaced_block_noise,
                                  _warn_noise_not_taken)
from linkelf.blocks.clock import ClockRecovery
from linkelf.blocks.analog_dfe import AnalogDfe, _summer_notes, _summer_place_refusal
from linkelf.blocks.receiver import (AdcQuantizer, DecisionFeedback, MlseDetector, RxPrecodingDecoder, Sampler, SymbolFFE,
                                     decision_delay_refusal, wired_decision_delay)
from linkelf.blocks.transmitter import PamTransmitter, TxDac
from linkelf.blocks.tx_dsp import TxPrecoder
from linkelf.engines._jitter_account import warn_sheet_jitter, warn_untracked_jitter
from linkelf.engines.adapters import limit_warning, _loop_warnings, _one_loop, settle_adaptation
from linkelf.engines.base import Engine, EngineOptions, Provenance, Result, _polarity_note
from linkelf.engines.timedomain import solvers as _solvers  # noqa: F401  (registers the reference equalizers)
from linkelf.engines.timedomain._locked import locked_clocks as _locked_clocks
from linkelf.engines.timedomain.symbols import symbol_source_new, symbol_source_read

__all__ = ["TimeDomainEngine", "VALIDATED_AGAINST"]

#: what this engine version is checked against
VALIDATED_AGAINST = ("time-domain functions against exact answers; the time-domain engine against the statistical engine on the "
                     "TD-vs-statistical bench")


def _linkelf_version() -> str:
    try:
        return version("linkelf")
    except PackageNotFoundError:  # pragma: no cover
        return ""


#: the name of a probe that means the signal at its point, not one of a block's observables
_SIGNAL = (None, "out", "output", "in")

#: the blocks whose process view realizes what their ``noise`` declares; on any other block it reaches no run, but for a block that
#: says it draws its own (``realizes_noise``: a CTLE)
_REALIZES_NOISE = (AdcQuantizer, NoiseAdder, PamTransmitter, Sampler, TxDac, Vga)


def _unrealized_noise(link: Link) -> list[str]:
    """A warning per block whose ``noise`` this run leaves out. Each source could be realized, as a declaration or by
    a :class:`~linkelf.blocks.noise.NoiseAdder`, so this is a warning and not a refusal: in the result's
    ``provenance.warnings``, and raised as a :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`."""
    return [f"{n}: its process view does not realize the noise it declares ({', '.join(s.source_id for s in el.noise)}), "
            "so this run leaves it out; give it to configure(link, ..., noise=...) or to a NoiseAdder after the block"
            for n, el in link.blocks.items() if getattr(el, "noise", ()) and not isinstance(el, _REALIZES_NOISE)
            and not getattr(el, "realizes_noise", False)]


def _shaper_notes(link: Link) -> list[str]:
    """A warning per timing spectrum on a clock of which the jitter generator leaves out more than a tenth of the variance: below
    the multirate stream's lowest frequency, or below the single-rate shaper's first bin (:func:`~linkelf.core.noise.phase_noise.shaper_note`)."""
    return [f"{n}: {note}" for n, el in link.blocks.items() for src in getattr(el, "jitter_sources", ())
            if (note := shaper_note(src, 1 / el.timebase.ui_s)) is not None]


def _auto_chunk_size(link: Link) -> int:
    """Chunk size (UI) for ``chunk_size="auto"``: four times the longest FIR, between 1,024 and 16,384 UI.

    Any size gives the same result; this one keeps per-chunk overhead and FFT cost low."""
    longest = 0
    for el in link.blocks.values():
        wave = getattr(el, "waveform_taps", None)                   # an analog FFE's line on the waveform
        taps = wave() if callable(wave) else getattr(el, "taps", None)
        if taps is not None and getattr(el, "timebase", None) is not None:
            longest = max(longest, int(np.ceil(np.size(taps) / el.timebase.samples_per_ui)))
    return int(np.clip(4 * longest, 1024, 16384))


#: the delay search's margin past the latency the wiring implies, UI: the rational filters' group delays and
#: what a response's main part lies after its largest tap
_DELAY_MARGIN_UI = 64
#: a run warns that its delay may not have been found when the decided levels correlate with the levels sent, at the delay it
#: found, below this (decisions that follow the symbols at an SER of a half still correlate above 0.3), or when its symbol error
#: ratio is within a tenth of 1 - 1 / L, what decisions that do not follow the symbols give
_WEAK_CORRELATION = 0.2
_BLIND_SER_FRACTION = 0.9
#: the default ``skip_ui``'s floor, and the time constants of a loop or a slow corner it waits
_SKIP_FLOOR_UI = 1000
_SETTLING_TIME_CONSTANTS = 5.0


def _late_tap(taps) -> int:
    """Where a sample-rate FIR's main response can lie at the latest: its last tap of at least half its largest magnitude."""
    level = np.abs(np.asarray(taps))
    return int(np.flatnonzero(level >= 0.5 * level.max())[-1]) if level.size and level.max() > 0 else 0


def _wired_latency_ui(link: Link) -> int:
    """The latency of the decisions that the link's own delays imply, in UI: what the delay search must reach.

    Added along the through path, for each block not bypassed: a transmitter's hold delay, its edge filter and its FFE's taps;
    a sample-rate FIR (a network section, a :class:`~linkelf.blocks.fir.ConvolutionFIR`, a fiber) up to its last tap of at least
    half its largest; a block's declared ``delay_samples`` and ``latency_samples``; a symbol-spaced FFE's taps; a sequence
    detector's depth; less the sampler's ``phase_samples``, which counts from the start of the run. Each block's samples are at its
    own rate (``samples_per_ui``; a block with no time base takes the rate of the one before it). An estimate from above for
    FIRs, and none for a rational filter's group delay, which the search's margin holds."""
    total, m = 0.0, 1
    for name in link.through:
        el = link.blocks[name]
        samples = ui = 0.0
        m = el.timebase.samples_per_ui if getattr(el, "timebase", None) is not None else m
        if el.bypass:
            continue
        samples += float(getattr(el, "latency_samples", 0) or 0)
        if isinstance(el, PamTransmitter):
            samples += el.delay_samples + _late_tap(el.edge.taps)
            ui += el.ffe_taps.size - 1
        elif isinstance(el, Sampler):
            samples -= float(el.phase_samples)
        elif isinstance(el, SymbolFFE):
            ui += max(np.size(el.taps) - 1, 0)
        elif isinstance(el, MlseDetector):
            ui += int(el.depth)
        elif isinstance(el, DecisionFeedback):
            pass
        else:
            wave = getattr(el, "waveform_taps", None)               # an analog FFE's line on the waveform
            taps = wave() if callable(wave) else getattr(el, "taps", None)
            delay = getattr(el, "delay_samples", None)
            if taps is not None and np.ndim(taps) == 1 and np.size(taps) > 1:
                samples += _late_tap(taps)
            elif callable(delay):
                samples += float(delay())
            elif isinstance(delay, (int, float)):
                samples += float(delay)
            elif getattr(el, "n_taps", None):
                samples += float(el.n_taps)
        total += samples / m + ui
    return int(np.ceil(max(total, 0.0)))


def _delay_reach_ui(link: Link, n_ui: int) -> tuple[int, int]:
    """The largest latency a run searches by default, and the wiring's own: a quarter of the run at most 1,024 UI,
    as before, or, where the link's own delays imply more, that latency with :data:`_DELAY_MARGIN_UI`, at most half the run."""
    floor = min(1024, max(1, n_ui // 4))
    wired = _wired_latency_ui(link)
    return max(floor, min(wired + _DELAY_MARGIN_UI, max(1, n_ui // 2))), wired


def _feedback_span_ui(link: Link) -> int:
    """The span within which two symbol errors are one error event: the memory of what propagates an error on
    the through path, a DFE's taps, a sequence detector's target, and one UI for a precoder or its decoder; 0 with none."""
    span = 0
    for name in link.through:
        el = link.blocks[name]
        if el.bypass:
            continue
        if isinstance(el, (DecisionFeedback, MlseDetector)):
            span = max(span, int(getattr(el, "feedback_span_ui", np.size(el.taps))))    # an analog DFE's residue too
        if isinstance(el, RxPrecodingDecoder) or getattr(el, "precodes", False):
            span = max(span, 1)
    return span


def _settling_ui(link: Link, loop) -> tuple[int, list[str]]:
    """The link's settling that a run can know, in UI, and what it is made of: the FIRs on the waveform's paths to
    fill, their spans summed along each path and the longest path's taken (a cascade's memory: the UIs before it is full see none of
    the symbols before the run; an aggressor's path its own FIRs and the through path's from where it joins, where the longest FIR alone was taken), then the longest of a training schedule's
    length, a clock recovery's lock from its model through its contract (:meth:`~linkelf.blocks.clock.base.ClockRecovery.settling_ui`, :data:`_SETTLING_TIME_CONSTANTS` time constants of the loop's
    slowest closed-loop pole at its design gain, after its start) and a slow corner's (``tau``, as many time constants): their sum,
    since a loop locks on the signal the filled FIRs give. A Live adaptation's convergence
    is not known before the run and is not counted."""
    fills, settles = [], []
    for name, el in link.blocks.items():
        if el.bypass:
            continue
        if getattr(el, "train_ui", None):
            settles.append((int(el.train_ui), f"{name}'s training of {int(el.train_ui)} UI"))
        if isinstance(el, SlowCorner):
            tau = float(el.coupling.tau_s) / el.timebase.ui_s
            settles.append((int(np.ceil(_SETTLING_TIME_CONSTANTS * tau)), f"{name}'s corner ({_SETTLING_TIME_CONSTANTS:g} tau of {tau:.4g} UI)"))
        if isinstance(el, (ConvolutionFIR, NetworkSection)):                   # its span fills with the run's own symbols
            span = int(np.ceil(np.size(el.taps) / el.timebase.samples_per_ui))
            fills.append((span, name))
    for lp in loop["loops"] if loop is not None else ():
        cdr = link.blocks.get(lp["source"])
        if isinstance(cdr, ClockRecovery):                                     # its lock from its model
            n, why = cdr.settling_ui()
            if n > 0:
                settles.append((n, why))
    if not fills and not settles:
        return 0, []
    fill = (0, "")
    if fills:
        spans = {name: n for n, name in fills}
        through = list(link.through)
        paths = [through] + [list(a.blocks) + through[through.index(a.join_before):] for a in link.aggressors
                             if a.join_before in through]
        paths += [[name] for name in spans if not any(name in q for q in paths)]           # an FIR on no path: its own span
        on = max(([(spans[b], b) for b in q if b in spans] for q in paths), key=lambda q: sum(n for n, _ in q))
        total = sum(n for n, _ in on)
        fill = (total, f"{on[0][1]}'s FIR of {on[0][0]} UI" if len(on) == 1 else
                f"the FIRs' spans of {total} UI ({', '.join(f'{b} {n} UI' for n, b in on)})")
    settle = max(settles, default=(0, ""))
    words = " after ".join(w for _, w in (settle, fill) if w)
    return fill[0] + settle[0], [words]


def _update_ui(block) -> int:
    """A loop block's update interval, UI: a clock recovery's from its model, an adapter's its own."""
    return int(block.loop_design().update_ui) if isinstance(block, ClockRecovery) else int(block.update_ui)


def _followed_share(cdr, gain, f_hz) -> list:
    """The share of a tone at each frequency of ``f_hz`` that a clock recovery's phase follows at its updates: a
    complex factor T(f), or None where its model gives none.

    T is the loop's jitter transfer at its lock, H(f) (:meth:`~linkelf.blocks.clock.base.ClockRecovery.lock_model` at the
    detector's gain ``gain``, None: as designed; :meth:`~linkelf.blocks.clock.base.LockModel.transfer`), less the hold that H holds:
    H is the phase the sampler takes at each UI, which holds update n's phase from L UI after it for its U UIs, and the lock
    report reads the phase each update writes at the update's own UI, nU. In
    :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`'s closed form H = Phi G_hold, Phi the update's phasor and
    G_hold = (1/U) sum_(k=0..U-1) exp(j omega (U floor((k - L) / U) - k)) at omega = 2 pi f / f_baud per UI, about a delay of
    L + (U - 1) / 2 UI; T = H / G_hold = Phi. (On a jitter tolerance point with a tone at F_B/150, ten times the loop's
    bandwidth, a run's recorded phases lead H by 0.38 rad and lie within 0.02 rad of Phi.)

    None for every frequency where the loop has no model at its lock (a source that is not a
    :class:`~linkelf.blocks.clock.base.ClockRecovery`, or one with no :meth:`loop_design`), where that model is unstable or has no
    bandwidth below its update rate's half, and at a frequency where T is not finite (an alias of 0 Hz on the update rate):
    :func:`_loop_drift` then takes the whole tone."""
    none = [None] * len(f_hz)
    if not isinstance(cdr, ClockRecovery):
        return none
    f_b = 1.0 / cdr.timebase.ui_s
    try:
        lm = cdr.lock_model(f_b, gain)
    except NotImplementedError:
        return none
    if not lm.stable or not np.isfinite(lm.bandwidth_hz):
        return none
    u, lat = int(lm.loop.update_ui), int(lm.loop.latency_ui)
    w = 2 * np.pi * np.asarray(f_hz, dtype=float) / f_b
    k = np.arange(u)
    hold = np.exp(1j * np.outer(w, u * np.floor((k - lat) / u) - k)).mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.asarray(lm.transfer(f_hz), dtype=complex) / hold
    return [complex(x) if np.isfinite(x) else None for x in t]


def _loop_drift(link: Link, lp: dict, ui, gain=None) -> np.ndarray:
    """The data's deterministic timing less the sampler's own that a clock recovery's phase follows, at the UIs ``ui`` (for its lock report, so that it reads the loop's tracking error): the transmitter's frequency offset and spread spectrum
    less the sampler's, summed UI by UI, as the walk's :func:`~linkelf.engines.statistical.walk.clock_rotation` signs them (0 at
    UI 0), which the loop follows by design; and of a deliberate sinusoidal jitter, each
    :class:`~linkelf.core.noise.jitter.PeriodicJitter` tone on the through path's transmitter less those on the sampler the loop
    drives, the part the loop follows: the tone A sin(2 pi f k / f_b + phi) through the loop's
    jitter transfer at its lock, read at its updates (:func:`_followed_share`: T(f), H(f) less its hold),
    |T| A sin(2 pi f k / f_b + phi + arg T), a stream of the run's own form
    (:func:`~linkelf.core.noise.streams.sine_noise_new` at the block's own symbol rate, its value k at UI k, the amplitude its peak,
    its phase at UI 0). A tone well inside the loop's bandwidth (|T| near 1) is then taken out nearly whole, and one well above it
    (|T| small) nearly not at all, so that what the loop does not follow stays in the tracking error, as it stays in the sampling
    offset, and does not spread the report's band (a tone at ten times the bandwidth, taken out whole, would put the band at its
    cap). The detector's gain is ``gain`` (the engine passes a locked or stated clock's), None: as
    designed, the live run's (a bang-bang detector's gain at its lock depends on the jitter it sees, which a live run does not
    know before its report). A sampler's tone goes through the same T: the loop sees it as it sees the data's. Where the loop has
    no model at its lock, an unstable one or one with no bandwidth, each tone is taken whole. Random, dual-Dirac,
    duty-cycle and bounded jitter are not followed and stay out; a transmitter's clip of its total offset at its
    ``max_offset_ui``, which the run counts, is not taken. With no tone the drift is the clocks' frequency offset and spread
    spectrum alone."""
    from linkelf.core.analysis.clock_path import _drift_ui
    from linkelf.core.noise.jitter import FrequencyOffset, PeriodicJitter, SpreadSpectrum
    from linkelf.core.noise.streams import noise_read, sine_noise_new

    targets = {t["target"] for t in lp.get("targets", ())}
    ppm, spread, tones = 0.0, [], []
    for name, el in link.blocks.items():
        sign = 1.0 if isinstance(el, PamTransmitter) and name in link.through else -1.0 if name in targets else 0.0
        if not sign or el.bypass:
            continue
        for lv in getattr(el, "jitter_extra", ()):
            if isinstance(lv, FrequencyOffset):
                ppm += sign * lv.ppm
            elif isinstance(lv, SpreadSpectrum):
                spread.append((sign, lv))
            elif isinstance(lv, PeriodicJitter):         # as jitter_new makes its streams: a tone of amplitude 0 makes none
                tones += [(sign, t, 1.0 / el.timebase.ui_s) for t in lv.tones if t[0]]
    ui = np.asarray(ui, dtype=np.int64)
    if not ppm and not spread and not tones or ui.size == 0:
        return np.zeros(ui.size)
    k = np.clip(ui, 0, None)
    n = int(ui.max()) + 1
    if ppm or spread:
        f_b = 1.0 / link.blocks[next(iter(targets))].timebase.ui_s
        out = _drift_ui(ppm, spread, f_b, n)[k]
    else:
        out = np.zeros(ui.size)
    shares = _followed_share(link.blocks.get(lp.get("source")), gain, [t[1][1] for t in tones]) if tones else []
    for (sign, (amp, f_hz, *ph), f_b), share in zip(tones, shares):
        phase = ph[0] if ph else 0.0                         # a stream of the run's form, read to UI n - 1
        if share is not None:                                # the part the loop follows; None: the whole tone
            amp, phase = abs(share) * amp, phase + float(np.angle(share))
        out = out + sign * noise_read(sine_noise_new(amp, f_hz, f_b, phase), n).samples[k]
    return out


def _counted_before_lock(locks: dict, first_k: int, skip_ui) -> list[str]:
    """A warning per clock recovery whose lock report finds it locked after the count began, or never: the count
    holds its acquisition, or where it slipped the UIs off its lock about its last slip."""
    out = []
    for name, r in locks.items():
        if r.lock_ui is None:
            out.append(f"{name}: its loop did not stay locked in the run ({r.slips} slip(s); its lock report, values['loops'][{name!r}]"
                       f"['lock']), so the count holds UIs off its lock; run more symbols, or look at the loop's design")
        elif r.lock_ui > first_k:
            said = "the default skip_ui" if skip_ui is None else f"skip_ui={int(skip_ui)}"
            if r.slips:                         # it slipped, then held: the count holds the slips, not only an acquisition (nit 6)
                out.append(f"{name}: its loop slipped {r.slips} time(s) in the run and held again only from UI {r.lock_ui} (its lock "
                           f"report), after the count began at UI {first_k} ({said}): the count holds the UIs off its lock about its "
                           f"last slip; give skip_ui of at least {r.lock_ui}, or look at the loop's design")
            else:
                out.append(f"{name}: its loop locked at UI {r.lock_ui} (its lock report), after the count began at UI {first_k} "
                           f"({said}): the count holds its acquisition; give skip_ui of at least {r.lock_ui}")
    return out


def _stream_ramp_ui(link: Link, states: dict) -> tuple[int, str]:
    """The longest shaped stream's ramp-in, in UI, and whose: each block's shaped Gaussian streams
    (:func:`~linkelf.core.noise.streams.shaped_streams`), each one's values before it is stationary
    (:func:`~linkelf.core.noise.streams.ramp_left`), its filter's size less one: UIs where the stream is read once per UI (a jitter
    stream, a block that gives samples, such as a :class:`~linkelf.blocks.noise.NoiseAdder` of ``kind="samples"``), samples over
    the samples per UI where it is read once per sample. A bypassed block's streams are not read (a quiet pass's noise blocks)."""
    best, who = 0, ""
    for name, st in states.items():
        el = link.loop(name)
        if getattr(el, "bypass", False):
            continue
        tb = getattr(el, "timebase", None)
        m = int(tb.samples_per_ui) if tb is not None else 1
        per_ui = getattr(el, "output_kind", None) == "samples"
        for path, s in shaped_streams(st):
            left = ramp_left(s)
            if not left:
                continue
            ui = left if per_ui or "jitter" in path else -(-left // m)
            if ui > best:
                kind = "jitter" if "jitter" in path else "noise"
                best, who = ui, f"{name}'s shaped {kind} stream fills its filter over its first {ui} UI"
    return best, who


def _clipped_jitter_notes(link: Link, clip_log: dict) -> list[str]:
    """A warning per transmitter or open-loop sampler whose jitter was clipped at its ``max_offset_ui``, with the
    UIs clipped and their fraction: the tails of its jitter beyond the limit were not applied."""
    out = []
    for name, lg in clip_log.items():
        if lg["clipped"]:
            el = link.blocks[name]
            what = "sampling offset" if isinstance(el, Sampler) else "jitter"
            out.append(f"{name}: its {what} went beyond max_offset_ui ({float(el.max_offset_ui):g} UI) in {lg['clipped']} of "
                       f"{lg['ui']} UIs ({lg['clipped'] / max(lg['ui'], 1):.3g} of them) and was clipped there, so the jitter applied "
                       "is less than declared; give the block a larger max_offset_ui")
    return out


def _keep_slips(log: dict, res) -> None:
    """A wrapping sampler's slips in one step (:class:`~linkelf.blocks.receiver.Sampler`'s ``offset_wrap``): the UIs at
    which the whole UIs taken off its offset changed, and by how many, kept in ``log["slips"]``. Nothing where it does not wrap."""
    got = res.observables.get("slips")
    if got is None:
        return
    first, steps = int(got[0]), np.asarray(got[1], dtype=np.int64)
    at = np.flatnonzero(steps)
    log.setdefault("slips", []).append(np.c_[first + at, steps[at]].astype(np.int64))


def _slip_rows(log: dict) -> np.ndarray:
    """The slips a run's log kept, rows ``(ui, step)``."""
    rows = log.get("slips") or []
    return np.concatenate(rows) if rows else np.zeros((0, 2), dtype=np.int64)


def _slip_notes(name: str, rows: np.ndarray) -> list[str]:
    """A warning for a wrapping sampler whose offset crossed the point half a UI from its phase: how often, where
    first and last, and the net whole UIs."""
    if not rows.size:
        return []
    return [f"{name}: its offset wrapped at {rows.shape[0]} UIs (from UI {int(rows[0, 0])} to {int(rows[-1, 0])}, net "
            f"{int(np.sum(rows[:, 1])):+d} UI): the sampling instant crossed the point half a UI from its phase, a cycle slip, "
            "each crossing counted (a loop's lock report counts its net slips)"]


#: the share of its variance the noise at a sampler keeps at instants between samples, below which a run says so
_KEPT_BETWEEN = 0.9


def _kept_between_samples(f_hz, psd, sample_rate_hz, interp, at=None) -> float:
    """The share of a noise's variance that reading between samples keeps: the interpolation's power response over the instants ``at``
    (fractions of a sample; None: spread evenly), over the density ``psd``."""
    u = (np.arange(16) + 0.5) / 16 if at is None else np.atleast_1d(np.asarray(at, dtype=float) % 1.0)
    rows = ([1 - u, u], [0, 1]) if interp == "linear" else (
        [-u * (u - 1) * (u - 2) / 6, (u + 1) * (u - 1) * (u - 2) / 2, -(u + 1) * u * (u - 2) / 2, (u + 1) * u * (u - 1) / 6], [-1, 0, 1, 2])
    w = 2 * np.pi * np.asarray(f_hz, dtype=float) / sample_rate_hz
    power = np.mean(np.abs(sum(c[:, None] * np.exp(1j * w * k)[None, :] for c, k in zip(*rows))) ** 2, axis=0)
    total = float(np.trapezoid(psd, f_hz))
    return float(np.trapezoid(psd * power, f_hz)) / total if total > 0 else 1.0


def _noise_between_samples_notes(link: Link) -> list[str]:
    """A warning where the noise at a sampler runs up to half the sample rate and the sampler reads between samples, which cuts it
    (the :class:`~linkelf.blocks.receiver.Sampler` page): one per run. Nothing is said where the path to the sampler is not linear."""
    from linkelf.blocks.paths import carried_psd, path_stages

    name, smp = next(((n, b) for n, b in link.blocks.items() if isinstance(b, Sampler)), (None, None))
    if smp is None:
        return []
    fraction = float(smp.phase_samples) % 1.0
    timed = smp.has_jitter or smp.timing_input
    if not timed and not fraction:
        return []
    fs = smp.timebase.samples_per_ui / smp.timebase.ui_s
    f = np.linspace(0.0, fs / 2, 1025)
    try:
        psd = carried_psd(path_stages(link)[0], f)[0]
    except (NotImplementedError, ValueError):
        return []
    kept = _kept_between_samples(f, psd, fs, smp.interp, None if timed else fraction)
    if kept >= _KEPT_BETWEEN:
        return []
    why = "a clock recovery moves its instant" if smp.timing_input else "its jitter moves its instant" if smp.has_jitter else \
        f"its phase lies {fraction:g} of a sample past the grid"
    return [f"{name}: the noise at its input runs up to half the sample rate, and it reads between samples ({why}), where its "
            f"{smp.interp} interpolation keeps {kept:.2f} of that noise's variance: the run has less noise than the sources state, and than "
            "the statistical engine takes. Band-limit the source (flat to the symbol rate, it keeps all but a few thousandths), or give a "
            "noise meant as white at the decision on the samples (NoiseAdder(kind='samples'))"]


def _edge_jitter_notes(link: Link) -> list[str]:
    """A warning per transmitter in pulse mode that is given jitter defined on edges: a duty-cycle distortion, lanes' skew
    or a driver's data-dependent jitter. Pulse mode moves each symbol's whole pulse, so an edge moves by the mean of its two
    neighbours' offsets: an even-odd offset of +-pp/2 then moves no edge (it leaves gaps and overlaps instead), and a DDJ's
    edge moves by half of what its coefficients say."""
    from linkelf.core.noise.jitter import DutyCycle, LaneSkew

    out = []
    for name, el in link.blocks.items():
        if not isinstance(el, PamTransmitter) or el.disabled or el.jitter_mode != "pulse":
            continue
        given = (["a duty-cycle distortion (DutyCycle)"] if any(isinstance(x, DutyCycle) for x in el.jitter_extra) else []) + \
                (["interleaved lanes' skew (LaneSkew)"] if any(isinstance(x, LaneSkew) for x in el.jitter_extra) else []) + \
                (["a driver's data-dependent jitter (ddj_ui)"] if el.ddj_ui else [])
        if given:
            out.append(f"{name}: {' and '.join(given)} acts on edges, and jitter_mode='pulse' moves whole pulses, an edge by the "
                       "mean of its two symbols' offsets where the transition is symmetric: a duty-cycle distortion then moves no "
                       "edge between symmetric levels (and twice its value between an outer PAM4 level and its neighbour) and a DDJ "
                       "about half; use jitter_mode='edge' for jitter defined on edges")
    return out


#: below this many samples per UI a run whose link carries jitter warns of what its grid costs
LOW_SAMPLES_PER_UI = 32
#: the grid note's pulse fit on a link with no linear path: the UI of waveform a run keeps for it at most, the
#: least it fits, the pulse's length in UI and how many of those lie before the symbol's own
_GRID_KEEP_UI = 12000
_GRID_FIT_MIN_UI = 2000
_GRID_FIT_UI = 16
_GRID_FIT_PRE_UI = 5


def _grid_probe(link: Link) -> str | None:
    """The block whose output a run keeps for the grid note: the one before the sampler, on a through path whose
    pulse the blocks' linear views do not give (a block with none: a modulator, a photodiode) and that carries a transmitter's
    jitter or a sampler that reads between samples. None: the linear path gives the pulse, or no note is due."""
    from linkelf.blocks.paths import _spanned, path_stages

    names = [n for n in link.through if not link.blocks[n].bypass]
    through = [link.blocks[n] for n in names]
    tx = next((el for el in through if isinstance(el, PamTransmitter) and el.has_jitter and not el.disabled), None)
    at = next((i for i, el in enumerate(through) if isinstance(el, Sampler)), None)
    if at is None or at == 0 or (tx is None and not (through[at].has_jitter or through[at].timing_input)):
        return None
    try:
        tb = through[0].timebase
        # whether the views give a pulse at all: over the FIRs' own span, as :func:`_grid_cost` forms it, and with no
        # PulseSpanWarning from a run that forms no statistical pulse (the span is a statistical run's)
        _spanned(path_stages(link, curves="any")[0], 1.0 / tb.ui_s, int(tb.samples_per_ui), span_ui="firs")
    except (NotImplementedError, ValueError, AttributeError, KeyError, TypeError, IndexError, ZeroDivisionError):
        return names[at - 1]
    return None


def _fitted_pulse(wave, first, symbols, n_levels: int, m: int, smp) -> tuple[np.ndarray, int | None, int]:
    """The pulse a run's own waveform holds at the sampler's input, where the link has no linear path: a least-
    squares fit of :data:`_GRID_FIT_UI` UI of pulse, :data:`_GRID_FIT_PRE_UI` of them before the symbol's own, to the symbols sent
    (:func:`~linkelf.core.signal.dsp.adapt.linear_fit_pulse`), the waveform's mean taken off and the link's delay found by
    correlation. A curve's compression is in the fit as the slope the symbols see on average. Returns the pulse for a level of
    1, the sample the sampler reads (None: its phase is not on the pulse's main lobe) and the UI fitted."""
    from linkelf.core.signal.dsp.adapt import linear_fit_pulse

    y = np.asarray(wave, dtype=float)
    lead = (-int(first)) % m                                         # to a UI boundary of the run's grid
    k0 = (int(first) + lead) // m
    n_ui = (y.size - lead) // m
    x = pam_levels(n_levels)[np.asarray(symbols[k0: k0 + n_ui]).astype(np.int64)]
    n_ui = min(n_ui, x.size)
    if n_ui < _GRID_FIT_MIN_UI:
        raise ValueError(f"the run is shorter than the {_GRID_FIT_MIN_UI} UI a pulse fit needs")
    y = y[lead: lead + n_ui * m].reshape(n_ui, m)
    y = y - y[n_ui // 4:].mean()                                     # an optical level has a mean; the start settles
    phase = int(np.argmax(y[n_ui // 4:].std(axis=0)))
    delay = symbol_delay(y[:, phase], x[:n_ui], n_ui // 2)
    start = max(delay, 0) + n_ui // 4                                # the fit's first UI: past the start's settling
    fit = linear_fit_pulse(y[start:].ravel(), x[start - delay: n_ui - delay], m, _GRID_FIT_UI, _GRID_FIT_PRE_UI)
    pulse = np.asarray(fit.pulse, dtype=float)
    if pulse[int(np.argmax(np.abs(pulse)))] < 0:
        pulse = -pulse                                               # an inverting link: the estimates are of sizes
    ui = int(round(float(smp.phase_samples))) % m                    # the sampler's phase in the UI
    rows = pulse.reshape(_GRID_FIT_UI, m)[:, ui]
    at = int(np.argmax(np.abs(rows))) * m + ui
    if abs(pulse[at]) < 0.5 * np.max(np.abs(pulse)):
        at = None
    return pulse, at, n_ui - start


def _section_dc_note(name: str, t, section) -> str:
    """A run's note of a section whose FIR's DC gain is off (:class:`~linkelf.blocks.network.SectionTruncation`). Where the cut's
    share of the response's largest gain is above the limit, the note, as it was, with the FIR against H(0)
    added where that reads otherwise. Where only the FIR against H(0) is, that, with its part from the cut and
    the rest, and why the cut's share read small."""
    cut = f"a threshold of {t.threshold:g} of the peak{f', a limit of {t.limit_ui:g} UI' if t.limit_cut else ''}"
    h0, norm, largest = section._dc_scales()
    of_cut = -t.dc_shortfall * largest / norm if norm > 0 else 0.0              # the dropped samples, in dc_error's share
    side = "over" if t.dc_error > 0 else "short"
    late = (f", the {t.unfolded_samples} samples at the record's end among them, which the fold could not take as a precursor "
            "wrapped from before time 0" if t.unfolded_samples else "")
    if abs(t.dc_shortfall) > SECTION_DC_LIMIT:
        said = (f"{name}: the cut of its impulse response ({cut}) leaves its FIR's DC gain {abs(t.dc_shortfall):.2g} of "
                f"the response's largest gain {'short' if t.dc_shortfall > 0 else 'over'}, above {SECTION_DC_LIMIT:g} (a slow "
                "tail, small sample by sample and not in sum): a constant level, and content below about 1 / (the FIR's "
                f"length, {t.length_ui:.0f} UI), read off by that share; a link that is AC coupled after the section is "
                "unaffected. A lower section_truncation_threshold or a longer section_truncation_length_ui keeps more of the "
                "response")
        if abs(abs(t.dc_error) - abs(t.dc_shortfall)) > 0.1 * abs(t.dc_shortfall):
            said += f". Against the response's H(0), {h0:.4g}, the FIR's DC gain is {abs(t.dc_error):.2g} {side}{late}"
        return said
    said = (f"{name}: its FIR's DC gain, the sum of its taps ({float(np.sum(section.taps)):.4g}), is {abs(t.dc_error):.2g} of the "
            f"response's H(0), {h0:.4g}, {side}, above {SECTION_DC_LIMIT:g}: a constant level, and content below about 1 / (the "
            f"FIR's length, {t.length_ui:.0f} UI), read {'high' if t.dc_error > 0 else 'low'} by that share; a link that is AC "
            "coupled after the section is unaffected")
    if largest > (1.0 + SECTION_DC_LIMIT) * h0 > 0:
        said += (f". The response peaks at {largest / h0:.3g} times its H(0), so the cut's share of its largest gain, "
                 f"{abs(t.dc_shortfall):.2g}, reads that many times smaller")
    cut_part = abs(of_cut) > 0.5 * SECTION_DC_LIMIT
    if cut_part:
        said += f". Of it, {of_cut:+.2g} comes from the samples the cut of its impulse response ({cut}) dropped{late}"
    rest = t.dc_error - of_cut
    if abs(rest) > 0.5 * SECTION_DC_LIMIT:
        said += (f". {'The rest' if cut_part else 'It'}, {rest:+.2g}, is the record's own: H(f) as the section's rules carry it to "
                 "DC, of which the record keeps the real part")
    if t.unfolded_samples:
        return said + (". What the fold could not take is a response the grid does not hold: more samples per UI hold it "
                       "(TimeBase.samples_per_ui; a design profile's samples_per_ui)")
    return said + (". A lower section_truncation_threshold or a longer section_truncation_length_ui keeps more of the response"
                   if cut_part else "")


def _section_half_rate_note(name: str, t, section) -> str:
    """A run's note of a section with a resonance near half the sample rate: where, how large, what it does to
    the FIR, and the fewest samples per UI that would hold it
    (:meth:`~linkelf.blocks.network.NetworkSection.half_rate_clearance`)."""
    m, f_b = int(section.timebase.samples_per_ui), 1.0 / section.timebase.ui_s
    half = 0.5 / section.timebase.dt_s
    largest, peak, at = _band_reads(*section._read_to(2.0 * half), half, f_b)[2:]
    top = (f"the top eighth of the band to half the sample rate ({(1.0 - WRAP_TAPER_FRACTION) * half / 1e9:.4g} to "
           f"{half / 1e9:.4g} GHz at {m} samples per UI)")
    said = (f"{name}: its response peaks at {peak:.3g}, at {at / 1e9:.4g} GHz, {t.peak_over_band:.3g} times the larger of its largest "
            f"up to the symbol rate and its value at twice the half rate; "
            + (f"its largest gain to the half rate, {largest:.3g}, lies in {top}" if t.half_rate_share >= 0.995 else
               f"over {top} it reaches {t.half_rate_share:.2g} of its largest gain to the half rate, {largest:.3g}, above "
               f"{SECTION_HALF_RATE_LIMIT:g}")
            + ": a resonance near the half rate, and the sample rate is too low for this section's response. Its FIR is made of "
            "H(f) up to the half rate, where the response is still large: ")
    said += (f"what rings before time 0 wraps to the record's end, and the fold could not take its {t.unfolded_samples} samples there "
             "as a precursor, so the record is used as it is, off the response at DC and near the half rate"
             if t.unfolded_samples else
             "the fold tapers the band's top eighth, which takes off the gain the response has there")
    clear = section.half_rate_clearance()
    if clear is None:
        return said + (f". No rate up to {SECTION_HALF_RATE_SEARCH} samples per UI brings it under {SECTION_HALF_RATE_LIMIT:g}: "
                       "the response does not fall from its resonance")
    return said + (f". At {clear} samples per UI the band's top eighth holds under {SECTION_HALF_RATE_LIMIT:g} of its largest gain: "
                   f"run at {clear} or more (TimeBase.samples_per_ui; a design profile's samples_per_ui)")


def _grid_cost(link: Link, n_levels: int, measured=None) -> tuple[str | None, bool]:
    """What the run's samples per UI cost its jitter and its filters: a note for the result's provenance, and
    whether to warn. ``(None, False)`` where the through path carries no transmitter jitter and its sampler neither a jitter
    nor a clock recovery's phase (a sampler timed by a loop reads between samples whether or not a jitter is declared).

    The transmitter's hold places an offset between samples by a linear blend and the sampler reads between them by its
    interpolator: :func:`~linkelf.core.analysis.sampling.hold_jitter_error` and
    :func:`~linkelf.core.analysis.sampling.interpolation_error` on the path's own pulse (its filters as the run realizes them, its
    curves left out, over its FIRs' own span, ``span_ui="firs"``, or over the span that follows the link where a delay longer than that folds back into it; no ``PulseSpanWarning`` is raised), read at the sampler's phase. Where the blocks' linear views give no pulse (a block with none: a modulator,
    a photodiode, where a curved link runs), the pulse is the one fitted to the run's own waveform at the sampler's input,
    ``measured`` (:func:`_grid_probe`'s block's output as ``(first sample, waveform, symbols sent)``; :func:`_fitted_pulse`), and
    the note says so. Rational filters run by the bilinear transform: their worst gain error up to
    f_b / 2 (:func:`~linkelf.core.operators.sampled_filters.discretization_error`). Warned below :data:`LOW_SAMPLES_PER_UI`."""
    from linkelf.blocks.paths import _is_rational, _own_sections, _spanned, _zpks, path_stages, sampling_sample
    from linkelf.blocks.stages import Filter

    through = [link.blocks[n] for n in link.through if not link.blocks[n].bypass]
    tx = next((el for el in through if isinstance(el, PamTransmitter) and el.has_jitter and not el.disabled), None)
    smp = next((el for el in through if isinstance(el, Sampler)), None)
    if tx is None and (smp is None or not (smp.has_jitter or smp.timing_input)):     # a clock recovery moves the phase too
        return None, False
    tb = through[0].timebase
    m, f_b = int(tb.samples_per_ui), 1.0 / tb.ui_s
    parts = []
    basis = ""
    try:
        at = None
        try:
            path = path_stages(link, curves="any")[0]
            # the estimate's pulse over the path's FIRs' own span, the pulse the estimate was checked on: the span
            # a statistical run follows the link over is not asked for here, nor a PulseSpanWarning raised,
            # since the time domain runs the filters themselves. Where a delay longer than that span folds the pulse back into
            # it the pulse formed is not the path's, and the estimate takes the span that follows the link
            _, pulse, ptx, span = _spanned(path, f_b, m, span_ui="firs")
            if span.left_sum >= 1.0:
                _, pulse, ptx, span = _spanned(path, f_b, m)
            if smp is not None and ptx is not None:
                at = sampling_sample(smp, ptx, 0)
                if not 0 <= at < pulse.size or abs(pulse[at]) < 0.5 * np.max(np.abs(pulse)):
                    at = None                                           # a phase the pulse does not hold: its largest sample
        except (NotImplementedError, ValueError, AttributeError, KeyError, TypeError, IndexError, ZeroDivisionError) as why:
            if measured is None or smp is None:
                raise
            pulse, at, fitted = _fitted_pulse(measured[1], measured[0], measured[2], n_levels, m, smp)
            # a block's own refusal reads as it is; anything else is a view that is not one real waveform's (an optical field)
            reason = str(why) if isinstance(why, NotImplementedError) else ("a block's linear view on this path is not of one real "
                                                                           "waveform: an optical field, a square-law detector")
            basis = (f" These are read on the pulse fitted by least squares to the run's own waveform at {smp.name}'s input "
                     f"({fitted} UI, {_GRID_FIT_UI} UI of pulse; a curve as the slope the symbols see on average), since the blocks' "
                     f"linear views give none ({reason})")
        if tx is not None:
            sigma = float(np.hypot(tx.jitter_rj_ui, tx.jitter_dd_ui))
            e = hold_jitter_error(pulse, m, sigma, n_levels=n_levels, mode=tx.jitter_mode, cursor=at)
            said = (f"{tx.name}'s jitter ({tx.jitter_mode} mode"
                    + (f", {sigma:.3g} UI RMS of random and dual-Dirac" if sigma else ", no random or dual-Dirac term") + ") is placed "
                    "between samples by a linear blend: ")
            if e.rho2_per_ui == 0.0:                                    # flat where it is read: nothing to be off by
                parts.append(said + "the pulse is flat where the sampler reads it, so at first order the offsets add no noise "
                                    "there and the grid costs none")
            else:
                said += f"each sample of its noise at the sampler is off by about {e.per_sample:.2g} of that noise's RMS"
                if sigma:
                    said += (f", {e.error_over_cursor:.2g} of the cursor ({e.error_over_eye:.2g} of an inner eye's half height; the "
                             f"noise itself {e.noise_over_cursor:.2g} of the cursor)")
                parts.append(said + f", and the noise's RMS reads about {e.rms_excess:.2g} high")
        if smp is not None and (smp.has_jitter or smp.timing_input):
            parts.append(f"{smp.name}'s {smp.interp} interpolation between samples is off by about "
                         f"{interpolation_error(pulse, m, n_levels=n_levels, interp=smp.interp, cursor=at):.2g} of the cursor")
        if basis:
            parts[-1] += "." + basis
    except (NotImplementedError, ValueError, AttributeError, KeyError, TypeError, IndexError, ZeroDivisionError) as why:
        parts.append(f"the jitter's error on this grid was not estimated ({why})")
    worst = (0.0, None)
    f = np.linspace(f_b / 64, f_b / 2, 32)
    for el in through:
        try:
            for stage in el.stages():
                if isinstance(stage, Filter) and _is_rational(stage) and not stage.slow and _own_sections(el) is None:
                    db = sum(discretization_error(z, f_b * m, f).max_mag_db for z in _zpks(stage))
                    worst = max(worst, (float(db), el.name), key=lambda x: x[0])
        except (NotImplementedError, ValueError, AttributeError, TypeError, ZeroDivisionError, FloatingPointError):
            continue
    if worst[1] is not None:
        parts.append(f"rational filters by the bilinear transform are within {worst[0]:.2g} dB of their analog gain up to f_b / 2 "
                     f"(the worst: {worst[1]})")
    note = f"{m} samples per UI: " + "; ".join(parts) + " (estimates of size, linkelf.core.analysis.sampling)"
    return note, m < LOW_SAMPLES_PER_UI


def _decision_lead_ui(link: Link) -> int:
    """The most UI the decisions can lead the symbols sent, the most negative latency a count searches.

    A sampler's ``phase_samples`` counts from the start of the run, so on a link whose own delay is shorter than the phase its UI k
    decides a later symbol than k. A causal link cannot make it decide one later than its phase (with the reach of a moving
    phase) allows: ``ceil(phase_samples / M + max_offset_ui)`` UI, and one UI more for the interpolation. 0 with no sampler.
    """
    lead = 0
    for name in link.through:
        el = link.blocks[name]
        if isinstance(el, Sampler):
            reach = float(el.max_offset_ui) if (el.has_jitter or el.timing_input) else 0.0
            lead = max(lead, int(np.ceil(float(el.phase_samples) / el.timebase.samples_per_ui + reach)) + 1)
    return lead


def _known_feedback(link: Link) -> tuple[Link, tuple]:
    """The link with each data-aided DFE's delay bound (default: the cursors of the Rx FFEs before it that are not bypassed, the delay
    of its decisions as the wiring gives it, to which a bypassed FFE adds nothing, a loop's), and
    their names; a DFE with a training schedule is data-aided until it ends."""
    through = list(link.through)
    names = tuple(n for n in through if isinstance(link.blocks[n], DecisionFeedback)
                  and (link.blocks[n].feedback == "known" or link.blocks[n].trains))
    blocks = dict(link.blocks)
    for n in names:
        if blocks[n].known_delay_ui is None:
            delay = sum(int(link.blocks[m].cursor) for m in through[: through.index(n)]
                        if isinstance(link.blocks[m], SymbolFFE) and not link.blocks[m].bypass)
            blocks[n] = dataclasses.replace(blocks[n], known_delay_ui=delay)
    return (dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=list(link.routes)), names) if names else (link, names)


def _known_notes(link: Link) -> list[str]:
    """What a run says of a data-aided DFE (``feedback="known"``) before it runs: fed the symbols sent on a lane whose
    transmitter precodes them, so its feedback is not the symbols its slicer decides."""
    through = list(link.through)
    sends = [n for n in through if "symbols" in link.blocks[n].input_kinds and getattr(link.blocks[n], "precodes", False)]
    out = []
    for n in through:
        el = link.blocks[n]
        if not (isinstance(el, DecisionFeedback) and el.feedback == "known" and not el.bypass):
            continue
        if sends:
            out.append(f"{n}: a data-aided DFE is fed the symbols sent, and {sends[0]} precodes them, so its feedback is not the symbols "
                       "its slicer decides (the precoded ones) and its decisions err where its feedback is wrong; feed it its decisions "
                       "(feedback='decisions') or run the lane without precoding")
    return out


def _fed_notes(link: Link, delay: int, ser: float) -> list[str]:
    """A warning when the last block of the through path is a data-aided DFE (``feedback="known"``, no training schedule, whose
    count :func:`_training_notes` reads) fed other symbols than those its decisions are paired with: ``delay`` is
    the count's, decision k + delay that of symbol k, which a sampler's phase past the link's own delay makes below 0, where a DFE's
    ``known_delay_ui`` cannot go."""
    last = link.through[-1]
    el = link.blocks[last]
    if not (isinstance(el, DecisionFeedback) and el.feedback == "known" and not el.trains and len(el.taps)):
        return []
    fed = int(el.known_delay_ui or 0)
    if fed == delay:
        return []
    fix = (f"give it known_delay_ui={delay}" if delay >= 0 else
           f"a DFE's known_delay_ui is not below 0, so take the sampler's phase_samples {-delay} UI earlier (the same instants)")
    pair = f"symbol k - {delay}" if delay >= 0 else f"symbol k + {-delay}"
    return [f"{last}: a data-aided DFE fed back symbol k - {fed} at slicer UI k, and this run pairs its decisions with {pair} (SER "
            f"{ser:.2g}), so its feedback was not the symbols it decides: {fix}"]


def _unrouted_clocks(link: Link) -> list[str]:
    """A warning per clock recovery on the link with no timing route from it: the time domain runs a loop only through
    its route to a ``Sampler(timing_input=True)`` in closed-loop mode, so this one is not run and the sampler takes its own phase (a
    walk takes the loop as wired)."""
    return [f"{n}: a clock recovery with no timing route is not run: the sampler takes its own phase_samples; route it "
            f"(link.add_route({n!r}, sampler, 'timing', latency_ui), the sampler with timing_input=True) and run mode='closed_loop'"
            for n, el in link.blocks.items() if isinstance(el, ClockRecovery)
            and not any(r.source == n and r.setting == "timing" for r in link.routes)]


def _decoders(link: Link) -> dict[str, str]:
    """The blocks of the through path that take the decisions of the block before them (a precoding decoder,
    :class:`~linkelf.blocks.receiver.RxPrecodingDecoder`), each with that block's name. Each comes last, right after a block that
    decides, since the engine counts the last block's decisions."""
    through = list(link.through)
    out = {}
    for i, n in enumerate(through):
        if not getattr(link.blocks[n], "takes_decisions", False):
            continue
        if i == 0 or "symbols" not in getattr(link.blocks[through[i - 1]], "observables", ()):
            raise LinkError(f"{n!r} decodes decisions, so it follows a block that decides (a DecisionFeedback, an MlseDetector)")
        if i != len(through) - 1:
            raise LinkError(f"{n!r} decodes the decisions the run counts, so it is the last block of the through path")
        out[n] = through[i - 1]
    for a in link.aggressors:
        if any(getattr(link.blocks[n], "takes_decisions", False) for n in a.blocks):
            raise LinkError(f"aggressor {a.name!r} holds a decoder of decisions: an aggressor's path makes none")
    return out


def _decisions(res, name: str) -> SettingUpdate:
    """The decisions a step of the block before ``name`` made, for ``name`` to decode."""
    sym = res.observables.get("symbols")
    if sym is None:
        raise LinkError(f"the block before {name!r} gave no decisions in a step")
    return SettingUpdate("decisions", np.asarray(sym), res.out.start)


def _precoding_note(link: Link, decoders: dict) -> list[str]:
    """A warning when the through path's transmitter precodes and its receiver does not decode, or the other way round: the
    decisions are then compared with symbols of the other kind (P802.3dj D3.3 176.7.1.2 enables each side on its own)."""
    sends = [n for n in link.through if "symbols" in link.blocks[n].input_kinds and getattr(link.blocks[n], "precodes", False)]
    decodes = [n for n in decoders if getattr(link.blocks[n], "precodes", False)]
    if bool(sends) == bool(decodes):
        return []
    said = f"{', '.join(sends)} precodes and no decoder decodes" if sends else f"{', '.join(decodes)} decodes and nothing precodes"
    return [f"precoding: {said}, so the decisions counted are not the symbols sent; enable both sides or neither"]


def _joined(parts: list) -> tuple:
    """What a run kept of one signal, (start, values), from its pieces."""
    return (parts[0][0], np.concatenate([v for _, v in parts], axis=-1)) if parts else (0, np.zeros(0))


def _keep_observed(block: str, kept: dict, res) -> None:
    """A step's observables asked for by a probe. A value with its own start, as a sampler's timing, keeps that; an array is one
    value per output. A number for the whole step has no place on the UI axis: there would be as many as there are chunks."""
    for name, parts in kept.items():
        v = res.observables.get(name)
        if isinstance(v, tuple):
            parts.append(v)
        elif np.ndim(v) == 0 and v is not None:
            raise LinkError(f"{block}.{name} is one number per step, so what a run kept of it would follow the chunk size; its loop's "
                            "updates, values['adc'] and values['dac'] hold it per update or for the run")
        elif v is not None:
            parts.append((res.out.start, np.asarray(v)))


def _has_dac(el) -> bool:
    """A Tx DAC that converts: on its own, or inside a transmitter (a bypassed one has nothing to report)."""
    return (isinstance(el, TxDac) and el.quantizer is not None) or (isinstance(el, PamTransmitter) and el.dac_on)


def _loop_blocks(link: Link) -> list[str]:
    """What runs off every path and takes part through routes: the CDR, and the adapters."""
    return sorted([n for n, el in link.blocks.items() if isinstance(el, ClockRecovery)] + list(link.adapters))


def _run_generators(link: Link, seed) -> tuple[list, dict]:
    """A run's generators, spawned from ``numpy.random.SeedSequence(seed)``: the symbol sources' (the through path's, then each
    aggressor's) and each block's by name, the blocks in name order and the loops last, so adding a CDR or an adapter leaves the rest
    as they were. A block draws its streams from its own (:meth:`~linkelf.blocks.base.Block.init_state`)."""
    loops = _loop_blocks(link)
    names = sorted(set(link.blocks) - set(loops)) + loops
    children = np.random.SeedSequence(seed).spawn(1 + len(link.aggressors) + len(names))
    rngs = [np.random.default_rng(c) for c in children]
    return rngs[: 1 + len(link.aggressors)], {n: rngs[1 + len(link.aggressors) + i] for i, n in enumerate(names)}


def _clock_loop(link: Link, r) -> str:
    """Check a CDR's wiring (route ``r``) and return the block it observes."""
    through = list(link.through)
    cdr, smp = link.loop(r.source), link.blocks[r.target]
    problems = []
    if not isinstance(cdr, ClockRecovery):
        problems.append(f"route source {r.source!r} is not a ClockRecovery")
    if not isinstance(smp, Sampler) or r.target not in through:
        problems.append(f"route target {r.target!r} is not a sampler on the through path")
    elif not smp.timing_input:
        problems.append(f"sampler {r.target!r} needs timing_input=True to take a CDR's phase")
    if problems:
        raise LinkError("closed loop cannot run:\n  - " + "\n  - ".join(problems))
    if int(r.latency_ui) != cdr.latency_ui:
        raise LinkError(f"route latency {r.latency_ui} UI differs from the CDR's latency_ui {cdr.latency_ui}")
    s_at = through.index(r.target)
    observe = cdr.observe or through[-1]
    if observe not in through[s_at + 1:]:
        raise LinkError(f"the CDR observes {observe!r}, which does not follow the sampler on the through path")
    if getattr(link.blocks[observe], "takes_decisions", False):
        raise LinkError(f"the CDR observes {observe!r}, which decodes the decisions; a CDR reads the slicer's own: give it "
                        "observe= the block that decides")
    for a in link.aggressors:
        if a.join_before in through[s_at + 1:]:
            raise LinkError(f"aggressor {a.name!r} joins after the CDR's sampler")
    if cdr.needs_edge_samples and not smp.edge_samples:
        raise LinkError(f"a {cdr.phase_detector.label} CDR needs edge samples: Sampler({r.target!r}, edge_samples=True)")
    # the decisions' delay, from the wiring: a declared value that is not it is refused, for every detector
    why = decision_delay_refusal(cdr, link, r.target, observe)
    if why:
        raise LinkError(why)
    return observe


def _bound_clock(link: Link, r, observe: str, cdr: ClockRecovery) -> ClockRecovery:
    """A clock recovery with its ``decision_delay_ui`` bound: when None, the wiring's (the Rx FFEs' cursors between its sampler and the
    block it observes, and a sequence detector's ``depth``; :func:`~linkelf.blocks.receiver.wired_decision_delay`)."""
    if cdr.decision_delay_ui is not None:
        return cdr
    return dataclasses.replace(cdr, decision_delay_ui=wired_decision_delay(link, r.target, observe))


def _no_precoder(link: Link, name: str) -> None:
    """Refuse a training schedule on ``name`` where the through path's transmitter precodes: the slicer then decides
    precoded symbols, not the transmitted ones a schedule reads."""
    sends = [n for n in link.through if "symbols" in link.blocks[n].input_kinds and getattr(link.blocks[n], "precodes", False)]
    if sends:
        raise LinkError(f"{name!r} trains on the transmitted symbols, and {sends[0]!r} precodes them, so the slicer decides other "
                        "symbols than those: a training schedule runs on a lane that does not precode")


def _trained_clock(link: Link, r, observe: str) -> ClockRecovery:
    """A clock recovery with a training schedule, its ``known_delay_ui`` bound: by default the cursors of the Rx FFEs
    between its sampler and the block it observes, and a sequence detector's ``depth`` (the delay of the decisions it reads, as a
    data-aided DFE's). Refused where the transmitted symbols are not what the slicer decides: a precoding transmitter."""
    cdr = link.blocks[r.source]
    _no_precoder(link, r.source)
    if cdr.known_delay_ui is not None:
        return cdr
    return dataclasses.replace(cdr, known_delay_ui=wired_decision_delay(link, r.target, observe))


def _trained_decisions(obs, first_ui: int, symbols, train_ui: int, delay: int, depth: int, sent) -> np.ndarray:
    """A sequence detector's decisions as its training loop reads them: those handed to the loop before ``train_ui``
    replaced by the transmitted symbols, so that the target's error is the input less the target's post-cursors times the symbols
    sent. The decision of input UI j reaches the loop at UI j + ``depth``, which reads symbol j + ``depth`` - ``delay`` there."""
    d = np.asarray(() if symbols is None else symbols).ravel().astype(np.int64)
    j0 = int(first_ui) if obs.first is None else int(obs.held_start)
    k = j0 + int(depth) + np.arange(d.size)
    train = k < int(train_ui)
    if not train.any():
        return d
    s = k[train] - int(delay)
    sent = np.concatenate(sent).astype(np.int64)
    if s[-1] >= sent.size:
        raise LinkError(f"the training of a loop on a sequence detector needs symbol {int(s[-1])}, which has not been sent")
    d[train] = np.where(s >= 0, sent[np.maximum(s, 0)], -1)
    return d


def _training_notes(link: Link, loop, delay: int, ser: float) -> list[str]:
    """A warning per training schedule whose symbols were not those of the decisions it read, as the run's count pairs
    them (``delay``: decision k + delay is that of symbol k; ``ser``, the count's ratio, says whether that pairing can be trusted). A
    schedule reads its symbols at the delay rule's alignment (the Rx FFEs' cursors, a sequence detector's depth), which misses where
    the sampler's phase is past the link's own delay (the decisions lead their symbols, a delay below 0). Only a schedule on the
    block whose decisions are counted, the last of the through path."""
    def symbol(d):
        return f"symbol k - {d}" if d >= 0 else f"symbol k + {-d}"

    last = link.through[-1]
    el, out = link.blocks[last], []
    counted = f"this run pairs its decisions with {symbol(delay)} (SER {ser:.2g}; the pairing holds only where the loop locked)"
    if isinstance(el, DecisionFeedback) and el.trains and int(el.known_delay_ui or 0) != delay:
        fix = (f"give it known_delay_ui={delay}" if delay >= 0 else
               f"a DFE's known_delay_ui is not below 0, so take the sampler's phase_samples {-delay} UI earlier (the same instants)")
        out.append(f"{last}: its training fed back {symbol(int(el.known_delay_ui or 0))} at slicer UI k, and {counted}: {fix}")
    depth = int(el.depth) if isinstance(el, MlseDetector) else 0
    for lp in loop["loops"] if loop is not None else ():
        cdr = link.blocks.get(lp["source"])
        if not isinstance(cdr, ClockRecovery) or cdr.train_ui is None or lp["observe"] != last:
            continue
        if int(cdr.known_delay_ui) != delay + depth:
            reads = f", each reaching the loop {depth} UI later" if depth else ""
            out.append(f"{lp['source']}: its training read {symbol(int(cdr.known_delay_ui))} at UI k, and {counted}{reads}: where the "
                       f"sampler's phase is past the link's own delay the decisions lead their symbols, so give it "
                       f"known_delay_ui={delay + depth}")
    return out


#: the decisions a polarity reading fits: its noiseless pass holds these and the lags the count searches
_POLARITY_FIT_UI = 1024
#: the seed of a polarity reading's own symbols and generators, never the run's
_POLARITY_SEED = 0
#: the lags about the largest correlation that a polarity reading fits by least squares: precursors and post-cursors (the pattern
#: path's span)
_POLARITY_LAGS = (32, 128)
#: the settings by which a block waits for a loop; a polarity reading's pass holds each block at its own setting instead
_LOOP_INPUTS = ("timing_input", "taps_input", "gain_input", "setting_input")


class _PolarityReading(NamedTuple):
    """How a time-domain run read its link's polarity before it ran: see :func:`_read_polarity`.

    ``device``: the decision device, the through path's last :class:`~linkelf.blocks.receiver.DecisionFeedback` or
    :class:`~linkelf.blocks.receiver.MlseDetector`. ``first``: the receiver's first digital stage, the first block after the sampler
    that is not an ADC (the device itself when nothing is between), from whose input on the DSP reads the signal negated when the link
    inverts. ``lag_ui``: the delay of the largest sample of the through path's response at the device's input (decision k of symbol
    k - ``lag_ui``, where the run's count pairs them). ``cursor_v``: that sample, V per unit of symbol level (the levels of
    :func:`~linkelf.core.operators.distributions.pam_levels`, the outer ones +-1), below 0 on a link that inverts. ``other_v``: the
    largest magnitude among the response's other samples fitted; the reading holds while it is below ``abs(cursor_v)``.
    ``residual_v``: the fit's RMS residual at the decisions, 0 to rounding on a linear link whose memory the lags hold, what a linear
    response leaves of a nonlinear one. ``inverted``: ``cursor_v`` below 0. ``symbols``: the noiseless pass's length, UI."""

    device: str
    first: str
    lag_ui: int
    cursor_v: float
    other_v: float
    residual_v: float
    inverted: bool
    symbols: int


def _decision_device(link: Link) -> tuple[str, str] | None:
    """The through path's decision device and the receiver's first digital stage (:class:`_PolarityReading`'s ``device`` and
    ``first``), or None when nothing decides after a sampler."""
    through = list(link.through)
    devices = [i for i, n in enumerate(through) if isinstance(link.blocks[n], (DecisionFeedback, MlseDetector))]
    if not devices:
        return None
    at = devices[-1]
    smp = next((i for i in range(at) if isinstance(link.blocks[through[i]], Sampler)), None)
    if smp is None:
        return None
    first = next((n for n in through[smp + 1: at] if not isinstance(link.blocks[n], AdcQuantizer)), through[at])
    return through[at], first


def _reading_link(link: Link, device: str) -> Link:
    """The through path before ``device``, every block quiet (:meth:`~linkelf.blocks.base.Block.quiet`) and at its own setting (no loop
    input), its precoder off (the reading pairs the signal with the symbols as sent; precoding maps independent, equally likely
    symbols to such symbols and changes no polarity), with the side chains into its blocks and theirs: no crosstalk, no loop, no
    adapter. A side chain that carries an aggressor's symbols is crosstalk too: the reading holds it at its first
    symbol (:func:`_symbols_held`)."""
    through = list(link.through)
    keep = through[: through.index(device)]
    fed_blocks, feeds = set(keep), {}
    while True:                                                   # the side chains into its blocks, then into theirs
        more = {k: v for k, v in link.feeds.items() if k not in feeds and k.rpartition(".")[0] in fed_blocks}
        if not more:
            break
        feeds.update(more)
        fed_blocks.update(x for chain in more.values() for x in chain)

    def held(b):
        b = b.quiet()
        if getattr(b, "precodes", False):
            b = b.with_settings(enabled=False) if isinstance(b, TxPrecoder) else b.with_settings(
                precoder=b.precoder.with_settings(enabled=False))
        changed = {a: False for a in _LOOP_INPUTS if getattr(b, a, False)}
        return dataclasses.replace(b, **changed) if changed else b

    blocks = {n: held(link.blocks[n]) for n in (*keep, *(x for chain in feeds.values() for x in chain))}
    return dataclasses.replace(link, blocks=blocks, through=tuple(keep), aggressors=[], routes=[], adapters={}, feeds=feeds,
                               feed_symbols={k: v for k, v in link.feed_symbols.items() if k in feeds}, edits=())


#: whether a run holds a side chain whose aggressor it does not have at its first symbol: the polarity reading's own run only
_HELD_SYMBOLS = contextvars.ContextVar("held_symbol_feeds", default=False)


@contextlib.contextmanager
def _symbols_held():
    """Within it, a side chain that carries the symbols of an aggressor the run's link does not have (the polarity reading's link,
    which leaves the crosstalk out) is given its first symbol throughout: held still."""
    token = _HELD_SYMBOLS.set(True)
    try:
        yield
    finally:
        _HELD_SYMBOLS.reset(token)


def _read_polarity(conf, link: Link, *, max_delay_ui: int, lead_ui: int) -> _PolarityReading | None:
    """How a time-domain run reads its link's polarity before it runs, as a receiver does in training.

    The through path up to the decision device's input (:func:`_decision_device`) runs once, noiseless and on its own, over a random
    sequence of its own seed (:data:`_POLARITY_SEED`): its blocks quiet, each at its own setting (a loop's input off, an adaptation's
    first taps), no crosstalk, so nothing is drawn from the run's random streams and the run's values do not move. The device's input,
    less its mean, is correlated with the symbols' levels at every delay the run's count searches (``-lead_ui`` to ``max_delay_ui``);
    the largest correlation's delay is where the count will pair the decisions, and the response is fitted about it by least squares
    over :data:`_POLARITY_LAGS` with a constant. Its largest sample is the cursor, and its sign the polarity. The pass runs the blocks
    themselves, so a curve (a Mach-Zehnder at its default bias, a compressing amplifier) is taken as it acts: the fit is then the best
    linear one, whose cursor has the sign of the levels' slope. ``link`` is the link as the run holds it (settled, in sections).
    None where nothing decides after a sampler."""
    found = _decision_device(link)
    if found is None:
        return None
    device, first = found
    reading = _reading_link(link, device)
    n_levels = conf.engine.n_levels if conf.engine.n_levels is not None else int(link.blocks[link.through[0]].n_levels)
    lead, reach = max(int(lead_ui), 0), max(int(max_delay_ui), 0)
    n = _POLARITY_FIT_UI + reach + lead + sum(_POLARITY_LAGS) + _decision_lead_ui(reading)
    symbols = np.random.default_rng(_POLARITY_SEED).integers(0, n_levels, n)
    with _noise_said_by_the_caller(), _symbols_held():  # a block's noise not taken is raised by the run itself, once
        r = TimeDomainEngine().run(dataclasses.replace(conf, link=reading, placed=None, settled={}),
                                   Stimulus("symbols", symbols=symbols), n, seed=_POLARITY_SEED, skip_ui=0)
    start, y = r.values["outputs"][reading.through[-1]]
    start, y = int(start), np.asarray(y, dtype=float)
    a = pam_levels(n_levels)[symbols]
    first_k = max(reach + _POLARITY_LAGS[1], start)                     # every lag's symbol is sent from here on
    ks = np.arange(first_k, min(start + y.size, n - lead - _POLARITY_LAGS[0], first_k + _POLARITY_FIT_UI))
    if ks.size < 4 * sum(_POLARITY_LAGS):
        return None
    yk = y[ks - start]
    centred = yk - yk.mean()
    lags = np.arange(-lead, reach + 1)
    corr = np.array([float(centred @ a[ks - j]) for j in lags])
    best = int(lags[int(np.argmax(np.abs(corr)))])
    window = np.arange(max(best - _POLARITY_LAGS[0], -lead), best + _POLARITY_LAGS[1] + 1)
    window = window[(ks[0] - window >= 0) & (ks[-1] - window < symbols.size)]
    cols = np.c_[a[ks[:, None] - window[None, :]], np.ones(ks.size)]
    fit, *_ = np.linalg.lstsq(cols, yk, rcond=None)
    h = fit[:-1]
    j = int(np.argmax(np.abs(h)))
    others = np.abs(np.delete(h, j))
    return _PolarityReading(device, first, int(window[j]), float(h[j]), float(others.max()) if others.size else 0.0,
                            float(np.sqrt(np.mean((cols @ fit - yk) ** 2))), bool(h[j] < 0), int(n))


def _polarity_said(p: _PolarityReading) -> str:
    """The run warning of a time-domain run that corrected its link's polarity."""
    how = (f"the largest sample of the through path's response there, {p.cursor_v:+.4g} V per unit of symbol level at a delay of "
           f"{p.lag_ui} UI, read before the run on a noiseless pass of {p.symbols} symbols of its own")
    return _polarity_note(p.device, how, negated_from=f"the input of {p.first}", figure="what it decides")


#: the mirror check: a run warns when its decisions read with the mirrored mapping, symbol s as L - 1 - s, err at less
#: than this fraction of the direct count's symbol error ratio
_MIRROR_FRACTION = 0.5


def _mirrored_note(dec, dec_start, symbols, levels, max_delay, min_delay, skip, direct) -> list[str]:
    """A warning when the decisions are mirrored against the symbols sent: the count with symbol s read as L - 1 - s, at
    its own best delay over the same span, errs at less than :data:`_MIRROR_FRACTION` of the direct count's ratio. Decisions that
    follow the symbols at the link's own error ratio e make a mirrored count err on nearly every symbol (for NRZ, at the same delay, on
    1 - e of them; at any other delay on about (L - 1) / L), so it falls below half the direct one only where most decisions are
    mirrored: a polarity read wrong, or a link that came to invert after its reading."""
    if not direct.n_symbols or not direct.symbol_errors:
        return []
    n_levels = levels.size
    mirrored = n_levels - 1 - dec
    rx = np.r_[np.zeros(dec_start), levels[mirrored]]
    delay = symbol_delay(rx, levels[symbols.astype(np.int64)], max_delay, min_delay=min_delay)
    first_k = max(skip, dec_start - delay)
    last_k = min(symbols.size, dec_start + dec.size - delay)
    if last_k <= first_k:
        return []
    count = error_count_add(error_count_new(), mirrored[first_k + delay - dec_start: last_k + delay - dec_start],
                            symbols[first_k:last_k].astype(np.int64), n_levels)
    if not count.ser < _MIRROR_FRACTION * direct.ser:
        return []
    return [f"the decisions are mirrored against the symbols sent: read as symbol L - 1 - s they err at SER {count.ser:.3g} (delay "
            f"{delay} UI), against {direct.ser:.3g} as decided, so the receiver's polarity is wrong"]


def _loop_wiring(link: Link, options: EngineOptions) -> tuple[Link, dict]:
    """Check the closed-loop wiring; returns the link with its loops bound, and how the loops run: ``loops``
    (one dict per loop: ``source``, ``kind``, ``targets`` (``target``, ``setting``, ``columns``: the part of
    the loop's output for this target), ``observe``, ``columns``: the width of its update rows), ``chain`` (the
    through path from the first target on), ``stepped`` (blocks that take a turn even with no new input:
    the targets and the sampler) and ``sampler`` (None when the chain starts after it)."""
    routes = list(link.routes)
    other = [r for r in routes if r.setting not in ("timing", "gain", "taps", "setting")]
    if other:
        raise NotImplementedError(f"closed-loop routes other than a CDR's timing, a VGA's gain, an equalizer's taps and "
                                  f"a CTLE's setting are not realized yet: {[r.setting for r in other]}")
    timing = [r for r in routes if r.setting == "timing"]
    if not routes or len(timing) > 1:
        raise LinkError(f"closed-loop mode needs a route from a loop block (at most one timing route), found "
                        f"{len(routes)} routes, {len(timing)} timing")
    blocks, adapters = dict(link.blocks), dict(link.adapters)
    loops = []

    def wired(source, setting, mine, what):
        if setting not in getattr(link.adapters.get(source), "sets", ()):
            raise LinkError(f"{setting} route source {source!r} is not {what}")
        w = link.adapters[source].wire(link, mine, options)
        adapters[source] = w.adapter
        blocks.update(w.blocks)
        loops.append(w.loop)

    for r in routes:
        if r.setting == "timing":
            lp = _one_loop(r, "timing", _clock_loop(link, r), 4)
            if isinstance(link.blocks[lp["observe"]], MlseDetector):     # each decision with its own sample
                lp["mlse"] = True
            cdr = link.blocks[r.source]
            if cdr.train_ui is not None:                                 # it reads the symbols sent while it trains
                cdr = _trained_clock(link, r, lp["observe"])
                lp["known"] = True
                if lp.get("mlse"):
                    lp["train"] = (int(cdr.train_ui), int(cdr.known_delay_ui), int(link.blocks[lp["observe"]].depth))
            blocks[r.source] = _bound_clock(link, r, lp["observe"], cdr)  # its decisions' delay from the wiring
            loops.append(lp)
        elif r.setting == "gain":
            wired(r.source, "gain", [r], "a GainControl")
        elif r.setting == "setting":
            wired(r.source, "setting", [r], "a CtleAdaptation")
    for source in sorted({r.source for r in routes if r.setting == "taps"}):
        wired(source, "taps", [r for r in routes if r.source == source], "an EqualizerAdaptation")
    new = dataclasses.replace(link, blocks=blocks, adapters=adapters, aggressors=list(link.aggressors), routes=routes)
    through = list(link.through)
    first_at = min(through.index(t["target"]) for lp in loops for t in lp["targets"])
    if any(lp.get("timing") for lp in loops):                             # the oracle reads the sampler's offsets
        first_at = min(first_at, next(i for i, n in enumerate(through) if isinstance(blocks[n], Sampler)))
    for a in link.aggressors:
        if a.join_before in through[first_at + 1:]:
            raise LinkError(f"aggressor {a.name!r} joins after {through[first_at]!r}, where the chain is stepped by a loop")
    sampler = next((n for n in through[first_at:] if isinstance(blocks[n], Sampler)), None)
    return new, {"loops": loops, "first_at": first_at, "chain": through[first_at:], "sampler": sampler,
                 "stepped": {t["target"] for lp in loops for t in lp["targets"]} | {sampler} - {None}}


class TimeDomainEngine(Engine):
    """Runs a configured link in the time domain (:class:`~linkelf.system.config.ConfiguredLink`).

    Examples
    --------
    >>> TimeDomainEngine().name
    'time_domain'
    """

    name = "time_domain"
    observables = frozenset(("symbols", "outputs", "decisions", "delay_ui", "errors", "ser", "ber", "seconds", "loops"))
    #: its runs give captures, whole pattern periods of a waveform with their symbols, which its solvers act on (:func:`~linkelf.engines.timedomain.solvers.capture_from_run`)
    produces = frozenset({"capture"})

    def objective(self):
        """The bit error ratio counted (:class:`~linkelf.engines.timedomain.objective.Ber`): what a search of runs minimizes when it
        is not told."""
        from linkelf.engines.timedomain.objective import Ber

        return Ber()

    def run(self, conf, stimulus: Stimulus, n_symbols: int, *, mode="open_loop", chunk_size="auto", seed=0, record=(), skip_ui=None,
            max_delay_ui=None) -> Result:
        """Run ``n_symbols`` UI of ``stimulus`` through a configured link.

        Parameters
        ----------
        conf : ConfiguredLink
            What :func:`~linkelf.system.config.configure` gives. Its link's through path has the first block taking
            symbols, and its aggressor paths start with their own transmitters, whose symbols come from independent seeds.
            Adjacent blocks with a two-port view run as one section, cut by the rule of the options
            (:func:`linkelf.profiles.design.section_rules`) unless the link already holds the section;
            ``record`` names a section by :attr:`~linkelf.blocks.link.NetworkSpan.section_name`.
        stimulus : Stimulus
            Pattern of the through path (aggressors use the same pattern from other seeds/starts).
        n_symbols : int
        mode : {"open_loop", "closed_loop"}
            ``"closed_loop"``: the link's loops run with chunk-delayed feedback (the CDR, and a Live
            adapter: gain control, adaptation, see the module notes); ``values["loops"]`` then holds each
            loop's updates.
        chunk_size : "auto" or int
            UI per chunk; ``"auto"``: four times the longest FIR, between 1,024 and 16,384 UI (any size gives the same result).
        seed : int
            Root seed: through and aggressor symbols and every block's random streams are spawned
            from it (``numpy.random.SeedSequence``), so a run is reproducible from (seed, link).
        record : sequence of str or Probe
            What to keep. A name: the block's output, in ``values["outputs"]`` (the last block's always is). A
            :class:`~linkelf.blocks.base.Probe` of a block's input: in ``values["inputs"]``. A probe of an observable, such as a
            sampler's ``"timing"`` and ``"edges"``: in ``values["observed"][block][name]``. Each is ``(start, values)``. A loop's
            ``"updates"`` are in ``values["loops"]`` whatever is asked. Refused: a response, which is the block's linear view, and
            an observable that is one number per step, such as ``"clipped"`` or ``"gain_db"``.
        skip_ui : int, optional
            UIs left out of error counting at the start. Default: 1,000 UI, or the link's settling where the run
            can know it and it is longer, at most half the run: a training schedule's length (``train_ui`` of a clock recovery or
            a DFE), a clock recovery's lock (five time constants of its loop's slowest closed-loop pole at its
            design gain, after its ``start_ui``, from its model through its contract,
            :meth:`~linkelf.blocks.clock.base.ClockRecovery.settling_ui`; a second-order loop's slow pole is some 4 zeta^2 times its
            proportional time constant ``update_ui / kp``, which the default took), a slow corner's five time constants, and the
            FIRs on the waveform's path (their spans in UI: until they are full they hold none of the symbols before the run),
            added to the longest of the others since a loop locks on the signal the filled FIRs give; or, where it is longer, the
            longest shaped noise or jitter stream's ramp-in (a stream shaped by an FIR of F taps starts from an empty
            filter and is stationary from its F-th value on, so F - 1 UIs where it is read once per UI, a ``jitter_sources``
            table's 4,096 at the default filter, and F - 1 samples where it is read once per sample): the larger of the two.
            What the default waited for is in the provenance's ``overrides`` where it is more than 1,000 UI, and
            a settling longer than half the run is a warning. After the run, a clock recovery's lock report
            (``values["loops"][name]["lock"]``) that finds it locked after the count began, or never, is a warning naming
            ``skip_ui``. The default does not follow the chunk size (a setting that should not
            move a result). A Live adaptation's convergence is not known before the run: give ``skip_ui``
            for it. A given value is used as given, a training schedule's UIs counted unless it skips them.
        max_delay_ui : int, optional
            Largest latency searched when aligning decisions with the transmitted symbols. Default: a quarter of
            the decisions, at most 1,024 UI, or, where the link's own delays imply more (a long FIR, a section, a fiber, the
            FFEs' taps and a sequence detector's depth, added along the through path), that latency and 64 UI, at most half the
            decisions. A delay past what was searched gives decisions that follow no symbol: the run warns when its symbol error
            ratio is within a tenth of 1 - 1 / L or the decided levels' correlation with the levels sent is under 0.2 at the
            delay found. The search also reaches below 0, as far as the sampler's ``phase_samples`` allows: the phase counts from
            the start of the run, so past the link's own delay the decisions lead the symbols.

        Returns
        -------
        Result
            ``values``: ``symbols`` (through path), ``outputs`` ({name: (start, values)}), ``noise``, the placement's
            record, with declared noise, and when the last block decides (observable ``"symbols"``): ``decisions`` (start, symbols),
            ``delay_ui`` (decision k + delay_ui is that of symbol k; below 0 where the decisions lead), ``errors``
            (:class:`~linkelf.core.analysis.measure.ErrorCount`), ``ser``, ``ber``, ``counted_from_ui`` (the first symbol counted),
            ``error_clustering`` (:class:`~linkelf.core.analysis.measure.ErrorClustering`, the count's error
            events and its dispersion, the variance over the mean of the errors counted, with errors within the memory of a DFE,
            a sequence detector or a precoder of each other taken as one event; 1 where errors stand alone, above it where
            they come in bursts, and what :func:`~linkelf.core.analysis.measure.clustered_interval` widens the count's interval
            by, since a binomial interval on a count of bursts is too narrow);
            ``seconds``; ``adc``: {ADC name: {"clipped": saturated samples, "samples": samples}}, with an
            ADC; ``dac``: {name: {"clipped": saturated UIs, "samples": UIs}}, for each transmitter or
            :class:`~linkelf.blocks.transmitter.TxDac` with a working DAC; ``sections``, with network sections:
            {section name: :class:`~linkelf.blocks.network.SectionTruncation` as a dict: its length, the threshold's
            and the limit's, and the tail energy dropped (the provenance warns when the limit cut, and when
            the FIR leaves out a null at DC, ``NetworkSection.dc_null_omitted``), the FIR's DC gain against the response's
            H(0) and how the response stands near half the sample rate (the provenance warns of a section,
            folded, whose DC gain is more than 0.01 off, either sign, and of one with a resonance near the half rate, naming
            the samples per UI that hold it)};
            ``loops``, with a loop: {cdr name: {"updates": rows (ui, error_ui, phase_ui, integral_ui),
            "clipped_ui": UIs whose sampling offset hit max_offset_ui, and where the sampler wraps its offset (``offset_wrap``) "slips_ui": rows (ui, step) of the UIs at which it wrapped, "lock": its
            :class:`~linkelf.blocks.clock.base.LockReport` (whether it locked, when, and its slips, from the updates
            with the clocks' frequency offsets and spread spectra taken out)}, Live gain control's name:
            {"updates": rows (ui, level, error, requested_db, gain_db), "vga": its VGA}, Live adaptation's
            name: {"updates": rows ``(ui, mse, *ffe, *dfe)``, "ffe", "dfe": the blocks it drives, "n_ffe", "anchor_taps":
            the taps held, "limit_violations": the taps found outside their limits (:func:`~linkelf.core.signal.dsp.adapt.tap_loop_violations`)}, Live CTLE loop's name: {"updates": rows (ui, metric, index), "ctle": its CTLE}, settled gain
            control's name: {"mode", "vga", "gain_db", "rule"}, settled adaptation's name: {"mode", "ffe", "dfe",
            "ffe_taps", "dfe_taps", "limit_violations"}, settled CTLE loop's name: {"mode", "ctle", "index"}} (record a
            loop to keep its phase, gain, taps or setting per UI in ``outputs``; a loop with several values has one
            column per UI). ``provenance``: mode, chunk size and how it was chosen, seed, exact=True, the limiting loop, the
            configuration's names, annex, methods, overrides and record (``config``), and in ``warnings`` the placement's
            assumptions and each block whose ``noise`` the run left out (only the blocks that realize noise
            themselves take it into a run: a transmitter, a sampler, an ADC, a DAC, a VGA, a noise adder), and each training
            schedule on the last block, or on a loop that observes it, whose symbols are not those its decisions are paired with;
            and, of what the run would otherwise leave out or take wrong with no word, a clock recovery
            with no timing route (not run: the sampler takes its own phase), a block's declared noise that nothing placed (a
            :class:`~linkelf.blocks.analog.Tia`'s), and a data-aided DFE fed other symbols than it decides (a lane whose transmitter
            precodes; as the last block, fed symbols the count does not pair its decisions with, where the sampler's phase is past the
            link's own delay); a polarity the receiver corrected on a link that inverts, and decisions mirrored against the symbols
            sent (the module notes).

        Raises
        ------
        TypeError
            A link that is not configured.
        ValueError
            A ``mode`` other than ``"open_loop"`` and ``"closed_loop"``, or a ``chunk_size`` below 1.
        :class:`~linkelf.blocks.link.LinkError`
            A link the run cannot take: a VGA with ``gain_input`` or a block that waits for a loop (``taps_input``,
            ``setting_input``) with no Live gain control or adaptation routed to it, a source whose levels are not the run's, an
            aggressor that does not line up with the through path where it joins, a ``record`` that asks for a response (a
            block's linear view) or names a block the link does not hold, a clock recovery whose ``decision_delay_ui`` is given and is
            not the delay of the decisions it observes as the wiring gives it (the Rx FFEs' cursors before the observed block, and a
            sequence detector's ``depth``; any detector), a training schedule, a clock recovery's or a DFE's, on a lane
            whose transmitter precodes; a number of levels that is not a power of two on a link whose last block
            decides, since the count takes each symbol as log2(L) Gray-coded bits (PAM3; refused before the first chunk; a link that ends before the decision runs); and what :meth:`Link.check <linkelf.blocks.link.Link.check>` refuses
            for the run's mode.
        NotImplementedError
            A block that keeps part of a chunk's input back: partial consumption is not supported.

        Warns
        -----
        :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`
            A block of the link holds sources in its ``noise`` that its process view does not draw (any block but a
            :class:`~linkelf.blocks.noise.NoiseAdder`, a transmitter, a DAC, a sampler, an ADC, a VGA and, a
            :class:`~linkelf.blocks.analog.Ctle`; a :class:`~linkelf.blocks.analog.TxDriver`'s ``noise``): that noise is not in
            the result. Once per block, naming it; the same text is in ``provenance.warnings``. No value changes.
        :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`
            The configured link's profile gives a sheet's transmitter jitter (``sigma_RJ``, ``A_DD``) that reaches no block: the run
            draws none of it. Raised only; ``provenance.warnings`` is as before. No value changes.
        :class:`~linkelf.core.noise.streams.StreamRampWarning`
            ``skip_ui`` is given shorter than the ramp-in of a shaped noise or jitter stream of the link: the count
            holds UIs that stream gives less than its variance. Once per run, naming the block and the ramp; raised only,
            ``provenance.warnings`` as before. The default ``skip_ui`` covers the ramp.
        :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`
            The link has no clock recovery and its transmitter, or a crosstalk path's, states jitter: it reaches the decision
            untracked, its slow part counted in full. Once per transmitter, naming it and its inputs; raised only,
            ``provenance.warnings`` as before. Not for a sheet's figure the transmitter holds, nor inside a compliance builder's own
            runs, whose transmitter states the clause's stress, already tracked. A clock recovery on the link tracks it, its stated mode
            through its design's transfer alone. No value changes.

        Notes
        -----
        What a run drops or cannot hold is said in ``provenance.warnings`` (strings; read them there). Among them: a
        transmitter's or an open-loop sampler's jitter clipped at its ``max_offset_ui``, with the UIs clipped and their
        fraction; a pulse-mode transmitter given jitter defined on edges (a duty-cycle distortion, a driver's data-dependent
        jitter); a network section whose cut drops a tail of more than 0.05 of its pulse's cursor in the sum of its UI-spaced
        magnitudes; a ``Stimulus.seed``, which no run reads; a delay that the search may not have found; and,,
        fewer than 32 samples per UI on a link that carries jitter, with what the grid costs (the same estimate is in
        ``provenance.overrides`` at any number of samples per UI, :mod:`linkelf.core.analysis.sampling`). A block's ``noise``
        that its process view does not draw (a :class:`~linkelf.blocks.analog.TxDriver`'s; a
        :class:`~linkelf.blocks.analog.Ctle` draws its own) and a declaration nothing placed are warned of too.

        Examples
        --------
        >>> from linkelf.blocks import DecisionFeedback, Link, PamTransmitter, Sampler
        >>> from linkelf.core.operators.distributions import pam_levels
        >>> from linkelf.core.types import Stimulus, TimeBase
        >>> from linkelf.profiles.design import design_profile
        >>> from linkelf.system import configure
        >>> tb = TimeBase(ui_s=1 / 26.5625e9, samples_per_ui=8)
        >>> tx = PamTransmitter("tx", tb, n_levels=2)
        >>> link = Link.chain(tx, Sampler("smp", tb, phase_samples=4.0 + tx.delay_samples), DecisionFeedback("dfe", pam_levels(2), tb))
        >>> conf = configure(link, design_profile("rx", values={"n_levels": 2}))
        >>> r = TimeDomainEngine().run(conf, Stimulus("random"), 3000, seed=1, skip_ui=100)
        >>> r.values["ser"], r.provenance.profiles, r.provenance.config.names
        (0.0, ('rx',), ('rx',))
        """
        t0 = time.perf_counter()
        if isinstance(conf, Link):
            raise TypeError("a link runs configured: configure(link, ...) first")
        if mode not in ("open_loop", "closed_loop"):
            raise ValueError('mode must be "open_loop" or "closed_loop"')
        link, options, placed = conf.link, conf.engine, conf.placed
        edits = link.edits
        spans = link.section_ends()
        link, settled_taps = settle_adaptation(link, options)
        settled = {**conf.settled, **settled_taps}
        link.check_section_ends(spans)
        # after settling, so a held setting is what the section cascades. The tail
        link = link.with_sections(rules=options.section_rules)
        link.check("time_domain", mode)
        absent = {k: v for k, v in link.feed_symbols.items() if v not in {a.name for a in link.aggressors}}
        if absent and not _HELD_SYMBOLS.get():
            raise LinkError("side chains carry the symbols of aggressors the link does not have: "
                            + ", ".join(f"{k!r} those of {v!r}" for k, v in absent.items()))
        for n, el in link.blocks.items():
            if isinstance(el, Vga) and el.gain_input and not any(r.target == n for r in link.routes):
                raise LinkError(f"VGA {n!r} has gain_input=True but no Live gain control routed to it")
            if (getattr(el, "taps_input", False) or getattr(el, "setting_input", False)) and \
                    not any(r.target == n for r in link.routes):
                raise LinkError(f"{n!r} waits for a loop (taps_input or setting_input) but no Live adaptation is routed to it")
        refused = _summer_place_refusal(link)                                 # an analog DFE reads its sampler
        if refused:
            raise LinkError(refused)
        loop = None
        unrouted = _unrouted_clocks(link)                                    # a loop that would not run, said
        known_said = _known_notes(link)
        if mode == "closed_loop" and (link.routes or not settled):
            link, loop = _loop_wiring(link, options)
        link, known_fed = _known_feedback(link)
        for n in known_fed:
            if link.blocks[n].trains:
                _no_precoder(link, n)
        decoders = _decoders(link)
        # an analog DFE at its system level takes its sampler's clock offsets and edge samples, and gives its clock recovery the
        # edges read on its summer
        summers = {n: link.through[i - 1] for i, n in enumerate(link.through)
                   if i and isinstance(link.blocks[n], AnalogDfe) and link.blocks[n].reads_sampler}
        n_symbols = int(n_symbols)
        tb = next(el.timebase for el in link.blocks.values() if getattr(el, "timebase", None) is not None)
        first = link.blocks[link.through[0]]
        n_levels = options.n_levels if options.n_levels is not None else int(first.n_levels)
        for name in (link.through[0], *(a.blocks[0] for a in link.aggressors)):
            nl = getattr(link.blocks[name], "n_levels", n_levels)
            if nl != n_levels:
                raise LinkError(f"{name!r} has {nl} levels, the run {n_levels}")
        if 1 << (int(n_levels).bit_length() - 1) != int(n_levels) and "symbols" in getattr(link.blocks[link.through[-1]], "observables", ()):
            # the count's bits are Gray-coded, log2(L) to a symbol: refused before the run, not at the count
            raise LinkError(f"the run has {n_levels} levels and its last block, {link.through[-1]!r}, decides: the count of errors takes "
                            "a power of two (each symbol log2(L) Gray-coded bits); end the through path before the decision to "
                            "run the waveform, or use 2, 4 or 8 levels")
        if chunk_size == "auto":
            n_chunk, choice = _auto_chunk_size(link), "auto"
        else:
            n_chunk, choice = int(chunk_size), "given"
            if n_chunk < 1:
                raise ValueError("chunk_size must be positive")
        # the receiver reads the link's polarity before the run, as it does in training, and corrects it: from the input
        # of its first digital stage on its DSP reads the signal negated where the link inverts; nothing changes where it does not
        wired_reach, wired_latency = _delay_reach_ui(link, n_symbols)        # the search follows the wiring
        reach = int(max_delay_ui or wired_reach)
        unread = []
        try:
            polarity = _read_polarity(conf, link, max_delay_ui=reach, lead_ui=min(_decision_lead_ui(link), reach))
        except (LinkError, ValueError, NotImplementedError) as e:          # its own pass could not run: nothing corrected, said
            polarity = None
            unread.append(f"the receiver's polarity was not read, its noiseless pass refused ({type(e).__name__}: {str(e)[:200]}), so "
                          "nothing was corrected")
        negate_at = polarity.first if polarity is not None and polarity.inverted else None

        loops = _loop_blocks(link)
        # loops draw their streams after every other block, so adding a CDR or an adapter leaves the rest as they were
        symbol_rngs, el_rng = _run_generators(link, seed)
        sources = [symbol_source_new(stimulus, n_levels, symbol_rngs[0])]
        sources += [symbol_source_new(stimulus, n_levels, symbol_rngs[1 + i], aggressor=True)
                    for i in range(len(link.aggressors))]
        # a clock recovery in its locked or stated mode: its model at the lock, built before any block draws, so its
        # copies of the transmitter's and the sampler's streams read what the run draws
        locked, locked_said = ({}, []) if loop is None else _locked_clocks(conf, link, el_rng, stimulus, seed, tb, n_levels)
        states = {n: (link.loop(n).locked_state(tb, el_rng[n], locked[n]) if n in locked else link.loop(n).init_state(tb, el_rng[n]))
                  for n in el_rng}
        ramp_ui, ramp_why = _stream_ramp_ui(link, states)       # a shaped stream's ramp-in, which the count waits
        # each block's step, found once: listing its stages builds objects, and this runs per chunk
        running = {n: link.blocks[n].runner()
                   for n in (*link.through, *(x for a in link.aggressors for x in a.blocks), *set(loops) - set(link.adapters),
                             *(x for chain in link.feeds.values() for x in chain))}
        running.update((n, a.step) for n, a in link.adapters.items())
        feed_of: dict[str, list] = {}
        for key, chain in link.feeds.items():
            target, _, side = key.rpartition(".")
            feed_of.setdefault(target, []).append((side, chain, link.feed_symbols.get(key)))
        agg_at = {a.name: i for i, a in enumerate(link.aggressors)}
        sent: dict[int, list] = {i: [] for i in range(len(link.aggressors))}     # each aggressor's last two chunks of symbols
        joins: dict[str, list[int]] = {}
        for i, a in enumerate(link.aggressors):
            joins.setdefault(a.join_before, []).append(i)

        last = link.through[-1]
        probes = [p for p in record if not isinstance(p, str)]
        if any(p.kind == "response" for p in probes):
            raise LinkError("a response is a block's linear view, read from the link: a run records signals")
        keep = {p for p in record if isinstance(p, str)} | {p.block for p in probes if p.point == "out" and p.name in _SIGNAL} | {last}
        unknown = (keep | {p.block for p in probes}) - set(el_rng)
        if unknown:
            raise LinkError(f"cannot record unknown blocks {sorted(unknown)}")
        rec = {n: [] for n in keep}
        inputs = {p.block: [] for p in probes if p.point == "in"}
        observed: dict[str, dict] = {}
        for p in probes:
            if p.point == "out" and p.name not in (*_SIGNAL, "updates"):
                observed.setdefault(p.block, {})[p.name] = []
        rec_start: dict[str, int] = {}
        grid_probe, grid_wave, grid_first = _grid_probe(link), [], []       # the sampler's input, for the grid note
        decisions, dec_start = [], None
        tx_symbols = []

        adc_log = {n: {"clipped": 0, "samples": 0} for n, el in link.blocks.items()
                   if isinstance(el, AdcQuantizer) and el.adc is not None}
        dac_log = {n: {"clipped": 0, "samples": 0} for n, el in link.blocks.items() if _has_dac(el)}
        # jitter clipped at max_offset_ui, counted at each transmitter and each sampler with jitter of its own
        clip_log = {n: {"clipped": 0, "ui": 0} for n, el in link.blocks.items()
                    if (isinstance(el, PamTransmitter) and el.has_jitter and not el.disabled)
                    or (isinstance(el, Sampler) and el.has_jitter and not el.timing_input)}

        def fed(name, chunk):
            """What the side chains into ``name`` give over the samples of ``chunk``: each runs first, its source stepped with the
            window it fills."""
            given = []
            for side, chain, of in feed_of[name]:
                if of is None:
                    x = Chunk(np.zeros(chunk.n), chunk.start, tb, "waveform", "")
                else:                                                  # an aggressor's own symbols
                    x = sent_symbols(of, chunk, f"{name}.{side}")
                for m in chain:
                    x = step(m, x).out
                given.append(SettingUpdate(side, x, chunk.start // tb.samples_per_ui, source=chain[-1]))
            return tuple(given)

        def sent_symbols(of, chunk, key):
            """The symbols aggressor ``of`` sends over the UI of ``chunk``, the input chunk of the block side chain ``key`` feeds."""
            m = tb.samples_per_ui
            if chunk.start % m or chunk.n % m:
                raise LinkError(f"side chain {key!r} carries the symbols of {of!r}, so the block it feeds takes whole UI; its input "
                                f"chunk holds samples {chunk.start} to {chunk.start + chunk.n} at {m} per UI")
            u0, n = chunk.start // m, chunk.n // m
            if of not in agg_at:                                         # the polarity reading's link: held still
                return Chunk(np.zeros(n, dtype=int), u0, tb, "symbols", "")
            held = sent[agg_at[of]]
            first = held[0][0] if held else u0
            have = np.concatenate([s for _, s in held]) if held else np.zeros(0, dtype=int)
            if u0 < first or u0 + n > first + have.size:
                raise LinkError(f"side chain {key!r} wants the symbols of {of!r} over UI {u0} to {u0 + n}, which its path sent "
                                f"{'nowhere' if not held else f'over UI {first} to {first + have.size}'}: it feeds a block "
                                "before the receiver's loop")
            return Chunk(have[u0 - first: u0 - first + n], u0, tb, "symbols", "")

        def step(name, chunk, settings=()):
            if name == negate_at:                                        # the polarity corrected
                chunk = dataclasses.replace(chunk, values=-np.asarray(chunk.values))
            if name in feed_of:
                settings = (*settings, *fed(name, chunk))
            if name in inputs and chunk.n:
                inputs[name].append((chunk.start, np.asarray(chunk.values)))
            res = running[name](chunk, states[name], settings) if settings else running[name](chunk, states[name])
            if name in observed:
                _keep_observed(name, observed[name], res)
            if res.consumed != chunk.n:
                raise NotImplementedError(f"{name!r} kept input back (consumed {res.consumed} of {chunk.n}); "
                                          "partial consumption is not supported")
            states[name] = res.state
            if name == grid_probe and res.out.n and res.out.kind == "waveform" and np.ndim(res.out.values) == 1 \
                    and sum(map(len, grid_wave)) < _GRID_KEEP_UI * tb.samples_per_ui:
                grid_first.append(res.out.start)
                grid_wave.append(np.asarray(res.out.values))
            if name in rec and (res.out.n or name not in rec_start):
                rec_start.setdefault(name, res.out.start)
                rec[name].append(np.asarray(res.out.values))
            if name in adc_log:
                adc_log[name]["clipped"] += int(res.observables["clipped"])
                adc_log[name]["samples"] += res.out.n
            if name in dac_log:
                dac_log[name]["clipped"] += int(res.observables["dac_clipped"])
                dac_log[name]["samples"] += chunk.n
            if name in clip_log:
                timing = res.observables.get("timing")                    # a sampler's offsets, one per UI it read
                clip_log[name]["clipped"] += int(res.observables.get("jitter_clipped", res.observables.get("clipped", 0)))
                clip_log[name]["ui"] += chunk.n if timing is None else int(np.size(timing[1]))
                _keep_slips(clip_log[name], res)
            return res

        loop_log, pending = {}, {}

        def sampler_gives(res) -> tuple:
            """What an analog DFE takes of its sampler's step: the clock's offsets and the edge samples, the edges
            negated where the receiver corrects the polarity, as its data samples are."""
            if res is None:
                return ()
            out = ()
            t = res.observables.get("timing")
            if t is not None and np.size(t[1]):
                out += (SettingUpdate("timing", t[1], t[0]),)
            e = res.observables.get("edges")
            if e is not None and np.size(e[1]):
                out += (SettingUpdate("edges", -np.asarray(e[1]) if negate_at is not None else e[1], e[0]),)
            return out

        def extend(lp, out):
            """What a loop has newly decided goes to its targets' next turn."""
            if out.n:
                for t in lp["targets"]:
                    v = out.values if t["columns"] is None else out.values[t["columns"]]
                    pending.setdefault(t["target"], []).append(SettingUpdate(t["setting"], v, out.start,
                                                                             source=lp["source"]))

        observers = {}                                                   # a CDR's view of a sequence detector
        if loop is not None:
            for lp in loop["loops"]:                                     # what is known before any update
                loop_log[lp["source"]] = {"updates": [], "clipped_ui": 0}
                if lp.get("mlse"):
                    el = link.blocks[lp["observe"]]
                    observers[lp["source"]] = mlse_observer_new(el.levels_v, el.taps, el.depth)
                extend(lp, step(lp["source"], Chunk(np.zeros(0), 0, tb, "samples", "V")).out)

        def receive(wave):
            """The chain from the first loop target on, stepped by the loops until the waveform is used up."""
            none = Chunk(np.zeros(0), wave.stop, tb, wave.kind, wave.unit)
            while True:
                x, moved, seen, edges, timing = wave, False, {}, None, None
                wave = none
                for name in loop["chain"]:
                    given = tuple(pending.pop(name, ()))
                    if not x.n and x.kind == "waveform" and name not in loop["stepped"]:
                        continue                                         # nothing new before the sampler
                    if name in decoders:
                        given += (_decisions(seen[decoders[name]], name),)
                    if name in summers:
                        given += sampler_gives(seen.get(summers[name]))
                    r = step(name, x, given)
                    x = r.out
                    moved = moved or x.n > 0
                    seen[name] = r
                    if name == loop["sampler"]:
                        edges = r.observables.get("edges")
                        if edges is not None and negate_at is not None:     # the DSP reads its edges negated too
                            edges = (edges[0], -np.asarray(edges[1]))
                        timing = r.observables.get("timing")
                        for lp in loop["loops"]:
                            loop_log[lp["source"]]["clipped_ui"] += int(r.observables.get("clipped", 0))
                            _keep_slips(loop_log[lp["source"]], r)        # a wrapping offset's slips
                    if name in summers and summers[name] == loop["sampler"]:
                        edges = r.observables.get("edges")                   # the edges read on its summer
                    if name == last and "symbols" in r.observables and r.out.n:
                        nonlocal_dec(r)
                for lp in loop["loops"]:
                    r = seen[lp["observe"]]
                    sym, observed = r.observables.get("symbols"), r.out
                    if lp["source"] in observers:                        # each decision with its own sample, the target's error
                        if lp.get("train") is not None:                  # its training: the symbols sent
                            sym = _trained_decisions(observers[lp["source"]], r.out.start, sym, *lp["train"], tx_symbols)
                        o = mlse_observer_chunk(observers[lp["source"]], r.out.values, r.out.start, sym)
                        observers[lp["source"]] = o.state
                        sym, observed = o.symbols, Chunk(o.y, o.first_ui, r.out.timebase, "samples", r.out.unit)
                    cs = (SettingUpdate("symbols", sym, observed.start),) if sym is not None else ()
                    if edges is not None and np.size(edges[1]):
                        cs += (SettingUpdate("edges", edges[1], edges[0]),)
                    if lp.get("input") is not None:
                        ri = seen[lp["input"]]
                        cs += (SettingUpdate("input", ri.observables["input"], ri.out.start),)
                    if "fed" in r.observables:
                        cs += (SettingUpdate("fed", r.observables["fed"], r.out.start),)
                    if lp.get("timing") and timing is not None:
                        cs += (SettingUpdate("timing", timing[1], timing[0]),)
                    c = step(lp["source"], observed, cs + tuple(pending.pop(lp["source"], ())))
                    if c.observables["updates"].size:
                        loop_log[lp["source"]]["updates"].append(c.observables["updates"])
                    extend(lp, c.out)
                if not moved:
                    return

        dec_box = {"start": None}

        def nonlocal_dec(r):
            dec_box["start"] = r.out.start if dec_box["start"] is None else dec_box["start"]
            decisions.append(np.asarray(r.observables["symbols"]))

        decided = None                                                   # the last step's result, for a decoder after it
        for k0 in range(0, n_symbols, n_chunk):
            n = min(n_chunk, n_symbols - k0)
            sources[0], sym = symbol_source_read(sources[0], n)
            tx_symbols.append(sym.astype(np.int8))
            agg_out = []
            for i, a in enumerate(link.aggressors):
                sources[1 + i], s_a = symbol_source_read(sources[1 + i], n)
                if link.feed_symbols:
                    sent[i] = [*sent[i][-1:], (k0, s_a)]
                blk = Chunk(s_a, k0, tb, "symbols", "")
                for name in a.blocks:
                    blk = step(name, blk).out
                agg_out.append(blk)
            blk = Chunk(sym, k0, tb, "symbols", "")
            for idx, name in enumerate(link.through):
                for i in joins.get(name, ()):
                    other = agg_out[i]
                    if other.kind != blk.kind or other.start != blk.start or other.n != blk.n:
                        raise LinkError(f"aggressor {link.aggressors[i].name!r} does not line up with the through "
                                        f"path before {name!r}: {other.kind} {other.start}+{other.n} vs "
                                        f"{blk.kind} {blk.start}+{blk.n}")
                    blk = Chunk(np.asarray(blk.values, dtype=float) + other.values, blk.start, tb, blk.kind, blk.unit)
                if loop is not None and idx == loop["first_at"]:
                    for lp in loop["loops"]:
                        if lp.get("known"):
                            pending.setdefault(lp["source"], []).append(SettingUpdate("known", sym, k0))
                    for n in known_fed:
                        if n in loop["chain"]:
                            pending.setdefault(n, []).append(SettingUpdate("known", sym, k0))
                    receive(blk)
                    break
                given = (SettingUpdate("known", sym, k0),) if name in known_fed else ()
                if name in decoders:                                   # the decisions of the block before it
                    given += (_decisions(decided, name),)
                if name in summers:                                    # its sampler's clock and edges
                    given += sampler_gives(decided)
                res = step(name, blk, given)
                decided = res
                blk = res.out
                if name == last and "symbols" in res.observables:
                    dec_start = res.out.start if dec_start is None else dec_start
                    decisions.append(np.asarray(res.observables["symbols"]))
        if loop is not None:
            dec_start = dec_box["start"]

        symbols = np.concatenate(tx_symbols) if tx_symbols else np.zeros(0, np.int8)
        values = {"symbols": symbols,
                  "outputs": {nm: (rec_start.get(nm, 0), np.concatenate(v, axis=-1) if v else np.zeros(0))
                              for nm, v in rec.items()}}
        unrealized = _unrealized_noise(link)                 # a block's noise no process view draws: said here and raised
        _warn_noise_not_taken(unrealized)
        if not _SAID_BY_THE_CALLER.get():                    # a sheet's jitter on no block, raised only
            warn_sheet_jitter(conf)
            warn_untracked_jitter(conf)                       # a transmitter's jitter untracked: no clock recovery
        warnings, notes = (list(placed.warnings) if placed is not None else []) + unrealized + _shaper_notes(link), []
        warnings += _precoding_note(link, decoders)
        warnings += unrouted + known_said + _unplaced_block_noise(link)        # what a run leaves out with no other word
        warnings += _summer_notes(link)                                       # an analog DFE's taps past its tap DAC
        warnings += unread
        warnings += _clipped_jitter_notes(link, clip_log) + _edge_jitter_notes(link) + _noise_between_samples_notes(link)       # dropped with no other word
        for name, lg in clip_log.items():                                   # an open-loop sampler whose offset wraps
            if "slips" in lg:
                warnings += _slip_notes(name, _slip_rows(lg))
        measured = (grid_first[0], np.concatenate(grid_wave), symbols) if grid_wave else None
        grid_note, grid_warn = _grid_cost(link, n_levels, measured)                         # what the samples per UI cost
        if grid_note is not None:
            notes.append(grid_note)
            if grid_warn:
                warnings.append(f"{grid_note}: below {LOW_SAMPLES_PER_UI} samples per UI a link with jitter is coarse; run at "
                                f"{LOW_SAMPLES_PER_UI} or more (TimeBase.samples_per_ui; a design profile's samples_per_ui) where the "
                                "jitter's noise decides the result")
        if stimulus.seed is not None:
            warnings.append(f"Stimulus.seed ({stimulus.seed}) is not read: a run's symbols and noise come from run(seed=...), "
                            f"here {int(seed)}; set that instead")
        if negate_at is not None:                                           # the polarity it corrected
            warnings.append(_polarity_said(polarity))
        if inputs:
            values["inputs"] = {n: _joined(v) for n, v in inputs.items()}
        if observed:
            values["observed"] = {n: {k: _joined(v) for k, v in kept.items()} for n, kept in observed.items()}
        if placed is not None:
            values["noise"] = list(placed.record)
        sections = {n: el.truncation for n, el in link.blocks.items() if isinstance(el, NetworkSection)}
        if sections:
            values["sections"] = {n: t._asdict() for n, t in sections.items()}
        warnings += [f"{n}: the length limit of {t.limit_ui:g} UI cut the impulse response, {t.threshold_length_ui:.0f} UI at a "
                     f"threshold of {t.threshold:g}: {t.dropped_energy:.3g} of its energy dropped ({t.dropped_db:.1f} dB); "
                     "raise section_truncation_length_ui to keep the tail"
                     for n, t in sections.items() if t.limit_cut]
        warnings += [f"{n}: the cut of its impulse response (a threshold of {t.threshold:g} of the peak"
                     f"{f', a limit of {t.limit_ui:g} UI' if t.limit_cut else ''}) drops a tail whose UI-spaced samples sum to "
                     f"{t.dropped_abs_sum:.3g} of its pulse's cursor in magnitude ({t.dropped_rms:.3g} RMS), above "
                     f"{SECTION_TAIL_LIMIT:g}: ISI the run leaves out; give the profile a lower section_truncation_threshold to keep it"
                     for n, t in sections.items() if t.dropped_abs_sum > SECTION_TAIL_LIMIT]
        warnings += [f"{n}: its response has content above the threshold of {t.threshold:g} of the peak {t.late_ui:.0f} UI into "
                     "its record (1 / f_step long), in the record's second half"
                     + (f", {t.unfolded_samples} samples of it at the record's end that were not folded as a precursor wrapped "
                        "from before time 0 (too long or too large for one, or not clear of the content before them), so the "
                        "record is used as it is" if t.unfolded_samples else "")
                     + ": an echo that long, a spur of a measured file, or a response the record does not hold. The FIR keeps "
                     f"it as taps ({t.length_ui:.0f} UI); a higher section_truncation_threshold or a "
                     "section_truncation_length_ui drops it, a finer frequency step gives a response room to end"
                     for n, t in sections.items() if t.late_ui > 0 and link.blocks[n].wrapped_precursor == "fold"]
        folds = {n: t for n, t in sections.items() if link.blocks[n].wrapped_precursor == "fold"}
        warnings += [_section_dc_note(n, t, link.blocks[n]) for n, t in folds.items()
                     if abs(t.dc_shortfall) > SECTION_DC_LIMIT or abs(t.dc_error) > SECTION_DC_LIMIT]
        warnings += [_section_half_rate_note(n, t, link.blocks[n]) for n, t in folds.items()
                     if t.half_rate_share > SECTION_HALF_RATE_LIMIT and t.peak_over_band > SECTION_RESONANCE_OVER_BAND]
        cornered = any(isinstance(el, SlowCorner) for el in link.blocks.values())           # the corner is on the link: a stated one runs
        warnings += [f"{n}: {_DC_NULL_NOTE}" for n, el in link.blocks.items() if isinstance(el, NetworkSection) and el.dc_null_omitted and not cornered]
        warnings += [f"{n}: {_DC_SHELF_NOTE}" for n, el in link.blocks.items()
                     if isinstance(el, NetworkSection) and el.dc_shelf is not None and not el.states_ac_coupling]
        if adc_log:
            values["adc"] = adc_log
        if dac_log:
            values["dac"] = dac_log
        if loop is not None:
            said, noted = _loop_warnings(link, loop["loops"])
            warnings += said + locked_said
            notes += noted
        if loop is not None or settled:
            values["loops"] = dict(settled)
        locks = {}
        warnings += [limit_warning(n, s["limit_violations"]) for n, s in settled.items() if s.get("limit_violations")]
        for lp in loop["loops"] if loop is not None else ():
            lg, src = loop_log[lp["source"]], lp["source"]
            rows = np.concatenate(lg["updates"]) if lg["updates"] else np.zeros((0, lp["columns"]))
            if src in link.adapters:
                values["loops"][src], said = link.adapters[src].report(lp, rows, states[src])
                warnings += said
                continue
            values["loops"][src] = {"updates": rows, "clipped_ui": lg["clipped_ui"]}
            if "slips" in lg:                                                    # the sampler's offset wraps
                values["loops"][src]["slips_ui"] = _slip_rows(lg)
                warnings += _slip_notes(lp["targets"][0]["target"], values["loops"][src]["slips_ui"])
            if isinstance(link.blocks.get(src), ClockRecovery) and rows.size:      # whether it locked, when, its slips
                drift = _loop_drift(link, lp, rows[:, 0], gain=locked[src].gain if src in locked else None)
                locks[src] = link.blocks[src].lock_report(rows, drift_ui=drift)
                values["loops"][src]["lock"] = locks[src]
            if src in locked:                                                    # its model at the lock
                values["loops"][src]["locked"] = locked[src].report
            if lg["clipped_ui"]:
                warnings.append(f"{lp['targets'][0]['target']}: the sampling offset reached max_offset_ui in {lg['clipped_ui']} UIs "
                                "(clipped); give the sampler a larger max_offset_ui")
        if decisions:
            dec = np.concatenate(decisions).astype(np.int64)
            levels = pam_levels(n_levels)
            rx = np.r_[np.zeros(dec_start), levels[dec]]                 # rx[j]: decision for UI j
            # the search follows the wiring: to the latency the link's own delays imply where that is past the
            # 1,024 UI (a quarter of the decisions at most) searched before, never past half the decisions
            floor = min(1024, max(1, rx.size // 4))
            max_delay = int(max_delay_ui or max(floor, min(wired_latency + _DELAY_MARGIN_UI, max(1, rx.size // 2))))
            # decisions lead the symbols where a sampler's phase is past the link's own delay: a negative latency, searched as far
            # as the phase allows; a delay of 0 or more is found as before
            sent_levels = levels[symbols.astype(np.int64)]
            delay = symbol_delay(rx, sent_levels, max_delay, min_delay=-min(_decision_lead_ui(link), max_delay))
            if max_delay_ui is None and wired_latency + _DELAY_MARGIN_UI > max(floor, rx.size // 2):
                warnings.append(f"the link's own delays imply a latency of about {wired_latency} UI, and the delay search reached "
                                f"{max_delay} UI (half the decisions): the delay found, {delay} UI, may not be the link's; run more "
                                "symbols or give max_delay_ui")
            if skip_ui is not None:
                skip = int(skip_ui)
                if skip < ramp_ui and not _SAID_BY_THE_CALLER.get():     # a stated skip shorter than a stream's ramp
                    _warn.warn(f"skip_ui {skip} is shorter than the ramp-in of a shaped stream: {ramp_why}, so the count holds UIs "
                               f"that stream gives less than its variance; skip {ramp_ui} UI or more, or leave skip_ui to its "
                               "default, which covers it", StreamRampWarning, stacklevel=2)
            else:
                # the default skip does not follow the chunk size: 1,000 UI, or the link's settling the run can
                # know (the FIRs' fill and then a training schedule, a clock recovery's lock or a slow corner), or a shaped
                # stream's ramp-in, the larger, at most half the run
                settle, why = _settling_ui(link, loop)
                if ramp_ui > settle:
                    settle, why = ramp_ui, [ramp_why]
                if settle > max(_SKIP_FLOOR_UI, symbols.size // 2):
                    half = max(_SKIP_FLOOR_UI, symbols.size // 2)
                    warnings.append(f"the link's settling, {settle} UI ({why[0]}), is longer than half the run: the count starts at "
                                    f"UI {half} and holds some of the settling; run more symbols or give skip_ui")
                    settle = half
                skip = max(_SKIP_FLOOR_UI, settle)
                if skip > _SKIP_FLOOR_UI:
                    notes.append(f"skip_ui {skip} by default: {why[0]}")
            first_k = max(skip, dec_start - delay)
            last_k = min(symbols.size, dec_start + dec.size - delay)
            warnings += _counted_before_lock(locks, first_k, skip_ui)
            count = error_count_new()
            clustering = None
            if last_k > first_k:
                counted, sent = dec[first_k + delay - dec_start: last_k + delay - dec_start], symbols[first_k:last_k].astype(np.int64)
                count = error_count_add(count, counted, sent, n_levels)
                # how the errors cluster: their events and dispersion, for an interval that holds
                clustering = error_clustering(counted, sent, span_ui=_feedback_span_ui(link))
                # decisions that do not follow the symbols: the delay was not found, or the eye is closed
                rho = alignment_correlation(rx, sent_levels, delay)
                blind = 1.0 - 1.0 / n_levels
                if abs(rho) < _WEAK_CORRELATION or count.ser >= _BLIND_SER_FRACTION * blind:
                    warnings.append(f"the decisions barely follow the symbols sent: SER {count.ser:.3g} (decisions that follow none "
                                    f"give {blind:.3g}), correlation {rho:.2g} at the delay found, {delay} UI, searched to {max_delay} "
                                    f"UI (the link's own delays imply about {wired_latency} UI): either the delay was not found "
                                    "(give max_delay_ui) or the eye is closed")
            else:
                warnings.append("no decisions left to count after skip_ui")
            warnings += _training_notes(link, loop, delay, count.ser)
            warnings += _fed_notes(link, delay, count.ser)
            # decisions mirrored against the symbols sent, whatever the reading said
            warnings += _mirrored_note(dec, dec_start, symbols, levels, max_delay, -min(_decision_lead_ui(link), max_delay), skip, count)
            values.update(decisions=(dec_start, dec), delay_ui=delay, errors=count, ser=count.ser, ber=count.ber,
                          counted_from_ui=first_k)
            if clustering is not None:
                values["error_clustering"] = clustering
        if edits:
            warnings.append(f"the link was edited, so this run makes no compliance claim: {'; '.join(edits)}")
        values["seconds"] = time.perf_counter() - t0
        prec = conf.record  # copied into the result; nothing here reads it to decide
        prov = Provenance(engine="time_domain", profiles=prec.names, seeds=(int(seed),), mode=mode,
                          chunk_ui=n_chunk, chunk_choice=choice, exact=True,
                          limiting_loop="; ".join(f"{lp['source']} (update {_update_ui(link.loop(lp['source']))} "
                                                  f"UI, latency {link.loop(lp['source']).latency_ui} UI)"
                                                  for lp in loop["loops"]) if loop is not None else None,
                          validated_against=VALIDATED_AGAINST,
                          linkelf_version=_linkelf_version(), warnings=tuple(warnings), overrides=prec.overrides + tuple(notes),
                          annex=prec.annex, methods=prec.methods, config=prec)
        return Result(values=values, budget={}, provenance=prov)
