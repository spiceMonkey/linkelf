"""The time-domain engine, open-loop mode: the link's process views run chunk by chunk.

The engine runs a configured link (:func:`~linkelf.system.config.configure`): it reads the blocks and resolved options, and
no profile. Each block runs from its declared stages: the stage that holds its code is found once per run
(:meth:`~linkelf.blocks.base.Block.runner`).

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
:class:`~linkelf.blocks.receiver.ClockRecovery`, routed to a ``Sampler(timing_input=True)`` by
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
not bypassed, a bypassed one passing its input and delaying nothing (the rule a clock recovery loop follows too).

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

import dataclasses
import time
from importlib.metadata import PackageNotFoundError, version
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.analysis.measure import error_count_add, error_count_new, symbol_delay
from linkelf.core.noise.phase_noise import shaper_note
from linkelf.core.signal.dsp.cdr import mlse_observer_chunk, mlse_observer_new
from linkelf.core.types import Chunk, SettingUpdate, Stimulus
from linkelf.blocks.gain import Vga
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import SlowCorner
from linkelf.blocks.network import _DC_NULL_NOTE, _DC_SHELF_NOTE, NetworkSection
from linkelf.blocks.noise import NoiseAdder, _unplaced_block_noise
from linkelf.blocks.receiver import (AdcQuantizer, ClockRecovery, DecisionFeedback, MlseDetector, Sampler, SymbolFFE,
                                     decision_delay_refusal, wired_decision_delay)
from linkelf.blocks.transmitter import PamTransmitter, TxDac
from linkelf.blocks.tx_dsp import TxPrecoder
from linkelf.engines.adapters import limit_warning, _loop_warnings, _one_loop, settle_adaptation
from linkelf.engines.base import Engine, EngineOptions, Provenance, Result, _polarity_note
from linkelf.engines.timedomain import solvers as _solvers  # noqa: F401  (registers the reference equalizers)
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

#: the blocks whose process view realizes what their ``noise`` declares; on any other block it reaches no run
_REALIZES_NOISE = (AdcQuantizer, NoiseAdder, PamTransmitter, Sampler, TxDac, Vga)


def _unrealized_noise(link: Link) -> list[str]:
    """A warning per block whose ``noise`` this run leaves out. Each source could be realized, as a declaration or by
    a :class:`~linkelf.blocks.noise.NoiseAdder`, so this is a warning and not a refusal."""
    return [f"{n}: its process view does not realize the noise it declares ({', '.join(s.source_id for s in el.noise)}), "
            "so this run leaves it out; give it to run(noise=...) or a NoiseAdder"
            for n, el in link.blocks.items() if getattr(el, "noise", ()) and not isinstance(el, _REALIZES_NOISE)]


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
        taps = getattr(el, "taps", None)
        if taps is not None and getattr(el, "timebase", None) is not None:
            longest = max(longest, int(np.ceil(np.size(taps) / el.timebase.samples_per_ui)))
    return int(np.clip(4 * longest, 1024, 16384))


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
    walk takes the loop as wired, and the pattern path refuses it)."""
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
    as they were. A block draws its streams from its own (:meth:`~linkelf.blocks.base.Block.init_state`), so the statistical engine's
    pattern path reads from here the draws its noiseless pass takes (a reflection's random phase)."""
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
    if cdr.detector == "bb" and not smp.edge_samples:
        raise LinkError(f"a bang-bang CDR needs edge samples: Sampler({r.target!r}, edge_samples=True)")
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
    symbols to such symbols and changes no polarity), with the side chains into its blocks: no crosstalk, no loop, no adapter."""
    through = list(link.through)
    keep = through[: through.index(device)]
    feeds = {k: v for k, v in link.feeds.items() if k.rpartition(".")[0] in keep}

    def held(b):
        b = b.quiet()
        if getattr(b, "precodes", False):
            b = b.with_settings(enabled=False) if isinstance(b, TxPrecoder) else b.with_settings(
                precoder=b.precoder.with_settings(enabled=False))
        changed = {a: False for a in _LOOP_INPUTS if getattr(b, a, False)}
        return dataclasses.replace(b, **changed) if changed else b

    blocks = {n: held(link.blocks[n]) for n in (*keep, *(x for chain in feeds.values() for x in chain))}
    return dataclasses.replace(link, blocks=blocks, through=tuple(keep), aggressors=[], routes=[], adapters={}, feeds=feeds, edits=())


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
            UIs left out of error counting at the start (default: the chunk size, at least 1,000). A training schedule's UIs are
            counted unless this skips them.
        max_delay_ui : int, optional
            Largest latency searched when aligning decisions with the transmitted symbols (default a quarter of the decisions, at
            most 1,024 UI). The search also reaches below 0, as far as the sampler's ``phase_samples`` allows: the phase counts from
            the start of the run, so past the link's own delay the decisions lead the symbols.

        Returns
        -------
        Result
            ``values``: ``symbols`` (through path), ``outputs`` ({name: (start, values)}), ``noise``, the placement's
            record, with declared noise, and when the last block decides (observable ``"symbols"``): ``decisions`` (start, symbols),
            ``delay_ui`` (decision k + delay_ui is that of symbol k; below 0 where the decisions lead), ``errors``
            (:class:`~linkelf.core.analysis.measure.ErrorCount`), ``ser``, ``ber``, ``counted_from_ui`` (the first symbol counted);
            ``seconds``; ``adc``: {ADC name: {"clipped": saturated samples, "samples": samples}}, with an
            ADC; ``dac``: {name: {"clipped": saturated UIs, "samples": UIs}}, for each transmitter or
            :class:`~linkelf.blocks.transmitter.TxDac` with a working DAC; ``sections``, with network sections:
            {section name: :class:`~linkelf.blocks.network.SectionTruncation` as a dict: its length, the threshold's
            and the limit's, and the tail energy dropped (the provenance warns when the limit cut, and when
            the FIR leaves out a null at DC, ``NetworkSection.dc_null_omitted``)};
            ``loops``, with a loop: {cdr name: {"updates": rows (ui, error_ui, phase_ui, integral_ui),
            "clipped_ui": UIs whose sampling offset hit max_offset_ui}, Live gain control's name:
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
            whose transmitter precodes; and what :meth:`Link.check <linkelf.blocks.link.Link.check>` refuses for the
            run's mode.
        NotImplementedError
            A block that keeps part of a chunk's input back: partial consumption is not supported.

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
        for n, el in link.blocks.items():
            if isinstance(el, Vga) and el.gain_input and not any(r.target == n for r in link.routes):
                raise LinkError(f"VGA {n!r} has gain_input=True but no Live gain control routed to it")
            if (getattr(el, "taps_input", False) or getattr(el, "setting_input", False)) and \
                    not any(r.target == n for r in link.routes):
                raise LinkError(f"{n!r} waits for a loop (taps_input or setting_input) but no Live adaptation is routed to it")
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
        n_symbols = int(n_symbols)
        tb = next(el.timebase for el in link.blocks.values() if getattr(el, "timebase", None) is not None)
        first = link.blocks[link.through[0]]
        n_levels = options.n_levels if options.n_levels is not None else int(first.n_levels)
        for name in (link.through[0], *(a.blocks[0] for a in link.aggressors)):
            nl = getattr(link.blocks[name], "n_levels", n_levels)
            if nl != n_levels:
                raise LinkError(f"{name!r} has {nl} levels, the run {n_levels}")
        if chunk_size == "auto":
            n_chunk, choice = _auto_chunk_size(link), "auto"
        else:
            n_chunk, choice = int(chunk_size), "given"
            if n_chunk < 1:
                raise ValueError("chunk_size must be positive")
        # the receiver reads the link's polarity before the run, as it does in training, and corrects it: from the input
        # of its first digital stage on its DSP reads the signal negated where the link inverts; nothing changes where it does not
        reach = int(max_delay_ui or min(1024, max(1, n_symbols // 4)))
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
        states = {n: link.loop(n).init_state(tb, el_rng[n]) for n in el_rng}
        # each block's step, found once: listing its stages builds objects, and this runs per chunk
        running = {n: link.blocks[n].runner()
                   for n in (*link.through, *(x for a in link.aggressors for x in a.blocks), *set(loops) - set(link.adapters),
                             *(x for chain in link.feeds.values() for x in chain))}
        running.update((n, a.step) for n, a in link.adapters.items())
        feed_of: dict[str, list] = {}
        for key, chain in link.feeds.items():
            target, _, side = key.rpartition(".")
            feed_of.setdefault(target, []).append((side, chain))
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
        decisions, dec_start = [], None
        tx_symbols = []

        adc_log = {n: {"clipped": 0, "samples": 0} for n, el in link.blocks.items()
                   if isinstance(el, AdcQuantizer) and el.adc is not None}
        dac_log = {n: {"clipped": 0, "samples": 0} for n, el in link.blocks.items() if _has_dac(el)}

        def fed(name, chunk):
            """What the side chains into ``name`` give over the samples of ``chunk``: each runs first, its source stepped with the
            window it fills."""
            given = []
            for side, chain in feed_of[name]:
                x = Chunk(np.zeros(chunk.n), chunk.start, tb, "waveform", "")
                for m in chain:
                    x = step(m, x).out
                given.append(SettingUpdate(side, x, chunk.start // tb.samples_per_ui, source=chain[-1]))
            return tuple(given)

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
            if name in rec and (res.out.n or name not in rec_start):
                rec_start.setdefault(name, res.out.start)
                rec[name].append(np.asarray(res.out.values))
            if name in adc_log:
                adc_log[name]["clipped"] += int(res.observables["clipped"])
                adc_log[name]["samples"] += res.out.n
            if name in dac_log:
                dac_log[name]["clipped"] += int(res.observables["dac_clipped"])
                dac_log[name]["samples"] += chunk.n
            return res

        loop_log, pending = {}, {}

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
        warnings, notes = (list(placed.warnings) if placed is not None else []) + _unrealized_noise(link) + _shaper_notes(link), []
        warnings += _precoding_note(link, decoders)
        warnings += unrouted + known_said + _unplaced_block_noise(link)        # what a run leaves out with no other word
        warnings += unread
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
            warnings += said
            notes += noted
        if loop is not None or settled:
            values["loops"] = dict(settled)
        warnings += [limit_warning(n, s["limit_violations"]) for n, s in settled.items() if s.get("limit_violations")]
        for lp in loop["loops"] if loop is not None else ():
            lg, src = loop_log[lp["source"]], lp["source"]
            rows = np.concatenate(lg["updates"]) if lg["updates"] else np.zeros((0, lp["columns"]))
            if src in link.adapters:
                values["loops"][src], said = link.adapters[src].report(lp, rows, states[src])
                warnings += said
                continue
            values["loops"][src] = {"updates": rows, "clipped_ui": lg["clipped_ui"]}
            if lg["clipped_ui"]:
                warnings.append(f"{lp['targets'][0]['target']}: the sampling offset reached max_offset_ui in {lg['clipped_ui']} UIs "
                                "(clipped); give the sampler a larger max_offset_ui")
        if decisions:
            dec = np.concatenate(decisions).astype(np.int64)
            levels = pam_levels(n_levels)
            rx = np.r_[np.zeros(dec_start), levels[dec]]                 # rx[j]: decision for UI j
            max_delay = int(max_delay_ui or min(1024, max(1, rx.size // 4)))
            # decisions lead the symbols where a sampler's phase is past the link's own delay: a negative latency, searched as far
            # as the phase allows; a delay of 0 or more is found as before
            delay = symbol_delay(rx, levels[symbols.astype(np.int64)], max_delay,
                                 min_delay=-min(_decision_lead_ui(link), max_delay))
            skip = int(skip_ui if skip_ui is not None else max(1000, n_chunk))
            first_k = max(skip, dec_start - delay)
            last_k = min(symbols.size, dec_start + dec.size - delay)
            count = error_count_new()
            if last_k > first_k:
                count = error_count_add(count, dec[first_k + delay - dec_start: last_k + delay - dec_start],
                                        symbols[first_k:last_k].astype(np.int64), n_levels)
            else:
                warnings.append("no decisions left to count after skip_ui")
            warnings += _training_notes(link, loop, delay, count.ser)
            warnings += _fed_notes(link, delay, count.ser)
            # decisions mirrored against the symbols sent, whatever the reading said
            warnings += _mirrored_note(dec, dec_start, symbols, levels, max_delay, -min(_decision_lead_ui(link), max_delay), skip, count)
            values.update(decisions=(dec_start, dec), delay_ui=delay, errors=count, ser=count.ser, ber=count.ber,
                          counted_from_ui=first_k)
        if edits:
            warnings.append(f"the link was edited, so this run makes no compliance claim: {'; '.join(edits)}")
        values["seconds"] = time.perf_counter() - t0
        prec = conf.record  # copied into the result; nothing here reads it to decide
        prov = Provenance(engine="time_domain", profiles=prec.names, seeds=(int(seed),), mode=mode,
                          chunk_ui=n_chunk, chunk_choice=choice, exact=True,
                          limiting_loop="; ".join(f"{lp['source']} (update {link.loop(lp['source']).update_ui} "
                                                  f"UI, latency {link.loop(lp['source']).latency_ui} UI)"
                                                  for lp in loop["loops"]) if loop is not None else None,
                          validated_against=VALIDATED_AGAINST,
                          linkelf_version=_linkelf_version(), warnings=tuple(warnings), overrides=prec.overrides + tuple(notes),
                          annex=prec.annex, methods=prec.methods, config=prec)
        return Result(values=values, budget={}, provenance=prov)
