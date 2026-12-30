"""The block contract.

A block is defined once and offers the views it lists in ``views``, each one optional:

- **linear view**: a complex frequency response on a given frequency grid, plus the noise sources
  the block adds. Nonlinear blocks derive it from their process view at the operating swing,
  with a stated error, or do not offer it. No engine calls it today (see below): tests do, and
  :meth:`~linkelf.blocks.link.Link.check` reads whether it is there.
- **process view** (time-domain engine): ``process(chunk, state, settings) -> ProcessResult``.
  The block keeps all its memory in ``state`` between calls, so results do not depend on how
  the run is cut into chunks. It consumes its whole input on every call, and input it
  cannot use yet stays in its ``state`` (see :class:`ProcessResult`). Outputs are tagged by absolute index.
- **two-port view**: ``two_port(f_hz) -> S2p``, the block's S-parameters from its input
  (port 1) to its output (port 2). Reflections belong to a network, not to a block, so a block described
  this way has no transfer function of its own: adjacent two-port blocks cascade into one network section
  (:class:`~linkelf.blocks.network.NetworkSection`), and only the section offers the linear and process
  views. See :class:`TwoPort`.
- **four-port view**: ``four_port(f_hz) -> MixedS4p``, the same block with both modes of each pair of pins, so
  with mode conversion. A block that has it also has the two-port view, which is its differential part. See
  :class:`FourPort`.
- **one-port view**: ``reflection(f_hz)``, a termination at the end of a section. See
  :class:`OnePort`.

The superclass. :class:`Block` holds once what every block has: its ``views``, its knobs and settings
(:meth:`Block.knobs`, :meth:`Block.settings`, :meth:`Block.with_settings`), its declared observables, its signal
kinds, its ordered stages (:meth:`Block.stages`, :mod:`linkelf.blocks.stages`), its latency and ``bypass``. A subclass
lists these and writes ``forward``, the code of its process view, and ``_linear``, the code of its linear view. The
process view runs through the stages: one holds ``forward``, and :meth:`Block.walk` finds it.

Declarations, and who reads them today. Only the time-domain engine runs blocks. The statistical
engine, :meth:`StatisticalEngine.run <linkelf.engines.statistical.engine.StatisticalEngine.run>`, takes
a parameter set read from a COM config sheet: it reads no block and imports nothing from this package.

- ``views``: which of "linear", "process", "two_port", "four_port" and "one_port" it offers. Read by
  :meth:`~linkelf.blocks.link.Link.check` and by the link's network sections.
- ``input_kinds`` and ``output_kind``: the chunks it takes and gives, ``"waveform"``, ``"samples"``, ``"symbols"``,
  ``"timing"`` or ``"field"``. Read by :meth:`~linkelf.blocks.link.Link.check`.
- ``input_domain`` and ``output_domain``: what physical signal it takes and gives, ``"V"``, ``"A"`` or ``"field"`` (an
  optical field); ``input_domain`` is None for a source that takes none, a laser. A link checks every
  connection by them when it is built (:class:`~linkelf.blocks.link.Link`). Every electrical block takes and gives V,
  except :class:`~linkelf.blocks.analog.Tia`, which takes A.
- ``side_inputs``: the named second inputs it takes, with their domains, ``{"carrier": "field"}`` for an external
  modulator. A link feeds each from a side chain (:meth:`~linkelf.blocks.link.Link.add_feed`), and the
  time-domain engine gives the side chain's output to the block as a :class:`SettingUpdate` of that name, whose value is
  the chunk.
- ``polarization_dependent``: whether the block treats the two polarization components of a field differently. When a
  block of a link is, :func:`~linkelf.system.config.configure` gives the whole link two components; otherwise one. A block
  that is not applies the same transfer to every component.
- ``latency_samples``: delay the block declares *beyond* its response, for a loop to add up (a pipeline, an
  ADC conversion). Linear analog blocks carry their delay in their response. It does not delay the data: it counts
  in the latency of a route given without one (:meth:`~linkelf.blocks.link.Link.route_latency_ui`).
- ``noise_dependent``: True if the block behaves differently when noise is present (adaptive
  loops, slicers, a bit-true ADC). It names where a noise ledger's realized samples
  must join the signal. There is no ledger yet, and nothing reads it. A source at the slicer goes before
  the block that decides (:func:`~linkelf.blocks.noise.place_noise`), which is another question.
- ``valid_from`` of a :class:`ProcessResult`: no block sets it and no engine reads it.

What the refactor changes:
a link reaches the statistical engine, which reads the blocks' settings from it and runs its existing
kernels. It will not compute by multiplying ``linear()`` views, because that does not stay bit-identical
with those kernels' results. They stay a view that tests check against those kernels. These fields stay for the work that
reads them.

``settings`` in ``process()`` carries :class:`SettingUpdate` values: in closed-loop mode what the loops
send, and in either mode a data-aided DFE's transmitted symbols. A sampler takes a waveform chunk plus a
``"timing"`` update (its sampling-instant offsets); jitter stays a timing quantity until the sampling
instant converts it into the sampled voltage.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Any, Callable, ClassVar, Literal, Mapping, Protocol, Self, runtime_checkable

import numpy as np

from linkelf.core.signal.analog.sparams import MixedS4p, S2p
from linkelf.core.types import Chunk, SettingUpdate, NoiseSource, TimeBase
from linkelf.blocks.stages import Stage, TransferCurve

__all__ = ["LinearView", "ProcessResult", "Block", "Knob", "Probe", "TwoPort", "FourPort", "OnePort", "NETWORK_VIEWS",
           "block_types"]

#: the views of a block that is computed as part of a network section, not on its own
NETWORK_VIEWS = frozenset({"two_port", "one_port"})


@dataclass(frozen=True)
class LinearView:
    """Frequency response ``h`` (complex, batch-first, last axis on ``f_hz``) and the noise
    sources this block adds, referred to its output."""

    f_hz: np.ndarray
    h: np.ndarray
    noise: tuple[NoiseSource, ...] = ()
    note: str = ""            # stated error or validity, required for derived (nonlinear) views


@dataclass
class ProcessResult:
    """What a process view returns.

    ``consumed`` is the input entries used, and it must be the whole chunk: the engine raises
    ``NotImplementedError`` on anything else, and offers nothing again. A block that cannot emit yet (a timed
    sampler, a block waiting for a loop's value) keeps that input in its ``state`` and reports it consumed.

    ``valid_from`` is reserved: no block sets it and no engine reads it.
    """

    out: Chunk
    state: Any
    consumed: int                                   # input entries used: all of them, ``chunk.n``
    observables: Mapping[str, Any] = field(default_factory=dict)
    valid_from: int | None = None                   # absolute index from which output is settled


@dataclass(frozen=True)
class Knob:
    """One setting of a block that a run, a profile or a search may change.

    ``kind`` says what the value is: ``"index"`` picks an entry of a table, ``"value"`` is a number in ``unit`` (or a table of
    them), ``"taps"`` is a tap vector, ``"flag"`` is on or off, ``"choice"`` is one of a block's named modes, and ``"block"`` is a
    block the block is assembled from (the reference transmitter's Tx FFE and memoryless DPD).
    """

    name: str
    kind: Literal["index", "value", "taps", "flag", "choice", "block"] = "value"
    unit: str = ""


@dataclass(frozen=True)
class Probe:
    """Something a block or an engine offers for observation.

    ``block`` and ``point`` say where, ``domain`` and ``kind`` say what. ``name`` is the entry of
    :attr:`ProcessResult.observables` that holds it, for a block's own observables; None: the signal at ``point``.

    ``kind`` is ``"waveform"`` for a signal over time, ``"spectrum"`` for the same signal by frequency, ``"response"`` for a block's
    linear view, which is read from the block and not from a run, and ``"metric"`` for an observable.

    Examples
    --------
    >>> Probe("ctle", point="in", kind="waveform").point
    'in'
    """

    block: str
    name: str | None = None
    point: Literal["in", "out"] = "out"
    domain: Literal["time", "frequency"] = "time"
    kind: str = "metric"


_BYPASS = Knob("bypass", "flag")
_TYPES: dict[str, type] = {}


def block_types() -> dict[str, type]:
    """Every public block class by name, the registry that :meth:`Link.from_spec
    <linkelf.blocks.link.Link.from_spec>` reads. Use ``cls.KNOBS`` for what a type offers to set."""
    return {n: c for n, c in _TYPES.items() if "name" in getattr(c, "__dataclass_fields__", ())}


@dataclass
class Block:
    """The superclass of every block.

    Parameters
    ----------
    latency_samples : int, default 0, keyword only
        Delay the block declares beyond its response, on the grid of its ``timebase``. See the module
        notes.
    bypass : bool, default False, keyword only
        The block is a through: its output is its input and its linear view is 1. It stays in the link, so the noise
        streams of the other blocks stay as they are. A block that cannot be a through refuses
        (:meth:`no_through`).
    transfer_curve : TransferCurve, optional, keyword only
        The curve that replaces the block's linear one: a characterized curve, measured points or a fitted
        compression (:class:`~linkelf.blocks.stages.TransferCurve`). None: the identity, y = x. It sits where the block's
        stages list its curve, and the block's code applies it there (:meth:`walk`). Only a block with ``curve_slot`` takes
        one: a DSP block has no curve, and an optical device's curve is its physics (:meth:`with_curve`).

    Notes
    -----
    A subclass is a dataclass whose first field is ``name``, the block's unique name in a link. It sets these class
    attributes, and writes the code of the views it lists in ``views``:

    - ``views``, ``noise_dependent``;
    - ``KNOBS``, the settings it offers, each one a field of the block;
    - ``observables``, the names it puts in :attr:`ProcessResult.observables`;
    - ``input_kinds``, ``output_kind``, and where they are not V, ``input_domain``, ``output_domain``;
    - ``side_inputs`` and ``polarization_dependent``, where it has them;
    - ``curve_slot``: False for a block whose curve cannot be replaced (a DSP block, which lists none, and an optical device,
      whose curve is its physics);
    - ``stages()``, its ordered stages, which every block of this package must list, its curve from :meth:`curve_stage`;
    - ``quiet()``, where its code draws noise: the same block drawing none;
    - ``init_state`` and ``forward``, for the process view, and ``_linear``, for the linear view.

    Memory stays in ``state``, not in attributes: results then do not depend on how a run is cut into
    chunks, and a block is safe to hand to a worker process. :meth:`with_settings` gives a new block and this one does
    not change.

    **How the engines take a block.** A block's stages run in their order: its filter on the sampled waveform, then its
    transfer curve, sample by sample, and its noise where its stages put it. The time-domain engine runs exactly that, on the
    signal and its noise together, so it takes any curve. The statistical engine reads a block's filter as part of the link's
    pulse response, which holds only while every curve on the link is linear: a link with a curve that is not (an optical
    device's, or a characterized curve given here) is refused by the statistical engine, its message naming the curved blocks,
    and runs in the time-domain engine (the user guide's "How the time domain runs a link").

    Examples
    --------
    >>> from linkelf.blocks import FIRBlock
    >>> from linkelf.core.types import TimeBase
    >>> b = FIRBlock("fir", [1.0, 0.5], TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4))
    >>> sorted(b.knobs())
    ['bypass', 'taps']
    >>> b.with_settings(taps=[1.0]).taps.tolist(), b.taps.tolist()
    ([1.0], [1.0, 0.5])
    >>> b.with_settings(bypass=True).linear([1e9]).h.tolist()
    [(1+0j)]
    """

    latency_samples: int = field(default=0, kw_only=True)
    bypass: bool = field(default=False, kw_only=True)
    transfer_curve: TransferCurve | None = field(default=None, kw_only=True)

    views: ClassVar[frozenset[str]] = frozenset()
    curve_slot: ClassVar[bool] = True
    noise_dependent: ClassVar[bool] = False
    KNOBS: ClassVar[tuple[Knob, ...]] = ()
    observables: ClassVar[frozenset[str]] = frozenset()
    input_kinds: ClassVar[frozenset[str]] = frozenset({"waveform"})
    output_kind: ClassVar[str] = "waveform"
    input_domain: ClassVar[str | None] = "V"                   # "V", "A", "field"; None: a source, which takes nothing
    output_domain: ClassVar[str] = "V"
    side_inputs: ClassVar[Mapping[str, str]] = {}              # second inputs by name, with their domains
    polarization_dependent: ClassVar[bool] = False
    through_observables: ClassVar[Mapping[str, Any]] = {}      # what a bypassed block reports

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        if not cls.__name__.startswith("_"):
            _TYPES[cls.__name__] = cls

    # settings
    def knobs(self) -> Mapping[str, Knob]:
        """The block's settings by name, ``bypass`` among them."""
        return {k.name: k for k in (*self.KNOBS, _BYPASS)}

    def settings(self) -> Mapping[str, object]:
        """The present value of every knob."""
        return {n: getattr(self, n) for n in self.knobs()}

    def with_settings(self, **values) -> Self:
        """The same block with these knobs changed; this one does not change.

        Parameters
        ----------
        **values
            Knob names and their new values.

        Returns
        -------
        Block
            A new block with the same name, built again from its fields, so what it derives from them follows.

        Raises
        ------
        ValueError
            A name is not a knob of this block, or the block cannot be a through.
        """
        known = self.knobs()
        unknown = sorted(set(values) - set(known))
        if unknown:
            why = getattr(self, "_no_knob_why", None)              # a block that says why it has none (a piece from data)
            raise ValueError((why(unknown) if why is not None else None) or f"{self.name}: no knob {unknown}; it has {sorted(known)}")
        if values.get("bypass") and self.no_through():
            raise ValueError(f"{self.name} cannot be bypassed: {self.no_through()}")
        return dataclasses.replace(self, **values)

    # the curve
    def curve_stage(self, name: str = "linear", *, takes: str = "", gives: str = "") -> TransferCurve:
        """The block's curve for its stages: ``transfer_curve`` when one is given, else the identity."""
        return self.transfer_curve if self.transfer_curve is not None else TransferCurve.linear(name, takes=takes, gives=gives)

    def with_curve(self, curve: TransferCurve | None) -> Self:
        """The same block with another curve in its slot (None: the identity); this one does not change.

        Raises
        ------
        ValueError
            The block has no curve to replace (``curve_slot`` False), or ``curve`` is not a
            :class:`~linkelf.blocks.stages.TransferCurve`.
        """
        problem = self.curve_problem(curve)
        if problem:
            raise ValueError(problem)
        return dataclasses.replace(self, transfer_curve=curve)

    def curve_problem(self, curve=None) -> str:
        """Why the block cannot hold ``curve`` (default: its own ``transfer_curve``), and ``""`` if it can."""
        curve = self.transfer_curve if curve is None else curve
        if curve is None:
            return ""
        if not isinstance(curve, TransferCurve):
            return f"{self.name}: a curve is a TransferCurve, not {type(curve).__name__}"
        if not self.curve_slot:
            return f"{self.name}: a {type(self).__name__} has no curve to replace (a DSP block lists none; an optical device's is its physics)"
        return ""

    def quiet(self) -> Self:
        """The same block with the noise its own code draws switched off, for a noiseless time-domain pass (a design's small-signal
        pulse, its levels). This block draws none, so it is itself.

        What it takes away is read from the block's stages, what they declare as noise, jitter or interference
        (:class:`~linkelf.blocks.stages.Source`): after it they declare none of the three (rule 8). Three declarations
        stay, none a draw of the block's own code: a converter's rounding, which the samples themselves decide; a TIA's noise, which
        ``configure`` places on a :class:`~linkelf.blocks.noise.NoiseAdder`; and that adder's, bypassed by its own ``quiet``."""
        return self

    def _refuse_noise(self) -> None:
        """Refuse sources in ``noise``: for a block whose code draws none and declares none (rule 2: a block's
        field ``noise`` holds sources the user gives at its output, and a block that takes none says so when it is built)."""
        held = getattr(self, "noise", ())
        if held:
            raise ValueError(f"{self.name}: a {type(self).__name__} realizes no noise, and it was given "
                             f"{', '.join(str(getattr(s, 'source_id', s)) for s in held)}: declare the noise to configure(link, ..., "
                             "noise=...), or give it to a NoiseAdder after the block")

    def curve_words(self) -> str:
        """What the block's output does to a large signal, in words, from the curve it holds (rule 5): the note of a
        linear view, which is the small signal's, says it with these and never with a fixed text.

        Examples
        --------
        >>> from linkelf.blocks import FIRBlock
        >>> from linkelf.blocks.stages import TransferCurve
        >>> from linkelf.core.types import TimeBase
        >>> b = FIRBlock("fir", [1.0], TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4))
        >>> b.curve_words()
        'no compression modelled'
        >>> b.with_curve(TransferCurve.saturation(output_swing_v=0.35, source="design")).curve_words()
        'the small-signal response; its characterized curve acts on the waveform (design)'
        """
        curve = self.transfer_curve
        if curve is None or curve.is_linear:
            return "no compression modelled"
        return f"the small-signal response; its {curve.form} curve acts on the waveform" + (f" ({curve.source})" if curve.source else "")

    # the path through the block
    def no_through(self) -> str:
        """Why this block cannot be a through, and ``""`` if it can."""
        if self.output_kind not in self.input_kinds:
            return f"it turns {' or '.join(sorted(self.input_kinds))} into {self.output_kind}"
        if self.input_domain != self.output_domain:
            return f"it turns {self.input_domain or 'nothing'} into {self.output_domain}"
        return ""

    def stages(self) -> tuple:
        """The block's ordered stages (:mod:`linkelf.blocks.stages`): its code named, one step of its path each.

        Every block of this package lists its own, so that a forgotten list is an error and not a block with no declared
        path. A block written elsewhere, such as a test's stub or a user's experiment, is one stage holding its ``forward``
        until it lists more.

        Raises
        ------
        NotImplementedError
            A block of this package lists no stages.
        """
        if type(self).__module__.partition(".")[0] == "linkelf":
            raise NotImplementedError(f"{type(self).__name__} declares no stages")
        return (Stage(type(self).__name__, self.forward),)

    def probes(self) -> tuple[Probe, ...]:
        """What the block offers for observation: its observables, then its input and output in time and in frequency, then its
        response if it has a linear view."""
        signals = tuple(Probe(self.name, point=point, domain=domain, kind=kind) for point in ("in", "out")
                        for domain, kind in (("time", "waveform"), ("frequency", "spectrum")))
        response = (Probe(self.name, domain="frequency", kind="response"),) if "linear" in self.views else ()
        return (*(Probe(self.name, n) for n in sorted(self.observables)), *signals, *response)

    # linear view
    def linear(self, f_hz: np.ndarray) -> LinearView:
        """The linear view on ``f_hz``; a bypassed block's is 1, with no noise."""
        if self.bypass:
            f_hz = np.asarray(f_hz, dtype=float)
            return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), note="bypassed")
        return self._linear(f_hz)

    def _linear(self, f_hz: np.ndarray) -> LinearView:
        raise NotImplementedError(f"{self.name} has no linear view")

    def _h(self, f_hz: np.ndarray) -> np.ndarray:
        """The response of the linear view, for a :class:`~linkelf.blocks.stages.Filter`."""
        return self.linear(f_hz).h

    # process view
    def init_state(self, timebase: TimeBase, rng: np.random.Generator) -> Any:
        return None

    def process(self, chunk: Chunk, state: Any, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """The process view: a step through the declared stages (:meth:`walk`), or a through when bypassed."""
        return self.walk(chunk, state, settings)

    def forward(self, chunk: Chunk, state: Any, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        raise NotImplementedError(f"{self.name} has no process view")

    def walk(self, chunk: Chunk, state: Any, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """One step through the declared stages.

        One stage of each block holds the block's forward code today; the others declare what that code realizes. A
        ``transfer_curve`` that is not linear is applied where the stages list it: on the input of the stage that runs when it
        comes before it (a sampler's front end), on its output when it comes after (an amplifier's compression).

        The curve acts on each sample as it is, at the grid's rate, with no oversampling before it and no filter after: the
        harmonics and mixing products it makes above half the sample rate fold back into the band. A waveform band-limited to
        B makes third-order products up to 3 B, so they fold where 3 B is above fs / 2 = M f_b / 2. For a tanh at the 100G
        pluggable's driver point (2 % THD at the full swing, a 45 GHz Bessel-Thomson before it) the curve's products that
        fold back below f_b are 5e-6 of the outer level (RMS) at 8 samples per UI, 9e-8 at 16 and none at 32, beside a
        compression of 4.7 %: far below what
        the grid costs the driver's own filter there (0.9 %, 0.2 % and 0.04 % against 64 samples per UI). A hard limiter, or a
        curve on a waveform that fills the band, folds more, and wants more samples per UI.

        Raises
        ------
        NotImplementedError
            Other than one stage runs: a block that does not run, or more stages running than one state can hold.
        """
        return self._running()(chunk, state, settings)

    def _running(self) -> Callable:
        """The code of a step: the one stage that runs, or a through when bypassed."""
        if self.bypass:
            return self._bypassed
        stages = self.stages()
        running = [s for s in stages if s.forward is not None]
        if not running:
            raise NotImplementedError(f"{self.name} has no process view: 0 stages run")
        if len(running) > 1:
            raise NotImplementedError(f"{self.name}: {len(running)} stages run; one holds the block's state today")
        curve = self.transfer_curve
        if curve is None or curve.is_linear:
            return running[0].forward
        problem = self.curve_problem()
        at = [i for i, s in enumerate(stages) if s is curve]
        if problem or not at:
            raise ValueError(problem or f"{self.name}: its stages list no curve here, so its transfer_curve has no place")
        runs_at = next(i for i, s in enumerate(stages) if s is running[0])
        return _curved(running[0].forward, curve, before=at[0] < runs_at)

    def runner(self) -> Callable:
        """What a step of this block calls, ``runner(chunk, state, settings)``, resolved once.

        Listing the stages builds objects, so an engine calls this once per block per run, and the result per chunk. It is
        the same step as :meth:`process`, and a subclass that writes its own ``process`` keeps it.
        """
        return self.process if type(self).process is not Block.process else self._running()

    def _bypassed(self, chunk: Chunk, state: Any, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        return self._through(chunk, state)

    def _through(self, chunk: Chunk, state: Any) -> ProcessResult:
        if self.no_through():
            raise ValueError(f"{self.name} cannot be bypassed: {self.no_through()}")
        if chunk.kind not in self.input_kinds:
            raise ValueError(f"{self.name} takes a {' or '.join(sorted(self.input_kinds))} chunk, not {chunk.kind}")
        return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables=dict(self.through_observables))


def _curved(run: Callable, curve: TransferCurve, *, before: bool) -> Callable:
    """A block's step with its curve applied on the input (``before``) or on the output."""
    def step(chunk: Chunk, state: Any, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if before:
            return run(dataclasses.replace(chunk, values=curve.output(chunk.values)), state, settings)
        r = run(chunk, state, settings)
        r.out = dataclasses.replace(r.out, values=curve.output(r.out.values))
        return r

    return step


@runtime_checkable
class TwoPort(Protocol):
    """A block with S-parameters: one differential port on each side, physically four pins.

    ``two_port`` gives the S-parameters on the frequencies asked for, port 1 towards the source and port 2
    towards the load, in a differential reference of 2 ``z0_ohm`` (``z0_ohm`` is the single-ended value, as in
    :func:`~linkelf.core.signal.analog.sparams.tline_s2p`). ``measured_f_hz`` is the block's own grid when it comes from a
    measurement or a table, which sets the section's grid (:func:`~linkelf.core.signal.analog.network.section_grid`), and None when
    it is computed and takes any grid. A block offers this view only when ``"two_port"`` is in its ``views``.

    The name counts differential ports: this view is the differential part of the block and nothing else. Mode
    conversion and common mode are in :class:`FourPort`. Crosstalk through one network, which takes more pins
    than one pair per side, is out of scope; see the module notes of :mod:`linkelf.blocks.network`.
    """

    name: str
    views: frozenset[str]
    z0_ohm: float
    measured_f_hz: np.ndarray | None

    def two_port(self, f_hz: np.ndarray) -> S2p: ...


@runtime_checkable
class FourPort(Protocol):
    """A block with all four pins in both modes: its differential part, common-mode part and conversion.

    ``four_port`` gives a :class:`~linkelf.core.signal.analog.sparams.MixedS4p` on the frequencies asked for, side 1 towards
    the source. The differential mode is in the reference of the two-port view, 2 ``z0_ohm``, and the common
    mode in ``z0_ohm`` / 2. A block offers this view only when ``"four_port"`` is in its ``views``, and then its
    ``ports`` is 4 and its two-port view is the SDD terms of this one.
    """

    name: str
    views: frozenset[str]
    z0_ohm: float
    measured_f_hz: np.ndarray | None
    ports: int

    def four_port(self, f_hz: np.ndarray) -> MixedS4p: ...


@runtime_checkable
class OnePort(Protocol):
    """A termination at one end of a section.

    ``reflection`` gives Gamma(f) in the differential reference 2 ``z0_ohm``, an array over ``f_hz``;
    ``impedance`` the differential impedance it stands for; ``side`` is ``"source"`` or ``"load"``. An end that can
    close a 4-port section also has ``reflection_modes`` and ``impedance_modes``, the same in both modes, and says so
    in ``has_modes``.
    """

    name: str
    views: frozenset[str]
    z0_ohm: float
    measured_f_hz: np.ndarray | None
    side: str

    def reflection(self, f_hz: np.ndarray) -> np.ndarray: ...

    def impedance(self, f_hz: np.ndarray) -> np.ndarray: ...
