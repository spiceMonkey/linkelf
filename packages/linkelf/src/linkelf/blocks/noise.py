"""Noise block and noise placement.

:class:`NoiseAdder` adds realized voltage noise to a waveform (engine grid) or to samples (one per UI).
Its linear view is a through (h = 1) that declares the sources, so the statistical engine carries them
to the slicer; its process view adds a seeded stream per source
(:func:`~linkelf.core.noise.streams.noise_source_stream`), or correlated streams when it is given a coherence
matrix (:func:`~linkelf.core.noise.streams.correlated_noise_new`).

:class:`SineInterferer` adds a sinusoidal tone to a waveform: the sinusoidal amplitude interferer of a stressed receiver test signal
(:mod:`linkelf.system.stressed_rx`).

:func:`place_noise` turns noise declarations (:mod:`linkelf.core.noise.declarations`) into the
link the time-domain engine runs: a noise adder at each node where voltage sources join, the per-symbol
Tx noise and the jitter configured on the blocks that own the clocks. Standard and physical noise are
two sets of declarations, not two engine modes.
"""

from __future__ import annotations

import contextlib
import contextvars
import dataclasses
import warnings
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.noise import jitter as JT
from linkelf.core.noise.streams import correlated_noise_new, noise_read, noise_source_stream, sine_noise_new
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase, same_quantity
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.stages import Source
from linkelf.blocks.analog import (_SKIP_FRAMES, Ctle, CtleNoiseDoubleCountWarning, Tia, TiaNoiseDoubleCountWarning, TxDriver,
                                  TxFrontEndDoubleCountWarning)
from linkelf.warn import _warn_outside, LinkElfWarning, TableRangeWarning

__all__ = ["NoiseAdder", "PlacedNoise", "place_noise", "SineInterferer", "BlockNoiseNotTakenWarning"]


class BlockNoiseNotTakenWarning(LinkElfWarning):
    """A block holds noise sources in its ``noise`` that the engine running its link does not take, so that noise is not in the
    result: raised once per block per run, naming the block and its sources, and the same text is in the
    result's ``provenance.warnings`` (a walk's ``warnings``).

    An engine takes a block's ``noise`` only where the block itself realizes it: a
    :class:`~linkelf.blocks.noise.NoiseAdder`'s sources, a :class:`~linkelf.blocks.transmitter.PamTransmitter`'s and a
    :class:`~linkelf.blocks.transmitter.TxDac`'s, a :class:`~linkelf.blocks.receiver.Sampler`'s, an
    :class:`~linkelf.blocks.receiver.AdcQuantizer`'s, a :class:`~linkelf.blocks.gain.Vga`'s and,, a
    :class:`~linkelf.blocks.analog.Ctle`'s, each of which declares it on a stage; a photodiode's shot noise and a TIA's
    ``noise_a_per_rthz`` are parameters of their blocks, not ``noise``. Sources given as ``noise`` to any other block (a
    :class:`~linkelf.blocks.analog.TxDriver`, a filter, a network piece) are held and neither drawn by a time-domain run nor weighed
    by a statistical one. Until every
    engine takes them, give such noise to ``configure(link, profile, noise=...)`` or to a :class:`NoiseAdder` after the block.

    Examples
    --------
    >>> from linkelf.warn import LinkElfWarning
    >>> issubclass(BlockNoiseNotTakenWarning, LinkElfWarning), issubclass(BlockNoiseNotTakenWarning, UserWarning)
    (True, True)
    """


@dataclass
class NoiseAdder(Block):
    """Adds the voltage noise sources ``noise`` (one-sided PSD or distribution, in V^2/Hz or V).

    ``kind="waveform"``: the streams run at the sample rate 1 / dt; ``kind="samples"``: at the symbol
    rate (one value per UI, e.g. noise referred to the slicer). ``coherence``: correlation of the
    (Gaussian) sources' white inputs, one row per source; None: independent. The time domain shapes each source from those inputs by its
    own zero-phase filter, so their sum has the density sum_ij C_ij sqrt(S_i S_j), which a walk carries
    (:func:`~linkelf.blocks.paths.carried_psd`): two sources of one density fully correlated four times one, anticorrelated
    none.

    A ``"waveform"`` source reaches the decision through the sampler, which in the time domain reads the waveform between its
    samples by interpolation (:class:`~linkelf.blocks.receiver.Sampler`), the noise with it: a noise white up to half the sample
    rate keeps all of its variance at a grid sample, 0.64 of it at half a sample and 0.78 over an instant anywhere between samples
    (linear interpolation: 0.5 and 0.67), while the statistical engine takes all of it wherever the instant falls. A noise meant as
    white at the decision is band-limited, flat to f_b / 2 or so, of which the time domain keeps all but 2e-4 at any instant, or
    given at the slicer with ``kind="samples"``. The block page has the factors.
    """

    name: str
    noise: tuple
    timebase: TimeBase
    kind: str = "waveform"
    n_fft: int = 4096
    coherence: np.ndarray | None = None
    views = frozenset({"linear", "process"})
    noise_dependent = False

    def __post_init__(self):
        self.noise = tuple(self.noise)
        if self.noise and same_quantity(self.noise) == "timing":
            raise ValueError(f"{self.name}: a noise adder takes voltage sources, or current ones on a waveform in A; timing goes to a "
                             "sampler or Tx")
        if self.coherence is not None:
            c = np.asarray(self.coherence, dtype=float)
            if c.shape != (len(self.noise),) * 2:
                raise ValueError(f"{self.name}: coherence must be one row per source")
            if any(s.spectrum is None for s in self.noise):
                raise ValueError(f"{self.name}: correlated sources need spectra (Gaussian)")
            self.coherence = c

    @property
    def input_kinds(self):
        return frozenset({self.kind})

    @property
    def input_domain(self) -> str:
        """``"A"`` where its sources are currents (a TIA's input-referred noise on the photocurrent), else ``"V"``."""
        return "A" if self.noise and self.noise[0].quantity == "current" else "V"

    @property
    def output_domain(self) -> str:
        return self.input_domain

    def quiet(self) -> "NoiseAdder":
        """A through: the same block bypassed, so the noise streams of the other blocks stay as they are."""
        return self.with_settings(bypass=True)

    @property
    def output_kind(self):
        return self.kind

    def stages(self) -> tuple:
        return Source("noise", self.forward, declares=self.noise), self.curve_stage()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.ones(f_hz.shape, dtype=complex), noise=self.noise)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        fs = 1 / (timebase.dt_s if self.kind == "waveform" else timebase.ui_s)
        if self.coherence is not None and self.noise:
            return correlated_noise_new([(s.spectrum.f_hz, s.spectrum.psd) for s in self.noise], self.coherence, fs,
                                        rng, n_fft=self.n_fft)
        return tuple(noise_source_stream(s, fs, rng, n_fft=self.n_fft) for s in self.noise)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != self.kind:
            raise ValueError(f"{self.name} takes a {self.kind} chunk, not {chunk.kind}")
        if not state:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n)
        state, v = noise_read(state, chunk.n)
        out = Chunk(np.asarray(chunk.values, dtype=float) + v, chunk.start, chunk.timebase, chunk.kind, chunk.unit)
        return ProcessResult(out=out, state=state, consumed=chunk.n)


@dataclass
class SineInterferer(Block):
    """A sinusoidal amplitude interferer: adds ``amplitude_v sin(2 pi f t + phase_rad)`` to a waveform, as the stress of a stressed
    receiver conformance test signal (IEEE Std 802.3-2022 121.8.10.1, Figure 121-8; :mod:`linkelf.system.stressed_rx`).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    amplitude_v : float, default 0
        Its peak, in the unit of the waveform (V). 0: a through.
    f_hz : float, default 1 GHz
        Its frequency, more than 0 and below half the sample rate.
    phase_rad : float, default 0
        Its phase at sample 0 of the run.

    Notes
    -----
    Process view: a ``"waveform"`` chunk in and out, the tone at each sample's absolute index
    (:func:`~linkelf.core.noise.streams.sine_noise_new`), so a run's result does not depend on how it is cut into chunks. A
    deterministic tone has no place in a statistical run's noise spectra: the statistical engine refuses a link that holds one
    (:func:`~linkelf.engines.statistical.walk.time_domain_stages`).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=4)
    >>> si = SineInterferer("si", tb, amplitude_v=0.5, f_hz=10e9)        # a quarter of the sample rate
    >>> si.process(Chunk(np.ones(5), 0, tb, "waveform", "V"), si.init_state(tb, None)).out.values.round(12).tolist()
    [1.0, 1.5, 1.0, 0.5, 1.0]
    """

    name: str
    timebase: TimeBase
    amplitude_v: float = 0.0
    f_hz: float = 1e9
    phase_rad: float = 0.0
    views = frozenset({"process"})
    KNOBS = (Knob("amplitude_v", "value", "V"), Knob("f_hz", "value", "Hz"), Knob("phase_rad", "value", "rad"))

    def __post_init__(self):
        fs = 1.0 / self.timebase.dt_s
        if not (np.isfinite(self.amplitude_v) and self.amplitude_v >= 0):
            raise ValueError(f"{self.name}: amplitude_v is the tone's peak, 0 or more, not {self.amplitude_v!r}")
        if not 0.0 < float(self.f_hz) < fs / 2:
            raise ValueError(f"{self.name}: f_hz is in (0, {fs / 2:g}), half the sample rate, not {self.f_hz!r}")
        self.amplitude_v, self.f_hz, self.phase_rad = float(self.amplitude_v), float(self.f_hz), float(self.phase_rad)

    def stages(self) -> tuple:
        return Source("interferer", self.forward), self.curve_stage()

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None):
        return sine_noise_new(self.amplitude_v, self.f_hz, 1.0 / timebase.dt_s, self.phase_rad)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk, not {chunk.kind}")
        state, v = noise_read(state, chunk.n)
        out = Chunk(np.asarray(chunk.values, dtype=float) + v, chunk.start, chunk.timebase, chunk.kind, chunk.unit)
        return ProcessResult(out=out, state=state, consumed=chunk.n)


# ------------------------------------------------------------------ placement

@dataclass
class PlacedNoise:
    """The link with the declared noise realized, and what the placement did.

    ``record``: one entry per declaration: ``source_id``, ``node``, ``element`` (where it is realized),
    ``how`` and, for slicer sources, ``slicer_rms`` (in the source's unit). ``warnings``: the
    assumptions made (white to Nyquist, a block's two views disagreeing). ``fields``: per block the placement set fields of,
    those fields, sorted: a transmitter's ``noise_rms_v`` and ``snr_tx_db`` for its per-UI noise, and a clock's ``jitter_rj_ui``,
    ``jitter_dd_ui`` and ``jitter_extra`` for its random, dual-Dirac and other declared jitter, each where a declaration placed it
    (what the sheet path leaves to the profile's declared noise, :func:`~linkelf.system.lower.unread_settings`)."""

    link: Link
    record: list = field(default_factory=list)      # its key "element" keeps the old name: a leaf of the frozen baseline
    warnings: tuple[str, ...] = ()
    fields: dict = field(default_factory=dict)


def _is_sampler(el) -> bool:
    return type(el).__name__ == "Sampler"


def _decides(el) -> bool:
    return type(el).__name__ in ("DecisionFeedback", "MlseDetector")


def _slicer_index(link: Link) -> int:
    """Index (in the through path) of the block whose input is the slicer: the first decision block after
    the sampler, else the last block.

    ``noise_dependent`` does not say this: an ADC is noise dependent and is not the slicer, and a source at the
    slicer must not go through it or the Rx FFE."""
    through = list(link.through)
    after = next((i for i, n in enumerate(through) if _is_sampler(link.blocks[n])), None)
    for i, n in enumerate(through):
        if (after is None or i > after) and _decides(link.blocks[n]):
            return i
    return len(through) - 1


def _rms_per_ui(decl: NS.NoiseDeclaration, f_b: float) -> float:
    lv = decl.level
    if isinstance(lv, NS.RmsAtNode):
        return float(lv.rms)
    if isinstance(lv, NS.RmsBandwidth) and (lv.bandwidth_hz is None or np.isclose(lv.bandwidth_hz, f_b / 2)):
        return float(lv.rms)
    if isinstance(lv, NS.FlatDensity):
        return float(np.sqrt(lv.density * f_b / 2))
    raise NotImplementedError(f"{decl.source_id}: a per-UI source is given as RmsAtNode, RmsBandwidth(rms) or "
                              "FlatDensity (white per UI)")


def _rss(values) -> float:
    return float(values[0]) if len(values) == 1 else float(np.sqrt(np.sum(np.square(values))))


def _native_grid(d: NS.NoiseDeclaration, default):
    """The tabulation grid of a declared filter (its RMS is integrated where it is defined), else ``default``."""
    if isinstance(d.shaping, NS.DeclaredFilter) and not callable(d.shaping.response):
        return np.asarray(d.shaping.response[0], dtype=float)
    return default


def place_noise(link: Link, noise, *, n_fft: int = 4096, names: dict | None = None, nodes=(),
                transfers: dict | None = None, f_hz=None, section_rules=None) -> PlacedNoise:
    """The link with ``noise`` (declarations) realized for the time-domain engine.

    Parameters
    ----------
    link : Link
        Through path (and aggressors); the placement inserts noise adders into the through path.
    noise : NoiseSet or sequence of NoiseDeclaration, BlockNoise and OwnNoise
        An :class:`~linkelf.core.noise.declarations.OwnNoise` is the named block's own ``block_noise()`` as the link holds the block
        (its settings applied), its input-referred part referred through its own ``transfer`` where ``transfers`` gives none.
    n_fft : int, default 4096
        Shaping-filter length of the waveform-rate adders (:func:`~linkelf.core.noise.streams.gaussian_noise_new`).
    names : dict, optional
        Node label (``Node.label()``, e.g. ``"ctle.input"`` or ``"slicer"``) -> adder name. Default
        ``"noise@<label>"``. Block names seed the streams, so a bench that compares runs keeps them.
    nodes : sequence of Node or str
        Nodes that get an adder even with no source (so runs with sources switched off keep the same
        blocks, and so the same seeded streams).
    transfers : dict, optional
        Block name -> :class:`~linkelf.core.noise.declarations.Transfer`, for input-referred current sources
        (a TIA's input noise reaches its output through Z_T) and input-referred voltage sources. An ``OwnNoise`` brings its
        block's own where this gives none.
    f_hz : array_like, optional
        Frequency grid the densities are tabulated on (default 0 to fs / 2, 16,385 points).
    section_rules : ResponseRules, optional
        The rules a measured TIA's network section is cascaded with, where its input noise is referred through it:
        the run's own, which :func:`~linkelf.system.config.configure` passes from its profile
        (:func:`linkelf.profiles.design.section_rules`). Default: :class:`~linkelf.core.signal.analog.network.ResponseRules`'s,
        as :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` with no ``rules``.

    Returns
    -------
    PlacedNoise

    Raises
    ------
    LinkError
        A source the placement cannot realize: a current source with no transfer, a timing source at a block with no clock, a per-UI
        source off a transmitter's output; a measured TIA's input noise whose section does not end at an RxPort, or does not take a
        current and give a voltage.

    Warns
    -----
    TiaNoiseDoubleCountWarning
        A form of a TIA's own noise and a voltage noise of another source placed at its output node: both are added.
    CtleNoiseDoubleCountWarning
        A CTLE that draws noise of its own (any of its forms, its circuit's among them) and a voltage noise placed at its input or
        output node: both are added.
    TxFrontEndDoubleCountWarning
        A driver that draws noise of its own (:class:`~linkelf.blocks.analog.TxDriver`, any of its forms) and a voltage noise placed at
        its input or output node: both are added.

    Notes
    -----
    - **Voltage at a block's input or output** (``shaping="chain"``): one :class:`NoiseAdder` per node,
      inserted before the block (input) or after it (output); the blocks downstream shape the noise as
      they shape the signal. Aggressors that join before the same block are added after the noise.
    - **Per-UI voltage at a transmitter's output**: the transmitter's own per-symbol noise
      (``PamTransmitter.noise_rms_v``, which replaces any ``snr_tx_db``; several sources add in variance).
    - **The slicer** (``shaping`` "unity" or a declared filter): a ``"samples"`` adder before the
      decision block, white per UI with the source's slicer RMS (for a declared filter: the RMS of
      the filtered density, which per sample is what folding to the UI rate keeps; the correlation
      between UIs is not modelled, as in the standard's slicer-referred noise).
    - **Timing at a clock** (``Node(block, "clock")``): the block's random (``RmsAtNode``) and
      dual-Dirac (``DualDirac``) jitter, ``jitter_rj_ui`` / ``jitter_dd_ui``, set to the declared values
      (RJ sources add in variance; a declared figure replaces the block's own, so a builder that builds what it declares counts it
      once), and its ``jitter_extra``: each declared duty-cycle, lane-skew, bounded, periodic, frequency-offset or spread-spectrum level
      replaces the block's levels of its own kind, and the block's levels of other kinds stay (:func:`~linkelf.system.config.configure` lists each level and figure replaced in the record's ``changes``). A transmitter given jitter here keeps its hold's
      delay, which is the same with its jitter or without, so no sampling phase moves.
      A declared dual-Dirac and a declared duty-cycle, lane-skew, bounded or periodic level at one clock are its two levels of
      jitter, and the placed block warns of them as when built so (:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`).
    - **Input-referred** sources of a block in ``transfers`` are referred to its output
      (:func:`~linkelf.core.noise.declarations.refer`); current sources must be. **A current into a block with a curve** (a
      :class:`~linkelf.blocks.analog.Tia` whose curve is not linear) is not referred: it is added at the block's input, to the
      photocurrent, so it passes the response and the curve with the signal (rule 1: a noise joins where it is
      stated). With no curve the two are the same noise at the output, and it is referred there.
    - **A measured TIA's input-referred current** (a :class:`~linkelf.blocks.analog.Tia` built with ``sparams``) is
      referred as the photocurrent is, through its network section's transfer from the section's current source to the voltage at its
      load, S_out(f) = S_in(f) abs(h(f))^2, and added after the section, at the output of the
      :class:`~linkelf.blocks.network.RxPort` that closes it. That is a noise current added where the photocurrent enters the section:
      exact when the TIA's input is the source's own node, and the convention of a TIA's noise stated with its photodiode attached when
      pieces (a bond wire, a pad) lie between them. Its ``transfers`` entry, if any, is not read.
    - **A TIA's own noise beside another voltage at its output**: a form of a TIA's own noise and a voltage noise of
      another source declared at the TIA's output node are both placed and added; the placement warns
      (:class:`~linkelf.blocks.analog.TiaNoiseDoubleCountWarning`) and says so in its warnings.
    - **A CTLE's own noise beside another voltage at its input or output**: a CTLE draws its own noise itself, and a
      voltage noise declared at its input (where Annex 178A's receiver noise joins by default) or its output is placed and added
      beside it; the placement warns (:class:`~linkelf.blocks.analog.CtleNoiseDoubleCountWarning`) and says so in its warnings. A
      CTLE with no noise of its own is not warned.
    - **A driver's own noise beside another voltage at its input or output**: a :class:`~linkelf.blocks.analog.TxDriver` draws its own
      noise itself, and a voltage noise declared at its input or output is placed and added beside it; the placement warns
      (:class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`) and says so in its warnings. A driver with no noise of its own is
      not warned.
    - **Coherence** between sources at the same node is realized (correlated streams); between sources
      at different nodes it is not implemented (an error).
    """
    if isinstance(noise, NS.NoiseSet):
        nset = noise
    else:
        items = tuple(noise)
        nset = NS.NoiseSet(tuple(d for d in items if not isinstance(d, (NS.OwnNoise, NS.BlockNoise))),
                           blocks=tuple(d for d in items if isinstance(d, (NS.OwnNoise, NS.BlockNoise))))
    transfers = dict(transfers or {})
    if any(isinstance(b, NS.OwnNoise) for b in nset.blocks):
        # a block's own noise, as the link holds the block now (its settings applied), through its own transfer where none is
        # passed
        own = []
        for b in nset.blocks:
            if isinstance(b, NS.OwnNoise):
                el = link.blocks.get(b.block)
                if el is None or not callable(getattr(el, "block_noise", None)):
                    raise LinkError(f"OwnNoise({b.block!r}): the link has no block {b.block!r} that declares its own noise")
                b = el.block_noise()
                if b.block not in transfers and b.transfer is not None and not _measured(el):
                    transfers[b.block] = b.transfer
            own.append(b)
        nset = dataclasses.replace(nset, blocks=tuple(own))
    tb = next(el.timebase for el in link.blocks.values() if getattr(el, "timebase", None) is not None)
    fs, f_b = 1 / tb.dt_s, 1 / tb.ui_s
    grid = np.linspace(0.0, fs / 2, (1 << 14) + 1) if f_hz is None else np.asarray(f_hz, dtype=float)
    decls, notes = nset.resolved(grid, fs / 2)
    notes = list(notes)
    names = dict(names or {})
    blocks = dict(link.blocks)
    through = list(link.through)
    sampler_at = next((i for i, n in enumerate(through) if _is_sampler(blocks[n])), None)
    slicer_at = _slicer_index(link)
    record = []
    by_node: dict[str, list] = {}
    node_of: dict[str, NS.Node] = {}
    for nd in nodes:
        nd = NS.Node.slicer() if nd == "slicer" else (nd if isinstance(nd, NS.Node) else NS.Node(*str(nd).split(".")))
        by_node.setdefault(nd.label(), [])
        node_of[nd.label()] = nd
    index = {d.source_id: i for i, d in enumerate(decls)}
    clocks: dict[str, dict] = {}
    tx_noise: dict[str, list] = {}

    for text in (NS.noise_table_note(d.source_id, d.level, fs / 2) for d in decls if d.quantity != "timing"):
        if text is not None:                           # a table that ends inside the band falls to 0 there (rule 4)
            _warn_outside(text, TableRangeWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
            notes.append(text)

    sections: dict = {}
    for d in decls:
        if d.referred == "input" and d.quantity == "current" and d.node.side != "slicer" and _measured(blocks.get(d.owner)):
            # a measured TIA: its input noise is referred as the photocurrent is, through its section, and joins after it
            d, section = _referred_through_section(link, d, grid, fs / 2, tb, sections, section_rules)
            record.append({"source_id": d.source_id, "node": d.node.label(), "how": f"referred through the network section "
                           f"{section!r} (its current source to its load) and realized after it, shaped by the blocks downstream"})
            src = NoiseSource.voltage(d.source_id, f_hz=d.level.f_hz, psd_v2_per_hz=d.level.psd)
            by_node.setdefault(d.node.label(), []).append((d.source_id, src))
            node_of[d.node.label()] = d.node
            continue
        if d.referred == "input" and d.quantity == "current" and d.node == NS.Node(d.owner, "input") and _bends(blocks.get(d.owner)):
            # the block has a curve: the noise joins at its input, before its response and its curve, as the signal does (rule 1)
            r = NS.density(d, grid, fs / 2)
            notes += list(r.warnings)
            record.append({"source_id": d.source_id, "node": d.node.label(), "how": "realized at the node as a current, before the "
                           "block's response and its curve", **({"assumed": list(r.warnings)} if r.warnings else {})})
            src = NoiseSource.current(d.source_id, f_hz=r.f_hz, psd_a2_per_hz=r.psd)
            by_node.setdefault(d.node.label(), []).append((d.source_id, src))
            node_of[d.node.label()] = d.node
            continue
        if d.referred == "input" and d.quantity != "timing" and d.owner in transfers and d.node.side != "slicer":
            d = NS.refer(d, transfers[d.owner], grid, fs / 2)
        if d.quantity == "current":
            raise LinkError(f"{d.source_id}: a current source needs its block's transfer (transfers={{block: ...}}) "
                            "to become a voltage")
        if d.quantity == "timing":
            el = blocks.get(d.node.block)
            if el is None or not hasattr(el, "jitter_rj_ui"):
                raise LinkError(f"{d.source_id}: {d.node.block!r} has no clock to attach jitter to")
            clocks.setdefault(el.name, {"rj": [], "dd": [], "extra": []})
            if isinstance(d.level, JT.DualDirac):
                clocks[el.name]["dd"].append(float(d.level.amplitude))
                how = "dual-Dirac jitter of the clock"
            elif isinstance(d.level, NS.TIMING_LEVELS):
                if not hasattr(el, "jitter_extra"):
                    raise LinkError(f"{d.source_id}: {el.name!r} takes random and dual-Dirac jitter only")
                clocks[el.name]["extra"].append(d.level)
                how = {"DutyCycle": "duty-cycle distortion of the clock", "LaneSkew": "interleaved lanes' skew of the clock",
                       "BoundedJitter":
                       "bounded uncorrelated jitter of the clock", "PeriodicJitter": "periodic jitter of the clock",
                       "FrequencyOffset": "frequency offset of the clock",
                       "SpreadSpectrum": "spread-spectrum modulation of the clock"}[type(d.level).__name__]
            else:
                clocks[el.name]["rj"].append(_rms_per_ui(d, f_b))
                how = "random jitter of the clock"
            record.append({"source_id": d.source_id, "node": d.node.label(), "element": el.name, "how": how})
            continue
        if d.per_ui and not d.node.is_slicer:
            el = blocks.get(d.node.block)
            if d.node.side != "output" or not hasattr(el, "noise_rms_v"):
                raise LinkError(f"{d.source_id}: a per-UI source is realized at a transmitter's output")
            rms = _rms_per_ui(d, f_b)
            tx_noise.setdefault(el.name, []).append(rms)
            record.append({"source_id": d.source_id, "node": d.node.label(), "element": el.name,
                           "how": "per-symbol Tx noise (held for the UI, after the FFE)", "rms": rms})
            continue
        if d.node.is_slicer:
            # a declared filter shapes the continuous density before sampling (its whole grid); any other
            # level is white per UI at the slicer (band 0 to f_b / 2)
            band = fs / 2 if isinstance(d.shaping, NS.DeclaredFilter) else f_b / 2
            rms = NS.slicer_rms(d, _native_grid(d, np.linspace(0.0, band, 4097)), band)
            src = NoiseSource.voltage(d.source_id, f_hz=[0.0, f_b / 2], psd_v2_per_hz=[2 * rms**2 / f_b] * 2)
            record.append({"source_id": d.source_id, "node": "slicer", "how": "white per UI at the slicer",
                           "slicer_rms": rms})
        else:
            if d.shaping != "chain":
                raise LinkError(f"{d.source_id}: '{d.shaping}' shaping is realizable at the slicer only "
                                "(downstream blocks would shape it)")
            if d.node.block not in through:
                raise LinkError(f"{d.source_id}: {d.node.block!r} is not on the through path")
            i = through.index(d.node.block)
            on_samples = sampler_at is not None and (i > sampler_at or (i == sampler_at and d.node.side == "output"))
            r = NS.density(d, grid if not on_samples else np.linspace(0, f_b / 2, 4097),
                           (f_b if on_samples else fs) / 2)
            notes += list(r.warnings)
            src = NoiseSource.voltage(d.source_id, f_hz=r.f_hz, psd_v2_per_hz=r.psd)
            record.append({"source_id": d.source_id, "node": d.node.label(), "how": "realized at the node, "
                           "shaped by the blocks downstream", **({"assumed": list(r.warnings)} if r.warnings else {})})
        by_node.setdefault(d.node.label(), []).append((d.source_id, src))
        node_of[d.node.label()] = d.node

    said = _tia_noise_beside(blocks, by_node)          # a TIA's own noise beside another voltage at its output
    for text in said:
        _warn_outside(text, TiaNoiseDoubleCountWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
    notes += said
    said = _ctle_noise_beside(blocks, by_node)         # a CTLE's own noise beside another voltage at its input or output
    for text in said:
        _warn_outside(text, CtleNoiseDoubleCountWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
    notes += said
    said = _ctle_noise_beside(blocks, by_node, TxDriver, "the driver draws its own")    # a driver's own noise beside another
    for text in said:
        _warn_outside(text, TxFrontEndDoubleCountWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
    notes += said

    for name, rms in tx_noise.items():                 # the transmitter's noise is the declared noise
        blocks[name] = dataclasses.replace(blocks[name], noise_rms_v=_rss(rms),
                                             snr_tx_db=None)
    for name, c in clocks.items():                     # the clock's jitter is the declared jitter
        if len(c["dd"]) > 1:
            raise LinkError(f"{name!r}: more than one dual-Dirac jitter source at one clock")
        el = blocks[name]
        rj = _rss(c["rj"]) if c["rj"] else el.jitter_rj_ui
        dd = c["dd"][0] if c["dd"] else el.jitter_dd_ui
        # a declared mechanism replaces the block's of its kind; the block's others stay
        kinds = {type(lv) for lv in c["extra"]}
        kept = tuple(lv for lv in getattr(el, "jitter_extra", ()) if type(lv) not in kinds)
        extra = {"jitter_extra": kept + tuple(c["extra"])} if c["extra"] else {}
        if (rj, dd) != (el.jitter_rj_ui, el.jitter_dd_ui) or extra:      # the hold's delay stays
            blocks[name] = dataclasses.replace(el, jitter_rj_ui=rj, jitter_dd_ui=dd, **extra)

    # adders, inserted from the back so earlier indices stay valid
    placements = []
    for label, srcs in by_node.items():
        nd = node_of[label]
        if nd.is_slicer:
            pos, kind = slicer_at, "samples"
        else:
            if nd.block not in through:
                raise LinkError(f"node {label!r}: {nd.block!r} is not on the through path")
            i = through.index(nd.block)
            pos = i if nd.side == "input" else i + 1
            kind = "samples" if sampler_at is not None and pos > sampler_at else "waveform"
        name = names.get(label, f"noise@{label}")
        if name in blocks:
            raise LinkError(f"block name {name!r} is taken")
        ids = [sid for sid, _ in srcs]
        coh = None
        if nset.coherence is not None:
            n_set = len(nset.declarations)
            idx = [index[s] for s in ids if index.get(s, n_set) < n_set]
            sub = nset.coherence[np.ix_(idx, idx)] if len(idx) == len(ids) else None
            if sub is not None and not np.allclose(sub, np.eye(len(ids))):
                coh = sub
        adder = NoiseAdder(name, tuple(s for _, s in srcs), tb, kind=kind, n_fft=16 if nd.is_slicer else n_fft,
                           coherence=coh)
        placements.append((pos, adder))
        for rec in record:
            if rec["source_id"] in ids:
                rec["element"] = name
    for i, j, rho in nset.correlated_pairs():
        a, b = decls[i], decls[j]
        if a.node.label() != b.node.label():
            raise NotImplementedError(f"coherence {rho:g} between {a.source_id!r} and {b.source_id!r} at different "
                                      "nodes is not realized; declare correlated sources at one node")
    # an aggressor that joins before a block keeps joining there, so it is added after the noise
    for pos, adder in sorted(placements, key=lambda p: -p[0]):
        blocks[adder.name] = adder
        through.insert(pos, adder.name)
    new = Link(blocks=blocks, through=tuple(through), aggressors=list(link.aggressors), routes=list(link.routes),
               adapters=dict(link.adapters), feeds=dict(link.feeds), feed_symbols=dict(link.feed_symbols), _said=link._said)
    return PlacedNoise(new, record, tuple(dict.fromkeys(notes)), _fields_set(tx_noise, clocks))


def _bends(block) -> bool:
    """Whether ``block`` runs a curve that is not linear on its output (its ``transfer_curve``, or a stated one)."""
    if block is None or getattr(block, "bypass", False):
        return False
    curves = (*getattr(block, "_curves", ()), getattr(block, "transfer_curve", None))
    return any(c is not None and not c.is_linear for c in curves)


def _measured(block) -> bool:
    """Whether ``block`` is built from a measurement and holds noise of its own: a measured :class:`~linkelf.blocks.analog.Tia`."""
    return getattr(block, "sparams", None) is not None and callable(getattr(block, "block_noise", None))


def _referred_through_section(link: Link, d, grid, nyquist: float, tb, sections: dict, rules=None):
    """A measured TIA's input-referred current ``d`` as a voltage after its network section, and that section's name.

    The noise is referred as the photocurrent is: S_out(f) = S_in(f) abs(h(f))^2, h the section's transfer from its current source to the
    voltage at its load, as cascaded (:class:`~linkelf.blocks.network.NetworkSection`'s linear view), and it joins at the output of the
    section's load, the RxPort that closes it. That is the noise current added where the photocurrent enters the section: exact when
    the TIA's input is the source's own node, and the convention of a TIA's input-referred noise stated with its photodiode attached
    when pieces (a bond wire, a pad) lie between them. The section is cascaded with ``rules``, the run's own (None: the default
    rules, as :meth:`Link.with_sections <linkelf.blocks.link.Link.with_sections>` with none)."""
    from linkelf.blocks.link import _views
    from linkelf.blocks.network import NetworkSection

    span = next((s for s in link.network_spans() if d.owner in s.names), None)
    if span is None:
        raise LinkError(f"{d.source_id}: {d.owner!r} is measured but in no network section")
    last = link.blocks[span.names[-1]]
    if getattr(last, "side", "") != "load":
        raise LinkError(f"{d.source_id}: the input noise of the measured {d.owner!r} joins after its network section "
                        f"{span.section_name!r}, which ends at a block's own input port; close the section with an RxPort block so "
                        "that the noise can join after it")
    if span.section_name not in sections:
        members = [link.blocks[m] for m in span.names if "two_port" in _views(link.blocks[m])]
        sections[span.section_name] = NetworkSection(span.section_name, members, tb, span.source, span.load,
                                                     **({} if rules is None else {"rules": rules}))
    sec = sections[span.section_name]
    if sec.input_unit != "A" or sec.output_unit != "V":
        raise LinkError(f"{d.source_id}: the input-referred current of the measured {d.owner!r} is referred through its network "
                        f"section {span.section_name!r} as the photocurrent is, so the section takes a current (a Norton port) and "
                        f"gives a voltage; it takes {sec.input_unit} and gives {sec.output_unit}. Give the TIA's noise at the block "
                        "after the section instead")
    psd = NS.density(d, grid, nyquist).psd * np.abs(sec.linear(grid).h) ** 2
    node = NS.Node(span.names[-1], "output")
    return (NS.NoiseDeclaration(d.source_id, "voltage", NS.Psd(np.asarray(grid, dtype=float), psd), node, "chain", "output", d.block,
                                d.per_ui, d.slicer_rms_v, d.note), span.section_name)


def _tia_noise_beside(blocks: dict, by_node: dict) -> list[str]:
    """A text per TIA whose own noise form is placed at its output beside a voltage of another source declared there, or declared
    there while the block holds a form: every source is added, so the same noise may be counted twice."""
    out = []
    for label, srcs in by_node.items():
        block, _, side = label.rpartition(".")
        el = blocks.get(block)
        if side != "output" or not isinstance(el, Tia):
            continue
        own = set(_declared_ids(el))
        forms = el._noise_forms()
        others = [sid for sid, _ in srcs if sid not in own]
        if forms and others:
            out.append(f"{block}: its own noise ({', '.join(forms)}) and the voltage noise {', '.join(others)} declared at its output "
                       "are both placed and added, so the same noise may be counted twice: keep one")
    return out


def _ctle_noise_beside(blocks: dict, by_node: dict, kind=Ctle, why: str = "the CTLE draws its own") -> list[str]:
    """A text per CTLE node (input or output) where a voltage noise is declared while the CTLE draws noise of its own:
    the block's noise and the placed one are both added, so the same noise may be counted twice. ``kind``:
    the class of block read, a :class:`~linkelf.blocks.analog.TxDriver` as well, with ``why`` the reason the text ends with."""
    out = []
    for label, srcs in by_node.items():
        block, _, side = label.rpartition(".")
        el = blocks.get(block)
        if side not in ("input", "output") or not isinstance(el, kind) or el.bypass:
            continue
        forms = el._noise_forms()
        if forms and srcs:
            out.append(f"{block}: its own noise ({', '.join(forms)}) and the voltage noise {', '.join(sid for sid, _ in srcs)} declared "
                       f"at its {side} are both added, so the same noise may be counted twice: keep one ({why})")
    return out


def _declared_ids(block) -> tuple:
    """The source ids of the declaration a block holds of its own noise (``block_noise()``, a
    :class:`~linkelf.core.noise.declarations.BlockNoise`: a :class:`~linkelf.blocks.analog.Tia`'s), each with a level that is not a flat
    density of 0. Read from the block, not its stages, which a run lists once (:meth:`~linkelf.blocks.base.Block.runner`). A measured
    block's noise counts too (its input noise is referred through its section)."""
    make = getattr(block, "block_noise", None)
    if not callable(make):
        return ()
    bn = make()
    return tuple(d.source_id for d in (getattr(bn, "input", None), getattr(bn, "output", None))
                 if d is not None and hasattr(d, "source_id") and getattr(d.level, "density", 1.0) != 0)


def _unplaced_block_noise(link) -> list[str]:
    """A warning per block on a link whose declared noise (a :class:`~linkelf.blocks.analog.Tia`'s ``noise_a_per_rthz``, held as a
    declaration on its stages) reaches no run, because nothing placed it: :func:`place_noise` (``configure(..., noise=...)``) puts
    each declaration on the link as a :class:`NoiseAdder` holding a source of its id, and no adder on this link holds one.
    Every engine says so; none changes a value."""
    placed = {s.source_id for b in link.blocks.values() if isinstance(b, NoiseAdder) and not b.bypass for s in b.noise}
    on_paths = [*link.through, *(n for a in link.aggressors for n in a.blocks), *(n for c in link.feeds.values() for n in c)]
    out = []
    for n in dict.fromkeys(on_paths):
        b = link.blocks[n]
        if b.bypass:
            continue
        missing = [i for i in _declared_ids(b) if i not in placed]
        if missing:
            out.append(f"{n}: its noise ({', '.join(missing)}) is a declaration that reaches a run only when configure places it "
                       f"(configure(link, profile, noise=NoiseSet(blocks=({n}.block_noise(),)), noise_options={{'transfers': "
                       f"{{{n!r}: {n}.transfer}}}})), and nothing on this link holds it: the run leaves it out")
    return out


def _unweighed_block_noise(link) -> list[str]:
    """A warning per block on a link's paths whose ``noise`` a statistical run does not weigh. A walk (and the
    internal pattern walk) read a block's noise from the stages that declare it (a :class:`~linkelf.blocks.stages.Source`'s ``declares``);
    a block that holds sources in ``noise`` and declares them on no stage (a :class:`~linkelf.blocks.analog.TxDriver`, a filter, a
    network piece) has them weighed by nothing. A bypassed block has no stage on a path and says nothing. No value changes. A block
    that sends a route, a clock recovery on none of the paths, is read too: a timing source in a
    :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``noise`` is weighed by neither engine, and a time-domain run says so as well."""
    on_paths = [*link.through, *(n for a in link.aggressors for n in a.blocks), *(n for c in link.feeds.values() for n in c),
                *(r.source for r in link.routes if r.source in link.blocks)]
    out = []
    for n in dict.fromkeys(on_paths):
        b = link.blocks[n]
        held = getattr(b, "noise", ())
        if b.bypass or not held:
            continue
        try:
            declared = any(isinstance(st, Source) and st.declares for st in b.stages())
        except NotImplementedError:                              # a block with no stages: the walk refuses it by its own message
            continue
        if not declared:
            out.append(f"{n}: the noise it holds ({', '.join(str(getattr(d, 'source_id', d)) for d in held)}) is declared on none of "
                       "its stages, so the statistical engine weighs it nowhere and it is not in this result; give it to "
                       "configure(link, ..., noise=...) or to a NoiseAdder after the block")
    return out


#: whether a run inside another run keeps its :class:`BlockNoiseNotTakenWarning` to itself, the outer run raising its own
_SAID_BY_THE_CALLER = contextvars.ContextVar("linkelf_block_noise_said_by_the_caller", default=False)


@contextlib.contextmanager
def _noise_said_by_the_caller():
    """While it is entered, :func:`_warn_noise_not_taken` raises nothing: for the runs a run makes of its own link (the pattern
    walk's noiseless time-domain passes, the screen's walk of its stand-in), so that a block is named once per run. The inner
    run's result still holds the text. The warnings' filters and registries are not touched."""
    token = _SAID_BY_THE_CALLER.set(True)
    try:
        yield
    finally:
        _SAID_BY_THE_CALLER.reset(token)


def _warn_noise_not_taken(said, stacklevel: int = 3) -> None:
    """Raise :class:`BlockNoiseNotTakenWarning` for each text of ``said`` (one per block), at the caller of the engine's run."""
    if _SAID_BY_THE_CALLER.get():
        return
    for text in said:
        warnings.warn(text, BlockNoiseNotTakenWarning, stacklevel=stacklevel)


def _fields_set(tx_noise: dict, clocks: dict) -> dict:
    """``{block: fields}`` the placement set from the declarations (:attr:`PlacedNoise.fields`): a transmitter's per-UI noise, and
    a clock's random, dual-Dirac and other jitter, each only where a declaration placed one."""
    out: dict = {name: ("noise_rms_v", "snr_tx_db") for name in tx_noise}
    for name, c in clocks.items():
        got = [f for f, key in (("jitter_rj_ui", "rj"), ("jitter_dd_ui", "dd"), ("jitter_extra", "extra")) if c[key]]
        out[name] = tuple(sorted({*out.get(name, ()), *got}))
    return out
