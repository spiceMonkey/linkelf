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

import dataclasses
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.noise import jitter as JT
from linkelf.core.noise.streams import correlated_noise_new, noise_read, noise_source_stream, sine_noise_new
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase, same_quantity
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.stages import Source

__all__ = ["NoiseAdder", "PlacedNoise", "place_noise", "SineInterferer"]


@dataclass
class NoiseAdder(Block):
    """Adds the voltage noise sources ``noise`` (one-sided PSD or distribution, in V^2/Hz or V).

    ``kind="waveform"``: the streams run at the sample rate 1 / dt; ``kind="samples"``: at the symbol
    rate (one value per UI, e.g. noise referred to the slicer). ``coherence``: correlation of the
    (Gaussian) sources' white inputs, one row per source; None: independent. The time domain shapes each source from those inputs by its
    own zero-phase filter, so their sum has the density sum_ij C_ij sqrt(S_i S_j), which a walk and the pattern path carry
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
        if self.noise and same_quantity(self.noise) != "voltage":
            raise ValueError(f"{self.name}: a noise adder takes voltage sources; timing goes to a sampler or Tx")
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
                transfers: dict | None = None, f_hz=None) -> PlacedNoise:
    """The link with ``noise`` (declarations) realized for the time-domain engine.

    Parameters
    ----------
    link : Link
        Through path (and aggressors); the placement inserts noise adders into the through path.
    noise : NoiseSet or sequence of NoiseDeclaration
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
        (a TIA's input noise reaches its output through Z_T) and input-referred voltage sources.
    f_hz : array_like, optional
        Frequency grid the densities are tabulated on (default 0 to fs / 2, 16,385 points).

    Returns
    -------
    PlacedNoise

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
      (RJ sources add in variance), and its ``jitter_extra``, set to the declared duty-cycle, bounded,
      periodic and frequency-offset levels. A transmitter given jitter here delays its output (its
      jittered hold); a bench that computes sampling phases builds the transmitter with the same jitter.
      A declared dual-Dirac and a declared duty-cycle, bounded or periodic level at one clock are its two levels of jitter, and the
      placed block warns of them as when built so (:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`).
    - **Input-referred** sources of a block in ``transfers`` are referred to its output
      (:func:`~linkelf.core.noise.declarations.refer`); current sources must be.
    - **Coherence** between sources at the same node is realized (correlated streams); between sources
      at different nodes it is not implemented (an error).
    """
    if isinstance(noise, NS.NoiseSet):
        nset = noise
    else:
        nset = NS.NoiseSet(tuple(noise))
    tb = next(el.timebase for el in link.blocks.values() if getattr(el, "timebase", None) is not None)
    fs, f_b = 1 / tb.dt_s, 1 / tb.ui_s
    grid = np.linspace(0.0, fs / 2, (1 << 14) + 1) if f_hz is None else np.asarray(f_hz, dtype=float)
    decls, notes = nset.resolved(grid, fs / 2)
    notes = list(notes)
    names = dict(names or {})
    transfers = dict(transfers or {})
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

    for d in decls:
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
                how = {"DutyCycle": "duty-cycle distortion of the clock", "BoundedJitter":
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

    for name, rms in tx_noise.items():                 # the transmitter's noise is the declared noise
        blocks[name] = dataclasses.replace(blocks[name], noise_rms_v=_rss(rms),
                                             snr_tx_db=None)
    for name, c in clocks.items():                     # the clock's jitter is the declared jitter
        if len(c["dd"]) > 1:
            raise LinkError(f"{name!r}: more than one dual-Dirac jitter source at one clock")
        el = blocks[name]
        rj = _rss(c["rj"]) if c["rj"] else el.jitter_rj_ui
        dd = c["dd"][0] if c["dd"] else el.jitter_dd_ui
        extra = {"jitter_extra": tuple(c["extra"])} if c["extra"] else {}
        if (rj, dd) != (el.jitter_rj_ui, el.jitter_dd_ui) or extra:
            delay = getattr(el, "delay_samples", None)
            blocks[name] = dataclasses.replace(el, jitter_rj_ui=rj, jitter_dd_ui=dd, **extra)
            if delay is not None and blocks[name].delay_samples != delay:
                notes.append(f"{name}: the declared jitter delays its output by {blocks[name].delay_samples} samples "
                             "(build sampling phases from the placed link, or give the jitter when building it)")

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
               adapters=dict(link.adapters), feeds=dict(link.feeds))
    return PlacedNoise(new, record, tuple(dict.fromkeys(notes)), _fields_set(tx_noise, clocks))


def _declared_ids(block) -> tuple:
    """The source ids of the declaration a block holds of its own noise (``block_noise()``, a
    :class:`~linkelf.core.noise.declarations.BlockNoise`: a :class:`~linkelf.blocks.analog.Tia`'s), each with a level that is not a flat
    density of 0. Read from the block, not its stages, which a run lists once (:meth:`~linkelf.blocks.base.Block.runner`)."""
    make = getattr(block, "block_noise", None)
    if not callable(make) or getattr(block, "sparams", None) is not None:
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


def _fields_set(tx_noise: dict, clocks: dict) -> dict:
    """``{block: fields}`` the placement set from the declarations (:attr:`PlacedNoise.fields`): a transmitter's per-UI noise, and
    a clock's random, dual-Dirac and other jitter, each only where a declaration placed one."""
    out: dict = {name: ("noise_rms_v", "snr_tx_db") for name in tx_noise}
    for name, c in clocks.items():
        got = [f for f, key in (("jitter_rj_ui", "rj"), ("jitter_dd_ui", "dd"), ("jitter_extra", "extra")) if c[key]]
        out[name] = tuple(sorted({*out.get(name, ()), *got}))
    return out
