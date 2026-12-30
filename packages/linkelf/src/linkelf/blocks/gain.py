"""The VGA in the signal chain.

:class:`Vga` is a building block, normally right after the TIA: gain with a range and a step, an optional
bandwidth and its noise, and no compression of its own: the ADC is what clips, unless a curve is
given (:meth:`~linkelf.blocks.base.Block.with_curve`). Whether it is bypassed
is a system configuration choice: ``bypass=True`` keeps the block, so the block names and the seeded
streams of every other block stay as they were.

What sets its gain is not here. :class:`~linkelf.engines.adapters.GainControl` is an adapter of the link, off the
through path.
"""

from __future__ import annotations

import dataclasses
import warnings
from dataclasses import dataclass, field

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.operators.sampled_filters import discretize_zpk, sos_response
from linkelf.core.noise.streams import noise_read, noise_source_stream
from linkelf.core.signal.analog.vga import vga_bandwidth_zpk, vga_gain, vga_gain_linear
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase
from linkelf.blocks.base import Knob, LinearView, ProcessResult
from linkelf.blocks.network import SparamsOption
from linkelf.blocks.stages import Filter, Source
from linkelf.warn import TableRangeWarning

__all__ = ["Vga"]

#: the modes of :class:`GainControl`
GAIN_MODES = ("off", "fixed", "live")


@dataclass
class Vga(SparamsOption):
    """Variable gain amplifier on the waveform.

    Chain inside the block: input noise, gain, bandwidth, output noise. It saturates only with a curve in its slot
    (:meth:`~linkelf.blocks.base.Block.with_curve`), which acts before the output noise joins (rule 1).

    ``gain_db`` is the requested gain; ``setting`` (:class:`~linkelf.core.signal.analog.vga.VgaGain`) holds what the
    limits ``gain_min_db``, ``gain_max_db`` and the step ``gain_step_db`` make of it, and
    ``observables["gain_db"]`` reports the gain in force at the end of each chunk.

    ``bandwidth_hz``: one real pole (:func:`~linkelf.core.signal.analog.vga.vga_bandwidth_zpk`), bilinear like
    :class:`~linkelf.blocks.linear.RationalFilter`; None: flat.

    ``noise_declared``: noise declarations (:func:`~linkelf.core.noise.devices.vga_noise`, or
    :class:`~linkelf.core.noise.declarations.NoiseDeclaration` and
    :class:`~linkelf.core.noise.declarations.BlockNoise`), each on this block's ``"input"`` or ``"output"``
    node and referred to that same side. They are realized here, so a bypassed VGA has none, and
    input-referred noise follows the gain in force. Noise placed by
    :func:`~linkelf.blocks.noise.place_noise` at the VGA's nodes also works; it stays when the VGA is
    bypassed.

    ``bypass=True``: a true through (the block object itself, no noise, no filter, h = 1), with the same
    block name, so a run with and without the VGA keeps the same seeded streams everywhere else, as
    :class:`~linkelf.blocks.receiver.AdcQuantizer` with ``n_bits=None`` does.

    Linear view: the realized gain times the bandwidth's discrete response; ``noise``: the sources
    referred to the output at that gain.

    ``gain_input=True``: the gain comes from a Live :class:`GainControl`, routed by the engine in
    closed-loop mode as ``SettingUpdate("gain", gains_db, apply_at_symbol=first_ui)``, one requested gain
    per UI; UI k covers the waveform samples from ``k M + ui0_sample`` on. The VGA holds back input it
    has no gain for and emits it when the gain arrives, as a timed sampler does. ``ui0_sample``
    (default: the engine sets it to the sampling instant of UI 0) ties the gain's UIs to the sampler's, so
    a gain decided from a sample acts after that sample in simulated time.

    ``sparams``: a measurement of the block, as a table of one measurement per gain, ``{gain_db: file}`` (a path
    or a two-port block). A single measurement is the table of the present gain. The block then offers the
    two-port view and only that one, and joins the adjacent section
    (:class:`~linkelf.blocks.network.SparamsOption`). The section is cascaded at the realized gain it finds when
    it is built, so a Fixed gain control sets it before the run, a gain the table does not have is an error, and
    ``gain_input`` is refused in a section because a Live gain would need the section cascaded again during the
    run. A section realizes no noise, so ``noise_declared`` is refused with ``sparams``. ``ports`` and ``port_order``
    say how a file is read: ``ports=4`` takes both modes, so the block joins a 4-port section, and ``port_order`` is
    the file's port order, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.

    ``input_port``: the input a section ending at this block sees (an
    :class:`~linkelf.blocks.network.RxPort`). Used only when a section ends here.
    """

    name: str
    timebase: TimeBase
    gain_db: float = 0.0
    gain_min_db: float = -np.inf
    gain_max_db: float = np.inf
    gain_step_db: float = 0.0
    bandwidth_hz: float | None = None
    noise_declared: tuple = ()
    gain_input: bool = False
    ui0_sample: int | None = None
    n_fft: int = 4096
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("gain_db", "value", "dB"),)
    observables = frozenset({"gain_db"})
    through_observables = {"gain_db": 0.0}
    _noise: tuple = field(init=False, repr=False)
    setting: object = field(init=False)
    sos: object = field(init=False, repr=False)
    notes: tuple = field(init=False)
    _sources: tuple = field(init=False, repr=False)
    sparams: object = None
    input_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)

    def sparams_setting(self):
        return float(self.setting.gain_db)

    def __post_init__(self):
        self.noise_declared = tuple(self.noise_declared)
        self.setting = vga_gain(self.gain_db, min_db=self.gain_min_db, max_db=self.gain_max_db,
                                step_db=self.gain_step_db)
        if self.sparams is not None:
            if self.noise_declared:
                raise ValueError(f"{self.name}: a network section realizes no noise; declare it at the block after it")
            self._take_sparams(self.sparams_setting())
        else:
            self._no_sparams_options()
        fs = 1 / self.timebase.dt_s
        self.sos = None
        if self.bandwidth_hz is not None and not self.bypass:
            self.sos = discretize_zpk(vga_bandwidth_zpk(self.bandwidth_hz), fs, "bilinear")
        grid = np.linspace(0.0, fs / 2, (1 << 12) + 1)
        decls, notes = [], []
        for d in self.noise_declared:
            if isinstance(d, NS.BlockNoise):
                ds, w = d.resolve(grid, fs / 2)
                decls += ds
                notes += w
            else:
                decls.append(d)
        by_side = {"input": [], "output": []}
        for d in decls:
            if d.quantity != "voltage" or d.node.block != self.name or d.node.side not in by_side:
                raise ValueError(f"{self.name}: {d.source_id} must be a voltage source on this block's input or output")
            if d.referred != d.node.side:
                raise ValueError(f"{self.name}: {d.source_id} joins at the {d.node.side} but is referred to the "
                                 f"{d.referred}; the gain changes, so refer it to the side where it joins")
            text = NS.noise_table_note(d.source_id, d.level, fs / 2)
            if text is not None:                       # a table that ends inside the band falls to 0 there (rule 4)
                notes.append(text)
                warnings.warn(text, TableRangeWarning, stacklevel=3)
            r = NS.density(d, grid, fs / 2)
            notes += r.warnings
            by_side[d.node.side].append(NoiseSource.voltage(d.source_id, f_hz=r.f_hz, psd_v2_per_hz=r.psd))
        self.notes = tuple(notes)
        self._sources = (tuple(by_side["input"]), tuple(by_side["output"]))
        self._noise = () if self.bypass else self._output_referred(grid)

    def _output_referred(self, grid):
        g2 = float(vga_gain_linear(self.setting.gain_db)) ** 2
        h2 = np.abs(sos_response(self.sos, grid, 1 / self.timebase.dt_s)) ** 2 if self.sos is not None else 1.0
        at_input = tuple(NoiseSource.voltage(s.source_id, f_hz=grid, psd_v2_per_hz=s.spectrum.psd * g2 * h2)
                         for s in self._sources[0])
        return at_input + self._sources[1]

    def quiet(self) -> "Vga":
        """The same gain with no noise drawn."""
        return dataclasses.replace(self, noise_declared=()) if self.noise_declared else self

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        return (Source("noise", declares=self.noise_declared),              # drawn by the code of the next stage
                Filter("gain", self.forward, h=self._h), self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        g = float(vga_gain_linear(self.setting.gain_db))
        h = np.full(f_hz.shape, g, dtype=complex)
        if self.sos is not None:
            h = h * sos_response(self.sos, f_hz, 1 / self.timebase.dt_s)
        return LinearView(f_hz=f_hz, h=h, noise=self._noise, note=f"the realized gain; {self.curve_words()}")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        if self.bypass:
            return None
        fs = 1 / timebase.dt_s
        return {"filter": None,
                "input": tuple(noise_source_stream(s, fs, rng, n_fft=self.n_fft) for s in self._sources[0]),
                "output": tuple(noise_source_stream(s, fs, rng, n_fft=self.n_fft) for s in self._sources[1]),
                "held": np.zeros(0), "held_start": 0, "gains": np.zeros(0), "gains_start": 0}

    def _amplify(self, x, gain_linear, state):
        """Input noise, gain (a number or one value per sample), bandwidth, its curve where it has output noise too, output noise."""
        st = dict(state)
        y = np.asarray(x, dtype=float)
        if st["input"]:
            st["input"], v = noise_read(st["input"], y.size)
            y = y + v
        y = y * gain_linear
        if self.sos is not None:
            y, st["filter"] = sos_chunk(self.sos, y, st["filter"])
        if self._curve_inside:
            y = self.transfer_curve.output(y)
        if st["output"]:
            st["output"], v = noise_read(st["output"], y.size)
            y = y + v
        return y, st

    @property
    def _curve_inside(self) -> bool:
        """Whether :meth:`forward` applies the block's curve itself, before its output noise joins (rule 1)."""
        curve = self.transfer_curve
        return bool(self._sources[1] and self.sparams is None and curve is not None and not curve.is_linear)

    def _running(self):
        return self.forward if self._curve_inside and not self.bypass else super()._running()

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk, not {chunk.kind}")
        if self.gain_input:
            return self._process_scheduled(chunk, state, settings)
        y, st = self._amplify(chunk.values, float(vga_gain_linear(self.setting.gain_db)), state)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "waveform", chunk.unit), state=st,
                             consumed=chunk.n, observables={"gain_db": self.setting.gain_db})

    def _process_scheduled(self, chunk, state, settings):
        """Emit the held waveform up to the last sample whose UI has a gain."""
        st = dict(state)
        m = self.timebase.samples_per_ui
        s0 = int(self.ui0_sample or 0)
        held = np.r_[st["held"], np.asarray(chunk.values, dtype=float)]
        start = st["held_start"]
        gains = st["gains"]
        for s in settings:
            if s.name != "gain":
                continue
            if s.apply_at_symbol != st["gains_start"] + gains.size:
                raise ValueError(f"{self.name}: gains must continue at UI {st['gains_start'] + gains.size}")
            v = vga_gain(np.asarray(s.value, dtype=float), min_db=self.gain_min_db, max_db=self.gain_max_db,
                         step_db=self.gain_step_db).gain_db
            gains = np.r_[gains, v]
        n = 0
        if gains.size:
            n = int(np.clip(s0 + m * (st["gains_start"] + gains.size) - start, 0, held.size))
        if n == 0:
            st.update(held=held, gains=gains)
            return ProcessResult(out=Chunk(np.zeros(0), start, chunk.timebase, "waveform", chunk.unit), state=st,
                                 consumed=chunk.n, observables={"gain_db": float(gains[0]) if gains.size else
                                                                self.setting.gain_db})
        ui = np.floor_divide(start + np.arange(n) - s0, m)                # samples before UI 0 take UI 0's gain
        g = gains[np.maximum(ui - st["gains_start"], 0)]
        y, st = self._amplify(held[:n], vga_gain_linear(g), st)
        stop = start + n
        drop = max(int((stop - s0) // m) - st["gains_start"], 0)
        st.update(held=held[n:], held_start=stop, gains=gains[drop:], gains_start=st["gains_start"] + drop)
        return ProcessResult(out=Chunk(y, start, chunk.timebase, "waveform", chunk.unit), state=st, consumed=chunk.n,
                             observables={"gain_db": float(g[-1])})
