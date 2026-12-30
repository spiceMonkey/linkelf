"""Data types exchanged between functions, blocks and engines.

Each type says which domain its numbers live in (time, frequency or statistical), on which grid,
in which unit, and which noise source or block it came from.

Arrays are batch-first: leading axes are cases (channels, settings, seeds), the last axis is the
grid (samples, frequencies, bins).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np

__all__ = ["TimeBase", "Chunk", "Response", "Spectrum", "Distribution", "Quantity", "NoiseSource",
           "SettingUpdate", "Stimulus", "FigureSource", "FIGURE_SOURCE_KINDS"]


@dataclass(frozen=True)
class TimeBase:
    """The engine's time grid: one unit interval split into ``samples_per_ui`` samples."""

    ui_s: float
    samples_per_ui: int = 32          # M = 32 by default, as in COM

    def __post_init__(self):
        if not self.ui_s > 0:
            raise ValueError("ui_s must be positive")
        if int(self.samples_per_ui) != self.samples_per_ui or self.samples_per_ui < 1:
            raise ValueError("samples_per_ui must be a positive integer")

    @property
    def dt_s(self) -> float:
        return self.ui_s / self.samples_per_ui

    def symbol_of_sample(self, sample_index: int) -> int:
        """The symbol (UI) an absolute sample index falls in."""
        return sample_index // self.samples_per_ui


@dataclass(frozen=True)
class Chunk:
    """The data passed to a block in one call of the time-domain engine (``chunk_size`` UI).

    Kinds: ``"waveform"`` (samples on the engine grid, V or A), ``"samples"`` (one value per UI at the
    sampling instants, V), ``"symbols"`` (the data sequence), ``"timing"`` (one time offset per
    UI, in UI: a clock's jitter, the displacement of edges or sampling instants) and ``"field"`` (an
    optical field on the engine grid).

    A ``"field"`` chunk holds the complex envelope E(t) of the optical field in sqrt(W), so that |E|^2 is the power in
    W (the convention of :mod:`linkelf.core.signal.optical.field`), with ``carrier_hz``, the optical frequency the envelope is taken
    around. Its values have shape (n,) for one polarization component, or (2, n) for two (a Jones pair):
    :func:`~linkelf.system.config.configure` chooses one or two for the whole link. Its unit is ``"sqrt(W)"``. An
    electrical chunk has no carrier.

    ``start`` is the absolute index of the first entry (samples for ``"waveform"`` and ``"field"``, symbols for the
    other kinds), counted from the start of the run. Blocks and engines align data by these
    indices, never by call boundaries.

    Raises
    ------
    ValueError
        A field chunk that is not complex, has another shape, or has no carrier above 0 Hz; an electrical chunk with a
        carrier.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> c = Chunk(np.ones((2, 16), complex), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> c.n, c.polarizations
    (16, 2)
    """

    values: np.ndarray
    start: int
    timebase: TimeBase
    kind: Literal["waveform", "samples", "symbols", "timing", "field"] = "waveform"
    unit: str = "V"
    carrier_hz: float | None = None

    def __post_init__(self):
        if self.kind == "field":
            shape = np.shape(self.values)
            if not np.iscomplexobj(self.values) or not (len(shape) == 1 or (len(shape) == 2 and shape[0] == 2)):
                raise ValueError(f"a field chunk holds complex samples of shape (n,) or (2, n), not {np.asarray(self.values).dtype} "
                                 f"{shape}")
            if self.carrier_hz is None or not self.carrier_hz > 0:
                raise ValueError("a field chunk needs its carrier_hz, above 0 Hz")
        elif self.carrier_hz is not None:
            raise ValueError(f"a {self.kind} chunk is electrical and has no carrier")

    @property
    def n(self) -> int:
        return int(np.shape(self.values)[-1])

    @property
    def polarizations(self) -> int:
        """Of a field chunk, its polarization components, 1 or 2; 0 for an electrical chunk."""
        if self.kind != "field":
            return 0
        return 1 if np.ndim(self.values) == 1 else 2

    @property
    def stop(self) -> int:
        return self.start + self.n


@dataclass(frozen=True)
class Response:
    """The description of a linear path: impulse, pulse or frequency response.

    Time responses use ``timebase`` (sample spacing dt_s); frequency responses use ``f_hz``.
    """

    kind: Literal["impulse", "pulse", "frequency"]
    values: np.ndarray
    timebase: TimeBase | None = None
    f_hz: np.ndarray | None = None
    unit: str = "V/V"

    def __post_init__(self):
        if self.kind == "frequency" and self.f_hz is None:
            raise ValueError("a frequency response needs f_hz")
        if self.kind != "frequency" and self.timebase is None:
            raise ValueError("a time response needs a timebase")


@dataclass(frozen=True)
class Spectrum:
    """One-sided power spectral density of one noise source, on ``f_hz``."""

    f_hz: np.ndarray
    psd: np.ndarray
    unit: str = "V^2/Hz"


@dataclass(frozen=True)
class Distribution:
    """A binned probability distribution (PDF) on uniformly spaced bin centres ``x``."""

    x: np.ndarray
    p: np.ndarray
    unit: str = "V"

    @property
    def bin_width(self) -> float:
        return float(self.x[1] - self.x[0]) if len(self.x) > 1 else 0.0


Quantity = Literal["voltage", "current", "timing"]

_UNITS: dict[str, tuple[str, ...]] = {
    "voltage": ("V^2/Hz", "V"),        # spectrum unit, distribution unit
    "current": ("A^2/Hz", "A"),
    "timing": ("UI^2/Hz", "UI"),
}


@dataclass(frozen=True)
class NoiseSource:
    """An elementary, independent noise source: one entry in the noise ledger.

    One class for every kind of noise, with ``quantity`` saying what it disturbs:

    - ``"voltage"``: amplitude noise (thermal, crosstalk, quantization), in V^2/Hz or V;
    - ``"current"``: a noise current on a waveform in A (a TIA's input-referred noise where it joins the photocurrent), in A^2/Hz
      or A;
    - ``"timing"``: jitter (random, PLL phase noise, sinusoidal, dual-Dirac), in UI^2/Hz or UI.

    Give it a ``spectrum`` (one-sided PSD) or a ``distribution`` (for bounded or non-Gaussian
    sources such as dual-Dirac jitter), or both. The unit must match the quantity; anything that
    combines sources refuses to mix quantities, and timing becomes voltage only through an explicit
    conversion (the pulse-response slope at the slicer, or the sampling instant in the time domain).

    The description is referred to the output of the block that declares it; the engines carry
    it to the slicer, so every run can report a per-source budget. ``coherence_group``
    is reserved for correlated sources (default: independent). ``signal_dependent`` marks sources
    whose level depends on the signal (shot noise, RIN, beat noise), block-level work for later.
    """

    source_id: str
    quantity: Quantity
    spectrum: Spectrum | None = None
    distribution: Distribution | None = None
    coherence_group: str | None = None
    signal_dependent: bool = False

    def __post_init__(self):
        if self.quantity not in _UNITS:
            raise ValueError(f"{self.source_id}: quantity must be 'voltage', 'current' or 'timing'")
        if self.spectrum is None and self.distribution is None:
            raise ValueError(f"{self.source_id}: give a spectrum, a distribution, or both")
        psd_unit, dist_unit = _UNITS[self.quantity]
        if self.spectrum is not None and self.spectrum.unit != psd_unit:
            raise ValueError(f"{self.source_id}: {self.quantity} spectrum must be in {psd_unit}, "
                             f"got {self.spectrum.unit}")
        if self.distribution is not None and self.distribution.unit != dist_unit:
            raise ValueError(f"{self.source_id}: {self.quantity} distribution must be in {dist_unit}, "
                             f"got {self.distribution.unit}")

    @classmethod
    def voltage(cls, source_id: str, *, f_hz=None, psd_v2_per_hz=None, x_v=None, p=None, **kw):
        return cls(source_id, "voltage", *_parts(f_hz, psd_v2_per_hz, x_v, p, "voltage"), **kw)

    @classmethod
    def current(cls, source_id: str, *, f_hz=None, psd_a2_per_hz=None, x_a=None, p=None, **kw):
        return cls(source_id, "current", *_parts(f_hz, psd_a2_per_hz, x_a, p, "current"), **kw)

    @classmethod
    def timing(cls, source_id: str, *, f_hz=None, psd_ui2_per_hz=None, x_ui=None, p=None, **kw):
        return cls(source_id, "timing", *_parts(f_hz, psd_ui2_per_hz, x_ui, p, "timing"), **kw)


def _parts(f_hz, psd, x, p, quantity):
    psd_unit, dist_unit = _UNITS[quantity]
    spec = None if psd is None else Spectrum(np.asarray(f_hz, float), np.asarray(psd, float), psd_unit)
    dist = None if x is None else Distribution(np.asarray(x, float), np.asarray(p, float), dist_unit)
    return spec, dist


def same_quantity(sources) -> Quantity:
    """The common quantity of ``sources``; raises if they mix voltage, current and timing."""
    qs = {s.quantity for s in sources}
    if len(qs) != 1:
        raise ValueError(f"cannot combine noise of different quantities: {sorted(qs)}; "
                         "convert them to one explicitly first")
    return qs.pop()


@dataclass(frozen=True)
class SettingUpdate:
    """A setting one block sends to another during a time-domain run (new Tx FFE taps from
    training, a sampling phase, a CTLE index), tagged with the absolute symbol index from which it
    applies.

    Reserved: used from feedback mode on (Live loops that cross blocks). The statistical engine
    and linear block mode take settings from profiles or solve them once, and pass no updates.
    """

    name: str
    value: object
    apply_at_symbol: int
    source: str = ""
    meta: dict = field(default_factory=dict)


@dataclass(frozen=True)
class Stimulus:
    """The data sent in a time-domain run: a run input, not part of the link or the profile.

    ``pattern`` names a shared generator ("PRBS13Q", "SSPRQ", "PRBS31Q", "SSPR", ...) or "symbols" for a given sequence.
    A name alone is not the standard's sequence: with ``convention=None``, the default, "PRBS13Q" and "PRBS31Q" are a PRBS of
    that order from the register's last stage, mapped to PAM4, a pattern with the same statistics and period but not the
    symbols IEEE 802.3 defines; ``convention="802.3"`` draws the standard's own (below). SSPRQ and the square wave are the
    standard's in either case. Modulation (NRZ, PAM4 levels)
    comes from the profile, which may also name the pattern a standard requires for a measurement;
    a run that uses another pattern records that in its provenance.

    ``convention`` says how a shift-register pattern is drawn. None: a PRBS from the register's last stage
    (:func:`~linkelf.core.signal.sources.symbols.lfsr_chunk`), what earlier results depend on; ``"802.3"``: IEEE 802.3's
    registers (:func:`~linkelf.core.signal.sources.symbols.prbs13q`, :func:`~linkelf.core.signal.sources.symbols.prbs31q`),
    the sequences of 802.3-2022 120.5.11.2. SSPRQ has only 802.3's definition (120.5.11.2.3), whichever is given, and SSPR,
    the NRZ short stress pattern random, only OIF-CEI-04.0 Annex 2.D.2's.

    ``seed`` is not read by any run: a run's symbols and noise are seeded by its own ``seed`` argument
    (``TimeDomainEngine.run(..., seed=...)``), the one root every stream is spawned from, and a time-domain run given a
    stimulus with a ``seed`` says so in its warnings. ``start_state`` is what places a pattern.
    """

    pattern: str
    seed: int | None = None
    symbols: np.ndarray | None = None      # for pattern == "symbols"
    start_state: int | None = None         # generator state, where the pattern has one
    convention: str | None = None          # None or "802.3": how a shift-register pattern is drawn

    def __post_init__(self):
        if self.pattern == "symbols" and self.symbols is None:
            raise ValueError('pattern "symbols" needs the symbols')
        if self.convention not in (None, "802.3"):
            raise ValueError(f'convention is None or "802.3", not {self.convention!r}')


#: what a stated figure comes from (:class:`FigureSource`): a design's own target, a simulation, a measurement, a
#: standard's value, an exploration (a value tried, not claimed), or the circuit that derived it
FIGURE_SOURCE_KINDS = ("design", "simulation", "measurement", "standard", "exploration", "circuit")


@dataclass(frozen=True)
class FigureSource:
    """Where a stated figure comes from: a noise density, a 1 dB point, a THD, a swing.

    A block's system level states its figures with their source, so that a report can print each figure's kind beside its value, and a
    circuit attached to the block (``with_circuit``) can say which figure it replaced and which it kept. Optional in a script; a
    design profile gives one for every figure it states.

    Parameters
    ----------
    kind : str
        One of :data:`FIGURE_SOURCE_KINDS`: ``"design"`` (the design's own target), ``"simulation"``, ``"measurement"``,
        ``"standard"`` (a clause's value), ``"exploration"`` (a value tried, not claimed) or ``"circuit"`` (derived by a circuit).
    note : str, default ""
        Free text: the data sheet, the run, the clause.

    Raises
    ------
    ValueError
        A kind not in :data:`FIGURE_SOURCE_KINDS`.

    Examples
    --------
    >>> FigureSource("measurement", "data sheet, 25 C")
    FigureSource(kind='measurement', note='data sheet, 25 C')
    >>> str(FigureSource("design"))
    'design'
    """

    kind: str
    note: str = ""

    def __post_init__(self):
        if self.kind not in FIGURE_SOURCE_KINDS:
            raise ValueError(f"a figure's source is one of {FIGURE_SOURCE_KINDS}, not {self.kind!r}")
        if not isinstance(self.note, str):
            raise ValueError(f"a figure source's note is text, not {type(self.note).__name__}")

    def __str__(self) -> str:
        return self.kind if not self.note else f"{self.kind}: {self.note}"
