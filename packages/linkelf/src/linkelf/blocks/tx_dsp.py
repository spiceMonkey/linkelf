"""The transmit DSP as blocks: the level table, the Tx FFE (taps or 2D LUT) and the memoryless DPD.

The transmit DSP splits into blocks, in signal order:

- :class:`PamMapper`, the **level table**: symbols to levels (:mod:`~linkelf.core.signal.dsp.mapper`);
- :class:`TxFfe`, the Tx FFE in one of two forms: ``"taps"``, the linear **FFE**, or ``"2d_lut"``, the **DPD FFE (2D LUT)**, a table
  over the main symbol and the pattern of its neighbours (:class:`~linkelf.core.operators.lut.Lut2d`);
- :class:`MemorylessDpd`, the **memoryless DPD (1D LUT)**: one sample in and one out (:class:`~linkelf.core.operators.lut.Lut1d`);
- then the DAC, :class:`~linkelf.blocks.transmitter.TxDac`, already a block.

Ahead of the level table, on the Gray-coded symbols, sits :class:`TxPrecoder`, the 1/(1+D) mod 4 precoder of IEEE Std 802.3-2022
135.5.7.2 and P802.3dj D3.3 176.7.1.2 (:mod:`~linkelf.core.signal.dsp.precoding`): off unless enabled, as a lane's precoding is.

:class:`~linkelf.blocks.transmitter.PamTransmitter` stays the reference transmitter and is assembled from them: its levels,
``ffe_taps``, ``ffe``, ``dpd`` and ``dac`` are these blocks, so a transmitter built as before gives the same numbers to the last
bit. On its own each works on chunks of one value per UI, in front of a transmitter that takes samples, as the DAC does. The
statistical engine reads the transmit DSP from the transmitter only.

**Bypass.** Each can be bypassed through the common ``bypass`` knob. A bypassed Tx FFE or memoryless DPD is a through; a bypassed
level table is the plain one, equally spaced, since a mapper has no through from symbols to levels. So the Tx FFE has three states a
search can try: bypassed (no Tx equalization), ``"taps"`` and ``"2d_lut"``. A bypassed block's adapter must be Off
(:class:`~linkelf.engines.adapters.DpdAdaptation`).

**Curves.** These are DSP blocks and carry no physical curve, so none has a curve slot. The memoryless DPD's function
is a curve, so it declares that curve as its own :class:`~linkelf.blocks.stages.TransferCurve` stage: the statistical engine then
sees a curve that is not linear and refuses the link, which the time-domain engine runs. A 2D LUT whose entries are
not a linear FFE's is a :class:`~linkelf.blocks.stages.Filter` that is not linear, taken the same way.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from linkelf.core.operators.lut import Lut1d, Lut2d, lut2d_chunk, lut2d_from_taps, lut2d_linear_part, lut2d_new
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.dpd import dpd_from_curve
from linkelf.core.signal.dsp.mapper import check_level_table, level_indices, level_table, map_levels
from linkelf.core.signal.dsp.precoding import precode
from linkelf.core.signal.dsp.taps import check_banks, fir_sparse, fir_stream
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.equalizer import TapEqualizer
from linkelf.blocks.stages import Filter, Source, TransferCurve

__all__ = ["PamMapper", "TxFfe", "MemorylessDpd", "TxPrecoder", "FFE_FORMS"]

#: the forms of a Tx FFE
FFE_FORMS = ("taps", "2d_lut")


@dataclass
class PamMapper(Block):
    """The level table: each symbol's level, ``amplitude_v`` times the normalized table.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    n_levels : int, default 4
    amplitude_v : float, default 1
        The peak, A_v: the table is normalized to it.
    levels : array_like, optional
        The normalized level table, increasing (:func:`~linkelf.core.signal.dsp.mapper.level_table`: equal spacing with R_LM, per-level
        offsets, or :func:`~linkelf.core.signal.dsp.mapper.levels_from_curve` over the peak). None: equal spacing with ``rlm``.
    rlm : float, default 1
        R_LM of the default table; with ``levels`` given it must stay 1.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"

    Notes
    -----
    Process view: a ``"symbols"`` chunk in, a ``"samples"`` chunk out, one level per UI. With the default table its levels are those
    of :func:`~linkelf.core.signal.sources.stimulus.symbol_levels`, to the last bit. Bypassed, the table is the plain one,
    ``amplitude_v * pam_levels(n_levels)``: a mapper has no through.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> m = PamMapper("map", tb, amplitude_v=0.4, levels=[-1.0, -0.25, 0.25, 1.0])
    >>> m.process(Chunk(np.array([0, 1, 3]), 5, tb, "symbols", ""), None).out.values.tolist()
    [-0.4, -0.1, 0.4]
    >>> m.with_settings(bypass=True).process(Chunk(np.array([1]), 0, tb, "symbols", ""), None).out.values.round(6).tolist()
    [-0.133333]
    """

    name: str
    timebase: TimeBase
    n_levels: int = 4
    amplitude_v: float = 1.0
    levels: tuple | None = None
    rlm: float = 1.0
    rlm_direction: str = "inner-in"
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"process"})
    KNOBS = (Knob("levels", "value"), Knob("amplitude_v", "value", "V"), Knob("rlm", "value"))
    input_kinds = frozenset({"symbols"})
    output_kind = "samples"
    table: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        if self.levels is None:
            self.table = level_table(int(self.n_levels), rlm=self.rlm, rlm_direction=self.rlm_direction)
        else:
            if self.rlm != 1:
                raise ValueError(f"{self.name}: a given level table holds any mismatch itself; leave rlm at 1")
            self.table = check_level_table(self.levels, int(self.n_levels))
            self.levels = tuple(float(v) for v in self.table)

    @property
    def is_default(self) -> bool:
        """Whether the table is today's: equal spacing with no mismatch, or bypassed."""
        return self.bypass or (self.levels is None and self.rlm == 1)

    @property
    def levels_v(self) -> np.ndarray:
        """The levels in V, ``amplitude_v`` times the table in use."""
        return self.amplitude_v * (pam_levels(int(self.n_levels)) if self.bypass else self.table)

    def no_through(self) -> str:
        return ""                            # bypassed, the table is the plain one

    def levels_of(self, symbols) -> np.ndarray:
        """The level of each symbol, in V (:func:`~linkelf.core.signal.dsp.mapper.map_levels`)."""
        return map_levels(symbols, pam_levels(int(self.n_levels)) if self.bypass else self.table, self.amplitude_v)

    def stages(self) -> tuple:
        return (Source("level table", self.forward, what="symbols"),)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "symbols":
            raise ValueError(f"{self.name} takes a symbols chunk, not {chunk.kind}")
        out = Chunk(self.levels_of(np.asarray(chunk.values, dtype=np.int64)), chunk.start, chunk.timebase, "samples", "V")
        return ProcessResult(out=out, state=state, consumed=chunk.n)

    def _bypassed(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        return self.forward(chunk, state, settings)


@dataclass
class TxFfe(TapEqualizer, Block):
    """The Tx FFE: the linear FFE (form ``"taps"``) or the DPD FFE, a 2D LUT (form ``"2d_lut"``).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    taps : array_like, default (1,)
        Form ``"taps"``: ``y[n] = sum_k c[k] x[n - k]`` on the levels, one per UI; the main tap delays the data by its index.
    form : {"taps", "2d_lut"}, default "taps"
    table : Lut2d, optional
        Form ``"2d_lut"``: the DPD FFE's table (:class:`~linkelf.core.operators.lut.Lut2d`), its one setting. Filled from taps
        (:meth:`linear_table`, :func:`~linkelf.core.operators.lut.lut2d_from_taps`) it is that FFE; from the Volterra form
        (:func:`~linkelf.core.operators.volterra.lut2d_from_volterra`), a fit or an adapter, a DPD with memory.
    floating_banks : tuple of (int, int), default ()
        As :class:`~linkelf.blocks.receiver.SymbolFFE`'s, form ``"taps"`` only.
    n_fixed : int, optional
    levels_v : array_like, optional
        Form ``"2d_lut"`` on its own: the levels its input takes (a :class:`PamMapper`'s ``levels_v``), by which it finds each
        symbol. Inside a :class:`~linkelf.blocks.transmitter.PamTransmitter` the symbols come with the levels and it is not needed.

    Notes
    -----
    Process view: a ``"samples"`` chunk in and out, one value per UI. Form ``"taps"`` runs the FIR a transmitter has always run
    (:func:`~linkelf.core.signal.dsp.taps.fir_stream`, or :func:`~linkelf.core.signal.dsp.taps.fir_sparse` with floating banks).
    Form ``"2d_lut"`` looks up its table (:func:`~linkelf.core.operators.lut.lut2d_chunk`); before the first symbol its window holds
    symbol 0, so its first ``span - 1`` outputs differ from an FFE's, which starts from zeros. With entries equal to the taps' sums
    it gives what the FFE gives for each window, to the last bit (see :mod:`linkelf.core.operators.lut` on a FIR's chunk
    boundaries).

    Linear view: the taps' response, symbol-spaced, in form ``"taps"`` or with a linear table; none for a table that is not linear.

    The equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`): a transmitter's FFE (role ``"tx_ffe"``)
    with the ideal hardware's answers for its ``taps``, applied as asked, and the ideal basis, so the designs' solve
    (:func:`~linkelf.core.signal.dsp.taps.zf_ffe`, :func:`~linkelf.core.signal.dsp.adapt.solve_taps`) gives it and a Tx FFE in the
    driver their taps alike. Bypassed, a through.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> lev = np.array([-0.3, -0.1, 0.1, 0.3])
    >>> taps = TxFfe("ffe", tb, taps=(-0.1, 0.8, -0.1))
    >>> lut = taps.with_settings(form="2d_lut", table=taps.linear_table(lev))
    >>> x = Chunk(lev[[0, 3, 3, 1, 2, 0]], 0, tb, "samples", "V")
    >>> a = taps.process(x, taps.init_state(tb, None)).out.values
    >>> b = TxFfe("lut", tb, form="2d_lut", table=lut.table, levels_v=lev).process(x, lut.init_state(tb, None)).out.values
    >>> bool(np.array_equal(a[2:], b[2:]))                     # after the first span - 1 UIs
    True
    """

    name: str
    timebase: TimeBase
    taps: tuple = (1.0,)
    form: str = "taps"
    table: Lut2d | None = None
    floating_banks: tuple = ()
    n_fixed: int | None = None
    levels_v: tuple | None = None
    equalizer_role = "tx_ffe"
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"linear", "process"})                 # a 2D LUT that is not linear: the process view only
    KNOBS = (Knob("form", "choice"), Knob("taps", "taps"), Knob("table", "value"), Knob("floating_banks", "index"))
    input_kinds = frozenset({"samples"})
    output_kind = "samples"
    tap_mask: np.ndarray | None = field(init=False, repr=False)

    def __post_init__(self):
        if self.form not in FFE_FORMS:
            raise ValueError(f"{self.name}: form is one of {FFE_FORMS}, not {self.form!r}")
        self.taps = np.atleast_1d(np.asarray(self.taps, dtype=float)).ravel()
        self.floating_banks, self.tap_mask = check_banks(self.taps, self.floating_banks, self.n_fixed, what=self.name)
        if self.form == "2d_lut":
            if not isinstance(self.table, Lut2d):
                raise ValueError(f"{self.name}: form '2d_lut' takes its table, a Lut2d")
            if self.floating_banks:
                raise ValueError(f"{self.name}: floating banks are the taps form's; a 2D LUT has its span")
        if self.levels_v is not None:
            self.levels_v = tuple(float(v) for v in check_level_table(self.levels_v, len(self.levels_v)))
        self.views = frozenset({"linear", "process"}) if self.is_linear else frozenset({"process"})

    @property
    def is_lut(self) -> bool:
        """Whether it runs its 2D LUT (form ``"2d_lut"``, not bypassed)."""
        return self.form == "2d_lut" and not self.bypass

    @property
    def is_linear(self) -> bool:
        """Whether it is a linear FFE: form ``"taps"``, bypassed, or a 2D LUT filled with a linear FFE's entries."""
        return not self.is_lut or self.table.is_linear

    @property
    def linear_taps(self) -> np.ndarray:
        """The taps of the linear FFE it is or is closest to: ``taps``; ``(1,)`` bypassed; a 2D LUT's taps, or the least-squares
        linear part of its entries (:func:`~linkelf.core.operators.lut.lut2d_linear_part`) over the levels it was filled for."""
        if self.bypass:
            return np.ones(1)
        if not self.is_lut:
            return self.taps
        if self.table.taps is not None:
            return self.table.taps
        levels = self.table.levels if self.table.levels is not None else self.levels_v
        if levels is None:
            raise ValueError(f"{self.name}: its table records no levels, so it has no linear part")
        return lut2d_linear_part(self.table, np.asarray(levels, dtype=float)).taps

    @property
    def main(self) -> int:
        """The main symbol's place: the largest tap, or the 2D LUT's ``main``."""
        return int(self.table.main) if self.is_lut else int(np.argmax(np.abs(self.linear_taps)))

    def linear_table(self, levels_v) -> Lut2d:
        """The 2D LUT of its taps over these levels, filled by its own FIR (:func:`~linkelf.core.operators.lut.lut2d_from_taps`), so
        a lookup gives the FIR's value for each window to the last bit."""
        return lut2d_from_taps(self.taps, levels_v, main=int(np.argmax(np.abs(self.taps))), fir=lambda c, x: fir_stream(c, x).y)

    def stages(self) -> tuple:
        if self.is_lut:
            return (Filter("2d lut", self.forward, form=self.table, h=self._h if self.table.is_linear else None),)
        return (Filter("taps", self.forward, h=self._h),)

    def _linear(self, f_hz) -> LinearView:
        if not self.is_linear:
            raise NotImplementedError(f"{self.name}: a 2D LUT that is not a linear FFE has no frequency response")
        f_hz = np.asarray(f_hz, dtype=float)
        c = self.linear_taps
        k = np.arange(c.size)
        h = np.exp(-2j * np.pi * f_hz[:, None] * k[None, :] * self.timebase.ui_s) @ c
        return LinearView(f_hz=f_hz, h=h, note="symbol-spaced: periodic in f_baud")

    def new_state(self):
        """Its memory at rest: the FIR's state, or the 2D LUT's window (:func:`~linkelf.core.operators.lut.lut2d_new`)."""
        return lut2d_new(self.table) if self.is_lut else np.zeros(self.taps.size - 1)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None):
        return self.new_state()

    def run(self, levels, symbols, state):
        """One chunk: ``(y, state)``. Form ``"taps"`` reads ``levels``; form ``"2d_lut"`` reads ``symbols``, the symbol of each level.
        Bypassed, it passes ``levels`` as they are and keeps its state, as its linear view has it (``linear_taps`` is ``(1,)``):
        a transmitter runs its FFE through here, so a bypassed FFE inside one is bypassed in both views."""
        if self.bypass:
            return np.asarray(levels, dtype=float), state
        if self.is_lut:
            r = lut2d_chunk(self.table, symbols, state)
            return r.y, r.history
        fir = fir_stream if self.tap_mask is None else fir_sparse
        r = fir(self.taps, levels, state=state if self.taps.size > 1 else None)
        return r.y, r.state

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk, one value per UI, not {chunk.kind}")
        x = np.asarray(chunk.values, dtype=float)
        symbols = None
        if self.is_lut:
            if self.levels_v is None:
                raise ValueError(f"{self.name}: a 2D LUT on its own finds each symbol by its level: give levels_v")
            symbols = level_indices(x, self.levels_v)
        y, state = self.run(x, symbols, state)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "samples", chunk.unit), state=state, consumed=chunk.n)


@dataclass
class MemorylessDpd(Block):
    """The memoryless DPD (1D LUT): one sample in and one out, after the Tx FFE.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    table : Lut1d
        Its entries on the DAC codes (:class:`~linkelf.core.operators.lut.Lut1d`): linear between the codes, the end entries held
        beyond them. Filled from a characterized curve's inverse with no training (:meth:`from_curve`), fitted, or adapted.
    source : str, default ""
        Where the entries come from, recorded on its curve (the characterized form). Default: its table.

    Notes
    -----
    Its function is a curve, so it declares that curve as its own stage: a
    :class:`~linkelf.blocks.stages.TransferCurve` that holds its code, linear when the table is the identity (within its codes) and
    characterized otherwise, so the statistical engine refuses a link with it and the time domain runs it. It has
    no curve slot to replace: its
    curve is its table.

    Process view: a ``"samples"`` chunk in and out.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
    >>> d = MemorylessDpd.from_curve("dpd", tb, mzm, -0.4, 0.4, 129)
    >>> x = np.array([-0.4, -0.1, 0.25, 0.4])
    >>> y = d.process(Chunk(x, 0, tb, "samples", "V"), None).out.values
    >>> line = mzm(-0.4) + (mzm(0.4) - mzm(-0.4)) * (x + 0.4) / 0.8
    >>> bool(np.max(np.abs(mzm(y) - line)) < 1e-4), d.stages()[0].form
    (True, 'characterized')
    """

    name: str
    timebase: TimeBase
    table: Lut1d
    source: str = ""
    curve_slot = False                       # its curve is its function
    views = frozenset({"process"})
    KNOBS = (Knob("table", "value"),)
    input_kinds = frozenset({"samples"})
    output_kind = "samples"

    def __post_init__(self):
        if not isinstance(self.table, Lut1d):
            raise ValueError(f"{self.name}: a memoryless DPD holds a 1D LUT (Lut1d), not {type(self.table).__name__}")

    @classmethod
    def from_curve(cls, name: str, timebase: TimeBase, curve, lo: float, hi: float, n_codes: int, *, source: str = "") -> "MemorylessDpd":
        """Filled from a characterized curve's inverse, no training (:func:`~linkelf.core.signal.dsp.dpd.dpd_from_curve`): the curve
        after it is the straight line through its end points."""
        return cls(name, timebase, dpd_from_curve(curve, lo, hi, n_codes), source=source or "the inverse of a characterized curve")

    @classmethod
    def identity(cls, name: str, timebase: TimeBase, lo: float, hi: float, n_codes: int) -> "MemorylessDpd":
        """The table y = x on ``n_codes`` codes from ``lo`` to ``hi``: a start for an adapter."""
        return cls(name, timebase, Lut1d.identity(lo, hi, n_codes), source="identity")

    @property
    def is_identity(self) -> bool:
        return self.table.is_identity

    def curve(self) -> TransferCurve:
        """Its function as a curve: linear for an identity table, else characterized."""
        if self.is_identity:
            return TransferCurve("memoryless dpd", self.forward, takes="FFE output, V", gives="drive, V")
        return TransferCurve("memoryless dpd", self.forward, curve=self.table, takes="FFE output, V", gives="drive, V",
                             form="characterized", source=self.source or f"the 1D LUT of {self.name}")

    def stages(self) -> tuple:
        return (self.curve(),)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk, one value per UI, not {chunk.kind}")
        return ProcessResult(out=Chunk(self.table(chunk.values), chunk.start, chunk.timebase, "samples", chunk.unit), state=state,
                             consumed=chunk.n)


@dataclass
class TxPrecoder(Block):
    """The transmit precoder of a lane: 1/(1+D) mod M on the Gray-coded symbols, before the level table (IEEE Std 802.3-2022
    135.5.7.2, Equations (135-1) and (135-2); P802.3dj D3.3 176.7.1.2; :func:`~linkelf.core.signal.dsp.precoding.precode`).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    n_levels : int, default 4
        M: the precoder is mod 4 for PAM4.
    enabled : bool, default False
        Whether it precodes (the lane's transmit-output enable of 176.7.1.2). Off, it is a through: the symbols pass as they came,
        and a transmitter with it gives the same numbers to the last bit as one without.

    Notes
    -----
    Process view: a ``"symbols"`` chunk in and out; its state is the last precoded symbol, 0 before the first (LinkElf's choice:
    135.5.7.2 gives no initial state; :mod:`~linkelf.core.signal.dsp.precoding`). On its own it goes in front of a transmitter that
    takes symbols; in a :class:`~linkelf.blocks.transmitter.PamTransmitter` it is that transmitter's ``precoder``. Its receive counterpart is
    :class:`~linkelf.blocks.receiver.RxPrecodingDecoder`, after the decision. A DSP block: no curve.

    The statistical engine takes an enabled precoder as off and says so (:func:`~linkelf.engines.statistical.walk.precoding_stages`): precoded symbols that are independent and equally likely are so
    again, so COM, A_ni and the error ratio at the detector are exact. It gives no decoded error ratio: the decoder changes the error
    statistics (one decision error becomes two decoded ones, a burst of alternating errors two), which a probability of a decision
    error does not hold; the time-domain engine decodes and counts them.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
    >>> pre = TxPrecoder("pre", tb, enabled=True)
    >>> r = pre.process(Chunk(np.array([1, 3, 2, 0]), 0, tb, "symbols", ""), pre.init_state(tb, None))
    >>> r.out.values.tolist(), r.state
    ([1, 2, 0, 0], 0)
    >>> TxPrecoder("pre", tb).process(Chunk(np.array([1, 3]), 0, tb, "symbols", ""), 0).out.values.tolist()     # off: a through
    [1, 3]
    """

    name: str
    timebase: TimeBase
    n_levels: int = 4
    enabled: bool = False
    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"process"})
    KNOBS = (Knob("enabled", "flag"),)
    input_kinds = frozenset({"symbols"})
    output_kind = "symbols"

    def __post_init__(self):
        if isinstance(self.n_levels, bool) or int(self.n_levels) != self.n_levels or int(self.n_levels) < 2:
            raise ValueError(f"{self.name}: n_levels is an integer of 2 or more, not {self.n_levels!r}")
        if not isinstance(self.enabled, (bool, np.bool_)):
            raise ValueError(f"{self.name}: enabled is True or False, not {self.enabled!r}")
        self.n_levels, self.enabled = int(self.n_levels), bool(self.enabled)

    @property
    def precodes(self) -> bool:
        """Whether it precodes: enabled and not bypassed."""
        return self.enabled and not self.bypass

    def stages(self) -> tuple:
        return (Source("precoder" if self.precodes else "precoder, off", self.forward, what="symbols"),)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None):
        return 0

    def run(self, symbols, state: int) -> tuple[np.ndarray, int]:
        """One chunk of symbols: ``(symbols out, state)``; the symbols as they came when it does not precode."""
        if not self.precodes:
            return np.asarray(symbols), state
        r = precode(symbols, n_levels=self.n_levels, state=state)
        return r.symbols, r.state

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "symbols":
            raise ValueError(f"{self.name} takes a symbols chunk, not {chunk.kind}")
        if not self.precodes:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n)
        y, state = self.run(chunk.values, state)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "symbols", chunk.unit), state=state, consumed=chunk.n)
