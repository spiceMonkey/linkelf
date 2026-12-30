"""Noise source declarations: what a block's noise is, how it is shaped and where it joins the signal.

One mechanism for every noise source. A :class:`NoiseDeclaration` states

- the **quantity**: ``"voltage"`` (V), ``"current"`` (A) or ``"timing"`` (UI);
- the **level or spectrum**, one of the forms below (:class:`Psd`, :class:`FlatDensity`,
  :class:`RmsBandwidth`, :class:`RmsShaped`, :class:`RmsAtNode`; for clock jitter also :class:`~linkelf.core.noise.jitter.DualDirac`,
  :class:`~linkelf.core.noise.jitter.DutyCycle`, :class:`~linkelf.core.noise.jitter.LaneSkew`,
  :class:`~linkelf.core.noise.jitter.BoundedJitter`, :class:`~linkelf.core.noise.jitter.PeriodicJitter`,
  :class:`~linkelf.core.noise.jitter.FrequencyOffset` and :class:`~linkelf.core.noise.jitter.SpreadSpectrum`);
- the **shaping**: ``"chain"`` (the noise flows through the downstream blocks like the signal), a
  declared filter (:class:`DeclaredFilter`, e.g. H_r H_ctf for the receiver noise of IEEE 802.3
  Eq. (93A-35)), or ``"unity"``;
- the **node**: a block's input or output (a block boundary), or the slicer input (:class:`Node`);
- **referred**: ``"input"`` or ``"output"`` of a named block; :func:`refer` converts between the two
  through the block's transfer (for a TIA, S_out = |Z_T|^2 S_in, current to voltage).

A block that declares both an input- and an output-referred noise states whether they are two views of
one noise (the default: the input-referred one is used and |Z_T|^2 S_in ~ S_out is checked across
frequency, with a warning on mismatch) or separate sources (both are added): :class:`BlockNoise`.
Correlation between sources is a coherence matrix (:class:`NoiseSet`; identity, independent, unless
declared). Timing sources attach to clock points (``Node(block, "clock")``: the transmitter's
transition clock, the receiver's sampling clock).

Profiles place the declarations (:mod:`linkelf.profiles.noise`): the standard's definitions for a
standard profile (Annex 93A at the slicer, Annex 178A at the physical points), physical placement for a
design. The time-domain engine realizes them (:func:`linkelf.blocks.noise.place_noise`); the statistical
side reads their densities and slicer-referred RMS here.

Units: densities are one-sided, V^2/Hz, A^2/Hz or UI^2/Hz, so a variance is the integral from 0 up.
An RMS given upstream of shaping blocks without a bandwidth is taken as white from 0 to the Nyquist
frequency of the node's rate; :func:`density` says so in its warnings and the placement records it.
"""

from __future__ import annotations

import math
import warnings as _warnings
from dataclasses import dataclass, field
from typing import Callable, Literal

import numpy as np

from linkelf.core.noise.phase_noise import SHARE_REPORTED
from linkelf.core.operators.numeric import interp_polar
from linkelf.core.types import NoiseSource
from linkelf.warn import LinkElfWarning
from linkelf.core.noise.jitter import (BoundedJitter, DualDirac, DutyCycle, FrequencyOffset, LaneSkew, PeriodicJitter,
                                       SpreadSpectrum, timing_distribution)

__all__ = ["NOISE_UNITS", "Psd", "FlatDensity", "RmsBandwidth", "RmsShaped", "RmsAtNode", "TIMING_LEVELS",
           "DeclaredFilter", "Node", "NoiseDeclaration", "Transfer", "BlockNoise", "OwnNoise", "NoiseSet", "DensityResult",
           "density", "refer", "slicer_rms", "to_noise_source", "noise_table_note", "NoiseDeclarationWarning"]

NoiseQuantity = Literal["voltage", "current", "timing"]

#: quantity -> (density unit, amplitude unit)
NOISE_UNITS: dict[str, tuple[str, str]] = {"voltage": ("V^2/Hz", "V"), "current": ("A^2/Hz", "A"),
                                          "timing": ("UI^2/Hz", "UI")}


class NoiseDeclarationWarning(LinkElfWarning):
    """An assumption made while resolving a declaration (white to Nyquist, a referral mismatch)."""


def _curve(spec, f_hz):
    """Values of a tabulated ``(f, y)`` pair or of a callable on ``f_hz``: real values linear between the points, a complex response
    in magnitude and phase (rule 3); held below the first point, 0 above the last."""
    f_hz = np.asarray(f_hz, dtype=float)
    if callable(spec):
        return np.broadcast_to(np.asarray(spec(f_hz)), f_hz.shape)
    f_tab, y_tab = (np.asarray(a) for a in spec)
    if np.iscomplexobj(y_tab):
        return np.where(f_hz > np.asarray(f_tab, dtype=float)[-1], 0.0, interp_polar(f_hz, f_tab, y_tab))
    return np.interp(f_hz, np.asarray(f_tab, dtype=float), np.asarray(y_tab, dtype=float), left=float(y_tab[0]),
                     right=0.0)


# ------------------------------------------------------------------ level or spectrum

@dataclass(frozen=True)
class Psd:
    """A one-sided density: tabulated (``f_hz``, ``psd``), linearly interpolated and 0 above the last
    frequency, or a callable ``fn(f_hz) -> psd``."""

    f_hz: object = None
    psd: object = None
    fn: Callable | None = None

    def __post_init__(self):
        if (self.fn is None) == (self.psd is None):
            raise ValueError("Psd: give f_hz and psd, or fn")


@dataclass(frozen=True)
class FlatDensity:
    """A flat one-sided density (unit^2/Hz) over every frequency the node carries."""

    density: float


@dataclass(frozen=True)
class RmsBandwidth:
    """An RMS spread flat from 0 to ``bandwidth_hz`` (density rms^2 / bandwidth).

    ``bandwidth_hz=None``: white from 0 to the Nyquist frequency of the node's rate (assumed and
    reported when the source is upstream of shaping blocks)."""

    rms: float
    bandwidth_hz: float | None = None


@dataclass(frozen=True)
class RmsShaped:
    """An RMS with a spectral shape: density c |shape(f)|^2, c such that the integral from 0 to the
    node's Nyquist frequency is rms^2. ``shape`` is ``(f_hz, H)`` or a callable."""

    rms: float
    shape: object


@dataclass(frozen=True)
class RmsAtNode:
    """The RMS at the node itself, unity transfer: one value per sample (per UI at a sampled node),
    white over 0 to the node's Nyquist frequency."""

    rms: float


#: timing levels realized as clock jitter streams (see :func:`jitter_keywords`)
TIMING_LEVELS = (DualDirac, DutyCycle, LaneSkew, BoundedJitter, PeriodicJitter, FrequencyOffset, SpreadSpectrum)

Level = (Psd | FlatDensity | RmsBandwidth | RmsShaped | RmsAtNode | DualDirac | DutyCycle | LaneSkew | BoundedJitter
         | PeriodicJitter | FrequencyOffset | SpreadSpectrum)


# ------------------------------------------------------------------ shaping and node

@dataclass(frozen=True)
class DeclaredFilter:
    """A shaping filter the declaration names (the standard's definition), applied as |H|^2 to the density.

    ``response`` is ``(f_hz, H)`` (complex or magnitude, interpolated) or a callable ``H(f_hz)``."""

    response: object
    name: str = ""

    def magnitude_squared(self, f_hz):
        return np.abs(_curve(self.response, f_hz)) ** 2


Shaping = Literal["chain", "unity"] | DeclaredFilter


@dataclass(frozen=True)
class Node:
    """Where a source joins: the ``"input"`` or ``"output"`` of a block (a block boundary), a block's
    ``"clock"`` (timing sources: the transmitter's transition clock, the sampler's clock), or the
    slicer input (``Node.slicer()``)."""

    block: str
    side: Literal["input", "output", "clock", "slicer"] = "input"

    def __post_init__(self):
        if self.side not in ("input", "output", "clock", "slicer"):
            raise ValueError(f"node side must be input, output, clock or slicer, not {self.side!r}")

    @classmethod
    def slicer(cls) -> "Node":
        return cls("slicer", "slicer")

    @property
    def is_slicer(self) -> bool:
        return self.side == "slicer"

    def label(self) -> str:
        return "slicer" if self.is_slicer else f"{self.block}.{self.side}"


@dataclass(frozen=True)
class NoiseDeclaration:
    """One noise source of a block.

    Parameters
    ----------
    source_id : str
        Unique id (the ledger key of the noise budget).
    quantity : {"voltage", "current", "timing"}
    level : Psd, FlatDensity, RmsBandwidth, RmsShaped, RmsAtNode or DualDirac
    node : Node
        Where it joins the signal.
    shaping : "chain", "unity" or DeclaredFilter, default "chain"
        "chain": through the downstream blocks like the signal. "unity": the level holds at the node
        and nothing downstream shapes it (a slicer-referred source). A DeclaredFilter: the
        standard's own shaping, applied to the density, then unity at the node.
    referred : {"input", "output"}, default "output"
        Whether the level is referred to the input or the output of ``block``.
    block : str, optional
        The block the source belongs to (default: ``node.block``).
    per_ui : bool, default False
        One independent value per UI held for the UI (a transmitter's per-symbol noise; at a sampled
        node one value per sample). False: a continuous process on the waveform grid.
    slicer_rms_v : float, optional
        The slicer-referred RMS the standard defines for this source, when a profile knows it (e.g.
        Annex 178A's S_tn and S_rn as the statistical engine evaluates them). Statistical comparisons
        use it for chain-shaped sources; the time-domain realization ignores it.
    note : str
    """

    source_id: str
    quantity: NoiseQuantity
    level: Level
    node: Node
    shaping: Shaping = "chain"
    referred: Literal["input", "output"] = "output"
    block: str | None = None
    per_ui: bool = False
    slicer_rms_v: float | None = None
    note: str = ""

    def __post_init__(self):
        if self.quantity not in NOISE_UNITS:
            raise ValueError(f"{self.source_id}: quantity must be voltage, current or timing, not {self.quantity!r}")
        if not isinstance(self.shaping, DeclaredFilter) and self.shaping not in ("chain", "unity"):
            raise ValueError(f"{self.source_id}: shaping must be 'chain', 'unity' or a DeclaredFilter")
        if self.referred not in ("input", "output"):
            raise ValueError(f"{self.source_id}: referred must be 'input' or 'output'")
        if self.quantity == "timing" and self.node.side not in ("clock",):
            raise ValueError(f"{self.source_id}: timing sources attach to a clock point, Node(block, 'clock')")
        if self.quantity != "timing" and self.node.side == "clock":
            raise ValueError(f"{self.source_id}: only timing sources attach to a clock")
        if isinstance(self.level, TIMING_LEVELS) and self.quantity != "timing":
            kind = "dual-Dirac" if isinstance(self.level, DualDirac) else type(self.level).__name__
            raise ValueError(f"{self.source_id}: a {kind} level is a timing source")
        if self.node.is_slicer and self.shaping == "chain":
            raise ValueError(f"{self.source_id}: nothing follows the slicer to shape a 'chain' source")

    @property
    def owner(self) -> str:
        return self.block or self.node.block

    @property
    def unit(self) -> str:
        return NOISE_UNITS[self.quantity][1]


# ------------------------------------------------------------------ resolving a level to a density

@dataclass(frozen=True)
class DensityResult:
    """A declaration's one-sided density at its node (after a declared filter), and what was assumed."""

    f_hz: np.ndarray
    psd: np.ndarray
    unit: str
    warnings: tuple[str, ...] = ()


def _tables(psd: Psd):
    """The tabulated densities a :class:`Psd` holds: itself, or those of the parts its function sums."""
    if psd.fn is None:
        return ((np.asarray(psd.f_hz, dtype=float), np.asarray(psd.psd, dtype=float)),)
    return tuple(t for p in getattr(psd.fn, "parts", ()) if isinstance(p, Psd) for t in _tables(p))


def noise_table_note(what: str, psd, nyquist_hz: float) -> str | None:
    """The warning for a noise table that ends inside the band: above its last point the density is read as 0, and were the end held
    the part above it would be more than :data:`~linkelf.core.noise.phase_noise.SHARE_REPORTED` (a tenth) of the noise power; None
    otherwise, and for a callable or a level that is not a table (rule 4).

    Parameters
    ----------
    what : str
        What the table is of, named at the start of the text.
    psd : Psd, or any other level
    nyquist_hz : float
        The band's end.

    Returns
    -------
    str or None

    Examples
    --------
    >>> print(noise_table_note("tia.input_noise", Psd([0.0, 40e9], [1e-22, 1e-22]), 100e9))
    tia.input_noise: its noise table ends at 40 GHz, inside the band (0 to 100 GHz), and is read as 0 above it: held at its end, that part would be 60% of the noise power. Give the table over the whole band, or end it at 0 where the noise ends
    >>> noise_table_note("tia.input_noise", Psd([0.0, 40e9, 41e9], [1e-22, 1e-22, 0.0]), 100e9) is None
    True
    """
    if not isinstance(psd, Psd) or not math.isfinite(nyquist_hz):
        return None
    for f, s in _tables(psd):
        above = float(s[-1]) * (nyquist_hz - float(f[-1]))
        if above <= 0:
            continue
        share = above / (above + float(s[0]) * float(f[0]) + float(np.trapezoid(s, f)))
        if share > SHARE_REPORTED:
            return (f"{what}: its noise table ends at {f[-1] / 1e9:.4g} GHz, inside the band (0 to {nyquist_hz / 1e9:.4g} GHz), and is "
                    f"read as 0 above it: held at its end, that part would be {share:.0%} of the noise power. Give the table over the "
                    "whole band, or end it at 0 where the noise ends")
    return None


def density(decl: NoiseDeclaration, f_hz, nyquist_hz: float) -> DensityResult:
    """The one-sided density of ``decl`` on ``f_hz`` (0 above ``nyquist_hz``), declared filter applied.

    Parameters
    ----------
    decl : NoiseDeclaration
        Any level but :class:`~linkelf.core.noise.jitter.DualDirac`.
    f_hz : array_like
        Increasing frequencies, 0 to at least ``nyquist_hz``.
    nyquist_hz : float
        Nyquist frequency of the node's rate (fs / 2 on the waveform grid, f_b / 2 at a sampled node
        or for a per-UI source).

    Returns
    -------
    DensityResult
        ``warnings`` names the assumption made for an RMS without a bandwidth upstream of shaping
        blocks (white from 0 to Nyquist).

    Notes
    -----
    RMS forms are spread so that the integral of the density from 0 to its band edge is rms^2 (the
    trapezoid on a tabulated shape is avoided: the constant is computed on ``f_hz`` with the
    right-endpoint rule of :func:`linkelf.core.analysis.budget.one_sided_rms_v`).

    Examples
    --------
    >>> d = NoiseDeclaration("n", "voltage", RmsBandwidth(1e-3, 1e9), Node("ctle", "input"))
    >>> r = density(d, [0.0, 0.5e9, 1e9, 2e9], 5e9)
    >>> (r.psd / 1e-15).round(12).tolist()                      # 1e-6 V^2 / 1 GHz
    [1.0, 1.0, 1.0, 0.0]
    """
    f = np.asarray(f_hz, dtype=float)
    lv, notes = decl.level, []
    band = f <= nyquist_hz
    if isinstance(lv, TIMING_LEVELS):
        kind = "dual-Dirac" if isinstance(lv, DualDirac) else type(lv).__name__
        raise ValueError(f"{decl.source_id}: a {kind} source has no density")
    if isinstance(lv, Psd):
        psd = _curve((lv.f_hz, lv.psd), f) if lv.fn is None else np.asarray(lv.fn(f), dtype=float) * np.ones(f.shape)
        psd = np.where(band, psd, 0.0)
    elif isinstance(lv, FlatDensity):
        psd = np.where(band, float(lv.density), 0.0)
    elif isinstance(lv, RmsBandwidth):
        bw = lv.bandwidth_hz
        if bw is None:
            bw = nyquist_hz
            if decl.shaping == "chain" or isinstance(decl.shaping, DeclaredFilter):
                notes.append(f"{decl.source_id}: RMS {lv.rms:g} {decl.unit} without a bandwidth upstream of shaping "
                             f"blocks: assumed white from 0 to Nyquist ({nyquist_hz:g} Hz)")
        psd = np.where(f <= min(bw, nyquist_hz), float(lv.rms) ** 2 / bw, 0.0)
    elif isinstance(lv, RmsShaped):
        shape = np.abs(_curve(lv.shape, f)) ** 2 * band
        total = float(np.sum(shape[1:] * np.diff(f)))
        if not total > 0:
            raise ValueError(f"{decl.source_id}: the shape has no power below Nyquist")
        psd = float(lv.rms) ** 2 * shape / total
    elif isinstance(lv, RmsAtNode):
        psd = np.where(band, float(lv.rms) ** 2 / nyquist_hz, 0.0)
    else:
        raise TypeError(f"{decl.source_id}: unknown level {type(lv).__name__}")
    if isinstance(decl.shaping, DeclaredFilter):
        psd = psd * decl.shaping.magnitude_squared(f)
    return DensityResult(f, np.asarray(psd, dtype=float), NOISE_UNITS[decl.quantity][0], tuple(notes))


# ------------------------------------------------------------------ input- and output-referred

@dataclass(frozen=True)
class Transfer:
    """A block's transfer between its input and output quantities: ``(f_hz, H)`` or a callable, e.g. a
    TIA's transimpedance Z_T in V/A (``from_quantity="current"``, ``to_quantity="voltage"``)."""

    response: object
    from_quantity: NoiseQuantity = "voltage"
    to_quantity: NoiseQuantity = "voltage"

    def magnitude_squared(self, f_hz):
        return np.abs(_curve(self.response, f_hz)) ** 2


def refer(decl: NoiseDeclaration, transfer: Transfer, f_hz, nyquist_hz: float) -> NoiseDeclaration:
    """``decl`` referred to the other side of its block: input to output through |H|^2, output to input
    through 1 / |H|^2 (where H is not 0).

    Parameters
    ----------
    decl : NoiseDeclaration
        An input- or output-referred source of ``transfer``'s block, with a density form.
    transfer : Transfer
    f_hz : array_like
        Frequencies the referred density is tabulated on.
    nyquist_hz : float

    Returns
    -------
    NoiseDeclaration
        The same source (same id) as a tabulated :class:`Psd` on the other side, with the other
        quantity; its node moves to the block's other side.

    Examples
    --------
    TIA input noise 10 pA/sqrt(Hz) through Z_T = 1 kOhm is 10 nV/sqrt(Hz) at the output:

    >>> d = NoiseDeclaration("tia", "current", FlatDensity((10e-12) ** 2), Node("tia", "input"), referred="input")
    >>> out = refer(d, Transfer(lambda f: 1e3 + 0 * f, "current", "voltage"), [0.0, 1e9], 1e9)
    >>> out.quantity, out.referred, out.node, round(float(np.sqrt(out.level.psd[1])) / 1e-9, 6)
    ('voltage', 'output', Node(block='tia', side='output'), 10.0)
    """
    f = np.asarray(f_hz, dtype=float)
    r = density(decl, f, nyquist_hz)
    h2 = transfer.magnitude_squared(f)
    if decl.referred == "input":
        if decl.quantity != transfer.from_quantity:
            raise ValueError(f"{decl.source_id}: {decl.quantity} input noise, the transfer takes "
                             f"{transfer.from_quantity}")
        psd, q, side, referred = r.psd * h2, transfer.to_quantity, "output", "output"
    else:
        if decl.quantity != transfer.to_quantity:
            raise ValueError(f"{decl.source_id}: {decl.quantity} output noise, the transfer gives "
                             f"{transfer.to_quantity}")
        with np.errstate(divide="ignore", invalid="ignore"):
            psd = np.where(h2 > 0, r.psd / h2, 0.0)
        q, side, referred = transfer.from_quantity, "input", "input"
    node = decl.node if decl.node.side not in ("input", "output") else Node(decl.node.block, side)
    shaping = "chain" if isinstance(decl.shaping, DeclaredFilter) else decl.shaping
    return NoiseDeclaration(decl.source_id, q, Psd(f, psd), node, shaping, referred, decl.block, decl.per_ui,
                            decl.slicer_rms_v, decl.note)


@dataclass(frozen=True)
class BlockNoise:
    """A block that declares an input-referred and an output-referred noise.

    Parameters
    ----------
    block : str
    transfer : Transfer
        The block's transfer (input quantity to output quantity).
    input, output : NoiseDeclaration, optional
        The input-referred and the output-referred declaration.
    same_noise : bool, default True
        True: two views of one noise; the input-referred one is used, and ``|H|^2 S_in`` is checked
        against ``S_out`` (relative tolerance ``rtol`` on the densities, where S_out is above 1e-3 of
        its peak); a mismatch is a warning. False: separate sources, both added.
    rtol : float, default 0.1
    """

    block: str
    transfer: Transfer
    input: NoiseDeclaration | None = None
    output: NoiseDeclaration | None = None
    same_noise: bool = True
    rtol: float = 0.1

    def resolve(self, f_hz, nyquist_hz: float) -> tuple[tuple[NoiseDeclaration, ...], tuple[str, ...]]:
        """The declarations to place and the warnings (a mismatch of the two views).

        Examples
        --------
        >>> zt = Transfer(lambda f: 2e3 + 0 * f, "current", "voltage")
        >>> i_in = NoiseDeclaration("tia_in", "current", FlatDensity(1e-22), Node("tia", "input"), referred="input")
        >>> v_out = NoiseDeclaration("tia_out", "voltage", FlatDensity(4e-16), Node("tia", "output"))
        >>> decls, notes = BlockNoise("tia", zt, i_in, v_out).resolve([0.0, 1e9], 1e9)
        >>> [d.source_id for d in decls], notes
        (['tia_in'], ())
        """
        if self.input is None or self.output is None:
            return tuple(d for d in (self.input, self.output) if d is not None), ()
        if not self.same_noise:
            return (self.input, self.output), ()
        f = np.asarray(f_hz, dtype=float)
        s_from_in = density(self.input, f, nyquist_hz).psd * self.transfer.magnitude_squared(f)
        s_out = density(self.output, f, nyquist_hz).psd
        sig = s_out > 1e-3 * np.max(s_out) if np.max(s_out) > 0 else np.zeros(f.shape, bool)
        notes = ()
        if sig.any():
            err = float(np.max(np.abs(s_from_in[sig] / s_out[sig] - 1)))
            if err > self.rtol:
                notes = (f"{self.block}: input-referred {self.input.source_id} through the block's transfer differs "
                         f"from output-referred {self.output.source_id} by up to {err:.3g} (relative density); using "
                         f"the input-referred view",)
        return (self.input,), notes


@dataclass(frozen=True)
class OwnNoise:
    """The noise a block of the link declares of itself, named by the block: what its ``block_noise()`` gives
    where the noise is placed, so the block's own numbers, as built and as any setting leaves them, drive what is placed; and its
    own ``transfer`` refers its input-referred part where none is passed. A profile holds it in its ``noise`` where the noise is a
    block's parameter (a TIA's ``noise_a_per_rthz``, a knob), so the parameter has one home: the block.

    Resolved against a link only (:func:`~linkelf.blocks.noise.place_noise`); a :class:`NoiseSet` alone does not resolve it.

    Parameters
    ----------
    block : str
        The block's name on the link.

    Examples
    --------
    >>> NoiseSet(blocks=(OwnNoise("tia"),)).blocks
    (OwnNoise(block='tia'),)
    """

    block: str


# ------------------------------------------------------------------ a set of declarations

@dataclass(frozen=True)
class NoiseSet:
    """The noise declarations of a link, with their coherence (identity: independent).

    ``coherence`` is a symmetric positive semidefinite matrix with unit diagonal over ``declarations``
    (in order); a frequency-flat correlation between Gaussian sources. ``blocks`` adds the
    declarations of :class:`BlockNoise` entries (resolved on placement), and an :class:`OwnNoise` entry the block's own, read from
    the link where it is placed."""

    declarations: tuple[NoiseDeclaration, ...] = ()
    coherence: np.ndarray | None = None
    blocks: tuple[BlockNoise | OwnNoise, ...] = ()
    name: str = ""
    record: tuple[str, ...] = field(default=())

    def __post_init__(self):
        object.__setattr__(self, "declarations", tuple(self.declarations))
        object.__setattr__(self, "blocks", tuple(self.blocks))
        ids = [d.source_id for d in self.declarations]
        if len(ids) != len(set(ids)):
            raise ValueError(f"duplicate noise source ids in {ids}")
        if self.coherence is not None:
            c = np.asarray(self.coherence, dtype=float)
            n = len(self.declarations)
            if c.shape != (n, n):
                raise ValueError(f"coherence must be {n} x {n}")
            if not np.allclose(c, c.T) or not np.allclose(np.diag(c), 1.0):
                raise ValueError("coherence must be symmetric with a unit diagonal")
            if np.min(np.linalg.eigvalsh(c)) < -1e-12:
                raise ValueError("coherence must be positive semidefinite")
            object.__setattr__(self, "coherence", c)

    def correlated_pairs(self) -> list[tuple[int, int, float]]:
        """``(i, j, rho)`` for every pair with a nonzero coherence."""
        if self.coherence is None:
            return []
        n = len(self.declarations)
        return [(i, j, float(self.coherence[i, j])) for i in range(n) for j in range(i + 1, n)
                if self.coherence[i, j] != 0]

    def resolved(self, f_hz, nyquist_hz: float) -> tuple[tuple[NoiseDeclaration, ...], tuple[str, ...]]:
        """Every declaration to place (the block pairs resolved) and the warnings."""
        out, notes = list(self.declarations), []
        for b in self.blocks:
            if isinstance(b, OwnNoise):
                raise ValueError(f"OwnNoise({b.block!r}) is the block's own noise, read from a link: place it with place_noise")
            d, w = b.resolve(f_hz, nyquist_hz)
            out += d
            notes += w
        return tuple(out), tuple(notes)


# ------------------------------------------------------------------ the statistical view

def slicer_rms(decl: NoiseDeclaration, f_hz, nyquist_hz: float) -> float:
    """The RMS of ``decl`` at the slicer, where the declaration says it without the chain.

    A slicer-node source (unity or a declared filter): the RMS of its density, sigma^2 = sum S(f_k)
    (f_k - f_(k-1)) (the right-endpoint rule of :func:`~linkelf.core.analysis.budget.one_sided_rms_v`, for 93A-35). A
    chain-shaped source: its ``slicer_rms_v`` (the standard's slicer-referred value, which the chain alone does not
    give).

    Examples
    --------
    >>> d = NoiseDeclaration("tx", "voltage", RmsAtNode(2e-3), Node.slicer(), shaping="unity")
    >>> round(slicer_rms(d, np.linspace(0, 26.5e9, 101), 26.5e9) / 1e-3, 9)
    2.0
    """
    if decl.shaping == "chain":
        if decl.slicer_rms_v is None:
            raise ValueError(f"{decl.source_id}: a chain-shaped source has no slicer RMS without the chain "
                             "(give slicer_rms_v)")
        return float(decl.slicer_rms_v)
    if isinstance(decl.level, RmsAtNode) and decl.shaping == "unity":
        return float(decl.level.rms)
    r = density(decl, f_hz, nyquist_hz)
    return float(np.sqrt(np.sum(r.psd[1:] * np.diff(r.f_hz))))


def to_noise_source(decl: NoiseDeclaration, f_hz, nyquist_hz: float) -> NoiseSource:
    """The :class:`~linkelf.core.types.NoiseSource` a time-domain stream is drawn from (voltage or timing).

    Current sources must first be referred to a voltage (:func:`refer`). A dual-Dirac, duty-cycle, lane-skew,
    bounded or periodic level becomes its distribution (:func:`~linkelf.core.noise.jitter.timing_distribution`); a frequency
    offset or a spread-spectrum clock has none (an error)."""
    if decl.quantity == "current":
        raise ValueError(f"{decl.source_id}: refer a current source to a voltage through its block first")
    if isinstance(decl.level, TIMING_LEVELS):
        x, p = timing_distribution(decl.level)
        return NoiseSource.timing(decl.source_id, x_ui=x, p=p)
    r = density(decl, f_hz, nyquist_hz)
    for w in r.warnings:
        _warnings.warn(w, NoiseDeclarationWarning, stacklevel=2)
    if decl.quantity == "timing":
        return NoiseSource.timing(decl.source_id, f_hz=r.f_hz, psd_ui2_per_hz=r.psd)
    return NoiseSource.voltage(decl.source_id, f_hz=r.f_hz, psd_v2_per_hz=r.psd)
