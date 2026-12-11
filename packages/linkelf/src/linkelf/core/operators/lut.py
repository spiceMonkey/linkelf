"""Lookup tables: a 1D LUT with interpolation between codes, and a 2D LUT over a pattern of symbols.

Two tables a transmit DSP holds (LinkElf's terms):

- :class:`Lut1d`, the **memoryless DPD (1D LUT)**: one value in, one out. Its entries sit on equally spaced codes from ``lo`` to
  ``hi`` (the DAC codes); between two codes the output is interpolated linearly, and beyond the ends it holds the end entry, as a
  table indexed by a code saturates.
- :class:`Lut2d`, the **DPD FFE (2D LUT)**: the Tx FFE as a table over a window of ``span`` symbols. The rows are the main symbol,
  the columns the pattern of its neighbours over the span, ``n_levels ** span`` entries in all (64 for a span of 3 in PAM4,
  1,024 for 5). Filled with the sums of a linear FFE's taps (:func:`lut2d_from_taps`) it is that FFE; any other entries make it
  a DPD with memory, since a neighbour's correction may then depend on the main symbol and the other neighbours.

**The window.** As a symbol-rate FIR ``y[n] = sum_k c[k] a[n - k]`` reads its input, the window of output ``n`` is the symbols
``s[n], s[n - 1], ..., s[n - span + 1]``, newest first. The main symbol is ``s[n - main]``: ``main`` is the number of
precursor positions, the index of an FFE's main tap. The column of a window is its neighbours (the window without the main
symbol, newest first) read as a number in base ``n_levels``, the newest digit the most significant.

**Exactness.** A table filled from taps holds, for each window, the value a direct convolution gives for it
(:func:`lut2d_from_taps`), so a lookup returns that value to the last bit. A FIR that streams in chunks adds its state to the
first outputs of each chunk, which can round differently in the last bit; on dyadic taps and levels, whose sums are exact,
the two agree everywhere.

The tables are filled from a characterized curve's inverse (:mod:`~linkelf.core.operators.transfer_curves`), from the Volterra
form (:mod:`~linkelf.core.operators.volterra`), or by the DPD recipe (:mod:`~linkelf.core.signal.dsp.dpd`).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, NamedTuple

import numpy as np

__all__ = ["Lut1d", "Lut2d", "Lut2dChunk", "lut2d_window_index", "lut2d_lookup", "lut2d_from_taps", "lut2d_from_function",
           "lut2d_linear_part", "lut2d_new", "lut2d_chunk", "LINEAR_TOLERANCE"]

#: a 2D LUT is linear when its least-squares linear part (no offset) leaves at most this fraction of its largest entry
LINEAR_TOLERANCE = 1e-12


# ------------------------------------------------------------------ the 1D LUT

@dataclass(frozen=True, eq=False)
class Lut1d:
    """A 1D LUT: entries on equally spaced codes from ``lo`` to ``hi``, linear interpolation between them.

    Parameters
    ----------
    lo, hi : float
        The first and last code, ``lo < hi``.
    values : array_like
        The entries, at least two, one per code.

    Raises
    ------
    ValueError
        Fewer than two entries, ``lo >= hi``, or an entry that is not finite.

    Notes
    -----
    Beyond the codes the output holds the end entries: a value outside the table's range takes the end code, as a table
    indexed by a saturating code does.

    Examples
    --------
    >>> t = Lut1d(-1.0, 1.0, [-0.5, 0.0, 1.0])
    >>> t.codes.tolist(), t([-2.0, -0.5, 0.5, 3.0]).tolist()
    ([-1.0, 0.0, 1.0], [-0.5, -0.25, 0.5, 1.0])
    >>> Lut1d.identity(-1.0, 1.0, 5).is_identity
    True
    """

    lo: float
    hi: float
    values: np.ndarray

    def __post_init__(self):
        v = np.asarray(self.values, dtype=float).ravel()
        if v.size < 2:
            raise ValueError("a 1D LUT holds at least two entries")
        if not float(self.lo) < float(self.hi):
            raise ValueError(f"a 1D LUT's codes run from lo to hi, lo < hi; got {self.lo} and {self.hi}")
        if not np.all(np.isfinite(v)):
            raise ValueError("a 1D LUT's entries are finite")
        object.__setattr__(self, "values", v)
        object.__setattr__(self, "lo", float(self.lo))
        object.__setattr__(self, "hi", float(self.hi))

    @classmethod
    def identity(cls, lo: float, hi: float, n_codes: int) -> "Lut1d":
        """The table y = x on ``n_codes`` codes."""
        return cls(lo, hi, np.linspace(float(lo), float(hi), int(n_codes)))

    @classmethod
    def from_function(cls, f: Callable, lo: float, hi: float, n_codes: int) -> "Lut1d":
        """The table of ``f`` at ``n_codes`` codes: entries ``f(codes)``."""
        codes = np.linspace(float(lo), float(hi), int(n_codes))
        return cls(lo, hi, np.asarray(f(codes), dtype=float))

    @property
    def codes(self) -> np.ndarray:
        """The codes of the entries."""
        return np.linspace(self.lo, self.hi, self.values.size)

    @property
    def step(self) -> float:
        """The spacing of the codes."""
        return (self.hi - self.lo) / (self.values.size - 1)

    @property
    def is_identity(self) -> bool:
        """Whether every entry equals its code."""
        return bool(np.array_equal(self.values, self.codes))

    def __call__(self, x) -> np.ndarray:
        return np.interp(np.asarray(x, dtype=float), self.codes, self.values)

    def weights(self, x) -> tuple[np.ndarray, np.ndarray]:
        """The interpolation of each ``x``: the lower code's index ``i`` (0 to n - 2) and the weight ``u`` of the upper one, so that
        the output is ``(1 - u) values[i] + u values[i + 1]``; ``u`` is 0 or 1 beyond the ends."""
        x = np.asarray(x, dtype=float)
        pos = np.clip((x - self.lo) / self.step, 0.0, self.values.size - 1)
        i = np.minimum(np.floor(pos).astype(np.int64), self.values.size - 2)
        return i, pos - i

    def with_values(self, values) -> "Lut1d":
        """The same codes with other entries."""
        return Lut1d(self.lo, self.hi, values)


# ------------------------------------------------------------------ the 2D LUT

@dataclass(frozen=True, eq=False)
class Lut2d:
    """A 2D LUT over a window of symbols: the main symbol (rows) and the pattern of its neighbours (columns).

    Parameters
    ----------
    values : array_like
        Shape ``(n_levels, n_levels ** (span - 1))``.
    n_levels : int
    main : int, default 0
        The main symbol's place in the window, from the newest: the number of precursor positions (see the module notes).
    taps : array_like, optional
        The taps whose sums fill it, when it was filled from taps (:func:`lut2d_from_taps`); None otherwise.
    levels : array_like, optional
        The levels those taps were summed over.

    Raises
    ------
    ValueError
        A shape that is not ``(n_levels, n_levels ** k)``, ``main`` outside the span, or taps that do not fit the span.

    Examples
    --------
    >>> t = lut2d_from_taps([0.25, 1.0, -0.5], [-1.0, 1.0], main=1)
    >>> t.span, t.values.shape, t.is_linear
    (3, (2, 4), True)
    >>> float(lut2d_lookup(t, [[1, 1, 0]])[0])                 # 0.25 * 1 + 1 * 1 - 0.5 * (-1)
    1.75
    """

    values: np.ndarray
    n_levels: int
    main: int = 0
    taps: np.ndarray | None = field(default=None)
    levels: np.ndarray | None = field(default=None)
    span: int = field(init=False)

    def __post_init__(self):
        v = np.asarray(self.values, dtype=float)
        n = int(self.n_levels)
        if n < 2 or v.ndim != 2 or v.shape[0] != n:
            raise ValueError(f"a 2D LUT's values have shape (n_levels, n_levels ** (span - 1)); got {v.shape} for {n} levels")
        k = int(round(np.log(v.shape[1]) / np.log(n))) if v.shape[1] > 1 else 0
        if n ** k != v.shape[1]:
            raise ValueError(f"a 2D LUT's columns are n_levels ** (span - 1); {v.shape[1]} is no power of {n}")
        if not np.all(np.isfinite(v)):
            raise ValueError("a 2D LUT's entries are finite")
        span = k + 1
        if not 0 <= int(self.main) < span:
            raise ValueError(f"the main symbol's place {self.main} is outside a span of {span}")
        object.__setattr__(self, "values", v)
        object.__setattr__(self, "n_levels", n)
        object.__setattr__(self, "main", int(self.main))
        object.__setattr__(self, "span", span)
        if self.taps is not None:
            taps = np.atleast_1d(np.asarray(self.taps, dtype=float)).ravel()
            if taps.size != span:
                raise ValueError(f"{taps.size} taps do not fit a span of {span}")
            object.__setattr__(self, "taps", taps)
        if self.levels is not None:
            object.__setattr__(self, "levels", np.asarray(self.levels, dtype=float).ravel())

    @property
    def size(self) -> int:
        """Its entries, ``n_levels ** span``."""
        return int(self.values.size)

    @property
    def flat(self) -> np.ndarray:
        """The entries by window index (:func:`lut2d_window_index`)."""
        return self.values.ravel()

    @property
    def is_linear(self) -> bool:
        """Whether it is a linear FFE: filled from taps, or its entries a sum over its levels with no offset
        (:func:`lut2d_linear_part`, to :data:`LINEAR_TOLERANCE` of its largest entry). It needs ``levels`` for the second test;
        without them only a table filled from taps counts."""
        if self.taps is not None:
            return True
        if self.levels is None:
            return False
        lin = lut2d_linear_part(self, self.levels)
        scale = max(float(np.max(np.abs(self.values))), 1e-300)
        return bool(lin.residual_rms <= LINEAR_TOLERANCE * scale and abs(lin.offset) <= LINEAR_TOLERANCE * scale)

    def with_values(self, values) -> "Lut2d":
        """The same window with other entries: no longer filled from taps."""
        return Lut2d(np.asarray(values, dtype=float).reshape(self.values.shape), self.n_levels, self.main, levels=self.levels)


def _digits(n_levels: int, span: int) -> np.ndarray:
    """Every window, newest first, by window index: shape (n_levels ** span, span)."""
    idx = np.arange(n_levels ** span)
    return np.stack([(idx // n_levels ** (span - 1 - j)) % n_levels for j in range(span)], axis=1)


def lut2d_window_index(window, n_levels: int, main: int) -> np.ndarray:
    """The flat index of each window: row (the main symbol) times ``n_levels ** (span - 1)`` plus the column.

    Parameters
    ----------
    window : array_like of int
        Shape (..., span), the symbols newest first.
    n_levels : int
    main : int
        The main symbol's place in the window.

    Returns
    -------
    numpy.ndarray of int64

    Examples
    --------
    >>> lut2d_window_index([[0, 0, 0], [1, 0, 1], [0, 1, 1]], 2, main=1).tolist()   # 4 columns a row; mains 0, 0, 1
    [0, 3, 5]
    """
    w = np.asarray(window, dtype=np.int64)
    span = w.shape[-1]
    if not 0 <= main < span:
        raise ValueError(f"the main symbol's place {main} is outside a span of {span}")
    if w.size and (w.min() < 0 or w.max() >= n_levels):
        raise ValueError(f"symbols are 0 .. {n_levels - 1}")
    nb = np.delete(w, main, axis=-1)
    powers = n_levels ** np.arange(span - 2, -1, -1, dtype=np.int64)
    return w[..., main] * n_levels ** (span - 1) + (nb @ powers if span > 1 else 0)


def lut2d_lookup(lut: Lut2d, window) -> np.ndarray:
    """The entries of some windows (shape (..., span), symbols newest first)."""
    return lut.flat[lut2d_window_index(window, lut.n_levels, lut.main)]


def _from_windows(lut_shape, n_levels, span, main, values_by_digits):
    flat = np.empty(n_levels ** span)
    digits = _digits(n_levels, span)
    flat[lut2d_window_index(digits, n_levels, main)] = values_by_digits
    return flat.reshape(lut_shape)


def lut2d_from_taps(taps, levels, *, main: int | None = None, fir: Callable | None = None) -> Lut2d:
    """The 2D LUT of a linear FFE: each entry the sum of the taps over its window's levels.

    Parameters
    ----------
    taps : array_like
        The FFE's taps, ``c[0]`` on the newest symbol; their number is the span.
    levels : array_like
        The level of each symbol, ``n_levels`` of them.
    main : int, optional
        The main symbol's place. Default: the largest tap.
    fir : callable, optional
        ``fir(taps, x) -> y``, the FIR whose outputs the entries copy, ``y[n] = sum_k c[k] x[n - k]`` on a sequence. Default: the
        direct convolution ``numpy.convolve(taps, x)[:x.size]``, the arithmetic of a symbol-rate FIR (``scipy.signal.lfilter``
        with a denominator of one).

    Returns
    -------
    Lut2d
        With ``taps`` and ``levels`` recorded, so it is linear.

    Notes
    -----
    Every window is laid out in one sequence, each after the one before, and the FIR runs over it once: an entry is the FIR's
    output where its window has just filled, the same operations in the same order as anywhere inside a longer stream.

    Examples
    --------
    >>> t = lut2d_from_taps([0.5, 1.0], [-1.0, 1.0])
    >>> t.main, t.values.tolist()                                    # main: the larger tap; rows: the main symbol
    (1, [[-1.5, -0.5], [0.5, 1.5]])
    """
    c = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    lev = np.asarray(levels, dtype=float).ravel()
    n_levels, span = lev.size, c.size
    if n_levels < 2:
        raise ValueError("a 2D LUT needs at least two levels")
    main = int(np.argmax(np.abs(c))) if main is None else int(main)
    digits = _digits(n_levels, span)                                    # newest first
    seq = lev[digits[:, ::-1]].ravel()                                 # each window oldest first, one after the other
    y = np.convolve(c, seq)[: seq.size] if fir is None else np.asarray(fir(c, seq), dtype=float).ravel()
    entries = y[span - 1:: span]                                       # where each window has just filled
    values = _from_windows((n_levels, n_levels ** (span - 1)), n_levels, span, main, entries)
    return Lut2d(values, n_levels, main, taps=c, levels=lev)


def lut2d_from_function(f: Callable, levels, span: int, *, main: int = 0) -> Lut2d:
    """The 2D LUT of any function of a window's levels: ``f(window_levels)`` on an array of shape (n_windows, span), newest first.

    Examples
    --------
    >>> t = lut2d_from_function(lambda w: w[:, 0] * w[:, 1], [-1.0, 1.0], 2)
    >>> t.values.tolist(), t.is_linear
    ([[1.0, -1.0], [-1.0, 1.0]], False)
    """
    lev = np.asarray(levels, dtype=float).ravel()
    n_levels = lev.size
    digits = _digits(n_levels, int(span))
    entries = np.asarray(f(lev[digits]), dtype=float).ravel()
    values = _from_windows((n_levels, n_levels ** (int(span) - 1)), n_levels, int(span), main, entries)
    return Lut2d(values, n_levels, main, levels=lev)


class LinearPart(NamedTuple):
    """The least-squares linear part of a 2D LUT: ``offset + sum_k taps[k] level(s[n - k])``, and the RMS it leaves."""

    offset: float
    taps: np.ndarray
    residual_rms: float


def lut2d_linear_part(lut: Lut2d, levels) -> LinearPart:
    """The linear FFE closest to a 2D LUT, every window weighted alike (independent, equally likely symbols).

    Parameters
    ----------
    lut : Lut2d
    levels : array_like
        The level of each symbol.

    Returns
    -------
    LinearPart

    Examples
    --------
    >>> t = lut2d_from_taps([0.2, 1.0, -0.3], [-3.0, -1.0, 1.0, 3.0])
    >>> np.round(lut2d_linear_part(t, [-3.0, -1.0, 1.0, 3.0]).taps, 12).tolist()
    [0.2, 1.0, -0.3]
    """
    lev = np.asarray(levels, dtype=float).ravel()
    if lev.size != lut.n_levels:
        raise ValueError(f"{lev.size} levels for a table of {lut.n_levels}")
    digits = _digits(lut.n_levels, lut.span)
    a = np.c_[np.ones(digits.shape[0]), lev[digits]]
    y = lut.flat[lut2d_window_index(digits, lut.n_levels, lut.main)]
    coef, *_ = np.linalg.lstsq(a, y, rcond=None)
    return LinearPart(float(coef[0]), coef[1:], float(np.sqrt(np.mean((a @ coef - y) ** 2))))


# ------------------------------------------------------------------ streaming

class Lut2dChunk(NamedTuple):
    """One chunk through a 2D LUT: the outputs and the window carried to the next chunk (the last ``span - 1`` symbols, newest
    first)."""

    y: np.ndarray
    history: np.ndarray


def lut2d_new(lut: Lut2d, *, fill: int = 0) -> np.ndarray:
    """The window before the first symbol: ``span - 1`` symbols ``fill``, newest first. A FIR starts from zeros, which are no
    symbol, so the first ``span - 1`` outputs of a table and of the FFE it was filled from differ."""
    if not 0 <= int(fill) < lut.n_levels:
        raise ValueError(f"fill is a symbol, 0 .. {lut.n_levels - 1}")
    return np.full(lut.span - 1, int(fill), dtype=np.int64)


def lut2d_chunk(lut: Lut2d, symbols, history) -> Lut2dChunk:
    """The table's output for each new symbol, carrying the window between chunks: chunks of any size give one result.

    Examples
    --------
    >>> t = lut2d_from_taps([1.0, 0.5], [-1.0, 1.0])
    >>> h = lut2d_new(t)
    >>> a = lut2d_chunk(t, [1, 0], h)
    >>> b = lut2d_chunk(t, [1], a.history)
    >>> a.y.tolist() + b.y.tolist() == lut2d_chunk(t, [1, 0, 1], h).y.tolist()
    True
    """
    s = np.asarray(symbols, dtype=np.int64).ravel()
    h = np.asarray(history, dtype=np.int64).ravel()
    if h.size != lut.span - 1:
        raise ValueError(f"the history holds span - 1 = {lut.span - 1} symbols")
    line = np.r_[h[::-1], s]                                            # oldest first
    if not s.size:
        return Lut2dChunk(np.zeros(0), h)
    k = np.arange(s.size)[:, None] + (lut.span - 1) - np.arange(lut.span)[None, :]   # newest first
    y = lut2d_lookup(lut, line[k])
    return Lut2dChunk(y, line[::-1][: lut.span - 1].copy())
