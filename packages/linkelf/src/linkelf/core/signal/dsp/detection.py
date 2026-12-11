"""Time-domain receiver: slicing and the DFE, after the sampler.

The data path after the analog front end, as streaming functions:

1. :func:`~linkelf.core.signal.ams.sampler.sampler_new`, :func:`~linkelf.core.signal.ams.sampler.sampler_chunk`: one sample per UI from the waveform, at the fixed
   instant ``k * samples_per_ui + phase_samples`` (CDR "fixed" mode) plus a timing offset per UI
   (Rx jitter, :func:`linkelf.core.noise.streams.jitter_new`), interpolated between grid samples. Jitter
   stays a timing quantity until this step.
2. Rx FFE on the samples: :func:`linkelf.core.signal.dsp.taps.fir_stream` (symbol spaced, ``step=1``;
   the cursor tap ``n_pre`` delays the output by ``n_pre`` UI).
3. :func:`slicer`: the symbol between two thresholds, halfway between the levels by default
   (:func:`midpoint_thresholds`) or given, a setting of the receive DSP (:func:`balanced_thresholds` balances
   the errors on either side when the noise differs from level to level); :func:`dfe_new`, :func:`dfe_chunk`: decision
   feedback, ``y[k] = x[k] - sum_j b[j] a[k - 1 - j]``, with decided symbols (decision-directed, error
   propagation included) or with given symbols (data-aided, the statistical engine's assumption: no
   error propagation).

All state is data and is carried between calls, so the output is the same however the stream is
cut into chunks (the sampler emits each UI as soon as the samples it needs have arrived).
"""

from __future__ import annotations

from bisect import bisect_right
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp.taps import check_tap_mask

__all__ = ["slicer", "midpoint_thresholds", "check_thresholds", "balanced_thresholds", "Dfe", "DfeChunk", "dfe_new", "dfe_chunk"]


def _interpolate(buffer, pos_abs, buffer_start, interp):
    # fraction from the absolute position, so the result does not depend on where the buffer starts
    i_abs = np.floor(pos_abs)
    u = pos_abs - i_abs
    i = i_abs.astype(np.int64) - buffer_start
    if interp == "linear":
        return buffer[i] * (1 - u) + buffer[i + 1] * u
    return (-u * (u - 1) * (u - 2) / 6 * buffer[i - 1] + (u + 1) * (u - 1) * (u - 2) / 2 * buffer[i]
            - (u + 1) * u * (u - 2) / 2 * buffer[i + 1] + (u + 1) * u * (u - 1) / 6 * buffer[i + 2])


def midpoint_thresholds(levels_v) -> np.ndarray:
    """The thresholds halfway between neighbouring levels: the slicer's default.

    Examples
    --------
    >>> midpoint_thresholds([-1.0, -1 / 3, 1 / 3, 1.0]).round(6).tolist()
    [-0.666667, 0.0, 0.666667]
    """
    levels_v = np.asarray(levels_v, dtype=float)
    return 0.5 * (levels_v[1:] + levels_v[:-1])


def check_thresholds(thresholds_v, levels_v) -> np.ndarray:
    """Thresholds as an array: one fewer than the levels, each strictly between its two neighbouring levels.

    Raises
    ------
    ValueError
        Another count, or a threshold that is not between its two levels.

    Examples
    --------
    >>> check_thresholds([-0.6, 0.05, 0.6], [-1.0, -1 / 3, 1 / 3, 1.0]).tolist()
    [-0.6, 0.05, 0.6]
    """
    levels_v = np.asarray(levels_v, dtype=float).ravel()
    t = np.asarray(thresholds_v, dtype=float).ravel()
    if t.size != levels_v.size - 1:
        raise ValueError(f"{levels_v.size} levels take {levels_v.size - 1} thresholds, not {t.size}")
    if not (np.all(t > levels_v[:-1]) and np.all(t < levels_v[1:])):
        raise ValueError(f"each threshold lies between its two levels: {t.tolist()} against {levels_v.tolist()}")
    return t


def balanced_thresholds(levels_v, sigma_v) -> np.ndarray:
    """The thresholds that balance the errors on either side when each level has Gaussian noise of its own width.

    Each threshold sits where its distance to the two neighbouring levels, in units of their own noise, is the same, so the
    error probability up from the lower level equals that down from the upper one:
    ``t_i = (m_i s_(i+1) + m_(i+1) s_i) / (s_i + s_(i+1))``. With equal noise it is the midpoint; when the noise grows with the
    level, as shot noise and RIN do, it moves toward the quieter, lower level.

    Parameters
    ----------
    levels_v : array_like
        The levels' means, increasing.
    sigma_v : float or array_like
        The RMS noise of each level.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    Equalized optical levels with thermal noise and shot noise whose variance at the top level is 8 times the thermal one:

    >>> p = np.array([0.0245, 0.3415, 0.6585, 0.9755])
    >>> balanced_thresholds(p, np.sqrt(1 + 8 * p)).round(2).tolist()
    [0.14, 0.48, 0.8]
    """
    m = np.asarray(levels_v, dtype=float).ravel()
    s = np.broadcast_to(np.asarray(sigma_v, dtype=float), m.shape)
    if np.any(s <= 0):
        raise ValueError("each level's noise is above 0")
    return (m[:-1] * s[1:] + m[1:] * s[:-1]) / (s[:-1] + s[1:])


def _rising_levels(levels_v, *, least: int = 0) -> np.ndarray:
    """``levels_v`` as an array when it increases (with at least ``least`` levels), else a ValueError that says what it found,
    the likely cause and what to do. The slicer, the DFE and the adaptation loops check their levels with it.

    Examples
    --------
    >>> _rising_levels([-1.0, 1.0]).tolist()
    [-1.0, 1.0]
    >>> try:
    ...     _rising_levels([0.147, 0.122, 0.094, 0.068])
    ... except ValueError as e:
    ...     print(str(e).split(". ")[0])
    levels_v must be increasing, and these decrease: [0.147, 0.122, 0.094, 0.068] V
    """
    levels = np.asarray(levels_v, dtype=float).ravel()
    steps = np.diff(levels)
    shown = "[" + ", ".join(f"{v:.4g}" for v in levels) + "] V"
    if not np.any(steps <= 0):                                         # NaN levels pass, as the comparison is false
        if levels.size >= least:
            return levels
        raise ValueError(f"levels_v must be increasing, with {least} levels at least: {shown}")
    if np.all(steps < 0):
        raise ValueError(f"levels_v must be increasing, and these decrease: {shown}. A link that inverts gives levels that fall as "
                         "the symbol rises on its own axis: a modulator biased on its falling slope (a MachZehnder at its default bias, "
                         "V_pi / 2), a ring whose drive pulls its resonance onto the laser, an EML whose curve falls with the voltage, or "
                         "an inverting stage. The receiver corrects such a link's polarity in every engine, as a trained receiver does"
                         ", so a slicer's levels are those that rise: give these negated, as a run of the link reports "
                         "them. Biased on its rising slope (MachZehnder bias_v = -V_pi / 2), or driven with a negative amplitude_v on the "
                         "transmitter, the same link needs no correction")
    raise ValueError(f"levels_v must be increasing, and these are not monotonic: {shown}. Two levels are equal or out of order: "
                     "levels given out of the symbols' order, levels read where the signal is not (a sampling instant before the "
                     "pulse arrives), or a curve that folds within the drive's swing (a modulator driven past its peak or its "
                     "null). Give the levels in the order of the symbols, rising, as a run reads them at the sampling instant")


def slicer(x, levels_v, thresholds_v=None):
    """Decisions: the index of the level whose thresholds hold each input (by default the nearest level, thresholds halfway).

    Parameters
    ----------
    x : array_like
        Slicer inputs, any shape.
    levels_v : array_like
        Expected levels at the slicer, increasing (e.g. ``h0 * pam_levels(4)``).
    thresholds_v : array_like, optional
        The thresholds, a setting of the receive DSP (:func:`check_thresholds`). Default: midway between the levels
        (:func:`midpoint_thresholds`).

    Returns
    -------
    numpy.ndarray
        Symbols 0 .. len(levels_v) - 1, same shape as ``x``; a value on a threshold goes up.

    Examples
    --------
    >>> slicer([-0.9, -0.2, 0.0, 0.5, 2.0], [-1.0, -1 / 3, 1 / 3, 1.0]).tolist()
    [0, 1, 2, 2, 3]
    >>> slicer([-0.2, 0.0], [-1.0, -1 / 3, 1 / 3, 1.0], [-0.6, 0.05, 0.6]).tolist()
    [1, 1]
    """
    levels_v = np.asarray(levels_v, dtype=float)
    _rising_levels(levels_v)
    t = 0.5 * (levels_v[1:] + levels_v[:-1]) if thresholds_v is None else check_thresholds(thresholds_v, levels_v)
    return np.searchsorted(t, np.asarray(x, dtype=float), side="right")


class Dfe(NamedTuple):
    """State of a DFE: taps, slicer levels, the last decided levels (most recent first), for floating banks the indices of the
    taps that may be non-zero (None: every tap), and the slicer's thresholds (None: midway between the levels)."""

    taps: np.ndarray
    levels_v: np.ndarray
    history_v: np.ndarray
    active: np.ndarray | None = None
    thresholds_v: np.ndarray | None = None


def _thresholds(state) -> list:
    levels = state.levels_v
    return (0.5 * (levels[1:] + levels[:-1])).tolist() if state.thresholds_v is None else state.thresholds_v.tolist()


class DfeChunk(NamedTuple):
    slicer_in: np.ndarray
    symbols: np.ndarray
    state: Dfe


def dfe_new(taps, levels_v, *, mask=None, thresholds_v=None):
    """A DFE at rest (no previous decisions, so no feedback at first).

    Parameters
    ----------
    taps : array_like
        Feedback taps b[0] (first post-cursor) .. b[n - 1], relative to the cursor:
        b[j] = h[j + 1] / h[0] for a symbol-spaced pulse h with cursor h[0].
    levels_v : array_like
        Slicer levels in V, increasing: ``h[0] * pam_levels(n_levels)``.
    mask : array_like of bool, optional
        The taps that may be non-zero (:func:`~linkelf.core.signal.dsp.taps.tap_mask`), for floating banks: only
        they cost anything, so a far bank costs its own length, and ``taps`` must be zero elsewhere. None:
        every tap.
    thresholds_v : array_like, optional
        The slicer's thresholds (:func:`check_thresholds`). None: midway between the levels.

    Returns
    -------
    Dfe

    Notes
    -----
    The fed-back value of a decision is its slicer level times the tap,
    ``b[j] * levels_v[a]`` = ``h[j + 1] * pam_levels[a]``: exactly the post-cursor ISI of that
    symbol when the decision is right.

    Examples
    --------
    >>> d = dfe_new([0.5], [-1.0, 1.0])
    >>> dfe_chunk(d, [1.0, 0.3, -0.9]).symbols.tolist()
    [1, 0, 0]
    """
    levels_v = np.asarray(levels_v, dtype=float)
    _rising_levels(levels_v)
    taps = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    mask = check_tap_mask(taps, mask)
    thresholds_v = None if thresholds_v is None else check_thresholds(thresholds_v, levels_v)
    return Dfe(taps, levels_v, np.zeros(taps.size), None if mask is None else np.flatnonzero(mask), thresholds_v)


def _dfe_sparse(state, x, fed, columns):
    """:func:`dfe_chunk` reading only the taps ``state.active``, on a line of the fed-back levels, oldest first."""
    taps, levels, at = state.taps, state.levels_v, state.active
    n = taps.size
    if fed is not None and columns is None:                     # data-aided: one sum per tap
        line = np.r_[state.history_v[::-1], fed]
        feedback = np.zeros(x.size)
        for j in at:
            feedback += taps[j] * line[n - 1 - j: n - 1 - j + x.size]
        y = x - feedback
        return DfeChunk(y, slicer(y, levels, state.thresholds_v), state._replace(history_v=line[::-1][:n]))
    thresholds = _thresholds(state)
    lv = levels.tolist()
    line = state.history_v[::-1].tolist() + [0.0] * x.size      # UI k is at n + k, and tap j reads UI k - 1 - j
    offsets = (n - 1 - at).tolist()
    b = taps[at].tolist()
    per_ui = None if columns is None else columns[at].T.tolist()
    fed_v = None if fed is None else fed.tolist()
    y = np.empty(x.size)
    symbols = np.empty(x.size, dtype=np.int64)
    for k, xk in enumerate(x.tolist()):
        if per_ui is not None:
            b = per_ui[k]
        yk = xk - sum(bj * line[o + k] for bj, o in zip(b, offsets))
        s = bisect_right(thresholds, yk)
        y[k], symbols[k] = yk, s
        line[n + k] = lv[s] if fed_v is None else fed_v[k]
    new = state._replace(history_v=np.array(line[x.size:], dtype=float)[::-1])
    return DfeChunk(y, symbols, new._replace(taps=columns[:, -1].copy()) if x.size and columns is not None else new)


def dfe_chunk(state, x, known_symbols=None, taps_ui=None):
    """Equalize and slice one chunk of samples with the DFE.

    Parameters
    ----------
    state : Dfe
        From :func:`dfe_new` or the previous call.
    x : array_like
        Samples at the slicer's input before feedback (after any Rx FFE), one per UI.
    known_symbols : array_like of int, optional
        The transmitted symbols aligned with ``x``. Given: data-aided feedback (no error
        propagation, the statistical engine's assumption, the baseline), computed as one
        FIR. A negative entry is a UI with no symbol yet, which feeds back nothing. Omitted: decision-directed, symbol
        by symbol, errors propagate. The slicer still decides in both forms.
    taps_ui : array_like, optional
        Taps that change per UI, shape (n_taps, x.size): what a Live loop gives. The
        state's taps end as the last column.

    Returns
    -------
    DfeChunk
        ``slicer_in`` (x minus feedback), ``symbols`` (decisions) and ``state``. Chunks of any size
        give the same result as one call.

    Examples
    --------
    Post-cursor ISI of 0.4 removed exactly:

    >>> a = np.array([1.0, -1.0, -1.0, 1.0])
    >>> x = a + 0.4 * np.r_[0.0, a[:-1]]
    >>> r = dfe_chunk(dfe_new([0.4], [-1.0, 1.0]), x)
    >>> r.slicer_in.round(12).tolist(), r.symbols.tolist()
    ([1.0, -1.0, -1.0, 1.0], [1, 0, 0, 1])
    """
    x = np.asarray(x, dtype=float).ravel()
    taps, levels, hist = state.taps, state.levels_v, state.history_v
    n_taps = taps.size
    per_ui = columns = None
    if taps_ui is not None:
        columns = np.asarray(taps_ui, dtype=float)
        if columns.shape != (n_taps, x.size):
            raise ValueError(f"taps_ui must have shape ({n_taps}, {x.size})")
        per_ui = columns.T.tolist() if state.active is None else None
    fed = None
    if known_symbols is not None:
        known = np.asarray(known_symbols).ravel().astype(np.int64)
        if known.size != x.size:
            raise ValueError("known_symbols must align with x")
        fed = np.where(known >= 0, levels[known], 0.0)
    if state.active is not None:
        return _dfe_sparse(state, x, fed, columns)
    if fed is not None and per_ui is None:
        full = np.r_[hist[::-1], fed]                           # oldest first
        feedback = np.convolve(full, np.r_[0.0, taps])[n_taps: n_taps + x.size] if n_taps else np.zeros(x.size)
        y = x - feedback
        symbols = slicer(y, levels, state.thresholds_v)
        new_hist = full[::-1][:n_taps]
        return DfeChunk(y, symbols, state._replace(history_v=new_hist))
    thresholds = _thresholds(state)
    lv, b = levels.tolist(), taps.tolist()
    h = hist.tolist()
    fed_v = None if fed is None else fed.tolist()
    y = np.empty(x.size)
    symbols = np.empty(x.size, dtype=np.int64)
    for k, xk in enumerate(x.tolist()):
        if per_ui is not None:
            b = per_ui[k]
        yk = xk - sum(bj * hj for bj, hj in zip(b, h))
        s = bisect_right(thresholds, yk)
        y[k], symbols[k] = yk, s
        if n_taps:
            h = [lv[s] if fed_v is None else fed_v[k]] + h[:-1]
    new = state._replace(history_v=np.array(h, dtype=float))
    return DfeChunk(y, symbols, new._replace(taps=columns[:, -1].copy()) if per_ui else new)
