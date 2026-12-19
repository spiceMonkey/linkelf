"""Equalizers: tap limits, FFE and DFE filtering, pulse sampling, MMSE, floating taps, zero forcing.

Sign convention for an FFE: ``y[n] = sum_i c[i] x[n - i*step]`` (a causal FIR whose taps are
``step`` samples apart); the cursor tap ``c[n_pre]`` therefore appears with a delay of
``n_pre*step`` samples. A DFE subtracts ``sum_j b[j] a[n-1-j]`` from the slicer input, where ``a``
are the decided symbols.

MMSE notation (:func:`mmse_system`, :func:`mmse_ffe_dfe`): with ``u_k`` the equalizer input at
tap k and ``a[m]`` the symbol m UI before the newest, ``h0[k] = E[u_k a[d]]/s2``,
``Hb[j, k] = E[u_k a[d+1+j]]/s2`` and ``R[k, l] = E[u_k u_l]/s2``, with ``s2`` the symbol power and
``d`` the decision delay.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, NamedTuple

import numpy as np
from scipy.optimize import linprog
from scipy.signal import lfilter

from linkelf.core.operators.numeric import _vector
from linkelf.core.operators.transforms import symbol_spaced

__all__ = ["clip_taps", "quantize_taps", "ffe_tap_limits", "ffe_limits_violated", "TapLimits", "TapRules", "tap_limits",
           "TapViolation", "tap_violations", "check_tap_limits", "FirChunk", "TxFfeSweep", "ffe", "ffe_shifted",
           "fir_stream", "fir_sparse", "tx_ffe_response", "full_grid", "tx_ffe_sweep", "ctle_qualification", "UiPulse",
           "SamplePoint", "ui_pulse", "postcursors", "sample_point", "MmseSystem", "MmseTaps", "pam_symbol_power",
           "psd_to_autocorr", "pulse_autocorr", "mmse_system", "mmse_ffe_dfe", "mmse_held_taps",
           "MMSE_TAP_LIMIT_METHODS", "MMSE_LIMIT_SCALES", "mmse_error", "snr_db", "place_taps", "greedy_bank_search", "bank_placements",
           "find_banks", "ck_greedy_banks", "BANK_PLACEMENTS", "TapBanks", "normalize_banks", "tap_mask",
           "check_tap_mask", "check_banks", "DfeTaps", "TailLimits", "FloatingDfe", "ZfFfe", "dfe_taps",
           "tail_rss_limits", "floating_dfe", "zf_ffe", "residual_isi_response", "rxffe_power_response", "fir_response",
           "dfe_limited_cursors", "dfe_residual", "MMSE_NORMALIZATIONS", "LinearConstraints", "linear_constraints",
           "stack_constraints", "constraint_violation", "tap_range_constraints", "main_tap_constraints",
           "ratio_tap_constraints", "MainTapRule", "RatioTapRule"]


class FirChunk(NamedTuple):
    y: np.ndarray
    state: np.ndarray


class TxFfeSweep(NamedTuple):
    taps: np.ndarray            # (n_settings, n_taps): one Tx FFE per row, cursor included
    cursor_column: int          # column of the cursor in ``taps``
    swept: np.ndarray           # swept tap indices (precursors then post-cursors), longest list first
    value_index: np.ndarray     # (n_settings, n_pre + n_post): index into each tap's value list
    cursor: np.ndarray          # (n_settings,): cursor value of each row


class UiPulse(NamedTuple):
    h: np.ndarray               # UI-spaced samples
    cursor: int                 # index of the cursor sample in ``h``


class SamplePoint(NamedTuple):
    cursor: int | None          # chosen sampling instant (sample index), None if none exists
    peak: int                   # index of the pulse peak
    crossing: int | None        # start of the Mueller-Muller window ("mm" and "mod_mm" rules)


class MmseSystem(NamedTuple):
    R: np.ndarray               # (..., n, n)
    h0: np.ndarray              # (..., n)
    Hb: np.ndarray              # (..., n_dfe, n)


class MmseTaps(NamedTuple):
    w: np.ndarray               # (..., n) FFE taps, h0 . w = 1 unless normalized otherwise
    b: np.ndarray               # (..., n_dfe) DFE taps


class DfeTaps(NamedTuple):
    taps: np.ndarray            # DFE taps relative to the reference sample
    cancelled: np.ndarray       # the part of each post-cursor sample the DFE removes


class TailLimits(NamedTuple):
    rss: float
    b_max: np.ndarray
    b_min: np.ndarray


class FloatingDfe(NamedTuple):
    positions: np.ndarray       # bank tap positions in the post-cursor array, sorted
    taps: np.ndarray            # tap value at each position (zero elsewhere)
    residual: np.ndarray        # post-cursor ISI left after the floating taps
    limits: np.ndarray          # tap magnitude limit at each position (zero elsewhere)


class TapBanks(NamedTuple):
    banks: tuple                # ((start, length), ...), sorted
    mask: np.ndarray | None     # which taps may be non-zero; None: every tap, no floating banks


class ZfFfe(NamedTuple):
    taps: np.ndarray
    matrix: np.ndarray          # V[r, q] = h[k + q - r], the sampled pulse matrix


class TapViolation(NamedTuple):
    """One tap outside its limits (:func:`tap_violations`)."""

    block: str                  # "ffe" or "dfe"
    tap: int                    # index on the block's flat line of taps
    value: float                # as compared: relative to the reference tap when the limits are
    lo: float
    hi: float


class TapLimits(NamedTuple):
    """The limits a receiver's taps are checked against, per tap of the flat lines (:func:`check_tap_limits`).

    ``ffe_lo``, ``ffe_hi``: relative to the magnitude of tap ``cursor``, as in :func:`mmse_ffe_dfe`, and ``+-inf`` on
    that tap. ``dfe_lo``, ``dfe_hi``: relative to the slicer's level, as a DFE tap is. None: no limit on that block."""

    ffe_lo: np.ndarray | None
    ffe_hi: np.ndarray | None
    dfe_lo: np.ndarray | None
    dfe_hi: np.ndarray | None
    cursor: int = 0


class TapRules(NamedTuple):
    """The numbers of a receiver's tap limits before they meet a block (:func:`tap_limits`), each None when not given.

    ``ffe_pre1``, ``ffe_post1``, ``ffe_tapn``: the first pre-cursor, the first post-cursor and the other taps of an Rx FFE,
    each relative to its cursor tap. ``dfe_max1``, ``dfe_min1``, ``dfe_maxn``, ``dfe_minn``: the first tap of a DFE and the
    others, relative to the slicer's level. ``floating``: the taps of a floating bank of either."""

    ffe_pre1: np.ndarray | None = None
    ffe_post1: np.ndarray | None = None
    ffe_tapn: np.ndarray | None = None
    dfe_max1: np.ndarray | None = None
    dfe_min1: np.ndarray | None = None
    dfe_maxn: np.ndarray | None = None
    dfe_minn: np.ndarray | None = None
    floating: np.ndarray | None = None


# ------------------------------------------------------------------ limits and quantization

def clip_taps(x, lo, hi):
    """Clip taps elementwise to ``[lo, hi]``.

    Parameters
    ----------
    x : array_like
        Real taps, any shape.
    lo, hi : array_like
        Limits, broadcast against ``x``. A NaN limit is ignored.

    Returns
    -------
    numpy.ndarray
        ``min(hi, max(lo, x))``: NumPy's clip rule, so where ``lo > hi`` the upper limit wins.

    Notes
    -----
    Callers that scale limits by a reference tap order the two products by the reference's sign
    (:func:`dfe_taps`) or scale them by its magnitude, so limits are inverted only when given that way.

    See Also
    --------
    quantize_taps, dfe_taps

    Examples
    --------
    >>> clip_taps([-0.5, 0.2, 0.9], -0.3, 0.85).tolist()
    [-0.3, 0.2, 0.85]
    """
    x = np.asarray(x)
    if np.iscomplexobj(x):
        raise TypeError("box limits are not defined for complex taps")
    return np.fmin(hi, np.fmax(lo, x))


def quantize_taps(x, step, ref=1.0):
    """Round tap magnitudes down to a multiple of ``step * |ref|``, keeping the sign.

    Parameters
    ----------
    x : array_like
        Taps or sample values, any shape.
    step : float
        Resolution relative to ``ref``; 0 leaves ``x`` unchanged.
    ref : float, default 1
        Reference (for example the cursor sample) the resolution is relative to; its magnitude sets the step, so a negative
        cursor (an inverting link) keeps each value's sign.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> quantize_taps([0.27, -0.27], 0.1).tolist()
    [0.2, -0.2]
    >>> quantize_taps([0.27, -0.27], 0.1, ref=-1.0).tolist()
    [0.2, -0.2]
    """
    x = np.asarray(x)
    if step == 0:
        return x
    return np.floor(np.abs(x / ref) / step) * step * np.sign(x) * np.abs(ref)


def ffe_tap_limits(n_pre, n_post, pre1_max, post1_max, tapn_max, *, n_floating=0, floating_max=0.0):
    """Upper and lower tap limits, relative to the cursor, of an FFE with optional floating taps.

    Parameters
    ----------
    n_pre, n_post : int
        Contiguous precursor and post-cursor taps; the cursor is tap ``n_pre``.
    pre1_max, post1_max : float
        Magnitude limits of the first precursor and the first post-cursor.
    tapn_max : float
        Magnitude limit of the other contiguous taps.
    n_floating : int, default 0
        Floating taps appended after the contiguous ones.
    floating_max : float, default 0
        Magnitude limit of the floating taps.

    Returns
    -------
    tuple of numpy.ndarray
        ``(hi, lo)``, each of length ``n_pre + 1 + n_post + n_floating``; the cursor entry is 1 in
        both.

    Examples
    --------
    >>> hi, lo = ffe_tap_limits(2, 1, 0.5, 0.4, 0.2)
    >>> hi.tolist(), lo.tolist()
    ([0.2, 0.5, 1.0, 0.4], [-0.2, -0.5, 1.0, -0.4])
    """
    n = n_pre + 1 + n_post + n_floating
    hi = np.full(n, float(tapn_max))
    hi[n_pre] = 1.0
    if n_pre:
        hi[n_pre - 1] = pre1_max
    if n_post:
        hi[n_pre + 1] = post1_max
    hi[n_pre + 1 + n_post:] = floating_max
    lo = -hi
    lo[n_pre] = 1.0
    return hi, lo


def _per_tap(values: np.ndarray, n: int) -> np.ndarray:
    """One number per tap of ``n``: ``values`` as far as they go, then their last."""
    out = np.full(n, float(values[-1]))
    out[: min(values.size, n)] = values[: n]
    return out


def tap_limits(rules: TapRules, n_ffe: int = 0, cursor: int = 0, n_dfe: int = 0, *, ffe_banks=(), dfe_banks=()) -> TapLimits | None:
    """The limits on an Rx FFE and a DFE, per tap of their flat lines.

    Parameters
    ----------
    rules : TapRules
    n_ffe, cursor : int
        The FFE's length and its cursor tap; 0 taps: no FFE.
    n_dfe : int
        The DFE's length; 0: no DFE.
    ffe_banks, dfe_banks : iterable of (int, int), default ()
        The blocks' floating banks: their taps take ``rules.floating``.

    Returns
    -------
    TapLimits or None
        None when the rules set nothing on these blocks. FFE limits are relative to the cursor tap's magnitude and open on
        that tap, DFE limits relative to the slicer's level: the tap is a fraction of the cursor. What the rules leave out
        is open, except that a missing ``dfe_min1`` or ``dfe_minn`` mirrors its maximum.

    Notes
    -----
    The DFE's limits are the b_max(n) of 802.3 Table 93A-1 with the minima of 802.3ck 93A.1.6, and ``floating`` is the
    floating taps' magnitude limit of the same table. A limit on the root-sum-of-squares of the floating taps' tail, 802.3ck
    93A.1.6.1, holds on a group of taps and is not read here.

    Examples
    --------
    >>> r = TapRules(ffe_pre1=np.array([0.3]), dfe_max1=np.array([0.8]), dfe_maxn=np.array([0.2]), floating=np.array([0.1]))
    >>> t = tap_limits(r, 3, 1, 6, dfe_banks=((4, 2),))
    >>> t.ffe_hi.tolist(), t.dfe_hi.tolist()
    ([0.3, inf, inf], [0.8, 0.2, 0.2, 0.2, 0.1, 0.1])
    >>> tap_limits(TapRules(), 3, 1, 6) is None
    True
    """
    pre, post, tapn, b1_max, b1_min, bn_max, bn_min, floating = rules
    ffe_lo = ffe_hi = dfe_lo = dfe_hi = None
    ffe_banks, dfe_banks = normalize_banks(ffe_banks), normalize_banks(dfe_banks)

    def first(v):
        return np.inf if v is None else float(v[0])

    if n_ffe and (pre is not None or post is not None or tapn is not None or (floating is not None and ffe_banks)):
        ffe_hi, _ = ffe_tap_limits(cursor, n_ffe - 1 - cursor, first(pre), first(post), first(tapn))
        for start, length in ffe_banks:
            ffe_hi[start: start + length] = first(floating)
        ffe_hi[cursor] = np.inf
        ffe_lo = -ffe_hi
    if n_dfe and any(v is not None for v in (b1_max, b1_min, bn_max, bn_min)) or (n_dfe and floating is not None and dfe_banks):
        dfe_hi, dfe_lo = np.full(n_dfe, np.inf), np.full(n_dfe, -np.inf)
        if b1_max is not None:
            dfe_hi[0], dfe_lo[0] = float(b1_max[0]), -float(b1_max[0])
        if b1_min is not None:
            dfe_lo[0] = float(b1_min[0])
        if n_dfe > 1 and bn_max is not None:
            dfe_hi[1:] = _per_tap(bn_max, n_dfe - 1)
            dfe_lo[1:] = -dfe_hi[1:]
        if n_dfe > 1 and bn_min is not None:
            dfe_lo[1:] = _per_tap(bn_min, n_dfe - 1)
        for start, length in dfe_banks:
            dfe_hi[start: start + length] = first(floating)
            dfe_lo[start: start + length] = -first(floating)
    if ffe_hi is None and dfe_hi is None:
        return None
    return TapLimits(ffe_lo, ffe_hi, dfe_lo, dfe_hi, int(cursor))


def ffe_limits_violated(c, cursor, *, n_pre=0, n_post=0, cursor_min=-np.inf, pre1_max=np.inf,
                        post1_max=np.inf, tapn_max=np.inf, stop=None):
    """Whether FFE taps break a cursor minimum or per-tap magnitude limits.

    Parameters
    ----------
    c : array_like
        Taps, normalized to the cursor or not.
    cursor : int
        Index of the cursor tap.
    n_pre, n_post : int
        Numbers of limited precursor and post-cursor taps.
    cursor_min : float
        Lower limit of the cursor tap.
    pre1_max, post1_max, tapn_max : float
        Magnitude limits of the first precursor, the first post-cursor and the other taps.
    stop : int, optional
        Outer post-cursor taps are checked in ``[cursor + 2, stop)``; default to the end.

    Returns
    -------
    bool

    Examples
    --------
    >>> ffe_limits_violated([-0.1, 1.0, -0.3], 1, n_pre=1, n_post=1, post1_max=0.25)
    True
    """
    c = np.asarray(c)
    if np.real(c[cursor]) < cursor_min:
        return True
    limit = np.full(c.size, np.inf)
    if n_post > 1:
        limit[cursor + 2: stop] = tapn_max
    if n_post:
        limit[cursor + 1] = post1_max
    if n_pre > 1 and cursor > 1:
        limit[: cursor - 1] = tapn_max
    if n_pre and cursor > 0:
        limit[cursor - 1] = pre1_max
    return bool(np.any(np.abs(c) > limit))


def tap_violations(taps, lo=-np.inf, hi=np.inf, *, block="", reference=None, mask=None):
    """The taps outside their limits, one record per tap. Nothing is changed: the taps stay as they are.

    Parameters
    ----------
    taps : array_like
    lo, hi : array_like, default no limit
        Limits, broadcast against ``taps``.
    block : str, default ""
        What the records name, ``"ffe"`` or ``"dfe"``.
    reference : int, optional
        The tap the limits are relative to: each tap is compared as ``taps[i] / |taps[reference]|``.
    mask : array_like of bool, optional
        The taps that exist (:func:`tap_mask`). A gap is exactly zero and is not a tap.

    Returns
    -------
    tuple of TapViolation
        Empty when every tap is inside. A NaN tap compares as inside: a failed solve is not a limit's business.

    Notes
    -----
    New for the adaptation loop's solve. :func:`ffe_limits_violated` answers the same question with one
    bool, for the search over candidates, and :func:`clip_taps` moves the taps; this leaves them and says which.

    Examples
    --------
    >>> tap_violations([0.1, 0.5, -0.1], -0.2, 0.4, block="dfe")
    (TapViolation(block='dfe', tap=1, value=0.5, lo=-0.2, hi=0.4),)
    >>> tap_violations([-0.1, 2.0, -0.6], [-0.2, -np.inf, -0.25], [0.2, np.inf, 0.25], block="ffe", reference=1)
    (TapViolation(block='ffe', tap=2, value=-0.3, lo=-0.25, hi=0.25),)
    """
    t = np.asarray(taps, dtype=float).ravel()
    v = t if reference is None else t / abs(t[int(reference)])
    lo, hi = (np.broadcast_to(np.asarray(a, dtype=float), t.shape) for a in (lo, hi))
    room = 1e-12 * np.maximum(1.0, np.abs(lo)), 1e-12 * np.maximum(1.0, np.abs(hi))     # a tap on its limit is inside it
    out = (v < lo - room[0]) | (v > hi + room[1])
    if mask is not None:
        out = out & np.asarray(mask, dtype=bool)
    return tuple(TapViolation(block, int(i), float(v[i]), float(lo[i]), float(hi[i])) for i in np.flatnonzero(out))


def check_tap_limits(limits, ffe_taps=(), dfe_taps=(), *, ffe_mask=None, dfe_mask=None):
    """FFE and DFE taps against one :class:`TapLimits`.

    Parameters
    ----------
    limits : TapLimits
    ffe_taps, dfe_taps : array_like
        The flat lines of taps; an empty line is not checked.
    ffe_mask, dfe_mask : array_like of bool, optional
        As :func:`tap_violations`.

    Returns
    -------
    tuple of TapViolation

    Examples
    --------
    >>> hi = np.array([0.25, np.inf, 0.25])
    >>> lim = TapLimits(-hi, hi, np.array([-0.5]), np.array([0.5]), cursor=1)
    >>> check_tap_limits(lim, [-0.1, 2.0, -0.6], [0.7])[1]
    TapViolation(block='dfe', tap=0, value=0.7, lo=-0.5, hi=0.5)
    """
    out = ()
    if limits.ffe_hi is not None and np.size(ffe_taps):
        out += tap_violations(ffe_taps, limits.ffe_lo, limits.ffe_hi, block="ffe", reference=limits.cursor, mask=ffe_mask)
    if limits.dfe_hi is not None and np.size(dfe_taps):
        out += tap_violations(dfe_taps, limits.dfe_lo, limits.dfe_hi, block="dfe", mask=dfe_mask)
    return out


# ------------------------------------------------------------------ filtering

def ffe(c, x, *, step=1):
    """Linear FFE (FIR with taps ``step`` samples apart) of a whole record, tail kept.

    Parameters
    ----------
    c : array_like
        Taps, shape (n_taps,).
    x : array_like
        Input, shape (..., n); the last axis is time.
    step : int, default 1
        Samples between taps (``samples_per_ui`` for a symbol-spaced FFE on a sampled waveform).

    Returns
    -------
    numpy.ndarray
        Shape (..., n + (n_taps - 1)*step): ``y[m] = sum_i c[i] x[m - i*step]``. Nothing is lost:
        the samples a precursor tap moves before ``x[0]`` and a post-cursor tap moves past
        ``x[-1]`` are all in ``y``. With the cursor at tap ``n_pre``, ``y[n_pre*step + k]`` lines up
        with ``x[k]``.

    Notes
    -----
    The filter is linear, not circular: the end of a pulse does not wrap onto its start, and the
    precursor taps do not wrap its start onto its end. Taps are applied in order, each skipped when zero.

    See Also
    --------
    fir_stream : the same filter chunk by chunk, with state.
    ffe_shifted

    Examples
    --------
    >>> ffe([-0.1, 1.0, -0.2], [0.0, 1.0, 0.0, 0.0]).tolist()
    [0.0, -0.1, 1.0, -0.2, 0.0, 0.0]
    """
    c = np.atleast_1d(np.asarray(c)).ravel()
    x = np.asarray(x)
    n = x.shape[-1]
    y = np.zeros(x.shape[:-1] + (n + (c.size - 1) * step,), dtype=np.result_type(c, x, float))
    for i in np.flatnonzero(c):
        y[..., i * step: i * step + n] += c[i] * x
    return y


def ffe_shifted(c, x_shifted):
    """FFE when the shifted copies of the input are already given, one per tap.

    Parameters
    ----------
    c : array_like
        Taps, shape (n_taps,).
    x_shifted : array_like
        Shape (..., n_taps, n): row i is the input as seen by tap i.

    Returns
    -------
    numpy.ndarray
        Shape (..., n): ``sum_i c[i] x_shifted[..., i, :]``, taps applied in order and skipped
        when zero. All-zero taps give zeros of that shape.

    Examples
    --------
    >>> ffe_shifted([0.5, 0.0, 2.0], [[1.0, 2.0], [7.0, 7.0], [0.0, 1.0]]).tolist()
    [0.5, 3.0]
    """
    c = np.atleast_1d(np.asarray(c)).ravel()
    x = np.asarray(x_shifted)
    x = x.reshape((c.size, -1)) if x.ndim < 2 else x
    y = np.zeros(x.shape[:-2] + x.shape[-1:], dtype=np.result_type(c, x, float))
    for i in np.flatnonzero(c):
        y = x[..., i, :] * c[i] + y
    return y


def fir_stream(c, x, *, step=1, state=None):
    """Causal FIR ``y[n] = sum_i c[i] x[n - i*step]``, carrying state between chunks.

    Parameters
    ----------
    c : array_like
        Taps, shape (n_taps,).
    x : array_like
        Input samples of this chunk, shape (..., n).
    step : int, default 1
        Samples between taps.
    state : numpy.ndarray, optional
        State returned for the previous chunk, shape (..., (n_taps - 1)*step); ``None`` starts
        from rest.

    Returns
    -------
    FirChunk
        ``y`` (same shape as ``x``) and ``state``. Concatenated chunks equal the first samples of
        :func:`ffe` on the whole record.

    Examples
    --------
    >>> blk = fir_stream([1.0, 0.5], [1.0, 0.0])
    >>> blk.y.tolist(), fir_stream([1.0, 0.5], [0.0, 0.0], state=blk.state).y.tolist()
    ([1.0, 0.5], [0.0, 0.0])
    """
    c = np.atleast_1d(np.asarray(c)).ravel()
    x = np.asarray(x)
    b = np.zeros((c.size - 1) * step + 1, dtype=np.result_type(c, float))
    b[::step] = c
    if b.size == 1:
        return FirChunk(b[0] * x, np.zeros(x.shape[:-1] + (0,)))
    if state is None:
        state = np.zeros(x.shape[:-1] + (b.size - 1,))
    return FirChunk(*lfilter(b, [1.0], x, axis=-1, zi=state))


def fir_sparse(c, x, *, step=1, state=None):
    """:func:`fir_stream` for a line of taps that is mostly zero: only the non-zero taps cost anything.

    The same ``y[n] = sum_i c[i] x[n - i*step]`` with one product per non-zero tap, so a far bank costs
    its own length and not its distance. ``lfilter``, in :func:`fir_stream`, runs through every tap.

    Parameters
    ----------
    c : array_like
        Taps, shape (n_taps,).
    x : array_like
        Input samples of this chunk, shape (..., n).
    step : int, default 1
        Samples between taps.
    state : numpy.ndarray, optional
        The last ``(n_taps - 1)*step`` inputs, oldest first, as returned for the previous chunk; ``None``
        starts from rest. It has the shape of :func:`fir_stream`'s state and holds something else:
        inputs, not partial sums, so a stream stays with one of the two.

    Returns
    -------
    FirChunk
        ``y`` (same shape as ``x``) and ``state``. The result does not depend on how the stream is cut,
        to the last bit. Against :func:`fir_stream` it differs by rounding only.

    Examples
    --------
    >>> blk = fir_sparse([1.0, 0.0, 0.0, -0.5], [1.0, 0.0, 0.0])
    >>> blk.y.tolist(), fir_sparse([1.0, 0.0, 0.0, -0.5], [0.0, 0.0], state=blk.state).y.tolist()
    ([1.0, 0.0, 0.0], [-0.5, 0.0])
    """
    c = np.atleast_1d(np.asarray(c, dtype=float)).ravel()
    x = np.asarray(x, dtype=float)
    n = (c.size - 1) * step
    past = np.zeros(x.shape[:-1] + (n,)) if state is None else np.asarray(state, dtype=float)
    line = np.concatenate((past, x), axis=-1)
    y = np.zeros(x.shape)
    for i in np.flatnonzero(c):
        at = n - int(i) * step
        y += c[i] * line[..., at: at + x.shape[-1]]
    return FirChunk(y, line[..., line.shape[-1] - n:])


def tx_ffe_response(c, f_hz, f_baud_hz, *, cursor=None):
    """Frequency response of a symbol-spaced FFE, referred to its cursor.

    Parameters
    ----------
    c : array_like
        Taps, shape (..., n_taps).
    f_hz : array_like
        Frequencies in Hz, shape (n_f,).
    f_baud_hz : float
        Symbol rate in Hz.
    cursor : int, optional
        Cursor tap; defaults to the largest tap (the first, if several are equal).

    Returns
    -------
    numpy.ndarray
        Complex ``sum_k c[k] exp(-j 2 pi (k - cursor) f / f_baud)``, shape (..., n_f).

    Examples
    --------
    >>> h = tx_ffe_response([-0.1, 0.8, -0.1], [0.0, 26.5625e9], 53.125e9)
    >>> [round(float(v), 6) for v in h.real]
    [0.6, 1.0]
    """
    c = np.asarray(c, dtype=float)
    c = c.reshape(1) if c.ndim == 0 else c
    cur = int(np.argmax(c)) if cursor is None else int(cursor)
    f_hz = np.asarray(f_hz, dtype=float).ravel()
    k = np.arange(c.shape[-1]) - cur
    return c @ np.exp(-2j * np.pi * k[:, None] * f_hz[None, :] / f_baud_hz)


def full_grid(cells):
    """All combinations of the value lists, one row each, last column varying fastest.

    Examples
    --------
    >>> full_grid([[0, 1], [5, 6, 7]]).shape
    (6, 2)
    """
    if not cells:
        return np.zeros((1, 0))
    grids = np.meshgrid(*[np.atleast_1d(np.asarray(v, dtype=float)).ravel() for v in cells], indexing="ij")
    return np.column_stack([g.ravel() for g in grids])


def ctle_qualification(kind, g_dc_db, g_dc2_db, g_qual=None, g2_qual=None) -> np.ndarray:
    """Allowed CTLE gain pairs: (n_lf_gains, n_gains) of 0/1 from ``g_qual`` and ``g2_qual``.

    For CTLE type ``CL120d`` with ``g2_qual`` bands (descending), a pair (g_DC, g_DC2) is allowed when
    g_DC2 falls in a band and g_DC within that band's ``g_qual`` range; other types allow every gain.

    Examples
    --------
    >>> ctle_qualification("CL120d", np.array([-2.0, -1.0, 0.0]), np.array([-1.0, 0.0]), np.array([[-1.0, 0.0]]),
    ...                    np.array([0.0])).tolist()
    [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
    """
    gdc = np.ravel(g_dc_db, order="F").astype(float)
    ghp = np.ravel(g_dc2_db, order="F").astype(float)
    gqual, g2qual = np.zeros(0) if g_qual is None else g_qual, np.zeros(0) if g2_qual is None else g2_qual
    if kind != "CL120d":
        return np.ones(gdc.size)
    if np.size(gqual) == 0 and np.size(g2qual) == 0:
        return np.ones((ghp.size, gdc.size))
    order = np.argsort(-np.ravel(g2qual, order="F").astype(float), kind="stable")
    g2 = np.ravel(g2qual, order="F").astype(float)[order]
    gq = np.atleast_2d(np.asarray(gqual, dtype=float))
    if gq.shape[0] == 1 and order.size > 1 and gq.shape[1] == order.size:
        gq = gq.T
    gq = gq[order, :]
    bands = np.column_stack([np.r_[g2[0] + np.finfo(float).eps, g2[:-1]], g2])  # (upper, lower) of each band
    gq = -np.sort(-gq, axis=1)
    qual = np.zeros((ghp.size, gdc.size))
    for j, g_lf in enumerate(ghp):
        for i, g in enumerate(gdc):
            for k in range(gq.shape[0]):
                if bands[k, 1] <= g_lf < bands[k, 0]:
                    if gq[k, 1] <= g < gq[k, 0]:
                        qual[j, i] = 1
                        break
    return qual


def tx_ffe_sweep(pre, post):
    """Settings of a Tx FFE sweep whose cursor is one minus the sum of the other taps' magnitudes.

    Parameters
    ----------
    pre : sequence of array_like
        Candidate values of each precursor, outermost first.
    post : sequence of array_like
        Candidate values of each post-cursor, innermost first.

    Returns
    -------
    TxFfeSweep
        Outer precursors and outer post-cursors fixed at zero are left out of ``taps``; every
        inner tap is kept. ``swept`` and ``value_index`` count all taps (precursors, then
        post-cursors) before trimming.

    Examples
    --------
    >>> s = tx_ffe_sweep([[0.0], [-0.1, 0.0]], [[-0.2, 0.0], [0.0]])
    >>> s.taps.tolist(), s.cursor_column
    ([[-0.1, 0.7, -0.2], [-0.1, 0.9, 0.0], [0.0, 0.8, -0.2], [0.0, 1.0, 0.0]], 1)
    """
    cells = [np.atleast_1d(np.asarray(v, dtype=float)).ravel() for v in list(pre) + list(post)]
    n_pre = len(pre)
    fixed_zero = np.array([c.size == 1 and c[0] == 0 for c in cells], dtype=bool)
    lengths = np.array([c.size for c in cells], dtype=float)
    swept = np.flatnonzero(lengths > 1)
    swept = swept[np.argsort(-lengths[swept], kind="stable")]
    grid = full_grid(cells)
    value_index = full_grid([np.arange(c.size, dtype=float) for c in cells]).astype(int)
    live_pre = np.flatnonzero(~fixed_zero[:n_pre])
    first_pre = int(live_pre[0]) if live_pre.size else n_pre
    live_post = np.flatnonzero(~fixed_zero[n_pre:]) + n_pre
    stop_post = int(live_post[-1]) + 1 if live_post.size else n_pre
    cursor = 1 - np.sum(np.abs(grid), axis=1)
    taps = np.column_stack([grid[:, first_pre:n_pre], cursor, grid[:, n_pre:stop_post]])
    return TxFfeSweep(taps, n_pre - first_pre, swept, value_index, cursor)


# ------------------------------------------------------------------ pulse sampling

def ui_pulse(pulse, cursor, samples_per_ui, n_ui=None):
    """UI-spaced samples of a pulse response through the sample ``cursor``.

    Parameters
    ----------
    pulse : array_like
        Pulse response, shape (n,).
    cursor : int
        Sample index of the sampling instant.
    samples_per_ui : int
    n_ui : int, optional
        Pad with zeros or truncate to this many UI.

    Returns
    -------
    UiPulse
        ``h`` and ``cursor`` with ``h[cursor] == pulse[cursor_sample]``.

    Examples
    --------
    >>> ui_pulse(np.arange(10.0), 5, 2)
    UiPulse(h=array([1., 3., 5., 7., 9.]), cursor=2)
    """
    pulse = np.asarray(pulse).ravel()
    h = pulse[cursor % samples_per_ui:: samples_per_ui]
    k = cursor // samples_per_ui
    if n_ui is not None:
        h = np.concatenate([h, np.zeros(max(n_ui - h.size, 0), dtype=h.dtype)])[:n_ui]
    return UiPulse(h, k)


def postcursors(pulse, cursor, samples_per_ui, n, *, offset=0):
    """Post-cursor samples ``pulse[cursor + offset + j*samples_per_ui]`` for j = 1..n.

    Raises
    ------
    IndexError
        If the window leaves the pulse.

    Examples
    --------
    >>> postcursors(np.arange(10.0), 2, 3, 2).tolist()
    [5.0, 8.0]
    """
    pulse = np.asarray(pulse).ravel()
    i = cursor + offset + samples_per_ui * np.arange(1, n + 1)
    if i.size and (i[-1] >= pulse.size or i[0] < 0):
        raise IndexError("post-cursor window leaves the pulse")
    return pulse[i]


def _crossing(pulse, peak, samples_per_ui, threshold):
    """Last index before ``peak`` (within 4 UI) where pulse - threshold rises through zero, or None."""
    start = max(peak - 4 * samples_per_ui, 0)
    hits = np.flatnonzero(np.diff(np.sign(pulse[start: peak + 1] - threshold)) >= 1)
    return int(hits[-1]) + start if hits.size else None


def _checked(pulse, i):
    if i[0] < 0 or i[-1] >= pulse.size:
        raise IndexError("timing metric window leaves the pulse")
    return pulse[i]


def sample_point(pulse, samples_per_ui, *, rule="peak", search=None, dfe_b1_min=0.0, dfe_b1_max=0.0,
                 rise_fraction=0.01, mm_limit_residue=False):
    """Choose the sampling instant on a pulse response.

    Parameters
    ----------
    pulse : array_like
        Pulse response, shape (n,).
    samples_per_ui : int
    rule : {"peak", "max_dv", "mm", "mod_mm"}
        ``"peak"``: the peak sample. ``"max_dv"``: the largest rise over one UI (sample minus the
        sample one UI earlier) within one UI of the peak. ``"mm"``: Mueller-Muller, the first
        precursor equals the first post-cursor left after the DFE. ``"mod_mm"``: the first
        post-cursor equals ``dfe_b1_max`` times the cursor.
    search : tuple of int, optional
        Half-open sample range ``(start, stop)`` for the peak; default the whole pulse.
    dfe_b1_min, dfe_b1_max : float, default 0
        Limits of the first DFE tap relative to the cursor; both 0 means no DFE. For ``"mm"`` the
        DFE removes the first post-cursor up to these limits (the tap is
        ``clip(h1 / h0, dfe_b1_min, dfe_b1_max)``, Equation (93A-26) of 802.3ck, whatever h0's sign), and the
        metric compares the first precursor with what is left.
    rise_fraction : float, default 0.01
        The Mueller-Muller search covers the 2 UI after the last point, within 4 UI before the
        peak, where the pulse rises through this fraction of the peak.
    mm_limit_residue : bool, default False
        Verification switch (``eq-mm-bmax``, ``eq-mm-post-cursor-floor``). For ``"mm"``, True
        takes the post-cursor left after the DFE as ``max(h1 - dfe_b1_max * h0, 0)``, the tap limit used as the
        tap and floored at 0. Default: the residue of the actual first DFE tap (802.3ck-2022 93A.1.6 b),
        Eqs. (93A-25), (93A-26)).

    Returns
    -------
    SamplePoint
        ``cursor`` and ``crossing`` are None when the pulse never rises through the threshold.

    Notes
    -----
    The residue of the actual tap is ``h1 - h0 clip(h1 / h0, dfe_b1_min, dfe_b1_max)``: with ``h0 >= 0``,
    ``h1 - clip(h1, dfe_b1_min h0, dfe_b1_max h0)``; with ``h0 < 0`` the two products swap.
    It equals
    ``max(h1 - dfe_b1_max * h0, 0)`` when ``h1 >= 0`` and ``dfe_b1_min <= 0``, and differs from it when the
    first post-cursor is negative or below ``dfe_b1_min * h0``. ``rise_fraction`` is part of the window's
    definition: at 0 the window may not be found at all, and where it is found the chosen instant moves.
    The peak and the rising crossing are read on the pulse as given, so the search takes the pulse's
    polarity to be normal: on an inverting link's pulse it finds the largest positive sample, not the
    main cursor. A sheet's run gives it the through channel's pulse after its receiver corrected the
    polarity (:mod:`~linkelf.engines.statistical.flow`).

    Reading of the text (IEEE Std 802.3-2022 93A.1.6 b), Equation (93A-25)): a pulse can satisfy (93A-25) at
    more than one instant before its peak (in its pre-ringing too). The text names "the" instant; this rule takes the root
    nearest before the peak, within the window above, and not the earliest one, where the pre-ringing would put it.

    See Also
    --------
    ui_pulse, postcursors

    Examples
    --------
    >>> t = np.arange(64) / 8.0
    >>> p = np.exp(-(((t - 4.0) / 0.6) ** 2)) + 0.3 * np.exp(-(((t - 5.0) / 0.6) ** 2))
    >>> sample_point(p, 8).cursor, sample_point(p, 8, rule="mm").cursor
    (32, 34)
    >>> sample_point(p, 8, rule="mm", dfe_b1_max=0.85).cursor
    29
    """
    pulse = np.asarray(pulse).ravel()
    lo, hi = (0, pulse.size) if search is None else search
    if lo < 0 or hi > pulse.size:
        raise IndexError("peak search range leaves the pulse")
    spui = int(samples_per_ui)
    peak = lo + int(np.argmax(pulse[lo:hi]))
    if rule == "peak":
        return SamplePoint(peak, peak, None)
    if rule == "max_dv":
        if peak < 2 * spui or peak + spui >= pulse.size:
            raise IndexError("max-DV window leaves the pulse")
        dv = pulse[peak - spui: peak + spui + 1] - pulse[peak - 2 * spui: peak + 1]
        return SamplePoint(peak - spui + int(np.argmax(dv)), peak, None)
    if rule not in ("mm", "mod_mm"):
        raise ValueError(f"unknown timing rule {rule!r}")
    zc = _crossing(pulse, peak, spui, rise_fraction * pulse[peak])
    if zc is None:
        return SamplePoint(None, peak, None)
    r = zc + np.arange(2 * spui + 1)
    h0, h1 = _checked(pulse, r), _checked(pulse, r + spui)
    if rule == "mod_mm":
        metric = np.abs(h1 - dfe_b1_max * h0)
    else:
        if mm_limit_residue:
            residue = np.maximum(h1 - dfe_b1_max * h0, 0.0)
        else:
            a0 = np.abs(h0)
            negative = h0 < 0                           # the tap h1 / h0 within [b1_min, b1_max] whatever h0's sign
            lo = np.where(negative, dfe_b1_max * h0, dfe_b1_min * a0)
            hi = np.where(negative, dfe_b1_min * h0, dfe_b1_max * a0)
            residue = h1 - np.fmin(hi, np.fmax(lo, h1))
        metric = np.abs(_checked(pulse, r - spui) - residue)
    return SamplePoint(zc + int(np.argmin(metric)), peak, zc)


# ------------------------------------------------------------------ MMSE

def pam_symbol_power(n_levels):
    """Mean symbol power of uniform PAM-``n_levels`` on [-1, 1].

    Examples
    --------
    >>> pam_symbol_power(2), round(pam_symbol_power(4), 6)
    (1.0, 0.555556)
    """
    return (n_levels ** 2 - 1) / (3 * (n_levels - 1) ** 2)


def psd_to_autocorr(psd_v2_per_hz, f_baud_hz):
    """Autocorrelation at UI lags of a two-sided PSD sampled on the FFT grid of one UI rate.

    Parameters
    ----------
    psd_v2_per_hz : array_like
        PSD in V^2/Hz on ``k * f_baud_hz / N``, k = 0..N-1, shape (..., N).
    f_baud_hz : float
        Symbol rate in Hz.

    Returns
    -------
    numpy.ndarray
        Real ``R[m] = ifft(S)[m] * f_baud_hz`` in V^2, shape (..., N).

    Examples
    --------
    >>> [round(float(r), 12) for r in psd_to_autocorr(np.full(4, 1e-11), 1e10)]
    [0.1, 0.0, 0.0, 0.0]
    """
    return np.fft.ifft(np.asarray(psd_v2_per_hz), axis=-1).real * f_baud_hz


def pulse_autocorr(h, n_lags):
    """Pulse autocorrelation ``r[j] = sum_n h[n] h[n-j]`` for j = 0..n_lags-1 (zero past the end).

    Examples
    --------
    >>> pulse_autocorr([1.0, 0.5], 3).tolist()
    [1.25, 0.5, 0.0]
    """
    h = np.asarray(h)
    return np.array([h[j:] @ h[: h.size - j] if j < h.size else 0.0 for j in range(n_lags)])


def _delayed(h, i):
    return np.where((i >= 0) & (i < h.size), h[np.clip(i, 0, h.size - 1)], 0.0)


def mmse_system(h, noise_autocorr_v2, decision_delay, n_dfe, taps, symbol_power, *, rhh=None):
    """Normal equations ``R``, ``h0``, ``Hb`` of :func:`mmse_ffe_dfe` for a UI-spaced pulse and noise.

    Reading of the text (P802.3dj D3.3 178A.1.8.1 and 178A.1.9.3, Equations (178A-32), (178A-41) and (178A-48), a draft): d_h, used in (178A-32) and in d = d_h + d_w, is not defined; it is taken as every UI of the record before the
    cursor. (178A-41) uses n both as the output index and as the summation index; it is read as a convolution with the cursor
    tap aligned to the decision. (178A-48) writes w(n) where the limited taps w_lim(n) are meant; it is read with the final taps.

    Parameters
    ----------
    h : array_like
        UI-spaced pulse response, shape (n_h,).
    noise_autocorr_v2 : array_like
        Stationary noise autocorrelation at UI lags 0, 1, ... in V^2.
    decision_delay : int
        Index into ``h`` seen by tap position 0 at the decision time.
    n_dfe : int
        DFE taps.
    taps : array_like of int
        Tap positions in UI, shape (..., n); may have gaps (floating taps). Leading axes batch
        several tap sets of the same size.
    symbol_power : float
        Mean symbol power (:func:`pam_symbol_power`).
    rhh : array_like, optional
        Precomputed :func:`pulse_autocorr` of ``h``.

    Returns
    -------
    MmseSystem

    Examples
    --------
    >>> s = mmse_system([0.1, 1.0, 0.3], np.zeros(3), 1, 1, [0, 1], 1.0)
    >>> s.h0.tolist(), s.Hb.tolist()
    ([1.0, 0.1], [[0.3, 1.0]])
    """
    h = np.asarray(h)
    rn = np.asarray(noise_autocorr_v2)
    taps = np.asarray(taps, dtype=int)
    lag = np.abs(taps[..., :, None] - taps[..., None, :])
    if rhh is None:
        rhh = pulse_autocorr(h, int(lag.max()) + 1)
    rhh = np.asarray(rhh)
    m = int(lag.max()) + 1 if lag.size else 0
    if lag.size and rhh.ndim == rn.ndim == 1 and min(rhh.size, rn.size) >= m:
        R = (rhh[:m] + rn[:m] / symbol_power)[lag]  # each lag's entry once, then gathered: the same values
    else:
        R = rhh[lag] + rn[lag] / symbol_power
    rows = decision_delay + 1 + np.arange(n_dfe)
    if taps.size and h.ndim == 1 and h.size:
        # h0 and Hb read h at decision_delay - taps .. decision_delay + n_dfe - taps: one zero-padded window
        lo, hi = decision_delay - int(taps.max()), decision_delay + n_dfe - int(taps.min()) + 1
        win = np.zeros(hi - lo, dtype=np.result_type(h, 0.0))
        a, z = max(lo, 0), min(hi, h.size)
        if a < z:
            win[a - lo: z - lo] = h[a:z]
        h0 = win[decision_delay - lo - taps]
        Hb = win[(rows - lo)[:, None] - taps[..., None, :]]
    else:
        h0 = _delayed(h, decision_delay - taps)
        Hb = _delayed(h, rows[:, None] - taps[..., None, :])
    return MmseSystem(R, h0, Hb)


def _qp_active_set(G, c, a_eq, b_eq, a_in, b_in, z, max_iter):
    """Primal active-set method: minimize z'Gz/2 + c'z with a_eq z = b_eq, a_in z >= b_in, from a
    feasible z. Returns the optimum, or None if it does not converge."""
    n, n_eq = z.size, a_eq.shape[0]
    work: list[int] = []
    for _ in range(max_iter):
        a = np.concatenate([a_eq, a_in[work]]) if work else a_eq
        m = a.shape[0]
        kkt = np.zeros((n + m, n + m))
        kkt[:n, :n], kkt[:n, n:], kkt[n:, :n] = G, -a.T, a
        rhs = np.concatenate([-(G @ z + c), np.zeros(m)])
        try:
            sol = np.linalg.solve(kkt, rhs)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(kkt, rhs, rcond=None)[0]
        p, lam = sol[:n], sol[n + n_eq:]
        if np.max(np.abs(p)) <= 1e-12 * max(1.0, np.max(np.abs(z))):
            if lam.size == 0 or lam.min() >= -1e-12 * max(1.0, np.max(np.abs(lam))):
                # polish: solve the final equality-constrained problem in one step
                rhs = np.concatenate([-c, b_eq, b_in[work]])
                try:
                    return np.linalg.solve(kkt, rhs)[:n]
                except np.linalg.LinAlgError:
                    return z
            work.pop(int(np.argmin(lam)))
            continue
        ap = a_in @ p
        slack = np.maximum(a_in @ z - b_in, 0.0)
        alpha, block = 1.0, None
        for i in np.flatnonzero(ap < 0):
            if i in work:
                continue
            ratio = slack[i] / -ap[i]
            if ratio < alpha:
                alpha, block = ratio, int(i)
        z = z + alpha * p
        if block is not None:
            work.append(block)
    return None


def _constrained_mmse(R, h0, Hb, w_max, w_min, b_max, b_min, ref_tap):
    """Taps minimizing the MMSE cost inside the limits; NaN if no taps satisfy them. Limits relative
    to |w[ref_tap]| make the feasible set the union of two convex sets, one per sign of the
    reference tap: both are solved and the better taps kept."""
    n, nb = h0.size, Hb.shape[0]
    G = 2.0 * np.block([[R, -Hb.T], [-Hb, np.eye(nb)]])
    c = -2.0 * np.concatenate([h0, np.zeros(nb)])
    best, best_cost = None, np.inf
    for s in ((1.0,) if ref_tap is None else (1.0, -1.0)):
        if s < 0 and not _negative_reference_feasible(h0, w_max, w_min, ref_tap):
            continue  # no taps within the limits give unit gain with a negative reference tap
        if s < 0 and best is not None and _negative_branch_bound(G, c, h0, nb, ref_tap, w_max, w_min) > best_cost + 1e-12 * abs(best_cost):
            continue  # even without the tap limits a negative reference tap costs more: nothing to gain
        z = _constrained_mmse_signed(G, c, h0, nb, w_max, w_min, b_max, b_min, ref_tap, s)
        if z is not None:
            cost = 0.5 * z @ G @ z + c @ z
            if cost < best_cost:
                best, best_cost = z, cost
    if best is None:
        return np.full(n, np.nan), np.full(nb, np.nan)
    return best[:n], best[n:]


def _pdas_batch(G, c, h0, nb, w_max, w_min, b_max, b_min, ref_tap, s=1.0, up0=None, lo0=None, max_steps=25):
    """One sign ``s`` of the reference tap in :func:`_constrained_mmse`, for a batch of problems at once.

    A primal-dual active-set iteration in which every limit is a bound on one tap: an FFE tap at a
    limit is that limit times ``s`` times the reference tap, a DFE tap at a limit is the limit. With the bounded
    taps eliminated, each step solves one small equality-constrained system per problem (all stacked
    in one ``numpy.linalg.solve``), then frees bounded taps with a negative multiplier and bounds the
    free taps that break a limit. A problem is done when its KKT conditions hold (no limit broken, no
    negative multiplier, reference tap of sign ``s``): that is the optimum, unique for this convex
    problem. ``up0`` / ``lo0`` (k, n + nb) give a starting set of bounded taps.

    Returns ``z`` (k, n + nb) and the mask of the problems done; the others are left to the caller.
    """
    k, N = c.shape
    n = N - nb
    hi_w = np.asarray(w_max, float)[:n]
    lo_w = np.asarray(w_min, float)[:n]
    bx, bn = np.asarray(b_max, float)[:nb], np.asarray(b_min, float)[:nb]
    other = np.arange(n) != ref_tap
    can_up = np.concatenate([np.isfinite(hi_w) & other, np.isfinite(bx)])
    can_lo = np.concatenate([np.isfinite(lo_w) & other, np.isfinite(bn)])
    hi_c = s * np.concatenate([np.where(np.isfinite(hi_w), hi_w, 0.0), np.zeros(nb)])  # FFE: times w[ref]
    lo_c = s * np.concatenate([np.where(np.isfinite(lo_w), lo_w, 0.0), np.zeros(nb)])
    hi_b = np.concatenate([np.zeros(n), np.where(np.isfinite(bx), bx, 0.0)])  # DFE: absolute
    lo_b = np.concatenate([np.zeros(n), np.where(np.isfinite(bn), bn, 0.0)])
    a = np.concatenate([h0, np.zeros((k, nb))], axis=1)
    up = np.zeros((k, N), dtype=bool) if up0 is None else up0.copy()
    lo = np.zeros((k, N), dtype=bool) if lo0 is None else lo0.copy()
    z_out = np.full((k, N), np.nan)
    done = np.zeros(k, dtype=bool)
    live = np.arange(k)
    ffe_part = np.concatenate([np.ones(n), np.zeros(nb)])  # 1 where the limit scales with w[ref]
    slow = np.zeros(k, dtype=bool)
    seen = [set() for _ in range(k)]
    eye = np.eye(N)
    Gl, cl, al = G, c, a
    for step in range(max_steps):
        if live.size != Gl.shape[0]:
            Gl, cl, al = G[live], c[live], a[live]
        u, l = up[live], lo[live]
        bounded = u | l
        T = eye * ~bounded[:, None, :]
        T[:, :, ref_tap] += np.where(u, hi_c, 0.0) + np.where(l, lo_c, 0.0)
        t0 = np.where(u, hi_b, 0.0) + np.where(l, lo_b, 0.0)
        Tt = np.swapaxes(T, 1, 2)
        GT = Gl @ T
        H = Tt @ GT
        H[:, np.arange(N), np.arange(N)] += bounded
        g = (Tt @ ((Gl @ t0[..., None])[..., 0] + cl)[..., None])[..., 0]
        aT = (al[:, None, :] @ T)[:, 0, :]
        K = np.zeros((live.size, N + 1, N + 1))
        K[:, :N, :N], K[:, :N, N], K[:, N, :N] = H, -aT, aT
        rhs = np.concatenate([-g, np.ones((live.size, 1))], axis=1)
        try:
            sol = np.linalg.solve(K, rhs[..., None])[..., 0]
        except np.linalg.LinAlgError:
            break
        v, lam = sol[:, :N], sol[:, N]
        z = (T @ v[..., None])[..., 0] + t0
        r = (Gl @ z[..., None])[..., 0] + cl - lam[:, None] * al
        mu = np.where(u, -r, np.where(l, r, 0.0))
        wref = z[:, ref_tap]
        upper = ffe_part * hi_c * wref[:, None] + hi_b
        lower = ffe_part * lo_c * wref[:, None] + lo_b
        tol = 1e-12 * np.maximum(1.0, np.max(np.abs(z), axis=1))[:, None]
        over = ~bounded & can_up & (upper - z < -tol)
        under = ~bounded & can_lo & (z - lower < -tol)
        mu_scale = np.maximum(1.0, np.max(np.where(bounded, np.abs(mu), 0.0), axis=1))[:, None]
        negative = bounded & (mu < -1e-12 * mu_scale)
        finite = np.all(np.isfinite(sol), axis=1)
        good = finite & (s * wref > 0) & ~over.any(axis=1) & ~under.any(axis=1) & ~negative.any(axis=1) \
            & ~(u & l).any(axis=1)
        z_out[live[good]], done[live[good]] = z[good], True
        cautious = slow[live]  # problems seen cycling free one tap at a time
        if cautious.any():
            worst = np.argmin(np.where(negative, mu / mu_scale, np.inf), axis=1)
            negative = negative & ((np.arange(N)[None, :] == worst[:, None]) | ~cautious[:, None])
        wrong = finite & ~good & ~(s * wref > 0)
        over &= ~wrong[:, None]  # limits measured on a reference tap of the wrong sign mean nothing
        under &= ~wrong[:, None]
        nu, nl = (u & ~negative) | over, (l & ~negative) | under
        if s > 0 and wrong.any():
            # the unit gain went to other taps: bind the largest free FFE tap at the limit of its sign
            zw = np.where(~bounded[wrong][:, :n] & other & (can_up[:n] | can_lo[:n]), z[wrong][:, :n], 0.0)
            t = np.argmax(np.abs(zw), axis=1)
            val = zw[np.arange(t.size), t]
            rows_w = np.flatnonzero(wrong)[val != 0]
            t, val = t[val != 0], val[val != 0]
            pos = (val > 0) & can_up[t] | ~can_lo[t]
            nu[rows_w, t], nl[rows_w, t] = pos, ~pos
        elif wrong.any():
            # the reference tap took the other sign: bind one more free tap at its gain-adding limit
            hw = h0[live[wrong]] * s
            free_gain = np.where(~bounded[wrong][:, :n] & other, np.maximum(hw * hi_c[:n], hw * lo_c[:n]), -np.inf)
            t = np.argmax(free_gain, axis=1)
            has = np.isfinite(free_gain[np.arange(t.size), t]) & (free_gain[np.arange(t.size), t] > 0)
            rows_w = np.flatnonzero(wrong)[has]
            t = t[has]
            hw = h0[live[rows_w], t] * s
            to_hi = hw * hi_c[t] >= hw * lo_c[t]
            nu[rows_w, t], nl[rows_w, t] = to_hi, ~to_hi
        moving = finite & ~good & ((s * wref > 0) | wrong) & (np.any(nu != u, axis=1) | np.any(nl != l, axis=1))
        up[live], lo[live] = nu, nl
        if step >= 2:  # remember each problem's sets from the third step on; a repeat means a cycle
            for j in np.flatnonzero(moving):
                key = nu[j].tobytes() + nl[j].tobytes()
                if key in seen[live[j]]:
                    slow[live[j]] = True
                seen[live[j]].add(key)
        live = live[moving]
        if live.size == 0:
            break
    return z_out, done


def _constrained_mmse_many(R, h0, Hb, w_max, w_min, b_max, b_min, ref_tap, w_free=None, b_free=None):
    """:func:`_constrained_mmse` for a batch (R (k, n, n), h0 (k, n), Hb (k, nb, n)).

    Both signs of the reference tap are solved for the whole batch by :func:`_pdas_batch`; the
    negative sign only where it is feasible and its lower bound does not rule it out (as in
    :func:`_constrained_mmse`). A problem the batch does not settle is solved alone. The optimum is
    unique, so the taps equal :func:`_constrained_mmse`'s to rounding. ``w_free`` / ``b_free``, the
    unit-gain taps without limits, give the positive sign its first set of taps at a limit."""
    k, n = h0.shape
    nb = Hb.shape[1]
    w, b = np.full((k, n), np.nan), np.full((k, nb), np.nan)
    if ref_tap is None:
        for i in range(k):
            w[i], b[i] = _constrained_mmse(R[i], h0[i], Hb[i], w_max, w_min, b_max, b_min, ref_tap)
        return w, b
    N = n + nb
    G = np.zeros((k, N, N))
    G[:, :n, :n] = 2.0 * R
    G[:, :n, n:] = -2.0 * np.swapaxes(Hb, 1, 2)
    G[:, n:, :n] = -2.0 * Hb
    G[:, n:, n:] = 2.0 * np.eye(nb)
    c = np.zeros((k, N))
    c[:, :n] = -2.0 * h0
    up0 = lo0 = None
    if w_free is not None:
        ref = w_free[:, ref_tap:ref_tap + 1]
        hi = np.asarray(w_max, float)[:n] * ref
        lo = np.asarray(w_min, float)[:n] * ref
        other = np.arange(n) != ref_tap
        with np.errstate(invalid="ignore"):
            up0 = np.concatenate([(w_free > hi) & other, b_free > np.asarray(b_max, float)[:nb]], axis=1)
            lo0 = np.concatenate([(w_free < lo) & other, b_free < np.asarray(b_min, float)[:nb]], axis=1)
        up0[ref[:, 0] <= 0] = False  # no use as a start for the positive sign
        lo0[ref[:, 0] <= 0] = False
    z, done = _pdas_batch(G, c, h0, nb, w_max, w_min, b_max, b_min, ref_tap, 1.0, up0, lo0)
    if up0 is not None and not done.all():  # those again from no tap at a limit
        idx = np.flatnonzero(~done)
        z2, d2 = _pdas_batch(G[idx], c[idx], h0[idx], nb, w_max, w_min, b_max, b_min, ref_tap, 1.0)
        z[idx[d2]], done[idx[d2]] = z2[d2], True
    cost = np.full(k, np.inf)
    cost[done] = 0.5 * np.einsum("ki,kij,kj->k", z[done], G[done], z[done]) + np.einsum("ki,ki->k", c[done], z[done])
    alone = ~done
    # the negative sign where it is feasible and its bound does not rule it out
    need = done & _negative_reference_feasible_many(h0, w_max, w_min, ref_tap)
    if need.any():
        idx = np.flatnonzero(need)
        bound = _negative_branch_bound_many(G[idx], c[idx], h0[idx], nb, ref_tap, w_max, w_min)
        idx = idx[~(bound > cost[idx] + 1e-12 * np.abs(cost[idx]))]
    else:
        idx = np.zeros(0, dtype=int)
    if idx.size:
        up0, lo0 = _negative_start_sets(h0[idx], nb, w_max, w_min, ref_tap)
        zn, okn = _pdas_batch(G[idx], c[idx], h0[idx], nb, w_max, w_min, b_max, b_min, ref_tap, -1.0, up0, lo0)
        for j, i in enumerate(idx):
            if not okn[j]:  # the negative sign alone, from its own start
                zj = _constrained_mmse_signed(G[i], c[i], h0[i], nb, w_max, w_min, b_max, b_min, ref_tap, -1.0)
                if zj is None:
                    continue
                zn[j] = zj
            cn = 0.5 * zn[j] @ G[i] @ zn[j] + c[i] @ zn[j]
            if cn < cost[i]:
                z[i], cost[i] = zn[j], cn
    w, b = z[:, :n].copy(), z[:, n:].copy()
    for i in np.flatnonzero(alone):
        w[i], b[i] = _constrained_mmse(R[i], h0[i], Hb[i], w_max, w_min, b_max, b_min, ref_tap)
    return w, b


def _negative_start_sets(h0, nb, w_max, w_min, ref_tap):
    """Bounded taps of :func:`_feasible_start`'s negative-sign start, for each problem."""
    k, n = h0.shape
    up, lo = np.zeros((k, n + nb), dtype=bool), np.zeros((k, n + nb), dtype=bool)
    hi, low = np.where(np.isfinite(w_max), w_max, 0.0)[:n], np.where(np.isfinite(w_min), w_min, 0.0)[:n]
    for i in range(k):
        pick_hi = h0[i] * hi >= h0[i] * low
        add = h0[i] * np.where(pick_hi, hi, low)
        add[ref_tap] = 0.0
        gain = -h0[i, ref_tap]
        for t in np.argsort(-add, kind="stable"):
            if gain > 0 or add[t] <= 0:
                break
            (up if pick_hi[t] else lo)[i, t] = True
            gain += add[t]
    return up, lo


def _negative_reference_feasible_many(h0, w_max, w_min, ref_tap):
    """:func:`_negative_reference_feasible` for each row of ``h0``."""
    n = h0.shape[1]
    others = np.arange(n) != ref_tap
    hi, lo = np.asarray(w_max, float)[:n][others], np.asarray(w_min, float)[:n][others]
    h = h0[:, others]
    if np.any(np.isnan(hi)) or np.any(np.isnan(lo)):
        return np.ones(h0.shape[0], dtype=bool)
    unlimited = np.any((np.isinf(hi) | np.isinf(lo)) & (h != 0), axis=1)
    with np.errstate(invalid="ignore"):
        best_gain = -h0[:, ref_tap] + np.sum(np.maximum(h * hi, h * lo), axis=1)
    return unlimited | (best_gain > -1e-12 * np.maximum(np.max(np.abs(h0), axis=1), 1e-300))


def _negative_branch_bound_many(G, c, h0, nb, ref_tap, w_max, w_min):
    """:func:`_negative_branch_bound` for a batch (-inf where a system is singular)."""
    k, n = h0.shape
    R, Hb = G[:, :n, :n] / 2, -G[:, n:, :n] / 2
    Q = R - np.swapaxes(Hb, 1, 2) @ Hb
    others = np.arange(n) != ref_tap
    hi, lo, h = np.asarray(w_max, float)[:n][others], np.asarray(w_min, float)[:n][others], h0[:, others]
    with np.errstate(invalid="ignore", over="ignore"):
        g = -h0[:, ref_tap] + np.sum(np.where(h != 0, np.maximum(h * hi, h * lo), 0.0), axis=1)
    a = np.zeros((k, 2, n))
    a[:, 0], a[:, 1, ref_tap] = h0, 1.0
    try:
        Si = np.linalg.inv(a @ np.linalg.solve(Q, np.swapaxes(a, 1, 2)))
    except np.linalg.LinAlgError:
        return np.array([_negative_branch_bound(G[i], c[i], h0[i], nb, ref_tap, w_max, w_min) for i in range(k)])
    with np.errstate(divide="ignore", invalid="ignore"):
        t_star = np.where(Si[:, 1, 1] > 0, Si[:, 0, 1] / Si[:, 1, 1], 0.0)
        t0 = np.where(np.isfinite(g) & (g > 0), 1.0 / g, 0.0)
    t = np.maximum(np.maximum(t0, t_star), 0.0)
    bound = Si[:, 0, 0] - 2 * t * Si[:, 0, 1] + t * t * Si[:, 1, 1] - 2.0
    return np.where(np.isfinite(bound), bound, -np.inf)


def _negative_reference_feasible(h0, w_max, w_min, ref_tap):
    """Whether unit gain is reachable with ``w[ref_tap] = -1`` and the other taps within their limits
    relative to it (the limits scale with |w[ref_tap]|, so this decides the whole negative branch)."""
    others = np.arange(h0.size) != ref_tap
    hi, lo = np.asarray(w_max, float)[others], np.asarray(w_min, float)[others]
    h = h0[others]
    if np.any(np.isnan(hi)) or np.any(np.isnan(lo)) or np.any(np.isinf(hi) & (h != 0)) \
            or np.any(np.isinf(lo) & (h != 0)):
        return True  # an unlimited tap
    best_gain = -h0[ref_tap] + np.sum(np.maximum(h * hi, h * lo))
    return bool(best_gain > -1e-12 * max(np.max(np.abs(h0)), 1e-300))


def _negative_branch_bound(G, c, h0, nb, ref_tap, w_max, w_min):
    """A lower bound on the cost with ``w[ref_tap] = -t <= 0`` and the other taps within their limits.

    Unit gain needs ``t >= 1/g`` (``g``: the most gain the other taps can add per unit of ``t``,
    see :func:`_negative_reference_feasible`). Dropping the tap limits otherwise and the DFE limits,
    the cost is at least ``q(t) - 2`` with ``q(t) = min w'Qw`` over ``h0.w = 1, w[ref_tap] = -t``
    (``Q = R - Hb'Hb``), a convex quadratic in ``t`` minimized at the unlimited optimum's ``-w[ref]``.
    -inf when a system is singular."""
    n = h0.size
    R, Hb = G[:n, :n] / 2, -G[n:, :n] / 2
    Q = R - Hb.T @ Hb
    others = np.arange(n) != ref_tap
    hi, lo, h = np.asarray(w_max, float)[others], np.asarray(w_min, float)[others], h0[others]
    with np.errstate(invalid="ignore", over="ignore"):
        g = -h0[ref_tap] + np.sum(np.where(h != 0, np.maximum(h * hi, h * lo), 0.0))
    a = np.zeros((2, n))
    a[0], a[1, ref_tap] = h0, 1.0
    try:
        Si = np.linalg.inv(a @ np.linalg.solve(Q, a.T))
    except np.linalg.LinAlgError:
        return -np.inf
    # q(t) = [1, -t] Si [1, -t]'; its minimizer over t is t* = Si[0, 1] / Si[1, 1]
    t_star = Si[0, 1] / Si[1, 1] if Si[1, 1] > 0 else 0.0
    t0 = 1.0 / g if np.isfinite(g) and g > 0 else 0.0
    t = max(t0, t_star, 0.0)
    v = np.array([1.0, -t])
    bound = v @ Si @ v - 2.0
    return bound if np.isfinite(bound) else -np.inf


def _active_set_guess(G, c, a_eq, a_in, b_in, max_steps=12):
    """The optimum by a primal-dual active-set iteration, or None (then the caller's search runs).

    Starting from the inequality rows the equality-only optimum breaks, each step solves with the
    current rows as equalities, then drops rows with a negative multiplier and adds the rows the
    solution breaks. A step whose solution is feasible with non-negative multipliers satisfies the
    KKT conditions, so it is the optimum (unique for this convex problem); the iteration is not
    guaranteed to get there, hence the fallback."""
    N = G.shape[0]

    def kkt_solve(rows):
        a = np.concatenate([a_eq, a_in[rows]])
        m = a.shape[0]
        kkt = np.zeros((N + m, N + m))
        kkt[:N, :N], kkt[:N, N:], kkt[N:, :N] = G, -a.T, a
        try:
            sol = np.linalg.solve(kkt, np.concatenate([-c, [1.0], b_in[rows]]))
        except np.linalg.LinAlgError:
            return None
        return sol if np.all(np.isfinite(sol)) else None

    if not a_in.size:
        return None
    rows = np.zeros(0, dtype=int)
    seen = set()
    for _ in range(max_steps):
        sol = kkt_solve(rows)
        if sol is None:
            return None
        z, lam = sol[:N], sol[N + 1:]
        tol = 1e-12 * max(1.0, np.max(np.abs(z)))
        broken = np.flatnonzero(a_in @ z - b_in < -tol)
        negative = lam < -1e-12 * max(1.0, np.max(np.abs(lam), initial=0.0))
        if broken.size == 0 and not negative.any():
            return z if rows.size else None  # with no row active the caller's search is as quick
        rows = np.union1d(rows[~negative], broken)
        key = rows.tobytes()
        if key in seen:
            return None  # cycling
        seen.add(key)
    return None


def _constrained_mmse_signed(G, c, h0, nb, w_max, w_min, b_max, b_min, ref_tap, s):
    """The constrained MMSE taps [w; b] with s * w[ref_tap] >= 0, or None if infeasible."""
    n = h0.size
    N = n + nb
    a_eq = np.concatenate([h0, np.zeros(nb)])[None, :]
    # inequality rows a_in z >= b_in, in this order: per FFE tap (but the reference) its upper then
    # lower limit, the reference tap's sign, per DFE tap its upper then lower limit; unset limits left out
    tap = np.repeat(np.arange(n), 2)
    sign = np.tile([-1.0, 1.0], n)
    lim = np.column_stack([np.asarray(w_max, float)[:n], np.asarray(w_min, float)[:n]]).ravel()
    keep = np.isfinite(lim) & (tap != (-1 if ref_tap is None else ref_tap))
    tap, sign, lim = tap[keep], sign[keep], lim[keep]
    ffe_rows = np.zeros((tap.size, N))
    ffe_rows[np.arange(tap.size), tap] = sign
    if ref_tap is None:
        ffe_rhs = sign * lim
    else:
        ffe_rows[np.arange(tap.size), ref_tap] = -sign * s * lim
        ffe_rhs = np.zeros(tap.size)
    ref_rows, ref_rhs = np.zeros((0, N)), np.zeros(0)
    if ref_tap is not None:
        ref_rows = np.zeros((1, N))
        ref_rows[0, ref_tap] = s
        ref_rhs = np.zeros(1)
    dtap = np.repeat(np.arange(nb), 2)
    dsign = np.tile([-1.0, 1.0], nb)
    dlim = np.column_stack([np.asarray(b_max, float)[:nb], np.asarray(b_min, float)[:nb]]).ravel()
    dkeep = np.isfinite(dlim)
    dtap, dsign, dlim = dtap[dkeep], dsign[dkeep], dlim[dkeep]
    dfe_rows = np.zeros((dtap.size, N))
    dfe_rows[np.arange(dtap.size), n + dtap] = dsign
    a_in = np.concatenate([ffe_rows, ref_rows, dfe_rows])
    b_in = np.concatenate([ffe_rhs, ref_rhs, dsign * dlim])
    rhs = b_in

    # first try the limits the unlimited optimum breaks as the active set: when the KKT conditions hold
    # there, that is the optimum (unique for this convex problem) and the active-set search is not needed
    guess = _active_set_guess(G, c, a_eq, a_in, b_in)
    if guess is not None:
        return guess
    # feasible start: the cursor tap alone, DFE taps clipped to their limits; with a negative reference
    # tap, every other tap at the limit that adds most gain; else a linear program
    k = ref_tap if ref_tap is not None else int(np.argmax(np.abs(h0)))
    z = np.zeros(N)
    if ref_tap is not None and s < 0:
        # the fewest taps at their gain-adding limit that outweigh the reference tap at -1, scaled
        hi, lo = np.where(np.isfinite(w_max), w_max, 0.0), np.where(np.isfinite(w_min), w_min, 0.0)
        pick = np.where(h0 * hi >= h0 * lo, hi, lo)
        add = h0 * pick
        add[ref_tap] = 0.0
        unit = np.zeros(n)
        unit[ref_tap] = -1.0
        gain = -h0[ref_tap]
        for i in np.argsort(-add, kind="stable"):
            if gain > 0 or add[i] <= 0:
                break
            unit[i] = pick[i]
            gain += add[i]
        if gain > 0:
            z[:n] = unit / gain
    elif h0[k] != 0:
        z[k] = 1.0 / h0[k]
    z[n:] = np.fmin(b_max, np.fmax(b_min, 0.0))
    scale = max(1.0, np.max(np.abs(z)))
    if not np.any(z[:n]) or (a_in.size and np.min(a_in @ z - b_in) < -1e-12 * scale):
        lp = linprog(np.zeros(N), A_ub=-a_in if a_in.size else None, b_ub=-b_in if a_in.size else None,
                     A_eq=a_eq, b_eq=[1.0], bounds=[(None, None)] * N, method="highs")
        if lp.status != 0:
            return None
        z = lp.x
    return _qp_active_set(G, c, a_eq, np.array([1.0]), a_in, b_in, z, 50 * (N + len(rhs)) + 50)


#: tap-limit methods of :func:`mmse_ffe_dfe`
MMSE_TAP_LIMIT_METHODS = ("sequential", "constrained")


#: values of ``limit_scale`` in :func:`mmse_ffe_dfe`
MMSE_LIMIT_SCALES = ("abs", "signed")


#: values of ``normalize`` in :func:`mmse_ffe_dfe`
MMSE_NORMALIZATIONS = ("cursor", "sum", "none")


def _limit_vector(v, m, fill):
    """Tap limits as a float vector of ``m`` entries: ``fill`` (no limit) if None, else ``v`` broadcast."""
    if v is None:
        return np.full(m, fill)
    v = np.asarray(v, dtype=float)
    return v if v.shape == (m,) else np.broadcast_to(v, (m,))


def _sequential_limits(R, h0, Hb, w, b, wx, wn, bx, bn, ref_tap, limit_scale="abs"):
    """Annex 178A's tap-limit sequence on unconstrained unit-gain taps ``(w, b)``, for a batch.

    Reading of the text (P802.3dj D3.3 178A.1.8.1, Equation (178A-36), a draft): the limits are printed as
    w(d_w + 1) w_max(j) and w(d_w + 1) w_min(j), with the cursor tap's sign, so that with a negative cursor tap the two
    conditions overlap. They are read relative to |w(d_w + 1)| (``limit_scale="abs"``); ``limit_scale="signed"`` takes the signed
    form (see :func:`mmse_ffe_dfe`).

    Every array has one leading batch axis (k). Each step runs on the whole batch at once: the
    re-solve as one stacked ``numpy.linalg.solve`` over the problems whose DFE taps were clipped,
    the rest with ``numpy.where`` masks."""
    k, n = h0.shape
    nb = Hb.shape[-2]
    w = w.copy()
    blim = np.fmin(bx, np.fmax(bn, b))  # 2. clip b
    if nb:
        at = np.flatnonzero(np.any(blim != b, axis=-1))
        if at.size:  # 3. b changed: re-solve w with b fixed at blim, h0 . w = 1 (KKT system)
            K = np.zeros((at.size, n + 1, n + 1))
            K[:, :n, :n], K[:, :n, n], K[:, n, :n] = R[at], -h0[at], h0[at]
            rhs = np.concatenate([h0[at] + (np.swapaxes(Hb[at], -1, -2) @ blim[at][..., None])[..., 0],
                                  np.ones((at.size, 1))], axis=-1)
            w[at] = np.linalg.solve(K, rhs[..., None])[:, :n, 0]
    # 4. clip w, limits relative to the cursor tap (its own entries ignored)
    if ref_tap is None:
        scale = 1.0
    else:
        scale = (w[:, ref_tap] if limit_scale == "signed" else np.abs(w[:, ref_tap]))[:, None]
    with np.errstate(invalid="ignore"):  # 0 * inf: no limit
        hi, lo = wx * scale, wn * scale  # new arrays, shape (k, n) with a reference tap
    if ref_tap is not None and 0 <= ref_tap < n:  # (a negative index names no tap: nothing is ignored)
        hi[:, ref_tap], lo[:, ref_tap] = np.inf, -np.inf
    wlim = np.fmin(hi, np.fmax(lo, w))
    changed = np.any(wlim != w, axis=-1)
    if np.any(changed):
        with np.errstate(divide="ignore", invalid="ignore"):
            wn1 = wlim / np.sum(h0 * wlim, axis=-1, keepdims=True)  # 5. unit cursor gain
        w = np.where(changed[:, None], wn1, w)
        if nb:  # 6. b = Hb w, clipped
            bnew = np.fmin(bx, np.fmax(bn, (Hb @ wn1[..., None])[..., 0]))
            blim = np.where(changed[:, None], bnew, blim)
    return w, blim


def mmse_ffe_dfe(R, h0, Hb=None, *, w_max=None, w_min=None, b_max=None, b_min=None, ref_tap=None,
                 method="sequential", limit_scale="abs", unconstrained_w=None, normalize="cursor", constraints=None,
                 symbol_corr=None):
    """MMSE FFE and DFE taps for unit gain on the cursor, optionally inside tap limits.

    Minimizes ``w'Rw + b'b - 2 w'Hb'b`` subject to ``h0 . w = 1`` (the error power of
    :func:`mmse_error`). Tap limits, when any are given, are handled by ``method``: Annex 178A's
    sequential procedure (the default) or a constrained solve. ``normalize`` scales the taps another way, and
    ``constraints`` adds general linear constraints (both below).

    Parameters
    ----------
    R : array_like
        Shape (..., n, n); leading axes batch independent problems.
    h0 : array_like
        Shape (..., n).
    Hb : array_like, optional
        Shape (..., n_dfe, n); None or zero rows means no DFE.
    w_max, w_min : array_like, optional
        FFE tap limits, shape (n,). Relative to ``|w[ref_tap]|`` when ``ref_tap`` is given (the
        reference tap's own entries are ignored), absolute otherwise. NaN or infinite entries mean
        no limit.
    b_max, b_min : array_like, optional
        Absolute DFE tap limits, shape (n_dfe,).
    ref_tap : int, optional
        Tap the FFE limits are relative to (the cursor).
    method : {"sequential", "constrained"}, default "sequential"
        How the limits are applied. ``"sequential"``: IEEE 802.3dj Annex 178A's procedure, the
        reference receiver of the standard's COM. ``"constrained"``: the limits inside the
        optimization, for design exploration (different, usually better taps; not the standard's
        COM). Ignored without limits.
    limit_scale : {"abs", "signed"}, default "abs"
        With ``"sequential"`` and ``ref_tap``: scale the relative FFE limits by ``|w[ref_tap]|``
        (default; limits relative to the cursor never invert, as the DFE limits of 802.3ck-2022 Eq.
        (93A-26)). ``"signed"`` is a verification switch (``eq-mmse-inverted-limits``):
        the limits scale with the signed ``w[ref_tap]``, so a negative cursor inverts them and the upper
        limit wins.
    unconstrained_w : array_like, optional
        The FFE taps without limits of this same system (``mmse_ffe_dfe(R, h0, Hb).w``), when the
        caller has them already: used as given instead of being solved again (``b = Hb w`` is
        computed as without them). A search that bounds its candidates with the unconstrained taps
        passes them here.
    normalize : {"cursor", "sum", "none"}, default "cursor"
        How the taps are scaled. ``"cursor"``: unit gain on the cursor, ``h0 . w = 1`` (everything above).
        ``"sum"``: the same MMSE taps scaled so the FFE taps sum to 1 (unit DC gain), the DFE taps with them, so that
        ``b`` stays the DFE in the units of ``w``'s output. ``"none"``: the plain MMSE taps for a unit target, ``w = Z``
        and ``b = Hb Z``, whose cursor gain ``h0 . w`` is below 1 (the biased estimate). All three share one direction:
        without constraints they differ by a scale only.
    constraints : LinearConstraints, optional
        Linear inequalities and equalities on the taps as returned (in the units ``normalize`` gives them), solved
        exactly as one convex quadratic program (``method`` and ``limit_scale`` are for the per-tap limits and do not
        apply). Build them with :func:`tap_range_constraints`, :func:`main_tap_constraints`,
        :func:`ratio_tap_constraints` or by hand; a column after the DFE taps is the cursor gain ``h0 . w``.
    symbol_corr : array_like, optional
        ``E[a[d+1+j] a[d]] / s2`` for each DFE tap j: how the symbols the DFE feeds back correlate with the decided one.
        None: independent symbols, as the cost above assumes. A short pattern's symbols are not independent (SSPRQ's
        lag-1 correlation is about 0.05); with it the cost gains ``2 b . symbol_corr``, and the taps are those of the
        least-squares fit on the pattern itself (exact for one DFE tap; with more, the fed-back symbols' correlation with
        each other is still taken as none). Solved by the general path below.

    Returns
    -------
    MmseTaps
        ``w`` (..., n) and ``b`` (..., n_dfe). Complex systems are allowed without limits. Taps that no constraints
        allow are NaN.

    Raises
    ------
    ValueError
        Unknown ``method``, ``limit_scale`` or ``normalize``; per-tap limits or ``unconstrained_w`` with a normalization
        other than ``"cursor"`` or with ``symbol_corr``; per-tap limits and ``constraints`` together; ``constraints``
        whose width is not ``n + n_dfe`` or ``n + n_dfe + 1``; ``symbol_corr`` not one value per DFE tap.
    TypeError
        Tap limits or constraints on a complex system.

    Notes
    -----
    Without limits the solution is ``w = Z / (h0 . Z)`` with ``Z = (R - Hb'Hb)^-1 h0`` and
    ``b = Hb w``.

    ``method="sequential"`` (default) is the procedure of IEEE 802.3dj Annex 178A (178A.1.8,
    178A.1.8.1), proposed in healey_3dj_01_2401 slide 11 (adopted with the reference-receiver
    framework, straw poll #6, 65-0-21, January 2024): (1) the unconstrained taps above; (2) clip ``b``
    to its limits; (3) if ``b`` changed, re-solve ``w`` with ``b`` fixed (the unit-gain KKT system); (4) clip ``w`` to its limits relative
    to the cursor tap; (5) if ``w`` changed, rescale it to unit cursor gain ``h0 . w = 1``;
    (6) then recompute ``b = Hb w`` and clip it. It is the default because it is what the standard
    specifies: COM computed with it is the standard's COM. It is not the constrained optimum, and
    the rescale in step 5 can leave ``w`` slightly outside its limits. A batch is processed in one
    pass: each step on all problems at once, the step-3 re-solve as one stacked
    ``numpy.linalg.solve``. The relative FFE limits scale with ``|w[ref_tap]|``.

    ``method="constrained"`` returns the taps that minimize the cost inside the limits: a small
    convex quadratic program for each sign of the reference tap; the better of the two is kept.
    Each is solved by a primal-dual active-set iteration started from the limits the unlimited
    taps break, accepted when its KKT conditions hold, else by a primal active-set method. The
    negative-sign problem is skipped when no taps within the limits reach unit gain with a negative
    reference tap, or when a lower bound on its cost (the reference tap at least ``1/g`` in
    magnitude, the other limits dropped) already exceeds the positive-sign optimum; the result is
    the same. A batch is solved together: each step of the active-set iteration, with the taps at
    a limit eliminated, is one stacked ``numpy.linalg.solve``, and the few problems that do not
    settle are solved one at a time (the taps agree to rounding, 1e-12 relative). Taps that no
    limits allow are NaN. It equals the sequential taps where no limit binds or only DFE limits
    bind (the step-3 re-solve is then the optimum). Where FFE limits bind its error is never larger:
    on solves from the reference channels, lower by 0.29 dB (median), 3.3 dB (90th percentile) and
    18 dB (maximum, a search candidate the sequential clip ruins). The figure of merit can rise with it
    (median 0.24 dB, maximum 17.4 dB on the same channels), and the chosen floating taps can move. It
    is an option for design exploration, not the standard's COM.

    ``normalize="sum"`` is the reference equalizer's scaling in the TDECQ measurement of P802.3dj D3.3 180.9.6.4: the
    taps that minimize the mean squared error between the equalizer's output, its mean removed, and the symbols scaled
    so that the feed-forward taps sum to 1. The scale is applied to the MMSE taps, so the taps keep the MMSE direction,
    the one of largest signal to noise and distortion ratio, and, with independent symbols, are the ``"cursor"`` taps
    rescaled. (A least-squares fit with the target's gain free and the sum fixed by a constraint is a different, worse
    equalizer: it trades cursor gain for less noise and lets a DFE take part of the cursor.) With ``constraints`` under
    ``"sum"``, a row ``a . z <= c`` on the unit-sum taps is the homogeneous row ``(a - c s) . v <= 0`` on the unscaled taps ``v``
    (``s`` sums the FFE taps, kept positive): the rows make a cone, the least-squares fit for a unit target is taken over it
    (the ``"none"`` cost), and its solution is rescaled. Over a cone that fit and the unit-cursor taps share their direction
    when the symbols are independent; with ``symbol_corr`` only the fit is the largest signal to noise and distortion ratio. Under
    ``"none"`` the cost is the error power for a unit target with no normalizing equality. Each is solved by a
    primal-dual active-set iteration on the KKT system, else a linear program for a feasible start and a primal
    active-set method.

    See Also
    --------
    mmse_system, mmse_error, LinearConstraints

    Examples
    --------
    >>> s = mmse_system([0.1, 1.0, 0.4], np.array([0.01, 0.0, 0.0]), 2, 1, [0, 1, 2], 1.0)
    >>> free = mmse_ffe_dfe(*s)
    >>> lim = mmse_ffe_dfe(*s, b_max=[0.2], b_min=[0.0])
    >>> round(float(free.b[0]), 4), round(float(lim.b[0]), 4)
    (0.4218, 0.2)
    >>> bool(mmse_error(*s, *lim, 1.0) >= mmse_error(*s, *free, 1.0))
    True

    With FFE limits the two methods differ; the constrained taps never have a larger error:

    >>> s = mmse_system([0.2, 0.5, 1.0, 0.6, 0.3], np.array([0.02, 0.0, 0.0, 0.0]), 3, 1, [0, 1, 2, 3], 1.0)
    >>> lims = dict(w_max=[0.1, 0.1, 1.0, 0.1], w_min=[-0.1, -0.1, 1.0, -0.1], ref_tap=2)
    >>> seq = mmse_ffe_dfe(*s, **lims)
    >>> qp = mmse_ffe_dfe(*s, **lims, method="constrained")
    >>> bool(mmse_error(*s, *qp, 1.0) <= mmse_error(*s, *seq, 1.0))
    True

    The ``"sum"`` taps are the unit-cursor taps rescaled; a constraint holds at its solution:

    >>> t = mmse_ffe_dfe(*s, normalize="sum")
    >>> round(float(t.w.sum()), 12), bool(np.allclose(t.w / (s.h0 @ t.w), mmse_ffe_dfe(*s).w))
    (1.0, True)
    >>> c = main_tap_constraints(4, 2, main_min=0.95, n_dfe=1)
    >>> bool(mmse_ffe_dfe(*s, normalize="sum", constraints=c).w[2] >= 0.95 - 1e-12)
    True
    """
    if method not in MMSE_TAP_LIMIT_METHODS:
        raise ValueError(f"method must be one of {MMSE_TAP_LIMIT_METHODS}, not {method!r}")
    if limit_scale not in MMSE_LIMIT_SCALES:
        raise ValueError(f"limit_scale must be one of {MMSE_LIMIT_SCALES}, not {limit_scale!r}")
    if normalize not in MMSE_NORMALIZATIONS:
        raise ValueError(f"normalize must be one of {MMSE_NORMALIZATIONS}, not {normalize!r}")
    if normalize != "cursor" or constraints is not None or symbol_corr is not None:
        limits = (w_max, w_min, b_max, b_min, ref_tap)
        if any(v is not None for v in limits):
            if normalize != "cursor" or symbol_corr is not None:
                raise ValueError("per-tap limits (w_max, w_min, b_max, b_min, ref_tap) are for normalize='cursor' "
                                 "without symbol_corr; give constraints instead (tap_range_constraints)")
            raise ValueError("give per-tap limits or constraints, not both (tap_range_constraints turns the limits "
                             "into constraints)")
        if unconstrained_w is not None:
            raise ValueError("unconstrained_w is for normalize='cursor' without constraints or symbol_corr")
        return _mmse_normalized(R, h0, Hb, normalize, constraints, symbol_corr)
    R, h0 = np.asarray(R), np.asarray(h0)
    if Hb is None:
        Hb = np.zeros(h0.shape[:-1] + (0, h0.shape[-1]))
    Hb = np.asarray(Hb)
    if unconstrained_w is None:
        HbH = np.swapaxes(Hb.conj(), -1, -2)
        Z = np.linalg.solve(R - HbH @ Hb, h0.conj()[..., None])[..., 0]
        w = Z / np.sum(h0 * Z, axis=-1, keepdims=True)
    else:
        w = np.asarray(unconstrained_w)
    b = (Hb @ w[..., None])[..., 0]
    if w_max is None and w_min is None and b_max is None and b_min is None:
        return MmseTaps(w, b)
    if np.iscomplexobj(R) or np.iscomplexobj(h0) or np.iscomplexobj(Hb):
        raise TypeError("tap limits are not defined for complex taps")
    n, nb = h0.shape[-1], Hb.shape[-2]
    wx, wn = _limit_vector(w_max, n, np.inf), _limit_vector(w_min, n, -np.inf)
    bx, bn = _limit_vector(b_max, nb, np.inf), _limit_vector(b_min, nb, -np.inf)
    batch = np.broadcast_shapes(R.shape[:-2], h0.shape[:-1], Hb.shape[:-2], w.shape[:-1])
    if method == "sequential":
        k = int(np.prod(batch, dtype=int))

        def flat(a, tail):
            a = np.asarray(a, float)
            if a.shape != batch + tail:
                a = np.broadcast_to(a, batch + tail)
            return a.reshape((k,) + tail)

        ws, bs = _sequential_limits(flat(R, (n, n)), flat(h0, (n,)), flat(Hb, (nb, n)), flat(w, (n,)),
                                    flat(b, (nb,)), wx, wn, bx, bn, ref_tap, limit_scale)
        return MmseTaps(ws.reshape(batch + (n,)), bs.reshape(batch + (nb,)))
    ref = np.abs(w[..., ref_tap])[..., None] if ref_tap is not None else 1.0
    hi, lo = wx * ref, wn * ref
    if ref_tap is not None:
        hi[..., ref_tap], lo[..., ref_tap] = np.inf, -np.inf
    w_out = np.fmin(hi, np.fmax(lo, w)) != w
    b_out = np.fmin(bx, np.fmax(bn, b)) != b
    bad = np.any(w_out, axis=-1) | np.any(b_out, axis=-1)
    if np.any(bad):
        w, b = w.copy(), b.copy()
        Rf, hf, Hf = (np.broadcast_to(a, bad.shape + a.shape[-k:]) for a, k in ((R, 2), (h0, 1), (Hb, 2)))
        if bad.ndim == 0:
            w, b = _constrained_mmse(Rf, hf, Hf, wx, wn, bx, bn, ref_tap)
        else:
            at = np.nonzero(bad)
            w[at], b[at] = _constrained_mmse_many(np.asarray(Rf[at], float), np.asarray(hf[at], float),
                                                  np.asarray(Hf[at], float), wx, wn, bx, bn, ref_tap,
                                                  np.asarray(w[at], float), np.asarray(b[at], float))
    return MmseTaps(w, b)


class LinearConstraints(NamedTuple):
    """Linear constraints on an equalizer's taps: ``a_ub @ z <= b_ub`` and ``a_eq @ z == b_eq``.

    ``z`` is the FFE taps, then the DFE taps, then optionally the cursor gain ``g = h0 . w`` (one more column), so that a
    limit relative to the signal's level, such as a DFE tap's, is one row (``b - 0.3 g <= 0``) in any normalization of
    :func:`mmse_ffe_dfe`. Build with :func:`linear_constraints`; combine with :func:`stack_constraints`."""

    a_ub: np.ndarray            # (m_ub, n_columns)
    b_ub: np.ndarray            # (m_ub,)
    a_eq: np.ndarray            # (m_eq, n_columns)
    b_eq: np.ndarray            # (m_eq,)


def linear_constraints(n_columns, a_ub=None, b_ub=None, a_eq=None, b_eq=None) -> LinearConstraints:
    """:class:`LinearConstraints` on ``n_columns`` columns; rows not given are none.

    Examples
    --------
    >>> c = linear_constraints(3, a_ub=[[0, 1, 0]], b_ub=[0.5])
    >>> c.a_ub.shape, c.a_eq.shape
    ((1, 3), (0, 3))
    """
    def rows(a, b, what):
        a = np.zeros((0, n_columns)) if a is None else np.atleast_2d(np.asarray(a, dtype=float))
        b = np.zeros(a.shape[0]) if b is None else np.atleast_1d(np.asarray(b, dtype=float))
        if a.shape[1] != n_columns or b.shape != (a.shape[0],):
            raise ValueError(f"{what}: a is (m, {n_columns}) and b is (m,); got {a.shape} and {b.shape}")
        return a, b

    return LinearConstraints(*rows(a_ub, b_ub, "inequalities"), *rows(a_eq, b_eq, "equalities"))


def stack_constraints(*parts) -> LinearConstraints:
    """Every row of several :class:`LinearConstraints` on the same columns.

    Examples
    --------
    >>> c = stack_constraints(linear_constraints(2, a_ub=[[1, 0]], b_ub=[1]), linear_constraints(2, a_eq=[[1, 1]], b_eq=[1]))
    >>> c.a_ub.shape[0], c.a_eq.shape[0]
    (1, 1)
    """
    widths = {p.a_ub.shape[1] for p in parts} | {p.a_eq.shape[1] for p in parts}
    if len(widths) != 1:
        raise ValueError(f"constraints on different columns: widths {sorted(widths)}")
    return LinearConstraints(np.concatenate([p.a_ub for p in parts]), np.concatenate([p.b_ub for p in parts]),
                             np.concatenate([p.a_eq for p in parts]), np.concatenate([p.b_eq for p in parts]))


def _with_gain(constraints, n, nb, h0):
    """The rows on ``[w, b]``: a cursor-gain column folded into the FFE columns through ``h0``."""
    a_ub, b_ub, a_eq, b_eq = (np.asarray(x, dtype=float) for x in constraints)
    width = a_ub.shape[1]
    if a_eq.shape[1] != width or width not in (n + nb, n + nb + 1):
        raise ValueError(f"constraints have {width} columns; the taps need {n + nb} (FFE and DFE) or {n + nb + 1} "
                         "(and the cursor gain)")
    if width == n + nb + 1:
        a_ub = a_ub[:, :-1] + np.outer(a_ub[:, -1], np.r_[h0, np.zeros(nb)])
        a_eq = a_eq[:, :-1] + np.outer(a_eq[:, -1], np.r_[h0, np.zeros(nb)])
    return a_ub, b_ub, a_eq, b_eq


def constraint_violation(constraints, w, b=(), h0=None) -> float:
    """How far taps break :class:`LinearConstraints`: the largest excess of an inequality or miss of an equality, 0 when
    every row holds.

    Parameters
    ----------
    constraints : LinearConstraints
    w, b : array_like
        FFE and DFE taps.
    h0 : array_like, optional
        Needed when the rows have a cursor-gain column.

    Examples
    --------
    >>> c = main_tap_constraints(3, 1, main_min=0.8)
    >>> constraint_violation(c, [0.1, 0.9, 0.0]), round(constraint_violation(c, [0.0, 0.7, 0.3]), 12)
    (0.0, 0.1)
    """
    w, b = np.asarray(w, dtype=float), np.asarray(b, dtype=float).ravel()
    z = np.r_[w, b]
    if constraints.a_ub.shape[1] == z.size + 1:
        if h0 is None:
            raise ValueError("the constraints have a cursor-gain column: give h0")
        z = np.r_[z, float(np.asarray(h0, dtype=float) @ w)]
    ub = constraints.a_ub @ z - constraints.b_ub if constraints.a_ub.size else np.zeros(0)
    eq = np.abs(constraints.a_eq @ z - constraints.b_eq) if constraints.a_eq.size else np.zeros(0)
    return float(max(0.0, ub.max(initial=0.0), eq.max(initial=0.0)))


def tap_range_constraints(n, n_dfe=0, *, w_max=None, w_min=None, b_max=None, b_min=None, ref_tap=None) -> LinearConstraints:
    """Per-tap ranges as :class:`LinearConstraints`: the limits of :func:`mmse_ffe_dfe` as linear rows.

    FFE limits are absolute, or relative to tap ``ref_tap``, which is then taken positive (a row keeps it so; the
    per-tap ``method="constrained"`` also tries a negative one). DFE limits are relative to the cursor gain, which is 1
    under ``normalize="cursor"``, so they read as there. NaN or infinite entries mean no limit.

    Parameters
    ----------
    n, n_dfe : int
        FFE and DFE taps.
    w_max, w_min, b_max, b_min : array_like, optional
    ref_tap : int, optional

    Returns
    -------
    LinearConstraints
        On ``n + n_dfe + 1`` columns (the last the cursor gain).

    Examples
    --------
    >>> c = tap_range_constraints(3, w_max=[0.2, 1.0, 0.1], w_min=[-0.2, 1.0, -0.1], ref_tap=1)
    >>> c.a_ub.shape
    (5, 4)
    """
    width = n + n_dfe + 1
    rows, rhs = [], []

    def limit(col, value, sign, scale_col=None):
        if value is None or not np.isfinite(value):
            return
        row = np.zeros(width)
        row[col] = sign
        if scale_col is None:
            rows.append(row)
            rhs.append(sign * value)
        else:
            row[scale_col] -= sign * value
            rows.append(row)
            rhs.append(0.0)

    wx, wn = _limit_vector(w_max, n, np.inf), _limit_vector(w_min, n, -np.inf)
    bx, bn = _limit_vector(b_max, n_dfe, np.inf), _limit_vector(b_min, n_dfe, -np.inf)
    for k in range(n):
        if k == ref_tap:
            continue
        limit(k, wx[k], 1.0, ref_tap)
        limit(k, wn[k], -1.0, ref_tap)
    if ref_tap is not None:
        row = np.zeros(width)
        row[ref_tap] = -1.0
        rows.append(row)
        rhs.append(0.0)
    for j in range(n_dfe):
        limit(n + j, bx[j], 1.0, n + n_dfe)
        limit(n + j, bn[j], -1.0, n + n_dfe)
    return linear_constraints(width, np.array(rows).reshape(-1, width), np.array(rhs))


def main_tap_constraints(n, main, *, main_min, n_dfe=0) -> LinearConstraints:
    """A main tap that is the largest in magnitude and at least ``main_min``, as linear rows.

    The form of the reference equalizer's rule in IEEE 802.3-2022 121.8.5.4 (and the clauses that use it): with the
    main tap's position fixed, it is at least ``main_min`` and every other tap lies within plus or minus it. Meant for
    unit-sum taps (``normalize="sum"``, the clause's taps summing to 1); the numbers are the caller's.

    Parameters
    ----------
    n : int
        FFE taps.
    main : int
        The main tap's index, 0-based.
    main_min : float
    n_dfe : int, default 0
        DFE taps, left free.

    Returns
    -------
    LinearConstraints
        On ``n + n_dfe`` columns.

    Examples
    --------
    >>> c = main_tap_constraints(5, 1, main_min=0.8)
    >>> c.a_ub.shape, c.b_ub.tolist()[:3]
    ((9, 5), [-0.8, 0.0, 0.0])
    """
    if not 0 <= int(main) < int(n):
        raise ValueError(f"main must be a tap index 0 to {n - 1}")
    width, main = n + n_dfe, int(main)
    rows, rhs = [], []
    row = np.zeros(width)
    row[main] = -1.0
    rows.append(row)
    rhs.append(-float(main_min))
    for k in range(n):
        if k == main:
            continue
        for sign in (1.0, -1.0):
            row = np.zeros(width)
            row[k], row[main] = sign, -1.0
            rows.append(row)
            rhs.append(0.0)
    return linear_constraints(width, np.array(rows), np.array(rhs))


def ratio_tap_constraints(n, main, ratio_limits, *, ratio_beyond=None, main_min=None, main_max=None, b1=None,
                          b1_min=None, b1_max=None, prepost_max=None) -> LinearConstraints:
    """Limits on each tap's ratio to the main tap and on one DFE tap, as linear rows, for a given main position.

    The form of the reference equalizer's rule in P802.3dj D3.3 Table 180-16: every feed-forward tap ``i`` taps away
    from the main one has a ratio to it in a range by ``i``; the main tap lies between ``main_min - b1`` and ``main_max``
    (the floor depends on the feedback tap ``b1``); the pre/post-cursor difference ``|w(1)/w(0) - b1 - w(-1)/w(0)|`` is
    at most ``prepost_max``; and ``b1``, relative to the signal's level (the cursor gain), lies in ``[b1_min, b1_max]``.
    Meant for unit-sum taps (``normalize="sum"``); the numbers are the caller's.

    The rule is linear in the taps only for a given ``b1``: the main tap's floor and the difference limit multiply
    ``b1`` with the main tap. With ``b1`` given, every row is exact and ``b1`` is held by an equality. Without it, the
    floor is relaxed to ``main_min - b1_max`` and the difference limit left out: a solve on these rows is checked
    against the rows of the ``b1`` it gives, and searched over ``b1`` when it breaks them.

    Parameters
    ----------
    n : int
        Feed-forward taps.
    main : int
        Index of the main tap, which is also the number of taps before it.
    ratio_limits : sequence of (int, float, float)
        ``(i, lo, hi)``: the ratio of the tap ``i`` places from the main one (negative before it) lies in ``[lo, hi]``.
        Every tap before the main one needs an entry.
    ratio_beyond : (float, float), optional
        The range of the taps after the main one past the last ``i`` listed; without it they need entries.
    main_min, main_max : float, optional
    b1 : float, optional
        The feedback tap, held. None: free in its range.
    b1_min, b1_max : float, optional
    prepost_max : float, optional

    Returns
    -------
    LinearConstraints
        On ``n + 2`` columns: the feed-forward taps, the feedback tap, the cursor gain.

    Examples
    --------
    >>> lim = [(-1, -0.5, 0.1), (1, -0.6, 0.2)]
    >>> c = ratio_tap_constraints(3, 1, lim, main_min=0.9, b1=0.1, b1_min=0.0, b1_max=0.33, prepost_max=0.25)
    >>> constraint_violation(c, [0.0, 1.0, 0.0], [0.1], h0=[0.0, 1.0, 0.0])
    0.0
    """
    n, main = int(n), int(main)
    if not 0 <= main < n:
        raise ValueError(f"main must be a tap index 0 to {n - 1}")
    width, dfe, gain = n + 2, n, n + 1
    limits = {int(i): (float(lo), float(hi)) for i, lo, hi in ratio_limits}
    rows, rhs, eq_rows = [], [], []

    def row(entries, value=0.0, into=rows, values=rhs):
        r = np.zeros(width)
        for col, coef in entries:
            r[col] += coef
        into.append(r)
        values.append(value)

    for k in range(n):
        i = k - main
        if i == 0:
            continue
        if i in limits:
            lo, hi = limits[i]
        elif i > 0 and ratio_beyond is not None and i > max((j for j in limits if j > 0), default=0):
            lo, hi = map(float, ratio_beyond)
        else:
            raise ValueError(f"no ratio limit for the tap {i} places from the main one")
        row([(k, 1.0), (main, -hi)])                  # w_k <= hi w_main
        row([(k, -1.0), (main, lo)])                  # w_k >= lo w_main
    if main_max is not None:
        row([(main, 1.0)], float(main_max))
    if main_min is not None:
        floor = float(main_min) - (float(b1) if b1 is not None else float(b1_max or 0.0))
        row([(main, -1.0)], -floor)
    if b1_max is not None:
        row([(dfe, 1.0), (gain, -float(b1_max))])
    if b1_min is not None:
        row([(dfe, -1.0), (gain, float(b1_min))])
    eq, eq_rhs = [], []
    if b1 is not None:
        row([(dfe, 1.0), (gain, -float(b1))], 0.0, eq, eq_rhs)
        if prepost_max is not None:
            diff = [(main, -float(b1))] + ([(main + 1, 1.0)] if main + 1 < n else []) + ([(main - 1, -1.0)] if main else [])
            row(diff + [(main, -float(prepost_max))])
            row([(c, -v) for c, v in diff] + [(main, -float(prepost_max))])
    return linear_constraints(width, np.array(rows).reshape(-1, width), np.array(rhs),
                              np.array(eq).reshape(-1, width), np.array(eq_rhs))


@dataclass(frozen=True)
class MainTapRule:
    """A feed-forward reference equalizer whose main tap is the largest, at a permitted position, at least ``main_min``:
    the form of IEEE 802.3-2022 121.8.5.4. Taps sum to 1; no feedback tap.

    Examples
    --------
    >>> r = MainTapRule(n_taps=5, main_positions=(0, 1, 2), main_min=0.8)
    >>> r.constraints(1).a_ub.shape
    (9, 5)
    """

    n_taps: int
    main_positions: tuple
    main_min: float
    n_dfe: int = 0

    def constraints(self, main, b1=None) -> LinearConstraints:
        """The rows for the main tap at ``main``."""
        return main_tap_constraints(self.n_taps, main, main_min=self.main_min)


@dataclass(frozen=True)
class RatioTapRule:
    """A feed-forward and one-feedback-tap reference equalizer with ratio limits to the main tap: the form of P802.3dj
    D3.3 Table 180-16 (:func:`ratio_tap_constraints`). Feed-forward taps sum to 1.

    Attributes
    ----------
    n_taps : int
    main_positions : tuple of int
        Permitted indices of the main tap (the number of taps before it).
    ratio_limits : tuple of (int, float, float)
    ratio_beyond : (float, float) or None
    main_min, main_max, prepost_max, b1_min, b1_max : float
    """

    n_taps: int
    main_positions: tuple
    ratio_limits: tuple
    ratio_beyond: tuple | None
    main_min: float
    main_max: float
    prepost_max: float
    b1_min: float
    b1_max: float
    n_dfe: int = 1

    def constraints(self, main, b1=None) -> LinearConstraints:
        """The rows for the main tap at ``main``, the feedback tap held at ``b1`` or free in its range."""
        return ratio_tap_constraints(self.n_taps, main, self.ratio_limits, ratio_beyond=self.ratio_beyond,
                                     main_min=self.main_min, main_max=self.main_max, b1=b1, b1_min=self.b1_min,
                                     b1_max=self.b1_max, prepost_max=self.prepost_max)


def _kkt_active_set(G, c, a_eq, b_eq, a_in, b_in, max_steps=20):
    """Minimize z'Gz/2 + c'z with a_eq z = b_eq, a_in z >= b_in by a primal-dual active-set iteration; None if it does
    not settle (cycling, singular steps, too many steps). A step that is feasible with non-negative multipliers meets the
    KKT conditions of this convex problem, so it is the optimum."""
    N = G.shape[0]
    n_eq = a_eq.shape[0]

    def kkt_solve(rows):
        a = np.concatenate([a_eq, a_in[rows]])
        m = a.shape[0]
        kkt = np.zeros((N + m, N + m))
        kkt[:N, :N], kkt[:N, N:], kkt[N:, :N] = G, -a.T, a
        try:
            sol = np.linalg.solve(kkt, np.concatenate([-c, b_eq, b_in[rows]]))
        except np.linalg.LinAlgError:
            return None
        return sol if np.all(np.isfinite(sol)) else None

    rows = np.zeros(0, dtype=int)
    seen = set()
    for _ in range(max_steps):
        sol = kkt_solve(rows)
        if sol is None:
            return None
        z, lam = sol[:N], sol[N + n_eq:]
        tol = 1e-12 * max(1.0, np.max(np.abs(z)))
        broken = np.flatnonzero(a_in @ z - b_in < -tol) if a_in.size else np.zeros(0, dtype=int)
        negative = lam < -1e-12 * max(1.0, np.max(np.abs(lam), initial=0.0))
        if broken.size == 0 and not negative.any():
            return z
        rows = np.union1d(rows[~negative], broken)
        key = rows.tobytes()
        if key in seen:
            return None
        seen.add(key)
    return None


def _qp_linear(G, c, a_eq, b_eq, a_ub, b_ub):
    """min z'Gz/2 + c'z with a_eq z = b_eq and a_ub z <= b_ub; None if no z meets the constraints."""
    N = G.shape[0]
    a_in, b_in = -a_ub, -b_ub
    z = _kkt_active_set(G, c, a_eq, b_eq, a_in, b_in)
    if z is not None:
        return z
    lp = linprog(np.zeros(N), A_ub=a_ub if a_ub.size else None, b_ub=b_ub if a_ub.size else None,
                 A_eq=a_eq if a_eq.size else None, b_eq=b_eq if a_eq.size else None, bounds=[(None, None)] * N,
                 method="highs")
    if lp.status != 0:
        return None
    return _qp_active_set(G, c, a_eq, b_eq, a_in, b_in, lp.x, 50 * (N + b_in.size + b_eq.size) + 50)


def _mmse_normalized(R, h0, Hb, normalize, constraints, symbol_corr=None):
    """:func:`mmse_ffe_dfe` with a normalization other than the cursor's, general linear constraints or correlated
    symbols."""
    R, h0 = np.asarray(R), np.asarray(h0)
    if Hb is None:
        Hb = np.zeros(h0.shape[:-1] + (0, h0.shape[-1]))
    Hb = np.asarray(Hb)
    n, nb = h0.shape[-1], Hb.shape[-2]
    if symbol_corr is not None and np.shape(symbol_corr)[-1:] != (nb,):
        raise ValueError(f"symbol_corr has one value per DFE tap ({nb}), not shape {np.shape(symbol_corr)}")
    if constraints is None and symbol_corr is None:
        HbH = np.swapaxes(Hb.conj(), -1, -2)
        Z = np.linalg.solve(R - HbH @ Hb, h0.conj()[..., None])[..., 0]
        scale = {"cursor": np.sum(h0 * Z, axis=-1, keepdims=True), "sum": np.sum(Z, axis=-1, keepdims=True),
                 "none": 1.0}[normalize]
        w = Z / scale
        return MmseTaps(w, (Hb @ w[..., None])[..., 0])
    if np.iscomplexobj(R) or np.iscomplexobj(h0) or np.iscomplexobj(Hb) or np.iscomplexobj(symbol_corr):
        raise TypeError("constraints and symbol_corr are not defined for complex taps")
    batch = np.broadcast_shapes(R.shape[:-2], h0.shape[:-1], Hb.shape[:-2],
                                () if symbol_corr is None else np.shape(symbol_corr)[:-1])
    Rb, hb, Hbb = (np.broadcast_to(a, batch + a.shape[-k:]) for a, k in ((R, 2), (h0, 1), (Hb, 2)))
    rho = np.broadcast_to(np.zeros(nb) if symbol_corr is None else np.asarray(symbol_corr, float), batch + (nb,))
    cons = constraints if constraints is not None else linear_constraints(n + nb)
    w_out, b_out = np.empty(batch + (n,)), np.empty(batch + (nb,))
    for idx in np.ndindex(*batch):
        w_out[idx], b_out[idx] = _mmse_constrained_one(np.asarray(Rb[idx], float), np.asarray(hb[idx], float),
                                                       np.asarray(Hbb[idx], float), normalize, cons, rho[idx])
    return MmseTaps(w_out, b_out)


def _mmse_constrained_one(R, h0, Hb, normalize, constraints, rho):
    n, nb = h0.size, Hb.shape[0]
    G = 2.0 * np.block([[R, -Hb.T], [-Hb, np.eye(nb)]])
    c = np.concatenate([-2.0 * h0, 2.0 * rho])  # the error power for a unit target; rho: the fed-back symbols' correlation
    a_ub, b_ub, a_eq, b_eq = _with_gain(constraints, n, nb, h0)
    s = np.r_[np.ones(n), np.zeros(nb)]
    if normalize == "sum":  # rows on z = v / (s . v) as homogeneous rows on v, with s . v kept positive: a cone
        a_ub = np.concatenate([a_ub - np.outer(b_ub, s), -s[None, :]])
        b_ub = np.zeros(a_ub.shape[0])
        a_eq = a_eq - np.outer(b_eq, s)
        b_eq = np.zeros(a_eq.shape[0])
    if normalize == "cursor":
        a_eq = np.concatenate([np.r_[h0, np.zeros(nb)][None, :], a_eq])
        b_eq = np.r_[1.0, b_eq]
    z = _qp_linear(G, c, a_eq, b_eq, a_ub, b_ub)
    if z is not None and normalize == "sum":
        total = float(s @ z)
        z = z / total if total > 1e-12 * max(1.0, float(np.max(np.abs(z)))) else None
    if z is None:
        return np.full(n, np.nan), np.full(nb, np.nan)
    return z[:n], z[n:]


def mmse_held_taps(R, h0, Hb=None, *, w_held=None, b_held=None):
    """MMSE FFE and DFE taps for unit gain on the cursor, with some taps held at given values.

    The cost and the constraint of :func:`mmse_ffe_dfe`, with the held taps as constants of the problem: one linear
    solve on the taps that are left. No limits and no iteration, so an anchored tap needs no constrained solver.

    With the free DFE taps b_f = Hb_f w, the cost is w'Gw - 2 w'g plus a constant, where G = R - Hb_f'Hb_f and
    g = Hb_x'b_x, x marking what is held. On the free FFE taps, with z = G_ff^-1 h0_f and
    u = G_ff^-1 (g_f - G_fx w_x), the taps are u + lambda z, and lambda puts ``h0 . w`` on 1.

    Parameters
    ----------
    R, h0, Hb
        As :func:`mmse_ffe_dfe`, real and one problem: shapes (n, n), (n,), (n_dfe, n).
    w_held : mapping of int to float, optional
        ``{tap: value}`` of the FFE, in the units of ``w``.
    b_held : mapping of int to float, optional
        ``{tap: value}`` of the DFE.

    Returns
    -------
    MmseTaps
        ``w`` and ``b``, the held taps exactly as given. When every FFE tap is held, ``w`` is what was given and the
        unit gain is whatever that gives. NaN taps: no free FFE tap sees the cursor, so no taps reach unit gain.

    Notes
    -----
    New for the adaptation loop. With nothing held it is :func:`mmse_ffe_dfe`; with held taps it agrees with ``method="constrained"`` at limits ``lo == hi`` on
    them, to rounding, when no other limit binds.

    See Also
    --------
    mmse_ffe_dfe, mmse_system

    Examples
    --------
    >>> s = mmse_system([0.2, 1.0, 0.4], np.array([0.01, 0.0, 0.0]), 2, 1, [0, 1, 2], 1.0)
    >>> t = mmse_held_taps(*s, w_held={0: -0.05})
    >>> float(t.w[0]), round(float(s.h0 @ t.w), 12)
    (-0.05, 1.0)
    """
    R, h0 = np.asarray(R, dtype=float), np.asarray(h0, dtype=float)
    Hb = np.zeros((0, h0.size)) if Hb is None else np.asarray(Hb, dtype=float)
    w, b = np.zeros(h0.size), np.zeros(Hb.shape[0])
    wh, bh = dict(w_held or {}), dict(b_held or {})
    wx, bx = np.array(sorted(wh), dtype=int), np.array(sorted(bh), dtype=int)
    w[wx], b[bx] = [wh[i] for i in wx.tolist()], [bh[i] for i in bx.tolist()]
    wf, bf = np.setdiff1d(np.arange(w.size), wx), np.setdiff1d(np.arange(b.size), bx)
    G = R - Hb[bf].T @ Hb[bf]
    g = Hb[bx].T @ b[bx] - G[:, wx] @ w[wx]
    if wf.size:
        u, z = np.linalg.solve(G[np.ix_(wf, wf)], np.c_[g[wf], h0[wf]]).T
        seen = float(h0[wf] @ z)
        if seen == 0.0:
            return MmseTaps(np.full(w.size, np.nan), np.full(b.size, np.nan))
        w[wf] = u + (1.0 - float(h0[wx] @ w[wx]) - float(h0[wf] @ u)) / seen * z
    b[bf] = Hb[bf] @ w
    return MmseTaps(w, b)


def mmse_error(R, h0, Hb, w, b, symbol_power):
    """RMS slicer error of taps ``(w, b)`` for the cost :func:`mmse_ffe_dfe` minimizes.

    Parameters
    ----------
    R, h0, Hb : array_like
        From :func:`mmse_system`; batch axes broadcast.
    w, b : array_like
        FFE taps (..., n) and DFE taps (..., n_dfe).
    symbol_power : float

    Returns
    -------
    numpy.ndarray or float
        ``sqrt(s2 (w'Rw + 1 + b'b - 2 w'h0 - 2 w'Hb'b))`` in the units of ``h``; NaN if the bracket
        is negative (it is not for a consistent system).

    Examples
    --------
    >>> s = mmse_system([0.0, 1.0, 0.0], np.array([0.01, 0.0, 0.0]), 1, 0, [0, 1, 2], 1.0)
    >>> round(float(mmse_error(*s, *mmse_ffe_dfe(*s), 1.0)), 6)
    0.1
    """
    R, h0, Hb = np.asarray(R), np.asarray(h0), np.asarray(Hb)
    w, b = np.asarray(w), np.asarray(b)
    wh = w.conj()
    wRw = np.einsum("...i,...ij,...j->...", wh, R, w)
    cross = np.einsum("...i,...ji,...j->...", wh, Hb.conj(), b)
    e2 = wRw + 1 + np.sum(b.conj() * b, axis=-1) - 2 * np.sum(wh * h0.conj(), axis=-1) - 2 * cross
    with np.errstate(invalid="ignore"):
        return np.sqrt(symbol_power * np.real(e2))


def snr_db(amplitude, sigma):
    """Signal-to-noise ratio ``20 log10(amplitude / sigma)`` in dB.

    Examples
    --------
    >>> float(snr_db(1.0, 0.1))
    20.0
    """
    return 20 * np.log10(amplitude / sigma)


def place_taps(w, taps, n_total):
    """Spread solved taps onto their positions in a zero tap line of length ``n_total`` (or more).

    Examples
    --------
    >>> place_taps([1.0, 0.2], [0, 3], 5).tolist()
    [1.0, 0.0, 0.0, 0.2, 0.0]
    """
    w = np.asarray(w)
    taps = np.asarray(taps, dtype=int)
    c = np.zeros(max(n_total, int(np.max(taps)) + 1), dtype=w.dtype)
    c[taps] = w
    return c


# ------------------------------------------------------------------ floating taps

def greedy_bank_search(score: Callable[[np.ndarray], np.ndarray], n_starts, bank_size, n_banks):
    """Place non-overlapping banks of taps one at a time, each where a score is highest.

    Parameters
    ----------
    score : callable
        Takes a 2-D int array, one candidate per row (sorted positions of all banks so far plus a
        trial bank), and returns one score per row. NaN never wins; ties go to the first start.
    n_starts : int
        Bank starts 0 .. n_starts-1 are candidates.
    bank_size, n_banks : int

    Returns
    -------
    numpy.ndarray
        Chosen positions, sorted.

    Notes
    -----
    After each pick, every start whose bank would overlap it is removed. The score is evaluated for
    all candidates of a step in one call, so a batched MMSE can serve it.

    Examples
    --------
    >>> greedy_bank_search(lambda c: -np.abs(c - 4).sum(axis=1), 8, 2, 2).tolist()
    [3, 4, 5, 6]
    """
    valid = np.arange(max(int(n_starts), 0))
    chosen = np.zeros(0, dtype=int)
    ramp = np.arange(bank_size)
    for _ in range(n_banks):
        if valid.size == 0:
            break
        cands = np.sort(np.concatenate([np.tile(chosen, (valid.size, 1)), valid[:, None] + ramp], axis=1),
                        axis=1)
        s = np.asarray(score(cands), dtype=float)
        best = int(np.argmax(np.where(np.isnan(s), -np.inf, s)))
        start = int(valid[best])
        chosen = np.concatenate([chosen, start + ramp])
        valid = valid[np.abs(valid - start) >= bank_size]
    return np.sort(chosen)


def bank_placements(n_starts, bank_size, n_banks):
    """Every placement of ``n_banks`` non-overlapping banks of ``bank_size`` contiguous taps on starts 0 .. ``n_starts``-1.

    The placements a joint search of floating tap groups weighs (IEEE P802.3dj D3.3 178A.1.8.1, a draft: the indices of a group
    contiguous, no group overlapping another), each as its sorted tap positions, in lexicographic order of the starts.

    Parameters
    ----------
    n_starts, bank_size, n_banks : int

    Returns
    -------
    numpy.ndarray
        Shape (n_placements, n_banks * bank_size), int.

    Examples
    --------
    >>> bank_placements(5, 2, 2).tolist()
    [[0, 1, 2, 3], [0, 1, 3, 4], [0, 1, 4, 5], [1, 2, 3, 4], [1, 2, 4, 5], [2, 3, 4, 5]]
    >>> bank_placements(2, 2, 2).shape
    (0, 4)
    """
    n_starts, bank_size, n_banks = int(n_starts), int(bank_size), int(n_banks)
    ramp = np.arange(bank_size)
    rows = []

    def walk(first, chosen):
        if len(chosen) == n_banks:
            rows.append(chosen)
            return
        for s in range(first, n_starts):
            walk(s + bank_size, chosen + [s])

    if n_banks > 0 and bank_size > 0:
        walk(0, [])
    if not rows:
        return np.zeros((0, max(n_banks, 0) * max(bank_size, 0)), dtype=int)
    starts = np.array(rows, dtype=int)
    return (starts[:, :, None] + ramp).reshape(starts.shape[0], -1)


def _mask(a, i):
    """a[i] = -inf, growing a past its end."""
    i = np.asarray(i, dtype=int)
    if i.size and i.max() >= a.size:
        a = np.concatenate([a, np.zeros(i.max() + 1 - a.size)])
    a[i] = -np.inf
    return a


def _below(first, size):
    """Bank starts that would overlap a bank starting at ``first`` from below."""
    return np.arange(max(first - size + 1, 0), first)


def find_banks(x, first, stop, bank_size, n_banks, cursor, limit):
    """Positions of floating-tap banks by the ISI energy each removes beyond a tap limit.

    Parameters
    ----------
    x : array_like
        ISI (or taps) to cover, shape (n,).
    first, stop : int
        Half-open search range in ``x``.
    bank_size, n_banks : int
    cursor : float
        Cursor value; a tap can cancel at most ``limit * cursor`` (no limit if ``cursor`` < 0).
    limit : float
        Tap magnitude limit relative to the cursor.

    Returns
    -------
    numpy.ndarray
        ``n_banks * bank_size`` positions in ``x``, in selection order.

    Notes
    -----
    Banks are preferred contiguous: if the window just below a candidate scores higher than the
    windows overlapping it from below, it becomes the next bank. This is the search behind
    ``placement="contiguous"`` of :func:`floating_dfe`; Annex 93A of 802.3-2022 does not prescribe one.

    Examples
    --------
    >>> isi = np.array([0.0, 0.0, 0.0, 0.1, 0.3, 0.2, 0.0, 0.0])
    >>> find_banks(isi, 1, 8, 2, 1, 1.0, 0.05).tolist()
    [4, 5]
    """
    if first < 0 or stop > np.size(x):
        raise IndexError("bank search range leaves the array")
    mag = np.abs(np.asarray(x).ravel()[first:stop])
    c = np.real(cursor)
    over = np.zeros(mag.shape) if c < 0 else np.maximum(0, mag - limit * c)

    def windows(a):
        if a.size < bank_size:
            return np.zeros(0)
        return np.lib.stride_tricks.sliding_window_view(a ** 2, bank_size).sum(axis=1)

    gain = windows(mag) - windows(over)  # energy the bank removes beyond the limit

    def order_of(g):
        return np.argsort(-g, kind="stable")

    idx = -np.ones(bank_size * n_banks, dtype=int)
    leading = np.arange((n_banks - 1) * bank_size + 1)
    next_bank = None
    bad = np.zeros(0, dtype=int)
    for k in range(n_banks):
        order = order_of(gain)
        slot = slice(bank_size * k, bank_size * (k + 1))
        if k == 0:
            if leading.size > order.size:
                raise IndexError("bank search range too short")
            if np.array_equal(np.sort(order[leading]), leading):
                idx = np.arange(n_banks * bank_size)
                break
        if next_bank is not None:
            bank = np.arange(next_bank, next_bank + bank_size)
            idx[slot] = bank
            next_bank = None
            gain = _mask(gain, bank)
            bad = _below(bank[0], bank_size)
            gain = _mask(gain, bad)
            continue
        bank = np.arange(order[0], order[0] + bank_size)
        if k == n_banks - 1:
            idx[slot] = bank
            break

        again, fresh, loops = True, True, 0
        while again:
            again = False
            if loops > gain.size:
                break
            bad = _below(bank[0], bank_size)
            bad = bad[~np.isin(bad, idx)]
            good = bank[0] - bank_size
            if bad.size:
                if not fresh:
                    order = order_of(gain)
                fresh = False
                check = np.concatenate([bad, bank])
                bad_pos = [int(np.flatnonzero(order == v)[0]) for v in bad]
                found, pos = False, 0
                for pos, v in enumerate(order):
                    if v == good:
                        found = True
                        break
                    if v not in check:
                        break
                if not found and min(bad_pos) < pos:
                    again = True
                    gain = _mask(gain, bank[:1])
                    bank = np.arange(order[1], order[1] + bank_size)
                if found:
                    next_bank = good
            loops += 1
        gain = _mask(gain, bank)
        idx[slot] = bank
        gain = _mask(gain, bad)
    return idx + first


# ------------------------------------------------------------------ zero forcing and DFE

def dfe_taps(cursors, reference, b_max, b_min, *, delta=0.0):
    """Zero-forcing DFE on post-cursor samples, inside tap limits.

    Parameters
    ----------
    cursors : array_like
        Post-cursor samples, shape (n_dfe,).
    reference : float
        Cursor sample the taps are relative to.
    b_max, b_min : array_like
        Tap limits relative to ``reference``: each tap, ``cancelled / reference``, within ``[b_min, b_max]``, whatever the
        reference's sign; shape (n_dfe,) or scalar.
    delta : float, default 0
        Tap resolution relative to ``|reference|`` (0: none).

    Returns
    -------
    DfeTaps
        ``taps = cancelled / reference``.

    Notes
    -----
    A tap is the post-cursor it cancels over the reference, so the limits hold that ratio: with a negative reference (an inverting
    link) the cancelled values lie within ``[reference * b_max, reference * b_min]``, and a pulse and its negation take the same taps,
    their cancelled values negated.

    Examples
    --------
    >>> d = dfe_taps([0.5, 0.05], 1.0, [0.4, 0.2], [0.0, -0.2])
    >>> d.taps.tolist(), d.cancelled.tolist()
    ([0.4, 0.05], [0.4, 0.05])
    >>> d = dfe_taps([-0.5, -0.05], -1.0, [0.4, 0.2], [0.0, -0.2])     # the negation: the same taps
    >>> d.taps.tolist(), d.cancelled.tolist()
    ([0.4, 0.05], [-0.4, -0.05])
    """
    cursors = np.asarray(cursors)
    q = quantize_taps(cursors, delta, reference)
    if np.real(reference) < 0:                  # an inverting link: cancelled / reference within [b_min, b_max]
        cancelled = clip_taps(q, reference * np.ravel(b_max), reference * np.ravel(b_min))
    else:
        a = np.abs(reference)
        cancelled = clip_taps(q, a * np.ravel(b_min), a * np.ravel(b_max))
    return DfeTaps(cancelled / reference, cancelled)


def tail_rss_limits(taps, b_max, b_min, start, rss_max):
    """Limits holding the root-sum-square of ``taps[start:]`` to ``rss_max``.

    Each tail limit is scaled in proportion to its tap; below ``rss_max`` (or for an all-zero
    tail) the limits are returned unchanged.

    Returns
    -------
    TailLimits

    Examples
    --------
    >>> t = tail_rss_limits([0.5, 0.3, 0.4], [1.0, 1.0, 1.0], [-1.0, -1.0, -1.0], 1, 0.25)
    >>> round(t.rss, 3), t.b_max.tolist()
    (0.5, [1.0, 0.15, 0.2])
    """
    tail = np.asarray(taps)[start:]
    rss = float(np.linalg.norm(tail))
    if rss == 0 or rss < rss_max:
        return TailLimits(rss, b_max, b_min)
    hi = np.array(np.atleast_1d(b_max), dtype=float).ravel()
    lo = np.array(np.atleast_1d(b_min), dtype=float).ravel()
    hi[start:] = rss_max * np.abs(tail) / rss
    lo[start:] = -hi[start:]
    return TailLimits(rss, hi, lo)


#: values of ``floating_dfe(placement=...)``: the search of :func:`find_banks`, or the greedy rule of 802.3ck 93A.1.6.1
BANK_PLACEMENTS = ("contiguous", "ck_greedy")


def ck_greedy_banks(x, first, stop, bank_size, n_banks, cursor, limit):
    """Floating-tap bank positions by the greedy rule of IEEE 802.3ck 93A.1.6.1 a)-d).

    The banks are placed one at a time, each at the start (within ``[first, stop - bank_size]``) whose
    bank has the largest sum of squared provisional coefficients, Eq. (93A-37a); the provisional
    coefficients are the samples over the cursor clipped to +-``limit`` (Eq. (93A-26) with the
    floating-tap limit). Starts whose bank would overlap a placed one are removed. Ties go to the
    earliest start.

    Reading of the text (802.3ck-2022 93A.1.6.1, Equation (93A-37a)): the equation as printed sums the squared
    coefficients at the positions N_b + 1 to N_b + N_bf for every candidate location, which cannot rank the locations; each
    start is scored here by the sum over its own N_bf positions.

    Parameters
    ----------
    x : array_like
        Post-cursor ISI to cover, shape (n,).
    first, stop : int
        Half-open search range in ``x`` (N_b to N_f in the annex's 1-based numbering).
    bank_size, n_banks : int
        N_bf and N_bg.
    cursor : float
        Cursor sample; with ``cursor`` <= 0 or not finite the coefficients are the magnitudes themselves.
    limit : float
        Floating-tap limit relative to the cursor (b_max,g).

    Returns
    -------
    numpy.ndarray
        ``n_banks * bank_size`` positions in ``x`` (fewer when the range runs out), in selection order.

    Notes
    -----
    Same signature and return as :func:`find_banks`, which ranks by the ISI energy a bank removes
    beyond the limit and prefers a bank adjacent below the previous one. The two differ once a tap
    saturates. The statistical engine uses this
    rule for profiles of Annex 93A as amended by 802.3ck.

    Examples
    --------
    >>> isi = np.array([0.2, 0.0, 0.0, 0.03, 0.08, 0.06, 0.0, 0.0, 0.5, 0.5])
    >>> ck_greedy_banks(isi, 1, 10, 2, 2, 1.0, 0.05).tolist()    # every clipped bank scores 2 x 0.05^2
    [4, 5, 8, 9]
    >>> ck_greedy_banks(isi, 1, 10, 2, 1, -1.0, 0.05).tolist()   # no limit: the largest energy
    [8, 9]
    """
    if first < 0 or stop > np.size(x):
        raise IndexError("bank search range leaves the array")
    mag = np.abs(np.asarray(x, dtype=float).ravel()[first:stop])
    c = float(np.real(cursor))
    b = np.minimum(mag / c, limit) if (c > 0 and np.isfinite(c)) else mag
    if b.size < bank_size:
        return np.zeros(0, dtype=int)
    score = np.lib.stride_tricks.sliding_window_view(b ** 2, bank_size).sum(axis=1)
    valid = np.arange(score.size)
    chosen = []
    for _ in range(int(n_banks)):
        if valid.size == 0:
            break
        start = int(valid[int(np.argmax(score[valid]))])
        chosen.extend(range(start, start + bank_size))
        valid = valid[np.abs(valid - start) >= bank_size]
    return np.asarray(chosen, dtype=int) + first


def floating_dfe(isi, n_fixed, bank_size, n_banks, n_max, limit, cursor, *, delta=0.0, placement="contiguous"):
    """Floating-tap DFE on post-cursor ISI, banks placed after ``n_fixed`` fixed taps.

    Parameters
    ----------
    isi : array_like
        Post-cursor samples, shape (n,).
    n_fixed : int
        Fixed DFE taps; banks are searched in ``[n_fixed, n_max)``.
    bank_size, n_banks, n_max : int
    limit : float
        Floating tap magnitude limit relative to the cursor.
    cursor : float
        Cursor sample. A negative one (an inverting link) places the banks its negation places, and its coefficients, each
        sample over the cursor, are that negation's.
    delta : float, default 0
        Tap resolution relative to the cursor.
    placement : {"contiguous", "ck_greedy"}, default "contiguous"
        How the banks are placed: ``"contiguous"``, the search of :func:`find_banks`, banks preferred contiguous (Annex 93A of 802.3-2022
        does not prescribe one); ``"ck_greedy"``, the greedy rule of 802.3ck 93A.1.6.1 ranked by the sum
        of squared provisional coefficients, Eq. (93A-37a) (:func:`ck_greedy_banks`). A method a
        profile selects, not a verification switch.

    Returns
    -------
    FloatingDfe

    See Also
    --------
    find_banks

    Examples
    --------
    >>> isi = np.array([0.2, 0.0, 0.0, 0.03, 0.08, 0.06, 0.0, 0.0])
    >>> f = floating_dfe(isi, 1, 2, 1, 8, 0.05, 1.0)
    >>> f.positions.tolist(), f.taps[4:6].tolist()
    ([4, 5], [0.05, 0.05])
    >>> g = floating_dfe(-isi, 1, 2, 1, 8, 0.05, -1.0)                  # the negation: the same banks and taps
    >>> g.positions.tolist(), g.taps[4:6].tolist(), bool(np.array_equal(g.residual, -f.residual))
    ([4, 5], [0.05, 0.05], True)
    """
    if placement not in BANK_PLACEMENTS:
        raise ValueError(f"placement must be one of {BANK_PLACEMENTS}, not {placement!r}")
    isi = np.array(isi, dtype=float).ravel()
    search = ck_greedy_banks if placement == "ck_greedy" else find_banks
    inverting = np.real(cursor) < 0                     # an inverting link: the banks and taps of its negation
    loc = search(isi, n_fixed, n_max, bank_size, n_banks, np.abs(cursor) if inverting else cursor, limit)
    q = quantize_taps(isi[loc], delta, cursor)
    applied = np.minimum(np.abs(q / cursor), limit) * np.sign(q)
    if inverting:                                       # each tap the sample over the cursor
        applied = -applied
    coef = np.zeros(isi.size)
    coef[loc] = applied
    isi[loc] -= cursor * applied
    lim = np.zeros(isi.size)
    lim[loc] = limit
    return FloatingDfe(np.sort(loc), coef, isi, lim)


# ------------------------------------------------------------------ floating banks as block settings

def normalize_banks(banks):
    """Floating banks as a sorted tuple of ``(start, length)`` whole numbers, checked.

    Parameters
    ----------
    banks : iterable of (int, int)
        Each bank's first tap, an index into the block's taps, and its number of taps, in any order.
        Banks may touch; they may not overlap (802.3ck 93A.1.6.1 b) takes out a location that overlaps a
        placed bank).

    Returns
    -------
    tuple of (int, int)
        Sorted by start.

    Raises
    ------
    ValueError
        Banks that are not a tuple of pairs of whole numbers, a negative start, a length below 1, or an overlap.

    Examples
    --------
    >>> normalize_banks([(40, 3), (20, 2)])
    ((20, 2), (40, 3))
    >>> normalize_banks(())
    ()
    """
    try:
        banks = list(banks)
    except TypeError:
        raise ValueError(f"floating banks are a tuple of (start, length) pairs, not {banks!r}") from None
    out = []
    for bank in banks:
        try:
            first, size = bank
            start, length = int(first), int(size)
            whole = start == first and length == size
        except (TypeError, ValueError):
            whole = False
        if not whole:
            raise ValueError(f"a floating bank is a (start, length) pair of whole numbers, not {bank!r}")
        if start < 0 or length < 1:
            raise ValueError(f"floating bank {(start, length)}: the start must not be negative and the length at least 1")
        out.append((start, length))
    out.sort()
    for (a, n), (b, m) in zip(out, out[1:]):
        if a + n > b:
            raise ValueError(f"floating banks {(a, n)} and {(b, m)} overlap")
    return tuple(out)


def tap_mask(n_taps, banks=(), n_fixed=None):
    """Which of a block's taps may be non-zero: the one definition for the Tx FFE, the Rx FFE and the DFE.

    A block holds one flat line of taps, index i being i UI of delay. The taps that may be non-zero are the
    **fixed part**, the first ``n_fixed`` taps, and the **banks**. Every other position is a gap: zero, and it
    stays zero under adaptation.

    Parameters
    ----------
    n_taps : int
        Length of the line. It must reach the last bank.
    banks : iterable of (int, int), default ()
        ``(start, length)``, as :func:`normalize_banks`. ``start`` is an index into the line, on every block.
    n_fixed : int, optional
        Length of the fixed part (N_b on a DFE, the taps around the cursor on an FFE), at most the first
        bank's start. None: it runs up to the first bank, or to the end of the line when there are no banks.

    Returns
    -------
    numpy.ndarray of bool
        Shape (n_taps,).

    Raises
    ------
    ValueError
        A bank past the end of the line or inside the fixed part, an ``n_fixed`` that is not a whole number, or
        what :func:`normalize_banks` refuses.

    Notes
    -----
    On a DFE tap j is post-cursor j + 1, so a bank at ``start`` covers post-cursors ``start + 1`` on. The first
    start 802.3ck 93A.1.6.1 a) allows is ``n_fixed``, N_b, and the last tap may reach N_f. This function holds
    positions only: choosing them is not its job, or any block's. :func:`ck_greedy_banks` and
    :func:`find_banks` are selections, used by their own callers.

    802.3ck 93A.1.6.1 has no such setting: it finds the positions per channel.

    Examples
    --------
    >>> tap_mask(8, ((5, 2),), 2).astype(int).tolist()
    [1, 1, 0, 0, 0, 1, 1, 0]
    >>> tap_mask(4, ((2, 1),)).astype(int).tolist(), bool(tap_mask(4).all())
    ([1, 1, 1, 0], True)
    """
    n_taps = int(n_taps)
    banks = normalize_banks(banks)
    end = banks[0][0] if banks else n_taps
    if banks and sum(banks[-1]) > n_taps:
        raise ValueError(f"floating bank {banks[-1]} runs past the end of the {n_taps} taps")
    if n_fixed is not None:
        if int(n_fixed) != n_fixed or not 0 <= n_fixed <= end:
            raise ValueError(f"n_fixed {n_fixed} must be a whole number from 0 to {end}: the fixed part ends before the first bank")
        end = int(n_fixed)
    mask = np.zeros(n_taps, dtype=bool)
    mask[:end] = True
    for start, length in banks:
        mask[start: start + length] = True
    return mask


def check_tap_mask(taps, mask, what="taps"):
    """``mask`` as a boolean array, once ``taps`` are shown to be zero outside it.

    Parameters
    ----------
    taps : array_like
        Shape (n_taps,) or (n_taps, n): one tap line, or one column per UI.
    mask : array_like of bool or None
        Shape (n_taps,), as :func:`tap_mask`. None: every tap may be non-zero, and None comes back.
    what : str, default "taps"
        How an error names the taps.

    Returns
    -------
    numpy.ndarray of bool or None

    Raises
    ------
    ValueError
        A mask of another length, or a non-zero tap outside it.

    Examples
    --------
    >>> check_tap_mask([1.0, 0.0, 0.5], [True, False, True]).tolist()
    [True, False, True]
    >>> check_tap_mask([1.0, 0.1, 0.5], [True, False, True], "ffe")
    Traceback (most recent call last):
    ValueError: ffe: tap 1 is non-zero, outside the fixed part and the floating banks
    """
    if mask is None:
        return None
    mask = np.asarray(mask, dtype=bool).ravel()
    taps = np.asarray(taps, dtype=float)
    if taps.shape[:1] != mask.shape:
        raise ValueError(f"{what}: {taps.shape[0] if taps.ndim else 1} taps against a mask of {mask.size}")
    outside = taps[~mask] != 0
    if np.any(outside):
        at = np.flatnonzero(~mask)[np.any(outside.reshape(outside.shape[0], -1), axis=1)]
        listed = ", ".join(map(str, at[:8].tolist())) + (" ..." if at.size > 8 else "")
        raise ValueError(f"{what}: tap {listed} {'is' if at.size == 1 else 'are'} non-zero, outside the fixed part and "
                         "the floating banks")
    return mask


def check_banks(taps, banks=(), n_fixed=None, *, what="taps"):
    """A block's bank settings, normalized and checked against its taps.

    Parameters
    ----------
    taps : array_like
        The flat line of taps.
    banks : iterable of (int, int), default ()
    n_fixed : int, optional
        As :func:`tap_mask`.
    what : str, default "taps"
        How an error names the block.

    Returns
    -------
    TapBanks
        ``banks`` sorted, and ``mask``: None with no banks and no ``n_fixed``, which is every tap and the
        plain filter of a block with no such settings, else :func:`tap_mask`.

    Raises
    ------
    ValueError
        What :func:`tap_mask` and :func:`check_tap_mask` refuse, named by ``what``.

    Examples
    --------
    >>> check_banks([0.1, 1.0, -0.2])
    TapBanks(banks=(), mask=None)
    >>> check_banks([1.0, 0.0, 0.0, -0.3], ((3, 1), (2, 1)), 1).banks
    ((2, 1), (3, 1))
    >>> check_banks([1.0, 0.1, 0.0, -0.3], ((3, 1),), 1, what="tx")
    Traceback (most recent call last):
    ValueError: tx: tap 1 is non-zero, outside the fixed part and the floating banks
    """
    taps = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    try:
        normal = normalize_banks(banks)
        if not normal and n_fixed is None:
            return TapBanks((), None)
        return TapBanks(normal, check_tap_mask(taps, tap_mask(taps.size, normal, n_fixed), what))
    except ValueError as e:
        raise ValueError(str(e) if str(e).startswith(f"{what}: ") else f"{what}: {e}") from None


def zf_ffe(h, cursor, n_pre, n_post, *, target=None, basis=None):
    """Zero-forcing FFE with ``n_pre + 1 + n_post`` taps and the cursor at tap ``n_pre``, on the hardware's own basis where given.

    Parameters
    ----------
    h : array_like
        UI-spaced pulse response; samples outside it count as zero. Not read with ``basis``.
    cursor : int
        Index of the cursor sample in ``h``. Not read with ``basis``.
    n_pre, n_post : int
    target : array_like, optional
        Equalized pulse at ``i - n_pre`` UI from the cursor, i = 0..n_pre+n_post; default
        ``h[cursor]`` at the cursor and zero elsewhere (with ``basis``, the cursor tap's own response at the decision).
    basis : FfeBasis, optional
        What each tap does at the decision (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`: a segmented driver's taps through their
        own paths, an analog delay line's): ``V[r, q] = basis.responses[r, basis.decision - n_pre + q]``, zero beyond a row, in
        place of the pulse shifted one UI per tap. None: the ideal FIR, the solve as it was, to the bit.

    Returns
    -------
    ZfFfe
        ``taps`` and the sampled pulse matrix ``V[r, q] = h[cursor + q - r]`` (on a basis, its rows).

    Examples
    --------
    >>> zf = zf_ffe(np.array([0.1, 1.0, 0.2]), 1, 1, 1)
    >>> [round(float(v), 4) + 0.0 for v in np.convolve(zf.taps, [0.1, 1.0, 0.2])[1:4]]   # + 0.0: -0.0 prints as 0.0
    [0.0, 1.0, 0.0]

    On the ideal basis written out, the same taps to rounding:

    >>> from linkelf.core.signal.dsp.basis import ideal_ffe_basis
    >>> b = zf_ffe(None, None, 1, 1, basis=ideal_ffe_basis([0.1, 1.0, 0.2], 1, 3, 1))
    >>> bool(np.allclose(b.taps, zf.taps, rtol=1e-14, atol=0))
    True
    """
    n = n_pre + 1 + n_post
    r = np.arange(n)
    if basis is not None:
        g = np.asarray(basis.responses)
        if g.ndim != 2 or g.shape[0] != n:
            raise ValueError(f"the basis has {g.shape[0] if g.ndim == 2 else 0} rows, one per tap: {n}")
        at = int(basis.decision) - n_pre + r
        ok = (at >= 0) & (at < g.shape[1])
        V = np.zeros((n, n), dtype=g.dtype)
        V[:, ok] = g[:, at[ok]]
        if target is None:
            target = np.zeros(n, dtype=g.dtype)
            target[n_pre] = V[n_pre, n_pre]
        return ZfFfe(np.linalg.solve(V.conj().T, np.conj(target)), V)
    h = np.asarray(h)
    V = _delayed(h, cursor + r[None, :] - r[:, None])
    if target is None:
        target = np.zeros(n)
        target[n_pre] = h[cursor]
    return ZfFfe(np.linalg.solve(V.conj().T, np.conj(target)), V)


def residual_isi_response(pulse_v, cursor, samples_per_ui, num_ui, n_dfe, b_max, b_min):
    """Symbol-spaced residual ISI (in the form of 178A-42, the post-cursors clipped to their limits).

    The cursor is removed; a DFE tap cancels each of the first n_dfe postcursors, its coefficient
    limited to [b_min, b_max] times the cursor (the limits are physical). The coefficient is the
    post-cursor over the cursor, so on a link whose cursor is negative (an inverting link) the limits
    hold that ratio as on any other: the cursor's sign swaps the two products, and the residual of a
    pulse's negation is its residual negated.

    Parameters
    ----------
    pulse_v : array_like
    cursor : int
        0-based sample of the main cursor.
    samples_per_ui, num_ui, n_dfe : int
    b_max, b_min : array_like
        Per-tap limits relative to the cursor, at least n_dfe values: post-cursor / cursor within
        [b_min, b_max], whatever the cursor's sign.

    Returns
    -------
    numpy.ndarray
        num_ui values.

    Examples
    --------
    >>> residual_isi_response([0.0, 1.0, 0.0, 0.6, 0.0, 0.1], 1, 2, 3, 1, [0.5], [-0.5]).tolist()
    [0.0, 0.09999999999999998, 0.1]
    >>> residual_isi_response([0.0, -1.0, 0.0, -0.6, 0.0, -0.1], 1, 2, 3, 1, [0.5], [-0.5]).tolist()
    [0.0, -0.09999999999999998, -0.1]
    """
    M = int(samples_per_ui)
    h = symbol_spaced(pulse_v, cursor % M, M, num_ui).copy()
    at = cursor // M
    if at >= h.size:
        return h
    main_v = h[at]
    h[at] = 0
    taps = h[at + 1: at + 1 + int(n_dfe)]
    upper_v, lower_v = _vector(b_max)[: taps.size] * main_v, _vector(b_min)[: taps.size] * main_v
    if np.real(main_v) < 0:                     # an inverting link: post-cursor / cursor in [b_min, b_max]
        upper_v, lower_v = lower_v, upper_v
    if upper_v.size < taps.size:
        raise IndexError("fewer tap limits than DFE taps")
    over = np.real(taps) >= np.real(upper_v)
    under = ~over & (np.real(taps) <= np.real(lower_v))
    left_over = np.zeros(taps.shape, dtype=h.dtype)
    left_over[over] = taps[over] - upper_v[over]
    left_over[under] = taps[under] - lower_v[under]
    h[at + 1: at + 1 + taps.size] = left_over
    return h


def rxffe_power_response(taps, n_precursors, f_hz, f_baud_hz):
    """|H_rxffe(f)|^2 of symbol-spaced taps, delay 0 at tap n_precursors (178A-48).

    Examples
    --------
    >>> rxffe_power_response([0.5, 0.5], 0, [0.0, 0.5], 1.0).round(12).tolist()
    [1.0, 0.0]
    """
    taps = _vector(taps)
    delay_ui = np.arange(taps.size) - n_precursors
    return np.abs(np.exp(-2j * np.pi * np.outer(np.asarray(f_hz) / f_baud_hz, delay_ui)) @ taps) ** 2


def fir_response(taps, phasors):
    """H(f) of FIR taps given the phasors exp(-j 2 pi f delay) as rows of f, columns of taps.

    Examples
    --------
    >>> fir_response([1.0, 0.0, 0.5], np.ones((2, 3))).tolist()
    [1.5, 1.5]
    """
    taps = _vector(taps)
    used = np.flatnonzero(taps)
    return np.asarray(phasors)[:, used] @ taps[used]


def dfe_limited_cursors(cursors_v, upper_v, lower_v):
    """Cursors as a DFE can cancel them: limited to [lower_v, upper_v] by real part.

    The limits are the cursor times the coefficients' limits, ordered by the cursor's sign (a negative main cursor, an inverting
    link, swaps the two products: :func:`~linkelf.engines.statistical.noise.cancelled_cursors`), so they cross only when
    given crossed; ``lower_v`` then takes priority.

    Examples
    --------
    >>> dfe_limited_cursors([1.0, 0.8, -0.3], [1.0, 0.5, 0.5], [1.0, -0.2, -0.2]).tolist()
    [1.0, 0.5, -0.2]
    """
    cursors_v, upper_v, lower_v = _vector(cursors_v), _vector(upper_v), _vector(lower_v)
    below, above = np.real(cursors_v) < np.real(lower_v), np.real(cursors_v) > np.real(upper_v)
    return np.where(below, lower_v, np.where(above, upper_v, cursors_v))


def dfe_residual(pulse_v, cursor, samples_per_ui, cancelled_v):
    """Pulse after a DFE that holds each coefficient for one UI centred on its sample.

    Parameters
    ----------
    pulse_v : array_like
    cursor : int
        0-based sample of the main cursor; ``cancelled_v[0]`` is subtracted around it.
    samples_per_ui : int
    cancelled_v : array_like
        Cancelled value of the cursor and each postcursor.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> dfe_residual([0.0, 1.0, 1.0, 0.5, 0.5, 0.0], 2, 2, [1.0, 0.5]).tolist()
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    """
    M = int(samples_per_ui)
    start = cursor - M // 2
    stop = start + M * np.size(cancelled_v)
    pulse_v = np.array(_vector(pulse_v), copy=True)
    if start < 0 or stop > pulse_v.size:
        raise IndexError("the DFE span reaches beyond the pulse")
    pulse_v[start:stop] -= np.repeat(_vector(cancelled_v), M)
    return pulse_v
