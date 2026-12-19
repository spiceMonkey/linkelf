"""Time-domain stimulus: PRBS symbols, PAM levels, Tx FFE, and the transmitted waveform.

The transmitter of the time-domain engine, as pure streaming functions. A run produces data symbols
(:func:`prbs_symbols_new`, :func:`prbs_symbols_read`), maps them to levels (:func:`symbol_levels`),
and turns the levels into a waveform on the engine grid of ``samples_per_ui`` samples per UI
(:func:`tx_waveform_new`, :func:`tx_waveform_chunk`):

1. Tx FFE in the symbol domain, ``y[k] = sum_i c[i] a[k - i]`` (:func:`linkelf.core.signal.dsp.taps.fir_stream`);
2. hold: each symbol held for one UI (:func:`hold_upsample`), so one symbol of level 1 is the
   ``samples_per_ui``-sample boxcar the statistical engine drives its impulse responses with
   (:func:`linkelf.core.operators.transforms.drive_response` with ``ones(samples_per_ui)``); with Tx jitter, the
   hold with each symbol's pulse (the standard's jitter model) or each transition moved by its own offset
   (:func:`jittered_hold_new`, :func:`jittered_hold_chunk`);
3. transition model: an FIR with unit DC gain that shapes the edges (:func:`edge_filter`): none
   (ideal hold), a linear ramp, or the Gaussian of IEEE 802.3 eq. 93A-46.

Every stateful function takes the state returned by its previous call, so a stream cut into chunks of
any size gives the same samples as one call (to rounding, 1e-12 in the tests). Latency is explicit:
the FFE delays the cursor by ``cursor`` UI and the edge filter by ``EdgeFilter.delay_samples``.

New for the time-domain engine.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import signal

from linkelf.core.signal.dsp.taps import fir_stream
from linkelf.core.signal.sources.symbols import gray_symbols, lfsr_chunk
from linkelf.core.operators.distributions import pam_levels

__all__ = ["PRBS_TAPS", "SymbolStream", "SymbolRead", "prbs_symbols_new", "prbs_symbols_read", "symbol_levels",
           "rlm_levels", "hold_upsample", "JitteredHold", "JitteredHoldChunk", "jittered_hold_new", "jittered_hold_chunk",
           "TxDdj", "TxDdjChunk", "tx_ddj_new", "tx_ddj_chunk",
           "EdgeFilter", "edge_filter", "TxWaveform", "TxWaveformChunk", "tx_waveform_new", "tx_waveform_chunk"]

_RLM_DIRECTIONS = ("inner-in", "inner-out")

PRBS_TAPS = {7: (7, 6), 9: (9, 5), 11: (11, 9), 13: (13, 12, 2, 1), 15: (15, 14), 23: (23, 18), 31: (31, 28)}
"""Feedback stages (1-based) of the usual PRBS polynomials 1 + ... + x^n (ITU-T O.150; PRBS13 as in
IEEE 802.3 clause 120.5.11.2.1), for :func:`linkelf.core.signal.sources.symbols.lfsr_chunk`."""


# ------------------------------------------------------------------ symbols

class SymbolStream(NamedTuple):
    """State of a PRBS symbol stream; all of it is data."""

    taps: tuple
    n_levels: int
    lfsr_bits: np.ndarray
    position: int           # bit position within the PRBS period


class SymbolRead(NamedTuple):
    stream: SymbolStream
    symbols: np.ndarray


def prbs_symbols_new(order=13, n_levels=4, seed_bits=None):
    """A PRBS symbol stream: NRZ symbols (one bit each) or Gray-coded PAM4 symbols (bit pairs).

    Parameters
    ----------
    order : int, default 13
        PRBS order, a key of :data:`PRBS_TAPS` (7, 9, 11, 13, 15, 23, 31).
    n_levels : {2, 4}, default 4
        2 for NRZ (symbol = bit), 4 for PAM4 (bit pairs, first bit most significant, Gray-mapped
        00, 01, 11, 10 to symbols 0, 1, 2, 3).
    seed_bits : array_like, optional
        LFSR start state, stage 1 first, not all zero; default all ones.

    Returns
    -------
    SymbolStream
        Pass it to :func:`prbs_symbols_read`.

    Notes
    -----
    The PAM4 bit pairs run on across the PRBS period, so the symbols repeat every 2^n - 1 symbols
    (two periods of bits); with ``order=13`` this is PRBS13Q (IEEE 802.3 clause
    120.5.11.2.1), the same stream as :func:`linkelf.core.signal.sources.symbols.prbs_stream_chunk`. The NRZ stream repeats every
    2^n - 1 symbols.

    Examples
    --------
    >>> s = prbs_symbols_new(7, 2)
    >>> prbs_symbols_read(s, 10).symbols.tolist()
    [1, 1, 1, 1, 1, 1, 1, 0, 0, 0]
    """
    if order not in PRBS_TAPS:
        raise ValueError(f"PRBS order must be one of {sorted(PRBS_TAPS)}")
    if n_levels not in (2, 4):
        raise ValueError("PRBS symbols are NRZ (n_levels=2) or PAM4 (n_levels=4); give other "
                         "symbol sequences directly")
    seed = np.ones(order, dtype=int) if seed_bits is None else np.asarray(seed_bits, dtype=int).ravel()
    if seed.size != order or not seed.any():
        raise ValueError(f"seed_bits must be {order} bits, not all zero")
    return SymbolStream(PRBS_TAPS[order], int(n_levels), seed, 0)


def prbs_symbols_read(stream, n_symbols):
    """The next ``n_symbols`` symbols of a PRBS stream, and the advanced stream.

    Parameters
    ----------
    stream : SymbolStream
        From :func:`prbs_symbols_new` or the previous read.
    n_symbols : int
        Number of symbols.

    Returns
    -------
    SymbolRead
        ``stream`` for the next read and ``symbols`` (int, 0 .. n_levels - 1). Reads of any sizes
        concatenate to the same sequence.

    Examples
    --------
    >>> s = prbs_symbols_new(13, 4)
    >>> a = prbs_symbols_read(s, 3)
    >>> b = prbs_symbols_read(a.stream, 4)
    >>> a.symbols.tolist() + b.symbols.tolist() == prbs_symbols_read(s, 7).symbols.tolist()
    True
    """
    bits_per_symbol = 1 if stream.n_levels == 2 else 2
    order = len(stream.lfsr_bits)
    period = (1 << order) - 1
    lfsr, position, missing = stream.lfsr_bits, stream.position, bits_per_symbol * int(n_symbols)
    parts = [np.zeros(0, dtype=np.int8)]
    while missing > 0:
        run = min(missing, period - position)
        blk = lfsr_chunk(lfsr, stream.taps, run)
        parts.append(blk.bits)
        lfsr, position, missing = blk.state_bits, (position + run) % period, missing - run
    bits = np.concatenate(parts)
    symbols = bits.astype(int) if bits_per_symbol == 1 else gray_symbols(bits)
    return SymbolRead(stream._replace(lfsr_bits=lfsr, position=position), symbols)


def rlm_levels(n_levels, rlm=1.0, *, rlm_direction="inner-in"):
    """Normalized PAM levels with a level separation mismatch ratio R_LM: the outer levels stay at +-1.

    Parameters
    ----------
    n_levels : int
        Number of levels. A mismatch is defined for PAM4 only (``n_levels=4``).
    rlm : float, default 1
        R_LM, in (0, 1]; 1 gives :func:`~linkelf.core.operators.distributions.pam_levels`.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"
        Where a mismatch moves the inner levels, the outer ones staying at +-1. ``"inner-in"``: towards the
        middle, ES = R_LM / 3, so the middle eye shrinks to ``rlm`` of its ideal height and the outer eyes
        grow. ``"inner-out"``: towards the outer levels, ES = (2 - R_LM) / 3, so each outer eye shrinks
        to (1 + ``rlm``) / 2 of its ideal height and the middle eye grows by 2 - ``rlm``: the direction of a
        compressing driver, whose outer levels fall short of the inner ones. The default is provisional.

    Returns
    -------
    numpy.ndarray
        Levels, increasing: ``[-1, -ES, ES, 1]`` for PAM4.

    Notes
    -----
    Annex 93A lists R_LM as a transmitter parameter and uses it only as a scale on the signal amplitude
    (93A.1.6 c), the definition of A_s). It does not define how the levels sit. Here the mismatch is
    symmetric: with the effective symbol levels ES_1 = ES_2 = ES of the usual measurement,
    R_LM = min(3 ES, 2 - 3 ES), and the two directions are the two solutions, which give the same R_LM.
    Only ``"inner-in"`` makes the middle eye scale by the same factor as A_s. That measurement definition
    (clause 120D, as recalled) is **not verified**: the clause is not available to check against, so the
    default stays the direction built first until it is checked.

    Examples
    --------
    >>> rlm_levels(4, 0.9).round(6).tolist()
    [-1.0, -0.3, 0.3, 1.0]
    >>> rlm_levels(4, 0.9, rlm_direction="inner-out").round(6).tolist()
    [-1.0, -0.366667, 0.366667, 1.0]
    >>> bool(np.array_equal(rlm_levels(2), pam_levels(2)))
    True
    """
    if rlm_direction not in _RLM_DIRECTIONS:
        raise ValueError(f"rlm_direction must be one of {_RLM_DIRECTIONS}")
    if not 0 < rlm <= 1:
        raise ValueError("rlm must be in (0, 1]")
    if rlm == 1:
        return pam_levels(n_levels)
    if n_levels != 4:
        raise ValueError("a level mismatch is defined for PAM4 only")
    es = rlm / 3 if rlm_direction == "inner-in" else (2 - rlm) / 3
    return np.array([-1.0, -es, es, 1.0])


def symbol_levels(symbols, n_levels, amplitude=1.0, *, rlm=1.0, rlm_direction="inner-in"):
    """PAM levels of symbols: ``amplitude`` times equally spaced levels from -1 to 1.

    Parameters
    ----------
    symbols : array_like of int
        Symbols 0 .. n_levels - 1, any shape.
    n_levels : int
        Number of levels (2 for NRZ, 4 for PAM4).
    amplitude : float, default 1
        Peak level (for example the Tx swing A_v in V).
    rlm : float, default 1
        Level separation mismatch ratio (:func:`rlm_levels`); 1: equally spaced.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"
        Where the mismatch moves the inner levels (:func:`rlm_levels`; the default is provisional).

    Returns
    -------
    numpy.ndarray
        Levels, same shape as ``symbols``.

    See Also
    --------
    linkelf.core.operators.distributions.pam_levels

    Examples
    --------
    >>> symbol_levels([0, 1, 2, 3], 4, 0.6).round(6).tolist()
    [-0.6, -0.2, 0.2, 0.6]
    """
    symbols = np.asarray(symbols)
    if symbols.size and (symbols.min() < 0 or symbols.max() >= n_levels):
        raise ValueError(f"symbols must be in 0 .. {n_levels - 1}")
    return amplitude * rlm_levels(n_levels, rlm, rlm_direction=rlm_direction)[symbols]


# ------------------------------------------------------------------ waveform

def hold_upsample(values, samples_per_ui):
    """Hold each value for one UI: ``samples_per_ui`` copies of each, along the last axis.

    Parameters
    ----------
    values : array_like
        One value per UI, shape (..., n).
    samples_per_ui : int
        Samples per UI.

    Returns
    -------
    numpy.ndarray
        Shape (..., n * samples_per_ui). Stateless, so chunks of any size concatenate exactly.

    Examples
    --------
    >>> hold_upsample([1.0, -1.0], 3).tolist()
    [1.0, 1.0, 1.0, -1.0, -1.0, -1.0]
    """
    return np.repeat(np.asarray(values, dtype=float), int(samples_per_ui), axis=-1)


class JitteredHold(NamedTuple):
    """State of a jittered hold: settings, the delay, and what the last chunk left for the next."""

    samples_per_ui: int
    mode: str
    delay_samples: int
    spill: np.ndarray
    level: float


class JitteredHoldChunk(NamedTuple):
    waveform: np.ndarray
    state: JitteredHold


def jittered_hold_new(samples_per_ui, max_offset_ui=0.5, mode="edge"):
    """A hold whose symbols (or transitions) are displaced in time, one offset per UI.

    Parameters
    ----------
    samples_per_ui : int
        Samples per UI.
    max_offset_ui : float, default 0.5
        Largest |offset| in UI. The output is delayed by
        ``delay_samples = ceil(max_offset_ui * samples_per_ui)`` so that no offset moves a symbol
        before the start of its chunk. Offsets of a UI or more are allowed for slowly varying jitter
        (a jitter-tolerance tone of several UI at a low frequency): pulses and transitions add, so
        the waveform stays defined even where neighbouring offsets would reorder edges.
    mode : {"edge", "pulse"}, default "edge"
        ``"edge"`` (the default): the transition from symbol k - 1 to k moves to
        k T + tau_k, a waveform with jittered edges as a driver on a jittered clock makes (no error where
        neighbouring symbols are equal). ``"pulse"``: symbol k's one-UI pulse occupies
        [k T + tau_k, (k + 1) T + tau_k), so neighbouring pulses may overlap or leave a gap. This is the
        standard's per-symbol model (802.3 eq. 93A-28, 178A-24), for reproducing a standard's statistical
        figure: the voltage error at a sampling instant is about -sum_k a_k tau_k p'(t - kT), so a_k tau_k
        is white and its PSD is sigma_X^2 sigma_tau^2 |H_J|^2 / f_b.

    Returns
    -------
    JitteredHold

    Notes
    -----
    Each output sample is the mean of the continuous waveform over its sample interval [j, j + 1)
    (in samples), so a fractional displacement moves area between two samples exactly and the total
    area of each pulse is kept. With all offsets zero the output is :func:`hold_upsample` delayed by
    ``delay_samples``.

    Examples
    --------
    >>> st = jittered_hold_new(4, 0.25, "pulse")
    >>> w = jittered_hold_chunk(st, [1.0, 0.0], [0.125, 0.0]).waveform
    >>> st.delay_samples, w.tolist()
    (1, [0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0, 0.0])
    """
    if mode not in ("pulse", "edge"):
        raise ValueError('mode must be "pulse" or "edge"')
    if not 0 <= max_offset_ui < np.inf:
        raise ValueError("max_offset_ui must be finite and >= 0")
    m = int(samples_per_ui)
    d = int(np.ceil(max_offset_ui * m))
    return JitteredHold(m, mode, d, np.zeros(2 * d + 2), 0.0)


def jittered_hold_chunk(state, levels, tau_ui):
    """The held waveform of one chunk of levels, each symbol (or transition) displaced by its offset.

    Parameters
    ----------
    state : JitteredHold
        From :func:`jittered_hold_new` or the previous call.
    levels : array_like
        Symbol levels of this chunk, shape (n,).
    tau_ui : array_like
        Offsets in UI, one per symbol (positive: later), |tau| <= ``max_offset_ui``.

    Returns
    -------
    JitteredHoldChunk
        ``waveform`` (n * samples_per_ui samples, delayed by ``state.delay_samples``) and ``state``.
        Chunks of any size give the same waveform as one call.

    Examples
    --------
    A transition 0.25 UI late, 4 samples per UI:

    >>> st = jittered_hold_new(4, 0.25, mode="edge")
    >>> jittered_hold_chunk(st, [0.0, 1.0, 1.0], [0.0, 0.25, 0.0]).waveform.tolist()
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    """
    a = np.asarray(levels, dtype=float).ravel()
    tau = np.asarray(tau_ui, dtype=float).ravel()
    if tau.shape != a.shape:
        raise ValueError("tau_ui must have one offset per level")
    m, d = state.samples_per_ui, state.delay_samples
    if tau.size and np.max(np.abs(tau)) * m > d + 1e-9:
        raise ValueError("an offset exceeds max_offset_ui")
    n = a.size
    size = n * m + 2 * d + 2
    offset = d + tau * m                                         # start within the UI, in samples
    whole = np.floor(offset)
    frac = offset - whole                                        # independent of where the chunk starts
    j0 = np.arange(n) * m + whole.astype(np.int64)
    if state.mode == "pulse":
        # sample j gets a_k (clip(j + 1 - s, 0, m) - clip(j - s, 0, m)) for j = floor(s) .. floor(s) + m
        i = np.arange(m + 1)
        cover = np.clip(i[None, :] + 1 - frac[:, None], 0, m) - np.clip(i[None, :] - frac[:, None], 0, m)
        out = np.bincount((j0[:, None] + i[None, :]).ravel(), (a[:, None] * cover).ravel(), minlength=size)
        out[: state.spill.size] += state.spill
        return JitteredHoldChunk(out[: n * m], state._replace(spill=out[n * m: size].copy()))
    steps = np.diff(np.r_[state.level, a])                       # transition k: a_k - a_(k-1)
    inc = np.bincount(np.r_[j0, j0 + 1], np.r_[steps * (1 - frac), steps * frac], minlength=size)
    inc[: state.spill.size] += state.spill
    # the waveform before this chunk's samples: every transition so far, minus those still pending
    base = state.level - state.spill.sum()
    wave = base + np.cumsum(inc[: n * m])
    level = a[-1] if n else state.level
    return JitteredHoldChunk(wave, state._replace(spill=inc[n * m: size].copy(), level=level))


class TxDdj(NamedTuple):
    """State of the optional transmitter DDJ model: coefficients (UI), the last normalized
    transitions (most recent first) and the last normalized output (NaN before the first UI)."""

    coefficients_ui: np.ndarray
    history: np.ndarray
    level: float


class TxDdjChunk(NamedTuple):
    tau_ui: np.ndarray
    state: TxDdj


_NO_EDGE = 1e-12
"""A normalized transition this small is the rounding of an FFE sum, not an edge."""


def tx_ddj_new(coefficients_ui):
    """An optional data-dependent jitter (DDJ) model of a driver: each edge moves by a small FIR on the
    previous transitions.

    In the time domain, data-dependent jitter normally arises by itself: the channel and the
    receiver's filters spread each transition, and the crossings move with the data. This model adds
    the part a bandwidth-limited driver puts on its own edges, for studies that want it; it is off
    unless given (``PamTransmitter(ddj_ui=...)``). A driver only sees the equalized signal, so the model
    reads the transmitter's per-UI output, the Tx FFE output, not the symbols (the same thing without
    a Tx FFE).

    The offsets are of edges, so the model describes a transmitter in ``jitter_mode="edge"``, where each transition moves by
    its own offset. In ``"pulse"`` mode the same offsets move whole pulses and an edge moves by about half of what the
    coefficients say (the mean of its two symbols' offsets, the one before having no edge of its own in general); a
    time-domain run with a pulse-mode transmitter given a DDJ warns.

    Parameters
    ----------
    coefficients_ui : array_like
        c_1 .. c_N in UI. With a_j the output of UI j over its peak (a in [-1, 1]) and
        x_j = (a_j - a_(j-1)) / 2 the normalized transition into UI j (so x in [-1, 1]), the offset of
        UI k is

            tau_k = sign(x_k) sum_{i=1..N} c_i x_(k-i),   0 when x_k = 0 (no edge; 1e-12 counts as 0, the
            rounding of an FFE sum).

        A positive c_1 makes an edge that follows an opposite transition early (the level has not
        settled, so less swing is left to cross), the behaviour of a first-order driver. |tau| is
        bounded by sum |c_i|.

    Returns
    -------
    TxDdj

    Examples
    --------
    NRZ 0 1 0 0 1 (levels -1 1 -1 -1 1), c_1 = 0.02 UI: the second edge (UI 2) follows an opposite
    transition and comes 0.02 UI early; the edges of UIs 1 and 4 follow a UI without a transition.

    >>> tx_ddj_chunk(tx_ddj_new([0.02]), [-1.0, 1.0, -1.0, -1.0, 1.0]).tau_ui.round(12).tolist()
    [0.0, 0.0, -0.02, 0.0, 0.0]
    """
    c = np.atleast_1d(np.asarray(coefficients_ui, dtype=float)).ravel()
    return TxDdj(c, np.zeros(c.size), float("nan"))


def tx_ddj_chunk(state, levels):
    """Edge offsets of one chunk of the normalized per-UI output (in [-1, 1]).

    Parameters
    ----------
    state : TxDdj
        From :func:`tx_ddj_new` or the previous call (the value before the run is taken as the first
        value, so the first UI has no edge).
    levels : array_like
        The per-UI output of this chunk over its peak: the Tx FFE output over
        ``amplitude * sum(abs(ffe_taps))``; without a Tx FFE, ``pam_levels(n)[symbols]``.

    Returns
    -------
    TxDdjChunk
        ``tau_ui`` (one per UI, add to the transmitter's other jitter) and ``state``. Chunks of any
        size give the same offsets as one call.
    """
    a = np.asarray(levels, dtype=float).ravel()
    if a.size == 0:
        return TxDdjChunk(np.zeros(0), state)
    n_c = state.coefficients_ui.size
    prev = a[0] if np.isnan(state.level) else state.level
    x = np.diff(np.r_[prev, a]) / 2
    full = np.r_[state.history[::-1], x]                       # oldest first
    past = np.convolve(full, np.r_[0.0, state.coefficients_ui])[n_c: n_c + x.size] if n_c else np.zeros(x.size)
    tau = np.where(np.abs(x) > _NO_EDGE, np.sign(x) * past, 0.0)
    hist = full[::-1][:n_c]
    return TxDdjChunk(tau, state._replace(history=hist, level=float(a[-1])))


class EdgeFilter(NamedTuple):
    """FIR transition model on the sample grid: ``taps`` (unit sum) and the delay it adds, in samples."""

    taps: np.ndarray
    delay_samples: float
    kind: str


def edge_filter(kind="none", rise_time_s=0.0, dt_s=1.0, *, n_sigma=6.0):
    """FIR transition model applied to the held waveform.

    Parameters
    ----------
    kind : {"none", "linear", "gaussian", "exponential"}, default "none"
        ``"none"``: ideal hold (one tap). ``"linear"``: a linear ramp whose 20-80 % time is
        ``rise_time_s`` (0-100 % in ``rise_time_s / 0.6``). ``"gaussian"``: the Gaussian filter H_t of
        IEEE 802.3 Eq. (93A-46), H(f) = exp(-2 (pi f T_r / 1.6832)^2) with T_r = ``rise_time_s``, as
        :func:`linkelf.core.signal.analog.filters.gaussian_response`: a step through it rises from 20 % to 80 %
        in T_r. ``"exponential"``: the settling of one time constant tau = ``rise_time_s`` / ln 4, a converter's or a driver's output
        node: a step still misses exp(-t / tau) of its height after t, exp(-T / tau) at the end of its UI.
    rise_time_s : float
        Rise time in s (see ``kind``).
    dt_s : float
        Sample interval in s.
    n_sigma : float, default 6
        Gaussian only: the taps span +-``n_sigma`` standard deviations (the dropped tails hold
        2e-9 of the area at 6). The exponential's taps run until 1e-12 of the step is left.

    Returns
    -------
    EdgeFilter
        ``taps`` (sum 1, so levels are kept), ``delay_samples`` (centre of the transition: the
        Gaussian is made causal by delaying it by half its length; the ramp's centre is
        ``(len(taps) - 1) / 2``, the exponential's its half-way point, tau ln 2 later) and ``kind``.

    Notes
    -----
    The ramp is a rectangle of 0-100 % width w = ``rise_time_s / (0.6 dt_s)`` samples (the last tap
    holds the fractional part), so the step response rises linearly over w samples.

    The Gaussian impulse response with this H(f) has sigma = T_r / 1.6832, so a step through it has
    a 20-80 % time of 1.6832 sigma = T_r (Eq. (93A-46) with its factor 2; without
    the factor the edge is T_r / sqrt(2)). The taps are the
    sampled Gaussian scaled to unit sum; their response (delay removed) equals Eq. (93A-46) to the
    truncation and aliasing error, below 1e-8 up to the symbol rate for sigma > 1.5 samples.

    Examples
    --------
    >>> e = edge_filter("linear", 0.6, 0.25)
    >>> e.taps.tolist(), e.delay_samples
    ([0.25, 0.25, 0.25, 0.25], 1.5)
    >>> edge_filter().taps.tolist()
    [1.0]
    """
    if kind == "none":
        return EdgeFilter(np.ones(1), 0.0, kind)
    if not rise_time_s > 0:
        raise ValueError(f"{kind} edge needs a positive rise_time_s")
    if kind == "linear":
        width = rise_time_s / 0.6 / dt_s
        whole = int(np.floor(width + 1e-9))
        frac = width - whole
        taps = np.r_[np.ones(whole), [frac] if frac > 1e-9 else []]
        taps = taps / taps.sum()
        return EdgeFilter(taps, (taps.size - 1) / 2, kind)
    if kind == "gaussian":
        sigma = rise_time_s / 1.6832 / dt_s
        half = int(np.ceil(n_sigma * sigma))
        n = np.arange(-half, half + 1)
        taps = np.exp(-0.5 * (n / sigma) ** 2)
        return EdgeFilter(taps / taps.sum(), float(half), kind)
    if kind == "exponential":
        tau = rise_time_s / np.log(4.0) / dt_s                     # samples; the step after n + 1 samples: 1 - exp(-(n + 1) / tau)
        n = np.arange(int(np.ceil(-np.log(1e-12) * tau)))
        taps = np.exp(-n / tau)
        return EdgeFilter(taps / taps.sum(), float(tau * np.log(2.0) - 0.5), kind)
    raise ValueError('kind must be "none", "linear", "gaussian" or "exponential"')


class TxWaveform(NamedTuple):
    """State of a transmitter waveform stream; all of it is data."""

    ffe_taps: np.ndarray
    samples_per_ui: int
    edge_taps: np.ndarray
    ffe_state: np.ndarray
    edge_state: np.ndarray


class TxWaveformChunk(NamedTuple):
    waveform: np.ndarray
    state: TxWaveform


def tx_waveform_new(samples_per_ui=32, ffe_taps=(1.0,), edge=None):
    """A transmitter waveform stream at rest: symbol-domain FFE, hold, transition FIR.

    Parameters
    ----------
    samples_per_ui : int, default 32
        Samples per UI of the engine grid (M of 93A.1.6).
    ffe_taps : array_like, default (1.0,)
        Tx FFE taps, ``y[k] = sum_i c[i] a[k - i]``; with the cursor at tap ``n_pre`` the waveform
        is delayed by ``n_pre`` UI.
    edge : EdgeFilter, optional
        Transition model from :func:`edge_filter`; default none (ideal hold).

    Returns
    -------
    TxWaveform

    See Also
    --------
    tx_waveform_chunk
    """
    c = np.atleast_1d(np.asarray(ffe_taps, dtype=float)).ravel()
    taps = edge_filter().taps if edge is None else np.asarray(edge.taps, dtype=float)
    return TxWaveform(c, int(samples_per_ui), taps, np.zeros(c.size - 1), np.zeros(taps.size - 1))


def tx_waveform_chunk(state, levels):
    """The transmitted waveform of one chunk of symbol levels.

    Parameters
    ----------
    state : TxWaveform
        From :func:`tx_waveform_new` or the previous call.
    levels : array_like
        Symbol levels of this chunk (:func:`symbol_levels`), shape (n,).

    Returns
    -------
    TxWaveformChunk
        ``waveform`` (n * samples_per_ui samples) and ``state`` for the next chunk. Chunks of any
        size concatenate to the one-call waveform.

    Examples
    --------
    One symbol through a two-tap FFE, 2 samples per UI, ideal hold:

    >>> st = tx_waveform_new(2, ffe_taps=[1.0, -0.25])
    >>> a = tx_waveform_chunk(st, [1.0, 0.0])
    >>> b = tx_waveform_chunk(a.state, [0.0])
    >>> np.r_[a.waveform, b.waveform].tolist()
    [1.0, 1.0, -0.25, -0.25, 0.0, 0.0]
    """
    levels = np.asarray(levels, dtype=float)
    ffe = fir_stream(state.ffe_taps, levels, state=state.ffe_state if state.ffe_taps.size > 1 else None)
    held = hold_upsample(ffe.y, state.samples_per_ui)
    if state.edge_taps.size == 1:
        wave, edge_state = state.edge_taps[0] * held, state.edge_state
    else:
        wave, edge_state = signal.lfilter(state.edge_taps, [1.0], held, zi=state.edge_state)
    return TxWaveformChunk(wave, state._replace(ffe_state=ffe.state, edge_state=edge_state))
