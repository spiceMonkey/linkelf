"""The 1/(1+D) mod M precoder of a PAM lane and its (1+D) mod M decoder, on symbols (IEEE Std 802.3-2022 135.5.7.2, Equations
(135-1) to (135-4); P802.3dj D3.3 176.7.1.2).

A PAM4 lane of IEEE 802.3 may be precoded: the transmitting PMA's encoder applies 1/(1+D) mod 4 to the Gray-coded symbols, and the
receiving PMA's decoder applies (1+D) mod 4 to the decided symbols before the inverse Gray map (P802.3dj D3.3 176.7.1 and the
decoder's order in 176.7.x: inverse precoding, then the inverse Gray map). It is enabled per lane and per direction, at the transmit
output and the receive input, by the link training of the PMD (176.7.1.2); a PMD clause's receiver tests enable it when the receiver
asks for it (P802.3dj D3.3 180.9.8, 180.9.14, 180.9.15 and their counterparts in Clauses 181 to 183).

**The text.** 176.7.1.2 states the transfer function and refers the implementation to IEEE Std 802.3-2022 135.5.7.2, whose
algorithm this module is, on symbols 0 to M - 1 (M = 4 for PAM4):

- the precoder, Equation (135-1): for each Gray-coded symbol G(j), P(j) = (G(j) - P(j - 1)) mod M, so that (P(j) + P(j - 1)) mod
  M = G(j), the inverse of 1 + D (:func:`precode`); disabled, P(j) = G(j), Equation (135-2) (the blocks' ``enabled`` off);
- the decoder, Equation (135-3): G(j) = (P(j) + P(j - 1)) mod M (:func:`decode`); disabled, G(j) = P(j), Equation (135-4);
- where it sits: on the Gray-coded symbols (135.5.7.2 precodes each Gray-coded symbol; 176.7.1 lists the Gray map, then
  precoding, and the receive side undoes them in the other order), so a symbol is the index of its level, 0 the lowest;
- enabled independently for each lane, each direction and the input and output of each (135.5.7.2): each lane has its own state;
- the initial state: P(-1) = 0 at the precoder and at the decoder, LinkElf's choice: 135.5.7.2 gives no initial state. Any
  other state changes only the first decoded symbol, which a run leaves out of its count anyway.

**Error multiplication.** A decision error of e (mod M) at the decoder's input enters two decoded symbols, its own and the next:
the decoded error is (e(j) + e(j - 1)) mod M (:func:`decoded_errors`). One isolated symbol error becomes two adjacent ones; a burst
of decision errors that alternate in sign, as a DFE's error propagation gives them, becomes two, one where it starts and one where
it ends. So precoding roughly doubles a lane's error ratio when errors are isolated and cuts it when they come in such bursts.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["PrecodedChunk", "precode", "decode", "decoded_errors", "symbol_errors"]


class PrecodedChunk(NamedTuple):
    """One chunk of a precoder or a decoder: its output symbols and its state, the last precoded symbol (to start the next chunk)."""

    symbols: np.ndarray
    state: int


def _check(symbols, n_levels, state, what) -> tuple[np.ndarray, int, int]:
    m = int(n_levels)
    if isinstance(n_levels, bool) or m != n_levels or m < 2:
        raise ValueError(f"n_levels is an integer of 2 or more (4 for PAM4), not {n_levels!r}")
    s = np.asarray(symbols)
    if s.ndim != 1:
        raise ValueError(f"the {what} takes a 1-D array of symbols, not one of shape {s.shape}")
    if s.size and not np.issubdtype(s.dtype, np.integer):
        if not np.all(np.isfinite(s)) or np.any(s != np.round(s)):
            raise ValueError(f"the {what} takes whole symbols 0 to {m - 1}")
    s = s.astype(np.int64)
    if s.size and (s.min() < 0 or s.max() >= m):
        raise ValueError(f"symbols are 0 to {m - 1}, the indices of the levels")
    st = int(state)
    if st != state or not 0 <= st < m:
        raise ValueError(f"the state is a symbol 0 to {m - 1}, not {state!r}")
    return s, m, st


def precode(symbols, *, n_levels: int = 4, state: int = 0) -> PrecodedChunk:
    """The 1/(1+D) mod M precoder: P(j) = (G(j) - P(j - 1)) mod M (IEEE Std 802.3-2022 135.5.7.2, Equation (135-1); P802.3dj
    D3.3 176.7.1.2).

    Parameters
    ----------
    symbols : array_like of int
        G, the Gray-coded symbols 0 to M - 1, in order.
    n_levels : int, default 4
        M.
    state : int, default 0
        P(-1), the last precoded symbol before this chunk (0 at the start, LinkElf's choice: 135.5.7.2 gives none).

    Returns
    -------
    PrecodedChunk
        P, and its last value as the state for the next chunk: chunks run one after the other give the whole sequence's P.

    Examples
    --------
    >>> precode([1, 3, 2, 0, 0]).symbols.tolist()           # 1, 3 - 1, 2 - 2, 0 - 0, 0 - 0
    [1, 2, 0, 0, 0]
    >>> r = precode([3, 1], state=2)
    >>> r.symbols.tolist(), r.state                          # 3 - 2, 1 - 1
    ([1, 0], 0)
    """
    g, m, p_prev = _check(symbols, n_levels, state, "precoder")
    if g.size == 0:
        return PrecodedChunk(g, p_prev)
    # (-1)^j P(j) = -P(-1) + sum_{i <= j} (-1)^i G(i): P(j) + P(j - 1) = G(j) unrolled
    sign = 1 - 2 * (np.arange(g.size) % 2)
    q = np.cumsum(sign * g) - p_prev
    p = np.mod(sign * q, m)
    return PrecodedChunk(p.astype(np.int64), int(p[-1]))


def decode(symbols, *, n_levels: int = 4, state: int = 0) -> PrecodedChunk:
    """The (1+D) mod M decoder: G(j) = (P(j) + P(j - 1)) mod M, the inverse of :func:`precode` (IEEE Std 802.3-2022 135.5.7.2,
    Equation (135-3); P802.3dj D3.3 176.7.1.2).

    Parameters
    ----------
    symbols : array_like of int
        The decided symbols 0 to M - 1, in order.
    n_levels : int, default 4
    state : int, default 0
        The last decided symbol before this chunk.

    Returns
    -------
    PrecodedChunk
        The decoded symbols, and the chunk's last decided symbol as the state for the next chunk.

    Examples
    --------
    >>> g = np.array([1, 3, 2, 0, 0, 3])
    >>> decode(precode(g).symbols).symbols.tolist() == g.tolist()
    True
    >>> decode([2, 3, 1]).symbols.tolist()                   # 2 + 0, 3 + 2, 1 + 3, mod 4
    [2, 1, 0]
    """
    p, m, prev = _check(symbols, n_levels, state, "decoder")
    if p.size == 0:
        return PrecodedChunk(p, prev)
    out = np.mod(p + np.r_[prev, p[:-1]], m)
    return PrecodedChunk(out.astype(np.int64), int(p[-1]))


def symbol_errors(decided, sent, *, n_levels: int = 4) -> np.ndarray:
    """The error of each decision, e(j) = (decided(j) - sent(j)) mod M: 0 where it is right.

    Examples
    --------
    >>> symbol_errors([0, 2, 3, 1], [0, 1, 3, 2]).tolist()
    [0, 1, 0, 3]
    """
    d, m, _ = _check(decided, n_levels, 0, "error count")
    t, _, _ = _check(sent, n_levels, 0, "error count")
    if d.shape != t.shape:
        raise ValueError(f"decided and sent differ in length: {d.size} and {t.size}")
    return np.mod(d - t, m)


def decoded_errors(errors, *, n_levels: int = 4) -> np.ndarray:
    """What the decoder makes of decision errors: (e(j) + e(j - 1)) mod M, the errors of the decoded symbols when the precoded
    symbols were decided with errors ``e`` (:func:`symbol_errors`), the decision before the first one right.

    The decoder's output for decided symbols P + e is (P(j) + e(j) + P(j - 1) + e(j - 1)) mod M, and the right symbol is (P(j) +
    P(j - 1)) mod M: the error is the sum of the two decision errors. So one isolated error becomes two adjacent ones, and a burst
    whose errors alternate in sign (+1, -1, +1, ...) leaves two, at its two ends (module notes).

    Parameters
    ----------
    errors : array_like of int
        Decision errors 0 to M - 1, in order (0: right).
    n_levels : int, default 4

    Returns
    -------
    numpy.ndarray of int
        The decoded symbols' errors, 0 to M - 1.

    Examples
    --------
    >>> decoded_errors([0, 1, 0, 0, 0]).tolist()             # one error, two decoded errors
    [0, 1, 1, 0, 0]
    >>> decoded_errors([0, 1, 3, 1, 3, 0, 0]).tolist()       # a burst +1, -1, +1, -1: its ends only
    [0, 1, 0, 0, 0, 3, 0]
    """
    e, m, _ = _check(errors, n_levels, 0, "error count")
    if e.size == 0:
        return e
    return np.mod(e + np.r_[0, e[:-1]], m)
