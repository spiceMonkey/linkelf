"""Time-domain MLSE: a Viterbi detector for a short partial-response target, and error events.

The MLSD reference receiver of IEEE P802.3dj D3.3 Annex 178A (178A.1.10, Equations (178A-49) to (178A-56); a draft) models the
MLSE receiver as follows; this module realizes the detector that model describes:

- the Rx FFE output is the PAM-L signal through the target ``1 + b1 D`` (``b1`` the first DFE tap of the
  MMSE solution, after its limits), so the detector's input is ``z_k = h0 (a_k + b1 a_(k-1)) + n_k`` with the
  remaining ISI, crosstalk and noise in ``n_k``;
- the detector chooses the symbol sequence with the smallest Euclidean distance to ``z`` (no noise
  whitening): an error event ``e`` (symbol differences, in units of one level step) costs the distance
  ``u = e * [1, b1]``, and it is chosen when the noise projected on ``u`` exceeds half of |u|^2 times the
  level step. With noise autocorrelation V (normalized, ``rho``; V_j of 178A.1.10.3) its probability is
  ``P(n.u > A_s |u|^2)``, written as ``P(n' > A_s (u'u)^(3/2) / sqrt(u'Vu))`` for ``n'`` the sum of
  independent copies of the noise scaled by |u_i| (178A-50, 178A-54, 178A-55);
- the model sums the dominant events only: the alternating ones, ``e = (+1, -1, +1, ...)`` of length j UI, whose
  ``u`` is :func:`linkelf.core.analysis.mlse.mlse_error_event` (178A-51), each weighted by ``((L-1)/L)^(j-1)``.

:func:`viterbi_new` / :func:`viterbi_chunk` run the detector on a stream with a fixed decision delay, so
the decisions do not depend on how the stream is cut into chunks; :func:`error_events` counts the error
events of a decided sequence.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp.detection import _rising_levels

__all__ = ["Viterbi", "ViterbiChunk", "viterbi_new", "viterbi_chunk", "viterbi_flush", "ErrorEvents",
           "error_events"]


class Viterbi(NamedTuple):
    """State of a Viterbi detector for the target ``1 + sum_j taps[j] D^(j+1)`` on levels ``levels_v``.

    A trellis state is the last K decided symbols (K = len(taps)), index ``sum_j s_j L^j`` with s_0 the
    newest. ``pred`` (S, L) and ``expected`` (S, L) describe the branches into each state; ``metric`` the
    path metrics; ``bp`` and ``best`` the last ``depth`` steps' back pointers and best states;
    ``n_steps`` the samples processed so far."""

    levels_v: np.ndarray
    taps: np.ndarray
    depth: int
    pred: np.ndarray
    expected: np.ndarray
    newest: np.ndarray
    metric: np.ndarray
    bp: np.ndarray
    best: np.ndarray
    n_steps: int


class ViterbiChunk(NamedTuple):
    symbols: np.ndarray      # decided symbols for UIs first_ui, first_ui + 1, ...
    first_ui: int
    state: Viterbi


def viterbi_new(levels_v, taps, depth=64):
    """A Viterbi detector at rest for the partial-response target ``[1, taps...]``.

    Parameters
    ----------
    levels_v : array_like
        The L symbol levels at the detector input, increasing (``h0 * pam_levels(L)``).
    taps : array_like
        Post-cursor taps relative to the cursor, ``[b1]`` for the target 1 + b1 D (K taps give L^K states).
    depth : int, default 64
        Decision delay in UI: the symbol of UI k is decided once UI k + depth has been seen, by tracing
        back from the best state then.

    Returns
    -------
    Viterbi

    Examples
    --------
    >>> v = viterbi_new([-1.0, 1.0], [0.5], depth=4)
    >>> v.pred.shape, v.expected[1].tolist()            # into state "newest = +1" from -1 and from +1
    ((2, 2), [0.5, 1.5])
    """
    levels_v = _rising_levels(levels_v)               # levels that fall (a link that inverts): the message says why and what to do
    taps = np.atleast_1d(np.asarray(taps, dtype=float)).ravel()
    if taps.size < 1:
        raise ValueError("a Viterbi detector needs at least one post-cursor tap; use a slicer otherwise")
    L, K = levels_v.size, taps.size
    S = L**K
    if S > 4096:
        raise ValueError(f"{S} trellis states is too many")
    if int(depth) < 1:
        raise ValueError("depth must be positive")
    digits = (np.arange(S)[:, None] // L ** np.arange(K)[None, :]) % L           # (S, K): s_0 newest
    pred = np.empty((S, L), dtype=np.int64)
    expected = np.empty((S, L))
    for s in range(S):
        older = digits[s, 1:]                                                     # s_1 .. s_(K-1)
        for x in range(L):                                                        # the dropped oldest symbol
            prev = np.r_[older, x]                                                # previous state's s_0 .. s_(K-1)
            pred[s, x] = int(np.sum(prev * L ** np.arange(K)))
            expected[s, x] = levels_v[digits[s, 0]] + float(np.dot(taps, levels_v[prev]))
    return Viterbi(levels_v, taps, int(depth), pred, expected, digits[:, 0].astype(np.int64), np.zeros(S),
                   np.zeros((0, S), dtype=np.int64), np.zeros(0, dtype=np.int64), 0)


def _decide(bp, best, newest, depth, first, last):
    """Decisions for steps first .. last - 1 (relative to the rows of bp), each traced back from the best
    state ``depth`` steps later."""
    t = np.arange(first, last)
    s = best[t + depth]
    for g in range(depth, 0, -1):
        s = bp[t + g, s]
    return newest[s]


def viterbi_chunk(state, z):
    """Run the detector on the next samples; return the symbols that are now decided.

    Parameters
    ----------
    state : Viterbi
    z : array_like
        Detector input, one sample per UI (the Rx FFE output).

    Returns
    -------
    ViterbiChunk
        ``symbols`` for UIs ``first_ui`` on (as many as have ``depth`` later samples), ``first_ui`` and the
        new state. Any cutting of the stream gives the same decisions.

    Examples
    --------
    >>> import numpy as np
    >>> a = np.array([1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1])
    >>> lv = np.array([-1.0, 1.0])
    >>> z = lv[a] + 0.6 * np.r_[0.0, lv[a[:-1]]]
    >>> r = viterbi_chunk(viterbi_new(lv, [0.6], depth=3), z)
    >>> r.first_ui, r.symbols.tolist() == a[: r.symbols.size].tolist()
    (0, True)
    """
    z = np.asarray(z, dtype=float).ravel()
    pred, expected = state.pred, state.expected
    S = pred.shape[0]
    rows = np.arange(S)
    metric = state.metric
    bm = (z[:, None, None] - expected[None, :, :]) ** 2                        # (n, S, L)
    bp_new = np.empty((z.size, S), dtype=np.int64)
    best_new = np.empty(z.size, dtype=np.int64)
    for k in range(z.size):
        cand = metric[pred] + bm[k]
        j = np.argmin(cand, axis=1)
        metric = cand[rows, j]
        bp_new[k] = pred[rows, j]
        b = int(np.argmin(metric))
        best_new[k] = b
        metric = metric - metric[b]
    bp = np.concatenate([state.bp, bp_new])
    best = np.concatenate([state.best, best_new])
    base = state.n_steps - state.bp.shape[0]                                  # global index of row 0
    d = state.depth
    n_total = state.n_steps + z.size
    first = max(state.n_steps - d, 0)                                          # first undecided step
    last = max(n_total - d, 0)
    symbols = _decide(bp, best, state.newest, d, first - base, last - base) if last > first else \
        np.zeros(0, dtype=np.int64)
    keep = min(d, bp.shape[0])
    new = state._replace(metric=metric, bp=bp[bp.shape[0] - keep:], best=best[best.size - keep:], n_steps=n_total)
    return ViterbiChunk(symbols, first, new)


def viterbi_flush(state):
    """Decide the last ``depth`` UIs (traced back from the best final state).

    Returns
    -------
    ViterbiChunk
    """
    n = state.bp.shape[0]
    first = state.n_steps - n
    if n == 0:
        return ViterbiChunk(np.zeros(0, dtype=np.int64), state.n_steps, state)
    s = np.empty(n, dtype=np.int64)
    s[-1] = state.best[-1]
    for g in range(n - 1, 0, -1):
        s[g - 1] = state.bp[g, s[g]]
    return ViterbiChunk(state.newest[s], first, state._replace(bp=state.bp[:0], best=state.best[:0]))


class ErrorEvents(NamedTuple):
    n_events: int
    n_symbol_errors: int
    lengths: np.ndarray      # length in UI of each event (first to last wrong symbol)
    starts: np.ndarray       # UI index of each event's first wrong symbol


def error_events(decided, transmitted, *, max_gap=0):
    """Error events of a decided symbol sequence: runs of wrong symbols, merged across gaps of up to
    ``max_gap`` correct symbols.

    Parameters
    ----------
    decided, transmitted : array_like of int
        Aligned symbol sequences.
    max_gap : int, default 0
        Correct symbols allowed inside one event (0: an event is a run of consecutive errors, which is
        what the alternating events of the model above are).

    Returns
    -------
    ErrorEvents

    Examples
    --------
    >>> e = error_events([0, 1, 1, 2, 3, 3, 0], [0, 2, 0, 2, 3, 2, 0])
    >>> e.n_events, e.n_symbol_errors, e.lengths.tolist(), e.starts.tolist()
    (2, 3, [2, 1], [1, 5])
    """
    wrong = np.flatnonzero(np.asarray(decided) != np.asarray(transmitted))
    if wrong.size == 0:
        return ErrorEvents(0, 0, np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64))
    new = np.r_[True, np.diff(wrong) > max_gap + 1]
    starts = wrong[new]
    ends = wrong[np.r_[new[1:], True]]
    return ErrorEvents(int(starts.size), int(wrong.size), ends - starts + 1, starts)
