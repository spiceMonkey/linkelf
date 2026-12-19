"""Equalizer adaptation for the time-domain engine: pure functions, first versions.

1. **Pulse fit** (:func:`linear_fit_pulse`): the pulse response and the fit error from a received
   waveform and the symbols that made it, by least squares.
2. **LMS** (:func:`lms_new`, :func:`lms_chunk`, and the step itself, :func:`lms_direction` and
   :func:`lms_update`): plain or sign updates of FFE and DFE taps, on the same schedule as the CDR loop
   (:mod:`linkelf.core.signal.dsp.cdr`): every ``update_ui`` UI, at absolute symbol indices n U, the mean
   direction of the interval just ended moves the taps, and the new taps apply from UI n U + L,
   ``L = latency_ui``. So the taps at a symbol depend on its absolute index and not on how the run
   is cut into chunks. :func:`lms_chunk` is the whole equalizer in one function, for studies.
3. **The solve** (:func:`pulse_at_phase`, :func:`solve_taps`): DFE taps and an MMSE FFE from a UI-spaced
   pulse, with :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`. It is a plain MMSE, the receiver's own
   algorithm, and the taps are then checked against their limits and the result left as it is.
4. **The tap loop** (:func:`tap_loop_new`, :func:`tap_loop_chunk`, :func:`tap_loop_taps`): what the loop
   block :class:`~linkelf.engines.adapters.EqualizerAdaptation` runs. The FFE and DFE are separate blocks
   that hold their taps, so this loop only observes (their inputs, the slicer input and
   the decisions) and decides: an LMS step, a pulse fit, or the exact pulse, on
   the same schedule, with a mode schedule. :func:`fir_varying` and
   :func:`~linkelf.core.signal.dsp.detection.dfe_chunk` with ``taps_ui`` apply the taps per UI.
5. **The CTLE's slow loop** (:func:`ctle_loop_new`, :func:`ctle_loop_chunk`, :func:`ctle_loop_settings`): one
   step of the setting per interval, from one metric, the slicer's mean square error.

Floating banks: every function that decides taps takes ``ffe_mask`` and ``dfe_mask``
(:func:`~linkelf.core.signal.dsp.taps.tap_mask`). The taps outside them stay exactly zero, and nothing here chooses them.

Not modelled: adapting the slicer's reference level (the levels are given), tap quantization, a Tx
equalizer trained over the link. :func:`linear_fit_pulse` has no circular form for a periodic pattern: the standard's
linear fit of a transmitter capture is :func:`~linkelf.core.analysis.tx_characterization.periodic_linear_fit`.

New for the time-domain loops: the reference receiver of the standard solves its taps once
(:func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`), with no adaptation loop.
"""

from __future__ import annotations

from bisect import bisect_right
from typing import NamedTuple

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from linkelf.core.signal.dsp.taps import (TapLimits, check_tap_limits, check_tap_mask, clip_taps, mmse_ffe_dfe,
                                          mmse_held_taps, mmse_system, pam_symbol_power, tap_violations)
from linkelf.core.signal.dsp.basis import dfe_factor, ffe_system, is_ideal_dfe
from linkelf.core.signal.dsp.detection import _interpolate, _rising_levels

__all__ = ["LinearFit", "linear_fit_pulse", "lms_direction", "lms_update", "Lms", "LmsChunk", "lms_new", "lms_chunk",
           "fir_varying", "pulse_at_phase", "SolvedTaps", "solve_taps", "SOLVE_LIMITS", "TAP_RULES", "TapLoop", "TapLoopChunk",
           "tap_loop_new", "tap_loop_chunk", "tap_loop_taps", "tap_loop_violations", "CtleLoop", "CtleLoopChunk", "ctle_loop_new",
           "ctle_loop_chunk", "ctle_loop_settings"]

_RULES = ("plain", "sign")

#: the update rules of :func:`tap_loop_new`
TAP_RULES = ("lms", "fit", "oracle")

#: what the limits do in :func:`solve_taps`
SOLVE_LIMITS = ("check", "constrained")


# ------------------------------------------------------------------ pulse fit

class LinearFit(NamedTuple):
    """``pulse``: shape (..., n_p M); ``error_rms``: RMS of what the fit leaves in the samples, shape (...)."""

    pulse: np.ndarray
    error_rms: np.ndarray


def linear_fit_pulse(samples, symbols, samples_per_ui, n_p, d_p):
    """The pulse response that best explains a waveform, by least squares.

    With x the symbol levels, the model of the waveform is

        y[n M + i] = sum_(j=0)^(n_p - 1) p[j M + i] x[n + d_p - j],   0 <= i < M,

    so p has n_p UI of response, the first ``d_p`` of them before the UI of the symbol itself: symbol n
    starts its pulse at sample (n - d_p) M. Each of the M sampling phases is an independent least-squares
    problem over one matrix of symbols.

    Parameters
    ----------
    samples : array_like
        Waveform, shape (..., N M): M samples per UI, and sample 0 is the first sample of UI 0. Leading
        axes are cases over the same symbols. M = 1 fits the pulse at one sampling phase.
    symbols : array_like
        Symbol levels x, N values: true symbols, or decisions. The pulse is per unit of these.
    samples_per_ui : int
        M.
    n_p : int
        Length of the fit in UI (N_p).
    d_p : int
        UIs of the fit before the symbol's own UI (D_p), 0 <= d_p < n_p.

    Returns
    -------
    LinearFit
        ``pulse``, p[k] for k = 0 .. n_p M - 1, and ``error_rms``. Only UIs whose n_p symbols are all
        known enter the fit: the first n_p - 1 - d_p and the last d_p are left out (the sequence is not
        taken as periodic).

    Notes
    -----
    This is the pulse fit of the adaptation loops, a plain least squares by its own
    definition above. It is not the linear fit of IEEE Std 802.3-2022 85.8.3.3.5 (Equations (85-4) to
    (85-9)), which the transmitter measurements of Annex 120D and Clauses 162 and 179 use; that one is
    :func:`linkelf.core.analysis.tx_characterization.periodic_linear_fit`, and it differs in two ways: its
    symbol matrix is circulant, the capture being whole repetitions of a periodic pattern, so every UI
    enters the fit (here the first n_p - 1 - d_p and the last d_p UI are left out); and it has a row of
    ones, an offset per sample of the UI fitted with the pulse (here there is none). On a long capture with
    no offset and no noise the two give the same pulse; with noise they differ by the noise's projection
    on their slightly different regressors.

    Examples
    --------
    >>> x = np.random.default_rng(0).choice([-1.0, 1.0], 200)
    >>> y = np.convolve(x, [0.2, 1.0, 0.5])[1:-1]                 # pre-cursor 0.2, post-cursor 0.5
    >>> fit = linear_fit_pulse(y, x, 1, 4, 1)
    >>> (fit.pulse.round(9) + 0.0).tolist(), bool(fit.error_rms < 1e-12)   # + 0.0: a rounded -0.0 prints as 0.0
    ([0.2, 1.0, 0.5, 0.0], True)
    """
    y = np.asarray(samples, dtype=float)
    x = np.asarray(symbols, dtype=float).ravel()
    m, n_p, d_p = int(samples_per_ui), int(n_p), int(d_p)
    if y.shape[-1] != x.size * m:
        raise ValueError(f"samples must have {m} per symbol: {x.size * m}, not {y.shape[-1]}")
    if not 0 <= d_p < n_p:
        raise ValueError("d_p must satisfy 0 <= d_p < n_p")
    first, stop = n_p - 1 - d_p, x.size - d_p                     # the UIs whose symbols are all known
    if stop - first < n_p:
        raise ValueError(f"{x.size} symbols are too few for a fit of {n_p} UI")
    design = x[np.arange(first, stop)[:, None] + d_p - np.arange(n_p)]
    target = y[..., first * m: stop * m].reshape(y.shape[:-1] + (stop - first, m))
    q, r = np.linalg.qr(design)
    if np.linalg.matrix_rank(r) < n_p:
        raise ValueError("the symbols do not tell the pulse's UIs apart (a rank-deficient fit)")
    p = np.linalg.solve(r, q.T @ target)
    error = target - design @ p
    return LinearFit(p.reshape(y.shape[:-1] + (n_p * m,)), np.sqrt(np.mean(error**2, axis=(-2, -1))))


# ------------------------------------------------------------------ LMS

def lms_direction(error, regressor, rule="plain"):
    """The direction of one LMS step: what a tap with this regressor moves along.

    Parameters
    ----------
    error : float or array_like
        Target minus output, broadcast against ``regressor``.
    regressor : array_like
        The value each tap multiplies (with the sign it has in the output).
    rule : {"plain", "sign"}, default "plain"
        ``"plain"``: e r, the gradient of e^2 / 2. ``"sign"``: sign(e) sign(r), the hardware form
        (sign-sign LMS), which needs no multipliers.

    Returns
    -------
    numpy.ndarray

    Notes
    -----
    The plain rule settles at the MMSE solution. The sign rule settles where E[sign(e) sign(r)] = 0, which
    is another point: on the channel of a test its MSE is 1.16 times the minimum,
    and taps that trade off against each other (the FFE's first post-cursor tap and the DFE) end up to
    0.3 from the MMSE taps.

    Examples
    --------
    >>> lms_direction(0.5, np.array([2.0, -4.0, 0.0])).tolist()
    [1.0, -2.0, 0.0]
    >>> lms_direction(0.5, np.array([2.0, -4.0, 0.0]), "sign").tolist()
    [1.0, -1.0, 0.0]
    """
    if rule == "plain":
        return np.multiply(error, regressor)
    if rule == "sign":
        return np.sign(error) * np.sign(regressor)
    raise ValueError(f"rule must be one of {_RULES}")


def lms_update(taps, direction, mu, lo=-np.inf, hi=np.inf):
    """One step: ``taps + mu direction``, clipped to the tap limits.

    Parameters
    ----------
    taps, direction : array_like
    mu : float
        Step size: for the plain rule a gain, for the sign rule the largest change of a tap per update.
    lo, hi : array_like, default no limit
        Tap limits, broadcast against ``taps`` (:func:`~linkelf.core.signal.dsp.taps.clip_taps`).

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> lms_update(np.array([0.1, 0.8]), np.array([1.0, 1.0]), 0.25, hi=0.9).tolist()
    [0.35, 0.9]
    """
    return clip_taps(np.asarray(taps, dtype=float) + mu * np.asarray(direction, dtype=float), lo, hi)


def _limit_at(limit, mask):
    """A tap limit, a scalar or one value per tap, on the taps of ``mask``."""
    v = np.asarray(limit, dtype=float)
    return v if v.ndim == 0 else np.broadcast_to(v, mask.shape)[mask]


def _on_mask(values, mask):
    """``values`` on the taps of ``mask``, zero on the others."""
    out = np.zeros(mask.size)
    out[mask] = values
    return out


def _update(taps, direction, mu, limits, mask):
    """:func:`lms_update` on the taps of ``mask``, ``direction`` being theirs. The others stay as they are, whatever
    a limit says. None: every tap."""
    if mask is None:
        return lms_update(taps, direction, mu, *limits)
    out = taps.copy()
    out[mask] = lms_update(taps[mask], direction, mu, *(_limit_at(v, mask) for v in limits))
    return out


class Lms(NamedTuple):
    """State of an LMS equalizer: taps in force, settings, regressors, the open interval, updates under way."""

    ffe: np.ndarray                 # c[i] multiplies x[k - i]
    dfe: np.ndarray                 # b[j] multiplies the target of UI k - 1 - j
    mu_ffe: float
    mu_dfe: float
    rule: str
    update_ui: int
    latency_ui: int
    ffe_limits: tuple
    dfe_limits: tuple
    levels_v: np.ndarray | None
    x_history: np.ndarray           # the last ffe.size inputs, newest first
    target_history: np.ndarray      # the last dfe.size targets, newest first
    sum_ffe: np.ndarray             # directions summed over the open interval
    sum_dfe: np.ndarray
    count: int                      # UIs in the open interval
    next_ui: int                    # absolute index of the next input
    pending: tuple                  # (apply_at_ui, ffe, dfe), oldest first
    ffe_mask: np.ndarray | None = None      # the taps that may move; None: every tap
    dfe_mask: np.ndarray | None = None


class LmsChunk(NamedTuple):
    y: np.ndarray                   # slicer input, FFE output minus DFE feedback
    error: np.ndarray               # target minus y
    applied_at: np.ndarray          # absolute UIs at which new taps took effect
    state: Lms


def lms_new(ffe_taps, dfe_taps=(), *, mu_ffe, mu_dfe=None, rule="plain", update_ui=1, latency_ui=0,
            ffe_limits=(-np.inf, np.inf), dfe_limits=(-np.inf, np.inf), levels_v=None, start_ui=0, ffe_mask=None,
            dfe_mask=None):
    """An LMS equalizer at rest, with its first taps.

    Parameters
    ----------
    ffe_taps : array_like
        First FFE taps: y[k] = sum_i c[i] x[k - i] - feedback, as :func:`~linkelf.core.signal.dsp.taps.fir_stream`.
    dfe_taps : array_like, default ()
        First DFE taps: feedback = sum_j b[j] t[k - 1 - j], t the targets in V, as
        :func:`~linkelf.core.signal.dsp.detection.dfe_new` takes them. Empty: FFE only.
    mu_ffe : float
        Step size of the FFE taps (:func:`lms_update`); 0 holds them.
    mu_dfe : float, optional
        Step size of the DFE taps; default ``mu_ffe``, 0 holds them.
    rule : {"plain", "sign"}, default "plain"
        :func:`lms_direction`.
    update_ui : int, default 1
        U: an update every U UI, at the absolute symbol indices n U, from the mean direction of the
        interval just ended.
    latency_ui : int, default 0
        L: the update at n U takes effect from UI n U + L.
    ffe_limits, dfe_limits : tuple, default no limit
        ``(lo, hi)``, scalars or one value per tap.
    levels_v : array_like, optional
        Slicer levels in V, increasing, for decision-directed updates (:func:`lms_chunk` without
        ``targets``).
    start_ui : int, default 0
        Absolute index of the first input.
    ffe_mask, dfe_mask : array_like of bool, optional
        The taps that may move (:func:`~linkelf.core.signal.dsp.taps.tap_mask`), for floating banks. The first taps
        must be zero outside them, and stay exactly zero. None: every tap.

    Returns
    -------
    Lms

    Notes
    -----
    Not modelled: the plain rule's stability is the caller's (mu well below 2 / (the input power times
    the number of taps)); there is no normalization and no leakage.

    Examples
    --------
    >>> s = lms_new([1.0, 0.0], [0.0], mu_ffe=0.01, update_ui=8, latency_ui=2)
    >>> s.ffe.size, s.dfe.size, s.update_ui, s.next_ui
    (2, 1, 8, 0)
    """
    ffe = np.atleast_1d(np.asarray(ffe_taps, dtype=float)).ravel().copy()
    dfe = np.atleast_1d(np.asarray(dfe_taps, dtype=float)).ravel().copy()
    mu_dfe = float(mu_ffe if mu_dfe is None else mu_dfe)
    if not (mu_ffe >= 0 and mu_dfe >= 0):
        raise ValueError("step sizes must not be negative")
    if rule not in _RULES:
        raise ValueError(f"rule must be one of {_RULES}")
    if int(update_ui) < 1 or int(latency_ui) < 0:
        raise ValueError("update_ui must be at least 1 and latency_ui not negative")
    return Lms(ffe, dfe, float(mu_ffe), mu_dfe, rule, int(update_ui), int(latency_ui), tuple(ffe_limits),
               tuple(dfe_limits), None if levels_v is None else np.asarray(levels_v, dtype=float),
               np.zeros(ffe.size), np.zeros(dfe.size), np.zeros(ffe.size), np.zeros(dfe.size), 0, int(start_ui), (),
               check_tap_mask(ffe, ffe_mask, "ffe_taps"), check_tap_mask(dfe, dfe_mask, "dfe_taps"))


def lms_chunk(state, x, targets=None):
    """Equalize one chunk and update the taps on their schedule.

    Parameters
    ----------
    state : Lms
        From :func:`lms_new` or the previous call.
    x : array_like
        FFE inputs, one per UI, continuing from ``state.next_ui``.
    targets : array_like, optional
        What each output should be, in V, aligned with ``x``: the symbol levels delayed by the path
        (true symbols, the baseline). Omitted: decision-directed, the nearest of
        ``levels_v``.

    Returns
    -------
    LmsChunk
        ``y``, ``error``, ``applied_at`` and ``state``, whose ``ffe`` and ``dfe`` are the taps in force at
        ``state.next_ui``. Chunks of any size give the same result as one call.

    Notes
    -----
    One symbol at a time, in Python: about 6 us per UI (9 taps), for a first version.

    The feedback uses the targets, so with true symbols there is no error propagation, as
    :func:`~linkelf.core.signal.dsp.detection.dfe_chunk` with ``known_symbols``.

    Examples
    --------
    One tap learns a gain of 2 from a flat input:

    >>> s = lms_new([0.0], mu_ffe=0.5)
    >>> r = lms_chunk(s, np.ones(40), 2.0 * np.ones(40))
    >>> round(float(r.state.ffe[0]), 9), r.applied_at[:3].tolist()
    (2.0, [1, 2, 3])
    """
    x = np.asarray(x, dtype=float).ravel()
    known = targets is not None
    if known:
        targets = np.asarray(targets, dtype=float).ravel()
        if targets.size != x.size:
            raise ValueError("targets must align with x")
    elif state.levels_v is None:
        raise ValueError("give targets, or levels_v to lms_new for decision-directed updates")
    else:
        levels = state.levels_v.tolist()
        thresholds = (0.5 * (state.levels_v[1:] + state.levels_v[:-1])).tolist()
    ffe, dfe, rule, u, lat = state.ffe, state.dfe, state.rule, state.update_ui, state.latency_ui
    rx, rt = state.x_history.copy(), state.target_history.copy()
    sum_ffe, sum_dfe, count = state.sum_ffe.copy(), state.sum_dfe.copy(), state.count
    pending, applied = list(state.pending), []
    y, error = np.empty(x.size), np.empty(x.size)
    k0 = state.next_ui
    for i in range(x.size):
        k = k0 + i
        while pending and pending[0][0] <= k:
            at, ffe, dfe = pending.pop(0)
            applied.append(at)
        rx[1:] = rx[:-1]
        rx[0] = x[i]
        z = float(ffe @ rx - dfe @ rt)
        t = float(targets[i]) if known else levels[bisect_right(thresholds, z)]
        e = t - z
        y[i], error[i] = z, e
        sum_ffe += lms_direction(e, rx, rule)
        sum_dfe += lms_direction(e, -rt, rule)
        count += 1
        if rt.size:
            rt[1:] = rt[:-1]
            rt[0] = t
        if (k + 1) % u == 0:
            base_ffe, base_dfe = pending[-1][1:] if pending else (ffe, dfe)
            d_ffe, d_dfe = sum_ffe / count, sum_dfe / count
            pending.append((k + 1 + lat,
                            _update(base_ffe, d_ffe if state.ffe_mask is None else d_ffe[state.ffe_mask], state.mu_ffe,
                                    state.ffe_limits, state.ffe_mask),
                            _update(base_dfe, d_dfe if state.dfe_mask is None else d_dfe[state.dfe_mask], state.mu_dfe,
                                    state.dfe_limits, state.dfe_mask)))
            sum_ffe, sum_dfe, count = np.zeros(ffe.size), np.zeros(dfe.size), 0
    next_ui = k0 + x.size
    while pending and pending[0][0] <= next_ui:                   # the taps in force at the next UI
        at, ffe, dfe = pending.pop(0)
        applied.append(at)
    new = state._replace(ffe=ffe, dfe=dfe, x_history=rx, target_history=rt, sum_ffe=sum_ffe, sum_dfe=sum_dfe,
                         count=count, next_ui=next_ui, pending=tuple(pending))
    return LmsChunk(y, error, np.array(applied, dtype=np.int64), new)


# ------------------------------------------------------------------ what the loop drives

def fir_varying(taps, x, history=None, *, mask=None):
    """Symbol-spaced FIR whose taps change per UI: y[k] = sum_i c[i, k] x[k - i].

    The taps act on the input history at once, so a change of taps has no state of its own to settle: the
    block's physical behaviour, and the reason this is not :func:`~linkelf.core.signal.dsp.taps.fir_stream`, whose
    filter state holds products with the old taps.

    Parameters
    ----------
    taps : array_like
        Shape (n_taps, n): one column per UI.
    x : array_like
        Inputs of those UIs, n values.
    history : array_like, optional
        The n_taps - 1 inputs before ``x``, oldest first. None: zeros.
    mask : array_like of bool, optional
        The taps that may be non-zero (:func:`~linkelf.core.signal.dsp.taps.tap_mask`), the only ones that cost
        anything, so a far bank costs its own length. None: every tap.

    Returns
    -------
    tuple
        ``(y, history)``: the outputs and the history for the next call. Cut anywhere, the same result to
        the last bit.

    Examples
    --------
    One tap moves from x[k] to x[k - 1] at the third UI:

    >>> y, h = fir_varying([[1.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 1.0]], [1.0, 2.0, 3.0, 4.0])
    >>> y.tolist(), h.tolist()
    ([1.0, 2.0, 2.0, 3.0], [4.0])
    """
    c = np.asarray(taps, dtype=float)
    x = np.asarray(x, dtype=float).ravel()
    n_taps = c.shape[0]
    if c.ndim != 2 or c.shape[1] != x.size:
        raise ValueError("taps must have shape (n_taps, x.size)")
    full = np.r_[np.zeros(n_taps - 1) if history is None else np.asarray(history, dtype=float), x]
    y = np.zeros(x.size)
    for i in (range(n_taps) if mask is None else np.flatnonzero(mask)):  # one tap at a time, so a cut changes no rounding
        y += c[i] * full[n_taps - 1 - i: n_taps - 1 - i + x.size]
    return y, full[full.size - (n_taps - 1):]


def pulse_at_phase(pulse_v, samples_per_ui, phase_samples, n_p, d_p, phase_ui=0.0, interp="cubic"):
    """The UI-spaced pulse a sampler sees at one phase, from the pulse on the waveform grid.

    Parameters
    ----------
    pulse_v : array_like
        Response at the sampler's input to one symbol of normalized level 1, sample 0 being the start of
        that symbol at the transmitter.
    samples_per_ui : int
        M.
    phase_samples : float
        The sampler's ``phase_samples``.
    n_p, d_p : int
        Length of the result in UI, and how many of them come before the symbol's own: the indices of
        :func:`linear_fit_pulse`, so p[d_p] is the cursor.
    phase_ui : float, default 0
        The sampling offset in UI, positive later (a CDR's phase).
    interp : {"cubic", "linear"}, default "cubic"
        As the sampler.

    Returns
    -------
    numpy.ndarray
        p[j] = pulse((j - d_p) M + phase_samples + phase_ui M), zero outside the pulse, interpolated as the
        sampler interpolates. So the samples are x[k] = sum_j p[j] a[k + d_p - j].

    Examples
    --------
    >>> pulse_at_phase(np.arange(12.0), 4, 5.0, 3, 1).tolist()
    [1.0, 5.0, 9.0]
    >>> pulse_at_phase(np.arange(12.0), 4, 5.0, 3, 1, phase_ui=0.25, interp="linear").tolist()
    [2.0, 6.0, 10.0]
    """
    p = np.asarray(pulse_v, dtype=float).ravel()
    m = int(samples_per_ui)
    pos = (np.arange(int(n_p)) - int(d_p)) * m + float(phase_samples) + float(phase_ui) * m
    pad = int(np.ceil(max(np.max(np.abs(pos)), p.size))) + m + 4
    return _interpolate(np.r_[np.zeros(pad), p, np.zeros(pad)], pos, -pad, interp)


class SolvedTaps(NamedTuple):
    """``ffe``: the taps c of a :class:`~linkelf.blocks.receiver.SymbolFFE`; ``dfe``: the taps of a
    :class:`~linkelf.blocks.receiver.DecisionFeedback`, relative to ``level_v``; ``violations``: the taps outside
    their limits (:func:`~linkelf.core.signal.dsp.taps.tap_violations`), which stay as solved."""

    ffe: np.ndarray
    dfe: np.ndarray
    violations: tuple = ()


def _held(limits, n, line):
    """What ``limits`` pin, ``lo == hi``: {position in ``line``: the value}. ``line``: the taps solved, indices into the
    flat line of ``n``."""
    if limits is None:
        return {}
    lo, hi = (np.broadcast_to(np.asarray(v, dtype=float), (n,)) for v in limits)
    return {k: float(lo[i]) for k, i in enumerate(line.tolist()) if lo[i] == hi[i]}


def solve_taps(pulse, d_p, n_ffe, cursor, n_dfe, level_v, n_levels, *, noise_var_v2=0.0, noise_autocorr_v2=None,
               ffe_limits=None, dfe_limits=None, unit_gain=True, ffe_mask=None, dfe_mask=None, solve_limits="check",
               ffe_basis=None, dfe_basis=None):
    """FFE and DFE taps from a UI-spaced pulse, on the hardware's own basis.

    The DFE taps are the post-cursors left after the FFE, relative to the slicer's level; the FFE is the
    MMSE solution of :func:`~linkelf.core.signal.dsp.taps.mmse_system` and
    :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`, for the noise at its input, white unless ``noise_autocorr_v2`` says
    otherwise. A plain MMSE, and then a check: the
    taps are compared with their limits, any violation is reported, and the result stays as solved.

    On a basis (``ffe_basis``, ``dfe_basis``: what each tap of the hardware does at the decision, :mod:`~linkelf.core.signal.dsp.basis`)
    it is the same MMSE for that hardware: the FFE's normal equations from its taps' own responses and noise paths
    (:func:`~linkelf.core.signal.dsp.basis.ffe_system`), the DFE's taps the least squares of its feedback's shares on the post-cursors
    the FFE leaves (:func:`~linkelf.core.signal.dsp.basis.dfe_factor`), both through
    :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`. None, the default, is the ideal basis (the UI-spaced FIR, the feedback that
    cancels its own post-cursor): the solve as it was, to the bit.

    Parameters
    ----------
    pulse : array_like
        p[j] at the FFE's input, per unit of normalized level (:func:`linear_fit_pulse` with M = 1,
        :func:`pulse_at_phase`).
    d_p : int
        Index of the cursor in ``pulse``.
    n_ffe : int
        FFE taps; 0: no FFE, the DFE taps are the post-cursors of ``pulse`` itself.
    cursor : int
        The FFE's cursor tap: the decision of UI k is the symbol at x[k - cursor].
    n_dfe : int
        DFE taps.
    level_v : float
        The slicer's outer level, ``levels_v[-1]``: the FFE puts the cursor on it.
    n_levels : int
    noise_var_v2 : float, default 0
        Noise variance at the FFE's input, white. Give the link's: with 0 the solve has nothing to weigh
        against, and with a DFE it can put the cursor on any symbol. A fit gives its own error.
    noise_autocorr_v2 : array_like, optional
        Noise autocorrelation at the FFE's input in V^2, UI lags 0, 1, ...; at least ``n_ffe`` lags. For coloured
        noise, in place of ``noise_var_v2``. None: white noise of variance ``noise_var_v2``.
    ffe_limits, dfe_limits : tuple, optional
        ``(lo, hi)``, scalars or one per tap: limits on the taps as they are returned. Per tap they can state a
        floating tap's magnitude limit (802.3ck 93A.1.6). ``lo == hi`` holds a tap at that value, in either setting of
        ``solve_limits``: the tap is a constant of the problem, a smaller linear solve
        (:func:`~linkelf.core.signal.dsp.taps.mmse_held_taps`), and this is how an anchored tap gets here.
    solve_limits : {"check", "constrained"}, default "check"
        ``"check"``: the plain MMSE, and ``violations`` says which taps are outside their limits.
        ``"constrained"``: the limits inside the solve, which the taps then keep exactly (``method="constrained"`` of
        :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`); NaN taps: no taps inside the limits reach unit gain.
        Neither is Annex 178A's sequential procedure, which stays in the reference receiver's solve.
    unit_gain : bool, default True
        True: the cursor at the output is exactly ``level_v`` (:func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`,
        the reference receiver's solution, unbiased: what a slicer with fixed levels wants). False: the plain minimum of
        E[(target - y)^2], a little smaller on the cursor, where plain LMS settles. Takes no limits.
    ffe_mask, dfe_mask : array_like of bool, optional
        The taps that may be non-zero (:func:`~linkelf.core.signal.dsp.taps.tap_mask`), for floating banks: ``n_ffe``
        and ``n_dfe`` long, with the cursor inside ``ffe_mask``. The solve runs on those taps alone, a post-cursor
        no DFE tap covers staying in the error, and the result is the flat line, zero on the others. None: every
        tap. The limits stay flat too: a scalar, or one value per tap of the line.
    ffe_basis : FfeBasis, optional
        What each FFE tap does at the slicer (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`, a block's
        :meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`): its rows in place of ``pulse`` shifted one UI per tap, its
        ``decision`` in place of ``d_p + cursor``, its noise paths and own noise in the noise. None: the ideal UI-spaced FIR. With
        it ``pulse`` is read only where there is no FFE.
    dfe_basis : DfeBasis, optional
        What each DFE tap feeds back at the post-cursors (:class:`~linkelf.core.signal.dsp.basis.DfeBasis`). None, or the identity
        with no ``share_cov``: the ideal feedback.

    Returns
    -------
    SolvedTaps
        With ``violations``, empty when every tap is inside.

    Raises
    ------
    ValueError
        As before, and on a basis: an FFE basis with no FFE taps; a basis whose rows or columns are not one per tap; with a DFE
        basis that is not the ideal one, a DFE tap held at a value (``lo == hi``) or DFE limits inside the solve
        (``solve_limits="constrained"``), neither built for a feedback that is not the identity.

    Notes
    -----
    Not modelled: error propagation in the DFE (the post-cursors are taken as cancelled exactly).

    The positions are the caller's: this solves the taps at given positions and never moves one.

    These limits cover this solve only, a receiver's own algorithm. Annex 178A's solve keeps the sequential
    clip (:func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`). 802.3ck 93A.1.6.1's root-sum-of-squares limit on the floating
    taps' tail is a limit on a group of taps, which per-tap limits cannot state, so this check does not cover it.

    Examples
    --------
    A pre-cursor 0.2 and a post-cursor 0.5, a 3-tap FFE and one DFE tap, no noise, against level 1. The DFE
    tap takes what the FFE leaves on the first post-cursor:

    >>> s = solve_taps([0.2, 1.0, 0.5], 1, 3, 1, 1, 1.0, 2)
    >>> y = np.convolve(s.ffe, [0.2, 1.0, 0.5])
    >>> round(float(y[2]), 9), bool(abs(s.dfe[0] - y[3]) < 1e-12)
    (1.0, True)

    A reflection of 0.3 at post-cursor 6 and a DFE with a bank there, one fixed tap and a gap between:

    >>> mask = np.array([True, False, False, False, False, True])
    >>> solve_taps([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3], 0, 0, 0, 6, 1.0, 2, dfe_mask=mask).dfe.tolist()
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.3]

    A DFE tap past its limit stays where the solve put it, and the violation says so:

    >>> s = solve_taps([1.0, 0.5], 0, 0, 0, 1, 1.0, 2, dfe_limits=(-0.2, 0.2))
    >>> float(s.dfe[0]), s.violations[0].tap, s.violations[0].hi
    (0.5, 0, 0.2)

    A feedback that settles to 0.8 of its tap by the next decision and leaves 0.2 on the one after: the tap is the least squares of
    its two shares on the post-cursors, (0.8 x 0.5 + 0.2 x 0.1) / (0.8^2 + 0.2^2):

    >>> from linkelf.core.signal.dsp.basis import DfeBasis
    >>> s = solve_taps([1.0, 0.5, 0.1], 0, 0, 0, 1, 1.0, 2, dfe_basis=DfeBasis(np.array([[0.8], [0.2]])))
    >>> round(float(s.dfe[0]), 12), round(0.42 / 0.68, 12)
    (0.617647058824, 0.617647058824)
    """
    p = np.asarray(pulse, dtype=float).ravel()
    d_p, n_ffe, cursor, n_dfe = int(d_p), int(n_ffe), int(cursor), int(n_dfe)
    level = float(level_v)
    if not 0 <= d_p < p.size:
        raise ValueError("d_p must index the pulse")
    if not level > 0:
        raise ValueError("level_v must be positive")
    if solve_limits not in SOLVE_LIMITS:
        raise ValueError(f"solve_limits must be one of {SOLVE_LIMITS}, not {solve_limits!r}")
    if not unit_gain and (ffe_limits is not None or dfe_limits is not None):
        raise ValueError("limits apply to the unit-gain solution")
    if noise_autocorr_v2 is not None and float(noise_var_v2) != 0.0:
        raise ValueError("give noise_var_v2 or noise_autocorr_v2, not both")
    ffe_mask = check_tap_mask(np.zeros(n_ffe), ffe_mask, "ffe_mask")
    dfe_mask = check_tap_mask(np.zeros(n_dfe), dfe_mask, "dfe_mask")
    constrained = solve_limits == "constrained"

    def checked(s):
        v = () if ffe_limits is None or not n_ffe else tap_violations(s.ffe, *ffe_limits, block="ffe", mask=ffe_mask)
        v += () if dfe_limits is None or not n_dfe else tap_violations(s.dfe, *dfe_limits, block="dfe", mask=dfe_mask)
        return s._replace(violations=v)

    if ffe_basis is not None or not is_ideal_dfe(dfe_basis, n_dfe):              # the hardware's own basis
        return checked(_solve_on_basis(p, d_p, n_ffe, cursor, n_dfe, level, int(n_levels), float(noise_var_v2), noise_autocorr_v2,
                                       ffe_limits, dfe_limits, unit_gain, ffe_mask, dfe_mask, constrained, ffe_basis,
                                       None if is_ideal_dfe(dfe_basis, n_dfe) else dfe_basis))
    dfe_line = np.arange(n_dfe) if dfe_mask is None else np.flatnonzero(dfe_mask)
    held_b = _held(dfe_limits, n_dfe, dfe_line)
    if n_ffe == 0:
        at = d_p + 1 + np.arange(n_dfe)
        b = np.where(at < p.size, p[np.minimum(at, p.size - 1)], 0.0) / level
        if constrained and dfe_limits is not None:
            b = clip_taps(b, *dfe_limits)
        b = b if dfe_mask is None else _on_mask(b[dfe_mask], dfe_mask)
        for k, v in held_b.items():
            b[dfe_line[k]] = v
        return checked(SolvedTaps(np.zeros(0), b))
    if not 0 <= cursor < n_ffe:
        raise ValueError("cursor must be one of the FFE's taps")
    if ffe_mask is not None and not ffe_mask[cursor]:
        raise ValueError("the cursor must be a tap of ffe_mask")
    if noise_autocorr_v2 is None:
        rn = np.zeros(n_ffe)
        rn[0] = float(noise_var_v2)
    else:
        rn = np.asarray(noise_autocorr_v2, dtype=float).ravel()[:n_ffe]
        if rn.size < n_ffe:
            raise ValueError(f"noise_autocorr_v2 has {rn.size} lags, the FFE {n_ffe} taps")
    taps = np.arange(n_ffe) if ffe_mask is None else np.flatnonzero(ffe_mask)
    system = mmse_system(p, rn, d_p + cursor, n_dfe, taps, pam_symbol_power(int(n_levels)))
    if dfe_mask is not None:
        system = system._replace(Hb=system.Hb[dfe_mask])

    def flat(w, b):
        return SolvedTaps(w if ffe_mask is None else _on_mask(w, ffe_mask), b if dfe_mask is None else _on_mask(b, dfe_mask))

    if not unit_gain:
        z = np.linalg.solve(system.R - system.Hb.T @ system.Hb, system.h0)
        return flat(level * z, system.Hb @ z)
    held_w = _held(ffe_limits, n_ffe, taps)
    if not constrained:
        solved = mmse_ffe_dfe(*system)
        if held_w or held_b:
            solved = mmse_held_taps(*system, w_held={k: v / level for k, v in held_w.items()}, b_held=held_b)
        w = level * solved.w
        w[list(held_w)] = list(held_w.values())                           # the value itself, with no trip through the level
        return checked(flat(w, solved.b))
    limits = {}
    if ffe_limits is not None:
        lo, hi = ffe_limits if ffe_mask is None else (_limit_at(v, ffe_mask) for v in ffe_limits)
        limits.update(method="constrained", w_min=np.asarray(lo, dtype=float) / level, w_max=np.asarray(hi, dtype=float) / level)
    if dfe_limits is not None:
        lo, hi = dfe_limits if dfe_mask is None else (_limit_at(v, dfe_mask) for v in dfe_limits)
        limits.update(method="constrained", b_min=lo, b_max=hi)
    w, b = mmse_ffe_dfe(system.R, system.h0, system.Hb, **limits)
    return checked(flat(level * w, b))


def _solve_on_basis(p, d_p, n_ffe, cursor, n_dfe, level, n_levels, noise_var_v2, noise_autocorr_v2, ffe_limits, dfe_limits, unit_gain,
                    ffe_mask, dfe_mask, constrained, ffe_basis, dfe_basis) -> SolvedTaps:
    """:func:`solve_taps` on a basis that is not the ideal one: the same MMSE, its normal equations from the
    basis (:mod:`~linkelf.core.signal.dsp.basis`). ``dfe_basis`` None: the ideal feedback. The caller checks the limits."""
    dfe_line = np.arange(n_dfe) if dfe_mask is None else np.flatnonzero(dfe_mask)
    held_b = _held(dfe_limits, n_dfe, dfe_line)
    factor = None
    if dfe_basis is not None:
        shares = np.asarray(dfe_basis.shares, dtype=float)
        if shares.ndim != 2 or shares.shape[1] != n_dfe:
            raise ValueError(f"the DFE basis has {shares.shape[-1] if shares.ndim else 0} columns, one per DFE tap: {n_dfe}")
        if held_b:
            raise ValueError("a DFE tap held at a value (lo == hi) takes the ideal feedback; this DFE's shares are not the identity")
        if constrained and dfe_limits is not None:
            raise ValueError("DFE limits inside the solve (solve_limits='constrained') take the ideal feedback; give 'check'")
        factor = dfe_factor(dfe_basis, dfe_line)
    n_post = n_dfe if factor is None else factor.shares.shape[0]

    def flat(w, b):
        return SolvedTaps(w if ffe_mask is None else _on_mask(w, ffe_mask), b if dfe_mask is None else _on_mask(b, dfe_mask))

    if n_ffe == 0:
        if ffe_basis is not None:
            raise ValueError("an FFE basis is for FFE taps, and n_ffe is 0")
        at = d_p + 1 + np.arange(n_post)
        post = np.where(at < p.size, p[np.minimum(at, p.size - 1)], 0.0)
        return flat(np.zeros(0), factor.taps(factor.transform(post[:, None])[:, 0]) / level)
    if not 0 <= cursor < n_ffe:
        raise ValueError("cursor must be one of the FFE's taps")
    if ffe_mask is not None and not ffe_mask[cursor]:
        raise ValueError("the cursor must be a tap of ffe_mask")
    taps = np.arange(n_ffe) if ffe_mask is None else np.flatnonzero(ffe_mask)
    s2 = pam_symbol_power(n_levels)
    if ffe_basis is None:
        if noise_autocorr_v2 is None:
            rn = np.zeros(n_ffe)
            rn[0] = noise_var_v2
        else:
            rn = np.asarray(noise_autocorr_v2, dtype=float).ravel()[:n_ffe]
            if rn.size < n_ffe:
                raise ValueError(f"noise_autocorr_v2 has {rn.size} lags, the FFE {n_ffe} taps")
        system = mmse_system(p, rn, d_p + cursor, n_post, taps, s2)
    else:
        if np.shape(ffe_basis.responses)[0] != n_ffe or np.shape(ffe_basis.noise_paths)[0] != n_ffe:
            raise ValueError(f"the FFE basis has {np.shape(ffe_basis.responses)[0]} rows and {np.shape(ffe_basis.noise_paths)[0]} noise "
                             f"paths, one per FFE tap: {n_ffe}")
        rn = [noise_var_v2] if noise_autocorr_v2 is None else noise_autocorr_v2
        system = ffe_system(ffe_basis, rn, n_post, s2, taps)
    hb = system.Hb if factor is not None or dfe_mask is None else system.Hb[dfe_mask]
    if factor is not None:
        hb = factor.transform(hb)
    back = (lambda b: b) if factor is None else factor.taps
    if not unit_gain:
        z = np.linalg.solve(system.R - hb.T @ hb, system.h0)
        return flat(level * z, back(hb @ z))
    held_w = _held(ffe_limits, n_ffe, taps)
    if not constrained:
        solved = mmse_ffe_dfe(system.R, system.h0, hb)
        if held_w or held_b:
            solved = mmse_held_taps(system.R, system.h0, hb, w_held={k: v / level for k, v in held_w.items()}, b_held=held_b)
        w = level * solved.w
        w[list(held_w)] = list(held_w.values())
        return flat(w, back(solved.b))
    limits = {}
    if ffe_limits is not None:
        lo, hi = ffe_limits if ffe_mask is None else (_limit_at(v, ffe_mask) for v in ffe_limits)
        limits.update(method="constrained", w_min=np.asarray(lo, dtype=float) / level, w_max=np.asarray(hi, dtype=float) / level)
    if dfe_limits is not None:
        lo, hi = dfe_limits if dfe_mask is None else (_limit_at(v, dfe_mask) for v in dfe_limits)
        limits.update(method="constrained", b_min=lo, b_max=hi)
    w, b = mmse_ffe_dfe(system.R, system.h0, hb, **limits)
    return flat(level * w, back(b))


# ------------------------------------------------------------------ the tap loop

class TapLoop(NamedTuple):
    """State of an equalizer adaptation loop: settings, the newest taps asked for, what it has observed,
    and the taps scheduled for the blocks.

    ``schedule``: ``((apply_from_ui, ffe, dfe), ...)``; ``taps_next``: the next UI :func:`tap_loop_taps`
    hands out; ``next_update``: the absolute UI of the next update. ``x``, ``y``, ``fed`` and ``known`` hold
    the FFE inputs, slicer inputs, decided levels and known levels from their ``*_start`` on, and each
    starts at the index its first row needs. ``fed_back``, aligned with ``fed``: what the DFE multiplied by
    its taps, the decided levels unless it is data-aided."""

    rule: str
    lms_rule: str
    ffe: np.ndarray
    dfe: np.ndarray
    levels_v: np.ndarray
    mu_ffe: float
    mu_dfe: float
    update_ui: int
    latency_ui: int
    ffe_limits: tuple | None
    dfe_limits: tuple | None
    start_ui: int
    freeze_ui: int | None
    anchor_taps: tuple
    anchor_ui: int
    cursor: int
    use_known: bool
    known_delay_ui: int
    fit_ui: int
    n_p: int
    d_p: int
    pulse_v: np.ndarray | None
    samples_per_ui: int
    phase_samples: float
    interp: str
    noise_var_v2: float | None
    use_timing: bool
    timing: np.ndarray
    timing_start: int
    x: np.ndarray
    x_start: int
    y: np.ndarray
    y_start: int
    fed: np.ndarray
    fed_back: np.ndarray
    fed_start: int
    known: np.ndarray
    known_start: int
    next_update: int
    schedule: tuple
    taps_next: int
    ffe_mask: np.ndarray | None = None
    dfe_mask: np.ndarray | None = None
    solve_limits: str = "check"
    compliance: TapLimits | None = None
    violations: tuple = ()                  # (block, tap, updates, worst value, lo, hi), see tap_loop_violations


class TapLoopChunk(NamedTuple):
    """``updates``: one row per update done in the call, ``(ui, mse, *ffe, *dfe)``: the update's symbol index
    n U, the mean square slicer error of its interval, and the taps asked for, which apply from
    ``ui + latency_ui``."""

    updates: np.ndarray
    state: TapLoop


def tap_loop_new(ffe_taps, dfe_taps, levels_v, *, rule="lms", lms_rule="plain", mu_ffe=0.0, mu_dfe=None, update_ui=64,
                 latency_ui=1, ffe_limits=None, dfe_limits=None, start_ui=0, freeze_ui=None, anchor_taps=(), anchor_ui=0,
                 cursor=0, use_known=False, known_delay_ui=0, fit_ui=None, fit_np=None, fit_dp=None, pulse_v=None,
                 samples_per_ui=1, phase_samples=0.0, interp="cubic", noise_var_v2=None, use_timing=False, ffe_mask=None,
                 dfe_mask=None, solve_limits="check", compliance=None):
    """An equalizer adaptation loop at rest, with its first taps.

    Parameters
    ----------
    ffe_taps, dfe_taps : array_like
        First taps of the blocks the loop drives, empty for a block it does not.
    levels_v : array_like
        The slicer's levels, increasing.
    rule : {"lms", "fit", "oracle"}, default "lms"
        ``"lms"``: the mean direction of the interval moves the taps (:func:`lms_update`). ``"fit"``: a pulse
        fit (:func:`linear_fit_pulse`) of the last ``fit_ui`` UIs, then :func:`solve_taps`; on decisions it needs an eye
        open enough to decide on (:class:`~linkelf.engines.adapters.EqualizerAdaptation`, Notes). ``"oracle"``:
        the exact pulse ``pulse_v`` at the sampling phase now (:func:`pulse_at_phase`), then :func:`solve_taps`.
    lms_rule : {"plain", "sign"}, default "plain"
        :func:`lms_direction`; plain is the default.
    mu_ffe, mu_dfe : float
        Step sizes per update, of :func:`lms_update`; ``mu_dfe`` defaults to ``mu_ffe``.
    update_ui : int, default 64
        U: an update every U UI, at the absolute symbol indices n U.
    latency_ui : int, default 1
        L: the taps of the update at n U take effect from UI n U + L.
    ffe_limits, dfe_limits : tuple, optional
        ``(lo, hi)``, scalars or one value per tap. ``lo == hi`` pins a tap. An LMS step stays inside them, a tap's
        range. A solve checks against them and leaves the taps as solved, unless ``solve_limits`` says otherwise.
    solve_limits : {"check", "constrained"}, default "check"
        What the limits do in :func:`solve_taps`. LMS has no solve, so this does not reach it.
    compliance : TapLimits, optional
        What the taps of every update are checked against, in any rule, with nothing moved: the profile's limits
        (:func:`linkelf.profiles.design.tap_limits_from_profile`). ``tap_loop_violations`` reads what was found.
    start_ui : int, default 0
        A mode schedule: updates whose interval starts before this index hold the first taps.
    freeze_ui : int, optional
        A mode schedule: from this index on the loop is Fixed at the taps it reached. It still
        reports the error.
    anchor_taps : sequence of int, default ()
        FFE taps fixed at the value they have at symbol index ``anchor_ui`` (the anchor tap): their
        limits become that value. It is how a Mueller-Mueller CDR keeps a lock point when the other taps
        float.
    anchor_ui : int, default 0
    cursor : int, default 0
        The decision of UI k is the symbol at the FFE's input x[k - cursor]. 0 when no FFE is driven.
    use_known : bool, default False
        Targets from known symbols (the baseline), not from the decisions.
    known_delay_ui : int, default 0
        The known symbol of slicer UI k is symbol k - ``known_delay_ui``.
    fit_ui : int, optional
        ``"fit"``: UIs per fit; default ``update_ui``. The first fit waits for them.
    fit_np, fit_dp : int, optional
        ``"fit"``: N_p and D_p of :func:`linear_fit_pulse`. Defaults: D_p = 2 + the FFE's taps after its cursor;
        N_p = D_p + 1 + ``cursor`` + the DFE's taps + 4. With ``ffe_mask``, N_p reaches past the FFE's last tap
        as well, or the fit would not see what a far bank is there for.
    pulse_v : array_like, optional
        ``"oracle"``: the pulse of :func:`pulse_at_phase`. It does not follow a Live VGA or CTLE.
    samples_per_ui : int, default 1
    phase_samples : float, default 0
    interp : {"cubic", "linear"}, default "cubic"
        ``"oracle"``: as the sampler.
    noise_var_v2 : float, optional
        Noise at the FFE's input for :func:`solve_taps`. Default for a fit: its own error. The oracle needs it.
    use_timing : bool, default False
        ``"oracle"``: the sampling offsets come to :func:`tap_loop_chunk`, and the phase of an update is their
        mean over its interval. False: phase 0.
    ffe_mask, dfe_mask : array_like of bool, optional
        The taps that may move (:func:`~linkelf.core.signal.dsp.taps.tap_mask`), for floating banks, in every rule.
        The first taps must be zero outside them, and stay exactly zero. None: every tap. A fit with a mask has
        to be long enough, ``fit_ui`` >= 2 N_p - 1, or it is refused here: a far bank makes N_p large, and
        without this a fit that could never run would hold the first taps for the whole run.

    Returns
    -------
    TapLoop

    Examples
    --------
    >>> st = tap_loop_new([1.0, 0.0], [0.0], [-1.0, 1.0], mu_ffe=0.01, update_ui=4, latency_ui=2)
    >>> first, ffe, dfe, st = tap_loop_taps(st)
    >>> first, ffe.shape, dfe.shape                # known until the first update (UI 4) takes effect
    (0, (2, 6), (1, 6))
    """
    ffe = np.atleast_1d(np.asarray(ffe_taps, dtype=float)).ravel().copy()
    dfe = np.atleast_1d(np.asarray(dfe_taps, dtype=float)).ravel().copy()
    levels = np.asarray(levels_v, dtype=float).ravel()
    mu_dfe = float(mu_ffe if mu_dfe is None else mu_dfe)
    u, lat = int(update_ui), int(latency_ui)
    if rule not in TAP_RULES:
        raise ValueError(f"rule must be one of {TAP_RULES}")
    if lms_rule not in _RULES:
        raise ValueError(f"lms_rule must be one of {_RULES}")
    if u < 1 or lat < 0:
        raise ValueError("update_ui must be at least 1 and latency_ui not negative")
    if not (mu_ffe >= 0 and mu_dfe >= 0):
        raise ValueError("step sizes must not be negative")
    _rising_levels(levels, least=2)
    if rule == "oracle" and (pulse_v is None or noise_var_v2 is None):
        raise ValueError("the oracle needs the pulse, pulse_v, and the noise at the FFE's input, noise_var_v2")
    if solve_limits not in SOLVE_LIMITS:
        raise ValueError(f"solve_limits must be one of {SOLVE_LIMITS}, not {solve_limits!r}")
    cursor, fit_ui = int(cursor), int(fit_ui or u)
    ffe_mask, dfe_mask = check_tap_mask(ffe, ffe_mask, "ffe_taps"), check_tap_mask(dfe, dfe_mask, "dfe_taps")
    if ffe_mask is not None and not all(ffe_mask[int(i)] for i in anchor_taps):
        raise ValueError("an anchor tap must be a tap of ffe_mask")
    reach = cursor + dfe.size if ffe_mask is None else max(cursor + dfe.size, ffe.size)
    d_p = 2 + max(ffe.size - 1 - cursor, 0) if fit_dp is None else int(fit_dp)
    n_p = d_p + 1 + reach + 4 if fit_np is None else int(fit_np)
    if rule == "fit" and not 0 <= d_p < n_p:
        raise ValueError("fit_dp must satisfy 0 <= fit_dp < fit_np")
    if rule == "fit" and (ffe_mask is not None or dfe_mask is not None) and fit_ui < 2 * n_p - 1:
        raise ValueError(f"a fit of {n_p} UI needs fit_ui of at least {2 * n_p - 1}, not {fit_ui}")
    pad_x = ffe.size + (fit_ui + cursor if rule == "fit" else 0)
    pad_fed = dfe.size + (fit_ui if rule == "fit" else 0)
    return TapLoop(rule, lms_rule, ffe, dfe, levels, float(mu_ffe), mu_dfe, u, lat,
                   None if ffe_limits is None else tuple(ffe_limits), None if dfe_limits is None else tuple(dfe_limits),
                   int(start_ui), None if freeze_ui is None else int(freeze_ui),
                   tuple(int(i) for i in anchor_taps), int(anchor_ui), cursor, bool(use_known),
                   int(known_delay_ui), fit_ui, n_p, d_p, None if pulse_v is None else np.asarray(pulse_v, dtype=float),
                   int(samples_per_ui), float(phase_samples), interp, None if noise_var_v2 is None else float(noise_var_v2),
                   bool(use_timing), np.zeros(0), 0, np.zeros(pad_x), -pad_x, np.zeros(0), 0, np.zeros(pad_fed),
                   np.zeros(pad_fed), -pad_fed, np.zeros(0), 0, u, ((0, ffe, dfe),), 0, ffe_mask, dfe_mask,
                   solve_limits, compliance)


def tap_loop_taps(state, max_ui=None):
    """The taps the loop has decided and not handed out yet.

    Parameters
    ----------
    state : TapLoop
    max_ui : int, optional
        Hand out at most this many.

    Returns
    -------
    tuple
        ``(first_ui, ffe, dfe, state)``: FFE taps, shape (n_ffe, n), and DFE taps, shape (n_dfe, n), of UIs
        ``first_ui`` .., one column per UI, up to the UI before the next update takes effect
        (``next_update + latency_ui``).
    """
    stop = state.next_update + state.latency_ui
    if max_ui is not None:
        stop = min(stop, state.taps_next + int(max_ui))
    first = state.taps_next
    n = max(stop - first, 0)
    starts = np.array([s[0] for s in state.schedule])
    idx = np.searchsorted(starts, first + np.arange(n), side="right") - 1
    ffe = np.array([s[1] for s in state.schedule])[idx].T.reshape(state.ffe.size, n)
    dfe = np.array([s[2] for s in state.schedule])[idx].T.reshape(state.dfe.size, n)
    keep = max(int(np.searchsorted(starts, first + n - 1 if n else first, side="right")) - 1, 0)
    return first, ffe, dfe, state._replace(schedule=state.schedule[keep:], taps_next=first + n)


def tap_loop_violations(state):
    """What the loop's checks have found so far, one record per tap, in order of first finding.

    Parameters
    ----------
    state : TapLoop

    Returns
    -------
    tuple of dict
        ``block``, ``tap``, ``updates``: how many updates left it outside, ``worst``: the value farthest outside, as
        compared, ``lo``, ``hi``. One record per tap and set of limits. Empty when every tap of every update was inside.

    Examples
    --------
    >>> lim = TapLimits(None, None, np.array([-0.2]), np.array([0.2]))
    >>> st = tap_loop_new([], [0.5], [-1.0, 1.0], mu_ffe=0.0, update_ui=2, compliance=lim)
    >>> [(v["block"], v["tap"], v["updates"], v["worst"]) for v in
    ...  tap_loop_violations(tap_loop_chunk(st, [1.0, 1.0], [1, 1], 0).state)]
    [('dfe', 0, 1, 0.5)]
    """
    return tuple(dict(zip(("block", "tap", "updates", "worst", "lo", "hi"), v)) for v in state.violations)


def _tally(seen, found):
    """``seen``, the records of :func:`tap_loop_violations` as tuples, with one update's ``found`` added. A tap against
    two sets of limits, the loop's and the profile's, has a record for each: their values are not on one scale."""
    if not found:
        return seen
    rows = {(v[0], v[1], v[4], v[5]): v for v in seen}

    def past(value, lo, hi):
        return max(lo - value, value - hi)

    for v in found:
        key = (v.block, v.tap, v.lo, v.hi)
        n, worst = 1, v.value
        if key in rows:
            _, _, n, worst, _, _ = rows[key]
            n, worst = n + 1, worst if past(worst, v.lo, v.hi) >= past(v.value, v.lo, v.hi) else v.value
        rows[key] = (v.block, v.tap, n, worst, v.lo, v.hi)
    return tuple(rows.values())


def _found(st, ffe, dfe):
    """The limits one update's taps break: a solve's against the loop's limits, which LMS keeps by itself, and any
    rule's against ``compliance``."""
    v = ()
    if st.rule != "lms" and st.ffe_limits is not None and ffe.size:
        v += tap_violations(ffe, *st.ffe_limits, block="ffe", mask=st.ffe_mask)
    if st.rule != "lms" and st.dfe_limits is not None and dfe.size:
        v += tap_violations(dfe, *st.dfe_limits, block="dfe", mask=st.dfe_mask)
    if st.compliance is not None:
        v += check_tap_limits(st.compliance, ffe, dfe, ffe_mask=st.ffe_mask, dfe_mask=st.dfe_mask)
    return v


def _append(buf, start, values, first, what):
    """``buf`` from absolute index ``start``, continued by ``values`` from ``first``."""
    if int(first) != start + buf.size:
        raise ValueError(f"{what} must continue at UI {start + buf.size}, not {first}")
    return np.r_[buf, values]


def _anchored(st, ffe):
    """``st`` with the anchor taps' limits at their value now."""
    lo, hi = st.ffe_limits or (-np.inf, np.inf)
    lo, hi = (np.array(np.broadcast_to(v, ffe.shape), dtype=float) for v in (lo, hi))
    at = list(st.anchor_taps)
    lo[at], hi[at] = ffe[at], ffe[at]
    return st._replace(ffe_limits=(lo, hi), anchor_taps=())


def _lms_step(st, ffe, dfe, e, x, x_start, fed, fed_start, lo, hi):
    """One LMS step on the UIs ``lo`` .. ``hi`` - 1, whose errors are ``e``."""
    if ffe.size:
        r = sliding_window_view(x[lo - ffe.size + 1 - x_start: hi - x_start], ffe.size)[:, ::-1]
        d = np.mean(lms_direction(e[:, None], r if st.ffe_mask is None else r[:, st.ffe_mask], st.lms_rule), axis=0)
        ffe = _update(ffe, d, st.mu_ffe, st.ffe_limits or (-np.inf, np.inf), st.ffe_mask)
    if dfe.size:
        r = sliding_window_view(fed[lo - dfe.size - fed_start: hi - 1 - fed_start], dfe.size)[:, ::-1]
        d = np.mean(lms_direction(e[:, None], -(r if st.dfe_mask is None else r[:, st.dfe_mask]), st.lms_rule), axis=0)
        dfe = _update(dfe, d, st.mu_dfe, st.dfe_limits or (-np.inf, np.inf), st.dfe_mask)
    return ffe, dfe


def _solved(st, ffe, dfe, pulse, d_p, noise_var):
    """The taps of a solve, or the taps there are when it has no answer (a singular system, limits nothing fits)."""
    try:
        s = solve_taps(pulse, d_p, st.ffe.size, st.cursor, st.dfe.size, st.levels_v[-1], st.levels_v.size,
                       noise_var_v2=noise_var, ffe_limits=st.ffe_limits if st.ffe.size else None,
                       dfe_limits=st.dfe_limits if st.dfe.size else None, ffe_mask=st.ffe_mask, dfe_mask=st.dfe_mask,
                       solve_limits=st.solve_limits)
    except np.linalg.LinAlgError:
        return ffe, dfe
    return (s.ffe, s.dfe) if np.all(np.isfinite(s.ffe)) and np.all(np.isfinite(s.dfe)) else (ffe, dfe)


def tap_loop_chunk(state, y, symbols, first_ui, x=None, x_first_ui=None, known=None, known_first_ui=None, timing=None,
                   timing_first_ui=None, fed_symbols=None):
    """Add what the loop observes and run every update it completes.

    Parameters
    ----------
    state : TapLoop
    y : array_like
        Slicer inputs of UIs ``first_ui`` ...
    symbols : array_like of int
        Decisions aligned with ``y``.
    first_ui : int
        Absolute index of ``y[0]``, the next one after the previous call.
    x : array_like, optional
        The FFE's inputs from UI ``x_first_ui``; with no FFE driven, the DFE's inputs. Needed by a driven
        FFE and by a fit.
    x_first_ui : int, optional
    known : array_like of int, optional
        Known symbols from symbol ``known_first_ui``, with ``use_known``.
    known_first_ui : int, optional
    timing : array_like, optional
        The sampling offsets from UI ``timing_first_ui``, in UI, with ``use_timing``.
    timing_first_ui : int, optional
    fed_symbols : array_like of int, optional
        What the DFE fed back for these UIs when it is data-aided, aligned with ``y``, negative where it fed
        back nothing (:func:`~linkelf.core.signal.dsp.detection.dfe_chunk`). Default: ``symbols``.

    Returns
    -------
    TapLoopChunk

    Notes
    -----
    An update waits until everything it reads has arrived, so the taps depend on absolute indices only:
    any cut of the inputs gives the same result to the last bit. The error is the target minus the slicer
    input. The DFE taps' regressor is what they multiplied, in either error mode: the decided levels, or
    ``fed_symbols`` from a data-aided DFE.

    A fit that the data cannot support (too few UIs so far, symbols that do not tell the UIs apart) holds
    the taps, and so does a solve with no answer.

    Examples
    --------
    One FFE tap towards level 1, from x = 0.5 and a slicer input of 0.25:

    >>> st = tap_loop_new([0.5], [], [-1.0, 1.0], mu_ffe=1.0, update_ui=2)
    >>> r = tap_loop_chunk(st, [0.25, 0.25], [1, 1], 0, x=[0.5, 0.5], x_first_ui=0)
    >>> r.updates.tolist()                              # (ui, mse, tap): 0.5 + 1 * 0.75 * 0.5
    [[2.0, 0.5625, 0.875]]
    """
    st = state
    y = np.asarray(y, dtype=float).ravel()
    s = np.asarray(symbols).ravel().astype(np.int64)
    if s.size != y.size:
        raise ValueError("symbols must align with y")
    y_buf, y_start, fed, fed_start, x_buf, x_start = st.y, st.y_start, st.fed, st.fed_start, st.x, st.x_start
    fed_back = st.fed_back
    k_buf, k_start = st.known, st.known_start
    t_buf, t_start = st.timing, st.timing_start
    if y.size:
        y_buf = _append(y_buf, y_start, y, first_ui, "slicer inputs")
        fed = np.r_[fed, st.levels_v[s]]
        if fed_symbols is None:
            fed_back = np.r_[fed_back, st.levels_v[s]]
        else:
            f = np.asarray(fed_symbols).ravel().astype(np.int64)
            fed_back = np.r_[fed_back, np.where(f >= 0, st.levels_v[f], 0.0)]
    if x is not None and np.size(x):
        x_buf = _append(x_buf, x_start, np.asarray(x, dtype=float).ravel(), x_first_ui, "inputs")
    if known is not None and np.size(known):
        k_start = int(known_first_ui) if not k_buf.size else k_start
        k_buf = _append(k_buf, k_start, st.levels_v[np.asarray(known).ravel().astype(np.int64)], known_first_ui,
                        "known symbols")
    if timing is not None and np.size(timing):
        t_buf = _append(t_buf, t_start, np.asarray(timing, dtype=float).ravel(), timing_first_ui, "sampling offsets")
    ffe, dfe = st.ffe, st.dfe
    fit = st.rule == "fit"
    needs_x = ffe.size > 0 or fit
    u, lat, kd = st.update_ui, st.latency_ui, st.known_delay_ui if st.use_known else 0
    keep = st.fit_ui if fit else 0
    sched, rows = list(st.schedule), []
    nxt, seen = st.next_update, st.violations
    while (y_start + y_buf.size >= nxt and (not needs_x or x_start + x_buf.size >= nxt)
           and (not st.use_known or k_start + k_buf.size >= nxt - kd)
           and (not st.use_timing or t_start + t_buf.size >= nxt)):
        if st.anchor_taps and nxt >= st.anchor_ui:
            st = _anchored(st, ffe)
        lo, hi = max(nxt - u, kd), nxt
        e = np.zeros(0)
        if lo < hi:                                                       # UIs before the first known symbol have no error
            e = (k_buf[lo - kd - k_start: hi - kd - k_start] if st.use_known else fed[lo - fed_start: hi - fed_start]) \
                - y_buf[lo - y_start: hi - y_start]
        running = lo < hi and nxt - u >= st.start_ui and (st.freeze_ui is None or nxt < st.freeze_ui)
        if running and st.rule == "lms":
            ffe, dfe = _lms_step(st, ffe, dfe, e, x_buf, x_start, fed_back, fed_start, lo, hi)
        elif running and fit and nxt >= st.fit_ui:
            a, b = max(nxt - st.fit_ui, kd), nxt
            t = k_buf[a - kd - k_start: b - kd - k_start] if st.use_known else fed[a - fed_start: b - fed_start]
            try:
                r = linear_fit_pulse(x_buf[a - st.cursor - x_start: b - st.cursor - x_start], t / st.levels_v[-1], 1,
                                     st.n_p, st.d_p)
            except ValueError:
                r = None
            if r is not None:
                ffe, dfe = _solved(st, ffe, dfe, r.pulse, st.d_p,
                                   float(r.error_rms) ** 2 if st.noise_var_v2 is None else st.noise_var_v2)
        elif running and st.rule == "oracle":
            m = st.samples_per_ui
            d_p = int(np.ceil(st.phase_samples / m)) + 1                  # the whole pulse
            n_p = d_p + int(np.ceil(st.pulse_v.size / m)) + 1
            phase = float(np.mean(t_buf[nxt - u - t_start: nxt - t_start])) if st.use_timing else 0.0
            ffe, dfe = _solved(st, ffe, dfe, pulse_at_phase(st.pulse_v, m, st.phase_samples, n_p, d_p, phase, st.interp), d_p,
                               st.noise_var_v2)
        if running:
            seen = _tally(seen, _found(st, ffe, dfe))
        sched.append((nxt + lat, ffe, dfe))
        rows.append((nxt, float(np.mean(e**2)) if e.size else np.nan, *ffe, *dfe))
        nxt += u
        a = max(nxt - u - dfe.size - keep, fed_start)                     # what the next update reads, and no more
        fed, fed_back, fed_start = fed[a - fed_start:], fed_back[a - fed_start:], a
        a = max(nxt - u - ffe.size - keep - st.cursor, x_start)
        x_buf, x_start = x_buf[a - x_start:], a
        a = nxt - u
        y_buf, y_start = y_buf[a - y_start:], a
        a = max(nxt - u - keep - kd, k_start)
        k_buf, k_start = k_buf[a - k_start:], a
        a = max(nxt - u, t_start)
        t_buf, t_start = t_buf[a - t_start:], a
    new = st._replace(ffe=ffe, dfe=dfe, x=x_buf, x_start=x_start, y=y_buf, y_start=y_start, fed=fed, fed_back=fed_back,
                      fed_start=fed_start,
                      known=k_buf, known_start=k_start, timing=t_buf, timing_start=t_start, next_update=nxt,
                      schedule=tuple(sched), violations=seen)
    return TapLoopChunk(np.array(rows, dtype=float).reshape(-1, 2 + ffe.size + dfe.size), new)


# ------------------------------------------------------------------ the CTLE's slow loop

class CtleLoop(NamedTuple):
    """State of a CTLE adaptation loop: settings, the search, the squared errors of the window in progress, and
    the settings scheduled for the block.

    ``index``: the newest setting asked for; ``direction``: of the next step; ``last``: the metric of the update
    before; ``err2`` holds the squared slicer errors from ``err2_start``; ``next_input``: the next UI expected;
    ``schedule``: ``((apply_from_ui, index), ...)``; ``settings_next``: the next UI :func:`ctle_loop_settings`
    hands out."""

    levels_v: np.ndarray
    n_settings: int
    step: int
    update_ui: int
    latency_ui: int
    measure_ui: int
    start_ui: int
    freeze_ui: int | None
    index: int
    direction: int
    last: float | None
    err2: np.ndarray
    err2_start: int
    next_input: int
    next_update: int
    schedule: tuple
    settings_next: int


class CtleLoopChunk(NamedTuple):
    """``updates``: one row per update done in the call, ``(ui, metric, index)``: the update's symbol index n U, the
    mean square slicer error measured before it, and the setting asked for, which applies from
    ``ui + latency_ui``."""

    updates: np.ndarray
    state: CtleLoop


def ctle_loop_new(index0, n_settings, levels_v, *, update_ui=65536, latency_ui=256, measure_ui=None, step=1, direction=1,
                  start_ui=0, freeze_ui=None):
    """A CTLE adaptation loop at its first setting.

    The metric is one number, the **slicer error**: the mean square of (slicer input minus decided level) over
    the last ``measure_ui`` UI of an interval. Smaller is better, and it counts everything the equalizers could
    not fix, noise included. The rule is a descent with no target to choose: every interval the setting moves
    one ``step``; if the metric got worse than at the update before, the direction turns. So the setting walks
    to the minimum and then stays around it: from the minimum m it goes m + 1, m, m - 1, m, and a frozen loop
    (``freeze_ui``) holds a setting within one step of m.

    Parameters
    ----------
    index0 : int
        First setting.
    n_settings : int
    levels_v : array_like
        The slicer's levels, increasing.
    update_ui : int, default 65536
        U. It must leave the FFE and DFE time to settle after each step: this loop reads what they leave.
    latency_ui : int, default 256
        L: the setting of the update at n U takes effect from UI n U + L.
    measure_ui : int, optional
        UIs measured before each update, so the equalizers' settling after a step stays out. Default U / 4; at
        most U - L, so one setting is measured.
    step : int, default 1
        Settings per move.
    direction : {1, -1}, default 1
        Of the first move.
    start_ui : int, default 0
        A mode schedule: updates before this index hold the setting.
    freeze_ui : int, optional
        A mode schedule: from this index on the loop is Fixed at the setting reached.

    Returns
    -------
    CtleLoop

    Examples
    --------
    >>> st = ctle_loop_new(1, 4, [-1.0, 1.0], update_ui=8, latency_ui=2)
    >>> first, s, st = ctle_loop_settings(st)
    >>> first, s.tolist()                          # known until the first update (UI 8) takes effect
    (0, [1, 1, 1, 1, 1, 1, 1, 1, 1, 1])
    """
    u, lat = int(update_ui), int(latency_ui)
    measure = int(u // 4 if measure_ui is None else measure_ui)
    levels = np.asarray(levels_v, dtype=float).ravel()
    if u < 1 or lat < 0:
        raise ValueError("update_ui must be at least 1 and latency_ui not negative")
    if not 1 <= measure <= u - lat:
        raise ValueError("measure_ui must be between 1 and update_ui - latency_ui")
    if int(direction) not in (1, -1) or int(step) < 1:
        raise ValueError("direction must be 1 or -1, and step at least 1")
    if not 0 <= int(index0) < int(n_settings):
        raise ValueError("index0 must be one of the settings")
    _rising_levels(levels, least=2)
    return CtleLoop(levels, int(n_settings), int(step), u, lat, measure, int(start_ui),
                    None if freeze_ui is None else int(freeze_ui), int(index0), int(direction), None, np.zeros(0), 0, 0, u,
                    ((0, int(index0)),), 0)


def ctle_loop_settings(state, max_ui=None):
    """The settings the loop has decided and not handed out yet.

    Parameters
    ----------
    state : CtleLoop
    max_ui : int, optional
        Hand out at most this many.

    Returns
    -------
    tuple
        ``(first_ui, indices, state)``: one setting per UI from ``first_ui``, up to the UI before the next update
        takes effect (``next_update + latency_ui``).
    """
    stop = state.next_update + state.latency_ui
    if max_ui is not None:
        stop = min(stop, state.settings_next + int(max_ui))
    first = state.settings_next
    n = max(stop - first, 0)
    starts = np.array([s for s, _ in state.schedule])
    values = np.array([v for _, v in state.schedule], dtype=np.int64)
    which = values[np.searchsorted(starts, first + np.arange(n), side="right") - 1]
    keep = max(int(np.searchsorted(starts, first + n - 1 if n else first, side="right")) - 1, 0)
    return first, which, state._replace(schedule=state.schedule[keep:], settings_next=first + n)


def ctle_loop_chunk(state, y, symbols, first_ui):
    """Add slicer inputs and decisions and run every update they complete.

    Parameters
    ----------
    state : CtleLoop
    y : array_like
        Slicer inputs of UIs ``first_ui`` ...
    symbols : array_like of int
        Decisions aligned with ``y``.
    first_ui : int
        Absolute index of ``y[0]``, the next one after the previous call.

    Returns
    -------
    CtleLoopChunk

    Examples
    --------
    Three updates of a metric that falls and then rises: the second keeps going, the third turns back.

    >>> st = ctle_loop_new(1, 5, [-1.0, 1.0], update_ui=2, latency_ui=0, measure_ui=2)
    >>> r = ctle_loop_chunk(st, [1.4, 1.4, 1.2, 1.2, 1.3, 1.3], [1] * 6, 0)
    >>> r.updates.round(3).tolist()                     # (ui, metric, index)
    [[2.0, 0.16, 2.0], [4.0, 0.04, 3.0], [6.0, 0.09, 2.0]]
    """
    st = state
    y = np.asarray(y, dtype=float).ravel()
    s = np.asarray(symbols).ravel().astype(np.int64)
    if s.size != y.size:
        raise ValueError("symbols must align with y")
    if y.size and int(first_ui) != st.next_input:
        raise ValueError(f"slicer inputs must continue at UI {st.next_input}, not {first_ui}")
    buf, start = np.r_[st.err2, (y - st.levels_v[s]) ** 2], st.err2_start
    end = st.next_input + y.size
    u, lat, measure = st.update_ui, st.latency_ui, st.measure_ui
    index, direction, last, nxt = st.index, st.direction, st.last, st.next_update
    sched, rows = list(st.schedule), []
    while end >= nxt:
        metric = float(np.mean(buf[nxt - measure - start: nxt - start]))
        if nxt - u >= st.start_ui and (st.freeze_ui is None or nxt < st.freeze_ui):
            if last is not None and metric > last:
                direction = -direction
            if not 0 <= index + direction * st.step < st.n_settings:      # the end of the table turns it too
                direction = -direction
            index = int(np.clip(index + direction * st.step, 0, st.n_settings - 1))
            last = metric
        sched.append((nxt + lat, index))
        rows.append((nxt, metric, index))
        nxt += u
    a = max(nxt - measure, start)                                         # only the window of the next update
    a = min(a, end)
    return CtleLoopChunk(np.array(rows, dtype=float).reshape(-1, 3),
                         st._replace(index=index, direction=direction, last=last, err2=buf[a - start:], err2_start=a,
                                     next_input=end, next_update=nxt, schedule=tuple(sched)))
