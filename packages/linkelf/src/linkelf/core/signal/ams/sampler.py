"""Sampling a waveform with timing offsets, and the slicer's comparators with their offsets.

The sampler takes the waveform at ``k * samples_per_ui + phase_samples`` (CDR "fixed" mode) plus the
timing offset of each UI (Rx jitter), interpolated between grid samples, and emits each UI as soon as the
samples it needs have arrived.

The comparators that decide each sample: a slicer of ``n`` levels is ``n - 1`` comparators, one per
threshold, in each of one or more interleaved groups (a half-rate receiver has two, UI k going to group k mod 2). Each
comparator has its own input-referred offset, what calibration leaves of its mismatch
(:func:`~linkelf.core.noise.streams.slicer_offset_draw`), and resolves an input within its minimum overdrive of its threshold at
random, a fair coin, as a latch with too little input is as likely to fall either way. The decision is the count of comparators
that read high (a thermometer code, so a comparator out of order costs one level, not a jump). :func:`offset_decisions` decides
samples; :func:`offset_dfe_chunk` is the decision feedback equalizer of
:func:`~linkelf.core.signal.dsp.detection.dfe_chunk` deciding with them. The budget a slicer's input must clear,
``Q(BER) sigma + |offset| + overdrive`` from each level to its threshold, is :func:`slicer_budget_v`, and an offset's optical
power penalty :func:`offset_power_penalty_db`.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from scipy.special import erfcinv

from linkelf.core.signal.dsp.detection import Dfe, DfeChunk, _interpolate

__all__ = ["Sampler", "SamplerChunk", "sampler_new", "sampler_chunk", "SlicerOffsets", "slicer_offsets", "offset_decisions",
           "offset_dfe_chunk", "slicer_budget_v", "offset_power_penalty_db", "track_coefficients"]


_SUPPORT = {"linear": (0, 1), "cubic": (1, 2)}      # grid samples needed before / after floor(t)


class Sampler(NamedTuple):
    """State of a sampler: settings, the waveform still needed (``buffer`` from absolute sample
    ``buffer_start``), the next UI to emit and the timing offsets received but not used yet."""

    samples_per_ui: int
    phase_samples: float
    interp: str
    max_offset_ui: float
    buffer: np.ndarray
    buffer_start: int
    next_ui: int
    timing_ui: np.ndarray
    uses_timing: bool


class SamplerChunk(NamedTuple):
    samples: np.ndarray
    first_ui: int
    state: Sampler


def sampler_new(samples_per_ui, phase_samples, *, interp="cubic", max_offset_ui=0.0):
    """A sampler at rest (the waveform is zero before the run starts).

    Parameters
    ----------
    samples_per_ui : int
        Samples per UI of the waveform.
    phase_samples : float
        Sampling instant of UI 0, in samples from the start of the waveform (may be fractional and
        more than one UI: it is the cursor position of the pulse response, channel delay included).
    interp : {"cubic", "linear"}, default "cubic"
        Interpolation between grid samples: 4-point Lagrange or linear. Integer instants without
        offsets return grid samples exactly with either. Between samples either is a filter on the
        waveform, noise included: a noise white to half the sample rate keeps the sum of the squared
        weights of its variance, 0.641 (cubic) or 0.5 (linear) half-way between samples, 0.776 or
        0.667 over an instant anywhere between them; a noise band-limited to f_b / 2 keeps nearly all.
    max_offset_ui : float, default 0
        Largest |timing offset| expected, in UI. Zero: no timing input. Otherwise every
        :func:`sampler_chunk` call may bring offsets, one per UI from UI 0 on, and the sampler
        waits for both the offset and the samples it needs.

    Returns
    -------
    Sampler

    Examples
    --------
    >>> st = sampler_new(4, 1)
    >>> sampler_chunk(st, np.arange(12.0)).samples.tolist()
    [1.0, 5.0, 9.0]
    """
    if interp not in _SUPPORT:
        raise ValueError('interp must be "cubic" or "linear"')
    if phase_samples < 0 or max_offset_ui < 0:
        raise ValueError("phase_samples and max_offset_ui must be >= 0")
    m = int(samples_per_ui)
    before = _SUPPORT[interp][0] + int(np.ceil(max_offset_ui * m)) + 1
    return Sampler(m, float(phase_samples), interp, float(max_offset_ui), np.zeros(before), -before, 0,
                   np.zeros(0), max_offset_ui > 0)


def sampler_chunk(state, waveform, timing_ui=None):
    """Samples of every UI that one more chunk of waveform (and timing offsets) completes.

    Parameters
    ----------
    state : Sampler
        From :func:`sampler_new` or the previous call.
    waveform : array_like
        The next waveform samples (any number).
    timing_ui : array_like, optional
        The next timing offsets, one per UI, in UI (positive: later); needed when the sampler was
        made with ``max_offset_ui > 0``, refused otherwise.

    Returns
    -------
    SamplerChunk
        ``samples`` of UIs ``first_ui`` .. ``first_ui + len(samples) - 1`` (possibly none) and the
        ``state``. Concatenated over calls, the samples do not depend on the chunk sizes.

    Raises
    ------
    ValueError
        When an offset exceeds ``max_offset_ui``, or offsets come for a sampler without timing.

    Examples
    --------
    Sampling a ramp 0.25 UI late, 4 samples per UI, phase 1 sample:

    >>> st = sampler_new(4, 1, interp="linear", max_offset_ui=0.5)
    >>> a = sampler_chunk(st, np.arange(6.0), [0.25, 0.25])
    >>> b = sampler_chunk(a.state, np.arange(6.0, 12.0), [0.25])
    >>> a.samples.tolist(), a.first_ui, b.samples.tolist(), b.first_ui
    ([2.0], 0, [6.0], 1)
    """
    m = state.samples_per_ui
    waveform = np.asarray(waveform, dtype=float).ravel()
    if timing_ui is not None and not state.uses_timing:
        raise ValueError("this sampler takes no timing offsets (make it with max_offset_ui > 0)")
    timing = state.timing_ui
    if timing_ui is not None:
        t = np.asarray(timing_ui, dtype=float).ravel()
        if t.size and np.max(np.abs(t)) > state.max_offset_ui + 1e-15:
            raise ValueError(f"timing offset {np.max(np.abs(t)):.4g} UI exceeds max_offset_ui "
                             f"{state.max_offset_ui:.4g}")
        timing = np.r_[timing, t]
    buffer = np.r_[state.buffer, waveform]
    end = state.buffer_start + buffer.size                      # absolute index after the last sample
    reach = state.max_offset_ui * m
    after = _SUPPORT[state.interp][1]
    # UI k is complete when floor(k m + phase + reach) + after < end
    n_ready = int(np.floor((end - 1 - after - reach - state.phase_samples) / m)) + 1 - state.next_ui
    n_ready = max(n_ready, 0)
    if state.uses_timing:
        n_ready = min(n_ready, timing.size)
    k = state.next_ui + np.arange(n_ready)
    tau = timing[:n_ready] if state.uses_timing else 0.0
    pos = k * m + state.phase_samples + tau * m
    samples = _interpolate(buffer, pos, state.buffer_start, state.interp) if n_ready else np.zeros(0)
    next_ui = state.next_ui + n_ready
    keep_from = int(np.floor(next_ui * m + state.phase_samples - reach)) - _SUPPORT[state.interp][0] - 1
    drop = min(max(keep_from - state.buffer_start, 0), buffer.size)
    new = state._replace(buffer=buffer[drop:], buffer_start=state.buffer_start + drop, next_ui=next_ui,
                         timing_ui=timing[n_ready:] if state.uses_timing else timing)
    return SamplerChunk(samples, state.next_ui, new)


def track_coefficients(bandwidth_hz, sample_rate_hz) -> tuple:
    """``(b, a)`` of a track-and-hold's track response on the sample grid: one pole at ``bandwidth_hz``, by the bilinear transform with
    the bandwidth held (-3 dB at it exactly), for :func:`scipy.signal.lfilter`.

    The held sample is the tracked waveform at the hold instant, so the response a lane's bandwidth gives is this pole ahead of an ideal
    sampler: at frequency f a gain 1 / sqrt(1 + (f / B)^2) and a phase -atan(f / B).

    Examples
    --------
    >>> b, a = track_coefficients(20e9, 100e9)
    >>> z = np.exp(-2j * np.pi * 20 / 100)                                    # at 20 GHz
    >>> round(float(abs((b[0] + b[1] * z) / (a[0] + a[1] * z))), 6)
    0.707107
    """
    B, fs = float(bandwidth_hz), float(sample_rate_hz)
    if not 0 < B < fs / 2:
        raise ValueError(f"a track bandwidth lies between 0 and half the sample rate ({fs / 2:.4g} Hz), not {B:.4g} Hz")
    k = np.tan(np.pi * B / fs)
    return np.array([k, k]) / (1 + k), np.array([1.0, (k - 1) / (1 + k)])


# ------------------------------------------------------------------ the slicer's comparators

class SlicerOffsets(NamedTuple):
    """The comparators of a slicer: each one's input-referred offset, rows the interleaved groups and columns the thresholds,
    and the minimum overdrive within which a comparator resolves at random."""

    offsets_v: np.ndarray       # (n_interleave, n_thresholds), V
    min_overdrive_v: float


def slicer_offsets(offsets_v, n_thresholds, *, min_overdrive_v=0.0) -> SlicerOffsets:
    """A :class:`SlicerOffsets`, its offsets checked against the slicer's thresholds.

    Parameters
    ----------
    offsets_v : array_like
        A row per interleaved group, a column per threshold; a flat sequence of ``n_thresholds`` is one group.
    n_thresholds : int
        The slicer's levels less one.
    min_overdrive_v : float, default 0

    Raises
    ------
    ValueError
        Offsets of another shape, a value that is not finite, or a negative overdrive.

    Examples
    --------
    >>> slicer_offsets([[1e-3], [-2e-3]], 1).offsets_v.shape
    (2, 1)
    """
    o = np.asarray(offsets_v, dtype=float)
    n_t = int(n_thresholds)
    if o.ndim == 1:
        o = o.reshape(1, -1)
    if o.ndim != 2 or o.shape[1] != n_t or o.shape[0] < 1:
        raise ValueError(f"slicer offsets are a row per interleaved group of {n_t} (one per threshold), not shape {np.shape(offsets_v)}")
    if not np.all(np.isfinite(o)):
        raise ValueError("slicer offsets must be finite")
    if not float(min_overdrive_v) >= 0.0:
        raise ValueError(f"min_overdrive_v must be 0 or more, not {min_overdrive_v!r}")
    return SlicerOffsets(o, float(min_overdrive_v))


def offset_decisions(y, first_ui, thresholds_v, offsets: SlicerOffsets, coins=None) -> np.ndarray:
    """The slicer's decisions on samples ``y`` of UIs ``first_ui`` on, each comparator with its own offset.

    UI k goes to group ``k mod n_interleave``; its comparator j reads high when ``y >= thresholds_v[j] + offset`` (a value on the
    shifted threshold goes up, as :func:`~linkelf.core.signal.dsp.detection.slicer`'s), and, within ``min_overdrive_v`` of it,
    as the coin says. The decision is the count of comparators that read high.

    Parameters
    ----------
    y : array_like
        One sample per UI.
    first_ui : int
        The UI of ``y[0]``.
    thresholds_v : array_like
        The slicer's thresholds, increasing.
    offsets : SlicerOffsets
    coins : array_like, optional
        0 or 1 per UI and comparator, shape (len(y), n_thresholds); needed when ``min_overdrive_v`` is above 0.

    Returns
    -------
    numpy.ndarray
        Symbols (int64).

    Examples
    --------
    A comparator 0.1 V high moves its decision up only for the group it belongs to:

    >>> o = slicer_offsets([[0.0], [0.1]], 1)
    >>> offset_decisions([0.05, 0.05, 0.05, 0.05], 0, [0.0], o).tolist()
    [1, 0, 1, 0]
    """
    y = np.asarray(y, dtype=float).ravel()
    t = np.asarray(thresholds_v, dtype=float).ravel()
    o = offsets.offsets_v
    if o.shape[1] != t.size:
        raise ValueError(f"{t.size} thresholds take offsets with {t.size} columns, not {o.shape[1]}")
    phase = (int(first_ui) + np.arange(y.size)) % o.shape[0]
    diff = y[:, None] - (t[None, :] + o[phase])
    high = diff >= 0.0
    if offsets.min_overdrive_v > 0.0:
        if coins is None:
            raise ValueError("a minimum overdrive above 0 needs the coins of the comparators it leaves undecided")
        c = np.asarray(coins).reshape(y.size, t.size)
        near = np.abs(diff) < offsets.min_overdrive_v
        high = np.where(near, c > 0.5, high)
    return high.sum(axis=1).astype(np.int64)


def offset_dfe_chunk(state: Dfe, x, first_ui, offsets: SlicerOffsets, *, coins=None, known_symbols=None) -> DfeChunk:
    """:func:`~linkelf.core.signal.dsp.detection.dfe_chunk` with the slicer's comparators and their offsets.

    The feedback is the DFE's, ``y[k] = x[k] - sum_j b[j] a[k - 1 - j]``, with the decided level fed back (or, given
    ``known_symbols``, the transmitted one, no error propagation); each ``y[k]`` is decided by :func:`offset_decisions` at its UI.
    Taps that change per UI are not taken. The state's thresholds, or the midpoints of its levels, are the comparators' nominal
    thresholds. Chunks of any size give the same result as one call, given the same coins per UI.

    Parameters
    ----------
    state : Dfe
        From :func:`~linkelf.core.signal.dsp.detection.dfe_new` or the previous call.
    x : array_like
        Samples before feedback, one per UI.
    first_ui : int
        The UI of ``x[0]``, which sets each sample's group.
    offsets : SlicerOffsets
    coins : array_like, optional
        As :func:`offset_decisions`'s.
    known_symbols : array_like of int, optional
        Data-aided feedback; a negative entry feeds back nothing.

    Returns
    -------
    DfeChunk

    Examples
    --------
    With no offset it decides as the DFE does:

    >>> from linkelf.core.signal.dsp.detection import dfe_chunk, dfe_new
    >>> a = np.array([1.0, -1.0, -1.0, 1.0])
    >>> x = a + 0.4 * np.r_[0.0, a[:-1]]
    >>> d = dfe_new([0.4], [-1.0, 1.0])
    >>> offset_dfe_chunk(d, x, 0, slicer_offsets([0.0], 1)).symbols.tolist() == dfe_chunk(d, x).symbols.tolist()
    True
    """
    x = np.asarray(x, dtype=float).ravel()
    levels = state.levels_v
    t = 0.5 * (levels[1:] + levels[:-1]) if state.thresholds_v is None else np.asarray(state.thresholds_v, dtype=float)
    n_taps = state.taps.size
    c = None if coins is None else np.asarray(coins).reshape(x.size, t.size)
    if known_symbols is not None:
        known = np.asarray(known_symbols).ravel().astype(np.int64)
        if known.size != x.size:
            raise ValueError("known_symbols must align with x")
        fed = np.where(known >= 0, levels[known], 0.0)
        full = np.r_[state.history_v[::-1], fed]                       # oldest first
        feedback = np.convolve(full, np.r_[0.0, state.taps])[n_taps: n_taps + x.size] if n_taps else np.zeros(x.size)
        y = x - feedback
        return DfeChunk(y, offset_decisions(y, first_ui, t, offsets, c), state._replace(history_v=full[::-1][:n_taps]))
    if not n_taps:
        return DfeChunk(x.copy(), offset_decisions(x, first_ui, t, offsets, c), state)
    b, h = state.taps.tolist(), state.history_v.tolist()
    lv = levels.tolist()
    y = np.empty(x.size)
    symbols = np.empty(x.size, dtype=np.int64)
    for k, xk in enumerate(x.tolist()):
        yk = xk - sum(bj * hj for bj, hj in zip(b, h))
        s = int(offset_decisions([yk], int(first_ui) + k, t, offsets, None if c is None else c[k:k + 1])[0])
        y[k], symbols[k] = yk, s
        h = [lv[s]] + h[:-1]
    return DfeChunk(y, symbols, state._replace(history_v=np.array(h, dtype=float)))


def slicer_budget_v(sigma_v, ber, *, offset_v=0.0, min_overdrive_v=0.0) -> float:
    """The distance a level must keep from its threshold for a slicer to reach ``ber``: ``Q(ber) sigma + |offset| + overdrive``.

    The decision element's swing as the optical receiver literature budgets it (the noise's Q multiple, the residual offset,
    the least input a latch resolves): the near side of an offset threshold meets the BER alone, so the far side's lower error
    is left as margin.

    Parameters
    ----------
    sigma_v : float
        The RMS noise at the slicer, all of it referred there.
    ber : float
    offset_v, min_overdrive_v : float, default 0

    Examples
    --------
    An integrating receiver's budget, 1.59 mV of noise and 1.15 + 0.6 mV of offsets at 1e-10: about 11.9 mV.

    >>> round(slicer_budget_v(1.59e-3, 1e-10, offset_v=1.15e-3 + 0.6e-3) * 1e3, 1)
    11.9
    """
    q = float(np.sqrt(2.0) * erfcinv(2.0 * float(ber)))
    return float(q * float(sigma_v) + abs(float(offset_v)) + float(min_overdrive_v))


def offset_power_penalty_db(offset_v, sigma_v, ber) -> float:
    """The optical power penalty of a slicer offset: ``10 log10(1 + |offset| / (Q(ber) sigma))``, the swing the offset adds
    to the noise's ``Q sigma`` (:func:`slicer_budget_v`), in optical dB (the swing follows the optical power).

    Examples
    --------
    1 mV of offset with 1 mV of noise at 1e-12; and the offset that costs 0.1 dB there, in mV:

    >>> round(offset_power_penalty_db(1e-3, 1e-3, 1e-12), 3), round(offset_power_penalty_db(0.164e-3, 1e-3, 1e-12), 3)
    (0.577, 0.1)
    """
    q = float(np.sqrt(2.0) * erfcinv(2.0 * float(ber)))
    return float(10.0 * np.log10(1.0 + abs(float(offset_v)) / (q * float(sigma_v))))
