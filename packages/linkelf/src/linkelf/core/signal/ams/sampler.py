"""Sampling a waveform with timing offsets: one sample per UI at a fixed instant, plus a timing offset per UI.

The sampler takes the waveform at ``k * samples_per_ui + phase_samples`` (CDR "fixed" mode) plus the
timing offset of each UI (Rx jitter), interpolated between grid samples, and emits each UI as soon as the
samples it needs have arrived.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp.detection import _interpolate

__all__ = ["Sampler", "SamplerChunk", "sampler_new", "sampler_chunk"]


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
