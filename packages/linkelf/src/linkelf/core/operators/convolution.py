"""Convolution: the process view of a long FIR (overlap-save, any chunk size, zero latency).

A linear block with a long impulse response (a channel) filters a stream chunk by chunk: the plan
(:func:`overlap_save_plan`) holds the transformed taps once, and :func:`overlap_save_chunk` filters
one chunk of any length, carrying the last ``len(h) - 1`` inputs as state. Concatenated outputs equal
one full convolution truncated to the input length.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.fft import next_fast_len

from linkelf.core.operators.filters import FilterChunk

__all__ = ["OverlapSavePlan", "overlap_save_plan", "overlap_save_init", "overlap_save_chunk"]


class OverlapSavePlan(NamedTuple):
    h_fft: np.ndarray
    nfft: int
    block_len: int
    n_taps: int


def overlap_save_plan(h, block_len=None):
    """Overlap-save plan for an FIR.

    Parameters
    ----------
    h : array_like
        FIR taps (impulse response samples).
    block_len : int, optional
        Most new samples per FFT; default ``len(h)``. The FFT length is the next fast length of
        ``len(h) + block_len - 1``.

    Returns
    -------
    OverlapSavePlan
        Transformed taps, FFT length, block length and number of taps.

    See Also
    --------
    overlap_save_init, overlap_save_chunk
    """
    h = np.asarray(h, dtype=float)
    block_len = int(block_len or len(h))
    nfft = int(next_fast_len(len(h) + block_len - 1, real=True))
    return OverlapSavePlan(np.fft.rfft(h, nfft), nfft, block_len, len(h))


def overlap_save_init(plan):
    """State before the first chunk: the filter at rest (``len(h) - 1`` zero inputs).

    Parameters
    ----------
    plan : OverlapSavePlan

    Returns
    -------
    numpy.ndarray
    """
    return np.zeros(plan.n_taps - 1)


def overlap_save_chunk(x, plan, history):
    """Filter one chunk of any length through the FIR, with zero latency.

    Parameters
    ----------
    x : array_like
        Input samples of this chunk.
    plan : OverlapSavePlan
        From :func:`overlap_save_plan`.
    history : numpy.ndarray
        The last ``len(h) - 1`` inputs: :func:`overlap_save_init` before the first chunk, then the
        ``state`` returned by the previous call.

    Returns
    -------
    FilterChunk
        ``y`` (``len(x)`` samples) and ``state`` (the history for the next call).

    Examples
    --------
    >>> plan = overlap_save_plan([1.0, 0.5, 0.25])
    >>> a = overlap_save_chunk([1.0, 0.0], plan, overlap_save_init(plan))
    >>> b = overlap_save_chunk([0.0, 0.0, 2.0], plan, a.state)
    >>> (np.r_[a.y, b.y].round(12) + 0.0).tolist()                 # + 0.0: a rounded -0.0 prints as 0.0 on every platform
    [1.0, 0.5, 0.25, 0.0, 2.0]
    """
    x = np.asarray(x, dtype=float)
    keep = len(history)
    full = np.r_[history, x]
    y = np.empty(len(x))
    for start in range(0, len(x), plan.block_len):
        stop = min(start + plan.block_len, len(x))
        y[start:stop] = np.fft.irfft(np.fft.rfft(full[start:keep + stop], plan.nfft) * plan.h_fft,
                                     plan.nfft)[keep:keep + stop - start]
    return FilterChunk(y, full[len(full) - keep:])
