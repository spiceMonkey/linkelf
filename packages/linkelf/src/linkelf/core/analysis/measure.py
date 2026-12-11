"""Time-domain measurements: error counting, confidence intervals, alignment and eye histograms.

What a time-domain run reports, accumulated chunk by chunk with integer counts (so the result does
not depend on the chunk size):

- :func:`error_count_new`, :func:`error_count_add`: symbol and bit errors (Gray-coded bits) of the
  decisions against the transmitted symbols; :func:`binomial_interval` turns a count into a
  Clopper-Pearson confidence interval; :func:`pam_ser_awgn` is the analytic SER of a PAM slicer
  with Gaussian noise, the reference for such counts;
- :func:`symbol_delay`: the latency between transmitted and received symbols;
- :func:`eye_histogram_new`, :func:`eye_histogram_add`: the eye diagram, a voltage histogram per
  sample phase within the UI;
- :func:`tie_from_waveform`: the time interval error of each threshold crossing of a waveform, and
  :func:`dual_dirac_fit`: the dual-Dirac (Q-scale) decomposition of a jitter distribution into a
  deterministic part DJ(dd) and a random part sigma, from samples or a model CDF.

Per-level histograms of the sampled voltages (the time-domain counterpart of the statistical
engine's level PDFs) are :func:`linkelf.core.analysis.measure.level_histogram_add` and
:func:`linkelf.core.analysis.measure.level_histogram_pdf`.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import special, stats, signal

from linkelf.core.signal.sources.symbols import PAM4_LEVELS, first_run_index
from linkelf.core.operators.distributions import BinnedPdf
from linkelf.core.operators.numeric import _vector, round_half_away

__all__ = ["ErrorCount", "error_count_new", "error_count_add", "binomial_interval", "pam_ser_awgn", "symbol_delay",
           "EyeHistogram", "eye_histogram_new", "eye_histogram_add", "Tie", "tie_from_waveform", "DualDiracFit",
           "dual_dirac_fit", "Pam4Levels", "pam4_eye_levels", "LevelHistogram", "level_histogram_new",
           "level_histogram_add", "level_histogram_pdf"]


class ErrorCount(NamedTuple):
    """Symbols and bits compared so far, and the errors among them."""

    n_symbols: int
    symbol_errors: int
    n_bits: int
    bit_errors: int

    @property
    def ser(self) -> float:
        return self.symbol_errors / self.n_symbols if self.n_symbols else float("nan")

    @property
    def ber(self) -> float:
        return self.bit_errors / self.n_bits if self.n_bits else float("nan")


def error_count_new():
    """An empty error count.

    Returns
    -------
    ErrorCount
    """
    return ErrorCount(0, 0, 0, 0)


def error_count_add(count, decided, transmitted, n_levels):
    """Add one chunk of aligned decisions to an error count.

    Parameters
    ----------
    count : ErrorCount
        From :func:`error_count_new` or the previous call.
    decided, transmitted : array_like of int
        Decided and transmitted symbols (0 .. n_levels - 1), aligned (see :func:`symbol_delay`).
    n_levels : int
        A power of two (2 for NRZ, 4 for PAM4): each symbol carries log2(n_levels) Gray-coded bits,
        symbol s having the bits of s XOR (s >> 1) (for PAM4 00, 01, 11, 10, as
        :func:`linkelf.core.signal.sources.symbols.gray_symbols`), so an error to a neighbouring level is one
        bit error.

    Returns
    -------
    ErrorCount
        ``ser`` and ``ber`` are properties.

    Examples
    --------
    >>> c = error_count_add(error_count_new(), [0, 1, 3, 3], [0, 2, 3, 0], 4)
    >>> c, c.ser, c.ber
    (ErrorCount(n_symbols=4, symbol_errors=2, n_bits=8, bit_errors=2), 0.5, 0.25)
    """
    decided, transmitted = np.asarray(decided).ravel(), np.asarray(transmitted).ravel()
    if decided.shape != transmitted.shape:
        raise ValueError("decided and transmitted must be aligned and of equal length")
    bits = int(n_levels).bit_length() - 1
    if 1 << bits != n_levels:
        raise ValueError("n_levels must be a power of two")
    diff = (decided ^ (decided >> 1)) ^ (transmitted ^ (transmitted >> 1))
    bit_errors = int(sum(np.count_nonzero((diff >> b) & 1) for b in range(bits)))
    symbol_errors = int(np.count_nonzero(decided != transmitted))
    return ErrorCount(count.n_symbols + decided.size, count.symbol_errors + symbol_errors,
                      count.n_bits + bits * decided.size, count.bit_errors + bit_errors)


def binomial_interval(errors, n, confidence=0.95):
    """Clopper-Pearson (exact) confidence interval of an error probability.

    Parameters
    ----------
    errors : int
        Errors counted.
    n : int
        Trials (symbols or bits).
    confidence : float, default 0.95
        Two-sided confidence level.

    Returns
    -------
    tuple of float
        ``(low, high)``; low is 0 when no error was counted.

    Examples
    --------
    >>> lo, hi = binomial_interval(0, 1000)
    >>> lo, round(hi, 6)                                  # 1 - 0.025^(1/1000)
    (0.0, 0.003682)
    """
    alpha = 1 - confidence
    low = 0.0 if errors == 0 else float(stats.beta.ppf(alpha / 2, errors, n - errors + 1))
    high = 1.0 if errors == n else float(stats.beta.ppf(1 - alpha / 2, errors + 1, n - errors))
    return low, high


def pam_ser_awgn(n_levels, cursor_v, sigma_v):
    """Symbol error rate of a PAM slicer with Gaussian noise, equiprobable symbols.

    Parameters
    ----------
    n_levels : int
        Number of levels.
    cursor_v : float or array_like
        Peak level at the slicer (levels at ``cursor_v * pam_levels(n_levels)``).
    sigma_v : float or array_like
        Noise standard deviation.

    Returns
    -------
    numpy.ndarray or float
        SER = 2 (1 - 1/N) Q(d / sigma), with d = cursor_v / (N - 1) half the level spacing and
        Q(x) = erfc(x / sqrt 2) / 2. With Gray coding the BER is about SER / log2(N) (errors to
        neighbouring levels dominate).

    Examples
    --------
    >>> float(pam_ser_awgn(2, 1.0, 1.0)) == float(0.5 * special.erfc(1 / np.sqrt(2)))
    True
    """
    d = np.asarray(cursor_v, dtype=float) / (n_levels - 1)
    return 2 * (1 - 1 / n_levels) * 0.5 * special.erfc(d / np.asarray(sigma_v, dtype=float) / np.sqrt(2))


def symbol_delay(received, transmitted, max_delay, *, min_delay=0):
    """Latency (in UI) at which received values best match the transmitted ones.

    Parameters
    ----------
    received : array_like
        Received samples or decided levels; ``received[k + delay]`` belongs to ``transmitted[k]``, whatever the sign of the
        delay: a negative one means the received values lead, ``received[j]`` belonging to ``transmitted[j - delay]``.
    transmitted : array_like
        Transmitted levels.
    max_delay : int
        Largest delay tried (0 .. max_delay).
    min_delay : int, default 0
        Smallest delay tried, 0 or below. Received values lead the transmitted ones when they are numbered from an instant
        after the first symbol's: a sampler whose phase is past the link's own delay decides at its UI k a later symbol
        than k.

    Returns
    -------
    int
        The delay with the largest correlation of the zero-mean sequences. The delays of 0 or more are scored over the
        same windows whatever ``min_delay`` is, so the best of them is the same; a negative delay is returned only where it
        correlates strictly better than that one over as many values.

    Raises
    ------
    ValueError
        A ``received`` too short for ``max_delay``, or a ``min_delay`` above 0.

    Examples
    --------
    >>> a = np.random.default_rng(0).choice([-1.0, 1.0], 200)
    >>> symbol_delay(np.r_[np.zeros(3), a], a, 10)
    3
    >>> symbol_delay(a[3:], a, 10, min_delay=-5)                  # received[j] is transmitted[j + 3]
    -3
    """
    r = np.asarray(received, dtype=float).ravel()
    t = np.asarray(transmitted, dtype=float).ravel()
    t = t - t.mean()
    if int(min_delay) > 0:
        raise ValueError(f"min_delay must be 0 or below, not {min_delay}")
    n = min(t.size, r.size - int(max_delay))
    if n <= 0:
        raise ValueError("received is too short for max_delay")
    scores = [np.dot(r[d: d + n] - r[d: d + n].mean(), t[:n]) for d in range(int(max_delay) + 1)]
    best = int(np.argmax(scores))
    lead = -int(min_delay)
    m = min(n, t.size - lead)                     # values per score: received[j] against transmitted[j - d], j < m, for d >= -lead
    if lead == 0 or m <= 0:
        return best

    def score(d):
        x = r[max(d, 0): max(d, 0) + m]
        return np.dot(x - x.mean(), t[max(-d, 0): max(-d, 0) + m])

    ahead = [score(d) for d in range(-lead, 0)]
    i = int(np.argmax(ahead))
    at_best = scores[best] if m == n else score(best)
    return i - lead if ahead[i] > at_best else best


class EyeHistogram(NamedTuple):
    """Counts of waveform samples per (sample phase within the UI, voltage bin).

    ``counts[p, b]``: samples at phase ``p`` (absolute sample index minus ``offset_samples``, modulo
    ``samples_per_ui``) whose voltage falls in bin ``b`` of ``v_edges``; ``outside`` counts samples
    beyond the edges.
    """

    samples_per_ui: int
    offset_samples: int
    v_edges: np.ndarray
    counts: np.ndarray
    outside: int


def eye_histogram_new(samples_per_ui, v_min, v_max, n_bins, offset_samples=0):
    """An empty eye histogram.

    Parameters
    ----------
    samples_per_ui : int
        Samples per UI (columns of the eye).
    v_min, v_max : float
        Voltage range.
    n_bins : int
        Voltage bins.
    offset_samples : int, default 0
        Absolute sample index of phase 0 (choose it to centre the eye).

    Returns
    -------
    EyeHistogram
    """
    return EyeHistogram(int(samples_per_ui), int(offset_samples), np.linspace(v_min, v_max, int(n_bins) + 1),
                        np.zeros((int(samples_per_ui), int(n_bins)), dtype=np.int64), 0)


def eye_histogram_add(eye, waveform, start_sample):
    """Add one chunk of waveform samples to an eye histogram.

    Parameters
    ----------
    eye : EyeHistogram
        From :func:`eye_histogram_new` or the previous call.
    waveform : array_like
        Samples of this chunk.
    start_sample : int
        Absolute index of ``waveform[0]``.

    Returns
    -------
    EyeHistogram
        A new histogram (integer counts: chunks of any size give the same result).

    Examples
    --------
    >>> e = eye_histogram_add(eye_histogram_new(2, -1.0, 1.0, 2), [-0.5, 0.5, 0.5, 3.0], 0)
    >>> e.counts.tolist(), e.outside
    ([[1, 1], [0, 1]], 1)
    """
    w = np.asarray(waveform, dtype=float).ravel()
    m, nb = eye.samples_per_ui, eye.counts.shape[1]
    phase = (int(start_sample) + np.arange(w.size) - eye.offset_samples) % m
    b = np.searchsorted(eye.v_edges, w, side="right") - 1
    b[w == eye.v_edges[-1]] = nb - 1
    inside = (b >= 0) & (b < nb)
    add = np.bincount(phase[inside] * nb + b[inside], minlength=m * nb).reshape(m, nb)
    return eye._replace(counts=eye.counts + add, outside=eye.outside + int(np.count_nonzero(~inside)))


class Tie(NamedTuple):
    """Threshold crossings of a waveform: the UI each belongs to, its time interval error (UI) and
    its direction (True: rising)."""

    ui: np.ndarray
    tie_ui: np.ndarray
    rising: np.ndarray


def tie_from_waveform(waveform, samples_per_ui, *, threshold=0.0, offset_samples=0.0, start_sample=0):
    """Time interval error of every crossing of ``threshold``: crossing time minus the nearest ideal edge.

    Parameters
    ----------
    waveform : array_like
        Samples on the engine grid.
    samples_per_ui : int
    threshold : float, default 0
        Crossing level (0 for NRZ +-1).
    offset_samples : float, default 0
        Absolute time (in samples) of the ideal edge of UI 0; ideal edges at ``offset + k M``.
    start_sample : int, default 0
        Absolute index of ``waveform[0]``.

    Returns
    -------
    Tie
        ``ui`` (k of the nearest ideal edge), ``tie_ui`` in [-0.5, 0.5) and ``rising``.

    Notes
    -----
    The crossing is interpolated linearly between the two samples around it (skipping samples exactly
    on the threshold), exact where the edge is linear over those samples (a ramp edge,
    :func:`~linkelf.core.signal.sources.stimulus.edge_filter` with ``"linear"``, several samples wide).

    Examples
    --------
    >>> w = np.r_[-np.ones(4), [-0.5, 0.5], np.ones(6), [0.5, -0.5], -np.ones(2)]
    >>> t = tie_from_waveform(w, 4, offset_samples=0.5)
    >>> t.ui.tolist(), t.tie_ui.tolist(), t.rising.tolist()
    ([1, 3], [0.0, 0.0], [True, False])
    """
    v = np.asarray(waveform, dtype=float).ravel() - float(threshold)
    m = int(samples_per_ui)
    nz = np.flatnonzero(v != 0)                     # samples on the threshold lie on the line between
    a, b = nz[:-1], nz[1:]
    sel = np.sign(v[a]) != np.sign(v[b])
    a, b = a[sel], b[sel]
    x = a + v[a] / (v[a] - v[b]) * (b - a)
    u = (int(start_sample) + x - float(offset_samples)) / m
    k = np.floor(u + 0.5)
    return Tie(k.astype(np.int64), u - k, v[b] > v[a])


class DualDiracFit(NamedTuple):
    """Dual-Dirac decomposition: ``dj_ui`` = mu_right - mu_left (DJ(dd)), ``rj_ui`` the mean of the two
    tails' sigmas, and each tail's mean and sigma."""

    dj_ui: float
    rj_ui: float
    mu_left: float
    mu_right: float
    sigma_left: float
    sigma_right: float


def dual_dirac_fit(x, cdf=None, *, tail=(1e-5, 1e-2), rho=0.5):
    """Dual-Dirac (Q-scale) fit of a jitter distribution's tails.

    Parameters
    ----------
    x : array_like
        Samples (``cdf`` None), or the abscissae of a model CDF.
    cdf : array_like, optional
        The model CDF on ``x`` (increasing ``x``).
    tail : (float, float), default (1e-5, 1e-2)
        Tail probabilities fitted on each side.
    rho : float, default 0.5
        Weight of each Dirac (1/2: the dual-Dirac model).

    Returns
    -------
    DualDiracFit

    Notes
    -----
    Each tail is taken as rho times a Gaussian: on the left, F(x) = rho Phi((x - mu_L) / sigma_L), so
    x = mu_L + sigma_L Phi^-1(F / rho) is a line in the Q scale; a least-squares line over the tail's
    probabilities gives mu_L and sigma_L, and likewise 1 - F on the right. For a Gaussian of sigma
    convolved with two lines +-a this returns DJ = 2 a and RJ = sigma (the other line's share of the
    tail is negligible below 1e-2 for a > sigma); a bounded but not Dirac-shaped DJ (uniform,
    sinusoidal) gives a DJ(dd) below its peak-to-peak value, as with any dual-Dirac fit. Empirical
    CDF: F_i = (i + 1/2) / N on the sorted samples.

    Examples
    --------
    >>> rng = np.random.default_rng(0)
    >>> t = rng.choice([-0.02, 0.02], 2_000_000) + rng.normal(0, 0.01, 2_000_000)
    >>> f = dual_dirac_fit(t, tail=(1e-4, 1e-2))
    >>> round(f.dj_ui, 3), round(f.rj_ui, 4)
    (0.04, 0.01)
    """
    x = np.asarray(x, dtype=float).ravel()
    if cdf is None:
        x = np.sort(x)
        F = (np.arange(x.size) + 0.5) / x.size
    else:
        F = np.asarray(cdf, dtype=float).ravel()
        if F.shape != x.shape:
            raise ValueError("cdf must be on x")
    lo, hi = float(tail[0]), float(tail[1])

    def line(sel, q):
        if np.count_nonzero(sel) < 3:
            raise ValueError("fewer than 3 points in a tail: more samples or a wider tail range")
        A = np.c_[np.ones(np.count_nonzero(sel)), q]
        mu, sig = np.linalg.lstsq(A, x[sel], rcond=None)[0]
        return float(mu), float(sig)

    left = (F >= lo) & (F <= hi)
    mu_l, s_l = line(left, special.ndtri(F[left] / rho))
    right = (1 - F >= lo) & (1 - F <= hi)
    mu_r, s_r = line(right, -special.ndtri((1 - F[right]) / rho))
    return DualDiracFit(mu_r - mu_l, 0.5 * (s_l + s_r), mu_l, mu_r, s_l, s_r)


class Pam4Levels(NamedTuple):
    top: float
    bottom: float


def pam4_eye_levels(pulse_v, symbol_levels, symbols, samples_per_ui, *, offset_bottom_window=False):
    """Settled top and bottom levels of a PAM4 stream driven through a pulse response.

    The stream ``sum_k symbol_levels[k] * pulse_v(t - k UI)`` is averaged over +-1 UI (2 *
    ``samples_per_ui`` + 1 samples) centred on the middle of the first run of seven 3s (top) and of
    six 0s (bottom), as in the 802.3 VMA measurement (mean over the central 2 UI of each run). The
    middle of a run of L symbols starting at symbol r is the pulse peak of symbol r plus (L - 1) / 2 UI:
    the fourth 3's peak, and halfway between the third and fourth 0's peaks.

    Parameters
    ----------
    pulse_v : array_like
        Pulse response sampled at ``samples_per_ui`` per UI.
    symbol_levels : array_like
        Level of each symbol (e.g. ``PAM4_LEVELS[symbols]``).
    symbols : array_like
        The symbols 0..3, to find the runs.
    samples_per_ui : int
        Samples per UI (for odd values the half-UI centre of the 0 run is rounded down).
    offset_bottom_window : bool, default False
        Verification switch (``chan-vma-offset``). True centres the bottom window on the
        fourth 0's peak minus one sample (start + M + floor((4M + 1) / 2) - 1), ``samples_per_ui / 2 - 1``
        samples (about half a UI) after the middle of the run. Default: the middle of the run (the 802.3
        VMA definition).

    Returns
    -------
    Pam4Levels
        ``top`` and ``bottom`` (NaN where the run does not occur).

    Raises
    ------
    ValueError
        When an averaging window falls outside the stream.

    See Also
    --------
    linkelf.core.signal.sources.symbols.first_run_index, linkelf.core.signal.sources.symbols.prbs_stream_chunk

    Examples
    --------
    >>> syms = np.r_[np.full(7, 3), np.zeros(6, int), 1]
    >>> r = pam4_eye_levels(np.ones(4), PAM4_LEVELS[syms], syms, 4)
    >>> r.top, r.bottom
    (1.0, -1.0)
    """
    m = int(samples_per_ui)
    upsampled = np.zeros(len(symbol_levels) * m)
    upsampled[::m] = symbol_levels
    pulse_v = np.asarray(pulse_v, dtype=float)
    stream = signal.lfilter(pulse_v, [1.0], upsampled)
    peak = int(np.argmax(pulse_v))

    def level(value, run_length, offset):
        run_start = first_run_index(symbols, value, run_length)
        if run_start < 0:
            return float("nan")
        center = m * run_start + peak + offset
        if center < m or center + m >= len(stream):
            raise ValueError("eye-level window falls outside the stream")
        return float(np.mean(stream[center - m: center + m + 1]))

    bottom = m + (4 * m + 1) // 2 - 1 if offset_bottom_window else m * 5 // 2
    return Pam4Levels(level(3, 7, m * 6 // 2), level(0, 6, bottom))


class LevelHistogram(NamedTuple):
    """Voltage counts per transmitted level, on the BinnedPdf grid: counts[k][i] samples at bin
    first_bins[k] + i. Integer counts make the result independent of chunk size."""

    bin_v: float
    first_bins: tuple
    counts: tuple


def level_histogram_new(n_levels, bin_v):
    """An empty histogram.

    Examples
    --------
    >>> level_histogram_new(2, 0.1).first_bins
    (0, 0)
    """
    return LevelHistogram(bin_v, (0,) * n_levels, (np.zeros(0, dtype=np.int64),) * n_levels)


def level_histogram_add(hist, samples_v, level_index):
    """A new histogram with one chunk of samples added.

    Parameters
    ----------
    hist : LevelHistogram
    samples_v : array_like
        Sampled voltages.
    level_index : array_like of int
        Transmitted level of each sample.

    Returns
    -------
    LevelHistogram

    Examples
    --------
    >>> h = level_histogram_add(level_histogram_new(2, 1.0), [0.1, 1.2, -0.9], [0, 0, 1])
    >>> h.first_bins, [c.tolist() for c in h.counts]
    ((0, -1), [[1, 1], [1]])
    """
    samples_v, level_index = _vector(samples_v), _vector(level_index)
    bins = round_half_away(samples_v / hist.bin_v).astype(np.int64)
    first_bins, counts = list(hist.first_bins), list(hist.counts)
    for level in np.unique(level_index):
        chunk = bins[level_index == level]
        k = int(level)
        have = counts[k].size
        low = min(int(chunk.min()), first_bins[k]) if have else int(chunk.min())
        high = max(int(chunk.max()), first_bins[k] + have - 1) if have else int(chunk.max())
        merged = np.bincount(chunk - low, minlength=high - low + 1)
        merged[first_bins[k] - low: first_bins[k] - low + have] += counts[k]
        first_bins[k], counts[k] = low, merged
    return LevelHistogram(hist.bin_v, tuple(first_bins), tuple(counts))


def level_histogram_pdf(hist, level):
    """Normalized PDF of one level.

    Examples
    --------
    >>> h = level_histogram_add(level_histogram_new(1, 1.0), [0.0, 0.0, 1.0], [0, 0, 0])
    >>> level_histogram_pdf(h, 0).y.round(4).tolist()
    [0.6667, 0.3333]
    """
    return BinnedPdf(hist.first_bins[level], hist.counts[level] / hist.counts[level].sum(), hist.bin_v)
