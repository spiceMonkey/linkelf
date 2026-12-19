"""Statistics of a decision from its symbol patterns: arithmetic on arrays, whatever made the samples.

The statistical engine judges linear links and refuses one with a curve, which the time-domain engine runs; its walk
reads a link's levels side by side with the figures here (:func:`shared_pdf_margins`, :func:`shared_pdf_errors`). A decision sample is a fixed function of the symbols within the link's memory, plus noise. A linear link has that function
as a sum of one pulse response per symbol, so each cursor has a distribution of its own and the decision's PDF is their
convolution (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`). A link with a curve after memory
(dispersion before a photodiode's square law, a driver that compresses) does not: a neighbour's effect depends on the other
symbols. The symbols are still independent and equally likely, so every pattern of the window has the same probability,
and the decision's distribution is the average over the patterns of "the noiseless sample of that pattern plus that
pattern's noise": a mixture. The error rate is the average of each pattern's error probability.

This module holds that arithmetic, on arrays, whatever made the samples:

- :func:`de_bruijn`: a sequence that holds every window of a given length exactly once per period, so one noiseless pass
  over it reads the sample of every pattern;
- :func:`random_de_bruijn`: such a sequence drawn at random, whose symbols beyond the window vary as random symbols do, where
  the lexicographic one drifts slowly from low symbols to high;
- :func:`window_symbols`: the symbols of each decision's window, the pattern it was read from;
- :func:`linear_tail_masses`: the small far cursors of a long window as a linear tail, a discrete distribution to convolve
  onto the near patterns (the split window);
- :func:`nonstationary_variance`: the variance at the decision of white noise whose density follows the signal (shot noise,
  RIN), through a linear response;
- :func:`pattern_error_probability`: each pattern's error probability, Gaussian noise of its own width plus an independent
  discrete term (the tail, an interference), averaged over a few sampling instants (a dual-Dirac jitter), and a bounded term,
  a sum of independent uniform errors (an ADC's quantization error through the taps after it), and a transmitter's
  jitter beyond first order, each symbol of a decision's reach moved by its own offset (:class:`JitterTerms`,
  :func:`moved_symbol_error`);
- :func:`pattern_level_pdfs`: the PDF of each level as a mixture over its patterns, on a voltage grid;
- :func:`level_side_margins`: the figure of each side of each level's eye: the distance to its threshold over the
  interference and noise at the target ratio, which for a linear link is the channel operating margin, each tail read between
  the bins as A_ni is;
- :func:`shared_pdf_margins`, :func:`shared_pdf_errors`: the same figure and the error ratios of a linear link, whose levels all
  have one interference and noise PDF about their centres, at any levels and thresholds.

**A bounded term**. A uniform quantizer's error is bounded, plus or minus half its step, and an FFE after it sums
one such error per tap, each weighted by its tap: the term ``uniform`` of :func:`pattern_error_probability` and
:func:`pattern_level_pdfs`, the half-widths a_i = |c_i| LSB / 2 of independent uniform errors. Beside a Gaussian of RMS sigma, the
probability that their sum passes a distance d is the integral of Q((d - u) / sigma) over the sum's density. The largest error is
taken exactly: over a uniform of half-width a the integral is (sigma / 2a) [G((d + a) / sigma) - G((d - a) / sigma)], with
G(z) = z Q(z) - phi(z) the antiderivative of Q. The others' sum is binned, each error exactly on bins nine times finer and the bins
convolved (:func:`~linkelf.core.analysis.slicer_noise.quantization_noise_pdf`, the annexes' quantization noise through an FFE), then
summed nine to a bin, and read as a density constant over each bin, over which the integral is again in closed form: with
H(z) = ((z^2 + 1) Q(z) - z phi(z)) / 2 the antiderivative of G, a bin of mass p from e to e + h adds (p / 2ah) sigma^2
[H((d - e + a) / sigma) - H((d - e - h + a) / sigma) - H((d - e - a) / sigma) + H((d - e - h - a) / sigma)], summed edge by edge
(Abel's form, ``_bounded_tail``); the outer two bins end where the sum does. The bin is a 32nd of the smallest Gaussian
(``UNIFORM_BINS_PER_SIGMA``), set so that the second largest error fills whole bins: with one or two errors the result is the closed
form to rounding (against the integrals in erf terms and by quadrature), and the others
enter only through their bins. On an FFE of 14 taps after a 5-bit ADC beside a Gaussian of 0.27 of the largest error, it lies
0.13 % above a reading on bins eight times finer at 2e-6, 0.26 % at 2e-10 and 0.45 % at 6e-16, always above (the safe side): the
error falls as the square of the bin. An error narrower than half a fine bin joins the Gaussian by its variance, a^2 / 3. A linear
tail on a regular grid (:func:`linear_tail_masses`) is convolved onto the binned sum on its own grid. With no Gaussian (a noiseless
link) the integrals take their limits: an error bounded below the distance gives none at all.

**A transmitter's jitter beyond first order**. A transmitter moves each symbol by its own offset, its random jitter's
Gaussian of RMS sigma and, where it has one, its dual-Dirac's +-A; the symbol at position c of a decision's reach then moves the
decision by e_c(delta). Its response at whole-sample offsets is taken to second order, g_c(u) = s_c u + k_c u^2 / 2 at u = m h (h a
sample, 1 / M UI), and between them e_c is the straight line (:func:`moved_symbol_error`), as a transmitter's hold moves a symbol:
each output sample is the mean of the moved waveform over it, so a fraction of a sample moves area linearly between two samples.
Within a sample either side of no offset the slopes are s_c +- k_c h / 2: on a pulse's peak, where s_c is near 0, the error is a
fold, the same sign either way. With sigma below a sample a Gaussian offset gives a mean of k_c h sigma / sqrt(2 pi), where a smooth
s u + k u^2 / 2 would give k sigma^2 / 2: some 5 times less at 0.01 UI and 16 samples per UI, twice less at 0.025 UI, and the time
domain's mean follows the hold's, not the smooth curve's (the study's links: 0.29 and 0.49 mV measured, the hold's 0.32 and
0.54 mV, the smooth curve's 0.16 and 0.27 mV). The term ``jitter`` (:class:`JitterTerms`) of :func:`pattern_error_probability` takes
each position's error by its own distribution, the positions independent, and the decision's error as their sum beside the pattern's
Gaussian, the bounded term and the discrete term: each position's cumulant generating function in closed form (on each segment
between the nodes a Gaussian's tilted mass, a truncated normal whose moments give its derivatives; with the dual-Dirac, the mixture of
the two offsets; with no random jitter, the two points; a uniform's log(sinh(a t) / (a t)); a discrete term's log of its sum), their
sum K, and the tail P(X > d) by the saddle point: t with K'(t) = d, Lugannani and Rice's form with Daniels's second-order terms,
lambda_3 and lambda_4 at t from K'' either side of it. One position with nothing beside it is read by its own distribution in closed
form (on each segment the offsets past the distance, a difference of Phi). Where the decision's points already hold a position's
dual-Dirac (an exact block, whose 2^E points each move the decision by their offsets' joint move), the position's term is its random
jitter about +-A, each half, less the move at +-A: the hold's kink at no offset lies a fraction of a sample from +-A, and the random
jitter's own error there is not the one about no offset. Accuracy: beside a Gaussian of
about the terms' spread, within 0.05 to 0.5 % of the exact inversion of the moment generating function from 1e-3 to 1e-12 (0.14 to
0.27 % on the study's decisions, the receiver a sample off its phase), inside the 99 % interval of a Monte Carlo of 1e8
draws in the tail (0.13 % low at 5e-2, far from it), and two-point terms within 0.5 % of the enumeration of their signs; where one
curved position dominates a weak Gaussian (half its spread, 6 sigma down) the second order's error grows to some 10 %. A position
whose spread is below :data:`JITTER_MERGE` of the decision's noise at every decision joins the Gaussian by its mean and variance;
each side of each decision is bounded by Chernoff's bound at its nearest point, and the sides are read in falling order of their
bounds until those left add up to at most :data:`JITTER_SCREEN` of what was read; those left take a Gaussian of the terms' mean and
variance, at most their bound. Each level's PDF (:func:`pattern_level_pdfs`) takes the terms by each pattern's mean and variance.
"""

from __future__ import annotations

from functools import lru_cache
from typing import NamedTuple

import numpy as np
from scipy.signal import fftconvolve
from scipy.special import erfc, erfcx, log_ndtr, ndtr

from linkelf.core.analysis import eye as EYE
from linkelf.core.analysis.slicer_noise import quantization_noise_pdf
from linkelf.core.operators.distributions import BinnedPdf, pdf_peak_distortion

__all__ = ["de_bruijn", "random_de_bruijn", "window_symbols", "linear_tail_masses", "nonstationary_variance", "JitterTerms",
           "moved_symbol_error", "PatternErrors", "pattern_error_probability", "pattern_level_pdfs", "LevelMargins", "level_side_margins",
           "shared_pdf_margins", "shared_pdf_errors", "JITTER_SPAN_SIGMAS", "JITTER_SCREEN", "JITTER_MERGE"]


def de_bruijn(n_levels: int, order: int) -> np.ndarray:
    """A de Bruijn sequence B(M, N): length M^N, in which every window of N symbols appears exactly once when the sequence is
    repeated (taken cyclically).

    Built by concatenating the Lyndon words of length dividing N in lexicographic order (Fredricksen, Kessler and Maiorana),
    so it starts with N zeros.

    Parameters
    ----------
    n_levels : int
        M, at least 2.
    order : int
        N, at least 1.

    Returns
    -------
    numpy.ndarray
        Symbols 0 .. M - 1, int64.

    Examples
    --------
    >>> de_bruijn(2, 3).tolist()
    [0, 0, 0, 1, 0, 1, 1, 1]
    >>> s = de_bruijn(4, 3)
    >>> windows = {tuple(np.roll(s, -k)[:3]) for k in range(s.size)}
    >>> s.size, len(windows)
    (64, 64)
    """
    m, n = int(n_levels), int(order)
    if m < 2 or n < 1:
        raise ValueError("n_levels is at least 2 and order at least 1")
    a = [0] * (m * n)
    out: list[int] = []

    def db(t, p):                                                    # the standard recursion, depth at most n
        if t > n:
            if n % p == 0:
                out.extend(a[1:p + 1])
            return
        a[t] = a[t - p]
        db(t + 1, p)
        for j in range(a[t - p] + 1, m):
            a[t] = j
            db(t + 1, t)

    db(1, 1)
    return np.asarray(out, dtype=np.int64)


def random_de_bruijn(n_levels: int, order: int, seed: int = 0) -> np.ndarray:
    """A de Bruijn sequence B(M, N) drawn uniformly at random: every window of N symbols appears exactly once when the
    sequence is repeated, in an order with no slow drift.

    The lexicographic sequence (:func:`de_bruijn`) runs from long runs of low symbols to long runs of high ones, so its mean
    over a few thousand symbols drifts (for M = 4 and N = 9, over 2048 symbols, a standard deviation of 0.31 symbol against
    0.025 for independent symbols). A response whose tail is longer than the window (the skin loss of a line) adds up that
    drift; in a random order the mean over a stretch varies as it does for independent symbols.

    The sequence is an Eulerian circuit of the de Bruijn graph (nodes: the M^(N-1) words of N - 1 symbols; edges: the M^N
    windows), built as the BEST theorem counts them (van Aardenne-Ehrenfest and de Bruijn, 1951): a spanning tree towards a
    random root, drawn uniformly by loop-erased random walks (Wilson, 1996), gives each node its last exit, and each node's
    other exits come in a random order. Every de Bruijn sequence of M and N, in every rotation, is equally likely.

    Parameters
    ----------
    n_levels : int
        M, at least 2.
    order : int
        N, at least 1.
    seed : int, default 0
        Of the draw: the same seed gives the same sequence.

    Returns
    -------
    numpy.ndarray
        Symbols 0 .. M - 1, int64, M^N of them, each symbol M^(N-1) times.

    Examples
    --------
    >>> s = random_de_bruijn(4, 3, seed=1)
    >>> windows = {tuple(np.roll(s, -k)[:3]) for k in range(s.size)}
    >>> s.size, len(windows), np.bincount(s).tolist()
    (64, 64, [16, 16, 16, 16])
    >>> bool(np.array_equal(s, random_de_bruijn(4, 3, seed=1)))
    True
    """
    m, n = int(n_levels), int(order)
    if m < 2 or n < 1:
        raise ValueError("n_levels is at least 2 and order at least 1")
    return _random_de_bruijn(m, n, int(seed)).copy()


@lru_cache(maxsize=8)
def _random_de_bruijn(m: int, n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    if n == 1:
        out = rng.permutation(m).astype(np.int64)
        out.flags.writeable = False
        return out
    k = m ** (n - 1)                                                   # nodes: the last n - 1 symbols, base m; an edge appends one
    root = int(rng.integers(k))
    in_tree = bytearray(k)
    in_tree[root] = 1
    exit_ = [0] * k                                                    # each node's last exit: the symbol towards the root
    draws, pos = [], 0
    for start in rng.permutation(k).tolist():                         # Wilson: a walk until the tree, its loops erased by overwriting
        u = start
        while not in_tree[u]:
            if pos == len(draws):
                draws, pos = rng.integers(0, m, 1 << 16).tolist(), 0
            s = draws[pos]
            pos += 1
            exit_[u] = s
            u = (u * m + s) % k
        u = start
        while not in_tree[u]:
            in_tree[u] = 1
            u = (u * m + exit_[u]) % k
    keys = rng.random((k, m))                                          # the other exits in a random order, the last exit last
    last = np.asarray(exit_)
    keys[np.arange(k), last] = 2.0
    keys[root, last[root]] = rng.random()                              # the root has no last exit: all its exits at random
    exits = np.argsort(keys, axis=1).ravel().tolist()
    used = [0] * k
    total = m ** n
    seq = [0] * total
    u = root
    for j in range(total):                                             # the circuit: at each node, its next exit in that order
        s = exits[u * m + used[u]]
        used[u] += 1
        seq[j] = s
        u = (u * m + s) % k
    out = np.asarray(seq, dtype=np.int64)
    out.flags.writeable = False
    return out


def window_symbols(symbols, mains, pre: int, post: int) -> np.ndarray:
    """The symbols of each decision's window: column ``k + pre`` holds the symbol of cursor k, a(m - k), for k from -pre (the
    latest, a precursor) to post (the earliest).

    Parameters
    ----------
    symbols : array_like of int
        The symbols sent, in order.
    mains : array_like of int
        The index m of each decision's own symbol in ``symbols``.
    pre, post : int
        Precursors and postcursors in the window, 0 or more.

    Returns
    -------
    numpy.ndarray
        Shape (len(mains), pre + 1 + post).

    Raises
    ------
    IndexError
        A window that reaches outside ``symbols``.

    Examples
    --------
    >>> window_symbols([5, 6, 7, 8, 9], [2], 1, 2).tolist()
    [[8, 7, 6, 5]]
    """
    s = np.asarray(symbols)
    m = np.asarray(mains, dtype=np.int64)
    k = np.arange(-int(pre), int(post) + 1)
    idx = m[:, None] - k[None, :]
    if idx.size and (idx.min() < 0 or idx.max() >= s.size):
        raise IndexError("a window reaches outside the symbols given")
    return s[idx]


def linear_tail_masses(cursors, n_levels: int, bin_v: float, *, levels=None) -> tuple[np.ndarray, np.ndarray]:
    """The distribution of sum_k a_k c_k over independent equiprobable PAM symbols a_k in [-1, 1], as point masses: the far
    cursors of a split window taken as a linear tail (tutorial section 9).

    Parameters
    ----------
    cursors : array_like
        The far cursors, in V per unit of symbol level.
    n_levels : int
    bin_v : float
        The grid the masses are rounded to.
    levels : array_like, optional
        The symbols' levels when they are not equally spaced (a level table). Default: equally spaced.

    Returns
    -------
    tuple of numpy.ndarray
        ``(values_v, probabilities)``, the zero-probability bins dropped. No cursor: one mass at 0.

    Examples
    --------
    >>> v, p = linear_tail_masses([0.1], 2, 0.01)
    >>> np.round(v, 6).tolist(), p.tolist()
    ([-0.1, 0.1], [0.5, 0.5])
    """
    c = np.asarray(cursors, dtype=float).ravel()
    if c.size == 0:
        return np.zeros(1), np.ones(1)
    pdf = pdf_peak_distortion(c, int(n_levels), float(bin_v), levels=levels)
    keep = pdf.y > 0
    return pdf.x_v[keep], pdf.y[keep] / pdf.y[keep].sum()


def nonstationary_variance(per_sample_variance, response, at) -> np.ndarray:
    """The variance at chosen samples of white noise whose variance changes sample by sample, through a linear response.

    Noise v[m] of variance S[m], independent from sample to sample, through y[n] = sum_u r[u] v[n - u], has the variance
    sum_u r[u]^2 S[n - u] at sample n: a convolution of S with r^2. With S = 2 q i[m] f_s / 2 this is shot noise following the
    current; with S = R^2 P[m]^2 f_s / 2 and r carrying the square root of the RIN density, intensity noise following the power.

    Parameters
    ----------
    per_sample_variance : array_like
        S[m], from sample 0.
    response : array_like
        r[u], u = 0, 1, ... (causal).
    at : array_like of int
        The samples n read.

    Returns
    -------
    numpy.ndarray
        The variance at each of ``at``; a sample whose response reaches before sample 0 sees no noise there.

    Examples
    --------
    >>> nonstationary_variance([1.0, 4.0, 9.0], [1.0, 0.5], [0, 2]).tolist()
    [1.0, 10.0]
    """
    s = np.asarray(per_sample_variance, dtype=float)
    r2 = np.square(np.asarray(response, dtype=float))
    full = fftconvolve(s, r2)[: s.size] if s.size and r2.size else np.zeros(s.size)
    return np.maximum(full[np.asarray(at, dtype=np.int64)], 0.0)


def _q(x):
    return 0.5 * erfc(np.asarray(x) / np.sqrt(2.0))


#: the bin of a bounded term's smaller errors, as a fraction of the smallest Gaussian noise (of the largest error with none)
UNIFORM_BINS_PER_SIGMA = 32
#: the most bins the smaller errors' sum is read on
UNIFORM_MAX_BINS = 4096
#: each of those bins is the sum of this many finer ones (odd), on which the smaller errors are binned and convolved
UNIFORM_SUBBINS = 9
#: a bounded term whose largest error is below this fraction of a pattern's Gaussian joins that Gaussian by its variance
UNIFORM_GAUSSIAN_BELOW = 1e-3
#: the largest argument of the antiderivatives' upper tail: beyond it phi underflows and they are 0
_Z_TOP = 1e3


def _phi(z):
    with np.errstate(over="ignore", under="ignore"):
        return np.exp(-0.5 * np.square(z)) / np.sqrt(2.0 * np.pi)


def _mills(z):
    """Q(z) / phi(z) for z >= 0, through the scaled complementary error function, which keeps the upper tail's digits."""
    return np.sqrt(np.pi / 2.0) * erfcx(z / np.sqrt(2.0))


def _g_scaled(w, s) -> np.ndarray:
    """s G(w / s), G(z) = z Q(z) - phi(z) the antiderivative of Q; at s = 0 its limit, min(w, 0). In the upper tail G(z) = phi(z) (z
    Q(z) / phi(z) - 1), so that its digits do not cancel."""
    w = np.asarray(w, dtype=float)
    s = np.broadcast_to(np.asarray(s, dtype=float), w.shape)
    out = np.minimum(w, 0.0)
    live = s > 0
    ws, ss = w[live], s[live]
    z = ws / ss
    r = np.empty(z.shape)
    pos = z > 0
    zp = np.minimum(z[pos], _Z_TOP)
    r[pos] = ss[pos] * _phi(zp) * (zp * _mills(zp) - 1.0)
    neg = ~pos
    r[neg] = ws[neg] * ndtr(-z[neg]) - ss[neg] * _phi(z[neg])
    out[live] = r
    return out


def _h_scaled(w, s) -> np.ndarray:
    """s^2 H(w / s), H(z) = ((z^2 + 1) Q(z) - z phi(z)) / 2 the antiderivative of G (:func:`_g_scaled`); at s = 0 its limit,
    min(w, 0)^2 / 2. In the upper tail H(z) = phi(z) ((z^2 + 1) Q(z) / (2 phi(z)) - z / 2)."""
    w = np.asarray(w, dtype=float)
    s = np.broadcast_to(np.asarray(s, dtype=float), w.shape)
    out = np.square(np.minimum(w, 0.0)) / 2.0
    live = s > 0
    ws, ss = w[live], s[live]
    z = ws / ss
    r = np.empty(z.shape)
    pos = z > 0
    zp = np.minimum(z[pos], _Z_TOP)
    sp = ss[pos]
    r[pos] = sp * sp * _phi(zp) * ((zp * zp + 1.0) / 2.0 * _mills(zp) - zp / 2.0)
    neg = ~pos
    wn, sn, zn = ws[neg], ss[neg], z[neg]
    r[neg] = (wn * wn + sn * sn) / 2.0 * ndtr(-zn) - wn * sn / 2.0 * _phi(zn)
    out[live] = r
    return out


class _Bounded(NamedTuple):
    """A bounded term as :func:`_bounded_tail` reads it: ``a0`` the largest error's half-width, taken exactly; the
    others' sum (with a linear tail merged in, ``merged``) a density constant over bins, given by its ``edges`` (the outer two where
    the sum ends) and its ``jumps`` there over 2 a0 (None: no other, a point at 0); ``extra_var`` the variance of the errors narrower
    than half a fine bin, joined to the Gaussian; ``total_var`` every error's, for a pattern whose Gaussian is far wider than the
    term."""

    a0: float
    edges: np.ndarray | None
    jumps: np.ndarray | None
    extra_var: float
    total_var: float
    merged: bool


def _lattice(values) -> float | None:
    """The step of a regular grid that holds every value (a linear tail's masses), or None: one value, or none such."""
    v = np.unique(np.asarray(values, dtype=float))
    if v.size < 2:
        return None
    g = float(np.min(np.diff(v)))
    k = (v - v[0]) / g
    return g if g > 0 and np.all(np.abs(k - np.round(k)) <= 1e-6) else None


def _bounded(uniform, sigma_min: float, dv, dp) -> _Bounded | None:
    """The bounded term of half-widths ``uniform`` as :func:`_bounded_tail` reads it, beside a Gaussian whose smallest RMS is
    ``sigma_min`` (0: none), with the discrete term ``(dv, dp)`` merged in where it lies on a grid fine enough. None: no error."""
    a = np.sort(np.abs(np.asarray(uniform, dtype=float).ravel()))[::-1]
    a = a[a > 0]
    if not a.size:
        return None
    a0, rest = float(a[0]), a[1:]
    total = float(np.sum(np.square(a)) / 3.0)
    dv, dp = np.asarray(dv, dtype=float).ravel(), np.asarray(dp, dtype=float).ravel()
    target = (sigma_min if sigma_min > 0 else a0) / UNIFORM_BINS_PER_SIGMA
    span = 2.0 * float(np.sum(rest))
    g = _lattice(dv) if dv.size > 1 else None
    tail_span = float(np.ptp(dv)) if dv.size > 1 else 0.0
    if g is not None and g <= 2.0 * target and (span + tail_span) / g <= UNIFORM_MAX_BINS:
        h = g                                                       # the tail's own grid: merged exactly
    else:
        g = None
        if rest.size and rest[0] >= target / 2.0:                   # the second largest error fills whole bins
            h = float(rest[0]) / (max(1, int(round(float(rest[0]) / target - 0.5))) + 0.5)
        else:
            h = target
        if span / h > UNIFORM_MAX_BINS:
            h = span / UNIFORM_MAX_BINS
    fine = h / UNIFORM_SUBBINS
    wide, narrow = rest[rest >= fine / 2.0], rest[rest < fine / 2.0]
    extra = float(np.sum(np.square(narrow)) / 3.0)
    if not wide.size:
        return _Bounded(a0, None, None, extra, total, False)
    q = quantization_noise_pdf(2.0, wide, fine)                     # uniform on +-a_i: an LSB of 2 through a tap of a_i
    k = q.min_bin + np.arange(q.y.size)                              # fine bins, UNIFORM_SUBBINS (odd) to a bin of h
    j = np.floor_divide(k + (UNIFORM_SUBBINS - 1) // 2, UNIFORM_SUBBINS)
    masses, first = np.bincount(j - j[0], weights=q.y), (j[0] - 0.5) * h
    reach = float(np.sum(wide))                                      # the others' sum lies within +-reach
    lo, hi = -reach, reach
    merged = dv.size == 1
    if merged:
        masses, first, lo, hi = masses * dp[0], first + dv[0], lo + dv[0], hi + dv[0]
    elif g is not None:
        idx = np.round((dv - dv.min()) / g).astype(np.int64)
        masses, first, merged = np.convolve(masses, np.bincount(idx, weights=dp)), first + dv.min(), True
        lo, hi = lo + float(dv.min()), hi + float(dv.max())
    edges = first + np.arange(masses.size + 1) * h
    keep = (masses > 0) & (edges[1:] > lo + 1e-6 * h) & (edges[:-1] < hi - 1e-6 * h)     # the bins that reach into the sum's range
    first_bin, last_bin = int(np.flatnonzero(keep)[0]), int(np.flatnonzero(keep)[-1])
    masses, edges = masses[first_bin: last_bin + 1], edges[first_bin: last_bin + 2].copy()
    edges[0], edges[-1] = max(edges[0], lo), min(edges[-1], hi)       # the outer bins end where the sum does
    jumps = np.diff(np.r_[0.0, masses / np.diff(edges), 0.0]) / (2.0 * a0)
    return _Bounded(a0, edges, jumps, extra, total, merged)


def _bounded_tail(d, sigma, b: _Bounded, *, chunk: int = 1 << 21) -> np.ndarray:
    """P(N + U > d): a Gaussian N of RMS ``sigma`` (each its own; 0: none) beside the bounded term ``b``, at the distances ``d``
    (the module notes, "A bounded term"). The largest error exactly; the others' density constant over bins, each
    bin's integral in closed form, summed edge by edge (Abel's form): sum_k J_k [F(d - e_k + a0) - F(d - e_k - a0)], J_k the
    density's jump at edge e_k over 2 a0 h and F(w) = sigma^2 H(w / sigma). Where the largest error is below
    ``UNIFORM_GAUSSIAN_BELOW`` of the Gaussian, the term joins it by its variance."""
    d = np.asarray(d, dtype=float)
    s = np.broadcast_to(np.asarray(sigma, dtype=float), d.shape)
    s2 = np.square(s)
    se = np.sqrt(s2 + b.extra_var)
    dd, sf = d.ravel(), se.ravel()
    if b.edges is None:
        out = (_g_scaled(dd + b.a0, sf) - _g_scaled(dd - b.a0, sf)) / (2.0 * b.a0)
    else:
        out = np.empty(dd.size)
        step = max(1, chunk // b.edges.size)
        for i in range(0, dd.size, step):
            w = dd[i: i + step, None] - b.edges[None, :]
            sc = sf[i: i + step, None]
            out[i: i + step] = (_h_scaled(w + b.a0, sc) - _h_scaled(w - b.a0, sc)) @ b.jumps
    wide = (se > 0).ravel() & (b.a0 < UNIFORM_GAUSSIAN_BELOW * sf)
    if np.any(wide):
        out[wide] = _q(dd[wide] / np.sqrt(s2.ravel()[wide] + b.total_var))
    return np.clip(out, 0.0, 1.0).reshape(d.shape)


# ------------------------------------------------------------------ a transmitter's jitter beyond first order

class JitterTerms(NamedTuple):
    """A transmitter's jitter at each decision, each symbol of the reach moved by its own offset (the module notes, "A
    transmitter's jitter beyond first order").

    Each position c of a decision's reach moves the decision by e_c(delta) when its symbol moves by delta: the response at whole-sample
    offsets taken to second order, g_c(u) = s_c u + k_c u^2 / 2 at u = m h, and linear between them, as a transmitter's hold moves a
    symbol between two whole samples (each output sample the mean of the moved waveform over it). Its offset is the random jitter's,
    Gaussian of RMS ``rj_ui``, beside the dual-Dirac's +-``dd_ui``: at the positions ``two_point`` the error of the offset whole; at the
    others, whose dual-Dirac moves the decision's values already (an exact block's points), the random jitter about +-A less the move at
    +-A, each half; the positions are independent.

    Attributes
    ----------
    slope : numpy.ndarray
        (n, P): s_c, each decision's sensitivity to the offset of the symbol at each position, at no offset (per UI).
    curvature : numpy.ndarray
        (n, P): k_c, the second derivative of the response at whole-sample offsets (per UI^2).
    rj_ui : float
        The random jitter's RMS, UI.
    dd_ui : float
        A, the dual-Dirac's offsets +-A, UI; 0: none.
    two_point : numpy.ndarray
        (P,) bool: the positions whose dual-Dirac offset is taken here (those beyond the positions read exactly, whose offsets are in
        the decisions' values).
    node_ui : float
        h, the spacing of the whole-sample offsets, 1 / M UI for M samples per UI.
    """

    slope: np.ndarray
    curvature: np.ndarray
    rj_ui: float
    dd_ui: float
    two_point: np.ndarray
    node_ui: float


#: each position's error is read over its offset's mean +- this many sigma and the dual-Dirac's A, between whole-sample nodes; beyond
#: the outermost node it continues on the last segment's slope
JITTER_SPAN_SIGMAS = 8.0
#: the error mass a decision's tails may leave to the bound (:func:`_jitter_tails`): the points read by the saddle point are taken in
#: falling order of their decision side's Chernoff bound until the bounds of those left add up to at most this fraction of the
#: probability read
JITTER_SCREEN = 1e-3
#: a position whose spread is below this fraction of the decision's whole noise at every decision joins its Gaussian by its mean and
#: variance: its own shape, a third power of that, reaches no tail
JITTER_MERGE = 0.05
#: points read by the saddle point at a time
_JITTER_CHUNK = 1 << 14
_LOG_SQRT_2PI = 0.5 * float(np.log(2.0 * np.pi))


def _jitter_nodes(terms: JitterTerms) -> np.ndarray:
    """The nodes m (whole-sample offsets m h) the hold's interpolation is read between: from -m to m, m one past the span's reach, at
    least -1 .. 1."""
    reach = JITTER_SPAN_SIGMAS * float(terms.rj_ui) + float(terms.dd_ui)
    m = max(int(np.ceil(reach / float(terms.node_ui))), 1)
    return np.arange(-m, m + 1)


def moved_symbol_error(slope, curvature, delta_ui, node_ui, nodes=None) -> np.ndarray:
    """A decision's change when one symbol moves by ``delta_ui``: s u + k u^2 / 2 at the whole-sample offsets u = m h, linear between
    them (:class:`JitterTerms`), and on the outermost segments' slopes beyond ``nodes`` (default: none, every node).

    Examples
    --------
    Within the first sample either side of no offset the change is linear on each side, with the slopes s +- k h / 2:

    >>> [round(float(moved_symbol_error(1.0, 8.0, d, 0.25)), 6) for d in (-0.125, 0.125, 0.25, 0.5)]
    [0.0, 0.25, 0.5, 1.5]
    """
    s, k, d, h = (np.asarray(x, dtype=float) for x in (slope, curvature, delta_ui, node_ui))
    m = np.floor(d / h)
    if nodes is not None:
        m = np.clip(m, int(nodes[0]), int(nodes[-1]) - 1)
    return -k * h * h * m * (m + 1) / 2 + (s + k * h * (m + 0.5)) * d


def _log_mass(a, b) -> np.ndarray:
    """log(Phi(b) - Phi(a)) for a <= b, each tail on its own side so that nothing cancels."""
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    out = np.empty(a.shape)
    up, lo = a > 0, b < 0
    mid = ~(up | lo)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        qa, qb = log_ndtr(-a[up]), log_ndtr(-b[up])
        out[up] = qa + np.log1p(-np.exp(qb - qa))
        pa, pb = log_ndtr(a[lo]), log_ndtr(b[lo])
        out[lo] = pb + np.log1p(-np.exp(pa - pb))
        out[mid] = np.log1p(-(ndtr(a[mid]) + ndtr(-b[mid])))
    return out


def _segments_cgf(t, s, k, mu, log_w, sigma, h, nodes, centered=False):
    """Each position's K, K', K'' at ``t`` (N, 1) for offsets N(mu_j, sigma^2) with weights exp(log_w_j), the error s u + k u^2 / 2 at
    the nodes and linear between them; s, k (N, P); with ``centered`` the error less its value at mu_j, the random jitter about a
    dual-Dirac's offset whose move the decision's points already hold. Each segment's term is the Gaussian's mass over it, tilted: a
    truncated normal whose moments give the derivatives."""
    m = nodes[:-1].astype(float)                                        # segment m: [m h, (m + 1) h]; the outer two extended
    lo = np.r_[-np.inf, m[1:] * h]
    hi = np.r_[m[1:] * h, np.inf]
    beta = s[..., None] + k[..., None] * h * (m + 0.5)                 # (N, P, S)
    c0 = -k[..., None] * h * h * m * (m + 1) / 2
    tt = t[..., None]
    logs, means, varis = [], [], []
    for mu_j, lw in zip(mu, log_w):
        c = c0 - moved_symbol_error(s, k, mu_j, h, nodes)[..., None] if centered else c0
        nu = mu_j + tt * beta * sigma * sigma                            # the tilted Gaussian's mean
        a, b = (lo - nu) / sigma, (hi - nu) / sigma
        log_z = _log_mass(a, b)
        live = np.isfinite(log_z)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
            pa = np.where(np.isfinite(a), np.exp(-0.5 * a * a - _LOG_SQRT_2PI - log_z), 0.0)
            pb = np.where(np.isfinite(b), np.exp(-0.5 * b * b - _LOG_SQRT_2PI - log_z), 0.0)
            m1 = pa - pb
            m2 = 1.0 + np.where(np.isfinite(a), a * pa, 0.0) - np.where(np.isfinite(b), b * pb, 0.0)
        m1, m2 = np.where(live, m1, 0.0), np.where(live, m2, 1.0)
        logs.append(lw + tt * (c + beta * mu_j) + 0.5 * (tt * beta * sigma) ** 2 + log_z)
        means.append(c + beta * (nu + sigma * m1))
        varis.append(np.maximum(beta * beta * sigma * sigma * (m2 - m1 * m1), 0.0))
    logs, means, varis = np.concatenate(logs, -1), np.concatenate(means, -1), np.concatenate(varis, -1)
    top = np.max(logs, axis=-1, keepdims=True)
    w = np.exp(logs - top)
    tot = np.sum(w, axis=-1, keepdims=True)
    pi = w / tot
    k1 = np.sum(pi * means, axis=-1)
    k2 = np.sum(pi * (varis + (means - k1[..., None]) ** 2), axis=-1)
    return top[..., 0] + np.log(tot[..., 0]), k1, k2


def _points_cgf(t, s, k, e_pm, h, nodes):
    """Each position's K, K', K'' at ``t`` (N, 1) for the two points of a dual-Dirac alone (no random jitter): errors ``e_pm`` (N, P, 2)
    equally likely."""
    logs = np.log(0.5) + t[..., None] * e_pm
    top = np.max(logs, axis=-1, keepdims=True)
    w = np.exp(logs - top)
    tot = np.sum(w, axis=-1, keepdims=True)
    pi = w / tot
    k1 = np.sum(pi * e_pm, axis=-1)
    k2 = np.sum(pi * (e_pm - k1[..., None]) ** 2, axis=-1)
    return top[..., 0] + np.log(tot[..., 0]), k1, k2


def _jitter_groups(terms: JitterTerms, live=None) -> list:
    """The positions by how their offset is taken: ``(positions, offsets' centres, their log weights, centered)``. With a dual-Dirac
    A, the positions ``two_point`` take it here, +-A each half; the others (the exact block, whose dual-Dirac the decisions' points
    hold) take their random jitter about +-A, each half, less the move at +-A (centered). With none, every position about 0."""
    two = np.asarray(terms.two_point, dtype=bool)
    live = np.ones(two.size, dtype=bool) if live is None else live
    a = float(terms.dd_ui)
    if a > 0:
        half = (np.log(0.5),) * 2
        return [(~two & live, (a, -a), half, True), (two & live, (a, -a), half, False)]
    return [(live, (0.0,), (0.0,), False)]


def _jitter_cgf(t, s, k, terms: JitterTerms, nodes, *, per_position: bool = False) -> tuple:
    """The jitter's K, K', K'' at ``t`` (N,), summed over the positions, for the points' terms ``s``, ``k`` (N, P); with
    ``per_position`` each position's, (N, P). A position with no slope and no curvature at any point adds nothing."""
    tt = np.asarray(t, dtype=float)[:, None]
    sig, a, h = float(terms.rj_ui), float(terms.dd_ui), float(terms.node_ui)
    two = np.asarray(terms.two_point, dtype=bool)
    shape = (tt.shape[0], two.size) if per_position else (tt.shape[0],)
    out = [np.zeros(shape) for _ in range(3)]
    live = np.any(s != 0, axis=0) | np.any(k != 0, axis=0)
    for sel, mu, lw, centered in _jitter_groups(terms, live):
        if not np.any(sel):
            continue
        ss, kk = s[:, sel], k[:, sel]
        if centered and sig == 0:                                       # the exact block's dual-Dirac is in the points already
            continue
        if sig > 0:
            got = _segments_cgf(tt, ss, kk, mu, lw, sig, h, nodes, centered=centered)
        elif len(mu) == 2:
            e_pm = np.stack([moved_symbol_error(ss, kk, x, h, nodes) for x in mu], axis=-1)
            got = _points_cgf(tt, ss, kk, e_pm, h, nodes)
        else:
            continue
        for o, g in zip(out, got):
            if per_position:
                o[:, sel] = g
            else:
                o += np.sum(g, axis=-1)
    return tuple(out)


def _uniform_cgf(t, uniform) -> tuple:
    """K, K', K'' of independent uniforms on +-a_i at ``t`` (N,): log(sinh(a t) / (a t)), with its series near 0."""
    t = np.asarray(t, dtype=float)
    out = [np.zeros(t.shape) for _ in range(3)]
    for a in np.abs(np.asarray(uniform, dtype=float).ravel()):
        if a == 0:
            continue
        x = a * t
        ax = np.abs(x)
        small = ax < 1e-2
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            k0 = np.where(small, x * x / 6 - x ** 4 / 180, ax + np.log1p(-np.exp(-2 * ax)) - np.log(2.0) - np.log(np.where(small, 1.0, ax)))
            coth = np.where(small, 1.0, 1.0 / np.tanh(np.where(small, 1.0, x)))
            k1 = np.where(small, x / 3 - x ** 3 / 45, coth - 1.0 / np.where(small, 1.0, x))
            csch2 = np.where(small, 1.0, 1.0 / np.sinh(np.where(small | (ax > 300), 1.0, x)) ** 2)
            csch2 = np.where(ax > 300, 0.0, csch2)
            k2 = np.where(small, 1.0 / 3 - x * x / 15, 1.0 / np.where(small, 1.0, x) ** 2 - csch2)
        out[0] += k0
        out[1] += a * k1
        out[2] += a * a * k2
    return tuple(out)


def _discrete_cgf(t, dv, dp) -> tuple:
    """K, K', K'' of a discrete term (values ``dv``, probabilities ``dp``) at ``t`` (N,)."""
    if dv.size == 1:
        return dv[0] * t, np.full(t.shape, dv[0]), np.zeros(t.shape)
    logs = np.log(np.maximum(dp, 1e-300))[None, :] + t[:, None] * dv[None, :]
    top = np.max(logs, axis=1, keepdims=True)
    w = np.exp(logs - top)
    tot = np.sum(w, axis=1, keepdims=True)
    pi = w / tot
    k1 = pi @ dv
    k2 = np.sum(pi * (dv[None, :] - k1[:, None]) ** 2, axis=1)
    return top[:, 0] + np.log(tot[:, 0]), k1, k2


#: below this |w| a point lies near its mean, where the second order's terms cancel: the first order is read there
_LR2_FROM = 0.5


def _lugannani_rice(t, d, k0, k2, k3=None, k4=None) -> np.ndarray:
    """P(X > d) from the saddle point t (K'(t) = d), K(t) and K''(t): Lugannani and Rice's form, each tail on its own side, with
    Daniels's second-order terms where the third and fourth derivatives ``k3``, ``k4`` are given (lambda_3 and lambda_4, the
    standardized cumulants of the tilted sum) and |w| is at least :data:`_LR2_FROM`; near the mean (|w| below 1e-6) one half."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        w = np.sign(t) * np.sqrt(np.maximum(2.0 * (t * d - k0), 0.0))
        u = t * np.sqrt(k2)
        near = np.abs(w) < 1e-6
        wa = np.where(near, 1.0, np.abs(w))
        ua = np.where(near, 1.0, np.abs(u))
        phi = np.exp(-0.5 * wa * wa - _LOG_SQRT_2PI)
        bracket = _mills(wa) - 1.0 / wa + 1.0 / ua                      # the far side's probability over phi(w), either way
        if k3 is not None:
            v = np.maximum(k2, 1e-300)
            l3 = np.where(t > 0, 1.0, -1.0) * k3 / v ** 1.5              # the far side's variable's
            l4 = k4 / (v * v)
            second = (l4 / 8 - 5 * l3 * l3 / 24) / ua - l3 / (2 * ua * ua) - 1.0 / ua ** 3 + 1.0 / wa ** 3
            bracket = bracket + np.where(wa >= _LR2_FROM, second, 0.0)
        tail = phi * bracket
        out = np.where(w > 0, tail, 1.0 - tail)
    return np.clip(np.where(near, 0.5, out), 0.0, 1.0)


def _jitter_tails(d, flip, rows, sigma, terms: JitterTerms, uniform, dv, dp) -> np.ndarray:
    """P(X > d) at each point: X the jitter's terms of decision ``rows`` (mirrored where ``flip``), beside a Gaussian of RMS ``sigma``
    (per point), the bounded term ``uniform`` and the discrete term ``(dv, dp)``; read by the saddle point (:func:`_lugannani_rice`)
    on the sum's cumulant generating function, each term's own.

    A position whose spread is below :data:`JITTER_MERGE` of the decision's whole noise at every decision joins its Gaussian by its
    mean and variance. A position alone, with nothing beside it, is read in closed form (:func:`_lone_tail`). The rest are read by each
    decision's sides: each side is bounded by Chernoff's bound at its nearest point, exp(K(t0) - t0 d), t0 the saddle point of the
    side's Gaussian of the same mean and variance there, which every point of the side, lying farther, stays under; the sides are read
    in falling order of their bounds times their points until the bounds of those left add up to at most :data:`JITTER_SCREEN` of the
    probability read, and those left take a Gaussian of the terms' mean and variance, at most their bound."""
    d = np.asarray(d, dtype=float).ravel()
    n = d.size
    out = np.zeros(n)
    if not n:
        return out
    nodes = _jitter_nodes(terms)
    sign = np.where(flip, -1.0, 1.0)
    s_all = np.asarray(terms.slope, dtype=float)
    k_all = np.asarray(terms.curvature, dtype=float)
    unif = np.abs(np.asarray(uniform, dtype=float).ravel()) if uniform is not None else np.zeros(0)
    sig_all = np.asarray(sigma, dtype=float) if np.ndim(sigma) else np.full(n, float(sigma))
    dec, index = np.unique(rows, return_inverse=True)
    # each decision's mean and variance by position (the cumulants at 0); the positions too small to shape a tail join its Gaussian
    m1, m2 = _position_moments(s_all[dec], k_all[dec], terms, nodes)
    u_var = float(np.sum(unif ** 2) / 3.0)
    d_mean = float(dp @ dv) / float(np.sum(dp))
    d_var = float(dp @ (dv - d_mean) ** 2) / float(np.sum(dp))
    total = np.sum(m2, axis=1) + np.square(sig_all[np.unique(index, return_index=True)[1]]) + u_var + d_var
    small = np.all(m2 < (JITTER_MERGE ** 2) * total[:, None], axis=0)      # (P,): every decision's spread there below the fraction
    lone_ok = not unif.size and dv.size == 1 and dv[0] == 0 and not np.any(sig_all > 0)
    if np.any(small) and not lone_ok:
        s_all, k_all = s_all.copy(), k_all.copy()
        s_all[:, small] = 0.0
        k_all[:, small] = 0.0
        d = d - sign * np.sum(m1[:, small], axis=1)[index]
        sig_all = np.sqrt(sig_all * sig_all + np.sum(m2[:, small], axis=1)[index])
        m1, m2 = m1[:, ~small], m2[:, ~small]
    m1, m2 = np.sum(m1, axis=1), np.sum(m2, axis=1)
    mean = sign * (m1[index] + d_mean)
    var = m2[index] + np.square(sig_all) + u_var + d_var
    gap = d - mean
    with np.errstate(divide="ignore", invalid="ignore", under="ignore"):
        gauss = np.where(var > 0, _q(gap / np.sqrt(np.maximum(var, 1e-300))), (gap < 0).astype(float))
    # a position alone, nothing beside it (no Gaussian, bounded or discrete term, no other position): its own distribution, closed form
    live = np.ones(n, dtype=bool)
    if lone_ok:
        on = (s_all != 0) | (k_all != 0)
        lone = (np.sum(on, axis=1) == 1)[rows]
        if np.any(lone):
            alone = np.flatnonzero(lone)
            c = np.argmax(on[rows[alone]], axis=1)
            two = np.asarray(terms.two_point, dtype=bool)
            for pos in np.unique(c):
                at = alone[c == pos]
                out[at] = _lone_tail(d[at], sign[at] * s_all[rows[at], pos], sign[at] * k_all[rows[at], pos], terms, bool(two[pos]), nodes)
            live[alone] = False
    # each decision's side bounded by Chernoff's bound at its nearest point, exp(K(t0) - t0 d), t0 the Gaussian's saddle point there:
    # every point of the side lies farther, so below it
    group = index * 2 + flip.astype(np.int64)
    groups, g_of = np.unique(group[live], return_inverse=True)
    pts = np.flatnonzero(live)
    nearest = np.full(groups.size, np.inf)
    np.minimum.at(nearest, g_of, d[pts])
    first = np.zeros(groups.size, dtype=np.int64)
    first[g_of[::-1]] = pts[::-1]                                       # a point of each group, for its decision, side and noise
    bound = np.ones(groups.size)
    t0 = np.zeros(groups.size)
    g_gap = nearest - mean[first]
    far = g_gap > 0
    if np.any(far):
        f = first[far]
        t0[far] = g_gap[far] / np.maximum(var[f], 1e-300)
        g_far = np.flatnonzero(far)
        for i in range(0, g_far.size, _JITTER_CHUNK):
            g, fi = g_far[i: i + _JITTER_CHUNK], f[i: i + _JITTER_CHUNK]
            k0 = _saddle_cgf(t0[g], sign[fi], s_all[rows[fi]], k_all[rows[fi]], sig_all[fi], terms, nodes, unif, dv, dp)[0]
            with np.errstate(over="ignore", under="ignore"):
                bound[g] = np.minimum(np.exp(k0 - t0[g] * nearest[g]), 1.0)
    size = np.bincount(g_of, minlength=groups.size)
    order = np.argsort(-bound * size, kind="stable")
    left = np.cumsum((bound * size)[order][::-1])[::-1]                 # left[i]: the bounds of the groups order[i:], each its points
    by_group = np.argsort(g_of, kind="stable")
    starts = np.r_[0, np.cumsum(size)]
    read = float(np.sum(out))
    done = 0
    while done < groups.size:
        if done and left[done] <= JITTER_SCREEN * read:
            break
        take = order[done: done + max(1, _JITTER_CHUNK // max(int(np.max(size)), 1))]
        idx = pts[np.concatenate([by_group[starts[g]: starts[g + 1]] for g in take])]
        start = np.repeat(t0[take], size[take])
        out[idx] = _saddle_points(d[idx], sign[idx], s_all[rows[idx]], k_all[rows[idx]], sig_all[idx], terms, nodes, unif, dv, dp,
                                  t_start=start)
        read += float(np.sum(out[idx]))
        done += take.size
    if done < groups.size:                                               # the groups the bound leaves: a Gaussian, at most the bound
        rest_g = order[done:]
        idx = pts[np.concatenate([by_group[starts[g]: starts[g + 1]] for g in rest_g])]
        cap = np.repeat(bound[rest_g], size[rest_g])
        out[idx] = np.minimum(gauss[idx], cap)
    return out


def _lone_tail(d, s, k, terms: JitterTerms, two: bool, nodes) -> np.ndarray:
    """P(e > d) for one position alone (nothing beside it), in closed form: on each segment between the nodes its error c + beta delta
    passes d over an interval of the offset, whose Gaussian mass (about 0, or about +-A with a dual-Dirac, each half) is a difference of
    Phi; with no random jitter the two points themselves."""
    sig, a, h = float(terms.rj_ui), float(terms.dd_ui), float(terms.node_ui)
    centered = (not two) and a > 0                                      # the exact block's: its random jitter about +-A, less the move
    mus, ws = ((a, -a), (0.5, 0.5)) if a > 0 else ((0.0,), (1.0,))
    out = np.zeros(d.size)
    if sig == 0:
        for mu, w in zip(mus, ws):
            out += w * ((0.0 if centered else moved_symbol_error(s, k, mu, h, nodes)) > d)
        return out
    m = nodes[:-1].astype(float)
    lo = np.r_[-np.inf, m[1:] * h]
    hi = np.r_[m[1:] * h, np.inf]
    for mu, w in zip(mus, ws):
        dd = d + moved_symbol_error(s, k, mu, h, nodes) if centered else d
        for mm, a_, b_ in zip(m, lo, hi):
            beta = s + k * h * (mm + 0.5)
            c = -k * h * h * mm * (mm + 1) / 2
            with np.errstate(divide="ignore", invalid="ignore"):
                x0 = np.where(beta != 0, (dd - c) / np.where(beta != 0, beta, 1.0), np.where(c > dd, -np.inf, np.inf))
            lo2 = np.where(beta > 0, np.maximum(a_, x0), np.where(beta < 0, a_, np.where(c > dd, a_, b_)))
            hi2 = np.where(beta > 0, b_, np.where(beta < 0, np.minimum(b_, x0), b_))
            za, zb = (lo2 - mu) / sig, (hi2 - mu) / sig
            out += w * np.where(zb > za, np.exp(_log_mass(za, np.maximum(zb, za))), 0.0)
    return np.clip(out, 0.0, 1.0)


def _saddle_cgf(t, sign, s, k, sigma, terms, nodes, unif, dv, dp) -> tuple:
    """K, K', K'' at ``t`` of each point's sum: the jitter's terms (mirrored where ``sign`` is -1, the side below a level), its
    Gaussian of RMS ``sigma``, the bounded term's uniforms ``unif`` and the discrete term ``(dv, dp)``, mirrored with its point."""
    t = np.asarray(t, dtype=float)
    k0, k1, k2 = _jitter_cgf(t, sign[:, None] * s, sign[:, None] * k, terms, nodes)
    v = np.square(sigma)
    k0 = k0 + 0.5 * v * t * t
    k1 = k1 + v * t
    k2 = k2 + v
    if unif.size:
        u0, u1, u2 = _uniform_cgf(t, unif)
        k0, k1, k2 = k0 + u0, k1 + u1, k2 + u2
    if dv.size > 1 or dv[0] != 0:
        a0, a1, a2 = (np.empty(t.shape) for _ in range(3))
        for sgn in (1.0, -1.0):
            on = sign == sgn
            if np.any(on):
                a0[on], a1[on], a2[on] = _discrete_cgf(t[on], sgn * dv, dp)
        k0, k1, k2 = k0 + a0, k1 + a1, k2 + a2
    return k0, k1, k2


def _saddle_points(d, sign, s, k, sigma, terms, nodes, unif, dv, dp, *, t_start=None) -> np.ndarray:
    """P(X > d) at each point by the saddle point: Newton's steps on K'(t) = d from ``t_start`` (default the Gaussian's saddle
    point), kept within the bracket the steps have found; ``sign`` -1 mirrors a point's terms (the side below its level)."""

    def cgf(t, at):
        return _saddle_cgf(t, sign[at], s[at], k[at], sigma[at], terms, nodes, unif, dv, dp)

    every = np.arange(d.size)
    if t_start is None:
        _, m1, v0 = cgf(np.zeros(d.size), every)
        t = (d - m1) / np.maximum(v0, 1e-300)
    else:
        t = np.asarray(t_start, dtype=float).copy()
    lo, hi = np.full(d.size, -np.inf), np.full(d.size, np.inf)
    k0, k2 = np.zeros(d.size), np.ones(d.size)
    live = every
    for _ in range(60):                                                 # Newton's steps on the points not yet settled
        a0, a1, a2 = cgf(t[live], live)
        k0[live], k2[live] = a0, a2
        f = a1 - d[live]
        tl = t[live]
        hi[live] = np.where(f > 0, np.minimum(hi[live], tl), hi[live])
        lo[live] = np.where(f <= 0, np.maximum(lo[live], tl), lo[live])
        tn = tl - f / np.maximum(a2, 1e-300)
        # settled: the step below 1e-9 of t (Lugannani and Rice's w then moves by some 1e-18 of w^2) or K' at d
        settled = (np.abs(tn - tl) <= 1e-9 * np.abs(tl) + 1e-300) | (np.abs(f) <= 1e-14 * np.sqrt(np.maximum(a2, 0.0)))
        l_, h_ = lo[live], hi[live]
        bad = ~((tn >= l_) & (tn <= h_)) & ~settled
        with np.errstate(invalid="ignore"):
            mid = np.where(np.isfinite(l_) & np.isfinite(h_), 0.5 * (l_ + h_),
                           np.where(np.isfinite(h_), h_ - 2 * np.abs(h_) - 1, l_ + 2 * np.abs(l_) + 1))
        t[live] = np.where(bad, mid, np.where(settled, tl, tn))         # a settled point keeps its t, and K and K'' there
        live = live[~settled]
        if not live.size:
            break
    if live.size:
        b0, _, b2 = cgf(t[live], live)
        k0[live], k2[live] = b0, b2
    e = 1e-3 / np.sqrt(np.maximum(k2, 1e-300))                          # K''' and K'''' from K'' either side of the saddle point
    k2p, k2m = cgf(t + e, every)[2], cgf(t - e, every)[2]
    return _lugannani_rice(t, d, k0, k2, (k2p - k2m) / (2 * e), (k2p - 2 * k2 + k2m) / (e * e))


def _moment_weights(terms: JitterTerms, nodes, mus, ws, centered: bool) -> tuple:
    """The constants of a position's first two moments: its error c_m + beta_m delta on segment m, c_m = k C_m and
    beta_m = s + k B_m, so E[e] = s a1 + k a2 and E[e^2] = s^2 g1 + 2 s k g2 + k^2 g3, each a sum over the segments of the offset's
    Gaussian mass and partial moments there (about each of ``mus``, weights ``ws``), which do not depend on s or k; with ``centered``
    the error less its value at the centre, s mu + k G_mu, which moves the constants by mu and G_mu."""
    sig, h = float(terms.rj_ui), float(terms.node_ui)
    m = nodes[:-1].astype(float)
    lo, hi = np.r_[-np.inf, m[1:] * h], np.r_[m[1:] * h, np.inf]
    c_m, b_m = -h * h * m * (m + 1) / 2, h * (m + 0.5)
    a1 = a2 = g1 = g2 = g3 = 0.0
    for mu, w in zip(mus, ws):
        if sig == 0:                                                    # the offset itself, on its segment
            j = int(np.clip(np.searchsorted(m[1:] * h, mu, side="right"), 0, m.size - 1))
            p0, e1, e2 = np.eye(m.size)[j], np.eye(m.size)[j] * mu, np.eye(m.size)[j] * mu * mu
        else:
            za, zb = (lo - mu) / sig, (hi - mu) / sig
            p0 = ndtr(zb) - ndtr(za)
            pa = np.where(np.isfinite(za), np.exp(-0.5 * np.square(np.where(np.isfinite(za), za, 0.0))) / np.sqrt(2 * np.pi), 0.0)
            pb = np.where(np.isfinite(zb), np.exp(-0.5 * np.square(np.where(np.isfinite(zb), zb, 0.0))) / np.sqrt(2 * np.pi), 0.0)
            za_pa = np.where(np.isfinite(za), np.where(np.isfinite(za), za, 0.0) * pa, 0.0)
            zb_pb = np.where(np.isfinite(zb), np.where(np.isfinite(zb), zb, 0.0) * pb, 0.0)
            e1 = mu * p0 + sig * (pa - pb)
            e2 = (mu * mu + sig * sig) * p0 + 2 * mu * sig * (pa - pb) + sig * sig * (za_pa - zb_pb)
        x1, x2 = np.sum(e1), np.sum(c_m * p0 + b_m * e1)
        y1, y2, y3 = np.sum(e2), np.sum(c_m * e1 + b_m * e2), np.sum(c_m * c_m * p0 + 2 * c_m * b_m * e1 + b_m * b_m * e2)
        if centered:                                                    # less s mu + k G at the centre
            g = float(moved_symbol_error(0.0, 1.0, mu, h, nodes))
            y1, y2, y3 = y1 - 2 * mu * x1 + mu * mu, y2 - mu * x2 - g * x1 + mu * g, y3 - 2 * g * x2 + g * g
            x1, x2 = x1 - mu, x2 - g
        a1, a2, g1, g2, g3 = a1 + w * x1, a2 + w * x2, g1 + w * y1, g2 + w * y2, g3 + w * y3
    return a1, a2, g1, g2, g3


def _position_moments(s, k, terms: JitterTerms, nodes=None) -> tuple:
    """Each position's mean and variance at each point, (N, P), in closed form (:func:`_moment_weights`)."""
    nodes = _jitter_nodes(terms) if nodes is None else nodes
    s, k = np.asarray(s, dtype=float), np.asarray(k, dtype=float)
    mean, var = np.zeros(s.shape), np.zeros(s.shape)
    for sel, mus, lws, centered in _jitter_groups(terms):
        if not np.any(sel) or (centered and float(terms.rj_ui) == 0):
            continue
        a1, a2, g1, g2, g3 = _moment_weights(terms, nodes, mus, np.exp(lws), centered)
        ss, kk = s[:, sel], k[:, sel]
        m1 = ss * a1 + kk * a2
        mean[:, sel] = m1
        var[:, sel] = np.maximum(ss * ss * g1 + 2 * ss * kk * g2 + kk * kk * g3 - m1 * m1, 0.0)
    return mean, var


def _jitter_moments(rows, terms: JitterTerms) -> tuple:
    """The jitter's mean and variance at each decision of ``rows``, the positions' summed (:func:`_position_moments`)."""
    mean, var = _position_moments(np.asarray(terms.slope, dtype=float)[rows], np.asarray(terms.curvature, dtype=float)[rows], terms)
    return np.sum(mean, axis=1), np.sum(var, axis=1)


class PatternErrors(NamedTuple):
    """Error probabilities of each pattern.

    Attributes
    ----------
    up, down : numpy.ndarray
        Each pattern's probability of crossing the threshold above its level, and the one below (0 at the outer levels).
    ser : float
        The symbol error ratio: the weighted mean of ``up + down``.
    level_ser : numpy.ndarray
        The same per level, given the level.
    """

    up: np.ndarray
    down: np.ndarray
    ser: float
    level_ser: np.ndarray


def _additive(additive, level):
    """The independent term of a level: a pair common to all, or a list of pairs, one per level."""
    if additive is None:
        return np.zeros(1), np.ones(1)
    v, p = additive[level] if isinstance(additive, list) else additive
    return np.asarray(v, dtype=float).ravel(), np.asarray(p, dtype=float).ravel()


def _jitter_errors(v, s, m, t, n_levels, additive, uniform, jitter: JitterTerms):
    """Each pattern's ``up`` and ``down`` with a transmitter's jitter beyond the Gaussian (:func:`_jitter_tails`), every point of every
    level and side read together, so that the bound leaves at most a fraction of the whole."""
    up, down = np.zeros(m.size), np.zeros(m.size)
    j = v.shape[1]
    per_level = isinstance(additive, list)
    groups = [list(range(n_levels))] if not per_level else [[k] for k in range(n_levels)]
    for levels in groups:
        d, flip, rows, own, side = [], [], [], [], []
        for level in levels:
            r = np.flatnonzero(m == level)
            if not r.size:
                continue
            if level < n_levels - 1:
                d.append((t[level] - v[r]).ravel())
                flip.append(np.zeros(r.size * j, dtype=bool))
                rows.append(np.repeat(r, j))
                side.append(np.zeros(r.size * j, dtype=bool))
            if level > 0:
                d.append((v[r] - t[level - 1]).ravel())
                flip.append(np.ones(r.size * j, dtype=bool))
                rows.append(np.repeat(r, j))
                side.append(np.ones(r.size * j, dtype=bool))
        if not d:
            continue
        d, flip, rows, side = np.concatenate(d), np.concatenate(flip), np.concatenate(rows), np.concatenate(side)
        dv, dp = _additive(additive, levels[0])
        p = _jitter_tails(d, flip, rows, s[rows], jitter, uniform, dv, dp / np.sum(dp))
        up += np.bincount(rows[~side], weights=p[~side], minlength=m.size) / j
        down += np.bincount(rows[side], weights=p[side], minlength=m.size) / j
    return up, down


def pattern_error_probability(values, sigma, main, thresholds, *, weights=None, additive=None, uniform=None,
                              jitter: JitterTerms | None = None) -> PatternErrors:
    """Each pattern's probability of a wrong decision: Gaussian noise of its own width, an independent discrete term, an
    independent bounded term, a transmitter's jitter beyond the Gaussian, and the average over a few sampling instants.

    Parameters
    ----------
    values : array_like
        Noiseless decision samples, shape (n,) or (n, J): J instants, equally likely (a dual-Dirac jitter's two).
    sigma : array_like
        Each pattern's Gaussian noise, RMS, shape (n,); 0 is noiseless.
    main : array_like of int
        Each pattern's level, 0 .. L - 1.
    thresholds : array_like
        The L - 1 thresholds, increasing.
    weights : array_like, optional
        Each pattern's probability; default equal.
    additive : tuple or list of tuple, optional
        ``(values, probabilities)`` of an independent term added to every pattern (a linear tail), or a list of such pairs, one
        per level (the tail with a level's interference). None: none.
    uniform : array_like, optional
        The half-widths a_i of independent errors, each uniform on +-a_i, added to every pattern: an ADC's quantization error
        through the taps that follow it, a_i = |c_i| LSB / 2 (the module notes, "A bounded term"). None or empty:
        none, and the result is that of no such argument, to the bit.
    jitter : JitterTerms, optional
        A transmitter's jitter at each pattern beyond the Gaussian, each symbol of its reach by its own distribution (the module notes, "A transmitter's jitter beyond first order"): with it every term is read by the saddle point on the sum's
        cumulant generating function, the bounded term by its own (a uniform's, log(sinh(a t) / (a t))). None: none, and the result is
        that of no such argument, to the bit.

    Returns
    -------
    PatternErrors

    Examples
    --------
    Two levels at 0 and 4 with the threshold at 3, one sigma of noise:

    >>> e = pattern_error_probability([0.0, 4.0], [1.0, 1.0], [0, 1], [3.0])
    >>> round(float(e.up[0]), 6), round(float(e.down[1]), 6), float(e.down[0])
    (0.00135, 0.158655, 0.0)

    With no Gaussian, an error uniform on +-0.9 below the distance 1 gives none at all; on +-2, a quarter of its range lies beyond:

    >>> [float(pattern_error_probability([0.0], [0.0], [0], [1.0], uniform=[a]).ser) for a in (0.9, 2.0)]
    [0.0, 0.25]
    """
    v = np.asarray(values, dtype=float)
    v = v[:, None] if v.ndim == 1 else v
    s = np.asarray(sigma, dtype=float).ravel()
    m = np.asarray(main, dtype=np.int64).ravel()
    t = np.asarray(thresholds, dtype=float).ravel()
    n_levels = t.size + 1
    w = np.full(m.size, 1.0 / m.size) if weights is None else np.asarray(weights, dtype=float).ravel() / np.sum(weights)
    up, down = np.zeros(m.size), np.zeros(m.size)
    tiny = np.finfo(float).tiny
    bounded = uniform is not None and np.any(np.asarray(uniform, dtype=float) != 0)
    sigma_min = float(np.min(s[s > 0])) if bounded and np.any(s > 0) else 0.0
    if jitter is not None:                                             # a transmitter's jitter beyond the Gaussian
        up, down = _jitter_errors(v, s, m, t, n_levels, additive, uniform if bounded else None, jitter)
        per = up + down
        level_ser = np.array([np.sum(w[m == k] * per[m == k]) / max(np.sum(w[m == k]), tiny) for k in range(n_levels)])
        return PatternErrors(up, down, float(np.sum(w * per)), level_ser)
    for level in range(n_levels):
        rows = np.flatnonzero(m == level)
        if not rows.size:
            continue
        dv, dp = _additive(additive, level)
        if bounded:                                                    # the bounded term
            b = _bounded(uniform, sigma_min, dv, dp)
            if b.merged:                                               # the discrete term is in its density
                dv, dp = np.zeros(1), np.ones(1)
            x = v[rows][:, :, None] + dv[None, None, :]
            sd = s[rows][:, None, None]
            if level < n_levels - 1:
                up[rows] = np.mean(_bounded_tail(t[level] - x, sd, b) @ dp, axis=1)
            if level > 0:
                down[rows] = np.mean(_bounded_tail(x - t[level - 1], sd, b) @ dp, axis=1)
            continue
        x = v[rows][:, :, None] + dv[None, None, :]                    # (n, J, D)
        sd = np.maximum(s[rows], tiny)[:, None, None]
        if level < n_levels - 1:
            up[rows] = np.mean(_q((t[level] - x) / sd) @ dp, axis=1)
        if level > 0:
            down[rows] = np.mean(_q((x - t[level - 1]) / sd) @ dp, axis=1)
    per = up + down
    level_ser = np.array([np.sum(w[m == k] * per[m == k]) / max(np.sum(w[m == k]), tiny) for k in range(n_levels)])
    return PatternErrors(up, down, float(np.sum(w * per)), level_ser)


def pattern_level_pdfs(values, sigma, main, n_levels: int, bin_v: float, *, weights=None, additive=None, lo_v=None, hi_v=None,
                       sigma_step: float = 1e-3, span_sigmas: float = 9.0, uniform=None, jitter: JitterTerms | None = None
                       ) -> list[BinnedPdf]:
    """The PDF of each level's decision sample: the mixture over its patterns of their Gaussians, with an independent discrete
    term and an independent bounded term, on one voltage grid.

    The patterns are grouped by their noise width, in steps of ``sigma_step`` relative, and each group's samples are binned and
    convolved with that group's Gaussian. The bounded term's density, each error binned exactly on the grid and the bins convolved
    (:func:`~linkelf.core.analysis.slicer_noise.quantization_noise_pdf`), is convolved onto each level's last. A
    transmitter's jitter beyond the Gaussian (``jitter``) enters each pattern by its mean and variance: its samples
    moved by the mean, its Gaussian widened by the variance.

    Parameters
    ----------
    values, sigma, main, weights, additive, uniform, jitter
        As :func:`pattern_error_probability`.
    n_levels : int
    bin_v : float
        The grid's bin.
    lo_v, hi_v : float, optional
        The grid's span; default: the samples' range widened by ``span_sigmas`` of the widest noise and the terms' extents.
    sigma_step : float, default 1e-3
    span_sigmas : float, default 9

    Returns
    -------
    list of BinnedPdf
        One per level on the same grid, each summing to that level's share of the probability.

    Examples
    --------
    >>> p = pattern_level_pdfs([0.0, 1.0], [0.1, 0.1], [0, 1], 2, 0.01)
    >>> [round(float(q.y.sum()), 6) for q in p], round(float(p[1].x_v[np.argmax(p[1].y)]), 6)
    ([0.5, 0.5], 1.0)

    A noiseless level beside an error uniform on +-0.105: its PDF spread over the 21 bins about it, its share kept.

    >>> p = pattern_level_pdfs([0.0, 1.0], [0.0, 0.0], [0, 1], 2, 0.01, uniform=[0.105])
    >>> int(np.sum(p[0].y > 1e-9)), round(float(p[0].y.sum()), 6)
    (21, 0.5)
    """
    v = np.asarray(values, dtype=float)
    v = v[:, None] if v.ndim == 1 else v
    s = np.asarray(sigma, dtype=float).ravel()
    m = np.asarray(main, dtype=np.int64).ravel()
    w = np.full(m.size, 1.0 / m.size) if weights is None else np.asarray(weights, dtype=float).ravel() / np.sum(weights)
    if jitter is not None:                                             # its mean and variance per pattern
        mean, var = _jitter_moments(np.arange(m.size), jitter)
        v = v + mean[:, None]
        s = np.sqrt(s * s + var)
    extent = 0.0
    for level in range(n_levels):
        dv, _ = _additive(additive, level)
        extent = max(extent, float(np.max(np.abs(dv))))
    bounded = None
    if uniform is not None and np.any(np.asarray(uniform, dtype=float) != 0):      # the bounded term
        bounded = quantization_noise_pdf(2.0, np.abs(np.asarray(uniform, dtype=float).ravel()), float(bin_v))
        extent += float(np.sum(np.abs(np.asarray(uniform, dtype=float)))) + bin_v
    smax = float(np.max(s)) if s.size else 0.0
    lo = float(np.min(v)) - span_sigmas * smax - extent - 2 * bin_v if lo_v is None else float(lo_v)
    hi = float(np.max(v)) + span_sigmas * smax + extent + 2 * bin_v if hi_v is None else float(hi_v)
    first = int(np.floor(lo / bin_v))
    size = int(np.ceil(hi / bin_v)) - first + 1
    out = []
    positive = s > 0
    groups = np.zeros(s.size, dtype=np.int64)
    if np.any(positive):
        groups[positive] = 1 + np.round(np.log(s[positive] / np.min(s[positive])) / np.log1p(sigma_step)).astype(np.int64)
    for level in range(n_levels):
        rows = m == level
        y = np.zeros(size)
        for g in np.unique(groups[rows]):
            sel = rows & (groups == g)
            idx = np.round(v[sel] / bin_v).astype(np.int64) - first
            hist = np.bincount(np.clip(idx, 0, size - 1).ravel(), weights=np.repeat(w[sel] / v.shape[1], v.shape[1]),
                               minlength=size)
            if g == 0:
                y += hist
                continue
            sd = float(np.exp(np.mean(np.log(s[sel]))))
            half = int(np.ceil(span_sigmas * sd / bin_v))
            k = np.arange(-half, half + 1) * bin_v
            ker = np.exp(-0.5 * (k / sd) ** 2)
            y += fftconvolve(hist, ker / ker.sum(), mode="same") if half else hist
        dv, dp = _additive(additive, level)
        if dv.size > 1 or dv[0] != 0:
            shift = np.round(dv / bin_v).astype(np.int64)
            full = np.convolve(y, np.bincount(shift - shift.min(), weights=dp))
            j = np.arange(size) - shift.min()
            ok = (j >= 0) & (j < full.size)
            y = np.zeros(size)
            y[ok] = full[j[ok]]
        if bounded is not None and bounded.y.size > 1:                  # symmetric about 0, an odd number of bins
            y = fftconvolve(y, bounded.y, mode="same")
        out.append(BinnedPdf(first, np.maximum(y, 0.0), float(bin_v)))
    return out


class LevelMargins(NamedTuple):
    """The figure of each side of each level's eye.

    Attributes
    ----------
    signal_v : numpy.ndarray
        Shape (L, 2): the distance from the level's centre to its threshold below (column 0) and above (column 1); NaN where
        there is none (the outer sides).
    interference_v : numpy.ndarray
        The same sides: how far from the centre the level's interference and noise reach with the target probability.
    margin_db : numpy.ndarray
        20 log10(signal / interference), NaN on the outer sides, and -inf on a closed side: one whose threshold lies at or past its
        level (a signal at or below 0), which errs with no noise at all.
    worst_db : float
        The smallest, -inf where a side is closed.
    """

    signal_v: np.ndarray
    interference_v: np.ndarray
    margin_db: np.ndarray
    worst_db: float


def _tails_at(x, y, probability, bin_centre) -> tuple[float, float]:
    """The voltages on the bins ``x`` below which and above which the normalized mass ``y`` holds ``probability``: each tail's
    reach as A_ni is read in IEEE Std 802.3-2022 93A.1.7, Equation (93A-37), between the bins' centres where the tail's cumulative
    probability crosses ``probability`` (:func:`~linkelf.core.analysis.eye.amplitude_at_probability_v`), or with
    ``bin_centre`` at the centre of the first bin past it."""
    if bin_centre:                                                    # the reference form: on the grid
        i = int(np.searchsorted(np.cumsum(y), probability, side="right"))
        j = int(np.searchsorted(np.cumsum(y[::-1]), probability, side="right"))
        return float(x[min(i, x.size - 1)]), float(x[::-1][min(j, x.size - 1)])
    lo = EYE.amplitude_at_probability_v(x, np.cumsum(y), probability)
    hi = EYE.amplitude_at_probability_v(-x[::-1], np.cumsum(y[::-1]), probability)      # the upper tail, on its own rising axis
    return float(lo), -float(hi)


def level_side_margins(pdfs, centers_v, thresholds, probability, *, bin_centre=False) -> LevelMargins:
    """The margin of each side of each level's eye, in dB: its distance to the threshold over the interference and noise that its
    PDF reaches with ``probability`` on that side.

    For a linear link every inner side has the same interference, the level's PDF shifted, and this is 20 log10(A_s / A_ni) of
    802.3 93A.1.7 (Eq. (93A-1)) read at the detector error ratio. Each level's PDF is taken given the level, so the
    probability is per level and per side. The reach is read as A_ni is (Equation (93A-37)): between the bins' centres, where the
    cumulative probability of the tail crosses ``probability`` (:func:`~linkelf.core.analysis.eye.amplitude_at_probability_v`).

    A side whose threshold lies at or past its level's centre (the eye closed on that side: given thresholds that cross a level, or a
    link that inverts against its slicer's levels) errs with no noise at all, so no ratio of distances holds it: its margin is
    -inf dB, and so is the worst. An outer side has no threshold, so no margin (NaN).

    Parameters
    ----------
    pdfs : sequence of BinnedPdf
        One per level, as :func:`pattern_level_pdfs` gives them (each may sum to its share; it is normalized here).
    centers_v : array_like
        Each level's centre, its mean decision sample.
    thresholds : array_like
        The L - 1 thresholds, increasing.
    probability : float
        The target, such as the detector error ratio.
    bin_centre : bool, default False
        Verification switch (``noise-ani-bin-centre``). True reads each reach at the centre of the first bin past
        ``probability``, on the grid.

    Returns
    -------
    LevelMargins

    Examples
    --------
    Two levels at -1 and 1 with uniform interference of +-0.5 and the threshold at 0:

    >>> from linkelf.core.operators.distributions import BinnedPdf
    >>> flat = np.full(101, 1 / 101)
    >>> pdfs = [BinnedPdf(-150, flat, 0.01), BinnedPdf(50, flat, 0.01)]
    >>> r = level_side_margins(pdfs, [-1.0, 1.0], [0.0], 1e-3)
    >>> round(r.worst_db, 3)
    6.021
    """
    c = np.asarray(centers_v, dtype=float).ravel()
    t = np.asarray(thresholds, dtype=float).ravel()
    n_levels = c.size
    sig = np.full((n_levels, 2), np.nan)
    ani = np.full((n_levels, 2), np.nan)
    for level, pdf in enumerate(pdfs):
        y = np.asarray(pdf.y, dtype=float)
        y = y / y.sum()
        below, above = _tails_at(pdf.x_v, y, probability, bin_centre)
        if level > 0:                                                 # the side below
            ani[level, 0] = c[level] - below
            sig[level, 0] = c[level] - t[level - 1]
        if level < n_levels - 1:                                      # the side above
            ani[level, 1] = above - c[level]
            sig[level, 1] = t[level] - c[level]
    return _margins(sig, ani)


def _margins(sig, ani) -> LevelMargins:
    """Each side's margin, 20 log10(sig / ani), and the worst; a side whose threshold lies at or past its level (``sig`` at or below
    0) is closed, -inf dB, and an outer side (``sig`` NaN) has none."""
    with np.errstate(divide="ignore", invalid="ignore"):
        margin = 20 * np.log10(sig / ani)
    margin[sig <= 0] = -np.inf                                        # closed: it errs with no noise at all
    return LevelMargins(sig, ani, margin, float(np.nanmin(margin)))


def _closed_sides(margins: LevelMargins) -> list[tuple[int, int, float]]:
    """Each closed side of ``margins`` (its threshold at or past its level) as ``(level, toward, past_v)``: the level,
    the level its side faces, and how far its threshold lies past the level's centre (0: at it).

    Examples
    --------
    >>> m = _margins(np.array([[np.nan, 0.5], [-0.2, 0.5], [0.5, np.nan]]), np.full((3, 2), 0.25))
    >>> _closed_sides(m), m.worst_db
    ([(1, 0, 0.2)], -inf)
    """
    sig = np.asarray(margins.signal_v, dtype=float)
    return [(int(k), int(k) - 1 if side == 0 else int(k) + 1, float(-sig[k, side])) for k, side in zip(*np.nonzero(sig <= 0))]


def _closed_side_note(where: str, margins: LevelMargins) -> str | None:
    """A run's warning naming each closed side of ``margins``, or None when no side is closed; ``where`` names the
    run's path. The levels are counted from the lowest symbol, each side by the level it faces, and how far its threshold lies past
    the level is in the decision's units (V).

    Examples
    --------
    >>> m = _margins(np.array([[np.nan, 0.5], [-0.2, 0.5], [0.5, np.nan]]), np.full((3, 2), 0.25))
    >>> _closed_side_note("the pattern path", m)[:92]
    'the pattern path: a side whose threshold lies at or past its level errs with no noise at all'
    >>> _closed_side_note("the pattern path", m)[-81:]
    'closed here: level 1, its side toward level 0, the threshold 0.2 V past the level'
    >>> _closed_side_note("the walk", _margins(np.array([[np.nan, 0.5], [0.5, np.nan]]), np.full((2, 2), 0.25))) is None
    True
    """
    closed = _closed_sides(margins)
    if not closed:
        return None
    each = "; ".join(f"level {k}, its side toward level {j}, the threshold " + ("at the level" if past == 0 else f"{past:.4g} V past the level")
                     for k, j, past in closed)
    return (f"{where}: a side whose threshold lies at or past its level errs with no noise at all, so it counts as closed, its margin "
            f"-inf dB, and the figure is -inf dB; closed here: {each}")


def _reach(pdf, probability, bin_centre=False) -> tuple[float, float]:
    """How far below and above 0 a PDF reaches with ``probability`` on each side (positive numbers), read as A_ni is
    (:func:`_tails_at`; ``bin_centre``: its switch)."""
    y = np.asarray(pdf.y, dtype=float)
    y = y / y.sum()
    below, above = _tails_at(pdf.x_v, y, probability, bin_centre)
    return -below, above


def shared_pdf_margins(pdf, centers_v, thresholds, probability, *, bin_centre=False) -> LevelMargins:
    """The margin of each side of each level's eye when every level has the same interference and noise about its centre.

    A linear link's decision is its level plus a sum of the other symbols' cursors and the noise, the same for every level: one PDF
    ``pdf`` about 0. Each side's figure is its distance to the threshold over how far that PDF reaches toward it with
    ``probability`` (as :func:`level_side_margins`, between the bins' centres as A_ni is read). With equally spaced levels and the
    thresholds at the midpoints every inner side is 20 log10(A_s / A_ni) of 802.3 93A.1.7 (Eq. (93A-1)); a level table or moved
    thresholds make the sides differ. A side whose threshold lies at or past its level (given thresholds or a level table
    that cross a level) errs with no noise at all: its margin is -inf dB, and so is the worst; an outer side has none
    (NaN).

    Parameters
    ----------
    pdf : BinnedPdf
        The interference and noise, about 0.
    centers_v : array_like
        Each level's centre, increasing.
    thresholds : array_like
        The L - 1 thresholds, increasing.
    probability : float
    bin_centre : bool, default False
        Verification switch (``noise-ani-bin-centre``), as :func:`level_side_margins`'s.

    Returns
    -------
    LevelMargins

    Examples
    --------
    Uniform interference of +-0.5 on levels -1, 0.2 and 1 with midpoint thresholds:

    >>> flat = BinnedPdf(-50, np.full(101, 1 / 101), 0.01)
    >>> r = shared_pdf_margins(flat, [-1.0, 0.2, 1.0], [-0.4, 0.6], 1e-3)
    >>> np.round(r.signal_v, 3).tolist(), round(r.worst_db, 3)
    ([[nan, 0.6], [0.6, 0.4], [0.4, nan]], -1.938)
    """
    c = np.asarray(centers_v, dtype=float).ravel()
    t = np.asarray(thresholds, dtype=float).ravel()
    if t.size != c.size - 1:
        raise ValueError(f"{c.size} levels take {c.size - 1} thresholds, not {t.size}")
    lo, hi = _reach(pdf, probability, bin_centre)
    sig = np.full((c.size, 2), np.nan)
    ani = np.full((c.size, 2), np.nan)
    sig[1:, 0], ani[1:, 0] = c[1:] - t, lo
    sig[:-1, 1], ani[:-1, 1] = t - c[:-1], hi
    return _margins(sig, ani)


def shared_pdf_errors(pdf, centers_v, thresholds) -> PatternErrors:
    """The error probabilities of a linear link at given thresholds: each level's PDF is ``pdf`` about its centre.

    Parameters
    ----------
    pdf : BinnedPdf
        The interference and noise, about 0.
    centers_v, thresholds : array_like
        As :func:`shared_pdf_margins`.

    Returns
    -------
    PatternErrors
        One "pattern" per level, its probability of crossing the threshold above (``up``) and below (``down``); ``ser`` their mean,
        the levels equally likely. A bin counts by its centre, and a centre on a threshold goes up, as the slicer's value does: an
        error of the level below, none of the level above.

    Examples
    --------
    >>> two = BinnedPdf(-1, np.array([0.25, 0.5, 0.25]), 0.1)
    >>> e = shared_pdf_errors(two, [-1.0, 0.0, 1.0], [-0.85, 0.5])
    >>> e.up.tolist(), e.down.tolist(), e.ser
    ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.0)
    >>> e = shared_pdf_errors(two, [-1.0, 0.0, 1.0], [-0.85, 0.05])                 # the level 0 crosses 0.05 at its bin 0.1
    >>> e.up.tolist(), round(e.ser, 6)
    ([0.0, 0.25, 0.0], 0.083333)
    """
    c = np.asarray(centers_v, dtype=float).ravel()
    t = np.asarray(thresholds, dtype=float).ravel()
    if t.size != c.size - 1:
        raise ValueError(f"{c.size} levels take {c.size - 1} thresholds, not {t.size}")
    y = np.asarray(pdf.y, dtype=float)
    y = y / y.sum()
    x = pdf.x_v
    below = np.r_[0.0, np.cumsum(y)]                                  # below[k]: the mass of the bins before k
    up, down = np.zeros(c.size), np.zeros(c.size)
    # beyond[k]: the mass of the bins from k on, summed from the far end, so a tail far below the rounding of 1 keeps its digits
    beyond = np.r_[np.cumsum(y[::-1])[::-1], 0.0]
    up[:-1] = beyond[np.searchsorted(x, t - c[:-1], side="left")]
    down[1:] = below[np.searchsorted(x, t - c[1:], side="left")]
    per = up + down
    return PatternErrors(up, down, float(np.mean(per)), per)
