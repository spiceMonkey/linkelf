"""Error ratio allocation and its test methods for 200 Gb/s per lane links (P802.3dj D3.3 Annex 174A, an unapproved draft): test
symbols and test blocks, their error histograms, the convolution of histograms, the limit mask Hmax(k), the block error ratio
(BLER) by the PMA and PCS methods, and the codeword error ratio of RS(544,514) under random bit errors.

Where each part of the annex is:

- 174A.9.2, the PMA's block error counters: a test symbol is five consecutive PAM4 symbols (10 bits); a test block is 544 / p test
  symbols, every fourth one of a set of 4 x 544 / p consecutive test symbols, so each set holds four interleaved test blocks
  (p: the number of physical lanes). :func:`block_errors` counts the errored test symbols of each test block from a lane's bit
  errors, :func:`bin_counts` makes the lane's 17 bin counters (0 to 15 errored test symbols, and 16 or more);
- 174A.9.3, Equations (174A-1) and (174A-2): the measured histogram Hm(k), :func:`measured_histogram`;
- 174A.9.4, Equations (174A-3) and (174A-4): :func:`hconv`, the convolution of two 17-bin histograms whose last bin collects 16 or
  more; :func:`hdeconv` is its inverse, for the optional step of 174A.11.4;
- 174A.9.5, Equations (174A-5) and (174A-6): the limit mask, the binomial law of n = 544 / p test symbols each erring with
  probability RSSER = 1 - (1 - 2 BERmax)^5, BERmax = BERtotal - BERadded: :func:`rsser`, :func:`ber_max`, :func:`hmax`; the
  test of each lane, :func:`mask_test`;
- 174A.9.6 and 174A.9.7: the BLER of each lane and of all lanes, from the added BER's histogram Ha(k) (:func:`ha`):
  :func:`bler_per_lane`, :func:`bler_all_lanes`;
- 174A.11.4: the BLER of a complete PHY from the PCS's codeword counters, :func:`bler_pcs`;
- 174A.5, 174A.6, 174A.8 and 174A.12.1: the codeword error ratio of RS(544,514) (a codeword with more than 15 errored symbols of
  544 is uncorrectable) under uncorrelated bit errors, and its inverse: :func:`codeword_error_ratio`,
  :func:`ber_for_codeword_error_ratio`.

Beside the annex, and in none of its tests: :func:`hamming_ber` and :func:`ber_for_hamming_ber`, a light single-error-correcting code's error ratio and threshold.

From a run to a verdict: :func:`pam4_bit_errors` (IEEE 802.3's Gray code, 120.5.7), :func:`judge_bins` (bins against a mask,
each with whether the run proves its outcome), :func:`histogram_bounds` (the histograms that bound a lane's true one), and
:func:`error_ratio_report`, which takes a run's decisions and transmitted symbols per lane to each lane's histogram, the mask's
verdict and the BLER by each PMA method, with the test blocks the run holds against those a verdict needs. A short run proves a
fail, never a pass: the clauses' masks reach 1e-13 to 1e-28 and their BLER limit 1.45e-11.

How the text is read where it leaves a choice:

- the mask's last bin: Hm(16) counts test blocks with 16 or more errored test symbols, while Equation (174A-5) at k = 16 is the
  probability of exactly 16; the tables that print the mask (P802.3dj D3.3 Tables 178-11, 179-14, 180-20) print the latter (the
  probability of 16 or more misses their last row by 2.6 to 5 units of the last digit), so :func:`hmax` gives it by default and the
  comparison holds the measured 16 or more against it, stricter than the tail by P(17 or more) (``tail=True`` gives the tail);
- the comparison: 174A.9.5 asks Hm(k) less than Hmax(k) (``strict=True``); a clause that reads its own mask otherwise passes its
  comparison (P802.3dj D3.3 180.9.8: exceeding the mask indicates a failure, so not more than it passes);
- Ha(k): Equation (174A-5) with n = 544 and BERadded, its last bin the probability of 16 or more, so that it is a 17-bin histogram
  as 174A.9.4 asks (the difference is below 1e-25 at the clauses' BERadded); 174A.11.4 states no n, and the PCS counts per
  codeword of 544 symbols, so it is 544 there too;
- the deconvolution of 174A.11.4: optional in the text; built (``deconvolve=True``) as the text orders it, after each lane's
  convolution. With independent lanes, that removes the unstressed histogram once per lane, so Ha stands for every error but the
  stressed lanes' excess over their unstressed state; deconvolving after every lane but one would leave the PHY with all lanes
  stressed. Without it, the unstressed errors count once per lane;
- the codeword error ratio: uncorrelated bit errors at the RS-FEC's input, an RS symbol (10 bits) erring with probability
  1 - (1 - BER)^10, reproduces 174A.6 (2.921e-4 gives 1.455e-11) and 174A.5 (2.21e-4 gives 2.40e-13) to their printed digits;
  Equation (174A-6)'s form, a PAM4 symbol erring with probability 2 BER, gives 1.458e-11 at 2.921e-4, which is 1.46e-11 at three
  digits (``symbol_errors="pam4"``).

The allocations (174A.4 to 174A.8) and each PMD's BERadded are profile data (:mod:`linkelf.profiles.error_ratio`).

**Estimates**. The NOTE of P802.3dj D3.3 180.9.14 and 180.9.15 (and their counterparts in Clauses 181 to 183)
suggests predicting from a short test whether a receiver meets its block error ratio: extrapolate the measured histogram to Hm(16)
by a straight line through log10 Hm(k) over its three highest bins with ten or more counts, and check that the histogram's slope
is not increasing. :func:`histogram_estimate` does that and :func:`error_ratio_estimate` takes the extrapolated histogram to the
BLER of 174A.9.6 and against the mask; both say they are estimates (:data:`ESTIMATE_LABEL`) and carry no verdict, since a short run
proves a fail and never a pass. On the histogram of random errors, a binomial, the line falls more slowly than the
tail, so the estimate reads high: the fewer the test blocks, the lower the bins it is fitted on and the more it over-reads.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from scipy import optimize, stats

__all__ = ["CODEWORD_SYMBOLS", "CORRECTABLE_SYMBOLS", "TEST_SYMBOL_PAM4", "TEST_SYMBOL_BITS", "INTERLEAVE", "N_BINS",
           "BinCheck", "MaskTest", "LaneReport", "ErrorRatioReport",
           "rsser", "ber_max", "hmax", "ha", "pam4_bit_errors", "block_errors", "bin_counts", "measured_histogram", "hconv",
           "hdeconv", "mask_test", "bler_per_lane", "bler_all_lanes", "bler_pcs", "codeword_error_ratio",
           "ber_for_codeword_error_ratio", "hamming_ber", "ber_for_hamming_ber", "judge_bins", "overall_verdict", "histogram_bounds", "error_ratio_report",
           "ESTIMATE_LABEL", "HistogramEstimate", "ErrorRatioEstimate", "histogram_estimate", "error_ratio_estimate"]

#: symbols of an RS(544,514) codeword; the test symbols of a test block with p = 1 (174A.9.2, 174A.9.5)
CODEWORD_SYMBOLS = 544
#: errored symbols RS(544,514) corrects: a codeword with more is uncorrectable (174A.11.2, 174A.12.1)
CORRECTABLE_SYMBOLS = 15
#: PAM4 symbols in a test symbol (174A.9.2; the exponent of Equation (174A-6))
TEST_SYMBOL_PAM4 = 5
#: bits in a test symbol (174A.9.2)
TEST_SYMBOL_BITS = 10
#: test blocks interleaved in a set of 4 x 544 / p consecutive test symbols (174A.9.2)
INTERLEAVE = 4
#: bins of a histogram: k = 0 to 15 errored test symbols, and 16 or more (174A.9.2 to 174A.9.4)
N_BINS = 17

_LAST = N_BINS - 1
_SUM_TOL = 1e-9

#: bits of each PAM4 symbol 0 to 3 under IEEE 802.3's Gray code (120.5.7): 00, 01, 11, 10
_GRAY_BITS = np.array([[0, 0], [0, 1], [1, 1], [1, 0]], dtype=np.int8)


class BinCheck(NamedTuple):
    """One bin of a histogram against its mask (for a clause's row beyond its mask, the limit is 0 and any count fails)."""

    k: int                      # errored test symbols per test block; for a row beyond the mask, the first such k
    count: int
    fraction: float
    limit: float                # Hmax(k); 0 beyond the mask
    passed: bool                # the comparison on what was measured
    proven: bool                # the outcome stands (:func:`judge_bins`)
    beyond: bool = False        # a clause's row of every k past its mask's last bin


class MaskTest(NamedTuple):
    """A histogram against a mask (174A.9.5): whether every bin passed, and each bin, k = 1 first."""

    passed: bool
    bins: tuple


class LaneReport(NamedTuple):
    """One lane of :func:`error_ratio_report`."""

    counts: np.ndarray          # the 17 bin counters (174A.9.2)
    n_blocks: int               # test_block_total_count (Equation (174A-1))
    hm: np.ndarray              # Hm(k) (Equation (174A-2))
    mask: tuple                 # BinCheck per bin of the mask, k = 1 first
    mask_verdict: str
    bler: float                 # 174A.9.6 on the measured histogram
    bler_bounds: tuple          # (lower, upper) at the report's confidence (:func:`histogram_bounds`)
    bler_verdict: str


class ErrorRatioReport(NamedTuple):
    """What :func:`error_ratio_report` gives."""

    lanes: tuple                # LaneReport per lane given
    p: int
    mask: np.ndarray            # Hmax(1) to Hmax(K) the lanes were judged against
    bler_limit: float
    bler_all_lanes: float | None          # 174A.9.7, when every lane of the p is given
    bler_all_lanes_bounds: tuple | None
    verdicts: dict              # "mask", "per_lane" (174A.9.5, 174A.9.6 over the lanes), "all_lanes" (174A.9.7 or None)
    blocks: int                 # the fewest test blocks of a lane
    blocks_needed: dict         # test blocks an error-free lane needs to prove a pass: "mask", "per_lane", "all_lanes"


# ------------------------------------------------------------------------------------------------------------------ checks


def _ber(ber, name="ber") -> float:
    b = float(ber)
    if not 0.0 < b < 1.0:
        raise ValueError(f"{name} is a bit error ratio in (0, 1), not {ber!r}")
    return b


def _n(p) -> int:
    """n = 544 / p, the test symbols of a test block (174A.9.2, 174A.9.5)."""
    if isinstance(p, bool) or not float(p).is_integer() or int(p) < 1 or CODEWORD_SYMBOLS % int(p):
        raise ValueError(f"p, the number of physical lanes, divides the {CODEWORD_SYMBOLS} test symbols of a test block "
                         f"(1, 2, 4, 8, ...), not {p!r}")
    return CODEWORD_SYMBOLS // int(p)


def _hist(h, name) -> np.ndarray:
    a = np.asarray(h, dtype=float)
    if a.shape != (N_BINS,):
        raise ValueError(f"{name} is a 17-bin histogram (k = 0 to 15, and 16 or more), not of shape {a.shape}")
    if not np.all(np.isfinite(a)) or np.any(a < 0):
        raise ValueError(f"{name}'s bins are probabilities, 0 or more")
    if abs(a.sum() - 1.0) > _SUM_TOL:
        raise ValueError(f"{name} sums to one (a relative histogram, 174A.9.3), not {a.sum()!r}")
    return a


def _confidence(confidence) -> float:
    c = float(confidence)
    if not 0.5 < c < 1.0:
        raise ValueError("confidence is in (0.5, 1)")
    return c


# ------------------------------------------------------------------------------------------------------------- the mask


def rsser(ber) -> float:
    """The probability that a test symbol errs under random bit errors at ``ber``: RSSER = 1 - (1 - 2 BER)^5 (P802.3dj D3.3
    Equation (174A-6)).

    Five PAM4 symbols make a test symbol, and under IEEE 802.3's Gray code a PAM4 symbol error is one bit error, so a PAM4 symbol
    errs with probability 2 BER.

    Parameters
    ----------
    ber : float
        In (0, 1/2): 1 - 2 BER is the probability a PAM4 symbol is right.

    Returns
    -------
    float

    Examples
    --------
    >>> float(f"{rsser(2.4e-5):.6g}"), float(f"{1 - (1 - 2.4e-5) ** 10:.6g}")     # against ten independent bits: second order
    (0.000239977, 0.000239974)
    """
    b = _ber(ber)
    if b >= 0.5:
        raise ValueError(f"Equation (174A-6) has a PAM4 symbol right with probability 1 - 2 BER: BER below 1/2, not {ber!r}")
    return float(-np.expm1(TEST_SYMBOL_PAM4 * np.log1p(-2.0 * b)))


def ber_max(ber_total, ber_added) -> float:
    """BERmax = BERtotal - BERadded, the BER a lane under test may have (P802.3dj D3.3 174A.9.5).

    Parameters
    ----------
    ber_total : float
        The BER of the path's allocation (174A.5, 174A.6).
    ber_added : float
        The BER the PMD's clause gives the other inter-sublayer links of the path; below ``ber_total``.

    Examples
    --------
    >>> round(ber_max(2.921e-4, 6.4e-5), 15)                          # P802.3dj D3.3 Table 180-19
    0.0002281
    """
    t, a = _ber(ber_total, "ber_total"), _ber(ber_added, "ber_added")
    if not a < t:
        raise ValueError(f"BERadded ({a!r}) is below BERtotal ({t!r}): the rest is the lane's")
    return t - a


def _binomial_bins(ber, n, tail) -> np.ndarray:
    """Equation (174A-5) at k = 0 to 16 for n test symbols; with ``tail`` the last bin is the probability of 16 or more."""
    r = rsser(ber)
    h = stats.binom.pmf(np.arange(N_BINS), n, r)
    if tail:
        h[_LAST] = stats.binom.sf(_LAST - 1, n, r)
    return h


def hmax(ber_max, *, p=1, tail=False) -> np.ndarray:
    """Hmax(k), k = 0 to 16: the probability of k errored test symbols in a test block of n = 544 / p test symbols under random bit
    errors at ``ber_max`` (P802.3dj D3.3 Equations (174A-5) and (174A-6)).

    Parameters
    ----------
    ber_max : float
        BERmax (:func:`ber_max`), in (0, 1/2).
    p : int, default 1
        The number of physical lanes; it divides 544.
    tail : bool, default False
        The last bin: False, the probability of exactly 16 (Equation (174A-5) as written, which Tables 178-11, 179-14 and 180-20
        print); True, of 16 or more (a 17-bin histogram that sums to one, as :func:`hconv` takes).

    Returns
    -------
    numpy.ndarray
        17 values; the mask is ``hmax(...)[1:]``, Hmax(1) to Hmax(16).

    Examples
    --------
    >>> [float(f"{h:.3g}") for h in hmax(2.4e-5)[1:4]]                  # Table 180-17: 1.15e-1, 7.47e-3, 3.24e-4
    [0.115, 0.00747, 0.000324]
    >>> [float(f"{h:.2g}") for h in hmax(ber_max(2.921e-4, 6.4e-5), p=8)[[1, 16]]]      # Table 180-20, p = 8: 1.3e-1, 6.9e-28
    [0.13, 6.9e-28]
    """
    return _binomial_bins(ber_max, _n(p), bool(tail))


def ha(ber_added) -> np.ndarray:
    """Ha(k), the histogram of the added BER: Equation (174A-5) with BER = BERadded and n = 544, its last bin 16 or more (P802.3dj
    D3.3 174A.9.6 b), 174A.9.7 b), 174A.11.4 c)).

    Examples
    --------
    >>> h = ha(6.4e-5)
    >>> h.size, round(float(h.sum()), 12), float(f"{h[0]:.4g}")
    (17, 1.0, 0.706)
    """
    return _binomial_bins(ber_added, CODEWORD_SYMBOLS, True)


# --------------------------------------------------------------------------------------------- counters and histograms


def pam4_bit_errors(decided, transmitted) -> np.ndarray:
    """The bit errors of PAM4 decisions under IEEE 802.3's Gray code (120.5.7), two per symbol in order.

    Parameters
    ----------
    decided, transmitted : array_like
        Symbols 0 to 3, aligned (decision n for transmitted symbol n).

    Returns
    -------
    numpy.ndarray of bool
        ``2 N`` values: symbol n's two bits at 2n and 2n + 1.

    Examples
    --------
    >>> pam4_bit_errors([0, 1, 3], [0, 2, 1]).astype(int).tolist()      # 1 for 2: one bit; 3 for 1: one bit (10 for 01: two)
    [0, 0, 1, 0, 1, 1]
    """
    d = np.asarray(decided).astype(np.int64).ravel()
    t = np.asarray(transmitted).astype(np.int64).ravel()
    if d.shape != t.shape:
        raise ValueError(f"decided and transmitted differ in length: {d.size} and {t.size}")
    if d.size and (min(d.min(), t.min()) < 0 or max(d.max(), t.max()) > 3):
        raise ValueError("PAM4 symbols are 0 to 3")
    return (_GRAY_BITS[d] != _GRAY_BITS[t]).ravel()


def block_errors(bit_errors, *, p=1) -> np.ndarray:
    """Errored test symbols in each test block of a lane (P802.3dj D3.3 174A.9.2, 174A.9.3 c) and d)).

    The bits are taken ten to a test symbol, in order from the first; a test symbol with one or more bit errors is errored. A set
    of 4 x 544 / p consecutive test symbols holds four test blocks, block j (j = 0 to 3) taking test symbols j, j + 4, j + 8, ...
    of the set; a last incomplete set is left out.

    Parameters
    ----------
    bit_errors : array_like of bool
        One per bit (:func:`pam4_bit_errors`).
    p : int, default 1
        The number of physical lanes; a test block holds 544 / p test symbols.

    Returns
    -------
    numpy.ndarray of int
        One count per test block: set by set, the four blocks of a set in order.

    Examples
    --------
    Four consecutive errored test symbols fall in the four test blocks of their set, one each:

    >>> e = np.zeros(4 * 544 * 10, dtype=bool)
    >>> e[[0, 15, 23, 39]] = True                   # bits of test symbols 0, 1, 2 and 3
    >>> block_errors(e).tolist()
    [1, 1, 1, 1]
    """
    n = _n(p)
    e = np.asarray(bit_errors, dtype=bool).ravel()
    per_set = INTERLEAVE * n * TEST_SYMBOL_BITS
    sets = e.size // per_set
    errored = e[: sets * per_set].reshape(sets, n, INTERLEAVE, TEST_SYMBOL_BITS).any(axis=3)    # [set, place in block, block]
    return errored.sum(axis=1).ravel().astype(np.int64)


def bin_counts(block_errors) -> np.ndarray:
    """The 17 bin counters of a lane (P802.3dj D3.3 174A.9.2): test blocks with k = 0 to 15 errored test symbols, and 16 or more.

    Parameters
    ----------
    block_errors : array_like of int
        One count per test block (:func:`block_errors`).

    Examples
    --------
    >>> bin_counts([0, 0, 2, 16, 30]).tolist()
    [2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2]
    """
    b = np.asarray(block_errors).astype(np.int64).ravel()
    if b.size and b.min() < 0:
        raise ValueError("a test block's count of errored test symbols is not negative")
    return np.bincount(np.minimum(b, _LAST), minlength=N_BINS).astype(np.int64)


def measured_histogram(counts) -> np.ndarray:
    """Hm(k), the measured histogram of a lane: each bin counter over the test blocks counted (P802.3dj D3.3 Equations (174A-1)
    and (174A-2)).

    Parameters
    ----------
    counts : array_like of int
        The 17 bin counters (:func:`bin_counts`).

    Examples
    --------
    >>> measured_histogram(bin_counts([0, 0, 1, 0]))[:3].tolist()
    [0.75, 0.25, 0.0]
    """
    c = np.asarray(counts)
    if c.shape != (N_BINS,) or np.any(c < 0):
        raise ValueError("the bin counters are 17 counts, 0 or more (174A.9.2)")
    total = c.sum()                                                    # Equation (174A-1)
    if total <= 0:
        raise ValueError("the lane counted no test block")
    return c / total                                                   # Equation (174A-2)


# -------------------------------------------------------------------------------------------------------- convolution


def hconv(hx, hy) -> np.ndarray:
    """The convolution of two error histograms, the last bin collecting 16 or more (P802.3dj D3.3 174A.9.4, Equations (174A-3)
    and (174A-4)): the histogram of the errored test symbols of two blocks taken together.

    Parameters
    ----------
    hx, hy : array_like
        17-bin histograms (k = 0 to 15, and 16 or more) that sum to one.

    Returns
    -------
    numpy.ndarray
        17 values that sum to one.

    Examples
    --------
    >>> one = np.eye(17)[1]                                            # one errored test symbol, always
    >>> hconv(one, one).tolist() == np.eye(17)[2].tolist()
    True
    >>> hconv(np.eye(17)[9], np.eye(17)[9])[16].item()                # 18 errors land in the last bin
    1.0
    """
    x, y = _hist(hx, "hx"), _hist(hy, "hy")
    h = np.empty(N_BINS)
    h[:_LAST] = np.convolve(x, y)[:_LAST]                              # Equation (174A-3), k = 0 to 15
    suffix = np.cumsum(y[::-1])[::-1]                                  # suffix[m] = sum of Hy(i), i = m to 16
    j = np.arange(1, N_BINS)
    h[_LAST] = np.dot(x, y[_LAST - np.arange(N_BINS)]) + np.dot(x[1:], suffix[N_BINS - j])    # Equation (174A-4)
    return h


def hdeconv(h, hu) -> np.ndarray:
    """The histogram g with ``hconv(g, hu) == h``: the deconvolution of ``hu`` from ``h`` (P802.3dj D3.3 174A.11.4 e), its
    optional step).

    Bins 0 to 15 by the recursion that inverts Equation (174A-3), bin 16 from Equation (174A-4) itself: what is left of ``h``'s last bin once every
    lower bin's share of it is out. (One less the other bins would be the same number with a rounding of 1 in it, 0.6 % of a tail of 5e-13.)

    Parameters
    ----------
    h, hu : array_like
        17-bin histograms that sum to one; ``hu(0) > 0``.

    Raises
    ------
    ValueError
        ``hu(0)`` is 0, or ``hu`` is not a factor of ``h`` (a bin of the result would be negative).

    Examples
    --------
    >>> a, b = np.r_[0.9, 0.1, np.zeros(15)], np.r_[0.8, 0.15, 0.05, np.zeros(14)]
    >>> bool(np.allclose(hdeconv(hconv(a, b), b), a))
    True
    """
    a, u = _hist(h, "h"), _hist(hu, "hu")
    if not u[0] > 0:
        raise ValueError("the deconvolution divides by hu(0): hu has no test block without an error")
    g = np.empty(N_BINS)
    for k in range(_LAST):
        g[k] = (a[k] - np.dot(g[:k], u[k:0:-1])) / u[0]
    suffix = np.cumsum(u[::-1])[::-1]                                  # suffix[m] = sum of Hu(i), i = m to 16
    g[_LAST] = a[_LAST] - np.dot(g[:_LAST], suffix[N_BINS - 1 - np.arange(_LAST)])
    if np.any(g < -1e-12):
        k = int(np.argmax(g < -1e-12))
        raise ValueError(f"hu is not a factor of h: bin {k} of the deconvolution is {g[k]:.3g} (hu has more of some count than h allows)")
    return np.maximum(g, 0.0)


# --------------------------------------------------------------------------------------------------- the test methods


def mask_test(hm, mask, *, strict=True) -> MaskTest:
    """A lane's histogram against the limit mask (P802.3dj D3.3 174A.9.5): Hm(k) less than Hmax(k) for every k > 0.

    Parameters
    ----------
    hm : array_like
        The lane's 17-bin histogram (:func:`measured_histogram`).
    mask : array_like
        Hmax(1) to Hmax(K), K at most 16 (``hmax(...)[1:]``, or a table's numbers); bins past K are not compared.
    strict : bool, default True
        The annex's "less than"; False passes a bin at its limit ("not more than", the reading of a clause that fails a histogram
        exceeding its mask, P802.3dj D3.3 180.9.8).

    Examples
    --------
    >>> m = hmax(2.4e-5)[1:]
    >>> mask_test(hmax(2.0e-5, tail=True), m).passed, mask_test(hmax(3.0e-5, tail=True), m).passed
    (True, False)
    """
    h = _hist(hm, "hm")
    m = np.asarray(mask, dtype=float).ravel()
    if not 1 <= m.size <= _LAST or not np.all(np.isfinite(m)) or np.any(m < 0) or np.any(m > 1):
        raise ValueError("the mask is Hmax(1) to Hmax(K), K at most 16, each a probability")
    got = h[1: m.size + 1]
    ok = got < m if strict else got <= m
    return MaskTest(bool(ok.all()), tuple(bool(x) for x in ok))


def bler_per_lane(hm, *, p, ber_added) -> float:
    """The BLER of one lane by P802.3dj D3.3 174A.9.6: Ha(k) of the added BER convolved p times with the lane's histogram, its
    last bin.

    Parameters
    ----------
    hm : array_like
        The lane's 17-bin histogram (test blocks of 544 / p test symbols).
    p : int
        The number of physical lanes.
    ber_added : float
        BERadded of the PMD's clause.

    Examples
    --------
    A lane exactly at BERmax of P802.3dj D3.3 Table 180-19 gives 1.56e-11, above the BLER limit of 1.45e-11 (module docstring):

    >>> float(f"{bler_per_lane(hmax(2.281e-4, p=4, tail=True), p=4, ber_added=6.4e-5):.3g}")
    1.56e-11
    """
    h = _hist(hm, "hm")
    _n(p)
    he = ha(ber_added)
    for _ in range(int(p)):
        he = hconv(he, h)
    return float(he[_LAST])


def bler_all_lanes(hms, *, ber_added) -> float:
    """The BLER of all lanes together by P802.3dj D3.3 174A.9.7: Ha(k) of the added BER convolved with each lane's histogram, its
    last bin.

    Parameters
    ----------
    hms : sequence of array_like
        Each lane's 17-bin histogram, p of them (test blocks of 544 / p test symbols).
    ber_added : float

    Examples
    --------
    Identical lanes give the per-lane method's number:

    >>> h = hmax(2.0e-4, p=2, tail=True)
    >>> bler_all_lanes([h, h], ber_added=6.4e-5) == bler_per_lane(h, p=2, ber_added=6.4e-5)
    True
    """
    hs = [_hist(h, f"hms[{i}]") for i, h in enumerate(hms)]
    if not hs:
        raise ValueError("no lane's histogram")
    _n(len(hs))
    he = ha(ber_added)
    for h in hs:
        he = hconv(he, h)
    return float(he[_LAST])


def bler_pcs(hmu, hms, *, ber_added, deconvolve=False) -> float:
    """The BLER of a complete PHY receiver from the PCS's codeword counters (P802.3dj D3.3 174A.11.4).

    Ha(k) of the added BER (n = 544, the codeword) convolved with each lane's stressed histogram Hms(i) in turn, and with
    ``deconvolve`` the unstressed histogram Hmu deconvolved after each (the text's optional step, read as it orders it; module
    docstring).

    Parameters
    ----------
    hmu : array_like
        The 17-bin codeword histogram with no stress on any lane (174A.11.3: k symbol errors per codeword, 16 or more last).
    hms : sequence of array_like
        Per lane, the codeword histogram with the PMD's stress on that lane only.
    ber_added : float
        The PCS method's BERadded of the PMD's clause.
    deconvolve : bool, default False

    Examples
    --------
    With an error-free unstressed state, one stressed lane is the PMA method on that lane with p = 1:

    >>> clean, s = np.eye(17)[0], hmax(2.0e-4, tail=True)
    >>> bler_pcs(clean, [s], ber_added=3.2e-5) == bler_per_lane(s, p=1, ber_added=3.2e-5)
    True
    """
    u = _hist(hmu, "hmu")
    hs = [_hist(h, f"hms[{i}]") for i, h in enumerate(hms)]
    if not hs:
        raise ValueError("no stressed lane's histogram")
    he = ha(ber_added)
    for h in hs:
        he = hconv(he, h)
        if deconvolve:
            he = hdeconv(he, u)
    return float(he[_LAST])


# ------------------------------------------------------------------------------------------------ codeword error ratio


def _symbol_error(ber, symbol_errors) -> float:
    if symbol_errors == "bits":
        return float(-np.expm1(TEST_SYMBOL_BITS * np.log1p(-_ber(ber))))
    if symbol_errors == "pam4":
        return rsser(ber)
    raise ValueError(f"symbol_errors is 'bits' or 'pam4', not {symbol_errors!r}")


def codeword_error_ratio(ber, *, symbol_errors="bits") -> float:
    """The codeword error ratio of RS(544,514) under random errors at ``ber``: the probability of more than 15 errored symbols of
    544 (P802.3dj D3.3 174A.5, 174A.6, 174A.12.1).

    Parameters
    ----------
    ber : float
        The BER at the RS-FEC's input, in (0, 1).
    symbol_errors : {"bits", "pam4"}, default "bits"
        How a 10-bit symbol errs: ``"bits"``, uncorrelated bit errors (1 - (1 - BER)^10, the annex's allocations); ``"pam4"``,
        Equation (174A-6)'s form (1 - (1 - 2 BER)^5).

    Examples
    --------
    >>> float(f"{codeword_error_ratio(2.921e-4):.3g}"), float(f"{codeword_error_ratio(2.21e-4):.2g}")   # 174A.6, 174A.5
    (1.45e-11, 2.4e-13)
    """
    return float(stats.binom.sf(CORRECTABLE_SYMBOLS, CODEWORD_SYMBOLS, _symbol_error(ber, symbol_errors)))


def ber_for_codeword_error_ratio(cer, *, symbol_errors="bits") -> float:
    """The BER whose :func:`codeword_error_ratio` is ``cer`` (the inverse; the ratio grows with the BER).

    Examples
    --------
    >>> float(f"{ber_for_codeword_error_ratio(1.45e-11):.4g}"), float(f"{ber_for_codeword_error_ratio(2.4e-13):.3g}")
    (0.000292, 0.000221)
    """
    c = float(cer)
    if not 0.0 < c < 1.0:
        raise ValueError(f"cer is a ratio in (0, 1), not {cer!r}")
    if symbol_errors not in ("bits", "pam4"):
        raise ValueError(f"symbol_errors is 'bits' or 'pam4', not {symbol_errors!r}")
    hi = 0.5 - 1e-12 if symbol_errors == "pam4" else 1.0 - 1e-12

    def f(log_b):
        return np.log(codeword_error_ratio(np.exp(log_b), symbol_errors=symbol_errors)) - np.log(c)

    lo = np.log(1e-12)
    if f(lo) > 0 or f(np.log(hi)) < 0:
        raise ValueError(f"no BER in (1e-12, {hi:.3g}) gives a codeword error ratio of {c!r}")
    return float(np.exp(optimize.brentq(f, lo, np.log(hi), xtol=1e-14, rtol=1e-13)))


# ------------------------------------------------------------------------------------------------ a light code


def hamming_ber(ber, *, data: int, parity: int) -> float:
    """The bit error ratio left after a single-error-correcting Hamming code, a light code of a few gates, under independent errors at ``ber``.

    The code is shortened to ``data`` bits behind ``parity``, its check matrix's columns the parity bits' powers of two and, for the data, the first numbers in between (3, 5, 6, 7, 9 ...). The decoder flips the bit whose column the syndrome is, so two errors in a codeword may become three. A data bit is wrong
    after it where it erred and the others' syndrome is not 0, or did not and theirs is its column; that syndrome's law is exact, every number of errors in it, by a Walsh transform. At a low ``ber`` it goes as its square.

    A link of many channels takes each codeword's bits from different channels, which makes their errors independent.

    Parameters
    ----------
    ber : float
        At the decoder's input, in (0, 0.5).
    data, parity : int
        Bits of each in a codeword; ``data`` at most 2^parity - 1 - parity.

    Raises
    ------
    ValueError
        More data than so many parity bits can correct, or a ratio out of range.

    Examples
    --------
    >>> float(f"{hamming_ber(1e-6, data=40, parity=6):.3g}")
    6.16e-11
    """
    p, k, m = _ber(ber), int(data), int(parity)
    if not p < 0.5:
        raise ValueError(f"ber is below 0.5, not {ber!r}")
    if m < 2 or k < 1 or k > 2 ** m - 1 - m:
        raise ValueError(f"{m} parity bits correct one error among at most {max(2 ** m - 1 - m, 0)} data bits, not {k}")
    columns = np.array([c for c in range(1, 2 ** m) if c & (c - 1)][:k] + [1 << i for i in range(m)])
    w = np.arange(2 ** m)
    odd = np.array([[bin(a & b).count("1") & 1 for b in columns] for a in w])                       # whether a parity of the syndrome holds each bit
    left = np.zeros(k)
    for j in range(k):
        others = np.expm1((odd.sum(axis=1) - odd[:, j]) * np.log1p(-2 * p))                           # each parity's mean sign less 1, the bit itself left out
        some, its = -others.mean(), (others * (1 - 2 * odd[:, j])).mean()                             # the others' syndrome is not 0; is the bit's column
        left[j] = p * some + (1 - p) * its
    return float(left.mean())


def ber_for_hamming_ber(ber_out, *, data: int, parity: int) -> float:
    """The bit error ratio at a Hamming decoder's input that leaves ``ber_out`` after it: :func:`hamming_ber`'s inverse, the threshold such a code gives a link.

    Examples
    --------
    >>> float(f"{ber_for_hamming_ber(1e-12, data=40, parity=6):.3g}")
    1.27e-07
    """
    want = _ber(ber_out, "ber_out")
    lo, hi = np.log(want), np.log(0.01)

    def f(x):
        return np.log(max(hamming_ber(np.exp(x), data=data, parity=parity), 1e-300)) - np.log(want)

    if not (want >= 1e-18 and f(lo) < 0 < f(hi)):
        raise ValueError(f"no ratio below 0.01 leaves {ber_out!r} after the code; it is taken from 1e-18 up")
    return float(np.exp(optimize.brentq(f, lo, hi, xtol=1e-12)))


# ------------------------------------------------------------------------------------------------ from a run to a verdict


def judge_bins(counts, mask, *, strict=True, blocks_required=None, confidence=0.99) -> tuple:
    """Bins 1 to K of a lane's counts against Hmax(1) to Hmax(K), each with whether the run proves its outcome.

    Passed by the comparison on what was measured (``strict``: the fraction less than the mask, as 174A.9.5; else not more than
    it). Proven when the run holds at least ``blocks_required`` test blocks (a run of the length a clause asks: its comparison is
    the test), or by the run's statistics at ``confidence``: a fail when a probability at the mask would give the count or more
    with probability at most ``1 - confidence`` (binomial), a pass when the one-sided Clopper-Pearson upper bound of the bin's
    probability is under the mask (at it, without ``strict``). So a short run proves a fail, and a pass only with enough test
    blocks for the mask's smallest bin.

    Parameters
    ----------
    counts : array_like of int
        Test blocks by their errored test symbols, k = 0, 1, ... (:func:`bin_counts`, or any longer count); bins it lacks are 0.
    mask : array_like
        Hmax(1) to Hmax(K).
    strict : bool, default True
    blocks_required : int, optional
        The test blocks of a clause's measurement time; None: judged by the statistics alone.
    confidence : float, default 0.99
        In (0.5, 1).

    Returns
    -------
    tuple of BinCheck
        K rows, k = 1 first.

    Examples
    --------
    >>> c = bin_counts([0] * 999 + [3])
    >>> r = judge_bins(c, [1.15e-1, 7.47e-3, 3.24e-4])
    >>> [(x.k, x.passed, x.proven) for x in r]        # bins 1, 2: bounds under the mask; bin 3: 1e-3 > 3.24e-4, one count proves nothing
    [(1, True, True), (2, True, True), (3, False, False)]
    """
    lim = np.asarray(mask, dtype=float).ravel()
    if lim.size == 0 or not np.all(np.isfinite(lim)) or np.any(lim < 0) or np.any(lim > 1):
        raise ValueError("the mask is Hmax(1) to Hmax(K), each a probability")
    c = _confidence(confidence)
    if blocks_required is not None and int(blocks_required) < 1:
        raise ValueError("blocks_required is at least 1")
    cnt = np.asarray(counts).astype(np.int64).ravel()
    if np.any(cnt < 0):
        raise ValueError("counts are 0 or more")
    n = int(cnt.sum())
    if n < 1:
        raise ValueError("the histogram holds no test block")
    K = lim.size
    full = blocks_required is not None and n >= int(blocks_required)
    alpha = 1.0 - c
    rows = []
    for k in range(1, K + 1):
        x, h = (int(cnt[k]) if k < cnt.size else 0), float(lim[k - 1])
        passed = x / n < h if strict else x / n <= h
        if full:
            proven = True
        elif passed:
            upper = 1.0 if x >= n else float(stats.beta.ppf(c, x + 1, n - x))
            proven = upper < h if strict else upper <= h
        else:
            proven = float(stats.binom.sf(x - 1, n, h)) <= alpha
        rows.append(BinCheck(k, x, x / n, h, bool(passed), bool(proven)))
    return tuple(rows)


def overall_verdict(checks) -> str:
    """``"fail"`` when a check fails and is proven, else ``"not proven"`` when one is not proven, else ``"pass"``.

    Examples
    --------
    >>> overall_verdict([BinCheck(1, 0, 0.0, 0.1, True, True), BinCheck(2, 1, 0.5, 0.1, False, False)])
    'not proven'
    """
    cs = tuple(checks)
    if any(not x.passed and x.proven for x in cs):
        return "fail"
    return "not proven" if any(not x.proven for x in cs) else "pass"


def _combine(verdicts) -> str:
    v = list(verdicts)
    if "fail" in v:
        return "fail"
    return "not proven" if "not proven" in v else "pass"


def histogram_bounds(counts, *, confidence=0.99) -> tuple[np.ndarray, np.ndarray]:
    """Two 17-bin histograms between which a lane's true histogram lies in the stochastic order, with probability at least
    ``confidence``.

    Each tail, the fraction of test blocks with k or more errored test symbols (k = 1 to 16), is bounded by Clopper-Pearson at
    ``(1 - confidence) / 16`` on each side (Bonferroni over the tails); a tail's count falls with k and its bounds grow with the
    count, so the bounds fall with k too, and the histograms are their differences. Every BLER method is the last bin of a convolution, which grows when a histogram moves mass to more errors,
    so the BLER of the lower histogram bounds the true BLER from below and that of the upper one from above.

    Parameters
    ----------
    counts : array_like of int
        The lane's 17 bin counters.
    confidence : float, default 0.99

    Returns
    -------
    lower, upper : numpy.ndarray
        17-bin histograms that sum to one.

    Examples
    --------
    An error-free lane of 1,000 test blocks: nothing below, and a tail of 0.7 % above (16 or more errors in a test block):

    >>> lo, hi = histogram_bounds(bin_counts([0] * 1000))
    >>> lo[0].item(), float(f"{hi[16]:.3g}")
    (1.0, 0.00735)
    """
    cnt = np.asarray(counts).astype(np.int64).ravel()
    if cnt.shape != (N_BINS,) or np.any(cnt < 0):
        raise ValueError("the bin counters are 17 counts, 0 or more (174A.9.2)")
    n = int(cnt.sum())
    if n < 1:
        raise ValueError("the histogram holds no test block")
    a = (1.0 - _confidence(confidence)) / _LAST
    t = np.cumsum(cnt[::-1])[::-1][1:]                                  # blocks with k or more, k = 1 to 16
    lo = np.where(t > 0, stats.beta.ppf(a, np.maximum(t, 1), n - t + 1), 0.0)
    hi = np.where(t < n, stats.beta.ppf(1.0 - a, t + 1, np.maximum(n - t, 1)), 1.0)

    def hist(tail):
        s = np.r_[1.0, tail, 0.0]
        return s[:-1] - s[1:]
    return hist(lo), hist(hi)


def _bler_verdict(value, bounds, limit, full) -> str:
    """The annex's comparison (the BLER less than the limit) on the run's value for a full run, else on its bounds."""
    if full:
        return "pass" if value < limit else "fail"
    lo, hi = bounds
    if lo >= limit:
        return "fail"
    return "pass" if hi < limit else "not proven"


def _blocks_for(pass_at) -> int:
    """The fewest test blocks for which ``pass_at(n)`` holds, ``pass_at`` monotone in n (bisection on log n)."""
    lo, hi = 1, 2
    while not pass_at(hi):
        lo, hi = hi, hi * 2
        if hi > 10 ** 40:
            raise ValueError("no run proves this pass")
    while hi - lo > max(1, lo // 10 ** 6):
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if pass_at(mid) else (mid, hi)
    return hi


def _clean(n) -> np.ndarray:
    c = np.zeros(N_BINS, dtype=np.int64)
    c[0] = n
    return c


def error_ratio_report(decided, transmitted, *, ber_total, ber_added, bler_limit, p=None, mask=None, confidence=0.99,
                       blocks_required=None) -> ErrorRatioReport:
    """A run's error ratio by the PMA methods of P802.3dj D3.3 174A.9: each lane's histogram, its mask test (174A.9.5), its BLER
    (174A.9.6) and the BLER of all lanes (174A.9.7), each with a verdict a run of its length proves.

    Per lane: the bit errors of its PAM4 decisions (:func:`pam4_bit_errors`), the errored test symbols of each test block
    (:func:`block_errors`), the 17 bin counters and Hm(k). The mask's bins are judged by :func:`judge_bins` with the annex's
    "less than"; the BLER's verdict holds the run's bounds (:func:`histogram_bounds`) against the limit: a fail when even the lower
    bound reaches it, a pass when the upper bound is under it. With ``blocks_required`` and a lane that long, the measured values
    are the test. The test blocks an error-free lane needs to prove a pass at this confidence are in ``blocks_needed``: far more
    than a simulated run holds (a lane sends about 3.9e7 p test blocks a second at 106.25 GBd), so a short run proves a fail and
    not a pass.

    Parameters
    ----------
    decided, transmitted : sequence of array_like
        Per lane, its decisions and the symbols sent, PAM4 0 to 3, aligned.
    ber_total, ber_added : float
        The clause's BERtotal and BERadded (profile data: :mod:`linkelf.profiles.error_ratio`).
    bler_limit : float
        The codeword error ratio limit (1.45e-11 for a PCS-to-PCS path, 174A.6).
    p : int, optional
        The PMD's number of physical lanes; default the number of lanes given. Fewer lanes than p are judged one by one (174A.9.5,
        174A.9.6) and the all-lanes BLER is not computed.
    mask : array_like, optional
        Hmax(1) to Hmax(K) (a table's numbers); default ``hmax(ber_max(ber_total, ber_added), p=p)[1:]``.
    confidence : float, default 0.99
    blocks_required : int, optional
        A measurement length in test blocks at which the measured values are the test.

    Returns
    -------
    ErrorRatioReport

    Examples
    --------
    One lane, every fifth test symbol errored: far above the mask, a proven fail by both methods:

    >>> tx = np.zeros(4 * 2720 * 3, dtype=int)
    >>> rx = tx.copy(); rx[::25] = 1
    >>> r = error_ratio_report([rx], [tx], ber_total=2.921e-4, ber_added=6.4e-5, bler_limit=1.45e-11)
    >>> r.lanes[0].n_blocks, r.verdicts["mask"], r.verdicts["per_lane"], r.verdicts["all_lanes"]
    (12, 'fail', 'fail', 'fail')
    """
    dec, sent = list(decided), list(transmitted)
    if not dec or len(dec) != len(sent):
        raise ValueError(f"decided and transmitted give one array per lane, as many of each: {len(dec)} and {len(sent)}")
    if any(np.ndim(d) != 1 for d in dec) or any(np.ndim(t) != 1 for t in sent):
        raise ValueError("give one 1-D array of symbols per lane")
    p = len(dec) if p is None else p
    n_sym = _n(p)
    if len(dec) > int(p):
        raise ValueError(f"{len(dec)} lanes given for a PMD of p = {p}")
    p = int(p)
    limit = float(bler_limit)
    if not 0.0 < limit < 1.0:
        raise ValueError(f"bler_limit is a ratio in (0, 1), not {bler_limit!r}")
    m = hmax(ber_max(ber_total, ber_added), p=p)[1:] if mask is None else np.asarray(mask, dtype=float).ravel()
    c = _confidence(confidence)
    lanes, hms, counts_all = [], [], []
    for i, (d, t) in enumerate(zip(dec, sent)):
        counts = bin_counts(block_errors(pam4_bit_errors(d, t), p=p))
        n = int(counts.sum())
        if n == 0:
            raise ValueError(f"lane {i}: {np.size(d)} symbols hold no whole set of test blocks "
                             f"({INTERLEAVE * n_sym * TEST_SYMBOL_PAM4} PAM4 symbols)")
        hm = measured_histogram(counts)
        checks = judge_bins(counts, m, strict=True, blocks_required=blocks_required, confidence=c)
        full = blocks_required is not None and n >= int(blocks_required)
        value = bler_per_lane(hm, p=p, ber_added=ber_added)
        lo, hi = histogram_bounds(counts, confidence=c)
        bounds = (bler_per_lane(lo, p=p, ber_added=ber_added), bler_per_lane(hi, p=p, ber_added=ber_added))
        lanes.append(LaneReport(counts, n, hm, checks, overall_verdict(checks), value, bounds, _bler_verdict(value, bounds, limit, full)))
        hms.append(hm)
        counts_all.append(counts)
    blocks = min(x.n_blocks for x in lanes)
    full = blocks_required is not None and blocks >= int(blocks_required)
    every = len(lanes) == p
    all_value = all_bounds = None
    lane_c = 1.0 - (1.0 - c) / p                                       # each lane's bounds, so that all hold together at c
    if every:
        all_value = bler_all_lanes(hms, ber_added=ber_added)
        bs = [histogram_bounds(x, confidence=lane_c) for x in counts_all]
        all_bounds = (bler_all_lanes([b[0] for b in bs], ber_added=ber_added),
                      bler_all_lanes([b[1] for b in bs], ber_added=ber_added))
    verdicts = {"mask": _combine(x.mask_verdict for x in lanes), "per_lane": _combine(x.bler_verdict for x in lanes),
                "all_lanes": _bler_verdict(all_value, all_bounds, limit, full) if every else None}

    # the test blocks an error-free lane needs to prove a pass: the mask's smallest bin (a zero count's upper bound under it) and
    # the BLER's upper bound under the limit (None when Ha alone reaches the limit)
    alpha = 1.0 - c
    needed = {"mask": (max(math.floor(math.log(alpha) / math.log1p(-h)) + 1 for h in m) if np.all((m > 0) & (m < 1)) else None)}
    ok = bler_per_lane(np.eye(N_BINS)[0], p=p, ber_added=ber_added) < limit
    needed["per_lane"] = _blocks_for(lambda n: bler_per_lane(histogram_bounds(_clean(n), confidence=c)[1], p=p,
                                                             ber_added=ber_added) < limit) if ok else None
    needed["all_lanes"] = _blocks_for(lambda n: bler_all_lanes([histogram_bounds(_clean(n), confidence=lane_c)[1]] * p,
                                                               ber_added=ber_added) < limit) if ok else None
    return ErrorRatioReport(tuple(lanes), p, m, limit, all_value, all_bounds, verdicts, blocks, needed)


# ------------------------------------------------------------------------------------------------------------- estimates


#: what every estimate of this module says it is: an extrapolation, not a verdict
ESTIMATE_LABEL = ("estimate: the measured histogram extrapolated to Hm(16) as the NOTE of P802.3dj D3.3 180.9.14 and 180.9.15 "
                  "suggests (a linear fit of log10 Hm(k) over its three highest bins of 10 or more counts); not a verdict, never "
                  "a pass")


class HistogramEstimate(NamedTuple):
    """What :func:`histogram_estimate` extrapolated: an estimate, not a measurement (``label``)."""

    hm: np.ndarray              # 17 bins: measured to the fit's last bin, the fit beyond it, Hm(16) the fit's sum from 16 on
    fit_k: tuple                # the bins the line was fitted on, lowest first
    fit_counts: tuple           # their counts
    slope: float                # of log10 Hm(k), per errored test symbol
    intercept: float            # log10 Hm(0) of the line
    slope_checks: tuple         # (k, (log10 Hm(k) - log10 Hm(4)) / (k - 4), the bound (log10 Hm(4) - log10 Hm(2)) / 2), each measured k > 4
    slope_not_increasing: bool | None   # every check under its bound; None when Hm(2) or Hm(4) is 0
    label: str


class ErrorRatioEstimate(NamedTuple):
    """What :func:`error_ratio_estimate` gives: the block error ratio of an extrapolated histogram, an estimate (``label``) that
    is never a verdict: a run proves a fail or nothing, and this does not change it."""

    histogram: HistogramEstimate
    bler: float                 # 174A.9.6 on the extrapolated histogram
    bler_limit: float
    bler_under_limit: bool      # the estimate under the limit: an estimate, not a pass
    under_mask: bool            # the extrapolated histogram under the mask in every bin: an estimate, not a pass
    under_mask_bins: tuple      # per bin of the mask, k = 1 first
    label: str


def histogram_estimate(counts, *, min_count: int = 10, points: int = 3) -> HistogramEstimate:
    """A lane's measured histogram extrapolated to Hm(16), the way the NOTE of P802.3dj D3.3 180.9.14 and 180.9.15 (and their
    counterparts in Clauses 181 to 183) suggests to predict in a short test time whether a receiver meets its block error ratio.

    The NOTE: a straight line fitted to log10 Hm(k) (174A.9.3) over k = n - 2 to n, the three highest bins with a count of 10 or
    more; and, to see that the histogram's slope is not increasing, (log10 Hm(k) - log10 Hm(4)) / (k - 4) less than (log10 Hm(4) -
    log10 Hm(2)) / 2 for each k greater than 4. How LinkElf reads it:

    - the bins of the fit: the ``points`` highest k from 1 to 15 whose count is at least ``min_count`` (k = n - 2 to n when, as
      near a receiver's threshold, the counts fall with k; the bins used are reported). Bin 0, the test blocks without an error,
      is not on the tail's line, and bin 16 counts 16 or more, not one k;
    - the line: least squares on (k, log10 Hm(k)) over those bins;
    - the extrapolated histogram: Hm(k) as measured up to the highest bin of the fit, the line's 10^(a + b k) for k = n + 1 to 15,
      and Hm(16) the line's sum from 16 on, 10^(a + 16 b) / (1 - 10^b) (Hm(16) counts 16 or more, 174A.9.2), or, for a line
      that does not fall, its value at 16; Hm(0) takes what is left so that the bins sum to one;
    - the slope check: over the measured bins k > 4 that hold a count (a bin with none has nothing to rise).

    Parameters
    ----------
    counts : array_like of int
        The lane's 17 bin counters (:func:`bin_counts`).
    min_count : int, default 10
        The NOTE's count for a bin to be fitted.
    points : int, default 3
        The bins of the fit (the NOTE's three).

    Returns
    -------
    HistogramEstimate

    Raises
    ------
    ValueError
        Fewer than ``points`` bins from 1 to 15 with ``min_count`` or more (the run is too short, or errs too little, for the
        NOTE's fit); an extrapolation that would hold more than every test block.

    Examples
    --------
    Counts that fall tenfold per bin: the line is that fall, and the tail beyond the measured bins follows it:

    >>> c = np.zeros(17, dtype=int); c[:5] = [888_900, 100_000, 10_000, 1_000, 100]
    >>> e = histogram_estimate(c)
    >>> e.fit_k, round(e.slope, 9), float(f"{e.hm[5]:.3g}"), e.slope_not_increasing
    ((2, 3, 4), -1.0, 1e-05, True)
    """
    cnt = np.asarray(counts).astype(np.int64).ravel()
    if cnt.shape != (N_BINS,) or np.any(cnt < 0):
        raise ValueError("the bin counters are 17 counts, 0 or more (174A.9.2)")
    if int(min_count) < 1 or int(points) < 2:
        raise ValueError("min_count is at least 1 and points at least 2")
    hm = measured_histogram(cnt)
    ks = [k for k in range(1, _LAST) if cnt[k] >= int(min_count)]
    if len(ks) < int(points):
        raise ValueError(f"the NOTE's fit takes {int(points)} bins from 1 to 15 with {int(min_count)} or more counts; this histogram "
                         f"has {len(ks)} ({ks}): a run too short, or a receiver erring too little, to extrapolate")
    fit = ks[-int(points):]
    b, a = np.polyfit(np.asarray(fit, dtype=float), np.log10(hm[fit]), 1)
    b, a = float(b), float(a)
    out = hm.copy()
    top = fit[-1]
    k = np.arange(top + 1, _LAST)
    out[top + 1: _LAST] = 10.0 ** (a + b * k)
    out[_LAST] = 10.0 ** (a + b * _LAST) / (1.0 - 10.0 ** b) if b < 0 else 10.0 ** (a + b * _LAST)
    rest = float(out[1:].sum())
    if rest > 1.0:
        raise ValueError(f"the extrapolated bins 1 to 16 hold {rest:.3g} of the test blocks, more than all of them: the line "
                         f"(slope {b:.3g} per bin) does not describe this histogram")
    out[0] = 1.0 - rest
    checks, verdict = [], None
    if hm[2] > 0 and hm[4] > 0:
        bound = (math.log10(hm[4]) - math.log10(hm[2])) / 2.0
        for kk in range(5, N_BINS):
            if cnt[kk] > 0:
                checks.append((kk, (math.log10(hm[kk]) - math.log10(hm[4])) / (kk - 4), bound))
        verdict = all(v < bd for _, v, bd in checks)
    return HistogramEstimate(out, tuple(fit), tuple(int(cnt[x]) for x in fit), b, a, tuple(checks), verdict, ESTIMATE_LABEL)


def error_ratio_estimate(counts, *, p, ber_added, bler_limit, ber_total=None, mask=None, min_count: int = 10) -> ErrorRatioEstimate:
    """The block error ratio of a lane's extrapolated histogram (:func:`histogram_estimate`) by 174A.9.6, and the extrapolated
    histogram against the mask of 174A.9.5: an estimate of what a full-length test would find, labelled so.

    A short run proves a fail and never a pass; an estimate does not change that: whatever it gives, the run's
    verdict is the run's (:func:`error_ratio_report`).

    Parameters
    ----------
    counts : array_like of int
        The lane's 17 bin counters.
    p : int
        The PMD's number of physical lanes.
    ber_added, bler_limit : float
        As :func:`error_ratio_report`'s.
    ber_total : float, optional
        For the mask's default, ``hmax(ber_max(ber_total, ber_added), p=p)[1:]``.
    mask : array_like, optional
        Hmax(1) to Hmax(K) (a table's numbers); one of ``mask`` and ``ber_total`` is given.
    min_count : int, default 10

    Returns
    -------
    ErrorRatioEstimate

    Raises
    ------
    ValueError
        As :func:`histogram_estimate`; neither a mask nor BERtotal.

    Examples
    --------
    >>> c = np.zeros(17, dtype=int); c[:5] = [888_900, 100_000, 10_000, 1_000, 100]
    >>> e = error_ratio_estimate(c, p=1, ber_total=2.921e-4, ber_added=6.4e-5, bler_limit=1.45e-11)
    >>> e.bler_under_limit, e.under_mask, e.label.startswith("estimate")
    (True, True, True)
    """
    if mask is None and ber_total is None:
        raise ValueError("give the mask (Hmax(1) to Hmax(K)) or BERtotal to make it from")
    limit = float(bler_limit)
    if not 0.0 < limit < 1.0:
        raise ValueError(f"bler_limit is a ratio in (0, 1), not {bler_limit!r}")
    m = hmax(ber_max(ber_total, ber_added), p=p)[1:] if mask is None else np.asarray(mask, dtype=float).ravel()
    h = histogram_estimate(counts, min_count=min_count)
    value = bler_per_lane(h.hm, p=p, ber_added=ber_added)
    under = mask_test(h.hm, m).bins
    return ErrorRatioEstimate(h, value, limit, bool(value < limit), bool(all(under)), under, ESTIMATE_LABEL)
