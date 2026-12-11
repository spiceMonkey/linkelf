"""The transmitter functional test of P802.3dj D3.3 180.9.8 (and Clauses 181 to 183 by reference): a functional receiver's symbol
error histogram against its mask, and the attenuation that sets the receiver's operating point.

The test (180.9.8): the transmitter under test sends its test pattern through a test fiber with the compliance channel's
reflection and dispersion (180.9.6.2), a variable optical attenuator (VOA) and an optical receiver (ORx) that meets the PMD's
receive table; a PRBS checker behind the PAM4 decoder counts, in each test block, the test symbols with an error, and the
histogram of those counts (180.9.8.2) is held against a mask: a fraction of test blocks with ``k`` errored test symbols above
Hmax(k) (Table 180-17, k = 1 to 8), or any test block with more than 8, indicates a probable failure. The measurement lasts at
least 60 s.

Here:

- :func:`voa_level_db` is Equations (180-16) to (180-20): the test fiber's correction (the transmitter's power budget with its
  measured eye closures, Equation (180-18), less the test fiber's, Equation (180-19)) plus the ORx's correction (the receive
  table's sensitivity at the transmitter's TECQ less the ORx's own), less the test margin of 1.5 dB;
- :func:`~linkelf.core.analysis.error_ratio.pam4_bit_errors` (imported here) and :func:`test_block_errors` count errored test
  symbols per test block from a run's decisions;
  :func:`error_histogram` makes the histogram; :func:`judge_error_histogram` holds it against the mask, with a verdict;
- :func:`symbol_error_mask` is the mask from an error ratio: Hmax(k) of Annex 174A.9.5 at ``ber_max``.

The test symbol, the test block and the mask are those of P802.3dj D3.3 Annex 174A, to which 180.9.8 and 180.9.8.2 point, and
come from :mod:`linkelf.core.analysis.error_ratio`: a test symbol is five consecutive PAM4 symbols (two Gray-coded bits each,
IEEE 802.3-2022 120.5.7), a test block 544 / p test symbols taken every fourth from a set of 4 x 544 / p (174A.9.2), and Hmax(k)
the binomial law of Equations (174A-5) and (174A-6), which gives Table 180-17 (at 2.4e-5, p = 1) to its three digits. The test
symbols are taken in order from the first decision counted; precoding, which the FnRx may ask of the transmitter (180.9.8), is
not modelled.

A short run cannot prove a pass: the 60 s the clause asks for are about 2.3e9 test blocks at 106.25 GBd. :func:`judge_error_histogram`
therefore proves a bin's outcome either on a run of the clause's length (the clause's own comparison) or by the run's
statistics at a stated confidence (a count too large for the mask to be the truth proves a fail; an upper bound under the
mask proves a pass; :func:`~linkelf.core.analysis.error_ratio.judge_bins`), and a count beyond the last bin always fails. The
clause's comparison is its own: exceeding the mask indicates a failure (180.9.8), so a bin at its limit passes, where 174A.9.5
asks for less than the limit.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.error_ratio import BinCheck, pam4_bit_errors  # noqa: F401  (the core's, kept reachable from here)

__all__ = ["ErrorHistogram", "symbol_error_mask", "test_block_errors", "error_histogram", "judge_error_histogram", "blocks_in",
           "voa_level_db", "rx_sensitivity_dbm"]


class ErrorHistogram(NamedTuple):
    """Test blocks by the number of errored test symbols in them."""

    counts: np.ndarray          # counts[k]: test blocks with k errored test symbols, k = 0, 1, ...
    n_blocks: int

    @property
    def fractions(self) -> np.ndarray:
        """H(k): each count over the number of test blocks."""
        return self.counts / self.n_blocks if self.n_blocks else np.full(self.counts.size, np.nan)


def symbol_error_mask(ber_max, *, p=1, k_max=8) -> np.ndarray:
    """Hmax(k), k = 1 to ``k_max``: the probability of exactly ``k`` errored test symbols in a test block of 544 / p test symbols
    under random bit errors at ``ber_max`` (P802.3dj D3.3 Annex 174A.9.5, Equations (174A-5) and (174A-6), which 180.9.8.2 points
    to with BERmax 2.4e-5 and p = 1; :func:`~linkelf.core.analysis.error_ratio.hmax`).

    It gives Table 180-17 to its three digits; the limits a check uses are the table's numbers (profile data).

    Parameters
    ----------
    ber_max : float
        In (0, 1/2).
    p : int, default 1
        The number of physical lanes; it divides 544.
    k_max : int, default 8
        At most 16.

    Returns
    -------
    numpy.ndarray
        ``k_max`` values, Hmax(1) first.

    Examples
    --------
    >>> [float(f"{h:.3g}") for h in symbol_error_mask(2.4e-5)[:3]]      # Table 180-17: 1.15e-1, 7.47e-3, 3.24e-4
    [0.115, 0.00747, 0.000324]
    """
    if not 1 <= int(k_max) <= E.N_BINS - 1:
        raise ValueError(f"k_max is 1 to {E.N_BINS - 1}, the mask's bins, not {k_max!r}")
    return E.hmax(ber_max, p=p)[1: int(k_max) + 1]


def test_block_errors(bit_errors, *, p=1) -> np.ndarray:
    """Errored test symbols in each test block (P802.3dj D3.3 Annex 174A.9.2, to which 180.9.8 points;
    :func:`~linkelf.core.analysis.error_ratio.block_errors`): ten bits to a test symbol, a test block every fourth test symbol of
    a set of 4 x 544 / p; a test symbol with any bit error is errored; a last incomplete set is left out.

    Parameters
    ----------
    bit_errors : array_like of bool
        One per bit (:func:`~linkelf.core.analysis.error_ratio.pam4_bit_errors`).
    p : int, default 1
        The parameter p of the mask (180.9.8.2: 1).

    Returns
    -------
    numpy.ndarray of int
        One count per whole test block, set by set.

    Examples
    --------
    >>> e = np.zeros(2 * 21760, dtype=bool)
    >>> e[[0, 9, 10, 21760 + 3]] = True        # set 0: bits 0 and 9 in test symbol 0 (block 0), bit 10 in symbol 1 (block 1)
    >>> test_block_errors(e).tolist()
    [1, 1, 0, 0, 1, 0, 0, 0]
    """
    return E.block_errors(bit_errors, p=p)


test_block_errors.__test__ = False      # not a pytest test, whatever its name


def error_histogram(block_errors, *, k_max=None) -> ErrorHistogram:
    """The histogram of 180.9.8.2: test blocks by their number of errored test symbols.

    Parameters
    ----------
    block_errors : array_like of int
        One count per test block (:func:`test_block_errors`).
    k_max : int, optional
        Length the counts are padded to (``k_max + 1`` entries) when the largest count is smaller.

    Examples
    --------
    >>> h = error_histogram([0, 0, 1, 0, 2, 1])
    >>> h.counts.tolist(), h.n_blocks, h.fractions[1].item()
    ([3, 2, 1], 6, 0.3333333333333333)
    """
    b = np.asarray(block_errors).astype(np.int64).ravel()
    if b.size and b.min() < 0:
        raise ValueError("a block's count of errored test symbols is not negative")
    n = int(max(b.max(initial=0), -1 if k_max is None else int(k_max))) + 1
    return ErrorHistogram(np.bincount(b, minlength=n), int(b.size))


def blocks_in(seconds, baud_hz, *, p=1, bits_per_symbol=2) -> int:
    """Whole test blocks a lane sends in ``seconds`` at ``baud_hz`` (the 60 s of 180.9.8.2 at 106.25 GBd: 2,343,750,000): a test
    block is 544 / p test symbols of ten bits (Annex 174A.9.2).

    Examples
    --------
    >>> blocks_in(60.0, 106.25e9)
    2343750000
    """
    if int(p) < 1 or E.CODEWORD_SYMBOLS % int(p):
        raise ValueError(f"p divides the {E.CODEWORD_SYMBOLS} test symbols of a test block, not {p!r}")
    block_bits = E.TEST_SYMBOL_BITS * (E.CODEWORD_SYMBOLS // int(p))
    return int(np.floor(float(seconds) * float(baud_hz) * bits_per_symbol / block_bits + 1e-9))


def judge_error_histogram(hist: ErrorHistogram, mask, *, blocks_required: int, confidence: float = 0.99) -> tuple[tuple, str]:
    """The histogram against the mask (P802.3dj D3.3 180.9.8, 180.9.8.2), each bin with whether its outcome is proven, and the
    verdict.

    Bins 1 to K (the mask's length): passed when H(k) <= Hmax(k), the clause's comparison (exceeding the mask indicates a
    failure; 174A.9.5's own test asks for less than the mask). Proven when the run holds at least
    ``blocks_required`` test blocks (the clause's measurement time: the comparison is the test), or, for a shorter run, when the
    run's statistics settle it at ``confidence``: a fail when a probability at the mask would give the count or more with
    probability at most ``1 - confidence`` (binomial), a pass when the one-sided Clopper-Pearson upper bound of the bin's
    probability is at most the mask. Beyond K: one row, passed when no test block has more than K errored test symbols; a count
    there fails for certain (the clause reads any such count as a failure), and a pass is proven only on a run of the clause's
    length.

    Parameters
    ----------
    hist : ErrorHistogram
    mask : array_like
        Hmax(1) to Hmax(K): Table 180-17.
    blocks_required : int
        Test blocks in the clause's minimum measurement time (:func:`blocks_in`).
    confidence : float, default 0.99
        In (0.5, 1).

    Returns
    -------
    checks : tuple of BinCheck
        K rows and the row beyond (:class:`~linkelf.core.analysis.error_ratio.BinCheck`, imported here).
    verdict : {"pass", "fail", "not proven"}
        ``"fail"`` when a row fails and is proven, else ``"not proven"`` when a row is not proven, else ``"pass"``.

    Examples
    --------
    One test block in a thousand with 9 errored test symbols fails at once; a clean short run is not proven:

    >>> mask = [1.15e-1, 7.47e-3, 3.24e-4, 1.05e-5, 2.73e-7, 5.88e-9, 1.08e-10, 1.75e-12]
    >>> judge_error_histogram(error_histogram([9] + [0] * 999), mask, blocks_required=2343750000)[1]
    'fail'
    >>> judge_error_histogram(error_histogram([0] * 1000), mask, blocks_required=2343750000)[1]
    'not proven'
    """
    if int(blocks_required) < 1:
        raise ValueError("blocks_required is at least 1")
    checks = E.judge_bins(hist.counts, mask, strict=False, blocks_required=blocks_required, confidence=confidence)
    n, K = int(hist.n_blocks), len(checks)
    x = int(np.asarray(hist.counts)[K + 1:].sum())
    beyond_passed = x == 0
    full = n >= int(blocks_required)
    checks += (BinCheck(K + 1, x, x / n, 0.0, beyond_passed, bool(full or not beyond_passed), beyond=True),)
    return checks, E.overall_verdict(checks)


def rx_sensitivity_dbm(table, tecq_db) -> float:
    """The receive table's sensitivity (OMA_outer, max) at a transmitter's TECQ: a constant below a knee and a constant plus TECQ
    from it on (P802.3dj D3.3 Table 180-8: -3.4 dBm below 0.9 dB, -4.3 dBm + TECQ from 0.9 dB to SECQ).

    Parameters
    ----------
    table : mapping
        ``{"knee_db", "below_dbm", "offset_dbm"}``: a profile's ``rx_sensitivity_oma_max``.
    tecq_db : float

    Examples
    --------
    >>> t = {"knee_db": 0.9, "below_dbm": -3.4, "offset_dbm": -4.3}
    >>> rx_sensitivity_dbm(t, 0.5), round(rx_sensitivity_dbm(t, 2.0), 12)
    (-3.4, -2.3)
    """
    t = dict(table)
    x = float(tecq_db)
    return float(t["below_dbm"]) if x < float(t["knee_db"]) else float(t["offset_dbm"]) + x


def voa_level_db(*, channel_insertion_loss_db, penalties_allocation_db, dut_tdecq_db, dut_tecq_db, test_fiber_loss_db,
                 test_fiber_penalties_db, test_fiber_tdecq_db, rx_sensitivity_max_dbm, orx_sensitivity_dbm, test_margin_db=1.5) -> float:
    """The VOA's attenuation of the functional receiver, in dB (P802.3dj D3.3 Equations (180-16) to (180-20)).

    The test fiber's correction is the transmitter's power budget (the channel insertion loss and the MPI and DGD allocation of
    the illustrative budget, plus max(TECQ, TDECQ) as measured, Equation (180-18)) less the test fiber's (its loss, its MPI and
    DGD penalties and the transmitter's TDECQ over it, Equation (180-19)); the ORx's correction is the receive table's
    sensitivity at the transmitter's TECQ less the ORx's own at that TECQ; the level is their sum less the test margin. (The
    draft's text of Equations (180-16) and (180-20) carries the test margin in one or the other after an edit; the sum is the
    same.)

    Parameters
    ----------
    channel_insertion_loss_db, penalties_allocation_db : float
        Of the PMD's illustrative power budget (Table 180-9: 3 dB, and 0.1 dB of MPI with 0.2 dB of DGD).
    dut_tdecq_db, dut_tecq_db : float
        Measured: TDECQ over the test fiber, and TECQ.
    test_fiber_loss_db, test_fiber_penalties_db, test_fiber_tdecq_db : float
        The test fiber's loss, its MPI and DGD penalties, and the transmitter's TDECQ over it (best estimates).
    rx_sensitivity_max_dbm : float
        The receive table's sensitivity at the transmitter's TECQ (:func:`rx_sensitivity_dbm`).
    orx_sensitivity_dbm : float
        The ORx's sensitivity at that TECQ.
    test_margin_db : float, default 1.5

    Returns
    -------
    float

    Examples
    --------
    A test fiber as the budget assumes it (no loss but the budget's, its TDECQ the measured one) and an ORx exactly at the table's
    sensitivity: the budget's loss and allocation, less the margin:

    >>> voa_level_db(channel_insertion_loss_db=3.0, penalties_allocation_db=0.3, dut_tdecq_db=2.0, dut_tecq_db=1.5,
    ...              test_fiber_loss_db=0.0, test_fiber_penalties_db=0.0, test_fiber_tdecq_db=2.0, rx_sensitivity_max_dbm=-2.8,
    ...              orx_sensitivity_dbm=-2.8) == 3.0 + 0.3 - 1.5
    True
    """
    budget = float(channel_insertion_loss_db) + float(penalties_allocation_db) + max(float(dut_tecq_db), float(dut_tdecq_db))
    fiber = float(test_fiber_loss_db) + float(test_fiber_penalties_db) + float(test_fiber_tdecq_db)
    orx = float(rx_sensitivity_max_dbm) - float(orx_sensitivity_dbm)
    return float(budget - fiber + orx - float(test_margin_db))
