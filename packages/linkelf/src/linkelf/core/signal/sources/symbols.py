"""Patterns: LFSR and PRBS generators and Gray PAM4 mapping, and the IEEE 802.3 PAM4 test patterns.

Generators are stateful in the process-view sense: each call returns the next chunk and a state to
pass to the following call, so a stream can be produced in chunks of any size.

Two shift-register conventions live here. :func:`lfsr_chunk` and :func:`prbs_stream_chunk` output the register's last
stage; the statistical engine's results depend on them and they stay as they are. :func:`lfsr_feedback_bits`,
:func:`prbs9q`, :func:`prbs13q`, :func:`prbs31q` and :func:`ssprq` follow IEEE 802.3's shift registers (Figures 94-6 and
49-9): each step's output is the new feedback bit, stage S0 is loaded with it, and PRBS31 inverts it. They reproduce the
worked examples of 802.3-2022 120.5.11.2.1 and 120.5.11.2.2, IEEE's published SSPRQ sequence (120.5.11.2.3), and the
transitions of 802.3ck-2022 Table 162-13 (PRBS9Q). :func:`square_wave` is the square wave test pattern of 120.5.11.2.4 (PAM4)
and 120.5.11.1.3 (NRZ), which has no register. :func:`sspr` is the NRZ short stress pattern random of OIF-CEI-04.0 Annex 2.D.2,
built from PRBS28 blocks whose seeds are sent first.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["PAM4_LEVELS", "PRBS9_TAPS", "PRBS13_TAPS", "PRBS31_TAPS", "PRBS13Q_SEED", "SSPRQ_SECTIONS", "LfsrChunk",
           "PatternChunk", "lfsr_chunk", "gray_symbols", "prbs_stream_init", "prbs_stream_chunk", "first_run_index",
           "lfsr_feedback_bits", "prbs9q", "prbs13q", "prbs31q", "ssprq", "SQUARE_WAVE_RUN", "square_wave", "PRBS28_TAPS",
           "SSPR_SEEDS", "SSPR_BLOCK_BITS", "SSPR_CID_BITS", "prbs28_block", "sspr"]

PAM4_LEVELS = np.array([-1.0, -1.0 / 3, 1.0 / 3, 1.0])
"""Normalized PAM4 levels of symbols 0 to 3."""

PRBS9_TAPS = np.array([9, 5])
"""Feedback stages (1-based) of PRBS9, polynomial 1 + x^5 + x^9 (IEEE 802.3's PRBS9, 83.5.10 and Table 68-6)."""

PRBS13_TAPS = np.array([13, 12, 2, 1])
"""Feedback stages (1-based) of PRBS13, polynomial 1 + x + x^2 + x^12 + x^13."""

PRBS31_TAPS = np.array([31, 28])
"""Feedback stages (1-based) of PRBS31, polynomial 1 + x^28 + x^31 (IEEE 802.3 49.2.8)."""

PRBS13Q_SEED = np.array([0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1])
"""The seed of IEEE 802.3-2022 120.5.11.2.1's worked example, stage S0 first."""

SSPRQ_SECTIONS = ((0x00000002, 10924), (0x34013FF7, 10922), (0x0CCCCCCC, 10922))
"""SSPRQ's bit sequence A (802.3-2022 Table 120-2): (PRBS31 seed with S30 the most significant bit, length in bits) per
section."""

SQUARE_WAVE_RUN = 8
"""Symbols in each half of the square wave test pattern (802.3-2022 120.5.11.1.3 and 120.5.11.2.4): eight of the top symbol,
then eight zeros."""

PRBS28_TAPS = np.array([28, 25])
"""Feedback stages (1-based) of PRBS28, polynomial x^28 + x^25 + 1 (OIF-CEI-04.0 Annex 2.D.2: taps 25 and 28)."""

SSPR_SEEDS = (0x0080080, 0xFFFFFFF)
"""The PRBS28 seeds of SSPR's blocks 1 and 3 (OIF-CEI-04.0 Annex 2.D.2), sent first, the most significant bit first."""

SSPR_BLOCK_BITS = 5437
"""Bits in each of SSPR's PRBS28 blocks (1 and 3); its differentially encoded block 4 has 3 fewer, or as many in the annex's
32,768-bit option."""

SSPR_CID_BITS = 73
"""Bits in SSPR's consecutive-identical-digits block (block 2): a one, then 72 zeros."""


class LfsrChunk(NamedTuple):
    bits: np.ndarray
    state_bits: np.ndarray


class PatternChunk(NamedTuple):
    symbols: np.ndarray
    bits: np.ndarray
    state: np.ndarray


def lfsr_chunk(state_bits, taps_1based, n_bits):
    """Next bits of a Fibonacci linear-feedback shift register.

    Parameters
    ----------
    state_bits : array_like
        Register contents, stage 1 first; the last stage is the output.
    taps_1based : array_like
        Stages (1-based) whose XOR is fed back into stage 1.
    n_bits : int
        Number of output bits.

    Returns
    -------
    LfsrChunk
        ``bits`` (int8; the first is the current last stage) and ``state_bits`` for the next call.

    Examples
    --------
    >>> blk = lfsr_chunk([1, 0, 0], [3, 2], 7)
    >>> blk.bits.tolist(), lfsr_chunk(blk.state_bits, [3, 2], 7).bits.tolist()
    ([0, 0, 1, 0, 1, 1, 1], [0, 0, 1, 0, 1, 1, 1])
    """
    state_bits = [int(b) for b in np.ravel(state_bits)]
    width = len(state_bits)
    register = sum(b << i for i, b in enumerate(state_bits))
    tap_mask = sum(1 << (int(t) - 1) for t in np.ravel(taps_1based))
    keep, top = (1 << width) - 1, width - 1
    bits = np.empty(int(n_bits), dtype=np.int8)
    for i in range(int(n_bits)):
        bits[i] = register >> top
        register = ((register << 1) & keep) | ((register & tap_mask).bit_count() & 1)
    return LfsrChunk(bits, np.array([(register >> i) & 1 for i in range(width)]))


def gray_symbols(bits):
    """Gray-coded PAM4 symbols from bit pairs, first bit most significant.

    00, 01, 11, 10 map to 0, 1, 2, 3. An odd trailing bit is ignored.

    Parameters
    ----------
    bits : array_like
        Bits (0/1 or bool).

    Returns
    -------
    numpy.ndarray
        Symbols 0..3, ``len(bits) // 2`` of them.

    Examples
    --------
    >>> gray_symbols([0, 0, 0, 1, 1, 1, 1, 0, 1]).tolist()
    [0, 1, 2, 3]
    """
    bits = np.asarray(bits)
    pairs = bits.astype(int)[: len(bits) // 2 * 2].reshape(-1, 2)
    return pairs[:, 0] * 2 + (pairs[:, 0] ^ pairs[:, 1])


def prbs_stream_init(seed_bits):
    """Initial state of a PRBS symbol stream (:func:`prbs_stream_chunk`).

    Parameters
    ----------
    seed_bits : array_like
        LFSR seed, stage 1 first.

    Returns
    -------
    numpy.ndarray
        The LFSR bits followed by the bit position within the PRBS period.
    """
    return np.r_[np.asarray(seed_bits).astype(int).ravel(), 0]


def prbs_stream_chunk(state, taps_1based, n_symbols):
    """Next Gray PAM4 symbols of a PRBS stream, continuing across calls.

    Bit pairs run on across the PRBS period, so the symbols repeat every 2^m - 1 (two periods of
    bits). With PRBS13 this is PRBS13Q as IEEE 802.3 clause 120.5.11.2.1 defines it: 8191
    symbols from two repetitions of PRBS13.

    Parameters
    ----------
    state : numpy.ndarray
        From :func:`prbs_stream_init` or the previous call.
    taps_1based : array_like
        LFSR feedback stages, e.g. :data:`PRBS13_TAPS`.
    n_symbols : int
        Number of symbols.

    Returns
    -------
    PatternChunk
        ``symbols`` (0..3), the ``bits`` they came from, and the ``state`` for the next call.

    See Also
    --------
    lfsr_chunk, gray_symbols

    Examples
    --------
    >>> state = prbs_stream_init([1, 0, 0])
    >>> a = prbs_stream_chunk(state, [3, 2], 4)
    >>> b = prbs_stream_chunk(a.state, [3, 2], 3)
    >>> a.symbols.tolist() + b.symbols.tolist() == prbs_stream_chunk(state, [3, 2], 7).symbols.tolist()
    True
    """
    lfsr, position = state[:-1], int(state[-1])
    period = (1 << len(lfsr)) - 1
    parts, missing = [np.zeros(0, dtype=np.int8)], 2 * int(n_symbols)
    while missing > 0:
        run = min(missing, period - position)
        block = lfsr_chunk(lfsr, taps_1based, run)
        parts.append(block.bits)
        lfsr, position, missing = block.state_bits, (position + run) % period, missing - run
    bits = np.concatenate(parts)
    return PatternChunk(gray_symbols(bits), bits, np.r_[lfsr, position])


def first_run_index(x, value, run_length):
    """Start of the first run of ``run_length`` consecutive entries equal to ``value``.

    Parameters
    ----------
    x : array_like
        Sequence.
    value
        Value to look for.
    run_length : int
        Run length.

    Returns
    -------
    int
        0-based start index, or -1 if there is no such run.

    Examples
    --------
    >>> first_run_index([3, 3, 0, 3, 3, 3], 3, 3), first_run_index([0, 1], 3, 2)
    (3, -1)
    """
    is_run = np.convolve((np.asarray(x) == value).astype(int), np.ones(run_length, dtype=int), "valid") == run_length
    return int(np.argmax(is_run)) if is_run.any() else -1


# ------------------------------------------------------------------ IEEE 802.3's shift registers and PAM4 test patterns

def lfsr_feedback_bits(seed_bits, taps_1based, n_bits, *, invert=False):
    """Next bits of a shift register drawn as IEEE 802.3 draws its PRBS generators (Figures 94-6 and 49-9).

    Stages S0 to S(m-1). Each step forms the feedback, the XOR of stages ``t - 1`` for every tap ``t`` (the term x^t of
    the polynomial), outputs it (inverted when ``invert``), shifts every stage up by one and loads S0 with it. So the
    output bit sequence ``b`` satisfies ``b[n] = XOR of b[n - t]`` over the taps, started from the seed (S0 is the
    newest bit). This is not the convention of :func:`lfsr_chunk`, which outputs the last stage.

    Parameters
    ----------
    seed_bits : array_like
        Stages S0 to S(m-1), S0 first.
    taps_1based : array_like
        Exponents of the polynomial's terms other than 1, e.g. :data:`PRBS13_TAPS` or :data:`PRBS31_TAPS`.
    n_bits : int
    invert : bool, default False
        Output the inverted feedback, as 802.3's PRBS31 (49.2.8) does; the register itself is not inverted.

    Returns
    -------
    LfsrChunk
        ``bits`` (int8) and ``state_bits`` (S0 first) for the next call.

    Examples
    --------
    >>> a = lfsr_feedback_bits([1, 0, 0], [3, 2], 4)
    >>> b = lfsr_feedback_bits(a.state_bits, [3, 2], 3)
    >>> a.bits.tolist() + b.bits.tolist() == lfsr_feedback_bits([1, 0, 0], [3, 2], 7).bits.tolist()
    True
    """
    seed = np.asarray(seed_bits).astype(np.int8).ravel()
    taps = np.asarray(taps_1based, dtype=int).ravel()
    m, n = seed.size, int(n_bits)
    if m == 0 or taps.size == 0 or taps.min() < 1 or taps.max() > m:
        raise ValueError(f"taps must be stages 1 to {m}")
    if n < 0:
        raise ValueError("n_bits must not be negative")
    # b[-k] = S(k-1): the register holds the last m outputs, newest in S0
    b = np.empty(m + n, dtype=np.int8)
    b[:m] = seed[::-1]
    step = int(taps.min())
    for start in range(m, m + n, step):
        end = min(start + step, m + n)
        acc = b[start - taps[0]:end - taps[0]].copy()
        for t in taps[1:]:
            acc ^= b[start - t:end - t]
        b[start:end] = acc
    bits = b[m:] ^ np.int8(1 if invert else 0)
    return LfsrChunk(bits.astype(np.int8), b[::-1][:m].astype(int))


def prbs9q(n_symbols=511, *, seed_bits=None):
    """PRBS9Q, IEEE 802.3's short PAM4 test pattern for transmitter jitter (802.3ck-2022 162.9.4.7, P802.3dj D3.3 179.9.4.7).

    Gray-coded pairs of bits (120.5.7.1) of two repetitions of PRBS9 (polynomial 1 + x^5 + x^9, :data:`PRBS9_TAPS`, drawn by
    802.3's shift register as :func:`lfsr_feedback_bits` draws it), so the symbols repeat every 511; the pairs run on across the
    PRBS period, as PRBS13Q's do.

    The sequence is checked not against the clause that defines it (802.3ck-2022's 120.5.11.2.a) but against one that
    uses it: every row of 802.3ck-2022 Table 162-13 (the twelve transitions of the jitter measurement and its
    reference, the run of five 3s) is found at its indices, which pins the polynomial, the register's direction and the Gray
    code. The start (the seed) is not pinned: all ones by default, LinkElf's choice.
    The jitter measurement locates the table's reference itself, so the start does not change it.

    Parameters
    ----------
    n_symbols : int, default 511
        One period by default; more repeats it.
    seed_bits : array_like, optional
        Stages S0 to S8; all ones by default.

    Returns
    -------
    numpy.ndarray
        Symbols 0 to 3 (int).

    Examples
    --------
    >>> s = prbs9q()
    >>> "".join(map(str, s[:16])), np.bincount(s).tolist(), first_run_index(s, 3, 5)
    ('0012322303231310', [127, 128, 128, 128], 186)
    """
    seed = np.ones(9, dtype=int) if seed_bits is None else seed_bits
    period = gray_symbols(lfsr_feedback_bits(seed, PRBS9_TAPS, 2 * 511).bits)
    return np.resize(period, int(n_symbols))


def prbs13q(n_symbols=8191, *, seed_bits=PRBS13Q_SEED):
    """PRBS13Q, IEEE 802.3's PAM4 test pattern of 802.3-2022 120.5.11.2.1.

    Gray-coded pairs of bits (120.5.7.1) of two repetitions of PRBS13 (polynomial of Equation (94-3), the generator of
    Figure 94-6), so the symbols repeat every 8191; the pairs run on across the PRBS period. From the seed of the
    clause's worked example by default.

    Parameters
    ----------
    n_symbols : int, default 8191
        One period by default; more repeats it.
    seed_bits : array_like, default :data:`PRBS13Q_SEED`
        Stages S0 to S12.

    Returns
    -------
    numpy.ndarray
        Symbols 0 to 3 (int).

    Examples
    --------
    >>> "".join(map(str, prbs13q(12)))
    '103132022011'
    """
    period = gray_symbols(lfsr_feedback_bits(seed_bits, PRBS13_TAPS, 2 * 8191).bits)
    return np.resize(period, int(n_symbols))


def prbs31q(n_symbols, *, seed_bits=None):
    """PRBS31Q, IEEE 802.3's PAM4 test pattern of 802.3-2022 120.5.11.2.2: the first ``n_symbols`` of its period.

    Gray-coded pairs of bits (120.5.7.1) of PRBS31 as 49.2.8 defines it (polynomial 1 + x^28 + x^31, the inverted
    feedback output), the pairs running on across the PRBS period (2^31 - 1 symbols).

    Parameters
    ----------
    n_symbols : int
    seed_bits : array_like, optional
        Stages S0 to S30; all ones by default (the clause's worked example).

    Returns
    -------
    numpy.ndarray
        Symbols 0 to 3 (int).

    Examples
    --------
    >>> "".join(map(str, prbs31q(16)))
    '2222222222222201'
    """
    seed = np.ones(31, dtype=int) if seed_bits is None else seed_bits
    return gray_symbols(lfsr_feedback_bits(seed, PRBS31_TAPS, 2 * int(n_symbols), invert=True).bits)


def ssprq(n_symbols=65535):
    """SSPRQ, the short stress pattern random quaternary of IEEE 802.3-2022 120.5.11.2.3.

    Bit sequence A is three sections of PRBS31 (49.2.8, Figure 49-9), each started from its seed of Table 120-2
    (:data:`SSPRQ_SECTIONS`, S30 the most significant bit), 32768 bits in all; B is two repetitions of A without their
    first and last bits. The pattern is four PAM4 sequences in a row: A Gray coded (120.5.7.1); A Gray coded and each
    symbol n replaced by 3 - n; the first 32766 bits of B Gray coded; the last 32768 bits of B Gray coded and inverted.
    It repeats every 65535 symbols and is the same sequence as IEEE's published file of it.

    Parameters
    ----------
    n_symbols : int, default 65535
        One period by default; more repeats it.

    Returns
    -------
    numpy.ndarray
        Symbols 0 to 3 (int).

    Examples
    --------
    >>> s = ssprq()
    >>> s.size, np.bincount(s).tolist()
    (65535, [15215, 17553, 17552, 15215])
    """
    parts = []
    for seed, length in SSPRQ_SECTIONS:
        state = [(int(seed) >> i) & 1 for i in range(31)]
        parts.append(lfsr_feedback_bits(state, PRBS31_TAPS, length, invert=True).bits)
    a = np.concatenate(parts)
    b = np.concatenate([a, a])[1:-1]
    period = np.concatenate([gray_symbols(a), 3 - gray_symbols(a), gray_symbols(b[:32766]), 3 - gray_symbols(b[-32768:])])
    return np.resize(period, int(n_symbols))


def square_wave(n_symbols=2 * SQUARE_WAVE_RUN, *, n_levels=4):
    """The square wave test pattern of IEEE 802.3: eight of the top symbol, then eight zeros, repeated.

    For PAM4 (``n_levels=4``) the square wave (quaternary) of 802.3-2022 120.5.11.2.4, eight threes followed by eight zeros, which
    the optical PMD clauses name for the transition time, the wavelength and RIN (Tables 121-10, 122-15, 124-10, 140-10, 151-11) and
    which P802.3dj D3.3 176.7.4.6 takes by reference; for NRZ (``n_levels=2``) the square wave of 120.5.11.1.3, eight ones followed
    by eight zeros. The pattern starts with the top symbol, as the clauses write it.

    Parameters
    ----------
    n_symbols : int, default 16
        One period by default; more repeats it.
    n_levels : {4, 2}, default 4
        PAM4 or NRZ: the clauses define no other.

    Returns
    -------
    numpy.ndarray
        Symbols (int): ``n_levels - 1`` or 0.

    Raises
    ------
    ValueError
        A level count other than 2 or 4, or a negative length.

    Examples
    --------
    >>> "".join(map(str, square_wave()))
    '3333333300000000'
    >>> square_wave(20, n_levels=2).tolist()
    [1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1]
    """
    if int(n_levels) not in (2, 4):
        raise ValueError(f"the square wave test pattern is defined for NRZ (2 levels) and PAM4 (4 levels), not {n_levels!r}")
    if int(n_symbols) < 0:
        raise ValueError("n_symbols must not be negative")
    period = np.r_[np.full(SQUARE_WAVE_RUN, int(n_levels) - 1), np.zeros(SQUARE_WAVE_RUN, dtype=int)]
    return np.resize(period, int(n_symbols))


# ------------------------------------------------------------------ OIF's NRZ short stress pattern

def prbs28_block(seed, n_bits):
    """``n_bits`` of PRBS28 (x^28 + x^25 + 1) as OIF-CEI-04.0 Annex 2.D.2 draws SSPR's blocks: the 28 bits of the seed first,
    its most significant bit first, then each bit the XOR of the bits 25 and 28 before it.

    That is IEEE 802.3's form of the register (:func:`lfsr_feedback_bits`) started from the seed with its least significant
    bit in stage S0 (the newest bit), its output preceded by the seed itself.

    Parameters
    ----------
    seed : int
        28 bits, not 0.
    n_bits : int

    Returns
    -------
    numpy.ndarray
        Bits (int8).

    Examples
    --------
    The opening of SSPR's block 1 (seed 0x0080080): 8 zeros, a one, 11 zeros, a one, 12 zeros, a one.

    >>> "".join(map(str, prbs28_block(0x0080080, 35)))
    '00000000100000000000100000000000010'
    """
    v, n = int(seed), int(n_bits)
    if not 0 < v < (1 << 28):
        raise ValueError(f"a PRBS28 seed is 28 bits and not 0, not {seed!r}")
    if n < 0:
        raise ValueError("n_bits must not be negative")
    head = np.array([(v >> (27 - i)) & 1 for i in range(28)], dtype=np.int8)
    if n <= 28:
        return head[:n].copy()
    tail = lfsr_feedback_bits([(v >> i) & 1 for i in range(28)], PRBS28_TAPS, n - 28).bits
    return np.r_[head, tail].astype(np.int8)


def _differential(bits):
    """Annex 2.D.2's encoding of block 4: a zero changes the output, a one keeps it; the output before the first bit is 0."""
    return (np.cumsum(1 - np.asarray(bits, dtype=np.int64)) & 1).astype(np.int8)


def sspr(n_bits=None, *, long=False):
    """SSPR, the short stress pattern random of OIF-CEI-04.0 Annex 2.D.2: an NRZ pattern whose baseline wander and clock
    content stress a link at least as much as 10,000 years of random bits.

    Eight blocks: block 1 is :data:`SSPR_BLOCK_BITS` bits of PRBS28 from seed 0x0080080 (:func:`prbs28_block`); block 2 a one
    then 72 zeros; block 3 as many bits of PRBS28 from seed 0xFFFFFFF; block 4 block 1 without its last 3 bits, differentially
    encoded (a zero changes the output, a one keeps it, from an output of 0); blocks 5 to 8 the inverse of blocks 1 to 4.
    32,762 bits in all, half of them ones, its longest run the 72 zeros of block 2 (and their 72 ones in block 6). ``long``
    gives the annex's 32,768-bit option for test equipment: blocks 4 and 8 encode the whole of block 1.

    Parameters
    ----------
    n_bits : int, optional
        One period by default; more repeats it, fewer cuts it.
    long : bool, default False
        The 32,768-bit option.

    Returns
    -------
    numpy.ndarray
        Bits (int).

    Examples
    --------
    >>> s = sspr()
    >>> s.size, int(s.sum()), sspr(long=True).size
    (32762, 16381, 32768)
    >>> "".join(map(str, s[2 * 5437 + 73:2 * 5437 + 73 + 20]))      # block 4 opens
    '10101010010101010101'
    """
    b1 = prbs28_block(SSPR_SEEDS[0], SSPR_BLOCK_BITS)
    b2 = np.r_[1, np.zeros(SSPR_CID_BITS - 1)].astype(np.int8)
    b3 = prbs28_block(SSPR_SEEDS[1], SSPR_BLOCK_BITS)
    b4 = _differential(b1 if long else b1[:-3])
    half = np.concatenate([b1, b2, b3, b4]).astype(int)
    period = np.r_[half, 1 - half]
    return period if n_bits is None else np.resize(period, int(n_bits))
