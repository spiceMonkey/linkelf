"""What a converter test reads from samples: the SNDR, SFDR, THD and effective bits of a coherent sine, and the INL and DNL of a
converter's levels, from the levels themselves or from the histogram of a sine's codes.

Each function takes samples or codes and no model, so a simulated converter and a measured capture are read alike. The definitions are the
usual ones of converter testing: the noise and distortion are everything but the mean and the sine; INL and DNL are in LSB from the
straight line through the end points.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["SineTest", "sine_test", "LevelTest", "level_test", "sine_histogram_test"]


class SineTest(NamedTuple):
    """A coherent sine test. ``sndr_db``: the sine over everything else but the mean; ``sfdr_db``: the sine over the largest other tone;
    ``thd_db``: the harmonics taken over the sine; ``enob``: the bits of the ideal converter that gives this SNDR to a full-scale sine,
    (SNDR - 10 log10(3/2)) / (20 log10 2), the sine raised to full scale where one was given; ``amplitude``: the sine's, in the samples'
    unit; ``spur_bin``: the largest other tone's place, in cycles over the record."""

    sndr_db: float
    sfdr_db: float
    thd_db: float
    enob: float
    amplitude: float
    spur_bin: int


def sine_test(samples, cycles: int, *, harmonics: int = 10, full_scale=None) -> SineTest:
    """Read a record that holds a whole number of cycles of a sine.

    Parameters
    ----------
    samples : array_like
        n samples of the converter's output.
    cycles : int
        Cycles of the sine in the record, from 1 to below n / 2. Take one with no factor in common with n, so that no code repeats.
    harmonics : int, default 10
        The highest harmonic ``thd_db`` sums, each folded into the first Nyquist band; one that folds onto the sine or the mean is left out.
    full_scale : float, optional
        The converter's full scale F (its range is +-F). Given, ``enob`` is stated for a full-scale sine, as data sheets do: the SNDR is
        raised by F over the sine's amplitude, which holds where the errors do not grow with it.

    Returns
    -------
    SineTest

    Examples
    --------
    >>> x = np.sin(2 * np.pi * 127 * np.arange(4096) / 4096) + 0.01 * np.sin(2 * np.pi * 3 * 127 * np.arange(4096) / 4096)
    >>> t = sine_test(x, 127)
    >>> round(t.sndr_db, 6), round(t.sfdr_db, 6), round(t.thd_db, 6), t.spur_bin == 3 * 127
    (40.0, 40.0, -40.0, True)
    """
    x = np.asarray(samples, dtype=float)
    n = x.size
    if x.ndim != 1 or int(cycles) != cycles or not 0 < 2 * cycles < n:
        raise ValueError("sine_test takes one record and a whole number of cycles between 1 and half its samples")
    cycles = int(cycles)
    power = np.abs(np.fft.rfft(x) / n) ** 2 * 2.0
    power[0] = 0.0
    if n % 2 == 0:
        power[-1] /= 2.0
    sine = float(power[cycles])
    if not sine > 0:
        raise ValueError(f"the record holds no sine at {cycles} cycles")
    power[cycles] = 0.0
    folded = np.arange(2, int(harmonics) + 1) * cycles % n
    folded = np.unique(np.minimum(folded, n - folded))
    spur = int(np.argmax(power))

    def db(p):
        return float(10 * np.log10(p)) if p > 0 else float("-inf")

    sndr = -db(float(power.sum()) / sine)
    amplitude = float(np.sqrt(2 * sine))
    at_full = sndr if full_scale is None else sndr + 20 * np.log10(float(full_scale) / amplitude)
    return SineTest(sndr, -db(float(power[spur]) / sine), db(float(power[folded].sum()) / sine),
                    float((at_full - 10 * np.log10(1.5)) / (20 * np.log10(2.0))), amplitude, spur)


class LevelTest(NamedTuple):
    """A converter's level errors in LSB: ``inl_lsb``, each level's (or threshold's) distance from the straight line through the first and
    the last; ``dnl_lsb``, each step's difference from that line's, one fewer. A step of -1 is a code that never appears."""

    inl_lsb: np.ndarray
    dnl_lsb: np.ndarray


def level_test(levels) -> LevelTest:
    """The INL and DNL of a converter's output levels, or of its thresholds, in their order.

    Examples
    --------
    >>> t = level_test([0.0, 1.0, 2.5, 3.0])
    >>> t.inl_lsb.tolist(), t.dnl_lsb.tolist()
    ([0.0, 0.0, 0.5, 0.0], [0.0, 0.5, -0.5])
    """
    v = np.asarray(levels, dtype=float)
    if v.ndim != 1 or v.size < 3 or v[-1] == v[0]:
        raise ValueError("level_test takes at least three levels whose ends differ")
    inl = (v - v[0]) / ((v[-1] - v[0]) / (v.size - 1)) - np.arange(v.size)
    return LevelTest(inl, np.diff(inl))


def sine_histogram_test(codes, n_codes: int) -> LevelTest:
    """The INL and DNL of an ADC's thresholds from the histogram of its codes for a sine that reaches past both end thresholds: the
    fraction P of samples at or below code k places the threshold above it at -A cos(pi P) about the sine's mean, and A and the mean drop
    out of the end-point line.

    Parameters
    ----------
    codes : array_like of int
        The code of each sample, 0 to ``n_codes`` - 1, over whole cycles.
    n_codes : int
        Codes of the converter, 2^N.

    Returns
    -------
    LevelTest
        Of the ``n_codes`` - 1 thresholds.

    Examples
    --------
    >>> x = 1.2 * np.sin(2 * np.pi * 10007 * np.arange(2**18) / 2**18)
    >>> t = sine_histogram_test(np.clip(np.floor((x + 1) * 8), 0, 15).astype(int), 16)
    >>> t.inl_lsb.size, bool(np.abs(t.inl_lsb).max() < 0.001)
    (15, True)
    """
    c = np.asarray(codes)
    count = np.bincount(c.ravel().astype(int), minlength=int(n_codes))
    if count.size != int(n_codes) or not (count[0] and count[-1]):
        raise ValueError("the codes must run from 0 to n_codes - 1 and reach both ends: raise the sine past the end thresholds")
    return level_test(-np.cos(np.pi * np.cumsum(count)[:-1] / count.sum()))
