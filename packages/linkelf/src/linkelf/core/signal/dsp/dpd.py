"""The DPD recipe: what to fit a transmitter's tables to, and how.

The transmit DSP holds two tables (:mod:`~linkelf.core.operators.lut`): the **memoryless DPD (1D LUT)** after the FFE, one sample
in and one out, and the **DPD FFE (2D LUT)**, the Tx FFE as a table over the pattern of symbols in its span. This module says how
to fill them, beside the FFE's MMSE solve and LMS (:mod:`~linkelf.core.signal.dsp.adapt`); in a link an adapter calls it
(:class:`~linkelf.engines.adapters.DpdAdaptation`).

- **From a characterized curve**, no training (:func:`dpd_from_curve`): the memoryless DPD is the curve's inverse
  (:class:`~linkelf.core.operators.transfer_curves.CurveInverse`) after the straight line through the curve's end points, so the
  curve followed by its DPD is that line at every code, and the full scale stays where it was.
- **Indirect learning** (:func:`indirect_learning`): the inverse from the device's output back to its drive, fitted as a 1D LUT
  by least squares (:func:`lut1d_fit`) and copied in front.
- **Per-pattern averaging** (:func:`lut2d_average`): each entry of a 2D LUT the mean of what its pattern's decisions ask for;
  with the output error (:func:`lut2d_output_error_step`), each entry moves by the mean error of its pattern, or, with bandwidth after
  the table, by the mean error of every decision its drive reaches, weighted by the response (:func:`drive_response`): a
  Gauss-Newton step with the Jacobian's diagonal, which reaches the least-squares table.
- **LMS** (:func:`lut1d_lms_step`, :func:`lut2d_lms_step`): a step of each entry along the error it sees, for a table that tracks a
  slow drift (bias, temperature).

A record's decisions trail the drive by the link's delay; :func:`record_delay` finds it from the record.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.lut import Lut1d
from linkelf.core.operators.transfer_curves import CurveInverse

__all__ = ["dpd_from_curve", "lut1d_fit", "ends_line", "IndirectLearning", "indirect_learning", "lut2d_average", "lut2d_output_error_step",
           "lut1d_lms_step", "lut2d_lms_step", "drive_response", "record_delay", "DPD_RULES"]

#: the rules of a DPD adapter (:class:`~linkelf.engines.adapters.DpdAdaptation`)
DPD_RULES = ("indirect", "output_error", "lms")

#: the weight of the second difference that keeps a least-squares 1D LUT smooth where no data falls, relative to its data
_SMOOTHING = 1e-9


def dpd_from_curve(curve, lo: float, hi: float, n_codes: int) -> Lut1d:
    """A memoryless DPD (1D LUT) filled from a characterized curve's inverse: no training.

    The entry at code x is ``f^-1(f(lo) + (f(hi) - f(lo)) (x - lo) / (hi - lo))``: the curve after it is the straight line through
    its own end points, so ``f(dpd(x))`` is linear in x at every code, to the inverse's precision, and the DPD's range is the
    curve's input range (the DAC's full scale stays).

    Parameters
    ----------
    curve : callable
        ``f(x)``, strictly monotone on ``[lo, hi]``: the device's curve from the DAC's output (the drive).
    lo, hi : float
        The codes' range, the drive's.
    n_codes : int
        The table's entries.

    Returns
    -------
    Lut1d

    Examples
    --------
    >>> mzm = lambda v: 0.5 * (1 + np.sin(np.pi * v))
    >>> d = dpd_from_curve(mzm, -0.4, 0.4, 65)
    >>> line = mzm(-0.4) + (mzm(0.4) - mzm(-0.4)) * (d.codes + 0.4) / 0.8
    >>> bool(np.max(np.abs(mzm(d.values) - line)) < 1e-15)
    True
    """
    lo, hi = float(lo), float(hi)
    f_lo, f_hi = float(curve(lo)), float(curve(hi))
    g = CurveInverse(curve, lo, hi)
    codes = np.linspace(lo, hi, int(n_codes))
    values = g(f_lo + (f_hi - f_lo) * (codes - lo) / (hi - lo))
    values[0], values[-1] = lo, hi
    return Lut1d(lo, hi, values)


def lut1d_fit(x, y, lo: float, hi: float, n_codes: int, *, smoothing: float = _SMOOTHING) -> Lut1d:
    """The 1D LUT, linear between its codes, that maps ``x`` to ``y`` with the least squared error.

    Parameters
    ----------
    x, y : array_like
        Pairs of input and output.
    lo, hi : float
        The codes' range.
    n_codes : int
    smoothing : float, default 1e-9
        The weight of the entries' second difference, relative to the data's: it fills codes no data reaches by a straight line
        from their neighbours and changes the others by a negligible amount.

    Returns
    -------
    Lut1d

    Examples
    --------
    >>> x = np.linspace(-1.0, 1.0, 101)
    >>> t = lut1d_fit(x, 2 * x + 0.5, -1.0, 1.0, 5)
    >>> np.round(t.values, 9).tolist()
    [-1.5, -0.5, 0.5, 1.5, 2.5]
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if x.size != y.size:
        raise ValueError("a 1D LUT is fitted to pairs: x and y of one length")
    t = Lut1d.identity(lo, hi, n_codes)
    n = t.values.size
    i, u = t.weights(x)
    ata = np.zeros((n, n))
    aty = np.zeros(n)
    np.add.at(ata, (i, i), (1 - u) ** 2)
    np.add.at(ata, (i + 1, i + 1), u ** 2)
    np.add.at(ata, (i, i + 1), (1 - u) * u)
    np.add.at(ata, (i + 1, i), (1 - u) * u)
    np.add.at(aty, i, (1 - u) * y)
    np.add.at(aty, i + 1, u * y)
    d2 = np.diff(np.eye(n), 2, axis=0)
    lam = float(smoothing) * max(float(np.trace(ata)) / n, 1.0)
    return t.with_values(np.linalg.solve(ata + lam * d2.T @ d2, aty))


def ends_line(x, y) -> tuple[float, float]:
    """The straight line through the mean outputs ``y`` at the largest and the smallest input ``x``: ``(gain, offset)``.

    What a memoryless DPD aims its device at by default: the drive at its extremes stays where it was.

    Examples
    --------
    >>> ends_line([-1.0, 0.0, 1.0, 1.0], [-0.8, 0.1, 0.7, 0.9])
    (0.8, 0.0)
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    lo_x, hi_x = float(x.min()), float(x.max())
    if hi_x == lo_x:
        raise ValueError("the input takes one value: no line through its ends")
    y_lo, y_hi = float(np.mean(y[x == lo_x])), float(np.mean(y[x == hi_x]))
    a = (y_hi - y_lo) / (hi_x - lo_x)
    return a, y_lo - a * lo_x


class IndirectLearning(NamedTuple):
    """What :func:`indirect_learning` fitted: the DPD and the straight line it aims the device at."""

    dpd: Lut1d
    gain: float
    offset: float


def indirect_learning(dpd_input, drive, output, lo: float, hi: float, n_codes: int, *, gain=None, offset=None) -> IndirectLearning:
    """Indirect learning of a memoryless DPD: the inverse from the device's output back to its drive, fitted and copied in front.

    The device maps the drive u to the output y. Aimed at the line ``y = gain x + offset`` of the DPD's input x, the post-inverse
    g maps ``(y - offset) / gain`` back to u, and copied in front as the DPD, ``f(g(x)) = gain x + offset``: a least-squares 1D
    LUT (:func:`lut1d_fit`). The default line goes through the outputs at the DPD's two extreme inputs, so the DPD keeps the drive at
    its extremes where it was (the DAC's full scale), and a step from its own result changes nothing: a line through the middle of
    the curve would ask a compressing device for more drive at its ends than it has.

    Parameters
    ----------
    dpd_input : array_like
        x, what the DPD took (the FFE's output).
    drive : array_like
        u, what it gave the device (its output, the DAC's input).
    output : array_like
        y, the device's output, aligned with them.
    lo, hi : float
        The codes' range.
    n_codes : int
    gain, offset : float, optional
        The line. Default: through the mean outputs at the largest and the smallest x (:func:`ends_line`).

    Returns
    -------
    IndirectLearning

    Examples
    --------
    >>> f = lambda u: np.tanh(u)
    >>> x = np.linspace(-0.8, 0.8, 4001)
    >>> r = indirect_learning(x, x, f(x), -0.8, 0.8, 33, gain=float(np.tanh(0.8) / 0.8), offset=0.0)
    >>> before, after = np.max(np.abs(f(x) - r.gain * x)), np.max(np.abs(f(r.dpd(x)) - r.gain * x))
    >>> round(float(before), 3), bool(after < 4e-4)                  # 33 codes: the straight pieces leave O(step^2)
    (0.048, True)
    """
    x = np.asarray(dpd_input, dtype=float).ravel()
    u = np.asarray(drive, dtype=float).ravel()
    y = np.asarray(output, dtype=float).ravel()
    if not x.size == u.size == y.size:
        raise ValueError("the DPD's input, its drive and the output are aligned, one each")
    if gain is None or offset is None:
        a, b = ends_line(x, y)
        gain = a if gain is None else float(gain)
        offset = b if offset is None else float(offset)
    if gain == 0:
        raise ValueError("the line's gain is not 0")
    return IndirectLearning(lut1d_fit((y - offset) / gain, u, lo, hi, n_codes), float(gain), float(offset))


def lut2d_average(index, target, size: int, *, initial=None) -> tuple[np.ndarray, np.ndarray]:
    """Per-pattern averaging: each entry the mean target of its pattern's occurrences.

    Parameters
    ----------
    index : array_like of int
        Each occurrence's entry (:func:`~linkelf.core.operators.lut.lut2d_window_index`).
    target : array_like
        What each occurrence asks of its entry.
    size : int
        The table's entries.
    initial : array_like, optional
        The entries no occurrence reaches keep these; default NaN.

    Returns
    -------
    tuple of numpy.ndarray
        ``(entries, counts)``.

    Examples
    --------
    >>> e, n = lut2d_average([0, 2, 2], [1.0, 3.0, 5.0], 4, initial=np.zeros(4))
    >>> e.tolist(), n.tolist()
    ([1.0, 0.0, 4.0, 0.0], [1, 0, 2, 0])
    """
    idx = np.asarray(index, dtype=np.int64).ravel()
    t = np.asarray(target, dtype=float).ravel()
    if idx.size != t.size:
        raise ValueError("an entry per target")
    counts = np.bincount(idx, minlength=int(size))
    sums = np.bincount(idx, weights=t, minlength=int(size))
    out = np.full(int(size), np.nan) if initial is None else np.array(initial, dtype=float).ravel().copy()
    seen = counts > 0
    out[seen] = sums[seen] / counts[seen]
    return out, counts


def _reached(index, error, size, response, first_lag):
    """Per entry: the error of every decision its drive reaches, weighted by the response, summed, and the weight it had."""
    idx = np.asarray(index, dtype=np.int64).ravel()
    e = np.asarray(error, dtype=float).ravel()
    h = np.atleast_1d(np.asarray(response, dtype=float))
    g, w = np.zeros(int(size)), np.zeros(int(size))
    n = idx.size
    for i, c in enumerate(h):
        lag = int(first_lag) + i                                   # decision n reads the drive of decision n - lag
        lo, hi = max(0, lag), min(n, n + lag)
        if hi <= lo:
            continue
        src = idx[lo - lag: hi - lag]
        g += c * np.bincount(src, weights=e[lo:hi], minlength=int(size))
        w += c * c * np.bincount(src, minlength=int(size))
    return g, w


def lut2d_output_error_step(values, index, error, *, mu: float = 1.0, gain: float = 1.0, response=None, first_lag: int = 0) -> np.ndarray:
    """The output error, averaged per pattern: each entry moves by ``mu`` times its pattern's mean error over the gain.

    Parameters
    ----------
    values : array_like
        The table's entries, flat.
    index : array_like of int
        Each decision's entry: the pattern of the drive the decision follows most.
    error : array_like
        Each decision's error, the target minus the output, in the output's unit.
    mu : float, default 1
        The step; 1 is a Newton step when the output follows its own entry with ``gain`` and nothing else.
    gain : float, default 1
        The output's change per unit of an entry.
    response : array_like, optional
        With bandwidth after the table: the output's change per unit of the drive of the decision ``first_lag``, ``first_lag + 1``,
        ... before (:func:`drive_response`). Each entry then moves by the errors of every decision its drive reaches, each times the
        response there, over the sum of the squared responses: the Gauss-Newton step with the Jacobian's diagonal. ``gain`` is not used.
    first_lag : int, default 0
        The lag of ``response[0]``; negative for the decisions before the one a drive follows most.

    Returns
    -------
    numpy.ndarray
        The new entries; one no decision reached stays.

    Examples
    --------
    >>> np.round(lut2d_output_error_step([0.0, 1.0], [0, 0, 1], [0.2, 0.4, -0.1], gain=2.0), 12).tolist()
    [0.15, 0.95]
    >>> np.round(lut2d_output_error_step([0.0, 1.0], [0, 0, 1], [0.2, 0.4, -0.1], response=[2.0]), 12).tolist()   # the same
    [0.15, 0.95]
    """
    v = np.array(values, dtype=float).ravel()
    if response is None:
        mean, counts = lut2d_average(index, error, v.size, initial=np.zeros(v.size))
        return v + float(mu) * mean / float(gain)
    g, w = _reached(index, error, v.size, response, first_lag)
    seen = w > 0
    v[seen] += float(mu) * g[seen] / w[seen]
    return v


def lut1d_lms_step(lut: Lut1d, x, error, mu: float, *, gain: float = 1.0) -> Lut1d:
    """One LMS step of a 1D LUT on the output error: each entry moves along the error at the inputs it interpolates, by its weight.

    Parameters
    ----------
    lut : Lut1d
    x : array_like
        The table's inputs.
    error : array_like
        The error of each, target minus output, in the output's unit.
    mu : float
        The step, per input.
    gain : float, default 1
        The output's change per unit of the table's output.

    Returns
    -------
    Lut1d

    Examples
    --------
    >>> t = lut1d_lms_step(Lut1d.identity(0.0, 1.0, 2), [0.25], [1.0], 0.5)
    >>> t.values.tolist()
    [0.375, 1.125]
    """
    i, u = lut.weights(x)
    e = np.asarray(error, dtype=float).ravel()
    g = np.zeros(lut.values.size)
    np.add.at(g, i, (1 - u) * e)
    np.add.at(g, i + 1, u * e)
    return lut.with_values(lut.values + float(mu) * g / float(gain))


def lut2d_lms_step(values, index, error, mu: float, *, gain: float = 1.0, response=None, first_lag: int = 0) -> np.ndarray:
    """One LMS step of a 2D LUT: each entry moves by ``mu`` times the error of each of its occurrences, over the gain; with
    ``response`` (as :func:`lut2d_output_error_step`), by the errors of every decision its drive reaches, times the response there,
    over the sum of its squares.

    Examples
    --------
    >>> np.round(lut2d_lms_step([0.0, 0.0], [1, 1], [0.5, 0.25], 0.1), 12).tolist()
    [0.0, 0.075]
    """
    v = np.array(values, dtype=float).ravel()
    idx = np.asarray(index, dtype=np.int64).ravel()
    if response is None:
        return v + float(mu) * np.bincount(idx, weights=np.asarray(error, dtype=float).ravel(), minlength=v.size) / float(gain)
    h = np.atleast_1d(np.asarray(response, dtype=float))
    g, _ = _reached(idx, error, v.size, h, first_lag)
    return v + float(mu) * g / float(h @ h)


def drive_response(drive, output, first_lag: int, n_lags: int) -> np.ndarray:
    """The output's change per unit of the drive of each lag: the least-squares linear response, ``output[n]`` against ``drive[n -
    lag]`` for ``lag`` from ``first_lag`` on, with an offset.

    Parameters
    ----------
    drive, output : array_like
        Aligned: ``output[n]`` follows ``drive[n]`` most.
    first_lag, n_lags : int

    Returns
    -------
    numpy.ndarray
        The response at the lags ``first_lag`` .. ``first_lag + n_lags - 1``.

    Examples
    --------
    >>> u = np.random.default_rng(2).normal(size=400)
    >>> y = 0.8 * u + 0.2 * np.r_[0.0, u[:-1]] - 0.1 * np.r_[u[1:], 0.0] + 3.0
    >>> np.round(drive_response(u, y, -1, 3), 9).tolist()
    [-0.1, 0.8, 0.2]
    """
    u = np.asarray(drive, dtype=float).ravel()
    y = np.asarray(output, dtype=float).ravel()
    lags = int(first_lag) + np.arange(int(n_lags))
    lo, hi = max(0, int(lags.max())), min(u.size, u.size + int(lags.min()))
    a = np.stack([u[lo - lag: hi - lag] for lag in lags] + [np.ones(hi - lo)], axis=1)
    coef, *_ = np.linalg.lstsq(a, y[lo:hi], rcond=None)
    return coef[:-1]


def record_delay(reference, observed, max_lag: int, *, min_lag: int = 0) -> int:
    """The delay of ``observed`` behind ``reference``, in samples: the lag in ``min_lag`` .. ``max_lag`` with the largest magnitude of
    their correlation (each made zero-mean). A negative lag: ``observed`` leads, as a sampler whose phase already holds the link's
    latency does.

    Examples
    --------
    >>> r = np.random.default_rng(1).normal(size=200)
    >>> record_delay(r, np.r_[np.zeros(3), -2 * r][:200], 10), record_delay(r, r[2:], 10, min_lag=-10)
    (3, -2)
    """
    a = np.asarray(reference, dtype=float).ravel()
    b = np.asarray(observed, dtype=float).ravel()
    a, b = a - a.mean(), b - b.mean()
    best, lag = -1.0, 0
    for d in range(int(min_lag), int(max_lag) + 1):
        lo = max(0, -d)                                              # reference index i pairs with observed i + d
        n = min(a.size, b.size - d) - lo
        if n <= 1:
            continue
        c = abs(float(a[lo: lo + n] @ b[lo + d: lo + d + n])) / n
        if c > best:
            best, lag = c, d
    return lag
