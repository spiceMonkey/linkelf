"""A transmitter's output voltage: its peak-to-peak value by the two definitions the electrical PAM4 clauses cite.

**IEEE Std 802.3-2022 93.8.1.3**, which IEEE Std 802.3ck-2022 Tables 162-11 and 163-5 cite (with PRBS13Q in place of PRBS9, their
footnote b): the differential output voltage is the difference of the two conductors' voltages and the common-mode voltage their mean;
the peak-to-peak differential output voltage has a maximum with the transmitter enabled, whatever its equalizer setting, and another
with it disabled. The subclause states no probability, so the value is the waveform's own: the largest sample less the smallest over
the record measured (:func:`peak_to_peak`).

**P802.3dj D3.3 176D.8.2**, which P802.3dj D3.3 Tables 178-6 and 179-7 cite (an unapproved draft): it takes 93.8.1.3's definitions
and defines each peak-to-peak value at a probability P, from the distribution of the output voltage sampled at an effective rate of
at least two samples per UI, synchronously or not: V_max is the value the output exceeds with probability P/2, V_min the value it
falls below with probability P/2, and the peak-to-peak value V_max - V_min; P is 1e-7 for the differential output.

A record of N samples cannot prove a value at a probability below about 1/N, so the distribution is derived
(:func:`output_distribution`): the transmitter as its linear fit pulse p(k) (85.8.3.3.5) driven by independent, equally likely symbols
(the statistics of PRBS31Q and of scrambled data), at each of the M sampling phases of a UI, plus a Gaussian noise of each phase's RMS
(:func:`noise_by_phase`: the capture's deviation from its repetitions' mean at that phase, 120D.3.1.6's sigma_n read at every sample
of the UI, and the fit's misfit, its sigma_e less the noise the mean keeps), each phase's distribution built as the statistical engine
builds its interference and noise distributions (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`,
:func:`~linkelf.core.operators.distributions.pdf_gaussian`), and the M phases weighted equally: the voltage over time, which a
sampler at every phase and an asynchronous sampler both estimate (LinkElf's reading of "synchronous or asynchronous").
:func:`peak_to_peak_at_probability` reads V_max and V_min from it. A record's own values at a probability
(:func:`record_peak_to_peak_at_probability`) are reported beside it: they agree with the distribution where the record holds enough
samples beyond them, and where it does not, its extremes prove only a fail. A jitter's voltage at the transitions enters the noise of
its phases in every UI, also where the symbols do not change: the distribution is then a little wider than the record's (conservative).
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import BinnedPdf, pdf_convolve, pdf_gaussian, pdf_peak_distortion

__all__ = ["DEFAULT_RECORD_TAIL", "NOISE_SPAN_SIGMAS", "PeakToPeak", "RecordPeakToPeak", "ProbabilityPeakToPeak", "PhaseNoise",
           "peak_to_peak", "record_peak_to_peak_at_probability", "noise_by_phase", "output_distribution", "peak_to_peak_at_probability"]

#: the samples a record must hold beyond each of its values at a probability for those values to be read from it (fewer: its
#: extremes stand for them, and prove only a fail)
DEFAULT_RECORD_TAIL = 10
#: the Gaussian noise's half span, in its RMS: its tail beyond is below 1e-15, far below the probabilities read
NOISE_SPAN_SIGMAS = 8.0


class PeakToPeak(NamedTuple):
    """A record's peak-to-peak value (:func:`peak_to_peak`): ``vmax_v``, ``vmin_v``, ``pp_v`` = their difference, ``samples``."""

    vmax_v: float
    vmin_v: float
    pp_v: float
    samples: int


class RecordPeakToPeak(NamedTuple):
    """A record's values at a probability (:func:`record_peak_to_peak_at_probability`).

    ``probability`` P; ``vmax_v`` and ``vmin_v``, the values a share P/2 of the samples exceeds and falls below; ``pp_v``;
    ``samples`` N; ``beyond``, the samples N P/2 each end holds; ``reached``, whether that is at least the tail asked for (else the
    values are the record's extremes, which prove only a fail); ``extremes``, the record's :class:`PeakToPeak`."""

    probability: float
    vmax_v: float
    vmin_v: float
    pp_v: float
    samples: int
    beyond: float
    reached: bool
    extremes: PeakToPeak


class ProbabilityPeakToPeak(NamedTuple):
    """A distribution's values at a probability (:func:`peak_to_peak_at_probability`): ``probability`` P, ``vmax_v`` (exceeded with
    probability at most P/2), ``vmin_v`` (fallen below with probability at most P/2), ``pp_v`` and ``bin_v``, the grid's resolution."""

    probability: float
    vmax_v: float
    vmin_v: float
    pp_v: float
    bin_v: float


def _record(waveform) -> np.ndarray:
    y = np.asarray(waveform, dtype=float).ravel()
    if y.size == 0 or not np.all(np.isfinite(y)):
        raise ValueError("a record is one or more finite samples")
    return y


def _probability(probability) -> float:
    p = float(probability)
    if not 0.0 < p < 1.0:
        raise ValueError(f"a probability is between 0 and 1, not {probability!r}")
    return p


def peak_to_peak(waveform) -> PeakToPeak:
    """A record's peak-to-peak value: its largest sample less its smallest (IEEE Std 802.3-2022 93.8.1.3, which states no
    probability).

    Examples
    --------
    >>> peak_to_peak([0.1, -0.3, 0.45, 0.2])
    PeakToPeak(vmax_v=0.45, vmin_v=-0.3, pp_v=0.75, samples=4)
    """
    y = _record(waveform)
    hi, lo = float(y.max()), float(y.min())
    return PeakToPeak(hi, lo, hi - lo, int(y.size))


def record_peak_to_peak_at_probability(waveform, probability, *, min_tail=DEFAULT_RECORD_TAIL) -> RecordPeakToPeak:
    """A record's values at a probability, by the definition of P802.3dj D3.3 176D.8.2 applied to its samples.

    V_max is the smallest sample that at most a share P/2 of the samples exceeds, V_min the largest that at most a share P/2 falls
    below. They are read from the record only when it holds at least ``min_tail`` samples beyond each (N P / 2 >= ``min_tail``);
    otherwise :attr:`RecordPeakToPeak.reached` is False and they are the record's extremes: a record that short shows a value at
    P only by exceeding a limit.

    Parameters
    ----------
    waveform : array_like
        The samples, at least two per UI (176D.8.2).
    probability : float
        P.
    min_tail : float, default :data:`DEFAULT_RECORD_TAIL`

    Examples
    --------
    >>> y = np.arange(1000.0)                       # 0 to 999
    >>> r = record_peak_to_peak_at_probability(y, 0.02, min_tail=10)
    >>> r.vmax_v, r.vmin_v, r.reached, r.beyond
    (989.0, 10.0, True, 10.0)
    >>> s = record_peak_to_peak_at_probability(y, 1e-7)
    >>> s.vmax_v, s.vmin_v, s.reached, s.pp_v == s.extremes.pp_v
    (999.0, 0.0, False, True)
    """
    y = np.sort(_record(waveform))
    p = _probability(probability)
    n = y.size
    beyond = n * p / 2.0
    k = int(math.floor(beyond + 1e-12))                # at most k samples may lie beyond each value
    hi, lo = float(y[n - 1 - min(k, n - 1)]), float(y[min(k, n - 1)])
    ext = PeakToPeak(float(y[-1]), float(y[0]), float(y[-1] - y[0]), int(n))
    reached = bool(beyond >= float(min_tail))
    if not reached:
        hi, lo = ext.vmax_v, ext.vmin_v
    return RecordPeakToPeak(p, hi, lo, hi - lo, int(n), float(beyond), reached, ext)


class PhaseNoise(NamedTuple):
    """The noise and the fit's misfit at each phase of a UI (:func:`noise_by_phase`): ``noise_v`` (the RMS deviation of the
    repetitions from their mean), ``misfit_v`` (the RMS of the linear fit's error on that mean, less the noise the mean keeps;
    0 without a fit's error), ``sigma_v`` (their root sum of squares, what :func:`output_distribution` adds), ``repetitions``."""

    noise_v: np.ndarray
    misfit_v: np.ndarray
    sigma_v: np.ndarray
    repetitions: int


def noise_by_phase(waveform, samples_per_ui, period, *, fit_error=None) -> PhaseNoise:
    """The noise at each of the M phases of a UI, from a capture of whole repetitions of a pattern.

    At each phase i, the noise's RMS is the deviation of the repetitions from their mean over every UI, the unbiased estimate
    (K repetitions: the sum of squares over K - 1). It is what 120D.3.1.6 reads at one low-slope point per level (sigma_n), read at
    every sample of the UI, since a filtered noise is weaker where the response mixes two UIs. Given the linear fit's error on the
    repetitions' mean (``fit_error``, M N values read column-wise: :class:`~linkelf.core.analysis.tx_characterization.PeriodicLinearFit`'s
    ``error`` of a fit to the mean), its RMS at each phase less the noise that mean keeps (the noise's variance over K) is the fit's
    misfit, the part of the output the linear model does not give (120D.3.1.6's sigma_e without its noise); it enters as a noise too.

    Raises
    ------
    ValueError
        A capture that is not whole repetitions, or of fewer than two; a fit's error not one value per sample of a period.

    Examples
    --------
    >>> rng = np.random.default_rng(3)
    >>> base = np.tile([0.0, 1.0], 50)                                  # 50 UI of 2 samples
    >>> y = np.tile(base, 400) + rng.normal(0, [0.01, 0.02], (400 * 50, 2)).ravel()
    >>> n = noise_by_phase(y, 2, 50)
    >>> n.noise_v.round(3).tolist(), n.repetitions
    ([0.01, 0.02], 400)
    """
    y = _record(waveform)
    m, period = int(samples_per_ui), int(period)
    if m < 1 or period < 1 or y.size % (m * period):
        raise ValueError(f"the capture is whole repetitions of {period} UI of {m} samples, not {y.size} samples")
    k = y.size // (m * period)
    if k < 2:
        raise ValueError("the noise is the deviation across repetitions: the capture needs at least two")
    reps = y.reshape(k, period, m)
    dev = reps - reps.mean(axis=0)
    noise = np.sqrt((dev ** 2).sum(axis=(0, 1)) / ((k - 1) * period))
    misfit = np.zeros(m)
    if fit_error is not None:
        e = np.asarray(fit_error, dtype=float).ravel()
        if e.size != period * m or not np.all(np.isfinite(e)):
            raise ValueError(f"the fit's error is one finite value per sample of a period ({period * m}), not {e.size}")
        misfit = np.sqrt(np.maximum((e.reshape(period, m) ** 2).mean(axis=0) - noise ** 2 / k, 0.0))
    return PhaseNoise(noise, misfit, np.hypot(noise, misfit), int(k))


def output_distribution(pulse, samples_per_ui, amplitudes, *, sigma_v=0.0, offset_v=None, bin_v) -> BinnedPdf:
    """The distribution of a transmitter's output voltage over time: its pulse driven by independent, equally likely symbols, at each
    of the M phases of a UI, a Gaussian noise added, and the phases weighted equally (the module's notes).

    At phase i (0 to M - 1) the output is c(i) + sum_j a_j p(j M + i), the a_j independent and each one of ``amplitudes`` with equal
    probability: its distribution is :func:`~linkelf.core.operators.distributions.pdf_peak_distortion` of the cursors p(j M + i)
    with those levels, shifted by the offset c(i) to the grid's nearest bin and convolved with the Gaussian of RMS ``sigma_v``
    (truncated at :data:`NOISE_SPAN_SIGMAS`). The result is their mean on one grid.

    Parameters
    ----------
    pulse : array_like
        p(k), k = 0 to M N_p - 1: N_p UI of M samples (the linear fit pulse of 85.8.3.3.5,
        :class:`~linkelf.core.analysis.tx_characterization.PeriodicLinearFit`'s ``pulse``).
    samples_per_ui : int
        M, at least 2 (176D.8.2: at least two samples per UI).
    amplitudes : array_like
        The symbols' levels, per unit of the pulse (for PAM4 by the linear fit, -1, -ES, ES, 1).
    sigma_v : float or array_like, default 0
        The noise's RMS (V): one value, or one per phase (:func:`noise_by_phase`).
    offset_v : array_like, optional
        c(i), one per phase (the fit's offset); default none.
    bin_v : float
        The grid's bin (V).

    Returns
    -------
    BinnedPdf

    Raises
    ------
    ValueError
        M below 2 or not dividing the pulse; fewer than two amplitudes; a negative or non-finite RMS; an offset not one per phase; a
        bin that is not positive.

    Examples
    --------
    Two samples per UI, two UI of pulse, PAM4's levels: at phase 0 the cursors are 0 and 0.3, at phase 1 0.5 and 0.1, so the output's
    extremes are +-0.6 V, each with probability 1/16 at phase 1, 1/32 over the UI:

    >>> d = output_distribution([0.0, 0.5, 0.3, 0.1], 2, [-1, -1 / 3, 1 / 3, 1], bin_v=0.01)
    >>> round(float(d.x_v[0]), 9), round(float(d.x_v[-1]), 9), round(float(d.y[-1]), 9), round(float(d.y.sum()), 12)
    (-0.6, 0.6, 0.03125, 1.0)
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    if m != samples_per_ui or m < 2:
        raise ValueError(f"M is a whole number of samples per UI, at least 2 (176D.8.2), not {samples_per_ui!r}")
    if p.size == 0 or p.size % m or not np.all(np.isfinite(p)):
        raise ValueError(f"the pulse is whole UI of {m} finite samples, not {p.size}")
    a = np.asarray(amplitudes, dtype=float).ravel()
    if a.size < 2 or not np.all(np.isfinite(a)):
        raise ValueError("give at least two finite amplitudes")
    s = np.broadcast_to(np.asarray(sigma_v, dtype=float), (m,)) if np.ndim(sigma_v) == 0 else np.asarray(sigma_v, dtype=float).ravel()
    if s.size != m or not np.all(np.isfinite(s)) or np.any(s < 0):
        raise ValueError(f"the noise's RMS is finite and at least 0, one value or one per phase ({m}), not {sigma_v!r}")
    b = float(bin_v)
    if not (math.isfinite(b) and b > 0):
        raise ValueError(f"the bin is a positive voltage, not {bin_v!r}")
    c = np.zeros(m) if offset_v is None else np.asarray(offset_v, dtype=float).ravel()
    if c.size != m or not np.all(np.isfinite(c)):
        raise ValueError(f"the offset is one finite value per phase ({m}), not {c.size}")
    cursors = p.reshape(-1, m)                          # row j: UI j of the pulse; column i: phase i
    parts = []
    for i in range(m):
        d = pdf_convolve(pdf_peak_distortion(cursors[:, i], a.size, b, levels=a), pdf_gaussian(float(s[i]), NOISE_SPAN_SIGMAS, b))
        parts.append((int(d.min_bin) + int(np.round(c[i] / b)), d.y))
    lo = min(k for k, _ in parts)
    hi = max(k + y.size for k, y in parts)
    out = np.zeros(hi - lo)
    for k, y in parts:
        out[k - lo: k - lo + y.size] += y
    return BinnedPdf(lo, out / m, b)


def peak_to_peak_at_probability(pdf: BinnedPdf, probability) -> ProbabilityPeakToPeak:
    """V_max, V_min and the peak-to-peak value of a distribution at a probability (P802.3dj D3.3 176D.8.2).

    On the grid: V_max is the lowest bin the voltage exceeds with probability at most P/2, V_min the highest it falls below with
    probability at most P/2 (each is within half a bin of the exact value, :attr:`ProbabilityPeakToPeak.bin_v`).

    Examples
    --------
    >>> from linkelf.core.operators.distributions import BinnedPdf
    >>> d = BinnedPdf(-2, np.array([0.1, 0.2, 0.4, 0.2, 0.1]), 0.5)      # -1 V to 1 V
    >>> peak_to_peak_at_probability(d, 0.2)[1:4], peak_to_peak_at_probability(d, 0.1)[1:4]
    ((0.5, -0.5, 1.0), (1.0, -1.0, 2.0))
    """
    p = _probability(probability)
    y = np.asarray(pdf.y, dtype=float)
    if y.size == 0 or not np.all(np.isfinite(y)) or np.any(y < 0):
        raise ValueError("a distribution of finite, non-negative probabilities")
    total = float(y.sum())
    above = (total - np.cumsum(y)) / total             # P(V > x_k)
    below = (np.cumsum(y) - y) / total                 # P(V < x_k)
    tol = 1e-12 * max(1.0, p)
    i_hi = int(np.argmax(above <= p / 2 + tol))
    i_lo = int(np.flatnonzero(below <= p / 2 + tol)[-1])
    x = pdf.x_v
    return ProbabilityPeakToPeak(p, float(x[i_hi]), float(x[i_lo]), float(x[i_hi] - x[i_lo]), float(pdf.bin_v))
