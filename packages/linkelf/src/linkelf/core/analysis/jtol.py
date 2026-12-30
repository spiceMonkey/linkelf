"""Jitter tolerance (JTOL): the largest sinusoidal jitter a receiver tolerates at each frequency.

A procedure on top of any time-domain run: at each jitter frequency, a bisection on the SJ amplitude
finds the largest amplitude whose error rate stays at or below a target. Each amplitude is a trial of
one or more independent batches (runs); after each batch a Clopper-Pearson interval
(:func:`linkelf.core.analysis.measure.binomial_interval`) decides "pass" (its upper bound at or below the
target) or "fail" (its lower bound above it), else another batch runs, up to a maximum (then the point
estimate decides and the trial is marked undecided). The interval takes the errors as independent; where
they cluster (a DFE's or a sequence detector's bursts) a run that also returns its count's dispersion
(``(errors, n, dispersion)``, :func:`linkelf.core.analysis.measure.error_clustering`) is judged by
:func:`linkelf.core.analysis.measure.clustered_interval`, which is wider. A verdict from fewer than about 20
error events, or from none (an error-free pass, the usual one in a tolerance search), is in effect binomial either way and
not conservative where errors propagate: with the true rate at the target and bursts of 2 errors on average, an error-free
run of the length a pass needs occurs 10 times as often as the level says, with bursts of 3.3, 25 times (:func:`~linkelf.core.analysis.measure.clustered_interval`'s notes). The interval's level is split over the possible
looks (Bonferroni), so a decided verdict is wrong with probability at most 1 - ``confidence`` on
each side, however many batches it took.

- :func:`ser_verdict`, :func:`ser_trial`: the statistical stopping rule;
- :func:`jtol_point`: bracketing then geometric bisection at one frequency;
- :func:`jtol_sweep`: the curve over frequencies, against a mask
  (:class:`linkelf.profiles.jtol.JtolMask`, profile data) when one is given; against a requirement stated as test
  cases (:class:`linkelf.profiles.jtol.JtolCases`, the 802.3 electrical clauses) at exactly its cases, judged there
  only, passing only when every case was swept;
- :func:`jtol_linear`: the tolerance a linear loop predicts from its error transfer, margin / abs(1 - H).

The run is the caller's: ``run(f_hz, amplitude, batch) -> ErrorCount`` (for example a closed-loop
:class:`~linkelf.engines.timedomain.TimeDomainEngine` run with ``PeriodicJitter`` at the transmitter
and the seed taken from ``batch``, the same seeds for every amplitude: common random numbers make
the error rate monotonic in the amplitude). Amplitudes are in whatever unit the run and the mask use
(the masks in :mod:`linkelf.profiles.jtol` are peak to peak, UI).

New for the time-domain loops (plan: jitter, CDR, JTOL).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.analysis.measure import MIN_VERDICT_EVENTS, clustered_interval

__all__ = ["SerTrial", "ser_verdict", "ser_trial", "JtolPoint", "jtol_point", "JtolCurve", "jtol_sweep",
           "jtol_linear"]


class SerTrial(NamedTuple):
    """One amplitude's trial: errors and trials counted, the verdict ("pass" or "fail"), whether the
    stopping rule decided it (else the point estimate did), the final interval and the batches run."""

    amplitude: float
    errors: int
    n: int
    verdict: str
    decided: bool
    low: float
    high: float
    batches: int


def ser_verdict(errors, n, target, alpha, *, dispersion=1.0):
    """The stopping rule at one look: "pass", "fail" or None (undecided).

    Parameters
    ----------
    errors, n : int
        Errors and trials so far.
    target : float
        The error rate tolerated.
    alpha : float
        One-sided error probability of this look: the Clopper-Pearson interval at confidence
        1 - 2 alpha.
    dispersion : float, default 1
        The count's dispersion (:func:`~linkelf.core.analysis.measure.error_clustering`): above 1, where errors
        come in bursts, the interval is :func:`~linkelf.core.analysis.measure.clustered_interval`'s, wider by about its square
        root, so fewer counts are decided. 1: independent errors, the Clopper-Pearson interval as it is. A count of few error
        events, or none, measures little or no dispersion: its verdict is binomial and not conservative where errors
        propagate (the module notes).

    Returns
    -------
    str or None
        "pass" when the interval's upper bound is at or below ``target``, "fail" when its lower
        bound is above it.

    Examples
    --------
    >>> ser_verdict(0, 100000, 1e-4, 0.025), ser_verdict(40, 100000, 1e-4, 0.025), ser_verdict(8, 100000, 1e-4, 0.025)
    ('pass', 'fail', None)
    >>> ser_verdict(20, 100000, 1e-4, 0.025), ser_verdict(20, 100000, 1e-4, 0.025, dispersion=3.0)     # bursts of three prove less
    ('fail', None)
    """
    if n <= 0:
        return None
    lo, hi = clustered_interval(int(errors), int(n), float(dispersion), confidence=1 - 2 * float(alpha))
    if hi <= target:
        return "pass"
    if lo > target:
        return "fail"
    return None


def _counts(c):
    """A run's count as ``(errors, n, dispersion, events)``: an ``ErrorCount``, ``(errors, n)``, ``(errors, n, dispersion)`` or all
    four; the events are the errors where they are not given."""
    if hasattr(c, "symbol_errors"):
        c = (c.symbol_errors, c.n_symbols)
    e, n = int(c[0]), int(c[1])
    return e, n, max(float(c[2]), 1.0) if len(c) > 2 else 1.0, int(c[3]) if len(c) > 3 else e


def ser_trial(run, amplitude, *, target, max_batches=8, confidence=0.95, floor=None):
    """Run batches at one amplitude until the stopping rule decides, or ``max_batches`` have run.

    Parameters
    ----------
    run : callable
        ``run(amplitude, batch) -> ErrorCount`` (symbol errors are counted; give ``(errors, n)`` for
        bits or another rate). ``(errors, n, dispersion)``: a count with its dispersion, pooled over the
        batches by their errors and given to :func:`ser_verdict`; without one the errors are taken as independent.
        ``(errors, n, dispersion, events)``: with its error events, which ``floor`` needs.
    amplitude : float
    target : float
    max_batches : int, default 8
    confidence : float, default 0.95
        Each look uses one-sided alpha = (1 - confidence) / max_batches.
    floor : float or callable, optional
        The link's dispersion, or a function of nothing giving it, taken where it is above the count's and the batches so far hold
        fewer than :data:`~linkelf.core.analysis.measure.MIN_VERDICT_EVENTS` error events.

    Returns
    -------
    SerTrial

    Examples
    --------
    >>> t = ser_trial(lambda a, b: (0, 50000), 0.1, target=1e-3)
    >>> t.verdict, t.decided, t.batches
    ('pass', True, 1)
    """
    alpha = (1 - float(confidence)) / int(max_batches)
    e = n = events = 0
    spread = 0.0                                              # sum of each batch's dispersion times its errors
    lo, hi = 0.0, 1.0
    for b in range(int(max_batches)):
        de, dn, dd, dk = _counts(run(amplitude, b))
        e, n, spread, events = e + de, n + dn, spread + dd * de, events + dk
        d = spread / e if e else 1.0
        if floor is not None and events < MIN_VERDICT_EVENTS:
            d = max(d, float(floor() if callable(floor) else floor))
        lo, hi = clustered_interval(e, n, d, confidence=1 - 2 * alpha) if n else (0.0, 1.0)
        v = ser_verdict(e, n, target, alpha, dispersion=d)
        if v is not None:
            return SerTrial(float(amplitude), e, n, v, True, lo, hi, b + 1)
    return SerTrial(float(amplitude), e, n, "pass" if n and e / n <= target else "fail", False, lo, hi,
                    int(max_batches))


class JtolPoint(NamedTuple):
    """The tolerance at one frequency: ``tolerance`` the largest amplitude that passed, ``fail`` the
    smallest that failed above it (NaN if none), ``capped`` when ``max_amplitude`` passed, ``floored``
    when ``min_amplitude`` failed (tolerance 0), and every trial. ``jitter_mode``: how the run injected
    the jitter, when it says so (``run.jitter_mode``, as :func:`~linkelf.engines.timedomain.jtol.sj_runner`
    does), else None."""

    f_hz: float
    tolerance: float
    fail: float
    capped: bool
    floored: bool
    trials: tuple
    jitter_mode: str | None = None


def jtol_point(run, f_hz, *, target, start, min_amplitude, max_amplitude, rtol=0.05, grow=2.0, max_batches=8,
               confidence=0.95):
    """The largest sinusoidal-jitter amplitude at ``f_hz`` whose error rate stays at or below ``target``.

    Parameters
    ----------
    run : callable
        ``run(f_hz, amplitude, batch) -> ErrorCount``; a ``jitter_mode`` attribute, if it has one, is
        copied into the result.
    f_hz : float
    target : float
        Error rate tolerated (SER, or what ``run`` counts).
    start : float
        First amplitude tried (e.g. the mask's, or the previous frequency's tolerance).
    min_amplitude, max_amplitude : float
        The search range: a pass at ``max_amplitude`` stops with ``capped``, a fail at
        ``min_amplitude`` with ``floored``.
    rtol : float, default 0.05
        Bisection stops when fail / tolerance <= 1 + rtol (geometric midpoints).
    grow : float, default 2
        Bracketing step from ``start``.
    max_batches, confidence
        The stopping rule (:func:`ser_trial`).

    Returns
    -------
    JtolPoint

    Examples
    --------
    A receiver that fails above 0.3 (deterministic errors):

    >>> run = lambda f, a, b: (0 if a <= 0.3 else 1000, 10000)
    >>> p = jtol_point(run, 1e6, target=1e-3, start=0.1, min_amplitude=0.01, max_amplitude=10.0, rtol=0.01)
    >>> round(p.tolerance, 3), p.fail > 0.3, p.capped
    (0.299, True, False)
    """
    def trial(a):
        return ser_trial(lambda amp, b: run(f_hz, amp, b), a, target=target, max_batches=max_batches, floor=getattr(run, "floor", None),
                         confidence=confidence)

    injected = getattr(run, "jitter_mode", None)
    trials = []
    a = float(np.clip(start, min_amplitude, max_amplitude))
    t = trial(a)
    trials.append(t)
    lo = hi = None
    if t.verdict == "pass":
        lo = a
        while hi is None:
            if lo >= max_amplitude:
                return JtolPoint(float(f_hz), lo, float("nan"), True, False, tuple(trials), injected)
            a = min(lo * grow, max_amplitude)
            t = trial(a)
            trials.append(t)
            if t.verdict == "pass":
                lo = a
            else:
                hi = a
    else:
        hi = a
        while lo is None:
            if hi <= min_amplitude:
                return JtolPoint(float(f_hz), 0.0, hi, False, True, tuple(trials), injected)
            a = max(hi / grow, min_amplitude)
            t = trial(a)
            trials.append(t)
            if t.verdict == "pass":
                lo = a
            else:
                hi = a
    while hi / lo > 1 + rtol:
        a = float(np.sqrt(lo * hi))
        t = trial(a)
        trials.append(t)
        if t.verdict == "pass":
            lo = a
        else:
            hi = a
    return JtolPoint(float(f_hz), lo, hi, False, False, tuple(trials), injected)


class JtolCurve(NamedTuple):
    """The tolerance over frequency, and against the mask when one was given: ``mask`` its amplitude at
    each frequency (NaN where the mask states no requirement, as below the first corner of IEEE 802.3's
    Table 121-12, or between the cases of Table 162-17), ``margin_db`` = 20 log10(tolerance / mask), ``passes``
    whether every point the mask covers is at or above it (a capped point counts as at least its cap; None when
    it covers none). Against a mask of cases (one with ``sweep_hz``) a pass also needs every case swept: when
    the swept cases pass and one was left out, ``passes`` is None. ``jitter_mode``: as :class:`JtolPoint`."""

    f_hz: np.ndarray
    tolerance: np.ndarray
    points: tuple
    mask: np.ndarray | None
    margin_db: np.ndarray | None
    passes: bool | None
    jitter_mode: str | None = None


def jtol_sweep(run, f_hz=None, *, target, min_amplitude, max_amplitude, mask=None, start=None, **kw):
    """The jitter-tolerance curve: :func:`jtol_point` at each frequency.

    Parameters
    ----------
    run : callable
        ``run(f_hz, amplitude, batch) -> ErrorCount``, as :func:`jtol_point`.
    f_hz : array_like, optional
        Jitter frequencies. None: those a mask of cases names (its ``sweep_hz``, as
        :class:`linkelf.profiles.jtol.JtolCases` gives the cases of IEEE Std 802.3ck-2022 Table 162-17), exactly.
    target, min_amplitude, max_amplitude
        As :func:`jtol_point`.
    mask : object with ``amplitude_ui(f_hz)``, optional
        E.g. :class:`linkelf.profiles.jtol.JtolMask` (same amplitude unit as ``run``). One with ``specified(f_hz)``
        judges only the frequencies where it states a requirement; one with ``sweep_hz`` (a requirement stated at
        those frequencies only) passes only when the sweep holds each of them.
    start : float, optional
        First amplitude at the first frequency (default: the mask's there, else, or where the mask states none, the
        geometric mean of the range); later frequencies start from the previous tolerance.
    **kw
        ``rtol``, ``grow``, ``max_batches``, ``confidence`` (:func:`jtol_point`).

    Returns
    -------
    JtolCurve

    Raises
    ------
    ValueError
        No frequencies, and no mask that names its own.

    Examples
    --------
    >>> run = lambda f, a, b: (0 if a <= 1e6 / f else 100, 10000)        # tolerance 1 UI at 1 MHz, 1/f
    >>> c = jtol_sweep(run, [1e6, 1e7], target=1e-3, min_amplitude=0.01, max_amplitude=5.0, rtol=0.01)
    >>> bool(np.all(c.tolerance <= [1.0, 0.1])), bool(np.all(c.tolerance > [0.99, 0.099]))
    (True, True)
    """
    need = None if mask is None else getattr(mask, "sweep_hz", None)
    if f_hz is None:
        if need is None:
            raise ValueError("f_hz: a sweep needs its frequencies; only a mask of cases (one with sweep_hz) names its own")
        f_hz = need
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    pts = []
    a0 = start
    for fi in f:
        if a0 is None:
            a0 = float(mask.amplitude_ui(fi)) if mask is not None else float(np.sqrt(min_amplitude * max_amplitude))
            if not np.isfinite(a0):                      # a mask of cases states nothing at this frequency
                a0 = float(np.sqrt(min_amplitude * max_amplitude))
        p = jtol_point(run, fi, target=target, start=a0, min_amplitude=min_amplitude, max_amplitude=max_amplitude,
                       **kw)
        pts.append(p)
        a0 = p.tolerance if p.tolerance > 0 else min_amplitude
    tol = np.array([p.tolerance for p in pts])
    if mask is None:
        return JtolCurve(f, tol, tuple(pts), None, None, None, getattr(run, "jitter_mode", None))
    m = np.asarray(mask.amplitude_ui(f), dtype=float)
    spec = np.asarray(mask.specified(f), dtype=bool) if hasattr(mask, "specified") else np.ones(f.shape, dtype=bool)
    left_out = need is not None and not bool(np.all(np.isin(np.asarray(need, dtype=float), f)))
    if not spec.all():                                   # the mask states nothing at some frequencies: judge the others
        m = np.where(spec, m, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            margin = 20 * np.log10(tol / m)
        passes = bool(np.all(tol[spec] >= m[spec])) if spec.any() else None
        if passes and left_out:                          # every case swept passes, but not every case was swept
            passes = None
        return JtolCurve(f, tol, tuple(pts), m, margin, passes, getattr(run, "jitter_mode", None))
    with np.errstate(divide="ignore"):
        margin = 20 * np.log10(tol / m)
    if left_out and bool(np.all(tol >= m)):              # every case swept passes, but not every case was swept
        return JtolCurve(f, tol, tuple(pts), m, margin, None, getattr(run, "jitter_mode", None))
    return JtolCurve(f, tol, tuple(pts), m, margin, bool(np.all(tol >= m)), getattr(run, "jitter_mode", None))


def jtol_linear(transfer, margin):
    """Tolerance a linear loop predicts: the residual jitter A abs(1 - H(f)) at the sampling instants may
    reach the margin, so A = margin / abs(1 - H(f)).

    Parameters
    ----------
    transfer : array_like
        Jitter transfer H(f) of the loop (:func:`linkelf.core.signal.dsp.cdr.jitter_transfer`).
    margin : float
        The tolerated residual amplitude (same unit as the result), e.g. the tolerance measured
        far above the loop bandwidth times abs(1 - H) there.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> jtol_linear([0.0, 0.5, 0.9], 0.2).round(6).tolist()
    [0.2, 0.4, 2.0]
    """
    return float(margin) / np.abs(1 - np.asarray(transfer))
