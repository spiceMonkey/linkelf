"""The optical designs' figures as the time domain counts them: private, shared by the three designs' builders.

A link with a curve runs in the time-domain engine, so a design's bit error ratio is a count of errors with its 99 % interval, and
every figure built on it is built from counts:

- :func:`counted`: a time-domain run's count against a target, its interval widened by the count's own dispersion where the errors
  come in bursts (:func:`~linkelf.core.analysis.measure.clustered_interval`), with the statement a reader is given
  (:func:`statement`): with no errors, "0 errors in N bits, BER below x at 99 %", x the one-sided bound the verdict takes, never a
  ratio below what the count can show;
- :func:`slicer_margin`: the COM-style margin (the slicer's) from the run's own samples, each level's distance to its threshold over the
  distance its samples reach towards it at a probability of 1e-4 (each level's histogram of the slicer's input, given the symbol
  sent, read as :func:`~linkelf.core.analysis.patterns.level_side_margins` reads a PDF);
- :func:`power_search`: the received power's change at which the counted bit error ratio is a countable target (the pluggables'
  2.4e-4), each trial counted to at least :data:`MIN_ERRORS` errors at the target, a secant on the Q factor against the received power
  on a linear scale, stopped where the target lies inside the trial's 99 % interval, with an approximate interval;
- :func:`q_line`: a target too deep to count (the optical NRZ link's 1e-12) reached by a straight line of the Q factor against the
  received power on a linear scale through counted points, an extrapolation, labelled so wherever it is shown, with the interval
  its points' counts give it (the line's own model is not in it: :func:`q_line`'s notes);
- :func:`stressed_loss`: the extra optical loss at which a link's count reads a set ratio, the point at which a design's receiver
  search ranks its candidates by their counts (each meant to hold at least :data:`MIN_ERRORS` errors);
- :func:`counted_search`: a receiver search by counts, every candidate counted at one stressed point on the same symbols and noise,
  the point moved until the best holds :data:`MIN_ERRORS` errors, a target its result records it met or missed (:func:`choice`);
- :func:`choice`: what a counted search's pick says: the best's errors, whether they fall short of :data:`MIN_ERRORS`, and the
  settings whose counts lie within the count's own spread of the best's (the plateau the pick is drawn from);
- :func:`extrapolated`: the received power at a target too deep to count, from three counted points (:data:`STRESS_POINTS`) and
  :func:`q_line`, which :func:`reread` reads again at another target.
"""

from __future__ import annotations

import math
import time
from typing import Callable, NamedTuple

import numpy as np
from scipy.special import ndtr, ndtri

__all__: list[str] = []

#: the errors a point meant to be counted holds at least
MIN_ERRORS = 100
#: the confidence of every interval and verdict here: two-sided for a count with errors; a count with none states the one-sided
#: bound its verdict takes (:func:`counted`)
CONFIDENCE = 0.99
#: the two-sided normal quantile of :data:`CONFIDENCE` (2.576): an interval's half-width over its standard deviation
Z = float(ndtri(0.5 + CONFIDENCE / 2))
#: the probability at which the COM-style margin (the slicer's) reads each level's tail
MARGIN_PROBABILITY = 1e-4
#: the received power's search: at most this many trials after the first
POWER_TRIALS = 10
#: a target below this ratio is not counted: it is reached by extrapolation from counted points (:func:`extrapolated`)
COUNT_FLOOR = 1e-6
#: the counted points of an extrapolation, each the received power at which the count reads that ratio
STRESS_POINTS = (1e-3, 3e-4, 1e-4)


class Count(NamedTuple):
    """A count of errors against a target: ``errors`` in ``n`` (bits, or symbols where ``unit`` says so), ``ber`` their ratio,
    ``interval`` its two-sided 99 % interval (with no error, ``(0, the one-sided 99 % bound)``, the verdict's), ``dispersion`` the
    count's, ``verdict`` against the target
    (:func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict`), ``seconds`` the run's, ``unit``."""

    errors: int
    n: int
    ber: float
    interval: tuple
    dispersion: float
    verdict: object
    seconds: float
    unit: str = "bits"

    @property
    def text(self) -> str:
        return statement(self.errors, self.n, self.interval, self.unit)


def statement(errors: int, n: int, interval, unit: str = "bits") -> str:
    """A count as a reader is given it: with no errors the bound, never a ratio below what the count can show. A :class:`Count`
    with no error holds the one-sided 99 % bound, about 4.6 / n (:func:`counted`): 2.3e-6 for two million bits.

    Examples
    --------
    >>> statement(0, 2_000_000, (0.0, 2.3e-6))
    '0 errors in 2,000,000 bits, BER below 2.3e-06 at 99 %'
    >>> statement(150, 1_000_000, (1.2e-4, 1.8e-4))
    '150 errors in 1,000,000 bits, BER 0.00015 (99 %: 0.00012 to 0.00018)'
    """
    lo, hi = (float(x) for x in interval)
    what = "BER" if unit == "bits" else "SER"
    if int(errors) == 0:
        return f"0 errors in {int(n):,} {unit}, {what} below {hi:.2g} at 99 %"
    return f"{int(errors)} errors in {int(n):,} {unit}, {what} {int(errors) / int(n):.2g} (99 %: {lo:.2g} to {hi:.2g})"


def counted(r, target: float, *, bits: bool = True, floor=None) -> Count:
    """A time-domain run's count (``r.values["errors"]``) against ``target``: its bits (``bits``) or its symbols, the 99 % interval
    widened by the count's own dispersion, and the verdict.

    A count with errors takes the two-sided 99 % interval; a count with none takes ``(0, the one-sided 99 % upper bound)``, the bound
    its verdict is judged by (:func:`~linkelf.core.analysis.interference_tolerance.error_ratio_verdict`, about 4.6 / n), so that the
    statement "BER below x at 99 %" and the verdict read one number. ``floor``: the link's dispersion for a count of few error events
    (:func:`~linkelf.core.analysis.measure.verdict_dispersion`), given where the count is a verdict's; a search's
    counts, which rank settings, go without."""
    from linkelf.core.analysis.interference_tolerance import error_ratio_verdict
    from linkelf.core.analysis.measure import clustered_interval, verdict_dispersion

    e = r.values["errors"]
    errors, n = (int(e.bit_errors), int(e.n_bits)) if bits else (int(e.symbol_errors), int(e.n_symbols))
    spread = verdict_dispersion(r.values, floor)
    verdict = error_ratio_verdict(errors, n, target, confidence=CONFIDENCE, dispersion=spread)
    lo, hi = clustered_interval(errors, n, spread, CONFIDENCE) if errors else (0.0, float(verdict.bounds[1]))
    return Count(errors, n, errors / n if n else math.nan, (float(lo), float(hi)), float(spread), verdict,
                 float(r.values.get("seconds", math.nan)), "bits" if bits else "symbols")


def _q(ber: float) -> float:
    """The Q factor of a bit error ratio, -ndtri(ber); inf at 0, 0 at 1/2 and above."""
    return math.inf if ber <= 0 else float(-ndtri(min(float(ber), 0.5)))


def symbols_for(ber: float, bits_per_symbol: int, errors: int = MIN_ERRORS, slack: float = 1.5) -> int:
    """The symbols a run counts to hold about ``errors`` x ``slack`` errors at ``ber``.

    Examples
    --------
    >>> symbols_for(2.4e-4, 2)
    312500
    """
    return int(math.ceil(errors * slack / float(ber) / int(bits_per_symbol)))


# ------------------------------------------------------------------ the COM-style margin (the slicer's) from the run's own samples

def slicer_samples(r, settle_ui: int) -> tuple[np.ndarray, np.ndarray]:
    """The slicer's input after ``settle_ui`` and the symbol sent at each (the run's ``delay_ui`` aligns them: decision k + delay is
    that of symbol k), from a run that recorded its last block (``record=("dfe",)``)."""
    x0, x = r.values["outputs"]["dfe"]
    sent = np.asarray(r.values["symbols"])
    delay = int(r.values["delay_ui"])
    x = np.asarray(x, dtype=float)
    k = int(x0) + np.arange(x.size)                       # the slicer's UIs, the decisions' indices
    s = k - delay                                         # the symbol sent at each
    keep = (k >= int(settle_ui)) & (s >= 0) & (s < sent.size)
    return x[keep], sent[s[keep]].astype(int)


def slicer_margin(x: np.ndarray, sent: np.ndarray, levels_v, thresholds_v=None, probability: float = MARGIN_PROBABILITY) -> dict:
    """The COM-style margin of a counted run, the slicer's: each level's distance from its mean to its
    threshold over the distance its samples reach towards that threshold with ``probability``, the worst side, in dB.

    Each level's distribution is the histogram of the slicer's input given the symbol sent (``x``, ``sent``: :func:`slicer_samples`),
    read as :func:`~linkelf.core.analysis.patterns.level_side_margins` reads a level's PDF, between the bins' centres; the thresholds
    are the slicer's (``thresholds_v``) or the midpoints of its ``levels_v``. The tail at 1e-4 is read from the samples beyond it, so
    a run of N symbols of L levels reads it from about N / L x 1e-4 samples a side (``tail_samples``): 25 on a run of a million PAM4
    symbols, which puts the figure within some tenths of a dB.

    Symbol j is the one whose level is ``levels_v[j]``, in whatever order the slicer holds its levels; the levels are read lowest
    first against the thresholds, lowest first (``centers_v`` and ``samples_per_level`` lowest first).

    Examples
    --------
    Two levels at -1 and 1 V with Gaussian noise of 0.2 V and the threshold at 0: 20 log10(1 / (0.2 Q^-1(1e-4))), 6.47 dB.

    >>> rng = np.random.default_rng(1)
    >>> sent = rng.integers(0, 2, 2_000_000)
    >>> x = np.where(sent == 1, 1.0, -1.0) + 0.2 * rng.standard_normal(sent.size)
    >>> m = slicer_margin(x, sent, [-1.0, 1.0])
    >>> bool(abs(m["margin_db"] - 20 * np.log10(1 / (0.2 * 3.719))) < 0.1)
    True

    The slicer's levels held highest first (symbol 0 the level at 1 V, its samples mirrored) read the same margin, to the histogram's
    bins.

    >>> bool(abs(slicer_margin(-x, sent, [1.0, -1.0])["margin_db"] - m["margin_db"]) < 0.05)
    True
    """
    from linkelf.core.analysis.patterns import level_side_margins
    from linkelf.core.operators.distributions import BinnedPdf

    held = np.asarray(levels_v, dtype=float).ravel()
    order = np.argsort(held, kind="stable")              # the symbols, lowest level first
    levels = held[order]
    n = levels.size
    t = (0.5 * (levels[1:] + levels[:-1]) if thresholds_v is None or len(np.ravel(thresholds_v)) == 0
         else np.sort(np.asarray(thresholds_v, dtype=float).ravel()))
    x, sent = np.asarray(x, dtype=float), np.asarray(sent, dtype=int)
    span = float(np.max(x) - np.min(x)) if x.size else 1.0
    step = span / 4000.0 if span > 0 else 1e-6
    pdfs, centers, counts = [], [], []
    for j in order:
        xj = x[sent == j]
        counts.append(int(xj.size))
        if xj.size == 0:
            return {"margin_db": math.nan, "probability": probability, "samples_per_level": tuple(counts), "tail_samples": 0}
        lo = int(np.floor(np.min(xj) / step))
        idx = np.floor(xj / step).astype(np.int64) - lo
        y = np.bincount(idx, minlength=int(idx.max()) + 1).astype(float)
        pdfs.append(BinnedPdf(lo, y / y.sum(), step))
        centers.append(float(np.mean(xj)))
    m = level_side_margins(pdfs, centers, t, probability)
    return {"margin_db": float(m.worst_db), "sides_db": np.asarray(m.margin_db, dtype=float), "probability": float(probability),
            "centers_v": tuple(centers), "thresholds_v": tuple(float(v) for v in t), "samples_per_level": tuple(counts),
            "tail_samples": int(min(counts) * probability)}


# ------------------------------------------------------------------ the received power at a counted target, and past the count

def _x_at(u0: float, q0: float, u1: float, q1: float, q_t: float) -> float | None:
    """The received power's change, dB, where the line of Q against the linear power through two points meets ``q_t``."""
    if not (math.isfinite(q0) and math.isfinite(q1)) or q1 == q0:
        return None
    u = u1 + (q_t - q1) * (u1 - u0) / (q1 - q0)
    return float(10 * np.log10(u)) if u > 0 else None


def power_search(count_at: Callable[[float], Count], target: float, *, start_db: float, step_db: float = 1.0,
                 trials: int = POWER_TRIALS, bracket: bool = False) -> dict:
    """The received power's change x, dB (optical: 10 log10 of the power's ratio), at which a link's counted bit error ratio is
    ``target``; ``count_at(x)`` counts the link with its received power moved by x, its run long enough for :data:`MIN_ERRORS`
    errors at the target (:func:`symbols_for`).

    From ``start_db``: a count; while no two counts have errors on either side of the target, a step of ``step_db`` towards it (less
    power where the count is below the target); then a secant on the Q factor, -ndtri(BER), against the received power on a linear
    scale, 10^(x / 10), through the two counts nearest the target. It stops at the first count whose 99 % interval holds the target,
    and the change is read on the line through it and its neighbour at the target's Q, the nearest count at another power (where
    there is none, the first count holding the target or the other counted again at its power, one more half a step below it
    gives the line). At most ``trials`` counts after the first, and that one more.

    **The interval** (``x_interval_db``) is approximate (:func:`_reading`). Each side combines, in quadrature, the
    trial's own count (where the line meets the Q of its 99 % interval's ends) and its neighbour's (where the line through each end
    of the neighbour's interval and the trial meets the target's Q). An end of the neighbour's interval that lies within one
    standard deviation of the trial's own count of the trial's ratio (in Q, the trial's 99 % half-width on that side over 2.576), or
    past that ratio, leaves the line's slope open: the two counts cannot tell it there, the line through that end and the trial is
    near flat or turned, and its crossing of the target's Q runs out without bound; that end adds nothing. Beyond that standard
    deviation the end puts the crossing within about 2.6 times the two counts' spacing (in linear power) of the trial. Then neither
    side runs past the next trial beyond the change on that side whose count does not hold the target: on the side of less power the
    nearest count whose 99 % interval lies wholly above the target, on the side of more power the nearest wholly below it (the ratio
    falls as the power rises, so the change lies between them); the interval always holds the change.

    On a link whose Q is proportional to its received power, counted with Poisson errors from a start 0.5 dB (one standard
    deviation) about the answer, it held the true change in 97.45 % of 2,000 repeats against the nominal 99 % (96.0 % from the
    trial's count alone); from a start 1 dB about it in 97.4 % of 5,000, and on counts whose errors come in bursts (a dispersion of
    3 or 6) in 96.8 to 96.9 % of 5,000 each.

    **Bracketed** (``bracket=True``): the change read between counts on both sides of the target, never beyond them.
    After the search above, while no count at more power than the change has its 99 % interval wholly below the target, or none at
    less power wholly above it, one more count on the side that lacks one, half a step past the change or past the farthest count
    already on that side (at most ``trials`` more); and the change read on the line through the trial and its neighbour across the
    target (:func:`_reading`'s ``across``: the nearest count whose ratio lies on the other side of the target from the trial's), so
    the line meets the target's Q between them. The interval then stops at the two bracketing counts. ``bracketed`` says whether
    both sides were found. False, the default: as above, to the bit.

    Returns ``{"x_db", "x_interval_db", "trials": ((x, errors, n, ber, (lo, hi)), ...), "converged", "seconds"}``, and with
    ``bracket`` also ``"bracketed"``.

    Examples
    --------
    A link whose Q is proportional to its received power, counted exactly (no spread): the target 3 dB down from a Q twice the
    target's.

    >>> q_t = float(-ndtri(2.4e-4))
    >>> def at(x):
    ...     ber = float(ndtr(-2 * q_t * 10 ** (x / 10)))
    ...     n = 10_000_000
    ...     k = int(round(ber * n))
    ...     return Count(k, n, k / n, (k / n * 0.8, k / n * 1.2), 1.0, None, 0.0)
    >>> s = power_search(at, 2.4e-4, start_db=-2.0)
    >>> s["converged"], bool(abs(s["x_db"] - 10 * np.log10(0.5)) < 0.05)
    (True, True)
    """
    q_t = _q(target)
    rows: list = []
    seconds = 0.0

    def trial(x):
        nonlocal seconds
        c = count_at(float(x))
        seconds += float(c.seconds) if math.isfinite(c.seconds) else 0.0
        rows.append((float(x), int(c.errors), int(c.n), float(c.ber), tuple(float(v) for v in c.interval)))
        return rows[-1]

    def inside(row):
        return row[1] > 0 and row[4][0] <= target <= row[4][1]

    def nearest_pair():
        with_errors = [r for r in rows if r[1] > 0 and r[3] < 0.5]
        below = sorted((r for r in with_errors if r[3] <= target), key=lambda r: abs(_q(r[3]) - q_t))
        above = sorted((r for r in with_errors if r[3] > target), key=lambda r: abs(_q(r[3]) - q_t))
        if below and above:
            return below[0], above[0]
        if len(with_errors) >= 2:
            pair = sorted(with_errors, key=lambda r: abs(_q(r[3]) - q_t))[:2]
            return pair[0], pair[1]
        return None

    row = trial(start_db)
    for _ in range(int(trials)):
        if inside(row):
            break
        pair = nearest_pair()
        x_next = None
        if pair is not None:
            a, b = pair
            x_next = _x_at(10 ** (a[0] / 10), _q(a[3]), 10 ** (b[0] / 10), _q(b[3]), q_t)
            if x_next is not None:
                lo_x, hi_x = min(r[0] for r in rows) - 3 * step_db, max(r[0] for r in rows) + 3 * step_db
                x_next = float(np.clip(x_next, lo_x, hi_x))
        if x_next is None or any(abs(x_next - r[0]) < 1e-3 for r in rows):
            below_target = row[1] == 0 or row[3] <= target              # room: less power next
            x_next = row[0] - step_db if below_target else row[0] + step_db
        row = trial(x_next)
    if not any(inside(r) for r in rows):
        return {"x_db": math.nan, "x_interval_db": (math.nan, math.nan), "trials": tuple(rows), "converged": False,
                "seconds": seconds}
    _, last, near = _trial_and_neighbour(rows, target)
    if near is None:                                 # no other count for the line: one more, half a step less power
        trial(last[0] - 0.5 * step_db)
    if not bracket:
        x, interval = _reading(rows, target)
        return {"x_db": x, "x_interval_db": interval, "trials": tuple(rows), "converged": True, "seconds": seconds}
    for _ in range(int(trials)):                     # counts on both sides of the target about the change
        x, _ = _reading(rows, target, across=True)
        lacks = _unbracketed(rows, target, x)
        if not lacks:
            break
        side = lacks[0]
        past = [r[0] for r in rows if side * (r[0] - x) > 0]
        trial((max(past) if side > 0 else min(past)) + side * 0.5 * step_db if past else x + side * 0.5 * step_db)
    x, interval = _reading(rows, target, across=True)
    return {"x_db": x, "x_interval_db": interval, "trials": tuple(rows), "converged": True, "seconds": seconds,
            "bracketed": not _unbracketed(rows, target, x)}


def _unbracketed(rows, target: float, x: float) -> tuple:
    """The sides of the change ``x`` with no count whose 99 % interval lies wholly beyond the target there: +1, more
    power, where none lies wholly below it; -1, less power, where none with errors lies wholly above it."""
    lacks = []
    if not any(r[0] > x and r[4][1] < target for r in rows):
        lacks.append(1)
    if not any(r[0] < x and r[1] > 0 and r[4][0] > target for r in rows):
        lacks.append(-1)
    return tuple(lacks)


def _trial_and_neighbour(rows, target: float, across: bool = False):
    """A power search's trial and its neighbour from its trials ``rows`` ``((x, errors, n, ber, (lo, hi)), ...)``, as ``(index,
    trial, neighbour)``: the trial the first count whose 99 % interval holds ``target`` (the search stops there, and the one more it
    may count follows it); its neighbour the nearest count at another power with errors and a ratio below 1/2 (a count again at the
    same power gives no line), or None. ``across``: the nearest such count whose ratio lies on the other side of the
    target from the trial's, where there is one, so that the line meets the target between them. Raises ValueError where no count
    holds the target."""
    i = next((k for k, r in enumerate(rows) if r[1] > 0 and r[4][0] <= target <= r[4][1]), None)
    if i is None:
        raise ValueError("no count of the search holds the target: there is no change to read")
    last = rows[i]
    others = [r for k, r in enumerate(rows) if k != i and r[1] > 0 and r[3] < 0.5 and abs(r[0] - last[0]) > 1e-9]
    if across:
        over = last[3] > target
        other_side = [r for r in others if (r[3] > target) != over]
        others = other_side or others
    return i, last, (min(others, key=lambda r: abs(r[0] - last[0])) if others else None)


def _reading(rows, target: float, across: bool = False) -> tuple[float, tuple[float, float]]:
    """A power search's change at ``target`` and its approximate 99 % interval, read from its trials ``rows`` ``((x, errors, n,
    ber, (lo, hi)), ...)`` (:func:`power_search`'s rule, its docstring): the line of Q against the linear power
    through the trial and its neighbour (:func:`_trial_and_neighbour`), the trial's own count and the neighbour's combined in
    quadrature on each side, a neighbour's end within one standard deviation of the trial's ratio (or past it) left out, and each
    side stopped at the next trial beyond the change whose count lies wholly on that side of the target. With no neighbour, the
    trial's power and no width. Raises ValueError where no count holds the target. A replay of recorded trials reads them so too.
    ``across``: the neighbour across the target (:func:`_trial_and_neighbour`; a bracketed search's).

    Examples
    --------
    A count with a near-flat end: the trial (x -3.37 dB) and its neighbour (x -3.0 dB, its interval's upper end 2.22e-4
    just under the trial's 2.24e-4) leave the line through that end near flat, so a line through them alone would read the
    power margin's interval 3.08 to 9.98 dB; the end lies within a standard deviation of the trial's ratio and adds nothing, and
    the count
    at -4.0 dB (7.8e-4, wholly above the target) would stop that side in any case.

    >>> rows = ((-3.0, 65, 624993, 65 / 624993, (3.874455688887048e-05, 0.00022223471602383238)),
    ...         (-4.0, 485, 624993, 485 / 624993, (0.0006245631022177534, 0.0009518544785006517)),
    ...         (-3.372292331130793, 140, 624993, 140 / 624993, (0.0001235334455231357, 0.00037133826171652706)))
    >>> x, (lo, hi) = _reading(rows, 2.4e-4)
    >>> round(-x, 3), round(-hi, 3), round(-lo, 3)
    (3.408, 3.079, 3.648)
    """
    q_t = _q(target)
    _, last, near = _trial_and_neighbour(rows, target, across)
    x, lo_x, hi_x = last[0], last[0], last[0]
    if near is not None:
        u0, q0, u1, q1 = 10 ** (near[0] / 10), _q(near[3]), 10 ** (last[0] / 10), _q(last[3])
        at_t = _x_at(u0, q0, u1, q1, q_t)
        ends = [e for e in (_x_at(u0, q0, u1, q1, _q(b)) for b in last[4]) if e is not None]
        if at_t is None:
            if len(ends) == 2:
                lo_x, hi_x = min(ends), max(ends)
        else:
            # the trial's own count: where the line meets the Q of its interval's ends; the neighbour's: where the line through
            # each end of the neighbour's interval and the trial meets the target's Q, an end within one standard deviation of the
            # trial's ratio (or past it) left out; the two combined in quadrature, each side
            x = at_t
            own = [e - x for e in ends]
            side = 1.0 if q0 > q1 else -1.0                                   # the neighbour's side of the trial, in Q
            half = (_q(last[4][0]) - q1) if side > 0 else (q1 - _q(last[4][1]))   # the trial's 99 % half-width on that side
            edge = q1 + side * half / Z                                       # one standard deviation of the trial's count
            tells = [_q(b) for b in near[4] if side * (_q(b) - edge) > 0]
            other = [e - x for e in (_x_at(u0, qb, u1, q1, q_t) for qb in tells) if e is not None]
            lo_x = x - math.hypot(min(min(own, default=0.0), 0.0), min(min(other, default=0.0), 0.0))
            hi_x = x + math.hypot(max(max(own, default=0.0), 0.0), max(max(other, default=0.0), 0.0))
    # no side runs past the next trial beyond the change whose count lies wholly on that side of the target
    lo_x = max([lo_x] + [r[0] for r in rows if r[0] < x and r[4][0] > target])
    hi_x = min([hi_x] + [r[0] for r in rows if r[0] > x and r[4][1] < target])
    return float(x), (float(lo_x), float(hi_x))


#: the longest count a verdict at a limit is lengthened to, bits: four times the time domain's usual 2,000,000
VERDICT_CAP_BITS = 8_000_000


def limit_verdict(count_n: Callable[[int], Count], target: float, *, start_n: int, cap_n: int = VERDICT_CAP_BITS) -> dict:
    """A requirement "the error ratio at the limit is ``target`` or below", read from counts at the limit:
    ``count_n(n)`` counts n bits there; a count of ``start_n``, then each time a new count twice as long (the last at most ``cap_n``)
    while its 99 % interval (:func:`counted`'s, the count's own dispersion in it) holds the target. ``"met"`` where the interval
    lies wholly below the target, ``"not met"`` where it lies wholly above, ``"inconclusive at this length"`` where it still holds
    the target at ``cap_n``.

    Returns ``{"verdict", "errors", "n", "ber", "interval", "dispersion", "statement", "counts": ((n, errors, ber, (lo, hi),
    dispersion), ...), "cap_n", "target", "rule"}``, the figures the last count's.

    Examples
    --------
    >>> def at(n):
    ...     k = int(round(2.4e-4 * n))
    ...     return Count(k, n, k / n, (k / n * 0.9, k / n * 1.1), 1.0, None, 0.0)
    >>> v = limit_verdict(at, 2.4e-4, start_n=2_000_000)
    >>> v["verdict"], [c[0] for c in v["counts"]]
    ('inconclusive at this length', [2000000, 4000000, 8000000])
    >>> limit_verdict(lambda n: Count(0, n, 0.0, (0.0, 4.6 / n), 1.0, None, 0.0), 2.4e-4, start_n=2_000_000)["verdict"]
    'met'
    """
    n = int(start_n)
    if n <= 0 or int(cap_n) < n:
        raise ValueError(f"a verdict's counts run from start_n {start_n!r} to cap_n {cap_n!r}: both positive, the cap not below the start")
    rows = []
    while True:
        c = count_n(n)
        lo, hi = (float(v) for v in c.interval)
        rows.append((int(c.n), int(c.errors), float(c.ber), (lo, hi), float(c.dispersion)))
        verdict = "not met" if c.errors and lo > target else ("met" if hi < target else None)
        if verdict is not None or n >= int(cap_n):
            break
        n = min(2 * n, int(cap_n))
    return {"verdict": verdict or "inconclusive at this length", "errors": int(c.errors), "n": int(c.n), "ber": float(c.ber),
            "interval": (lo, hi), "dispersion": float(c.dispersion), "statement": statement(c.errors, c.n, (lo, hi), c.unit),
            "counts": tuple(rows), "cap_n": int(cap_n), "target": float(target),
            "rule": "counts at the limit, each twice the last, until the 99 % interval lies wholly below the target (met) or wholly "
                    f"above it (not met), else inconclusive at {int(cap_n):,} bits"}


def margin_verdict(interval_db) -> str:
    """A power margin's verdict from its 99 % interval ``(lo, hi)`` in dB: ``"pass"`` where the interval lies above 0 dB, ``"fail"``
    where it lies below, ``"not proven"`` where it holds 0 (or is not finite).

    >>> margin_verdict((3.9, 4.6)), margin_verdict((-0.2, 0.3)), margin_verdict((-1.0, -0.1))
    ('pass', 'not proven', 'fail')
    """
    lo, hi = (float(v) for v in interval_db)
    return "pass" if lo > 0 else ("fail" if hi < 0 else "not proven")


def q_line(points, target: float) -> dict:
    """A target too deep to count, reached by extrapolation: the straight line of the Q factor against the received power on a
    linear scale, fitted by least squares through counted points ``(x_db, errors, n)`` or ``(x_db, errors, n, (lo, hi))`` (each
    meant to hold at least :data:`MIN_ERRORS` errors; ``(lo, hi)`` the count's 99 % interval, its dispersion in it, else the
    binomial one), and the change x at which it reaches the target's Q. Labelled an extrapolation wherever it is shown.

    **The interval** (``x_interval_db``) is the fit's covariance carried to x: each point's Q has the standard deviation its count's
    99 % interval gives it (the interval's width in Q over 2 x 2.576), the least-squares line's two coefficients the covariance those
    give them, and x their first-order function, ``x_db`` +- 2.576 ``x_sd_db``. On a link whose Q is proportional to its received
    power, three points at 1e-3, 3e-4 and 1e-4 counted with Poisson errors by :func:`extrapolated` and the line taken to 1e-12, 4.24
    dB below the design's power, gave x a spread of 0.109 dB over 2,000 repeats against a stated 0.115 dB, and the interval held the
    true x in 99.6 % of them (the step's record, ``extrapolation_coverage``).

    **What the interval leaves out: the line itself.** Q is linear in the received power where the receiver's own noise sets it. A
    noise that grows with the light (a laser's relative intensity noise, a photodiode's shot noise) or the link's distortion holds Q
    below the line at high power, so the extrapolation reads optimistic there, by more the further it reaches; the interval does
    not hold that. On the optical NRZ reference link a count at the line's 1e-6 measures it (the step's record, ``deep_point``).

    Returns ``{"x_db", "x_sd_db", "x_interval_db", "q_at_0", "ber_at_0", "slope_per_unit_power", "intercept", "points": ((x,
    errors, n, q, (lo, hi)), ...), "method", "interval_method"}``: ``ber_at_0`` the line's ratio at the run's own power (x = 0).

    Examples
    --------
    >>> pts = [(x, int(round(float(ndtr(-3 * 10 ** (x / 10))) * 1e7)), 10_000_000) for x in (-1.0, 0.0, 1.0)]
    >>> line = q_line(pts, 1e-12)
    >>> round(line["x_db"], 2), round(line["q_at_0"], 2)
    (3.7, 3.0)
    >>> lo, hi = line["x_interval_db"]
    >>> bool(lo < line["x_db"] < hi), round(line["x_sd_db"], 3)
    (True, 0.018)
    """
    from linkelf.core.analysis.measure import clustered_interval

    rows = []
    for p in points:
        x, k, n = float(p[0]), int(p[1]), int(p[2])
        if k <= 0:
            continue
        iv = p[3] if len(p) > 3 and p[3] is not None else clustered_interval(k, n, 1.0, CONFIDENCE)
        rows.append((x, k, n, _q(k / n), (float(iv[0]), float(iv[1]))))
    if len(rows) < 2:
        raise ValueError("an extrapolation takes at least two counted points with errors")
    u = np.array([10 ** (r[0] / 10) for r in rows])
    q = np.array([r[3] for r in rows])
    a, b = np.polyfit(u, q, 1)
    q_t = _q(target)
    w = (q_t - b) / a if a != 0 else math.nan
    x = float(10 * np.log10(w)) if a > 0 and w > 0 else math.nan
    # the fit's covariance: each point's Q standard deviation from its count's interval, through the least-squares coefficients
    sd_q = np.array([(_q(r[4][0]) - _q(r[4][1])) / (2 * Z) for r in rows])
    design = np.column_stack([u, np.ones_like(u)])
    h = np.linalg.solve(design.T @ design, design.T)
    cov = h @ np.diag(sd_q ** 2) @ h.T
    sd_x = math.nan
    if math.isfinite(x) and np.all(np.isfinite(sd_q)):
        g = np.array([-1.0 / a, -1.0 / (a * w)]) * (10.0 / math.log(10.0))
        sd_x = float(math.sqrt(max(float(g @ cov @ g), 0.0)))
    q0 = float(a + b)
    return {"x_db": x, "x_sd_db": sd_x, "x_interval_db": (x - Z * sd_x, x + Z * sd_x), "q_at_0": q0, "ber_at_0": float(ndtr(-q0)),
            "slope_per_unit_power": float(a), "intercept": float(b), "points": tuple(rows),
            "method": "extrapolation: a straight line of Q against the received power (linear) through the counted points",
            "interval_method": "the fit's covariance: each point's Q standard deviation from its count's 99 % interval, carried to "
                               "first order through the least-squares line to the change at the target's Q; the line's own model "
                               "(its bend at high power) is not in it"}


def stressed_loss(count_at: Callable[[float], Count], ratio: float, *, start_db: float, step_db: float = 1.0,
                  trials: int = 6) -> dict:
    """The extra optical loss, dB, at which a link's counted ratio is about ``ratio`` (the received power's change at it, negated,
    from :func:`power_search`), where a receiver search ranks its candidates by their counts. ``count_at(x)`` counts with the
    received power moved by x."""
    s = power_search(count_at, ratio, start_db=start_db, step_db=step_db, trials=trials)
    x = s["x_db"] if s["converged"] else min((r for r in s["trials"]), key=lambda r: abs(_q(r[3]) - _q(ratio)))[0]
    return {"loss_db": -float(x), "search": s}


def counted_search(solve_at: Callable, count: Callable, keys, reference, ratio: float, bits_per_symbol: int, *, start_db: float,
                   step_db: float = 1.5, rounds: int = 3) -> dict:
    """A receiver search by counts: every candidate of ``keys`` counted at one stressed point, on the same symbols
    and noise (``count`` with one seed), where its errors are countable.

    ``solve_at(key, loss_db)`` gives a candidate's state with ``loss_db`` of extra optical loss, its receiver solved there;
    ``count(state, n_symbols)`` counts it (a :class:`Count`). The stressed point starts where the ``reference`` candidate counts
    ``ratio`` (:func:`stressed_loss`, from ``start_db`` of received power, in steps of ``step_db``), each count long enough for
    :data:`MIN_ERRORS` errors at that ratio (:func:`symbols_for`). Where the candidate with the fewest errors holds fewer than
    :data:`MIN_ERRORS`, the point moves to where that candidate counts ``ratio`` and every candidate is counted again (at most
    ``rounds`` points), so that the best is read with its errors without lengthening every run; if the last point still leaves it
    short, the counts there are run again longer, at most four times, as far as the best's errors call for. :data:`MIN_ERRORS` is
    so a target, not a guarantee: a best of 10 errors run four times longer holds some 40. The result records the best's errors and
    whether they fall short (``best_errors``, ``short``); :func:`choice` reads the pick.

    Returns ``{"loss_db", "n_symbols", "rows": {key: Count}, "points": ({"loss_db", "via", "search"}, ...), "best", "best_errors",
    "short", "seconds"}``: ``best`` the first key with the fewest errors.
    """
    t0 = time.perf_counter()
    n = symbols_for(ratio, bits_per_symbol)
    first = stressed_loss(lambda x: count(solve_at(reference, -float(x)), n), ratio, start_db=start_db, step_db=step_db)
    loss, points = float(first["loss_db"]), [{"loss_db": float(first["loss_db"]), "via": reference, "search": first["search"]}]
    rows: dict = {}
    for k in range(int(rounds)):
        states = {key: solve_at(key, loss) for key in keys}
        rows = {key: count(states[key], n) for key in keys}
        least = min(keys, key=lambda key: rows[key].errors)
        if rows[least].errors >= MIN_ERRORS:
            break
        if k == int(rounds) - 1:
            factor = min(4.0, 1.25 * MIN_ERRORS / max(rows[least].errors, 1))
            n = int(math.ceil(n * factor))
            rows = {key: count(states[key], n) for key in keys}
            break
        moved = stressed_loss(lambda x, b=least: count(solve_at(b, -float(x)), n), ratio, start_db=-loss, step_db=step_db)
        loss = float(moved["loss_db"])
        points.append({"loss_db": loss, "via": least, "search": moved["search"]})
    best = min(keys, key=lambda key: rows[key].errors)
    return {"loss_db": loss, "n_symbols": int(n), "rows": rows, "points": tuple(points), "best": best,
            "best_errors": int(rows[best].errors), "short": bool(rows[best].errors < MIN_ERRORS), "seconds": time.perf_counter() - t0}


#: what a counted search's pick is (:func:`choice`)
CHOICE_BASIS = ("the setting with the fewest errors at the stressed point, where the link is short of light: a choice for the "
                "receiver's sensitivity, not for the bit error ratio at the design point, which no count there can rank; the "
                "plateau is the settings whose counts lie within the count's own spread of the best's (the difference of two counts "
                "within 2.576 times the square root of their errors, each times its dispersion), among which the pick is the draw's")


def choice(rows, best) -> dict:
    """What a counted search's pick says (:func:`counted_search`): ``rows`` ``{key: Count}`` counted at one stressed point,
    ``best`` the key kept.

    Returns ``{"best_errors", "short", "plateau": (keys, ...), "basis"}``: ``short`` where the best holds fewer than
    :data:`MIN_ERRORS` errors; ``plateau`` the keys (the best's among them) whose counts lie within the count's own spread of the
    best's, two counts apart by at most :data:`Z` times the square root of their errors, each times its dispersion (independent
    counts; on the same symbols and noise their difference spreads less, so the plateau is the wider reading); ``basis``
    :data:`CHOICE_BASIS`.

    Examples
    --------
    >>> rows = {k: Count(e, 600_000, e / 600_000, (0.0, 1.0), 1.0, None, 0.0) for k, e in {0: 371, 1: 152, 2: 145, 3: 172}.items()}
    >>> c = choice(rows, 2)
    >>> c["best_errors"], c["short"], c["plateau"]
    (145, False, (1, 2, 3))
    """
    b = rows[best]

    def spread(c):
        d = c.dispersion
        d = 1.0 if d is None or not math.isfinite(float(d)) else max(float(d), 1.0)
        return d * int(c.errors)

    plateau = tuple(k for k, c in rows.items() if abs(int(c.errors) - int(b.errors)) <= Z * math.sqrt(spread(c) + spread(b)))
    return {"best_errors": int(b.errors), "short": bool(b.errors < MIN_ERRORS), "plateau": plateau, "basis": CHOICE_BASIS}


def search_warnings(search) -> tuple:
    """The warnings a design's run carries from its counted search (``search["choice"]``, :func:`choice`): one where the best
    held fewer than :data:`MIN_ERRORS` errors at the stressed point."""
    c = (search or {}).get("choice") if isinstance(search, dict) else None
    if not c or not c.get("short"):
        return ()
    return (f"the receiver search's best setting held {c['best_errors']} errors at its stressed point, fewer than the {MIN_ERRORS} "
            "it aims at: its pick among the settings is read from a short count",)


def extrapolated(count_at: Callable[[float, int], Count], target: float, bits_per_symbol: int, *, start_db: float,
                 points=STRESS_POINTS) -> dict:
    """The received power's change at a target too deep to count (below :data:`COUNT_FLOOR`): at each ratio of ``points`` the
    change at which the count reads it (:func:`power_search`, each trial long enough for :data:`MIN_ERRORS` errors at that ratio),
    then the straight line of Q against the received power through those counted points to the target's Q (:func:`q_line`), with
    the interval the points' counts give it. An extrapolation, labelled so. ``count_at(x, n_symbols)`` counts with the received
    power moved by x.

    Returns ``{"x_db", "x_interval_db", "target", "line", "points": ((x, errors, n, (lo, hi)), ...), "searches", "converged",
    "seconds", "method"}``: ``target`` the ratio the line was read at, ``points`` the counted points (each with its count's 99 %
    interval), which :func:`q_line` reads again at another target."""
    rows, searches, seconds, start, ok = [], [], 0.0, float(start_db), True
    for ratio in points:
        n = symbols_for(ratio, bits_per_symbol)
        s = power_search(lambda x, n=n: count_at(x, n), ratio, start_db=start)
        searches.append({"ratio": ratio, **s})
        seconds += s["seconds"]
        hit = [t for t in s["trials"] if t[1] > 0 and t[4][0] <= ratio <= t[4][1]]
        if hit:
            rows.append((hit[-1][0], hit[-1][1], hit[-1][2], tuple(hit[-1][4])))
            start = hit[-1][0]
        else:
            ok = False
    line = q_line(rows, target) if len(rows) >= 2 else None
    return {"x_db": math.nan if line is None else line["x_db"],
            "x_interval_db": (math.nan, math.nan) if line is None else line["x_interval_db"], "target": float(target), "line": line,
            "points": tuple(rows), "searches": tuple(searches),
            "converged": ok and line is not None and math.isfinite(line["x_db"]), "seconds": seconds,
            "method": "extrapolation" if line is None else line["method"]}


def reread(e: dict, target: float) -> dict:
    """An extrapolation (:func:`extrapolated`) read again at another ``target``: its counted points' line, :func:`q_line`, at that
    target's Q (no count runs)."""
    line = q_line(e["points"], target)
    return {**e, "x_db": line["x_db"], "x_interval_db": line["x_interval_db"], "target": float(target), "line": line,
            "converged": bool(e.get("converged", True)) and math.isfinite(line["x_db"])}
