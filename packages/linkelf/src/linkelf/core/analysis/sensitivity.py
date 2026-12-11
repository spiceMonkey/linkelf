"""The search for the lowest signal level at which a receiver meets its error criterion: a receiver sensitivity, measured.

IEEE 802.3's optical PMD clauses define a receiver's sensitivity and its stressed sensitivity as the lowest OMA_outer at which it
meets its error ratio (IEEE Std 802.3-2022 121.8.9 and 121.8.10, 140.7.12, 151.8.12; P802.3dj D3.3 180.9.14 and 180.9.15 and their
counterparts in Clauses 181 to 183). A simulated run of finite length gives each level a verdict, ``"pass"``, ``"fail"`` or
``"not proven"`` (a short run proves a fail, and a pass only when it is long enough), and :func:`search_lowest_level`
searches the levels for where the verdict changes, by bisection, on a receiver whose error ratio falls as the level rises:

- goal ``"pass"`` (a BER target, provable in seconds: Clauses 121 to 151): the highest level proven failing and the lowest proven
  passing, each to the resolution. The levels between them gave ``"not proven"``: the run could not settle them, so the threshold
  is somewhere in that interval. The bisection narrows the gap below the lowest level not proven and the gap above the highest one
  in turn, so both ends are found to the resolution;
- goal ``"not_failing"`` (a block error ratio whose pass no simulation can prove: Clauses 180 to 183): the highest
  level proven failing and the lowest not proven failing, to the resolution. The latter is not a pass, and the search never
  reports one from it.

The search is given the bracket ``low < high`` and refuses one that does not hold a change of verdict: for ``"pass"``, ``low`` must
be proven failing and ``high`` proven passing; for ``"not_failing"``, ``low`` proven failing and ``high`` not. Levels given in
``seed_levels`` (a clause's limit, so that the verdict there is the compliance question's answer) are evaluated after the bracket and
narrow it like any other. Each evaluation's verdict and what it measured are kept in order (:class:`LevelPoint`), with what the
search spent: evaluations, seconds, and the sums of the numbers each evaluation reports (``runs``, ``symbols``, ``bits``,
``seconds``). The points sorted by level should give fails, then levels not proven, then passes: ``monotone`` says whether they do,
and ``inversions`` lists the pairs that do not. The search evaluates only inside its bracket, so a pass never lands under a fail;
an inversion is a level not proven under a later proven fail, or a pass under a level not proven (a receiver that is not monotone,
or runs of different lengths).

The evaluation is the caller's (:mod:`linkelf.system.rx_sensitivity` runs the time-domain engine at an attenuator's setting); this
module holds the search only, and knows no engine.
"""

from __future__ import annotations

import time
from typing import Any, Callable, Mapping, NamedTuple

__all__ = ["VERDICTS", "GOALS", "LevelPoint", "LevelSearch", "search_lowest_level"]

#: the verdicts an evaluation gives, worst first
VERDICTS = ("fail", "not proven", "pass")
#: what a search looks for: the lowest level proven passing, or the lowest not proven failing
GOALS = ("pass", "not_failing")
#: a verdict's rank: a monotone receiver's verdicts do not fall as the level rises
_RANK = {v: i for i, v in enumerate(VERDICTS)}


class LevelPoint(NamedTuple):
    """One evaluation of a search, in the order made."""

    level: float
    verdict: str
    info: Mapping[str, Any]     # what the evaluation reported (a figure, its run's length, an estimate); may be empty


class LevelSearch(NamedTuple):
    """What :func:`search_lowest_level` found.

    ``highest_fail`` is the highest level proven failing; ``lowest_pass`` the lowest proven passing (goal ``"pass"``, else None);
    ``lowest_not_failing`` the lowest level that was not proven failing (either goal: for ``"pass"``, the lowest not proven or
    passing). ``interval`` is ``(highest_fail, lowest_pass)`` for ``"pass"``, ``(highest_fail, lowest_not_failing)`` for
    ``"not_failing"``: where the verdict changes. ``settled`` says whether the search narrowed it as far as asked (False when it
    stopped at ``max_evaluations``)."""

    goal: str
    resolution: float
    highest_fail: float
    lowest_pass: float | None
    lowest_not_failing: float
    interval: tuple
    not_proven: tuple           # the levels between the ends that gave "not proven", ascending
    settled: bool
    monotone: bool
    inversions: tuple           # (lower level, its verdict, higher level, its verdict) for each pair out of order
    points: tuple               # LevelPoint per evaluation, in order
    evaluations: int
    seconds: float
    spent: Mapping[str, float]  # the sums of the numbers the evaluations reported (runs, symbols, ...)


def _point(evaluate, level) -> LevelPoint:
    out = evaluate(float(level))
    verdict, info = (out, {}) if isinstance(out, str) else (out[0], dict(out[1]))
    if verdict not in VERDICTS:
        raise ValueError(f"an evaluation gives one of {VERDICTS}, not {verdict!r} (at {float(level):g})")
    return LevelPoint(float(level), verdict, info)


def search_lowest_level(evaluate: Callable[[float], Any], low: float, high: float, *, resolution: float, goal: str = "pass",
                        seed_levels=(), max_evaluations: int = 40) -> LevelSearch:
    """The lowest level at which a receiver passes (or is not proven failing), by bisection on a bracket (module notes).

    Parameters
    ----------
    evaluate : callable
        ``evaluate(level)`` gives a verdict (``"pass"``, ``"fail"`` or ``"not proven"``), or ``(verdict, info)`` with a mapping of
        what it measured; its numbers are summed in ``spent``.
    low, high : float
        The bracket, ``low < high``.
    resolution : float
        How close each end of the verdict's change is found: the search stops when the gaps it narrows are this or less.
    goal : {"pass", "not_failing"}, default "pass"
    seed_levels : sequence of float
        Levels inside the bracket to evaluate first (a clause's limit).
    max_evaluations : int, default 40
        The most evaluations, the bracket's two included; at it the search stops unsettled.

    Returns
    -------
    LevelSearch

    Raises
    ------
    ValueError
        A bracket that is not ``low < high``, a resolution that is not positive, an unknown goal; a bracket that holds no change of
        verdict (for ``"pass"``: ``low`` not proven failing or ``high`` not proven passing; for ``"not_failing"``: ``low`` not
        proven failing or ``high`` proven failing), saying what each end gave; an evaluation that gives no verdict.

    Examples
    --------
    A receiver that fails below 3.3, is not proven from 3.3 to 3.6 and passes above:

    >>> v = lambda x: "fail" if x < 3.3 else ("pass" if x > 3.6 else "not proven")
    >>> r = search_lowest_level(v, 0.0, 8.0, resolution=0.1)
    >>> r.highest_fail < 3.3 <= r.highest_fail + 0.1, r.lowest_pass - 0.1 <= 3.6 < r.lowest_pass, r.settled, r.monotone
    (True, True, True, True)
    >>> s = search_lowest_level(v, 0.0, 8.0, resolution=0.1, goal="not_failing")
    >>> s.highest_fail < 3.3 <= s.lowest_not_failing <= s.highest_fail + 0.1, s.lowest_pass is None
    (True, True)
    """
    lo, hi, res = float(low), float(high), float(resolution)
    if goal not in GOALS:
        raise ValueError(f"goal is one of {GOALS}, not {goal!r}")
    if not lo < hi:
        raise ValueError(f"the bracket is low < high, not {lo:g} and {hi:g}")
    if not res > 0:
        raise ValueError(f"the resolution is more than 0, not {resolution!r}")
    if int(max_evaluations) < 2:
        raise ValueError("max_evaluations is at least 2: the bracket's ends")
    t0 = time.perf_counter()
    points = [_point(evaluate, lo), _point(evaluate, hi)]
    a, b = points
    if goal == "pass":
        if a.verdict != "fail" or b.verdict != "pass":
            raise ValueError(f"the bracket holds no change of verdict the search can find: the low end ({lo:g}) gave "
                             f"{a.verdict!r} and the high end ({hi:g}) {b.verdict!r}; a search for the lowest pass takes a low end "
                             "proven failing and a high end proven passing")
    elif a.verdict != "fail" or b.verdict == "fail":
        raise ValueError(f"the bracket holds no change of verdict the search can find: the low end ({lo:g}) gave {a.verdict!r} and "
                         f"the high end ({hi:g}) {b.verdict!r}; a search for the lowest level not proven failing takes a low end "
                         "proven failing and a high end that is not")
    fail, good = lo, hi                      # the highest proven fail; the lowest proven pass (or, not_failing: not failing)
    unsettled: list[float] = []              # "not proven" levels between them (goal "pass")

    def take(p: LevelPoint):
        nonlocal fail, good, unsettled
        if not fail < p.level < good:
            return
        if p.verdict == "fail":
            fail = p.level
            unsettled = [x for x in unsettled if x > fail]
        elif p.verdict == "pass" or goal == "not_failing":
            good = p.level
            unsettled = [x for x in unsettled if x < good]
        else:
            unsettled.append(p.level)

    for x in seed_levels:
        if len(points) >= int(max_evaluations):
            break
        if fail < float(x) < good:
            p = _point(evaluate, x)
            points.append(p)
            take(p)
    settled = False
    while len(points) < int(max_evaluations):
        if not unsettled:
            if good - fail <= res:
                settled = True
                break
            x = 0.5 * (fail + good)
        else:
            n_lo, n_hi = min(unsettled), max(unsettled)
            if n_lo - fail > res:
                x = 0.5 * (fail + n_lo)
            elif good - n_hi > res:
                x = 0.5 * (n_hi + good)
            else:
                settled = True
                break
        p = _point(evaluate, x)
        points.append(p)
        take(p)
    else:
        n_lo = min(unsettled) if unsettled else good
        n_hi = max(unsettled) if unsettled else fail
        settled = (n_lo - fail <= res and good - n_hi <= res) if unsettled else good - fail <= res
    ranked = sorted(points, key=lambda q: q.level)
    inversions = tuple((p.level, p.verdict, q.level, q.verdict) for i, p in enumerate(ranked) for q in ranked[i + 1:]
                       if _RANK[q.verdict] < _RANK[p.verdict])
    spent: dict[str, float] = {}
    for p in points:
        for k, v in p.info.items():
            if k in ("runs", "symbols", "bits", "seconds") and isinstance(v, (int, float)):
                spent[k] = spent.get(k, 0) + v
    not_failing = min((p.level for p in points if p.verdict != "fail" and p.level > fail), default=good)
    return LevelSearch(goal, res, fail, good if goal == "pass" else None, not_failing,
                       (fail, good), tuple(sorted(unsettled)), settled, not inversions, inversions, tuple(points), len(points),
                       time.perf_counter() - t0, spent)
