"""The minimum-MSE choice of the variable equalizer parameters of IEEE P802.3dj D3.3 178A.1.8 (a draft), as an optimizer.

178A.1.8 computes COM at the transmitter equalizer, the receiver's continuous-time equalizer and the sampling time that minimize
the mean-squared error of the receiver's discrete-time equalizer (178A.1.8.2), over every value of their ranges. On a sheet's
setting space that is the candidate with the highest MMSE figure of merit (the figure is the signal amplitude over the RMS error,
and the amplitude is fixed), over every Rx FFE gain, CTLE setting, Tx FFE setting and sampling offset the space permits.

:class:`MinimumMseSearch` finds that candidate without evaluating every one, and without losing it:

1. the start: every CTLE setting and sampling offset at one Tx FFE setting, the one nearest no equalization, evaluated in full,
   which gives a figure to beat;
2. every other Tx FFE setting: at each sampling offset an upper bound on the candidate's figure (the Rx FFE and DFE solved without
   tap limits on every position a tap may take, against the noise without the quantization noise;
   :func:`~linkelf.engines.statistical.candidate.mmse_fom_bounds`), and the candidate evaluated in full only where its bound
   reaches the best figure so far less :data:`BOUND_MARGIN_DB`.

A bound is never below the candidate's figure, so a pruned candidate cannot win, and the search ends on the candidate an
exhaustive grid of the same space ends on (the first in the space's order where figures tie). Each candidate is solved on its
own, as the evaluator solves it, so its figure is the same to the bit as an exhaustive search's.

It is an optimizer a run asks for: the default stays the sheet's search or no search. With ``par.run.workers`` > 1 its
second phase runs on the engine's process pool (:func:`~linkelf.engines.statistical.search.optimize`, Notes), each task a run of
CTLE settings against the first phase's figure; the result is the same as the serial one.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from linkelf.engines.base import Optimizer
from linkelf.engines.statistical.evaluate import SearchOutcome
from linkelf.engines.statistical.objective import SignalToNoise
from linkelf.engines.statistical.solvers import CTLE, GAIN, OFFSET, RX_BANKS, DFE_BANKS, SHELF, TX

__all__ = ["MinimumMseSearch", "BOUND_MARGIN_DB"]

#: a candidate is evaluated in full unless its bound is below the best figure so far by more than this (dB); the bound's own
#: rounding is about 1e-12 dB
BOUND_MARGIN_DB = 1e-6
#: tasks per worker of the second phase on a process pool
_TASKS_PER_WORKER = 4


@dataclass
class _Best:
    fom: float = -np.inf
    key: tuple = ()
    point: dict | None = None

    def offer(self, fom, key, point):
        """Keep the candidate if its figure is higher, or equal and earlier in the space's order."""
        if fom is None or not np.isfinite(np.real(fom)):
            return
        fom = float(np.real(fom))
        if fom > self.fom or (fom == self.fom and key < self.key):
            self.fom, self.key, self.point = fom, key, point


@dataclass
class _Plan:
    gains: list
    pairs: list  #: (ctle, lf), 1-based, evaluated
    rows: list  #: the Tx FFE rows, 0-based
    offsets: np.ndarray
    start: int  #: the Tx FFE row of the first phase


def _point(gi, ci, li, tk, offset):
    return {"gain": gi, "ctle": ci, "lf": li, "tx_ffe": tk, "offset": float(offset)}


class MinimumMseSearch(Optimizer):
    """The candidate of least mean-squared error (highest MMSE figure of merit) over every setting a sheet's space permits,
    found by bounds that cannot lose it (IEEE P802.3dj D3.3 178A.1.8; see the module notes).

    Only for a figure of merit solved by the Rx FFE's MMSE (an Rx FFE optimized by MMSE, the figure not read from an eye). The
    floating banks are placed inside each candidate's solve, as the run's solver places them.

    Parameters
    ----------
    start : sequence of float, optional
        The Tx FFE taps of the first phase, every tap of the sheet as the space lists its rows. None: the row nearest to no
        equalization (the main tap alone).

    Attributes
    ----------
    last_stats : dict
        After a search: ``bounds`` (candidates bounded), ``opened`` (bounded candidates evaluated), ``evaluated`` (candidates
        that reached a figure, the first phase's included) and ``pruned`` (bounded and not evaluated).

    Examples
    --------
    >>> s = MinimumMseSearch()
    >>> s.name, s.parallel, s.sheet_only, s.estimate
    ('minimum_mse', True, True, False)
    """

    name = "minimum_mse"
    parallel = True
    sheet_only = True  #: it walks a sheet's evaluator, its scopes and its tables

    def __init__(self, *, start=None):
        self.start = None if start is None else tuple(float(x) for x in start)
        self.last_stats: dict = {}

    def options(self) -> tuple:
        return (("start", self.start),)

    # ------------------------------------------------------------------ plan

    @staticmethod
    def _check(objective):
        if not isinstance(objective, SignalToNoise) or not objective.solved or objective.eye:
            raise ValueError("the minimum-MSE search needs the MMSE figure of merit: an Rx FFE optimized by MMSE, the figure not "
                             "read from an eye")

    def plan(self, ev, space) -> _Plan:
        """What the search walks: the gains, the evaluated CTLE settings, the Tx FFE rows, the offsets and the start row."""
        for knob in (RX_BANKS, DFE_BANKS):
            if any(a.knob == knob and a.swept for a in space.axes):
                raise ValueError(f"{knob}: this search places the floating banks inside each candidate's solve")
        padded = ev._padded()
        by_row = {np.asarray(r, dtype=float).tobytes(): k for k, r in enumerate(padded)}
        tx_values = space.axis(TX).values
        rows = [by_row[np.asarray(tx_values[t], dtype=float).tobytes()] for t, in space.allowed(TX)]
        if not rows:
            raise ValueError("the space permits no Tx FFE setting")

        def on_table(table, value):
            return int(np.flatnonzero(np.asarray(table, dtype=float) == float(value))[0])

        gains = [on_table(ev.ctx.gffe_values, v) for v in space.axis(GAIN).values]
        ctle_values, lf_values = space.axis(CTLE).values, space.axis(SHELF).values
        pairs = [(on_table(ev.ctx.gdc_values, ctle_values[c]) + 1, on_table(ev.ctx.lf_values, lf_values[l]) + 1)
                 for c, l in space.allowed(CTLE, SHELF)]
        if self.start is None:
            unit = np.zeros(padded.shape[1])
            unit[int(ev.ctx.grid.n_pre)] = 1.0
            target = unit
        else:
            target = np.asarray(self.start, dtype=float)
            if target.shape != padded.shape[1:]:
                raise ValueError(f"start has {target.size} taps, the sheet's Tx FFE {padded.shape[1]}")
        start = rows[int(np.argmin([np.sum(np.abs(padded[t] - target)) for t in rows]))]
        return _Plan(gains, pairs, rows, np.asarray(space.axis(OFFSET).values, dtype=float), int(start))

    # ------------------------------------------------------------------ the two phases

    @staticmethod
    def _first(ev, plan, objective, solvers, best, stats):
        """Every CTLE setting and offset at the start row, in full."""
        row_at = plan.rows.index(plan.start)
        for gi in plan.gains:
            for pi, (ci, li) in enumerate(plan.pairs):
                scope = ev.scope(gain=gi, ctle=ci, lf=li)
                scope.prepare_noise()
                tx = scope.scope(tx_ffe=plan.start, instant=solvers.instant)
                if tx.cursor is None:
                    continue
                for oi, off in enumerate(plan.offsets):
                    obs = tx.scope(offset=off).observe(objective, solvers)
                    if obs.stage == "figure":
                        stats["evaluated"] += 1
                        best.offer(obs.figure, (gi, pi, row_at, oi), _point(gi, ci, li, plan.start, off))

    @staticmethod
    def _second(ev, plan, objective, solvers, best, stats, pairs):
        """The other rows of the CTLE settings ``pairs`` (positions in ``plan.pairs``): bounded, and in full where a bound reaches the
        best so far."""
        for gi in plan.gains:
            for pi in pairs:
                ci, li = plan.pairs[pi]
                scope = ev.scope(gain=gi, ctle=ci, lf=li)
                scope.prepare_noise()
                for ri, tk in enumerate(plan.rows):
                    if tk == plan.start:
                        continue
                    tx = scope.scope(tx_ffe=tk, instant=solvers.instant)
                    if tx.cursor is None:
                        continue
                    bounds = tx.mmse_bounds(plan.offsets)
                    stats["bounds"] += bounds.size
                    for oi in np.flatnonzero(~(bounds < best.fom - BOUND_MARGIN_DB)).tolist():
                        stats["opened"] += 1
                        obs = tx.scope(offset=plan.offsets[oi]).observe(objective, solvers)
                        if obs.stage == "figure":
                            stats["evaluated"] += 1
                            best.offer(obs.figure, (gi, pi, ri, oi), _point(gi, ci, li, tk, plan.offsets[oi]))

    # ------------------------------------------------------------------ the search

    def search(self, ev, space, objective, solvers, *, pool=None):
        """The candidate of highest MMSE figure of merit on ``ev``; with ``pool``, ``(the search's inputs, workers)``, the second phase
        on a process pool."""
        self._check(objective)
        plan = self.plan(ev, space)
        best, stats = _Best(), {"bounds": 0, "opened": 0, "evaluated": 0}
        self._first(ev, plan, objective, solvers, best, stats)
        if pool is None:
            self._second(ev, plan, objective, solvers, best, stats, range(len(plan.pairs)))
        else:
            self._on_pool(plan, best, stats, *pool, space.digest())
        stats["pruned"] = stats["bounds"] - stats["opened"]
        self.last_stats = dict(stats)
        out = ev.chosen(best.point, objective, solvers, stats["evaluated"])
        out.stats.update(stats)
        return out

    def _on_pool(self, plan, best, stats, inputs, workers, digest):
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor

        from linkelf.engines.statistical import _parallel as W

        n = len(plan.pairs)
        n_tasks = min(n, workers * _TASKS_PER_WORKER)
        cuts = [round(i * n / n_tasks) for i in range(n_tasks + 1)]
        tasks = [(best.fom, list(range(cuts[i], cuts[i + 1]))) for i in range(n_tasks) if cuts[i + 1] > cuts[i]]
        spawn = multiprocessing.get_context("spawn")
        with W.inputs_file(inputs) as path, W.worker_environment(), \
                ProcessPoolExecutor(min(workers, len(tasks)), mp_context=spawn, initializer=W.init_from_file,
                                    initargs=(path, digest)) as ex:
            for fom, key, point, part in ex.map(W.run, tasks):
                best.offer(fom if point is not None else None, key, point)
                for k in ("bounds", "opened", "evaluated"):
                    stats[k] += part[k]

    def prepare_worker(self, ev, space, objective, solvers) -> dict:
        """What a pool worker keeps for its tasks: the evaluator, the plan, the objective and the solvers."""
        self._check(objective)
        return {"ev": ev, "plan": self.plan(ev, space), "objective": objective, "solvers": solvers}

    def run_task(self, work: dict, task):
        """One task on a pool worker: ``(floor, pairs)``, the second phase on those CTLE settings against the first phase's figure.
        Returns the task's best ``(figure, key, point)`` (point None when nothing reached the floor) and its counts."""
        floor, pairs = task
        best, stats = _Best(fom=floor, key=(np.inf,)), {"bounds": 0, "opened": 0, "evaluated": 0}
        self._second(work["ev"], work["plan"], work["objective"], work["solvers"], best, stats, pairs)
        return best.fom, best.key, best.point, stats
