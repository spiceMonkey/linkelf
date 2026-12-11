"""Adaptation between runs: the optimization engine runs a link, reads what an adapter reads, and sets what it decides.

An :class:`~linkelf.engines.adapters.Adapter` has one interface. During a closed-loop run the engine calls it as data arrives. Here it is
called once per run, on the whole record: the link runs with the adapter's blocks held, the run keeps the adapter's probes, and the same
:meth:`~linkelf.engines.adapters.Adapter.step` takes them as one update interval. What it decides is set on the blocks, and the link runs
again. Its state carries over, so a loop that remembers (the walk of a CTLE, the integral of a gain control) goes on as it would have.

A statistical run needs nothing of this yet: it takes the settled values of a loop as settings.
"""

from __future__ import annotations

import dataclasses
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.core.types import Chunk, SettingUpdate
from linkelf.engines.adapters import GainControl
from linkelf.engines.base import Observation, Optimizer, RunOutcome
from linkelf.system.config import ConfiguredLink, _digest, _Job, _settle_gain_controls

__all__ = ["BetweenRuns", "between_runs", "AdaptBetweenRuns"]


class BetweenRuns(NamedTuple):
    """What :func:`between_runs` gives: ``conf`` at the settings reached, ``settings`` the knobs each step set, and ``results`` the run
    before each step."""

    conf: ConfiguredLink
    settings: tuple[Mapping, ...]
    results: tuple


def _held(conf: ConfiguredLink, name: str) -> ConfiguredLink:
    """The configured link with one adapter Off: its blocks keep what they have, and its route goes. Gain settles in configure, the
    others at the start of a run."""
    adapter = dataclasses.replace(conf.link.adapters[name], mode="off")
    link = dataclasses.replace(conf.link, adapters={**conf.link.adapters, name: adapter}, routes=list(conf.link.routes),
                               aggressors=list(conf.link.aggressors))
    if isinstance(adapter, GainControl):
        job = _Job(link, "refuse")
        _settle_gain_controls(job)
        if job.problems:
            raise job.problems[0]
        link = job.link
    return dataclasses.replace(conf, link=link)


def _read(values, probe) -> tuple[int, np.ndarray]:
    """What a run kept of a probe, (start, values)."""
    if probe.point == "in":
        return values["inputs"][probe.block]
    return values["outputs"][probe.block] if probe.name is None else values["observed"][probe.block][probe.name]


def between_runs(conf: ConfiguredLink, name: str, engine, stimulus, n_symbols: int, *, runs: int = 1, seed: int = 0, mode: str | None = None,
                 **run_options) -> BetweenRuns:
    """Run a link and step one of its adapters on what the run shows, ``runs`` times.

    Parameters
    ----------
    conf : ConfiguredLink
        With the adapter ``name`` Live on it and routed as for a closed-loop run. Only its declaration is read: it does not run Live.
    name : str
    engine : TimeDomainEngine
    stimulus : Stimulus
    n_symbols : int
        UI of each run.
    runs : int, default 1
    seed : int, default 0
        Run k has seed ``seed + k``.
    mode : {"open_loop", "closed_loop"}, optional
        Default: closed loop when other routes are left, such as a CDR's.
    **run_options
        More keywords of the run: ``chunk_size``, ``skip_ui``.

    Returns
    -------
    BetweenRuns

    Raises
    ------
    ValueError
        The adapter is not Live, or a run is too short to give an update.
    LinkError
        As for a closed-loop run, if the adapter's wiring cannot run.

    Notes
    -----
    Each run is one update interval of the adapter, whose ``update_ui`` is taken from the first run's length and whose ``latency_ui`` is
    0, since nothing is running when it decides. The mode schedule, ``start_ui`` and ``freeze_ui``, counts UIs of a run, so it does not
    apply. On the same record and from the same taps, an update here equals the first update of a closed-loop run with that interval,
    to the last bit.
    """
    link = conf.link
    adapter = link.adapters[name]
    if adapter.mode != "live":
        raise ValueError(f"{name}: only a Live adapter is stepped between runs, not {adapter.mode}")
    mine = [r for r in link.routes if r.source == name]
    if not mine:
        raise ValueError(f"{name}: it has no route, so it sets nothing")
    wired = adapter.wire(link, mine, conf.engine)
    bound, loop, reads = wired.adapter, wired.loop, adapter.probes(link)
    tb = bound.timebase
    settings, results, state, once, at = [], [], None, None, 0
    for k in range(int(runs)):
        held = _held(conf, name)
        go = mode or ("closed_loop" if [r for r in held.link.routes if r.source != name] else "open_loop")
        r = engine.run(held, stimulus, n_symbols, mode=go, seed=seed + k, record=reads, **run_options)
        y_start, y = _read(r.values, reads[0])
        if once is None:
            fields = {f.name for f in dataclasses.fields(bound)}
            once = dataclasses.replace(bound, update_ui=y.size, latency_ui=0, **{k: v for k, v in (("start_ui", 0), ("freeze_ui", None)) if k in fields})
            state = once.init_state(tb)
        shift = at - y_start
        given = []
        for p in reads[1:]:
            start, v = _read(r.values, p)
            if np.size(v):
                given.append(SettingUpdate("input" if p.point == "in" else p.name, v, start + shift))
        if loop.get("known"):
            given.append(SettingUpdate("known", r.values["symbols"], shift + y_start))
        res = once.step(Chunk(y, at, tb, "samples", "V"), state, tuple(given))
        state, at = res.state, at + y.size
        rows = res.observables["updates"]
        if not rows.size:
            raise ValueError(f"{name}: a run of {n_symbols} UI gave no update")
        decided = once.outcome(rows[-1], loop)
        conf = dataclasses.replace(conf, link=conf.link.with_settings(decided))
        settings.append(decided)
        results.append(r)
    record = dataclasses.replace(conf.record, changes=(*conf.record.changes, *(f"{key}: by {name} between runs" for key in settings[-1])),
                                 digest=_digest(conf.link, conf.engine, conf.space))
    return BetweenRuns(dataclasses.replace(conf, record=record), tuple(settings), tuple(results))


class AdaptBetweenRuns(Optimizer):
    """An adapter of the link stepped between runs, as an optimizer: what lets :func:`~linkelf.system.run.run_system` run it.

    The adapter chooses the settings, from what the runs show, and the result is the last run and the settings it reached
    (:func:`between_runs`).

    Parameters
    ----------
    name : str
        The adapter, Live and routed on the link.
    runs : int, default 1
    seed : int, default 0
        Run k has seed ``seed + k``.

    Examples
    --------
    >>> AdaptBetweenRuns("agc", runs=3).name
    'adapt(agc)'
    """

    def __init__(self, name: str, *, runs: int = 1, seed: int = 0):
        self.adapter, self.runs, self.seed = name, int(runs), int(seed)
        self.name = f"adapt({name})"

    def options(self) -> tuple:
        return (("adapter", self.adapter), ("runs", self.runs), ("seed", self.seed))

    def search(self, ev, space, objective, solvers, *, pool=None) -> RunOutcome:
        """The runs on ``ev``'s link (a :class:`~linkelf.engines.base.RunEvaluator`), stepping the adapter after each."""
        options = dict(ev.options)
        options.pop("seed", None)
        done = between_runs(ev.conf, self.adapter, ev.engine, options.pop("stimulus"), options.pop("n_symbols"), runs=self.runs,
                            seed=self.seed, **options)
        settings = {k: v for step in done.settings for k, v in step.items()}
        last = done.results[-1]
        figure = None if objective is None else objective.value(Observation(settings, "figure", values=last.values))
        return RunOutcome(settings, last, figure, self.runs, done.conf)
