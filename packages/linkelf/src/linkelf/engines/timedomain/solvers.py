"""The time-domain engine's solvers by name: the reference equalizers of compliance measurements, which act on a capture.

A capture is whole periods of a pattern's waveform at a receiver's output with the pattern's symbols
(:class:`~linkelf.core.analysis.optical.tdecq.CapturedWaveform`): what a time-domain run gives (:func:`capture_from_run`),
and what an instrument records. Trying other equalizer taps on it needs no new run of the link, so a reference equalizer is a
solver, the inner layer of optimization. Each name below is registered in
:data:`linkelf.engines.base.SOLVERS` under the role ``reference_equalizer`` and declares ``takes="capture"``, so
a run of an engine whose runs give no capture refuses it (:func:`~linkelf.engines.base.check_solver_inputs`):

=================== ======================================================= ==============================================
Name                What it does                                            Function
=================== ======================================================= ==============================================
``min_tdecq``       the taps of least TDECQ under the rule (IEEE 802.3-2022 :func:`~linkelf.core.analysis.optical.tdecq.min_tdecq`
                    121.8.5.3 and the clauses that reuse it)
``mmse_phase_scan`` the MMSE taps at each sampling phase and trial noise,   :func:`~linkelf.core.analysis.optical.tdecq.tdecq_mmse`
                    TDECQ the least over the phase (P802.3dj D3.3
                    180.9.6.4 and the clauses that reuse it)
``given``           TDECQ at taps held, of either family: a check of the    :func:`~linkelf.core.analysis.optical.tdecq.tdecq_histogram`,
                    measurement at known taps                               :func:`~linkelf.core.analysis.optical.tdecq.tdecq_mmse`
=================== ======================================================= ==============================================

Each is called as ``solver(capture, method)`` with a :class:`~linkelf.core.analysis.optical.tdecq.TdecqMethod` of its family and
gives a :class:`~linkelf.core.analysis.optical.tdecq.TdecqResult`, or for ``min_tdecq`` a
:class:`~linkelf.core.analysis.optical.tdecq.TdecqSearch` (with its convergence). :func:`solver_options` gives what a result
records of the solver: its options, the defaults it took included (algorithm, start, tolerance, restarts, ``on_fail``, box,
seed, simplex step and polish passes for ``min_tdecq``, the passes as the algorithm's default gave them).
"""

from __future__ import annotations

import inspect

import numpy as np

from linkelf.core.analysis.optical import tdecq as T
from linkelf.engines.base import SOLVERS, Result, Solver

__all__ = ["ROLE", "solver_options", "capture_from_run", "tdecq_result"]

#: the role of the reference equalizers in :data:`~linkelf.engines.base.SOLVERS`
ROLE = "reference_equalizer"


def _min_tdecq(capture, method, **options):
    return T.min_tdecq(capture, method, **options)


def _mmse_phase_scan(capture, method):
    return T.tdecq_mmse(capture, method)


def _given(capture, method, *, taps, dfe=()):
    if method.family == "mmse":
        return T.tdecq_mmse(capture, method, taps=(taps, dfe))
    if np.size(dfe):
        raise ValueError("the histogram family's reference equalizer has no feedback tap: give no dfe")
    return T.tdecq_histogram(capture, taps, method)


SOLVERS.register(ROLE, "min_tdecq", _min_tdecq, takes="capture")
SOLVERS.register(ROLE, "mmse_phase_scan", _mmse_phase_scan, takes="capture")
SOLVERS.register(ROLE, "given", _given, takes="capture")

#: the function whose keywords each entry passes on, for :func:`solver_options`
_CALLS = {"min_tdecq": T.min_tdecq, "mmse_phase_scan": None, "given": _given}


def solver_options(solver) -> tuple:
    """What a result records of a reference equalizer: ``(name, value)`` for every option, those it was given and the defaults
    of the function it calls; for ``min_tdecq`` a ``polish`` not given is the count its algorithm takes
    (:data:`~linkelf.core.analysis.optical.tdecq.MIN_TDECQ_POLISH`).

    Parameters
    ----------
    solver : Solver
        From ``SOLVERS.make("reference_equalizer", name, **options)``.

    Returns
    -------
    tuple of (str, object)
        Sorted by name.

    Examples
    --------
    >>> s = SOLVERS.make(ROLE, "min_tdecq", tol=2e-3)
    >>> o = dict(solver_options(s))
    >>> o["algorithm"], o["tol"], o["simplex_step"], o["on_fail"], o["polish"]
    ('nelder-mead', 0.002, 0.1, 'warn', 1)
    >>> dict(solver_options(SOLVERS.make(ROLE, "min_tdecq", algorithm="powell")))["polish"]
    0
    >>> solver_options(SOLVERS.make(ROLE, "mmse_phase_scan"))
    ()
    """
    name = getattr(solver, "name", "")
    given = dict(getattr(solver, "options", {}))
    call = _CALLS.get(name)
    defaults, known = {}, set()
    if call is not None:
        for p in inspect.signature(call).parameters.values():
            if p.name in ("capture", "method", "c"):
                continue
            known.add(p.name)
            if p.default is not inspect.Parameter.empty:
                defaults[p.name] = p.default
    unknown = set(given) - known
    if unknown:
        raise ValueError(f"the reference equalizer {name!r} has no option {sorted(unknown)}")
    missing = known - set(defaults) - set(given)
    if missing:
        raise ValueError(f"the reference equalizer {name!r} needs {sorted(missing)}")
    out = {**defaults, **given}
    if name == "min_tdecq" and out.get("polish") is None:
        out["polish"] = T.MIN_TDECQ_POLISH.get(out["algorithm"])
    return tuple(sorted(out.items()))


def tdecq_result(out) -> T.TdecqResult:
    """The :class:`~linkelf.core.analysis.optical.tdecq.TdecqResult` of what a reference equalizer gave: itself, or a search's
    result."""
    return out.result if isinstance(out, T.TdecqSearch) else out


def capture_from_run(result: Result, block: str, period: int, *, periods: int = 1) -> T.CapturedWaveform:
    """The capture of a time-domain run: the last ``periods`` whole periods of the pattern at ``block``'s output, with one period of
    the transmitted symbols.

    The run's transmitted symbols start the pattern; the waveform's alignment with them is found by
    :func:`~linkelf.core.analysis.optical.tdecq.capture` (any delay of the link). The run must have recorded ``block`` (its last
    block always is) and lasted more than the periods kept, so that what the link holds from before the run has passed.

    Parameters
    ----------
    result : Result
        Of :meth:`TimeDomainEngine.run <linkelf.engines.timedomain.engine.TimeDomainEngine.run>`.
    block : str
        A block whose output is a waveform (V or A).
    period : int
        Symbols in one period of the pattern (:func:`~linkelf.engines.timedomain.symbols.pattern_period`).
    periods : int, default 1

    Returns
    -------
    CapturedWaveform

    Raises
    ------
    ValueError
        A block the run did not record, an output that is not a real waveform, or a run no longer than the periods kept.
    """
    outputs = result.values.get("outputs", {})
    if block not in outputs:
        raise ValueError(f"the run did not record {block!r}: record it, or capture its last block")
    _, y = outputs[block]
    y = np.asarray(y)
    if np.iscomplexobj(y) or y.ndim != 1:
        raise ValueError(f"{block!r} gives a field or several signals: capture a waveform, after the photodetector")
    symbols = np.asarray(result.values["symbols"])
    if not int(period) > 0 or int(periods) < 1:
        raise ValueError("period and periods are positive")
    if symbols.size < int(period):
        raise ValueError(f"the run has {symbols.size} symbols, less than one period of {period}")
    m = y.size // symbols.size if symbols.size else 0
    if m < 2 or m * symbols.size != y.size:
        raise ValueError(f"{block!r} does not give a waveform of whole UI ({y.size} samples for {symbols.size} symbols)")
    keep = int(periods) * int(period) * m
    if y.size <= keep:
        raise ValueError(f"a capture of {periods} period(s) needs a longer run than {symbols.size} symbols, so that the link settles")
    return T.capture(y[-keep:], m, symbols[: int(period)])
