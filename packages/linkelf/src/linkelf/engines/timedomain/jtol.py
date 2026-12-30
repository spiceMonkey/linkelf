"""Jitter-tolerance runs on the time-domain engine: the ``run`` that :mod:`linkelf.core.analysis.jtol` bisects.

:func:`sj_runner` turns a configured link into ``run(f_hz, amplitude_pp_ui, batch) -> ErrorCount``: the
transmitter gets sinusoidal jitter of that peak-to-peak amplitude and frequency (a
:class:`~linkelf.core.noise.jitter.PeriodicJitter` level added to its ``jitter_extra``), the engine runs
(closed loop when the link has a CDR) for a few jitter periods after a settling time, and the symbol
errors after ``skip_ui`` are returned. Batch ``b`` uses seed ``seed + b`` and the jitter phase
``b`` times the golden angle, the same for every amplitude (common random numbers).

The jitter is injected in edge mode by default: it moves the transmitter's transitions,
as a jitter-tolerance test signal does physically. Pulse mode, which moves each symbol's whole pulse, is
the jitter model of Annex 93A, the slope of the pulse in Eq. (93A-28), and stays an option for comparison with
it. The runner sets the mode on the
transmitter for the sweep, whatever the link was built with, and records it: in the provenance of each run,
as the method ``("sj_injection", mode)``, and as ``run.jitter_mode``, which
:func:`~linkelf.core.analysis.jtol.jtol_point` and :func:`~linkelf.core.analysis.jtol.jtol_sweep` copy into their results.

The transmitter and the sampler must be built with offsets large enough for the largest amplitude
tried (``max_offset_ui`` at least half of it, the sampler's also covering the CDR's lock offset):
the runner checks and refuses rather than clip, and it never changes the transmitter's delay (so the
sampling phase built for the link stays right).
"""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np

from linkelf.blocks.transmitter import JitterDoubleCountWarning
from linkelf.core.noise import jitter as NS
from linkelf.engines.timedomain.engine import TimeDomainEngine
from linkelf.engines.timedomain.error_propagation import PropagationFloor

__all__ = ["sj_runner"]

_GOLDEN = np.pi * (3 - np.sqrt(5))
_SJ_MODES = ("edge", "pulse")


def sj_runner(conf, stimulus, *, tx="tx", sampler=None, periods=4.0, min_symbols=20000, skip_ui=5000,
              seed=0, mode=None, engine=None, jitter_mode="edge", clustered=False):
    """A ``run(f_hz, amplitude_pp_ui, batch)`` for :func:`linkelf.core.analysis.jtol.jtol_point` on a configured link.

    Parameters
    ----------
    conf : ConfiguredLink
    stimulus : Stimulus
    tx : str, default "tx"
        The transmitter that carries the sinusoidal jitter.
    sampler : str, optional
        The sampler whose ``max_offset_ui`` is checked (default: the route target in a closed loop).
    periods : float, default 4
        Jitter periods counted per batch (at least ``min_symbols`` UI).
    min_symbols : int, default 20000
    skip_ui : int, default 5000
        Settling time left out of the count (the loop's response to the jitter switching on).
    seed : int, default 0
    mode : {"open_loop", "closed_loop"}, optional
        Default: closed loop when the link has routes.
    engine : TimeDomainEngine, optional
    jitter_mode : {"edge", "pulse"}, default "edge"
        How the jitter is injected: the transmitter's ``jitter_mode``
        (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_new`), for all of its jitter during the sweep.
        ``"pulse"`` is for comparison with the jitter model of Annex 93A. Edge mode moves the driver's edges, so it is
        refused on a transmitter whose FFE acts on the jittered hold (``jitter_point="symbol"`` with more
        than one tap).

    clustered : bool, default False
        True: the run returns ``(symbol errors, symbols, dispersion, events)``, the count with its measured dispersion
        (``values["error_clustering"]``), so :func:`~linkelf.core.analysis.jtol.ser_trial` widens its interval
        where the errors come in bursts, and with its error events: where a trial holds few of them, or none, and the receiver
        propagates errors, :func:`~linkelf.core.analysis.jtol.jtol_point` takes the link's own dispersion (``run.floor``, measured once a runner without the sinusoid). False: the count alone, errors taken as independent, as every recorded
        tolerance was found; not conservative where the receiver propagates errors.

    Returns
    -------
    callable
        ``run(f_hz, amplitude_pp_ui, batch) -> ErrorCount``; ``run.last`` holds the last Result, with
        ``("sj_injection", jitter_mode)`` in its provenance's ``methods``; ``run.jitter_mode`` the mode; ``run.floor`` the link's
        dispersion for few error events (``clustered``), else None.

    Notes
    -----
    The sinusoid is the test's applied stress, not the transmitter's own jitter counted twice: added beside the transmitter's
    ``jitter_dd_ui`` it gives no :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`.
    """
    if jitter_mode not in _SJ_MODES:
        raise ValueError(f"jitter_mode must be one of {_SJ_MODES}")
    eng = engine or TimeDomainEngine()
    link = conf.link
    base = link.blocks[tx]
    if jitter_mode == "edge" and base.jitter_point == "symbol" and base.ffe_taps.size > 1:
        raise ValueError(f"{tx}: edge mode moves the driver's edges, and with jitter_point='symbol' the FFE acts after "
                         "the hold; use jitter_point='output', or jitter_mode='pulse' for COM's model")
    mode = mode or ("closed_loop" if link.routes else "open_loop")
    smp = sampler or (link.routes[0].target if link.routes else None)
    f_b = 1 / base.timebase.ui_s

    def run(f_hz, amplitude_pp_ui, batch):
        peak = float(amplitude_pp_ui) / 2
        if peak > base.max_offset_ui:
            raise ValueError(f"{tx}: SJ peak {peak:g} UI exceeds max_offset_ui {base.max_offset_ui:g}; build the "
                             "transmitter (and its sampling phase) with a larger max_offset_ui")
        if smp is not None and peak > link.blocks[smp].max_offset_ui:
            raise ValueError(f"{smp}: SJ peak {peak:g} UI exceeds its max_offset_ui")
        tone = NS.PeriodicJitter(((peak, float(f_hz), float(batch) * _GOLDEN),))
        with warnings.catch_warnings():             # the test's applied stress beside the transmitter's A_DD, not its own jitter twice
            warnings.simplefilter("ignore", JitterDoubleCountWarning)
            el = dataclasses.replace(base, jitter_mode=jitter_mode, jitter_extra=tuple(base.jitter_extra) + (tone,))
        if el.delay_samples != base.delay_samples:
            raise ValueError(f"{tx}: build it with jitter (max_offset_ui) so that adding SJ keeps its delay")
        lk = dataclasses.replace(link, blocks=dict(link.blocks, **{tx: el}), routes=list(link.routes),
                                 aggressors=list(link.aggressors))
        n = int(max(periods * f_b / float(f_hz), min_symbols)) + int(skip_ui)
        r = eng.run(dataclasses.replace(conf, link=lk), stimulus, n, mode=mode, seed=int(seed) + int(batch), skip_ui=int(skip_ui))
        methods = r.provenance.methods + (("sj_injection", jitter_mode),)
        run.last = dataclasses.replace(r, provenance=dataclasses.replace(r.provenance, methods=methods))
        count = r.values["errors"]
        if clustered:
            spread = r.values.get("error_clustering")
            if spread is None:
                return count
            return int(count.symbol_errors), int(count.n_symbols), float(spread.dispersion), int(spread.events)
        return count

    run.last = None
    run.jitter_mode = jitter_mode
    run.floor = PropagationFloor(conf, stimulus, engine=eng, mode=mode, seed=int(seed), skip_ui=int(skip_ui)) if clustered else None
    return run
