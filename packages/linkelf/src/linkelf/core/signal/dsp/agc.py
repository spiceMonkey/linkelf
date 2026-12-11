"""The AGC loop: a detector at the ADC's input and a loop in dB that sets the VGA's gain.

The loop is the CDR's (:mod:`linkelf.core.signal.dsp.cdr`) with the level in dB in place of the phase; the
VGA it drives is :mod:`linkelf.core.signal.analog.vga`.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp.cdr import jitter_transfer
from linkelf.core.signal.analog.vga import vga_gain

__all__ = ["AGC_DETECTORS", "AgcLevel", "agc_detector", "Agc", "AgcChunk", "agc_new", "agc_chunk", "agc_gains",
           "AgcSettling", "agc_settling", "agc_transfer"]


#: detectors of :func:`agc_detector`
AGC_DETECTORS = ("rms", "peak", "clip")


# ------------------------------------------------------------------ Live: the AGC loop

class AgcLevel(NamedTuple):
    """One interval's measure: ``level`` (V for "rms" and "peak", a fraction for "clip") and ``error``."""

    level: float
    error: float


def agc_detector(x, detector, target, *, threshold_v=None):
    """Level of one interval of samples at the ADC input, and the error against a target.

    Parameters
    ----------
    x : array_like
        Samples of the interval (V).
    detector : {"rms", "peak", "clip"}
        "rms": the interval's RMS. "peak": its largest |x|. "clip": the fraction of samples beyond
        ``threshold_v``, a clip counter.
    target : float
        The level wanted: V for "rms" and "peak", a probability for "clip".
    threshold_v : float, optional
        "clip" only: the level counted against (the ADC's clip level).

    Returns
    -------
    AgcLevel
        ``error``: for "rms" and "peak" 20 log10(target / level) in dB, the gain step that would put
        the level on target, so a loop with ``kp = 1`` gets there in one update; 0 for an interval with
        no signal. For "clip": 1 - level / target, with 1 meaning no clip at all. The counter's
        slope depends on the signal's tail, so its loop has no known bandwidth, but a loop that
        integrates this error settles where the mean count equals the target, at any update interval.

    Examples
    --------
    >>> a = agc_detector([0.1, -0.1], "rms", 0.2)
    >>> round(a.level, 6), round(a.error, 3)
    (0.1, 6.021)
    >>> agc_detector([0.1, 0.5, -0.9, 0.2], "peak", 0.9).error
    0.0
    >>> agc_detector([0.1, 0.5, -0.9, 0.2], "clip", 0.5, threshold_v=0.4)
    AgcLevel(level=0.5, error=0.0)
    """
    v = np.abs(np.asarray(x, dtype=float))
    if detector == "clip":
        if threshold_v is None:
            raise ValueError("the clip detector needs threshold_v")
        level = float(np.mean(v > float(threshold_v))) if v.size else 0.0
        return AgcLevel(level, 1.0 - level / float(target))
    if detector == "rms":
        level = float(np.sqrt(np.mean(v * v))) if v.size else 0.0
    elif detector == "peak":
        level = float(np.max(v)) if v.size else 0.0
    else:
        raise ValueError(f"detector must be one of {AGC_DETECTORS}")
    return AgcLevel(level, 20 * float(np.log10(float(target) / level)) if level > 0 else 0.0)


class Agc(NamedTuple):
    """State of an AGC: settings, the loop in dB, the samples of the interval in progress, and the gains
    scheduled for the VGA.

    ``gain_db``: the loop's gain before rounding; ``schedule``: ``((apply_from_ui, gain_db), ...)``, the
    realized gain from each index on; ``gains_next``: the next UI :func:`agc_gains` hands out;
    ``next_update``: the absolute UI of the next update; ``values`` hold the samples of UIs
    ``values_start`` on."""

    detector: str
    target: float
    threshold_v: float | None
    kp: float
    ki: float
    update_ui: int
    latency_ui: int
    min_db: float
    max_db: float
    step_db: float
    freeze_ui: int | None
    gain_db: float
    integral_db: float
    next_update: int
    values: np.ndarray
    values_start: int
    schedule: tuple
    gains_next: int


class AgcChunk(NamedTuple):
    """``updates``: one row per loop update done in the call, ``(ui, level, error, requested_db,
    gain_db)`` (``ui``: the update's symbol index n U; ``gain_db``, realized, applies from
    ``ui + latency_ui``)."""

    updates: np.ndarray
    state: Agc


def agc_new(detector="rms", *, target, kp, ki=0.0, update_ui=1024, latency_ui=0, threshold_v=None, gain0_db=0.0,
            min_db=-np.inf, max_db=np.inf, step_db=0.0, freeze_ui=None):
    """An AGC at its initial gain, before any update.

    Parameters
    ----------
    detector : {"rms", "peak", "clip"}, default "rms"
        See :func:`agc_detector`.
    target : float
        V for "rms" and "peak", a clip probability for "clip".
    kp, ki : float
        Proportional and integral gains per update, on the error. ``ki=0``: a first-order loop (the
        gain is the integrator of the error), with no steady error on a level step. In dB per dB for
        "rms" and "peak" (:func:`~linkelf.core.signal.dsp.cdr.loop_gains` designs them for a bandwidth,
        :func:`agc_settling` shows the settling); in dB per unit of error for "clip".
    update_ui : int, default 1024
        Update interval U in UI; updates happen at absolute symbol indices n U.
    latency_ui : int, default 0
        Declared latency L: the gain of update n applies from UI n U + L.
    threshold_v : float, optional
        Level the "clip" detector counts against.
    gain0_db : float, default 0
        Gain before the first update takes effect.
    min_db, max_db, step_db : float
        The VGA's knobs (:func:`~linkelf.core.signal.analog.vga.vga_gain`). At a limit the loop's integrator stops, so it does not wind up.
    freeze_ui : int, optional
        A mode schedule: from this symbol index on the loop is Fixed at the gain it has
        reached; the detector still reports, the gain stays.

    Returns
    -------
    Agc

    Examples
    --------
    >>> st = agc_new(target=0.2, kp=0.5, update_ui=4, latency_ui=2, gain0_db=3.0)
    >>> first, g, st = agc_gains(st)
    >>> first, g.tolist()                         # known until the first update (UI 4) takes effect
    (0, [3.0, 3.0, 3.0, 3.0, 3.0, 3.0])
    """
    if detector not in AGC_DETECTORS:
        raise ValueError(f"detector must be one of {AGC_DETECTORS}")
    if int(update_ui) < 1 or int(latency_ui) < 0:
        raise ValueError("update_ui must be >= 1, latency_ui >= 0")
    if not target > 0:
        raise ValueError("target must be positive")
    if detector == "clip" and not (threshold_v is not None and threshold_v > 0 and target < 1):
        raise ValueError("the clip detector needs threshold_v > 0 and a target probability below 1")
    g0 = vga_gain(gain0_db, min_db=min_db, max_db=max_db, step_db=step_db).gain_db
    return Agc(detector, float(target), threshold_v, float(kp), float(ki), int(update_ui), int(latency_ui),
               float(min_db), float(max_db), float(step_db), freeze_ui, float(g0), 0.0, int(update_ui), np.zeros(0), 0,
               ((0, float(g0)),), 0)


def agc_chunk(state, x, first_ui):
    """Add samples at the detector and run every update they complete.

    Parameters
    ----------
    state : Agc
    x : array_like
        Samples of UIs ``first_ui`` ...
    first_ui : int
        Absolute index of ``x[0]``, the next one after the previous call (the first call starts at 0).

    Returns
    -------
    AgcChunk

    Examples
    --------
    A level 6 dB under target and ``kp = 0.5`` asks for half of that, over two updates of a constant
    input (the input does not follow the gain here):

    >>> r = agc_chunk(agc_new(target=0.2, kp=0.5, update_ui=2), [0.1, 0.1, 0.1, 0.1], 0)
    >>> r.updates[:, [0, 2, 4]].round(3).tolist()                    # (ui, error dB, gain dB)
    [[2.0, 6.021, 3.01], [4.0, 6.021, 6.021]]
    """
    x = np.asarray(x, dtype=float).ravel()
    end = state.values_start + state.values.size
    if x.size and int(first_ui) != end:
        raise ValueError(f"samples must continue at UI {end}, not {first_ui}")
    buf = np.r_[state.values, x]
    start = state.values_start
    gain, integ, nxt = state.gain_db, state.integral_db, state.next_update
    U = state.update_ui
    sched = list(state.schedule)
    rows = []
    while start + buf.size >= nxt:
        seg = buf[nxt - U - start: nxt - start]
        m = agc_detector(seg, state.detector, state.target, threshold_v=state.threshold_v)
        if state.freeze_ui is None or nxt < state.freeze_ui:
            step = integ + state.ki * m.error
            want = gain + state.kp * m.error + step
            held = vga_gain(want, min_db=state.min_db, max_db=state.max_db)
            integ = integ if held.limited else step                       # no wind-up at a limit
            gain = held.gain_db
        applied = vga_gain(gain, min_db=state.min_db, max_db=state.max_db, step_db=state.step_db).gain_db
        sched.append((nxt + state.latency_ui, applied))
        rows.append((nxt, m.level, m.error, gain, applied))
        buf, start = buf[nxt - start:], nxt
        nxt += U
    new = state._replace(gain_db=gain, integral_db=integ, next_update=nxt, values=buf, values_start=start,
                         schedule=tuple(sched))
    return AgcChunk(np.array(rows, dtype=float).reshape(-1, 5), new)


def agc_gains(state, max_ui=None):
    """The gains the AGC has decided and not handed out yet.

    Parameters
    ----------
    state : Agc
    max_ui : int, optional
        Hand out at most this many.

    Returns
    -------
    tuple
        ``(first_ui, gains_db, state)``: the realized gains of UIs ``first_ui`` .. (one per UI), up to
        the UI before the next update takes effect (``next_update + latency_ui``).
    """
    stop = state.next_update + state.latency_ui
    if max_ui is not None:
        stop = min(stop, state.gains_next + int(max_ui))
    first = state.gains_next
    n = max(stop - first, 0)
    starts = np.array([s for s, _ in state.schedule])
    values = np.array([v for _, v in state.schedule])
    idx = np.searchsorted(starts, first + np.arange(n), side="right") - 1
    gains = values[idx] if n else np.zeros(0)
    keep = max(int(np.searchsorted(starts, first + n - 1 if n else first, side="right")) - 1, 0)
    return first, gains, state._replace(schedule=state.schedule[keep:], gains_next=first + n)


class AgcSettling(NamedTuple):
    """``ui``: the update indices n U; ``gain_db``: the gain after each update, relative to the start."""

    ui: np.ndarray
    gain_db: np.ndarray


def agc_settling(step_db, kp, ki, update_ui, latency_ui=0, n_updates=64):
    """The linear model of a level loop: its response to a level step, update by update.

    The error at update n is ``step_db`` minus the gain in force during the interval just ended. With
    L = q U + r (0 <= r < U), the first r UIs of that interval have the gain of update n - 2 - q and
    the rest that of update n - 1 - q, so the interval's level in dB is their weighted mean. That is exact
    for r = 0 on a signal of constant level, and first order in the gain step otherwise (the "rms"
    detector means power, not dB). The first order case has e_n = (1 - kp)^n ``step_db`` with no
    latency.

    Parameters
    ----------
    step_db : float
        Level error at the start (target minus level, dB).
    kp, ki, update_ui, latency_ui : as :func:`agc_new`
    n_updates : int

    Returns
    -------
    AgcSettling

    Examples
    --------
    >>> s = agc_settling(6.0, 0.5, 0.0, 16, n_updates=4)
    >>> s.ui.tolist(), s.gain_db.tolist()
    ([16, 32, 48, 64], [3.0, 4.5, 5.25, 5.625])
    """
    U, L = int(update_ui), int(latency_ui)
    q, r = L // U, L % U
    a = r / U
    g = np.zeros(int(n_updates) + 1)                                      # g[n]: after update n; g[0] = 0
    at = lambda n: g[n] if n >= 0 else 0.0                                # noqa: E731
    gain = integ = 0.0
    for n in range(1, int(n_updates) + 1):
        err = float(step_db) - (a * at(n - 2 - q) + (1 - a) * at(n - 1 - q))
        integ += ki * err
        gain += kp * err + integ
        g[n] = gain
    return AgcSettling(U * np.arange(1, int(n_updates) + 1), g[1:])


def agc_transfer(f_hz, f_baud_hz, kp, ki, update_ui, latency_ui=0):
    """The gain's response to a sinusoidal level modulation, G / (-level), both in dB.

    The loop has the structure of the CDR's: the gain in dB takes the place of the phase, and the opposite
    of the input level the place of the data's timing, so this is
    :func:`~linkelf.core.signal.dsp.cdr.jitter_transfer`, exact in steady state for small modulation.

    Parameters
    ----------
    f_hz : array_like
    f_baud_hz : float
    kp, ki, update_ui, latency_ui : as :func:`agc_new`

    Returns
    -------
    numpy.ndarray
        Complex H(f); 1 - H is what the loop leaves of the modulation at the ADC.

    Examples
    --------
    >>> np.abs(agc_transfer([1e3, 1e8], 1e10, 0.05, 0.0, 8)).round(3).tolist()
    [1.0, 0.1]
    """
    return jitter_transfer(f_hz, f_baud_hz, kp, ki, update_ui, latency_ui)
