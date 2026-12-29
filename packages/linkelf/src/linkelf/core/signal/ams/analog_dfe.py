"""The analog decision feedback equalizer at its system level: its feedback's own pulse response at the slicer.

An analog DFE subtracts its feedback at a summing node before the slicer's comparators. Each tap's feedback is a current, set by a
tap DAC and switched by a latched decision; it reaches the summer some time after the clock edge that latched the decision (the
latch's clock-to-Q and the tap DAC's own delay, ``delay_ui``), and the summer's node follows it with its own step response G(t)
(:func:`summer_step`): one pole of time constant tau, ``1 - exp(-t / tau)``; two coincident poles, ``1 - (1 + t / tau) exp(-t /
tau)``; or a summer that integrates its current over a window W ending at the sampling instant, ``min(t / W, 1)``. Each analog limit
is a behavioural parameter here; the summer's circuit, derived from the same settling, is
:mod:`linkelf.core.signal.analog.summer_circuit`'s.

**The feedback's pulse response** (the residue is the feedback's own pulse
response read at the slicer's instants). One decision drives a tap for one UI, so the feedback it leaves at the slicer's instants is

    p[m] = G(m + a - L) - G(m - 1 + a - L),    m = 1, 2, ...

in UI, with L the tap's launch after the clock edge of its decision and a the instant read (0 the data sample, -1/2 the edge sample
half a UI before it). Tap j's p is column j of the shares a solve takes (:class:`~linkelf.core.signal.dsp.basis.DfeBasis`,
:func:`feedback_shares`): the share that lands on its own post-cursor is its settled share, and what lands on the later ones is its
residue. The ideal feedback (no delay, no pole) is one impulse on its own post-cursor, the identity. The share is linear in the
taps, so both engines take it: the walk as the post-cursors it cancels, the time domain as a DFE whose taps are the shares times
the taps.

**Known answers.** One pole, the feedback launched ``delay_ui`` into the UI, leaves ``alpha T = (1 - delay_ui) T`` to settle in
``n_tau = alpha T / tau`` time constants, a settled share ``1 - exp(-n_tau)`` and a residue of ``exp(-n_tau)``: 4.98 % at n_tau = 3
(Thakkar, UCB/EECS-2014-189, Eq. 2.7, p. 32: 3 time constants in half the UI, his "95 % settling";
UCB/EECS-2016-178, footnote 29, p. 109: the tap made up by 1 / (1 - exp(-N_tau))). Two coincident poles leave ``(1 + n_tau)
exp(-n_tau)``, 19.9 % at n_tau = 3 (a cascode summer's two poles, Thakkar, p. 36). An integrating summer of a half-UI window
whose feedback arrives T_d into it weighs the tap ``1 - T_d / (T / 2)`` and leaves the rest on the next post-cursor (Thakkar, p. 93:
tap 1 sized up by 1 / (1 - T_SA2 / (UI / 2))).

**The launch of each tap** (:func:`feedback_launch`). Direct feedback: each tap driven by its own latch of a shift register clocked
by the sampling clock, so tap j (from 1) of the decision at clock edge k launches at edge k + j - 1, ``delay_ui`` after it. Tap 1's
loop closes only if ``delay_ui`` is below 1 UI (UCB/EECS-2016-178, Eq. 3.1, p. 52: T_ckq + T_setup + T_settle < 1 UI): at 1 UI or
more it is refused. Loop-unrolled (speculative) first tap: a comparator set for each level the previous decision may take, at the
thresholds shifted by the tap times that level, the previous decision choosing one through a multiplexer; so tap 1 is exact (it is
no feedback, nothing settles) and costs the comparators. Tap 2 then waits for the multiplexer: driven from its output it launches
``delay_ui + mux_delay_ui`` after its decision's edge and must land by the second post-cursor (UCB/EECS-2016-178, Eq. 3.3, p. 54:
T_ckq + T_setup + T_settle + T_d,MX < 2 UI), refused at 2 UI or more; taps 3 on launch one UI apart after it. ``mux_delay_ui`` None:
tap 2 retimed by the next edge, launching as the direct form's tap 2 (a delay of 1 UI). A tap 2 that leaves the multiplexer before
the next sample lands partly on the first post-cursor, and its column in the shares says so.

**The clock's jitter** (counted once, each block adding only its own). The feedback launches at one jittered clock
edge and is read at another, so each share moves with the offsets of the edges it spans: about ``(1 - s) sigma_period / tau`` for
tap 1's settled share s under one pole. The time domain runs the feedback in continuous time from the edges the sampler took
(:func:`feedback_taps_per_ui`); the walk takes it to first order as a Gaussian for a jitter white from UI to UI
(:func:`feedback_jitter_var`). A loop-unrolled first tap has none: it is exact at any instant. The jitter is the sampler's (the
recovered clock's at the slicer), which the slicer, the latches and their feedback share; nothing here restates it.

**The decision** (:func:`summer_decide`): per UI, the summer's output is its input less the feedback of the decisions fed back (taps
constant, or per UI under jitter), plus the summer's own noise (given by the caller, drawn per UI), clipped to the summer's linear
range where one is given; the comparators decide it (an offset per comparator in each interleaved group, and,
loop-unrolled, in each comparator set, the set the previous decision chooses; a fair coin within the minimum overdrive). With none of
these it decides as :func:`~linkelf.core.signal.dsp.detection.dfe_chunk`, to the bit.
"""

from __future__ import annotations

from bisect import bisect_right
from typing import NamedTuple

import numpy as np

__all__ = ["FEEDBACK_TOLERANCE", "MAX_FEEDBACK_UI", "FeedbackTiming", "FeedbackLaunch", "summer_step", "summer_slope", "feedback_launch",
           "feedback_shares", "feedback_taps_per_ui", "feedback_jitter_var", "SummerChunk", "summer_decide"]

#: the share of a tap's feedback that a pulse response may leave past its last post-cursor (each engine reads the same rows)
FEEDBACK_TOLERANCE = 1e-9

#: the most post-cursors a feedback's pulse response is read over; a summer slower than that is refused
MAX_FEEDBACK_UI = 256


class FeedbackTiming(NamedTuple):
    """An analog DFE's feedback in time, in UI (:mod:`linkelf.core.signal.ams.analog_dfe`).

    Attributes
    ----------
    delay_ui : float, default 0
        From the clock edge that latches a decision to its feedback's arrival at the summer: the latch's clock-to-Q and the tap
        DAC's delay. Below 1 for a direct first tap.
    tau_ui : float, default 0
        The summer node's time constant (one pole, or each of two coincident poles); 0: none.
    poles : {1, 2}, default 1
        One pole, or two coincident poles of ``tau_ui`` each.
    window_ui : float, default 0
        An integrating summer's window, ending at the sampling instant, at most 1 UI; 0: not integrating. Not with ``tau_ui``.
    unrolled : bool, default False
        A loop-unrolled (speculative) first tap: exact, no feedback.
    mux_delay_ui : float, optional
        Unrolled only: the multiplexer's delay, tap 2 launching ``delay_ui + mux_delay_ui`` after its decision's edge. None: tap 2
        retimed by the next edge (as 1).
    """

    delay_ui: float = 0.0
    tau_ui: float = 0.0
    poles: int = 1
    window_ui: float = 0.0
    unrolled: bool = False
    mux_delay_ui: float | None = None

    @property
    def ideal(self) -> bool:
        """Whether this is the ideal feedback: launched at the edge, no pole, no window, not unrolled (the identity's shares)."""
        return self.delay_ui == 0.0 and self.tau_ui == 0.0 and self.window_ui == 0.0 and not self.unrolled


class FeedbackLaunch(NamedTuple):
    """When each tap launches (:func:`feedback_launch`): tap j's feedback of the decision at clock edge k leaves the latch at edge
    ``k + edge[j]`` and reaches the summer ``delay_ui[j]`` after it; ``exact[j]``: a loop-unrolled tap, no feedback."""

    edge: np.ndarray
    delay_ui: np.ndarray
    exact: np.ndarray


def _form(tau_ui, poles, window_ui):
    tau, w = float(tau_ui), float(window_ui)
    if not (np.isfinite(tau) and tau >= 0.0 and np.isfinite(w) and 0.0 <= w <= 1.0):
        raise ValueError(f"a summer's time constant is 0 or more and its window from 0 to 1 UI, not tau_ui={tau_ui!r}, window_ui={window_ui!r}")
    if tau > 0.0 and w > 0.0:
        raise ValueError("a summer has a time constant (tau_ui) or integrates over a window (window_ui), not both")
    if int(poles) not in (1, 2):
        raise ValueError(f"a summer has one pole or two coincident poles, not poles={poles!r}")
    return tau, int(poles), w


def summer_step(t_ui, *, tau_ui=0.0, poles=1, window_ui=0.0) -> np.ndarray:
    """G(t): the summer's output ``t_ui`` after a unit step of its feedback current, 0 before it and 1 when settled.

    Parameters
    ----------
    t_ui : array_like
        Time since the step, UI.
    tau_ui, poles, window_ui
        The summer (:class:`FeedbackTiming`): no pole and no window is the ideal step, 0 up to t = 0 and 1 after.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    One pole three time constants on, two poles, and a half-UI integrator a quarter UI on:

    >>> round(float(summer_step(3.0, tau_ui=1.0)), 6), round(float(summer_step(3.0, tau_ui=1.0, poles=2)), 6)
    (0.950213, 0.800852)
    >>> float(summer_step(0.25, window_ui=0.5)), summer_step([0.0, 1e-12]).tolist()
    (0.5, [0.0, 1.0])
    """
    tau, n, w = _form(tau_ui, poles, window_ui)
    t = np.asarray(t_ui, dtype=float)
    if w > 0.0:
        return np.clip(t / w, 0.0, 1.0)
    if tau == 0.0:
        return (t > 0.0).astype(float)
    x = np.maximum(t, 0.0) / tau
    e = np.exp(-x)
    g = 1.0 - e if n == 1 else 1.0 - (1.0 + x) * e
    return np.where(t > 0.0, g, 0.0)


def summer_slope(t_ui, *, tau_ui=0.0, poles=1, window_ui=0.0) -> np.ndarray:
    """dG/dt, per UI: the summer's impulse response (0 for the ideal step, whose jitter moves nothing).

    Examples
    --------
    >>> round(float(summer_slope(1.0, tau_ui=0.5)), 6), float(summer_slope(0.2, window_ui=0.5)), float(summer_slope(0.2))
    (0.270671, 2.0, 0.0)
    """
    tau, n, w = _form(tau_ui, poles, window_ui)
    t = np.asarray(t_ui, dtype=float)
    if w > 0.0:
        return np.where((t > 0.0) & (t < w), 1.0 / w, 0.0)
    if tau == 0.0:
        return np.zeros(t.shape)
    x = np.maximum(t, 0.0) / tau
    g = np.exp(-x) / tau if n == 1 else x * np.exp(-x) / tau
    return np.where(t > 0.0, g, 0.0)


def feedback_launch(timing: FeedbackTiming, n_taps: int) -> FeedbackLaunch:
    """When each of ``n_taps`` taps launches, or the reason a tap's loop does not close.

    Parameters
    ----------
    timing : FeedbackTiming
    n_taps : int

    Returns
    -------
    FeedbackLaunch

    Raises
    ------
    ValueError
        A delay not finite or below 0; a direct first tap launched 1 UI or more after its edge (UCB/EECS-2016-178, Eq. 3.1, p. 52); a
        loop-unrolled tap 2 launched 2 UI or more after its decision's edge (Eq. 3.3, p. 54); a multiplexer's delay without an
        unrolled tap.

    Examples
    --------
    >>> f = feedback_launch(FeedbackTiming(delay_ui=0.3), 3)
    >>> f.edge.tolist(), f.delay_ui.tolist(), f.exact.tolist()
    ([0, 1, 2], [0.3, 0.3, 0.3], [False, False, False])
    >>> u = feedback_launch(FeedbackTiming(delay_ui=0.3, unrolled=True, mux_delay_ui=0.8), 3)
    >>> u.edge.tolist(), [round(v, 6) for v in u.delay_ui.tolist()], u.exact.tolist()
    ([0, 0, 1], [0.0, 1.1, 1.1], [True, False, False])
    """
    d = float(timing.delay_ui)
    n = int(n_taps)
    if not (np.isfinite(d) and d >= 0.0):
        raise ValueError(f"a feedback's delay is 0 or more, not {timing.delay_ui!r}")
    if timing.mux_delay_ui is not None and not timing.unrolled:
        raise ValueError("a multiplexer's delay (mux_delay_ui) is the loop-unrolled first tap's; give unrolled=True or no mux_delay_ui")
    edge, delay, exact = np.arange(n), np.full(n, d), np.zeros(n, dtype=bool)
    if not timing.unrolled:
        if n and d >= 1.0:
            raise ValueError(f"the first tap's loop does not close: its feedback arrives {d:g} UI after the edge that latches its "
                             "decision, at or after the next sample (the latch's clock-to-Q and the tap DAC's delay must leave the summer "
                             "time to settle within 1 UI; UCB/EECS-2016-178, Eq. 3.1, p. 52); unroll it (unrolled=True) or shorten the delay")
        return FeedbackLaunch(edge, delay, exact)
    mux = 1.0 if timing.mux_delay_ui is None else float(timing.mux_delay_ui)
    if not (np.isfinite(mux) and mux >= 0.0):
        raise ValueError(f"a multiplexer's delay is 0 or more, not {timing.mux_delay_ui!r}")
    if n >= 2 and d + mux >= 2.0:
        raise ValueError(f"the second tap's loop does not close behind the loop-unrolled first tap: its feedback arrives {d + mux:g} UI "
                         "after its decision's edge (the feedback's delay and the multiplexer's), at or after its own post-cursor "
                         "(UCB/EECS-2016-178, Eq. 3.3, p. 54: within 2 UI)")
    exact[:1] = True
    edge = np.r_[0, np.arange(max(n - 1, 0))][:n]
    delay = np.r_[0.0, np.full(max(n - 1, 0), d + mux)][:n]
    return FeedbackLaunch(edge.astype(int), delay, exact)


def _rows(timing, launch, at_ui, tolerance) -> int:
    """The post-cursors a pulse response reads: past them, every tap leaves at most ``tolerance`` of its feedback."""
    lead = launch.edge + launch.delay_ui
    if not lead.size:
        return 0
    n = int(lead.size)
    tail = lambda m: 1.0 - summer_step(m + at_ui - lead[~launch.exact], tau_ui=timing.tau_ui, poles=timing.poles,  # noqa: E731
                                        window_ui=timing.window_ui)
    m = n
    while m <= MAX_FEEDBACK_UI:
        if not np.any(~launch.exact) or float(np.max(tail(m))) <= tolerance:
            return m
        m += 1
    raise ValueError(f"the summer leaves more than {tolerance:g} of its feedback past {MAX_FEEDBACK_UI} UI (tau_ui={timing.tau_ui:g}, "
                     f"{timing.poles} pole(s)): a summer that slow is not a DFE's")


def feedback_shares(timing: FeedbackTiming, n_taps: int, *, at_ui: float = 0.0, tolerance: float = FEEDBACK_TOLERANCE,
                    n_rows: int | None = None) -> np.ndarray:
    """The feedback's pulse response at the slicer's instants, per unit tap: ``A[m - 1, j]`` tap j's share at post-cursor m.

    Parameters
    ----------
    timing : FeedbackTiming
    n_taps : int
    at_ui : float, default 0
        The instant read, from the data sample: 0 the data sample, -0.5 the edge sample before it. A loop-unrolled tap is exact at
        either: at the edge, the comparator set its previous decision chooses (the block's speculative edges; its physical edges,
        the default, carry no tap 1 at all).
    tolerance : float, default :data:`FEEDBACK_TOLERANCE`
        The rows run until each tap leaves at most this of its feedback past the last (at least ``n_taps`` rows).
    n_rows : int, optional
        Read this many rows instead.

    Returns
    -------
    numpy.ndarray
        Shape (n_rows, n_taps). The ideal feedback's is the identity, to the bit.

    Raises
    ------
    ValueError
        :func:`feedback_launch`'s; a summer that leaves more than ``tolerance`` past :data:`MAX_FEEDBACK_UI` UI.

    Examples
    --------
    One pole three time constants from launch to sample: 4.98 % of the tap lands on the next post-cursor and later, decaying by
    exp(-1 / tau) per UI:

    >>> a = feedback_shares(FeedbackTiming(delay_ui=0.4, tau_ui=0.2), 1)
    >>> round(float(a[0, 0]), 4), round(float(a[1:, 0].sum()), 4), a.shape
    (0.9502, 0.0498, (5, 1))
    >>> feedback_shares(FeedbackTiming(), 2).tolist()
    [[1.0, 0.0], [0.0, 1.0]]
    """
    launch = feedback_launch(timing, n_taps)
    rows = _rows(timing, launch, float(at_ui), float(tolerance)) if n_rows is None else int(n_rows)
    m = np.arange(1, rows + 1)[:, None]
    lead = (launch.edge + launch.delay_ui)[None, :]
    form = dict(tau_ui=timing.tau_ui, poles=timing.poles, window_ui=timing.window_ui)
    a = summer_step(m + at_ui - lead, **form) - summer_step(m - 1 + at_ui - lead, **form)
    if np.any(launch.exact):
        a[:, launch.exact] = 0.0
        if rows:
            a[0, launch.exact] = 1.0
    return a


def feedback_taps_per_ui(timing: FeedbackTiming, taps, tau_ui, n: int, *, history: int, n_rows: int, at_ui: float = 0.0,
                         tau_read_ui=None) -> np.ndarray:
    """The feedback's taps per UI under the clock's jitter: ``C[k, m - 1]`` what the decision m UI before UI k subtracts at its
    reading instant, per unit level, every tap's pulse launched and read at the jittered edges.

    Tap j's feedback of the decision at edge i launches at ``i + edge[j] + tau[i + edge[j]] + delay[j]`` and gives way to the next
    decision's at ``i + 1 + edge[j] + tau[i + 1 + edge[j]] + delay[j]``; it is read at ``k + at_ui + tau_read[k]``. With every offset
    0 this is :func:`feedback_shares` times the taps.

    Parameters
    ----------
    timing : FeedbackTiming
    taps : array_like
        The taps applied (a tap DAC's realized taps), one per tap.
    tau_ui : array_like
        The clock's offsets, UI, of UIs ``k0 - history`` .. ``k0 + n`` (``history + n + 1`` values; the last is the next UI's,
        whose launch no reading in the range reaches unless the summer reads ahead of its own edge, so any value serves), k0 the
        first UI read.
    n : int
        UIs read.
    history : int
        Offsets given before the first UI read: at least ``n_rows``.
    n_rows : int
        Post-cursors (the feedback's span).
    at_ui : float, default 0
        As :func:`feedback_shares`'s.
    tau_read_ui : array_like, optional
        The reading instants' offsets of the ``n`` UIs read; None: the clock's own (``tau_ui[history:history + n]``).

    Returns
    -------
    numpy.ndarray
        Shape (n, n_rows).

    Examples
    --------
    With no jitter, the shares times the taps in every row:

    >>> t = FeedbackTiming(delay_ui=0.3, tau_ui=0.25)
    >>> c = feedback_taps_per_ui(t, [0.5], np.zeros(9), 4, history=4, n_rows=4)
    >>> bool(np.allclose(c, 0.5 * feedback_shares(t, 1, n_rows=4)[:, 0]))
    True
    """
    b = np.asarray(taps, dtype=float).ravel()
    launch = feedback_launch(timing, b.size)
    tau = np.asarray(tau_ui, dtype=float).ravel()
    h, n, rows = int(history), int(n), int(n_rows)
    if h < rows:
        raise ValueError(f"the feedback's {rows} post-cursors need {rows} offsets before the first UI read, not {h}")
    if tau.size < h + n + 1:
        raise ValueError(f"{h + n + 1} offsets are needed (history {h}, {n} UIs and the next), not {tau.size}")
    read = tau[h:h + n] if tau_read_ui is None else np.asarray(tau_read_ui, dtype=float).ravel()
    k = np.arange(n)[:, None]
    m = np.arange(1, rows + 1)[None, :]
    form = dict(tau_ui=timing.tau_ui, poles=timing.poles, window_ui=timing.window_ui)
    out = np.zeros((n, rows))
    top = tau.size - 1
    for j in range(b.size):
        if launch.exact[j]:
            if rows:
                out[:, 0] += b[j]
            continue
        if b[j] == 0.0:
            continue
        e, d = int(launch.edge[j]), float(launch.delay_ui[j])
        start = np.minimum(h + k - m + e, top)                      # the launch edge's offset, and the next decision's
        stop = np.minimum(start + 1, top)
        lead = m + at_ui - e - d
        out += b[j] * (summer_step(lead + read[:, None] - tau[start], **form)
                       - summer_step(lead - 1 + read[:, None] - tau[stop], **form))
    return out


def feedback_jitter_var(timing: FeedbackTiming, taps, levels_v, sigma_ui: float, *, n_rows: int, at_ui: float = 0.0) -> float:
    """The variance at the slicer, V^2, of the feedback's move under a clock jitter white from UI to UI of ``sigma_ui`` RMS, to first
    order: each edge's offset moves the launch it times and the reading it times (:func:`feedback_taps_per_ui`'s instants), the
    decisions equiprobable over ``levels_v`` and independent of the jitter.

    With ``D[m, r]`` the derivative of the post-cursor m share (times the taps) by the offset r UI before the reading, the variance
    is ``sigma^2 sum_r E[(sum_m a_m D[m, r])^2]``, the a_m independent levels: ``E[a^2] sum_m D^2 + E[a]^2 ((sum_m D)^2 - sum_m D^2)``
    for each r. One tap whose feedback has settled by the second reading: ``4 sigma^2 var(a) (b g)^2``, g the summer's slope at the
    reading (``(1 - s) / tau`` for one pole's settled share s): the step between two decisions (variance ``2 var(a) b^2``) read on its
    slope across the period between its edge and the sample's (variance ``2 sigma^2``).

    Parameters
    ----------
    timing : FeedbackTiming
    taps : array_like
        The taps applied.
    levels_v : array_like
        The levels fed back, V.
    sigma_ui : float
        The clock's random jitter per edge, UI RMS.
    n_rows : int
        The feedback's post-cursors.
    at_ui : float, default 0

    Returns
    -------
    float

    Examples
    --------
    >>> t = FeedbackTiming(delay_ui=0.4, tau_ui=0.2)
    >>> v = feedback_jitter_var(t, [0.5], [-1.0, 1.0], 0.01, n_rows=5)
    >>> g = float(summer_slope(0.6, tau_ui=0.2))
    >>> round(v / (4 * 0.01 ** 2 * (0.5 * g) ** 2), 2)          # the step's tail at the next reading takes a little
    1.0
    """
    b = np.asarray(taps, dtype=float).ravel()
    launch = feedback_launch(timing, b.size)
    rows = int(n_rows)
    form = dict(tau_ui=timing.tau_ui, poles=timing.poles, window_ui=timing.window_ui)
    d = np.zeros((rows, rows + 2))                                   # D[m - 1, r]: r UIs before the reading
    for j in range(b.size):
        if launch.exact[j] or b[j] == 0.0:
            continue
        e, dl = int(launch.edge[j]), float(launch.delay_ui[j])
        for m in range(1, rows + 1):
            a = m + at_ui - e - dl
            g1 = float(summer_slope(a, **form))
            g2 = float(summer_slope(a - 1.0, **form))
            d[m - 1, 0] += b[j] * (g1 - g2)                            # the reading's own offset
            r1, r2 = m - e, m - 1 - e                                  # the launch's edge, the next decision's
            if 0 <= r1 < d.shape[1]:
                d[m - 1, r1] -= b[j] * g1
            if 0 <= r2 < d.shape[1]:
                d[m - 1, r2] += b[j] * g2
    lv = np.asarray(levels_v, dtype=float).ravel()
    p2, mu = float(np.mean(lv ** 2)), float(np.mean(lv))
    sq, s = np.sum(d ** 2, axis=0), np.sum(d, axis=0)
    return float(sigma_ui) ** 2 * float(np.sum(p2 * sq + mu ** 2 * (s ** 2 - sq)))


class SummerChunk(NamedTuple):
    """One stretch of :func:`summer_decide`: the summer's output (the slicer's input), the decisions, what each UI fed back (a symbol,
    -1 for nothing), and the levels fed back since, the most recent first (the next call's ``history_v``)."""

    slicer_in: np.ndarray
    symbols: np.ndarray
    fed: np.ndarray
    history_v: np.ndarray


def summer_decide(x, first_ui: int, history_v, levels_v, thresholds_v, *, taps=None, taps_ui=None, fed=None, offsets_v=None,
                  branches: bool = False, previous: int = 0, coins=None, min_overdrive_v: float = 0.0, range_v: float | None = None
                  ) -> SummerChunk:
    """Decide one stretch at the summer: per UI the input less the feedback of the levels fed back, clipped to the summer's range,
    decided by the comparators.

    Parameters
    ----------
    x : array_like
        The summer's input, one per UI, its own noise already in it.
    first_ui : int
        The UI of ``x[0]``, which sets each sample's interleaved group.
    history_v : array_like
        The levels fed back before ``x[0]``, the most recent first; its length is the feedback's span.
    levels_v, thresholds_v : array_like
        The slicer's levels and its thresholds (between them).
    taps : array_like, optional
        The feedback per post-cursor, constant (the shares times the taps), as long as ``history_v``.
    taps_ui : array_like, optional
        Per UI instead (:func:`feedback_taps_per_ui`), shape (len(x), len(history_v)).
    fed : array_like of int, optional
        What each UI feeds back: -2 its decision, -1 nothing, a symbol to feed that one (data-aided). None: every decision.
    offsets_v : array_like, optional
        The comparators' offsets, shape (n_groups, n_sets, n_thresholds): UI k in group ``k mod n_groups``; ``n_sets`` 1, or, with
        ``branches``, one per level, the set the previous UI's fed symbol chooses (a loop-unrolled first tap).
    branches : bool, default False
    previous : int, default 0
        The symbol fed back the UI before ``x[0]`` (the set a loop-unrolled tap chooses first).
    coins : array_like, optional
        0 or 1 per UI and comparator, for a minimum overdrive.
    min_overdrive_v : float, default 0
    range_v : float, optional
        The summer's linear range: its output clipped to +-this.

    Returns
    -------
    SummerChunk

    Examples
    --------
    With a constant feedback and no comparator's offset, the DFE's decisions:

    >>> from linkelf.core.signal.dsp.detection import dfe_chunk, dfe_new
    >>> a = np.array([1.0, -1.0, -1.0, 1.0])
    >>> x = a + 0.4 * np.r_[0.0, a[:-1]]
    >>> r = summer_decide(x, 0, [0.0], [-1.0, 1.0], [0.0], taps=[0.4])
    >>> r.symbols.tolist() == dfe_chunk(dfe_new([0.4], [-1.0, 1.0]), x).symbols.tolist(), r.slicer_in.round(12).tolist()
    (True, [1.0, -1.0, -1.0, 1.0])
    """
    x = np.asarray(x, dtype=float).ravel()
    lv = np.asarray(levels_v, dtype=float).ravel().tolist()
    t = np.asarray(thresholds_v, dtype=float).ravel().tolist()
    h = np.asarray(history_v, dtype=float).ravel().tolist()
    n_h = len(h)
    if taps_ui is not None:
        per_ui = np.asarray(taps_ui, dtype=float)
        if per_ui.shape != (x.size, n_h):
            raise ValueError(f"taps_ui must have shape ({x.size}, {n_h})")
        rows = per_ui.tolist()
        b = None
    else:
        b = [0.0] * n_h if taps is None else np.asarray(taps, dtype=float).ravel().tolist()
        if len(b) != n_h:
            raise ValueError(f"taps ({len(b)}) and history_v ({n_h}) are one per post-cursor")
        rows = None
    f = None if fed is None else np.asarray(fed).ravel().astype(np.int64).tolist()
    if f is not None and len(f) != x.size:
        raise ValueError("fed must align with x")
    o = None if offsets_v is None else np.asarray(offsets_v, dtype=float)
    if o is not None and (o.ndim != 3 or o.shape[2] != len(t) or (branches and o.shape[1] != len(lv)) or (not branches and o.shape[1] != 1)):
        raise ValueError(f"offsets_v has shape (groups, sets, thresholds): sets {len(lv) if branches else 1}, thresholds {len(t)}")
    c = None if coins is None else np.asarray(coins).reshape(x.size, len(t)) > 0.5
    od = float(min_overdrive_v)
    if od > 0.0 and c is None:
        raise ValueError("a minimum overdrive above 0 needs the coins of the comparators it leaves undecided")
    shifted = None if o is None else [[[ti + oi for ti, oi in zip(t, s)] for s in g] for g in o.tolist()]
    r = None if range_v is None else float(range_v)
    y = np.empty(x.size)
    symbols = np.empty(x.size, dtype=np.int64)
    fed_out = np.empty(x.size, dtype=np.int64)
    prev = int(previous)
    k0 = int(first_ui)
    for k, xk in enumerate(x.tolist()):
        bk = b if rows is None else rows[k]
        yk = xk - sum(bj * hj for bj, hj in zip(bk, h))
        if r is not None:
            yk = min(max(yk, -r), r)
        if shifted is None and od == 0.0:
            s = bisect_right(t, yk)
        else:
            th = t if shifted is None else shifted[(k0 + k) % len(shifted)][prev if branches else 0]
            s = 0
            for i, ti in enumerate(th):
                diff = yk - ti
                high = diff >= 0.0
                if od > 0.0 and abs(diff) < od:
                    high = bool(c[k, i])
                s += high
        y[k], symbols[k] = yk, s
        fk = -2 if f is None else f[k]
        sent = s if fk == -2 else fk
        fed_out[k] = sent
        if n_h:
            h = [(lv[sent] if sent >= 0 else 0.0)] + h[:-1]
        if sent >= 0:
            prev = sent
    return SummerChunk(y, symbols, fed_out, np.array(h, dtype=float))
