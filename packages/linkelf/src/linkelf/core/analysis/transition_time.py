"""The transition time of a PAM4 electrical output by IEEE Std 802.3-2022 120E.3.1.5, which IEEE Std 802.3ck-2022 120G.3.1.4 takes
for the 100 Gb/s per lane chip-to-module interfaces with its own observation filter.

120E.3.1.5 times two isolated edges of PRBS13Q (120.5.11.2.1): the rise within its three zeros followed by three threes, symbols
1820 to 1825, and the fall within three threes followed by three zeros, symbols 2086 to 2091, counting the pattern's run of seven
threes as symbols 1 to 7 (:data:`PRBS13Q_EDGES`, :func:`run_of_seven_threes`). Each is the time between the waveform's crossings of
its 20 % and 80 % levels (:func:`edge_time`), the 0 % and 100 % levels the mean of the waveform in the windows from -1.5 UI to
-1 UI and from 1.5 UI to 2 UI about the edge (:data:`LEVEL_WINDOWS_UI`). The waveform is observed through a fourth-order
Bessel-Thomson low-pass response, of 33 GHz in Annex 120E and of 40 GHz in Annex 120G (120G.3.1.4); the caller applies it.

Annex 120E's subclause stands on its own: it does not refer to 86A.5.3.3, whose transition time (802.3-2022 Annex 86A: PRBS9 or the
square wave, windows from -3 UI to -2 UI and 2 UI to 3 UI, a 12 GHz observation) is another annex's definition and is not taken here.

**Readings** (LinkElf's, each named in :class:`EdgeTime`):

- the edge the windows are placed about: by default where the waveform crosses the midpoint of the two levels the windows give
  (``edge_reference="crossing"``), solved as a fixed point from the nominal symbol boundary; ``"boundary"`` places them about the
  nominal boundary between the third and fourth symbols of the capture as aligned (:func:`nominal_boundary`);
- the waveform the edges are read on: the mean of the capture's repetitions of the pattern (:func:`fold_repetitions`), as an
  oscilloscope locked to the pattern averages it;
- a window's mean: the plain mean of the samples whose time lies within it, the window's ends included;
- each crossing: the one nearest the edge in the edge's direction, within :data:`SEARCH_UI` of it, read between samples linearly;
- the transition time judged against a minimum (Tables 120G-1 and 120G-3) is the faster of the rise and the fall
  (:attr:`TransitionTimes.time_ui`): the subclause specifies both.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

__all__ = ["PRBS13Q_EDGES", "LEVEL_WINDOWS_UI", "SEARCH_UI", "EDGE_REFERENCES", "EdgeTime", "TransitionTimes", "run_of_seven_threes",
           "nominal_boundary", "fold_repetitions", "edge_time", "pam4_transition_times"]

#: the two isolated edges of PRBS13Q the transition time is read on, as 120E.3.1.5 places them: (label, the first of the six
#: symbols counting the pattern's run of seven threes as 1 to 7, rising)
PRBS13Q_EDGES = (("rise", 1820, True), ("fall", 2086, False))
#: the windows of the 0 % and 100 % levels about the edge, UI (120E.3.1.5)
LEVEL_WINDOWS_UI = ((-1.5, -1.0), (1.5, 2.0))
#: how far from the edge a crossing is looked for, UI
SEARCH_UI = 1.5
#: where the level windows are placed (the module's readings)
EDGE_REFERENCES = ("crossing", "boundary")
#: the fixed point of the edge's crossing: the most steps, and the move (in samples) taken as settled
_EDGE_STEPS = 50
_EDGE_TOLERANCE = 1e-9


class EdgeTime(NamedTuple):
    """One edge (:func:`edge_time`), times in samples of the trace from its start: ``rising``; ``edge`` (where the windows were
    placed), ``edge_reference``, ``steps`` (the crossing's fixed point; 0 for ``"boundary"``); ``level0`` and ``level100`` (the
    windows' means: the starting and ending levels, so ``level0 > level100`` on a fall); ``t_low`` and ``t_high`` (the crossings of
    the 20 % and 80 % levels); ``time_samples`` (the time from one to the other, positive)."""

    rising: bool
    edge: float
    edge_reference: str
    steps: int
    level0: float
    level100: float
    t_low: float
    t_high: float
    time_samples: float


class TransitionTimes(NamedTuple):
    """The transition times of 120E.3.1.5 (:func:`pam4_transition_times`), in UI: ``rise_ui``, ``fall_ui``, ``time_ui`` (the
    faster of the two, the one a minimum judges), ``edges`` (label to :class:`EdgeTime`), ``samples_per_ui``, ``repetitions``
    (averaged), ``low``, ``high`` (the fractions, 0.2 and 0.8)."""

    rise_ui: float
    fall_ui: float
    time_ui: float
    edges: dict
    samples_per_ui: int
    repetitions: int
    low: float
    high: float


def run_of_seven_threes(symbols) -> int:
    """The index (from 0) of the first symbol of the pattern's run of seven threes, the run 120E.3.1.5 counts as symbols 1 to 7.

    Raises
    ------
    ValueError
        A pattern with no such run, or with more than one.

    Examples
    --------
    >>> from linkelf.core.signal.sources.symbols import prbs13q
    >>> s = np.asarray(prbs13q())
    >>> i = run_of_seven_threes(s)
    >>> s[(i + 1819 + np.arange(6)) % s.size].tolist(), s[(i + 2085 + np.arange(6)) % s.size].tolist()
    ([0, 0, 0, 3, 3, 3], [3, 3, 3, 0, 0, 0])
    """
    s = np.asarray(symbols).astype(int).ravel()
    n = s.size
    ext = np.r_[s, s[:6]]
    hit = np.ones(n, dtype=bool)
    for j in range(7):
        hit &= ext[j: j + n] == 3
    at = np.flatnonzero(hit & (np.roll(s, 1) != 3))
    if at.size != 1:
        raise ValueError(f"the pattern has {at.size} runs of seven threes: 120E.3.1.5 counts its symbols from the one run of PRBS13Q's")
    return int(at[0])


def nominal_boundary(ui_index, samples_per_ui) -> float:
    """The nominal boundary before UI ``ui_index`` of a capture aligned with its pattern (each UI's central sample, the M/2-th,
    at its centre: 120D.3.1.2.1), in samples: half a UI before that UI's central sample.

    Examples
    --------
    >>> nominal_boundary(3, 32)
    95.0
    """
    m = int(samples_per_ui)
    return float(int(ui_index) * m + (int(np.floor(m / 2 + 0.5)) - 1) - m / 2)


def fold_repetitions(waveform, samples_per_ui, period) -> np.ndarray:
    """The mean of whole repetitions of a pattern of ``period`` symbols (one period).

    Raises
    ------
    ValueError
        A waveform that is not whole repetitions.

    Examples
    --------
    >>> fold_repetitions(np.r_[np.arange(4.0), np.arange(4.0) + 2], 2, 2).tolist()
    [1.0, 2.0, 3.0, 4.0]
    """
    y = np.asarray(waveform, dtype=float).ravel()
    n = int(samples_per_ui) * int(period)
    if n <= 0 or y.size == 0 or y.size % n:
        raise ValueError(f"the waveform is whole repetitions of {n} samples, not {y.size}")
    return y.reshape(-1, n).mean(axis=0)


def _window_mean(y, centre, lo, hi):
    """The plain mean of the samples of the periodic ``y`` whose position lies in [centre + lo, centre + hi]."""
    k = np.arange(int(math.ceil(centre + lo - 1e-9)), int(math.floor(centre + hi + 1e-9)) + 1)
    if k.size == 0:
        raise ValueError("a level window holds no sample: give more samples per UI")
    return float(y[k % y.size].mean())


def _crossing(y, level, rising, near, reach):
    """The crossing of ``level`` in the edge's direction nearest ``near`` within ``reach`` samples (linear between samples)."""
    lo, hi = int(math.floor(near - reach)), int(math.ceil(near + reach))
    k = np.arange(lo, hi)
    a, b = y[k % y.size], y[(k + 1) % y.size]
    hit = (a < level) & (b >= level) if rising else (a > level) & (b <= level)
    if not hit.any():
        return math.nan
    j = np.flatnonzero(hit)
    t = k[j] + (level - a[j]) / (b[j] - a[j])
    return float(t[np.argmin(np.abs(t - near))])


def edge_time(trace, samples_per_ui, boundary, rising, *, edge_reference="crossing", low=0.2, high=0.8,
              windows_ui=LEVEL_WINDOWS_UI) -> EdgeTime:
    """One edge's transition time by 120E.3.1.5: the time between the crossings of the ``low`` and ``high`` levels, 0 % and 100 %
    being the means of the trace in ``windows_ui`` about the edge (the module's readings).

    Parameters
    ----------
    trace : array_like
        One period of the observed waveform (periodic: it wraps).
    samples_per_ui : int
    boundary : float
        The nominal boundary of the edge, in samples (:func:`nominal_boundary`).
    rising : bool
    edge_reference : {"crossing", "boundary"}, default "crossing"
    low, high : float, default 0.2 and 0.8

    Returns
    -------
    EdgeTime

    Raises
    ------
    ValueError
        An unknown reference; fractions not 0 < low < high < 1; levels that do not step the edge's way; a level not crossed within
        :data:`SEARCH_UI` of the edge.

    Examples
    --------
    A linear ramp over one UI from 0 to 1 (M = 10, sample 29 at 0 and sample 39 at 1): 20 % to 80 % in 0.6 UI, the edge where it
    crosses 0.5:

    >>> y = np.r_[np.zeros(30), np.linspace(0.0, 1.0, 11)[1:], np.ones(30)]
    >>> e = edge_time(y, 10, 35.0, True)
    >>> round(e.time_samples / 10, 9), round(e.edge, 6), (e.level0, e.level100)
    (0.6, 34.0, (0.0, 1.0))
    """
    y = np.asarray(trace, dtype=float).ravel()
    m = int(samples_per_ui)
    if edge_reference not in EDGE_REFERENCES:
        raise ValueError(f"edge_reference is one of {EDGE_REFERENCES}, not {edge_reference!r}")
    if not 0 < low < high < 1:
        raise ValueError(f"the levels are fractions with 0 < low < high < 1, not {low}, {high}")
    (a0, a1), (b0, b1) = windows_ui
    reach = SEARCH_UI * m
    edge, steps = float(boundary), 0
    while True:
        l0, l1 = _window_mean(y, edge, a0 * m, a1 * m), _window_mean(y, edge, b0 * m, b1 * m)
        if not (l1 > l0 if rising else l1 < l0):
            raise ValueError(f"the levels before and after the edge ({l0:g}, {l1:g}) do not step {'up' if rising else 'down'}: "
                             "the capture is not aligned with its pattern")
        if edge_reference == "boundary" or steps >= _EDGE_STEPS:
            break
        c = _crossing(y, 0.5 * (l0 + l1), rising, edge, reach)
        if math.isnan(c):
            raise ValueError("the waveform does not cross the levels' midpoint near the edge")
        steps += 1
        moved = abs(c - edge)
        edge = c
        if moved <= _EDGE_TOLERANCE * m:
            l0, l1 = _window_mean(y, edge, a0 * m, a1 * m), _window_mean(y, edge, b0 * m, b1 * m)
            break
    t_lo = _crossing(y, l0 + low * (l1 - l0), rising, edge, reach)
    t_hi = _crossing(y, l0 + high * (l1 - l0), rising, edge, reach)
    if math.isnan(t_lo) or math.isnan(t_hi):
        raise ValueError(f"the waveform does not cross its {low:.0%} and {high:.0%} levels within {SEARCH_UI} UI of the edge")
    return EdgeTime(bool(rising), float(edge), edge_reference, steps, float(l0), float(l1), float(t_lo), float(t_hi),
                    float(abs(t_hi - t_lo)))


def pam4_transition_times(waveform, samples_per_ui, symbols, *, edge_reference="crossing", low=0.2, high=0.8) -> TransitionTimes:
    """The rise and fall times of 120E.3.1.5 on a PRBS13Q capture (the module's notes).

    Parameters
    ----------
    waveform : array_like
        Whole repetitions of the pattern through the observation filter, aligned with it: UI i of the pattern is samples i M to
        (i + 1) M - 1, its central sample at its centre (as :func:`~linkelf.core.analysis.eye_opening.prepare_capture` aligns a
        capture).
    samples_per_ui : int
    symbols : array_like
        One period of the pattern (PRBS13Q: the edges are counted from its run of seven threes).
    edge_reference : {"crossing", "boundary"}, default "crossing"
    low, high : float, default 0.2 and 0.8

    Returns
    -------
    TransitionTimes

    Raises
    ------
    ValueError
        As :func:`run_of_seven_threes` and :func:`edge_time`; edges whose symbols are not three zeros and three threes.

    Examples
    --------
    PRBS13Q through a ramp of one UI (a moving average): every edge rises in 0.6 UI.

    >>> from linkelf.core.signal.sources.symbols import prbs13q
    >>> s = np.asarray(prbs13q())
    >>> m = 16
    >>> x = np.repeat(s / 3.0, m)
    >>> y = np.real(np.fft.ifft(np.fft.fft(x) * np.fft.fft(np.ones(m) / m, x.size)))
    >>> t = pam4_transition_times(np.roll(y, -m // 2 + 7), m, s)
    >>> round(t.rise_ui, 6), round(t.fall_ui, 6)
    (0.6, 0.6)
    """
    s = np.asarray(symbols).astype(int).ravel()
    m = int(samples_per_ui)
    trace = fold_repetitions(waveform, m, s.size)
    reps = int(np.asarray(waveform).size // (m * s.size))
    first = run_of_seven_threes(s)
    edges = {}
    for label, k, rising in PRBS13Q_EDGES:
        i = first + k - 1                                     # the 0-based index of the first of the six symbols
        six = s[(i + np.arange(6)) % s.size].tolist()
        want = [0, 0, 0, 3, 3, 3] if rising else [3, 3, 3, 0, 0, 0]
        if six != want:
            raise ValueError(f"symbols {k} to {k + 5} from the run of seven threes are {six}, not {want}: the pattern is not PRBS13Q")
        edges[label] = edge_time(trace, m, nominal_boundary(i + 3, m), rising, edge_reference=edge_reference, low=low, high=high)
    rise, fall = edges["rise"].time_samples / m, edges["fall"].time_samples / m
    return TransitionTimes(float(rise), float(fall), float(min(rise, fall)), edges, m, reps, float(low), float(high))
