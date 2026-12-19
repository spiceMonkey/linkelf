"""Measurements on a captured optical waveform that a transmit table bounds and a stressed receiver test signal must meet: the
transition time, and RIN_xOMA from the noise on the outer levels or, as the 2022 clauses measure it, from the noise with the
modulation off.

- :func:`transition_time`: the slower of the 20 % to 80 % rise and the 80 % to 20 % fall of OMA_outer, the 0 % and 100 % levels
  being P0 and P3 of the outer OMA, timed on the rising edge within the symbols 0 0 0 0 0 3 3 3 3 3 3 and the falling edge within
  3 3 3 3 3 0 0 0 0 0 0 of the pattern, as captured through the reference receiver (IEEE Std 802.3-2022 121.8.7, which 124.8.7,
  140.7.10 and 151.8.10 follow; P802.3dj D3.3 180.9.12 and its followers). The capture is folded over its periods first, as an
  oscilloscope averages a waveform locked to the pattern, and every occurrence of each sequence is averaged.
- :func:`rin_xoma`: RIN_xOMA = 10 log10((N0 + N3)^2 / (OMA_outer^2 B)), N0 and N3 the RMS deviation of the power about its mean at
  the P0 and P3 levels, read in histogram windows 1 UI wide (a setting) placed where the waveform's slope across them is least
  within the outer OMA's sampling ranges (:func:`rin_xoma_windows`), and B the noise bandwidth
  of the reference receiver (P802.3dj D3.3 Equation (180-21), 180.9.13), the RIN of the 200 Gb/s per lane clauses;
- :func:`rin_xoma_modulation_off`: RIN_xOMA = 10 log10(P_N / (BW P_M)) by the method of IEEE Std 802.3-2022 52.9.6 (Equation
  (52-1)), which 121.8.8, 124.8.8, 140.7.11 and 151.8.11 name with their exceptions: P_N the electrical noise power with the
  laser on and its modulation off, P_M the electrical power with the square wave on, both AC-coupled, and BW the noise bandwidth
  of the measuring system, whose upper -3 dB is about the signaling rate (121.8.8 c) and its counterparts).

  The two agree when the noise does not depend on the level, or is proportional to the power (affine in it, as a laser's RIN
  is): then N0 + N3 is twice the noise at the mean power, where the unmodulated laser sits, and P_M is (OMA/2)^2 for a square wave
  that the measuring system passes whole (a share of it, its harmonics above the filter, is lost: 0.1 to 0.2 dB). They differ
  when the noise sits on one level only (Equation (180-21) reads N0 + N3, Equation (52-1) the noise at the mean: 6 dB apart for
  noise on P3 alone that is as strong unmodulated), when it grows as the square root of the power (shot noise: Equation (180-21)
  is lower by 10 log10(2 (P0 + P3) / (sqrt(P0) + sqrt(P3))^2)), and when the noise is not white across the two measurements'
  bandwidths (Equation (180-21) through the reference receiver, about half the signaling rate; Equation (52-1) to about the
  signaling rate).
- :func:`tone_jitter_pp`: the peak-to-peak amplitude of a sinusoidal jitter tone on a waveform's crossings against a clean clock,
  as IEEE Std 802.3-2022 121.8.10.2 lets the conformance signal's sinusoidal jitter be calibrated (on the square wave pattern);
- :func:`noise_bandwidth_hz`: the equivalent noise bandwidth of a response, the B of Equation (180-21) for the reference receiver's
  fourth-order Bessel-Thomson response (about 1.04 times its 3 dB bandwidth, the note under 180.9.13).
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from linkelf.core.analysis.optical import tdecq as _T
from linkelf.core.analysis.optical.tdecq import CapturedWaveform, outer_levels

__all__ = ["TransitionTime", "transition_time", "RinWindows", "rin_xoma_windows", "rin_xoma", "rin_xoma_modulation_off",
           "tone_jitter_pp", "noise_bandwidth_hz", "RISING", "FALLING", "RIN_WINDOW_UI"]

#: RIN_xOMA's histogram windows' width, UI (P802.3dj D3.3 180.9.13: 1 UI wide or narrower); 2
#: reads the outer OMA's whole sampling ranges, the reading before that step
RIN_WINDOW_UI = 1.0

#: the symbols around the rising edge that is timed: five zeros, then six threes (121.8.7, 180.9.12)
RISING = (0, 0, 0, 0, 0, 3, 3, 3, 3, 3, 3)
#: the symbols around the falling edge that is timed: five threes, then six zeros
FALLING = (3, 3, 3, 3, 3, 0, 0, 0, 0, 0, 0)


class TransitionTime(NamedTuple):
    """What :func:`transition_time` measured, in UI: the rising and falling edges' 20 % to 80 % times, the slower of them, and how
    many occurrences of each sequence were averaged."""

    rise_ui: float
    fall_ui: float
    time_ui: float
    n_rising: int
    n_falling: int


def _occurrences(symbols, seq) -> np.ndarray:
    """Indices of every occurrence of ``seq`` in the periodic ``symbols`` (its first symbol)."""
    s = np.asarray(symbols)
    n, k = s.size, len(seq)
    ext = np.r_[s, s[: k - 1]]
    hit = np.ones(n, dtype=bool)
    for j, v in enumerate(seq):
        hit &= ext[j: j + n] == v
    return np.flatnonzero(hit)


def _crossing(y, level, rising) -> float:
    """The first sample position (fractional, linear between samples) where ``y`` crosses ``level`` in the edge's direction."""
    above = y >= level if rising else y <= level
    i = int(np.argmax(above))
    if not above[i] or i == 0:
        raise ValueError("the edge does not cross the 20 % and 80 % levels inside the sequence: the capture is not the pattern's")
    y0, y1 = y[i - 1], y[i]
    return float(i - 1 + (level - y0) / (y1 - y0))


def transition_time(c: CapturedWaveform) -> TransitionTime:
    """The transmitter transition time of a capture (IEEE Std 802.3-2022 121.8.7; P802.3dj D3.3 180.9.12).

    Parameters
    ----------
    c : CapturedWaveform
        Through the reference receiver of the clause (its fourth-order Bessel-Thomson response), whole periods of a pattern that
        holds both sequences (:data:`RISING`, :data:`FALLING`): SSPRQ, or the square wave of eight threes and eight zeros.

    Returns
    -------
    TransitionTime
        In UI; times the UI in seconds for the table's picoseconds.

    Raises
    ------
    ValueError
        A pattern without one of the sequences, or an edge that does not cross both levels.

    Examples
    --------
    A linear ramp over one UI between the levels 0 and 1 takes 0.6 UI from 20 % to 80 %:

    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> s = np.r_[[3] * 8, [0] * 8]
    >>> m = 16
    >>> x = np.repeat(s / 3.0, m)
    >>> ramp = np.convolve(np.r_[x, x[:m]], np.ones(m) / m)[m: m + x.size]
    >>> t = transition_time(capture(ramp, m, s, offset=m // 2))
    >>> round(t.rise_ui, 6), round(t.fall_ui, 6), t.n_rising, t.n_falling
    (0.6, 0.6, 1, 1)
    """
    m, n = c.samples_per_ui, c.symbols.size
    fold = np.roll(c.waveform, -(c.offset - m // 2)).reshape(-1, n * m).mean(axis=0)     # one period, row n the symbol n
    p3, p0 = outer_levels(c)
    if not p3 > p0:
        raise ValueError("P3 is not above P0: no OMA to time the edges against")
    lo, hi = p0 + 0.2 * (p3 - p0), p0 + 0.8 * (p3 - p0)
    out = []
    for seq, rising in ((RISING, True), (FALLING, False)):
        at = _occurrences(c.symbols, seq)
        if at.size == 0:
            raise ValueError(f"the pattern holds no {' '.join(map(str, seq))}: give SSPRQ or the square wave")
        idx = (at[:, None] * m + np.arange(len(seq) * m)[None, :]) % fold.size
        y = fold[idx].mean(axis=0)[2 * m + m // 2:]          # from the middle of the third symbol: what came before has passed
        a, b = (lo, hi) if rising else (hi, lo)
        out.append(((_crossing(y, b, rising) - _crossing(y, a, rising)) / m, int(at.size)))
    (rise, n_r), (fall, n_f) = out
    return TransitionTime(float(rise), float(fall), float(max(rise, fall)), n_r, n_f)


class RinWindows(NamedTuple):
    """Where :func:`rin_xoma` reads N3 and N0 (:func:`rin_xoma_windows`): ``i3`` and ``i0`` the flat sample indices (of the
    capture's rows aligned to whole UIs, as :func:`~linkelf.core.analysis.optical.tdecq.outer_levels` reads them) of every window
    in every run and period; ``start3_ui`` and ``start0_ui`` each window's start, UI into its run; ``slope3`` and ``slope0`` the
    rule's measure at the chosen start, the mean absolute slope over the level's runs, in OMA_outer per UI; ``window_ui`` the
    width as taken, whole samples."""

    i3: np.ndarray
    i0: np.ndarray
    start3_ui: float
    start0_ui: float
    slope3: float
    slope0: float
    window_ui: float


def rin_xoma_windows(c: CapturedWaveform, *, window_ui: float = RIN_WINDOW_UI) -> RinWindows:
    """The histogram windows in which :func:`rin_xoma` reads N3 and N0: placed where the waveform's slope across them is least, as
    P802.3dj D3.3 180.9.13 asks, within the outer OMA's sampling ranges.

    The rule, fixed before any reading was looked at (the brief):

    - the ranges are those the outer OMA averages (:func:`~linkelf.core.analysis.optical.tdecq.outer_levels`): UI 2.5 to 4.5 of
      every run of at least 7 threes, UI 2 to 4 of every run of at least 6 zeros;
    - a window is ``window_ui`` wide, rounded to whole samples (at least 2, at most the range's 2 UI), and may start at every sample
      from the range's start to where it ends at the range's end;
    - the waveform is the capture folded over its whole periods (each sample's mean over the periods, as an oscilloscope averages
      a waveform locked to its pattern), so the noise does not place the window;
    - at each start, the slope of the least-squares straight line through the folded waveform's samples across the window is taken
      in each of the level's runs of one period, and its absolute value averaged over those runs;
    - the start with the least mean is the level's window (the earliest where two are equal), the same in every run and period,
      for the threes and the zeros apart.

    With ``window_ui`` 2 the window is the whole range, kept for comparison.

    Parameters
    ----------
    c : CapturedWaveform
    window_ui : float, default :data:`RIN_WINDOW_UI`
        The windows' width, UI: more than 0 and at most 2.

    Returns
    -------
    RinWindows

    Raises
    ------
    ValueError
        A width outside (0, 2] UI or under 2 samples; a capture shorter than one period; a pattern with no run of 7 threes or no run
        of 6 zeros.

    Examples
    --------
    A level that rings down across its run is read where it is flattest: the window moves to the run's later part.

    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> s = np.r_[[3] * 7, [0] * 6, [1, 2, 1, 2]]
    >>> y = np.repeat(s / 3.0, 8).astype(float)
    >>> y[:56] += 0.05 * np.exp(-np.arange(56) / 12.0)                  # the threes' run settling
    >>> w = rin_xoma_windows(capture(np.tile(y, 3), 8, s, offset=4))
    >>> w.start3_ui, w.window_ui
    (3.5, 1.0)
    """
    m = int(c.samples_per_ui)
    w = int(round(float(window_ui) * m))
    if not (0.0 < float(window_ui) <= 2.0) or w < 2 or w > 2 * m:
        raise ValueError(f"the RIN window is more than 0 and at most 2 UI, and at least 2 samples wide, not {window_ui!r} UI at {m} "
                         "samples per UI")
    period = int(np.asarray(c.symbols).size) * m
    n_per = c.waveform.size // period
    if n_per < 1:
        raise ValueError("the capture is shorter than one period of its pattern")
    y = np.roll(c.waveform, -(c.offset - m // 2))
    folded = y[:n_per * period].reshape(n_per, period).mean(axis=0)
    sym = np.asarray(c.symbols)
    t = np.arange(w) - (w - 1) / 2.0
    kernel = t / float(np.sum(t * t))                                   # the least-squares line's slope, per sample
    n_sym = c.waveform.size // m
    every = np.resize(sym, n_sym)
    out = []
    for level, length, lead in ((3, 7, 2 * m + m // 2), (0, 6, 2 * m)):
        one = _T._runs(sym, level, length)
        if one.size == 0:
            raise ValueError("OMA needs a run of 7 threes and a run of 6 zeros in the pattern")
        segs = folded[(one[:, None] * m + lead + np.arange(2 * m)[None, :]) % period]
        slopes = np.array([np.correlate(seg, kernel, mode="valid") for seg in segs])     # (runs, starts)
        mean = np.mean(np.abs(slopes), axis=0)
        k = int(np.argmin(mean))
        runs = _T._runs(every, level, length)
        idx = ((runs[:, None] * m + lead + k + np.arange(w)[None, :]).ravel()) % c.waveform.size
        out.append((idx, (lead + k) / m, float(mean[k]) * m))
    (i3, s3, d3), (i0, s0, d0) = out
    p3, p0 = outer_levels(c)
    oma = p3 - p0
    scale = 1.0 / oma if oma > 0 else math.nan
    return RinWindows(i3, i0, s3, s0, d3 * scale, d0 * scale, w / m)


def rin_xoma(c: CapturedWaveform, noise_bandwidth_hz: float, *, watts_per_unit: float = 1.0,
             window_ui: float = RIN_WINDOW_UI) -> float:
    """RIN_xOMA in dB/Hz by the noise on the outer levels (P802.3dj D3.3 Equation (180-21)).

    N3 and N0 are the RMS deviations of the capture about its mean in histogram windows ``window_ui`` wide placed where the
    waveform's slope across them is least within the outer OMA's sampling ranges (:func:`rin_xoma_windows`, whose docstring states
    the rule; 180.9.13 asks for windows across which the slope is negligible, 1 UI wide or narrower, and expects them to read lower
    than other places or wider windows). Whatever else moves the levels there, residual ISI or a
    tone, counts as noise, so a capture taken with only the noise on reads the noise. ``window_ui`` 2 reads the ranges whole
    (UI 2.5 to 4.5 of every run of at least 7 threes, UI 2 to 4 of every run of at least 6 zeros): the reading before that step.

    Parameters
    ----------
    c : CapturedWaveform
        Through the reference receiver, with the return loss of the RIN's x applied.
    noise_bandwidth_hz : float
        B, the reference receiver's noise bandwidth (:func:`noise_bandwidth_hz`).
    watts_per_unit : float, default 1
        The capture's unit in W; the ratio does not depend on it.
    window_ui : float, default :data:`RIN_WINDOW_UI`
        The histogram windows' width, UI (:func:`rin_xoma_windows`): more than 0 and at most 2.

    Raises
    ------
    ValueError
        A noise bandwidth that is not positive; P3 not above P0; a window as :func:`rin_xoma_windows` refuses it.

    Examples
    --------
    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> s = np.r_[[3] * 7, [0] * 6, [1, 2, 1, 2]]
    >>> rng = np.random.default_rng(0)
    >>> y = np.tile(np.repeat(s / 3.0, 16), 400) + 0.01 * rng.standard_normal(400 * 16 * s.size)
    >>> round(rin_xoma(capture(y, 16, s, offset=8), 1e10), 1)             # (0.02)^2 / (1^2 * 1e10): -134 dB/Hz
    -134.0
    """
    b = float(noise_bandwidth_hz)
    if not b > 0:
        raise ValueError("the noise bandwidth is more than 0 Hz")
    win = rin_xoma_windows(c, window_ui=window_ui)
    y = np.roll(c.waveform, -(c.offset - c.samples_per_ui // 2)) * float(watts_per_unit)
    n3, n0 = float(np.std(y[win.i3])), float(np.std(y[win.i0]))
    p3, p0 = (v * float(watts_per_unit) for v in outer_levels(c))
    oma = p3 - p0
    if not oma > 0:
        raise ValueError("P3 is not above P0: no OMA to refer the noise to")
    return float(10.0 * np.log10((n0 + n3) ** 2 / (oma ** 2 * b)))


def rin_xoma_modulation_off(noise, modulated, noise_bandwidth_hz: float) -> float:
    """RIN_xOMA in dB/Hz by the electrical powers of IEEE Std 802.3-2022 52.9.6: 10 log10(P_N / (BW P_M)), Equation (52-1).

    The method the 2022 optical PMD clauses name for their RIN (121.8.8, 124.8.8, 140.7.11, 151.8.11, each with its exceptions):
    the device's light through an optical path with one reflection of the specified return loss, an AC-coupled O/E converter, a
    low-pass filter whose upper -3 dB is about the signaling rate, and an electrical power meter. P_N is the power read with the
    laser on and its modulation off, P_M with the square wave pattern on, and BW the noise bandwidth of the measuring system (the
    filter's, less the DC block's low cutoff). The AC coupling is the waveform's mean taken off; the powers are mean squares.
    P_M is the meter's reading, the noise with it (at the clauses' RIN limits, under 0.01 dB).

    Parameters
    ----------
    noise : array_like
        The measuring system's output with the modulation off (the laser on, unmodulated, at its mean power): real samples.
    modulated : array_like
        Its output with the square wave on (eight threes, eight zeros for PAM4), whole periods.
    noise_bandwidth_hz : float
        BW (:func:`noise_bandwidth_hz` of the measuring system's response, less the DC block's cutoff).

    Returns
    -------
    float

    Raises
    ------
    ValueError
        A noise bandwidth that is not positive, or a square wave without power.

    Examples
    --------
    White noise of RMS 0.01 against a square wave of OMA 1 (P_M = 1/4), over 1e10 Hz: 10 log10(4e-4 / 1e10) = -134 dB/Hz, the
    value :func:`rin_xoma` gives for the same noise on both levels:

    >>> rng = np.random.default_rng(0)
    >>> n = 0.01 * rng.standard_normal(1 << 18)
    >>> sq = np.tile(np.r_[np.ones(64), np.zeros(64)], 512)
    >>> round(rin_xoma_modulation_off(n, sq, 1e10), 1)
    -134.0
    """
    b = float(noise_bandwidth_hz)
    if not b > 0:
        raise ValueError("the noise bandwidth is more than 0 Hz")
    pn = float(np.var(np.asarray(noise, dtype=float).ravel()))           # AC-coupled: the mean taken off
    pm = float(np.var(np.asarray(modulated, dtype=float).ravel()))
    if not pm > 0:
        raise ValueError("the square wave has no electrical power: P_M is 0")
    if not pn > 0:
        return float("-inf")
    return float(10.0 * np.log10(pn / (b * pm)))


def tone_jitter_pp(waveform, samples_per_ui: int, f_hz: float, baud_hz: float, *, level: float | None = None) -> float:
    """The peak-to-peak amplitude, in UI, of a sinusoidal jitter tone on a waveform's crossings: the time interval error of every
    crossing of ``level`` against an ideal clock, fitted by a sinusoid at ``f_hz``.

    How IEEE Std 802.3-2022 121.8.10.2 lets the sinusoidal jitter of a stressed receiver conformance signal be calibrated: the jitter
    measured on the square wave pattern (eight threes, eight zeros) against a clean clock, one that is not modulated.

    Parameters
    ----------
    waveform : array_like
        Real samples, ``samples_per_ui`` per UI on the ideal clock's grid (a run's output, before any clock recovery).
    samples_per_ui : int
    f_hz : float
        The tone's frequency.
    baud_hz : float
    level : float, optional
        The crossing level; default the middle of the waveform's range.

    Returns
    -------
    float
        Twice the fitted sinusoid's amplitude, UI.

    Raises
    ------
    ValueError
        Fewer than four crossings, or a frequency not in (0, baud / 2).

    Examples
    --------
    A square wave of period 16 UI whose edges move by 0.1 UI peak to peak at a tenth of the edge rate:

    >>> m, baud = 64, 1.0
    >>> t = np.arange(400 * 16 * m) / m                                    # time in UI
    >>> phase = 0.05 * np.sin(2 * np.pi * 0.01 * t)                         # 0.1 UI pp, f = baud / 100
    >>> y = np.sign(np.sin(2 * np.pi * (t - phase) / 16 + 0.1))
    >>> round(tone_jitter_pp(y, m, 0.01, baud), 3)
    0.1
    """
    y = np.asarray(waveform, dtype=float).ravel()
    m, f, fb = int(samples_per_ui), float(f_hz), float(baud_hz)
    if not 0.0 < f < fb / 2:
        raise ValueError(f"the tone's frequency is in (0, {fb / 2:g}) Hz, not {f_hz!r}")
    lv = 0.5 * (float(y.max()) + float(y.min())) if level is None else float(level)
    d = y - lv
    i = np.flatnonzero((d[:-1] < 0) != (d[1:] < 0))
    i = i[d[i] != d[i + 1]]
    if i.size < 4:
        raise ValueError(f"the waveform crosses {lv:g} {i.size} times: a tone's fit takes at least four crossings")
    t_ui = (i - d[i] / (d[i + 1] - d[i])) / m                              # each crossing, UI
    off = float(np.angle(np.mean(np.exp(2j * np.pi * t_ui))) / (2 * np.pi))   # where the crossings sit in the UI
    tie = np.unwrap(2 * np.pi * (t_ui - off - np.round(t_ui - off))) / (2 * np.pi)   # jitter of more than a UI, followed
    w = 2 * np.pi * f * t_ui / fb
    a = np.column_stack([np.ones_like(w), np.cos(w), np.sin(w)])
    c = np.linalg.lstsq(a, tie, rcond=None)[0]
    return float(2.0 * np.hypot(c[1], c[2]))


def noise_bandwidth_hz(response, *, f_max_hz: float, n: int = 1 << 16) -> float:
    """The equivalent noise bandwidth of a response: the integral of |H(f)|^2 from 0 to ``f_max_hz`` over |H(0)|^2.

    Parameters
    ----------
    response : callable
        ``H(f_hz)`` on an array of frequencies.
    f_max_hz : float
        Where the integral stops: far above the response's corner.
    n : int, default 65,536
        Points of the trapezoid rule.

    Examples
    --------
    The fourth-order Bessel-Thomson response, 3 dB at 1 Hz, has a noise bandwidth of about 1.04 Hz (the note under P802.3dj D3.3
    180.9.13):

    >>> from linkelf.core.operators.filters import bessel_thomson_zpk, zpk_response
    >>> h = lambda f: zpk_response(f, bessel_thomson_zpk(1.0 / 2.1139176749042154, 4))
    >>> round(noise_bandwidth_hz(h, f_max_hz=200.0), 3)
    1.046
    """
    f = np.linspace(0.0, float(f_max_hz), int(n))
    h2 = np.abs(np.asarray(response(f))) ** 2
    if not h2[0] > 0:
        raise ValueError("the response is 0 at DC: no noise bandwidth referred to it")
    return float(np.trapezoid(h2, f) / h2[0])
