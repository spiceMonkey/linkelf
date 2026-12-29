"""An analog receive FFE's law: a tapped delay line in the continuous-time path before the sampler, its taps weighted and summed.

**The structure.** The signal enters a line of n - 1 delay cells. Tap 0 takes the line's input and tap i the output of cell i; each
tap is weighted by its coefficient c_i (a tap DAC's code times its step, :mod:`~linkelf.core.signal.ams.tap_dac`), and a summer adds
the weighted taps and drives the sampler. With ideal cells, each a pure delay of the tap spacing s (one UI, or a fraction of one for
a fractionally spaced line), and an ideal summer, a wire, it is the FIR on the waveform

    y(t) = sum_i c_i x(t - i s T),

which at s = 1 is the UI-spaced FIR an early study of the OCI-type link placed after its CTLE (a
:class:`~linkelf.blocks.fir.FIRBlock` with its taps M samples apart). A receive FFE of this kind is a FIR whose delays are analog
elements, continuous-time (an LC line with buffers, active-inductor cells) or discrete-time (cascaded or interleaved sample-and-holds)
(Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal Equalizers", UC Berkeley EECS-2014-189, 2014, pp. 53-55); its delays
may be one UI or a fraction of one ("Energy-Efficient Equalization Circuits", UC Berkeley technical report EECS-2016-178,
2016, p. 4 and its note 2). This module is the continuous-time line.

**The system level** (behavioural values a data sheet or a design's specification gives, each defaulting to the ideal line;
its circuits, which give each tap's path from their own elements, are :mod:`~linkelf.core.signal.analog.rx_ffe_circuit`'s):

- each cell's **delay** D_k = s + e_k in UI, its group delay toward DC, with e_k its delay error: what a cell measures, its pole's
  own delay included. A per-tap delay error is the first imperfection of an analog delay line (Thakkar pp. 54-55, where an LC line's
  tuning range and a cascade's mismatch are the limits);
- each cell's **bandwidth** f_k, one real pole 1 / (1 + j f / f_k). Its group delay toward DC, 1 / (2 pi f_k), is part of D_k, so a
  cell's pure delay is D_k - 1 / (2 pi f_k T), which must not be negative: a pole slower than its delay is refused, since no cell of
  that bandwidth has that delay;
- each cell's **loss** L_k in dB, a gain g_k = 10^(-L_k / 20) (a negative loss is a gain);
- the **summer's bandwidth** f_s, one real pole on the summed signal (and, in the block, on the summer's own noise).

Tap i's path, per unit coefficient, is then the closed form (:func:`analog_ffe_response`)

    H_i(f) = (prod_{k <= i} g_k / (1 + j f / f_k)) exp(-j 2 pi f P_i T) / (1 + j f / f_s),   P_i = sum_{k <= i} (D_k - 1 / (2 pi f_k T)),

and the line's response H(f) = sum_i c_i H_i(f). Its delay toward DC is sum_{k <= i} D_k plus the summer's 1 / (2 pi f_s).

**On the sample grid** (what both engines run, :func:`tap_paths`): each pole by the bilinear transform at the grid's rate, as every
rational block of the package runs one (:class:`~linkelf.blocks.linear.RationalFilter`; its error table there: a pole at f_b,
0.001 dB to f_b / 2 at 32 samples per UI); a pure delay of a whole number of samples exactly, and a fraction of one by the cubic
(four-point Lagrange) interpolation a sampler reads a waveform with (:func:`lagrange_delay`, exact at a whole sample, its delay
toward DC exact at any); the summer's pole after the sum. Each tap's path is an FIR: its impulse response, cut where every later
sample is below :data:`FIR_TOLERANCE` of its peak. The line is the sum of its taps' paths, one FIR (:func:`ffe_fir`), which the time
domain filters with and a statistical walk convolves its pulse with, so the two engines run the same response to rounding. A line
of whole-sample delays and no pole is exactly the sparse FIR, M samples between taps at s = 1: the ideal line, to the bit.

**For the solve** (the fixed solve of an analog FFE is on its own response, as a hardware loop converges on what the
hardware does): each tap's path read UI-spaced at the sampler's phase is the basis's row
(:class:`~linkelf.core.signal.dsp.basis.FfeBasis`); the decided symbol is the one the cursor tap's path delays to the sampler's
instant, its delay toward DC rounded to whole UI (:func:`decision_delay_ui`); the noise at the line's input is taken through each
path as a noise band-limited to f_b / 2 with the given UI-spaced autocorrelation (:func:`noise_paths`): a noise that holds nothing
above f_b / 2 is exactly what its UI-spaced samples say, an assumption on the safe side for one that does (a pole above f_b / 2
filters less of it here than it does).
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import allpole_zpk, sos_chunk, zpk_response
from linkelf.core.operators.sampled_filters import discretize_zpk

__all__ = ["DelayLine", "delay_line", "lagrange_delay", "tap_paths", "ffe_fir", "analog_ffe_response", "decision_delay_ui",
           "noise_paths", "pole_sos", "summed_paths", "FIR_TOLERANCE", "NOISE_PATH_SPAN_UI"]

#: a path's FIR is cut past the last sample above this fraction of its peak: below rounding, so the FIR is the discrete system
FIR_TOLERANCE = 1e-15
#: the UI a path's noise row reaches either side of the path (:func:`noise_paths`): a fractional delay's band-limited row decays as
#: 1 / m, so 32 UI each side leave out under 1 % of a white noise's variance at a half-UI delay
NOISE_PATH_SPAN_UI = 32


class DelayLine(NamedTuple):
    """A tapped delay line's values (:func:`delay_line`): per cell its bandwidth, gain and delay, the summer's bandwidth, the grid.

    Attributes
    ----------
    spacing_ui : float
        The tap spacing s, UI.
    cell_bandwidth_hz : tuple of float
        Per cell (n - 1 of them), its pole's frequency; ``inf``: no pole.
    cell_gain : tuple of float
        Per cell, its gain g_k (10^(-loss / 20)).
    cell_delay_ui : tuple of float
        Per cell, its delay toward DC D_k = s + e_k, UI, its pole's own delay included.
    summer_bandwidth_hz : float
        The summer's pole; ``inf``: no pole.
    samples_per_ui : int
    ui_s : float
    """

    spacing_ui: float
    cell_bandwidth_hz: tuple
    cell_gain: tuple
    cell_delay_ui: tuple
    summer_bandwidth_hz: float
    samples_per_ui: int
    ui_s: float

    @property
    def n_taps(self) -> int:
        """The taps: one more than the cells."""
        return len(self.cell_gain) + 1

    def gain(self) -> np.ndarray:
        """Each tap's path's gain toward DC, the product of its cells' gains: 1 at tap 0."""
        return np.r_[1.0, np.cumprod(np.asarray(self.cell_gain, dtype=float))]

    def dc_delay_ui(self) -> np.ndarray:
        """Each tap's delay toward DC through its cells, UI (the summer's not included): 0 at tap 0."""
        return np.r_[0.0, np.cumsum(np.asarray(self.cell_delay_ui, dtype=float))]

    def pole_delay_ui(self) -> np.ndarray:
        """Each cell's pole's own delay toward DC, 1 / (2 pi f_k T), UI: 0 for a cell with none."""
        f = np.asarray(self.cell_bandwidth_hz, dtype=float)
        return np.where(np.isfinite(f), 1.0 / (2.0 * np.pi * np.where(np.isfinite(f), f, 1.0) * self.ui_s), 0.0)

    def pure_delay_ui(self) -> np.ndarray:
        """Each tap's pure delay P_i, UI: its delay toward DC less its cells' poles' own."""
        return self.dc_delay_ui() - np.r_[0.0, np.cumsum(self.pole_delay_ui())]

    def summer_delay_ui(self) -> float:
        """The summer's pole's own delay toward DC, UI: 0 with none."""
        f = float(self.summer_bandwidth_hz)
        return 0.0 if not math.isfinite(f) else 1.0 / (2.0 * math.pi * f * self.ui_s)

    @property
    def sparse(self) -> bool:
        """No pole anywhere and every tap's delay a whole number of samples: the line is a sparse FIR, exactly."""
        d = self.pure_delay_ui() * self.samples_per_ui
        return (not np.any(np.isfinite(np.asarray(self.cell_bandwidth_hz, dtype=float))) and not math.isfinite(self.summer_bandwidth_hz)
                and bool(np.all(d == np.round(d))))


def _per_cell(name: str, value, n_cells: int, default: float) -> np.ndarray:
    """A cell value given once for every cell or once per cell, as floats; None is ``default``."""
    v = np.asarray(default if value is None else value, dtype=float)
    if v.ndim == 0:
        return np.full(n_cells, float(v))
    v = v.ravel()
    if v.size != n_cells:
        raise ValueError(f"{name} is one value for every cell or one per cell: {n_cells} cells, {v.size} values")
    return v


def delay_line(n_taps: int, samples_per_ui: int, ui_s: float, *, spacing_ui: float = 1.0, cell_bandwidth_hz=None,
               cell_loss_db=0.0, cell_delay_error_ui=0.0, summer_bandwidth_hz=None) -> DelayLine:
    """A tapped delay line of ``n_taps`` taps (n - 1 cells) on a grid of ``samples_per_ui`` samples per UI of ``ui_s`` seconds.

    Parameters
    ----------
    n_taps : int
        1 or more.
    samples_per_ui : int
    ui_s : float
    spacing_ui : float, default 1
        The tap spacing s, UI, above 0: 1 for a UI-spaced line, a fraction for a fractionally spaced one.
    cell_bandwidth_hz : float or sequence of float, optional
        Each cell's pole, once for all or once per cell; None (or ``inf``): no pole. Above 0 and below the grid's half rate.
    cell_loss_db : float or sequence of float, default 0
        Each cell's loss, dB.
    cell_delay_error_ui : float or sequence of float, default 0
        Each cell's delay error e_k, UI: its delay toward DC is s + e_k.
    summer_bandwidth_hz : float, optional
        The summer's pole; None (or ``inf``): none. Above 0 and below the grid's half rate.

    Returns
    -------
    DelayLine

    Raises
    ------
    ValueError
        Fewer than one tap; a spacing not above 0; a cell value neither one nor one per cell, or not finite; a pole not above 0 or not
        below the grid's half rate; a cell whose delay s + e_k is not above 0; a cell whose pole's own delay, 1 / (2 pi f_k), is longer
        than its delay (no cell of that bandwidth has that delay); a tap whose pure delay is a fraction of a sample under one sample,
        which the grid's interpolation cannot reach without the sample after it (more samples per UI).

    Examples
    --------
    >>> line = delay_line(3, 32, 1 / 53.125e9, cell_bandwidth_hz=106.25e9, cell_delay_error_ui=(0.0, 0.05))
    >>> line.dc_delay_ui().round(6).tolist(), line.pure_delay_ui().round(6).tolist()
    ([0.0, 1.0, 2.05], [0.0, 0.920423, 1.890845])
    >>> delay_line(2, 32, 1 / 53.125e9, cell_bandwidth_hz=5e9)
    Traceback (most recent call last):
    ...
    ValueError: cell 1's pole at 5 GHz delays 1.691 UI by itself, more than its delay of 1 UI: no cell of that bandwidth has that delay
    """
    n = int(n_taps)
    if n < 1:
        raise ValueError(f"a delay line has 1 tap or more, not {n_taps!r}")
    m, ui = int(samples_per_ui), float(ui_s)
    s = float(spacing_ui)
    if not (math.isfinite(s) and s > 0):
        raise ValueError(f"the tap spacing is above 0 UI, not {spacing_ui!r}")
    nyquist = 0.5 * m / ui
    bw = _per_cell("cell_bandwidth_hz", cell_bandwidth_hz, n - 1, math.inf)
    loss = _per_cell("cell_loss_db", cell_loss_db, n - 1, 0.0)
    err = _per_cell("cell_delay_error_ui", cell_delay_error_ui, n - 1, 0.0)
    if not (np.all(np.isfinite(loss)) and np.all(np.isfinite(err))):
        raise ValueError("a cell's loss and delay error are finite")
    fs_b = math.inf if summer_bandwidth_hz is None else float(summer_bandwidth_hz)
    for what, f in [*((f"cell {k + 1}'s pole", f) for k, f in enumerate(bw)), ("the summer's pole", fs_b)]:
        if not (f > 0 and (f < nyquist or math.isinf(f))):
            raise ValueError(f"{what} is above 0 and below the grid's half rate, {nyquist / 1e9:.6g} GHz, not {f!r} Hz")
    line = DelayLine(s, tuple(float(f) for f in bw), tuple(float(10.0 ** (-x / 20.0)) for x in loss), tuple(float(s + e) for e in err),
                     fs_b, m, ui)
    pole = line.pole_delay_ui()
    for k in range(n - 1):
        if not line.cell_delay_ui[k] > 0:
            raise ValueError(f"cell {k + 1}'s delay is {line.cell_delay_ui[k]:.6g} UI, not above 0: its delay error takes it before its "
                             "input")
        if pole[k] > line.cell_delay_ui[k]:
            raise ValueError(f"cell {k + 1}'s pole at {bw[k] / 1e9:.6g} GHz delays {pole[k]:.4g} UI by itself, more than its delay of "
                             f"{line.cell_delay_ui[k]:.6g} UI: no cell of that bandwidth has that delay")
    pure = line.pure_delay_ui() * m
    for i, d in enumerate(pure):
        if d != round(d) and d <= 1.0:
            raise ValueError(f"tap {i}'s pure delay is {d:.4g} samples, a fraction below one: the grid's interpolation needs the sample "
                             "after it; run more samples per UI")
    return line


def lagrange_delay(delay_samples: float) -> tuple[int, np.ndarray]:
    """The FIR that delays a waveform by ``delay_samples`` on its grid: a whole number exactly, a fraction by the cubic (four-point
    Lagrange) interpolation a sampler reads a waveform with (:func:`~linkelf.core.signal.dsp.adapt.pulse_at_phase`).

    Parameters
    ----------
    delay_samples : float
        0 or more, and above 1 when it is not a whole number.

    Returns
    -------
    tuple
        ``(first, taps)``: the FIR's taps from sample ``first`` on (y[n] = sum_k taps[k] x[n - first - k]). Its taps sum to 1 and its
        delay toward DC is ``delay_samples``.

    Raises
    ------
    ValueError
        A negative delay, or a fraction at or below 1 sample (it would need the next sample).

    Examples
    --------
    >>> lagrange_delay(3.0)
    (3, array([1.]))
    >>> first, h = lagrange_delay(2.5)
    >>> first, h.round(6).tolist(), float(h.sum())
    (1, [-0.0625, 0.5625, 0.5625, -0.0625], 1.0)
    """
    d = float(delay_samples)
    if d < 0:
        raise ValueError(f"a delay is 0 samples or more, not {delay_samples!r}")
    if d == round(d):
        return int(round(d)), np.ones(1)
    c = math.ceil(d)
    if c < 2:
        raise ValueError(f"a delay of {d:.6g} samples needs the sample after it: a fraction is taken above 1 sample")
    u = c - d
    w = (-u * (u - 1) * (u - 2) / 6, (u + 1) * (u - 1) * (u - 2) / 2, -(u + 1) * u * (u - 2) / 2, (u + 1) * u * (u - 1) / 6)
    return c - 2, np.array([w[3], w[2], w[1], w[0]])


def pole_sos(f_hz: float, fs_hz: float) -> np.ndarray:
    """One real pole of unit gain toward DC, by the bilinear transform at ``fs_hz``, as second-order sections.

    Examples
    --------
    >>> pole_sos(1e9, 32e9).shape
    (1, 6)
    """
    return discretize_zpk(allpole_zpk((1.0, 1.0), f_hz), fs_hz, "bilinear")


def _decay_samples(f_hz: float, fs_hz: float) -> int:
    """A generous stretch for a bilinear pole's tail to fall far below :data:`FIR_TOLERANCE`: 40 of its time constants."""
    a = math.pi * f_hz / fs_hz
    r = (1.0 - a) / (1.0 + a)
    return int(math.ceil(40.0 / max(1.0 - r, 1e-12)))


def _cut(h: np.ndarray) -> np.ndarray:
    """``h`` up to its last sample above :data:`FIR_TOLERANCE` of its peak."""
    peak = float(np.max(np.abs(h))) if h.size else 0.0
    if peak == 0.0:
        return h[:1]
    keep = np.flatnonzero(np.abs(h) > FIR_TOLERANCE * peak)
    return h[: int(keep[-1]) + 1]


def tap_paths(line: DelayLine) -> list[np.ndarray]:
    """Each tap's path on the grid, per unit coefficient: its FIR from the line's input, sample 0 the input's own instant.

    The pure delay by :func:`lagrange_delay`, then the tap's cells' poles and the summer's, each by the bilinear transform, times its
    cells' gains; cut at :data:`FIR_TOLERANCE` of its peak where it has a pole. A path with no pole is its delay's FIR exactly (one
    sample of 1 at a whole-sample delay).

    Parameters
    ----------
    line : DelayLine

    Returns
    -------
    list of numpy.ndarray
        One per tap.

    Examples
    --------
    >>> [p.tolist() for p in tap_paths(delay_line(3, 2, 1e-10))]
    [[1.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 0.0, 1.0]]
    """
    m = line.samples_per_ui
    fs = m / line.ui_s
    gain, pure = line.gain(), line.pure_delay_ui() * m
    out = []
    for i in range(line.n_taps):
        first, k = lagrange_delay(pure[i])
        poles = [f for f in line.cell_bandwidth_hz[:i] if math.isfinite(f)]
        if math.isfinite(line.summer_bandwidth_hz):
            poles.append(line.summer_bandwidth_hz)
        n = first + k.size + sum(_decay_samples(f, fs) for f in poles)
        h = np.zeros(n)
        h[first: first + k.size] = k
        for f in poles:
            h = sos_chunk(pole_sos(f, fs), h).y
        h = gain[i] * h if gain[i] != 1.0 else h
        out.append(_cut(h) if poles else h)
    return out


def summed_paths(line_firs, line: DelayLine) -> list[np.ndarray]:
    """Each tap's path through a line given by its own FIRs (a circuit's) and ``line``'s summer's pole.

    Parameters
    ----------
    line_firs : sequence of numpy.ndarray
        Each tap's FIR from the line's input to the summer, on ``line``'s grid.
    line : DelayLine
        Its summer's bandwidth and its grid; its cells are not read.

    Returns
    -------
    list of numpy.ndarray

    Examples
    --------
    >>> line = delay_line(2, 4, 1e-10, summer_bandwidth_hz=5e9)
    >>> [round(float(p.sum()), 9) for p in summed_paths([np.ones(1), np.array([0.0, 0.5, 0.5])], line)]
    [1.0, 1.0]
    """
    f = float(line.summer_bandwidth_hz)
    if not math.isfinite(f):
        return [np.asarray(h, dtype=float) for h in line_firs]
    fs = line.samples_per_ui / line.ui_s
    return [_cut(sos_chunk(pole_sos(f, fs), np.r_[h, np.zeros(_decay_samples(f, fs))]).y) for h in line_firs]


def ffe_fir(paths, taps) -> np.ndarray:
    """The line's FIR for its taps: sum_i c_i times tap i's path, as long as the longest path.

    Parameters
    ----------
    paths : sequence of numpy.ndarray
        :func:`tap_paths`.
    taps : array_like
        The coefficients applied, one per path.

    Returns
    -------
    numpy.ndarray

    Raises
    ------
    ValueError
        Not one coefficient per path.

    Examples
    --------
    >>> ffe_fir(tap_paths(delay_line(3, 2, 1e-10)), [-0.1, 1.0, -0.2]).tolist()
    [-0.1, 0.0, 1.0, 0.0, -0.2]
    """
    c = np.asarray(taps, dtype=float).ravel()
    if c.size != len(paths):
        raise ValueError(f"one coefficient per tap: {len(paths)} taps, {c.size} coefficients")
    fir = np.zeros(max(p.size for p in paths))
    for ci, p in zip(c, paths):
        fir[: p.size] += ci * p
    return fir


def analog_ffe_response(f_hz, taps, line: DelayLine) -> np.ndarray:
    """The line's analog response, the closed form sum_i c_i H_i(f) of the module's notes (the grid's FIR is its discretization).

    Parameters
    ----------
    f_hz : array_like
    taps : array_like
        One coefficient per tap.
    line : DelayLine

    Returns
    -------
    numpy.ndarray
        Complex, on ``f_hz``.

    Examples
    --------
    >>> line = delay_line(2, 16, 1e-10, cell_bandwidth_hz=2e10)
    >>> h = analog_ffe_response([0.0, 5e9], [0.0, 1.0], line)
    >>> round(float(abs(h[0])), 12), round(float(abs(h[1]) ** 2), 6)           # a pole at 2 f_b read at f_b / 2: 1 / (1 + 1 / 16)
    (1.0, 0.941176)
    """
    f = np.asarray(f_hz, dtype=float)
    c = np.asarray(taps, dtype=float).ravel()
    gain, pure = line.gain(), line.pure_delay_ui()
    h = np.zeros(f.shape, dtype=complex)
    pole = np.ones(f.shape, dtype=complex)
    for i in range(line.n_taps):
        if i:
            fk = line.cell_bandwidth_hz[i - 1]
            if math.isfinite(fk):
                pole = pole * zpk_response(f, allpole_zpk((1.0, 1.0), fk))
        h = h + c[i] * gain[i] * pole * np.exp(-2j * np.pi * f * pure[i] * line.ui_s)
    if math.isfinite(line.summer_bandwidth_hz):
        h = h * zpk_response(f, allpole_zpk((1.0, 1.0), line.summer_bandwidth_hz))
    return h


def decision_delay_ui(line: DelayLine, cursor: int) -> int:
    """The whole UI by which the decided symbol trails the line's input: the cursor tap's delay toward DC with the summer's, rounded
    (half up). The symbol whose response through the cursor's path the sampler reads nearest the instant at which it reads the pulse's
    cursor without the line; for the ideal line, ``cursor`` times the spacing.

    Parameters
    ----------
    line : DelayLine
    cursor : int

    Returns
    -------
    int

    Examples
    --------
    >>> decision_delay_ui(delay_line(3, 16, 1e-10), 1), decision_delay_ui(delay_line(3, 16, 1e-10, spacing_ui=0.5), 2)
    (1, 1)
    """
    return int(math.floor(float(line.dc_delay_ui()[int(cursor)]) + line.summer_delay_ui() + 0.5))


def _sinc(x: np.ndarray) -> np.ndarray:
    """sin(pi x) / (pi x), exactly 1 at 0 and exactly 0 at the other whole numbers."""
    out = np.sinc(x)
    whole = x == np.round(x)
    out[whole] = (x[whole] == 0).astype(float)
    return out


def noise_paths(paths, samples_per_ui: int, *, span_ui: int = NOISE_PATH_SPAN_UI) -> np.ndarray:
    """Each tap's path's response to a noise at the line's input, UI-spaced, for a solve (the rows of
    :class:`~linkelf.core.signal.dsp.basis.FfeBasis`'s ``noise_paths``).

    The noise is taken as band-limited to f_b / 2 with the UI-spaced autocorrelation a solve is given, so its UI-spaced samples are
    all of it: tap i's noise at a sampler instant is then sum_l n[l] u_i[k - l], with u_i[m] = sum_n p_i[n] sinc(m - n / M) the path's
    response read through the band (p_i its FIR). A whole-UI delay of d gives the unit impulse at d, exactly; a fraction of a UI a
    sinc's samples, kept over ``span_ui`` UI either side of the paths. Columns that are zero in every row at either end are dropped,
    so a line of whole-UI delays gives the ideal FIR's rows, the identity.

    Parameters
    ----------
    paths : sequence of numpy.ndarray
        :func:`tap_paths`.
    samples_per_ui : int
    span_ui : int, default :data:`NOISE_PATH_SPAN_UI`

    Returns
    -------
    numpy.ndarray
        Shape (n_taps, n_u): row i is tap i's path, column j its response at UI lag j less the first column's.

    Examples
    --------
    >>> noise_paths(tap_paths(delay_line(3, 4, 1e-10)), 4).tolist()
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    >>> u = noise_paths(tap_paths(delay_line(2, 4, 1e-10, spacing_ui=1.5)), 4)
    >>> u.shape, round(float(np.sum(u[1] ** 2)), 2)                         # a half UI's sinc: its variance within 1 %
    ((2, 67), 0.99)
    """
    m = int(samples_per_ui)
    last = max(p.size for p in paths)
    lags = np.arange(-int(span_ui), int(math.ceil(last / m)) + int(span_ui) + 1)
    rows = np.zeros((len(paths), lags.size))
    for i, p in enumerate(paths):
        n = np.flatnonzero(p)
        if n.size:
            rows[i] = _sinc(lags[:, None] - n[None, :] / m) @ p[n]
    used = np.flatnonzero(np.any(rows != 0.0, axis=0))
    return rows[:, used[0]: used[-1] + 1] if used.size else rows[:, :1]
