"""Timing sources: dual-Dirac, duty cycle, bounded, periodic, frequency offset, spread spectrum.

Each is the level of a noise declaration (:mod:`linkelf.core.noise.declarations`) at a clock
point. A frequency offset and a spread-spectrum clock are drifts, not noise: the time domain realizes them as the
clock's phase (:func:`linkelf.core.noise.streams.jitter_new`), the statistical view has no distribution for them
(:func:`timing_distribution` refuses them) and takes the receiver's clock recovery to track them; what a CDR leaves of
them is the dual-loop study's.

**Two levels of jitter**. A clock that takes jitter, a :class:`~linkelf.blocks.transmitter.PamTransmitter` or a
:class:`~linkelf.blocks.receiver.Sampler`, takes it at either of two levels, and both are supported. The lumped level is the
specification's view, IEEE Std 802.3's and Annex 93A's: a random jitter, RMS (``jitter_rj_ui``, sigma_RJ), and a dual-Dirac jitter
(``jitter_dd_ui``, A_DD), plus or minus A_DD independently per UI. The level of the mechanisms is these timing sources, in the block's
``jitter_extra``: a duty-cycle distortion, a bounded jitter, periodic tones, a frequency offset, a spread-spectrum sweep; and
``jitter_sources``, timing spectra such as a clock's phase noise. A dual-Dirac is a fit to the bounded jitter that does not depend on
the data: mostly a duty-cycle distortion (two values, alternating by UI) and periodic jitter (an arcsine law, whose tails it fits),
with bounded jitter coupled from elsewhere. So a block given both a dual-Dirac at the lumped level and one of those mechanisms may
count the same jitter twice, for every level a block holds is applied. Such a block warns once when it is built, a
:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` naming the block, its A_DD and the sources (a :class:`DutyCycle`, a
:class:`BoundedJitter`, a :class:`PeriodicJitter`, or a :class:`DualDirac`), and nothing else changes: keep one level,
``jitter_dd_ui`` 0 with the mechanisms, or the lumped term without them. Not warned: a :class:`FrequencyOffset` or a
:class:`SpreadSpectrum` (drifts, which a dual-Dirac does not fit), ``jitter_sources``, a random jitter beside either level, a source of
size zero, and the mechanisms with ``jitter_dd_ui`` 0. A :class:`DualDirac` is not a level a block takes in ``jitter_extra`` (its
dual-Dirac is ``jitter_dd_ui``, where a declared one is placed): it is refused there as before, and beside a ``jitter_dd_ui`` it warns
first, the same jitter given twice. The sinusoid a jitter tolerance or stressed-input test adds to its transmitter beside the
transmitter's own dual-Dirac is the test's applied stress, not the device's jitter counted twice, so the builders that add one do not
warn (:func:`linkelf.system.rx_jitter_tolerance.case_transmitter`, :func:`linkelf.engines.timedomain.jtol.sj_runner`, the NRZ
reference link's jitter tolerance and transfer); nor does the linearized screen's stand-in, whose sampler carries the transmitter's
jitter beside its own, each once (:func:`linkelf.engines.statistical.patterns.linearized_walk`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

__all__ = ["DualDirac", "DutyCycle", "dcd_from_duty_cycle", "BoundedJitter", "PeriodicJitter", "FrequencyOffset",
           "SSC_SPREADS", "SSC_SHAPES", "SpreadSpectrum", "timing_distribution", "jitter_keywords"]

#: the spread types of :class:`SpreadSpectrum`: the frequency swept below nominal, or about it
SSC_SPREADS = ("down", "centre")

#: the modulation profiles of :class:`SpreadSpectrum` (the frequency against time over one period)
SSC_SHAPES = ("triangular",)


@dataclass(frozen=True)
class DualDirac:
    """Bounded timing noise: +-``amplitude`` with probability 1/2 each, independent per UI (A_DD)."""

    amplitude: float


@dataclass(frozen=True)
class DutyCycle:
    """Duty-cycle distortion of a clock, peak to peak in UI: +pp/2 at even UIs, -pp/2 at odd
    UIs (:func:`linkelf.core.noise.streams.jitter_new`, ``dcd_ui``), so even UIs last 1 - pp UI and odd UIs 1 + pp
    UI. A negative ``pp`` swaps the two; its size is the same distortion. From a duty-cycle percentage:
    :func:`dcd_from_duty_cycle`."""

    pp: float


def dcd_from_duty_cycle(percent: float) -> float:
    """The ``pp`` of :class:`DutyCycle` for a half-rate clock of a given duty cycle.

    Parameters
    ----------
    percent : float
        Duty cycle d in percent, the clock's high time over its period, between 0 and 100.

    Returns
    -------
    float
        pp = 1 - 2 d, in UI: 0 at 50 %, and abs(pp) = abs(2 d - 1).

    Notes
    -----
    A half-rate clock launches one UI on each edge: its period is 2 UI, its high time 2 d UI and its
    low time 2 (1 - d) UI. Convention here: the high time launches the even UIs, as a clock whose rising edge
    is at UI 0. :class:`DutyCycle` puts the start of even UIs at +pp/2 and of odd UIs at -pp/2
    (:func:`linkelf.core.noise.streams.pattern_noise_new`), so an even UI lasts 1 - pp; setting that to 2 d gives
    pp = 1 - 2 d. So below 50 % pp is positive and the even UIs are the short ones, above 50 % pp is negative
    and they are the long ones. The sign only says which UIs those are; a shift by one UI swaps them, and
    the statistical view (:func:`timing_distribution`) has the same two lines either way.

    A clock that launches on one edge only has no such alternation, so this does not apply to it.

    Examples
    --------
    >>> dcd_from_duty_cycle(50.0)
    0.0
    >>> round(dcd_from_duty_cycle(45.0), 12), round(dcd_from_duty_cycle(55.0), 12)
    (0.1, -0.1)
    """
    if not 0 < percent < 100:
        raise ValueError("a duty cycle in percent is between 0 and 100")
    return 1.0 - float(percent) / 50.0


@dataclass(frozen=True)
class BoundedJitter:
    """Bounded uncorrelated jitter of bound ``amplitude`` (UI): a uniform or PRBS source through a
    normalized FIR (:func:`linkelf.core.noise.streams.bounded_noise_new`)."""

    amplitude: float
    kind: Literal["uniform", "prbs"] = "uniform"
    prbs_order: int = 7
    fir: tuple = (1.0,)


@dataclass(frozen=True)
class PeriodicJitter:
    """Periodic jitter: tones ``(amplitude_ui, f_hz)`` or ``(amplitude_ui, f_hz, phase_rad)``, summed."""

    tones: tuple

    def __post_init__(self):
        object.__setattr__(self, "tones", tuple(tuple(float(v) for v in t) for t in self.tones))
        if any(len(t) not in (2, 3) for t in self.tones):
            raise ValueError("each tone is (amplitude_ui, f_hz) or (amplitude_ui, f_hz, phase_rad)")


@dataclass(frozen=True)
class FrequencyOffset:
    """A clock's frequency offset in ppm (positive: the clock is slow, so its phase against the nominal
    UI grid grows by ppm 1e-6 UI per UI). Not noise but a drift; only a clock recovery loop tracks it."""

    ppm: float


def _check_ssc(deviation_ppm, rate_hz, spread, shape, phase_cycles):
    """The refusals of a spread-spectrum clock, shared by :class:`SpreadSpectrum` and its stream."""
    d, r, p = float(deviation_ppm), float(rate_hz), float(phase_cycles)
    if spread not in SSC_SPREADS:
        raise ValueError(f"spread must be one of {SSC_SPREADS}, not {spread!r}")
    if shape not in SSC_SHAPES:
        raise ValueError(f"shape must be one of {SSC_SHAPES}, not {shape!r}")
    if not (np.isfinite(r) and r > 0):
        raise ValueError(f"the modulation rate_hz must be positive and finite, not {rate_hz!r}")
    if not (np.isfinite(d) and abs(d) < 1e6):
        raise ValueError(f"deviation_ppm must be finite and below 1e6 ppm in size, not {deviation_ppm!r}")
    if spread == "down" and d > 0:
        raise ValueError(f"a down-spread lowers the frequency: its deviation_ppm is negative or 0, not {d:g}")
    if spread == "centre" and d < 0:
        raise ValueError(f"a centre-spread sweeps +-deviation_ppm about nominal: give its size, positive or 0, not {d:g}")
    if not np.isfinite(p):
        raise ValueError("phase_cycles must be finite")


@dataclass(frozen=True)
class SpreadSpectrum:
    """Spread-spectrum clocking: the clock's frequency swept by a periodic profile at a modulation rate.

    IEEE 802.3 does not use spread spectrum; the numbers of any example here are illustrative. The level belongs to the
    receiver's sampling clock, as :class:`FrequencyOffset` does (the relative drift of the two clocks).

    Parameters
    ----------
    deviation_ppm : float
        The frequency's extreme deviation from nominal, ppm, signed as the frequency: a down-spread sweeps between 0 and
        ``deviation_ppm`` (negative or 0, e.g. -5000 for 0 to -0.5 %), a centre-spread between -``deviation_ppm`` and
        +``deviation_ppm`` (positive or 0). (:class:`FrequencyOffset` counts the other way: its positive ppm is a slow
        clock.)
    rate_hz : float
        The modulation rate: one period of the profile every 1 / ``rate_hz`` seconds.
    spread : {"down", "centre"}, default "down"
    shape : {"triangular"}, default "triangular"
        The profile: the frequency linear in time between its extremes (:data:`SSC_SHAPES` leaves room for others).
    phase_cycles : float, default 0
        Where in its period the profile is at time 0, in cycles; 0 is the top of the sweep (the highest frequency).

    Notes
    -----
    With the unit triangle w(u) = 1 - 4 u on [0, 1/2] and 4 u - 3 on [1/2, 1), period 1 (1 at the top, -1 at the bottom)
    and u = ``phase_cycles`` + ``rate_hz`` t, the frequency's fractional deviation is y(t) = d w(u) for a centre-spread
    and y(t) = d (1 - w(u)) / 2 for a down-spread, d = ``deviation_ppm`` 1e-6. The clock's phase against the nominal UI
    grid, in UI and positive later, is minus the integral of y times the symbol rate, zero at time 0
    (:func:`linkelf.core.noise.streams.spread_spectrum_new`): piecewise parabolic. A centre-spread's phase is bounded,
    f_baud d / (4 ``rate_hz``) UI peak to peak; a down-spread's mean frequency is d / 2, so its phase drifts by -d / 2 UI
    per UI, as ``FrequencyOffset(-deviation_ppm / 2)``, plus a bounded part half the centre-spread's.

    Examples
    --------
    >>> s = SpreadSpectrum(-5000.0, 30e3)
    >>> s.frequency_ppm([0.0, 1 / 120e3, 1 / 60e3, 1 / 30e3]).round(9).tolist()
    [0.0, -2500.0, -5000.0, 0.0]
    >>> SpreadSpectrum(2500.0, 30e3, "centre").frequency_ppm([0.0, 1 / 60e3]).tolist()
    [2500.0, -2500.0]
    """

    deviation_ppm: float
    rate_hz: float
    spread: Literal["down", "centre"] = "down"
    shape: Literal["triangular"] = "triangular"
    phase_cycles: float = 0.0

    def __post_init__(self):
        _check_ssc(self.deviation_ppm, self.rate_hz, self.spread, self.shape, self.phase_cycles)
        for k in ("deviation_ppm", "rate_hz", "phase_cycles"):
            object.__setattr__(self, k, float(getattr(self, k)))

    def frequency_ppm(self, t_s):
        """The frequency's deviation from nominal at times ``t_s`` (s), ppm (the profile itself, not integrated)."""
        u = self.phase_cycles + self.rate_hz * np.asarray(t_s, dtype=float)
        v = u - np.floor(u)
        w = np.where(v <= 0.5, 1.0 - 4.0 * v, 4.0 * v - 3.0)                  # the unit triangle, 1 at the top
        if self.spread == "centre":
            return self.deviation_ppm * w + 0.0                                  # no negative zeros
        return self.deviation_ppm * (1.0 - w) / 2.0 + 0.0


# ------------------------------------------------------------------ clock jitter levels

def _arcsine_bins(amplitude, edges):
    """Probability of A sin(theta), theta uniform, in each bin of ``edges``."""
    a = float(abs(amplitude))
    return np.diff(np.arcsin(np.clip(edges / a, -1.0, 1.0))) / np.pi


def timing_distribution(level, n_bins: int = 257):
    """The distribution (marginal, per UI) of a bounded timing level, for the statistical view.

    Parameters
    ----------
    level : DualDirac, DutyCycle, BoundedJitter or PeriodicJitter
    n_bins : int, default 257
        Bins over the bound for the continuous levels (odd, so 0 is a bin centre).

    Returns
    -------
    tuple of numpy.ndarray
        ``(x_ui, p)``: values and probabilities. Dual-Dirac and duty-cycle levels are two lines at
        +-amplitude and +-pp/2; a uniform source is flat over its bound; a PRBS source is +-1 per tap
        with probability 1/2 each (the PRBS's one extra 1 per period neglected), its sign combinations
        listed exactly; uniform taps and tones (a tone A sin is the arcsine law) are convolved on a
        common grid of bin centres.

    Examples
    --------
    >>> x, p = timing_distribution(DutyCycle(0.04))
    >>> x.tolist(), p.tolist()
    ([-0.02, 0.02], [0.5, 0.5])
    >>> x, p = timing_distribution(PeriodicJitter(((0.1, 1e6),)), n_bins=101)
    >>> round(float(np.sum(p)), 12), round(float(np.sum(p * x**2) / (0.1**2 / 2)), 2)
    (1.0, 1.0)
    """
    if isinstance(level, DualDirac):
        a = float(level.amplitude)
        return np.array([-a, a]), np.array([0.5, 0.5])
    if isinstance(level, DutyCycle):
        a = abs(float(level.pp)) / 2
        return np.array([-a, a]), np.array([0.5, 0.5])
    if isinstance(level, FrequencyOffset):
        raise ValueError("a frequency offset is a drift, not a distribution")
    if isinstance(level, SpreadSpectrum):
        raise ValueError("a spread-spectrum clock is a drift, not a distribution: the receiver's clock recovery tracks it")
    if isinstance(level, BoundedJitter):
        w = np.asarray(level.fir, dtype=float)
        w = np.abs(w) / np.sum(np.abs(w)) * float(level.amplitude)
        parts = [("uniform" if level.kind == "uniform" else "lines", wi) for wi in w if wi > 0]
    elif isinstance(level, PeriodicJitter):
        parts = [("arcsine", abs(t[0])) for t in level.tones if t[0]]
    else:
        raise TypeError(f"no distribution for {type(level).__name__}")
    bound = sum(b for _, b in parts)
    if bound == 0:
        return np.zeros(1), np.ones(1)
    if all(k == "lines" for k, _ in parts) and len(parts) <= 16:          # exact: every sign combination
        b = np.array([w for _, w in parts])
        signs = 1 - 2 * ((np.arange(2 ** b.size)[:, None] >> np.arange(b.size)) & 1)
        vals = np.round(signs @ b, 15)
        x, counts = np.unique(vals, return_counts=True)
        return x, counts / counts.sum()
    half = int(n_bins) // 2
    h = bound / half
    x = np.arange(-half, half + 1) * h
    edges = np.r_[x - h / 2, x[-1] + h / 2]
    p = np.zeros(x.size)
    p[half] = 1.0
    for kind, b in parts:
        if kind == "uniform":
            q = np.diff(np.clip(edges, -b, b)) / (2 * b)
        elif kind == "lines":
            q = np.zeros(x.size)
            j = int(round(b / h))
            q[half - j] += 0.5
            q[half + j] += 0.5
        else:
            q = _arcsine_bins(b, edges)
        p = np.convolve(p, q)[half: half + x.size]
    return x, p / p.sum()


def jitter_keywords(levels) -> dict:
    """Keyword arguments of :func:`linkelf.core.noise.streams.jitter_new` for a sequence of clock levels.

    Parameters
    ----------
    levels : sequence of DutyCycle, BoundedJitter, PeriodicJitter, FrequencyOffset, SpreadSpectrum
        Duty-cycle distortions add (peak to peak), tones are concatenated, frequency offsets add,
        spread-spectrum profiles are concatenated (their phases add); at most one bounded level.

    Returns
    -------
    dict

    Examples
    --------
    >>> jitter_keywords([DutyCycle(0.02), PeriodicJitter(((0.1, 1e6),)), FrequencyOffset(100.0)])
    {'dcd_ui': 0.02, 'pj': ((0.1, 1000000.0),), 'freq_offset_ppm': 100.0}
    >>> jitter_keywords([SpreadSpectrum(-5000.0, 30e3)])
    {'ssc': ((-5000.0, 30000.0, 'down', 'triangular', 0.0),)}
    """
    out: dict = {}
    tones: list = []
    ssc: list = []
    for lv in levels:
        if isinstance(lv, DutyCycle):
            out["dcd_ui"] = out.get("dcd_ui", 0.0) + float(lv.pp)
        elif isinstance(lv, PeriodicJitter):
            tones += list(lv.tones)
        elif isinstance(lv, FrequencyOffset):
            out["freq_offset_ppm"] = out.get("freq_offset_ppm", 0.0) + float(lv.ppm)
        elif isinstance(lv, SpreadSpectrum):
            ssc.append((lv.deviation_ppm, lv.rate_hz, lv.spread, lv.shape, lv.phase_cycles))
        elif isinstance(lv, BoundedJitter):
            if "buj_ui" in out:
                raise ValueError("at most one bounded uncorrelated jitter level per clock")
            out.update(buj_ui=float(lv.amplitude), buj_kind=lv.kind, buj_prbs_order=int(lv.prbs_order),
                       buj_fir=tuple(lv.fir))
        else:
            raise TypeError(f"not a clock jitter level: {type(lv).__name__}")
    if tones:
        out["pj"] = tuple(tones)
    if ssc:
        out["ssc"] = tuple(ssc)
    return {k: out[k] for k in ("dcd_ui", "buj_ui", "buj_kind", "buj_prbs_order", "buj_fir", "pj",
                                "freq_offset_ppm", "ssc") if k in out}
