"""Timing sources: dual-Dirac, duty cycle, lane skew, bounded, periodic, frequency offset, spread spectrum.

Each is the level of a noise declaration (:mod:`linkelf.core.noise.declarations`) at a clock
point. A frequency offset and a spread-spectrum clock are drifts, not noise: the time domain realizes them as the
clock's phase (:func:`linkelf.core.noise.streams.jitter_new`), the statistical view has no distribution for them
(:func:`timing_distribution` refuses them) and takes the receiver's clock recovery to track them; what a CDR leaves of
them is the dual-loop study's.

**Two levels of jitter**. A clock that takes jitter, a :class:`~linkelf.blocks.transmitter.PamTransmitter` or a
:class:`~linkelf.blocks.receiver.Sampler`, takes it at either of two levels, and both are supported. The lumped level is the
specification's view, IEEE Std 802.3's and Annex 93A's: a random jitter, RMS (``jitter_rj_ui``, sigma_RJ), and a dual-Dirac jitter
(``jitter_dd_ui``, A_DD), plus or minus A_DD independently per UI. The level of the mechanisms is these timing sources, in the block's
``jitter_extra``: a duty-cycle distortion, the skew of interleaved lanes, a bounded jitter, periodic tones, a frequency offset, a
spread-spectrum sweep; and ``jitter_sources``, timing spectra such as a clock's phase noise. A dual-Dirac is a fit to the bounded
jitter that does not depend on the data: mostly a duty-cycle distortion (two values, alternating by UI) and periodic jitter (an arcsine law,
whose tails it fits), with bounded jitter coupled from elsewhere. So a block given both a dual-Dirac at the lumped level and one of those
mechanisms may count the same jitter twice, for every level a block holds is applied. Such a block warns once when it is built, a
:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning` naming the block, its A_DD and the sources (a :class:`DutyCycle`, a
:class:`LaneSkew`, a :class:`BoundedJitter`, a :class:`PeriodicJitter`, or a :class:`DualDirac`), and nothing else changes: keep
one level, ``jitter_dd_ui`` 0 with the mechanisms, or the lumped term without them. Not warned: a :class:`FrequencyOffset` or a
:class:`SpreadSpectrum` (drifts, which a dual-Dirac does not fit), a source of size zero, and the mechanisms with ``jitter_dd_ui`` 0.
A :class:`DualDirac` is not a level a block takes in ``jitter_extra`` (its
dual-Dirac is ``jitter_dd_ui``, where a declared one is placed): it is refused there as before, and beside a ``jitter_dd_ui`` it warns
first, the same jitter given twice. The sinusoid a jitter tolerance or stressed-input test adds to its transmitter beside the
transmitter's own dual-Dirac is the test's applied stress, not the device's jitter counted twice, so the builders that add one do not
warn (:func:`linkelf.system.rx_jitter_tolerance.case_transmitter`, :func:`linkelf.engines.timedomain.jtol.sj_runner`, the NRZ
reference link's jitter tolerance and transfer).

**One home per jitter**. Each jitter belongs to one clock (the transmitter's, the sampler's or the clock recovery's)
and is given there once, as a model (mechanisms, a spectrum, a phase-noise profile) or as numbers, never both. Besides that pair,
a block warns (the same :class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`) for the other pairs that are often the
same jitter given twice (:func:`overlapping_inputs`): a random jitter beside a timing spectrum with a white floor, or beside a clock's
phase-noise profile (whose own random part a ``jitter_rj_ui`` read from it, such as a PLL's tracked jitter, repeats); a dual-Dirac
beside a timing spectrum; a transmitter's ``ddj_ui`` beside its dual-Dirac; a duty-cycle distortion beside lane skew, or two of either,
on one clock (a clock path's
:meth:`~linkelf.core.noise.clock_distribution.ClockPathJitter.duty_cycle` beside the block's own). A link warns when its transmitter and its
sampler hold the same jitter (:func:`shared_between_clocks`), and a clock that holds a PLL's supply both in the PLL's profile and
in a supply jitter is refused (:func:`supply_counted_twice`). Where a run cannot take an input, it says so by a
:class:`JitterNotTakenWarning` naming it.

**The band rule**. A timing spectrum is the phase noise of a clock read once per UI, defined from 0 to f_b / 2. A table
that runs past f_b / 2 is folded into that band (:func:`fold_to_band`), as reading a clock at its edges aliases it: the jitter per
UI keeps the whole table's variance, in the statistical walk and in every time-domain generator alike, and the block warns with
the share above f_b / 2 (:class:`JitterBandWarning`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

from linkelf.warn import LinkElfWarning

__all__ = ["DualDirac", "DutyCycle", "LaneSkew", "dcd_from_duty_cycle", "BoundedJitter", "PeriodicJitter", "FrequencyOffset",
           "SSC_SPREADS", "SSC_SHAPES", "SpreadSpectrum", "timing_distribution", "jitter_keywords", "JitterNotTakenWarning",
           "UntrackedJitterWarning", "JitterBandWarning", "BAND_RTOL", "past_band", "fold_to_band", "share_above", "overlapping_inputs", "shared_between_clocks",
           "supply_counted_twice"]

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
    :func:`dcd_from_duty_cycle`.

    It is a jitter of edges: the even and odd edges of a half-rate clock. On a sampler it moves the sampling instants, as said.
    On a transmitter it is described by ``jitter_mode="edge"``, where each transition moves by its own offset. In
    ``jitter_mode="pulse"`` the offsets move whole pulses, and an edge between symmetric levels (NRZ, PAM4's outer pair) moves
    by the mean of an even and an odd offset, which is 0: no duty-cycle distortion appears there, and twice the asked value
    appears on a transition between an outer level and its neighbour. A time-domain run with a pulse-mode transmitter given
    one warns."""

    pp: float


@dataclass(frozen=True)
class LaneSkew:
    """The timing skew of M interleaved lanes of a converter, in UI: UI k is taken by lane k mod M, by the UI's own index, and moved by
    that lane's offset about the lanes' mean (:attr:`values_ui`).

    The lanes' mean is a delay of the whole clock, which a sampling phase or a clock recovery sets and no jitter holds, so it is taken
    out and stated (:attr:`mean_ui`). A positive offset is later: on a sampler a later sampling instant, on a transmitter a later launch
    of that UI. Two lanes are a duty-cycle distortion: ``LaneSkew((pp / 2, -pp / 2))`` is :class:`DutyCycle` of ``pp`` to the bit, and what
    :class:`DutyCycle` says of a transmitter's two jitter modes holds here. The lanes' offsets in voltage and their gains are the
    converter's (:class:`~linkelf.core.signal.ams.converter.ConverterErrors`); the skew is given here alone.

    A sine of frequency f sampled or launched with skew tau keeps the images at +-f + m f_b / M with the SNDR
    1 / ((2 pi f)^2 var(tau)), tau in seconds, its variance about the mean over the lanes, for 2 pi f tau well below 1.

    Parameters
    ----------
    offsets_ui : sequence of float
        Each lane's timing offset, UI, lane 0 first: one per lane.

    Examples
    --------
    >>> s = LaneSkew((0.03, 0.01, 0.02, 0.02))
    >>> s.lanes, round(s.mean_ui, 12), [round(v, 12) for v in s.values_ui], round(s.rms_ui, 6)
    (4, 0.02, [0.01, -0.01, 0.0, 0.0], 0.007071)
    >>> LaneSkew((0.01, -0.01)).values_ui
    (0.01, -0.01)
    """

    offsets_ui: tuple

    def __post_init__(self):
        v = np.asarray(self.offsets_ui, dtype=float)
        if v.ndim != 1 or v.size == 0 or not np.all(np.isfinite(v)):
            raise ValueError("offsets_ui must be a row of finite numbers, one per lane")
        object.__setattr__(self, "offsets_ui", tuple(v.tolist()))

    @classmethod
    def drawn(cls, lanes: int, rms_ui: float, seed: int = 0) -> "LaneSkew":
        """A part whose lanes' offsets are drawn, independent normal values of standard deviation ``rms_ui``, the same for the same seed
        and independent of the offsets and gains :func:`~linkelf.core.signal.ams.converter.drawn_lanes` draws from it. With the mean taken
        out, the variance over the lanes is (1 - 1 / M) ``rms_ui``^2 on average over many parts.

        Examples
        --------
        >>> LaneSkew.drawn(4, 0.01, seed=2) == LaneSkew.drawn(4, 0.01, seed=2), LaneSkew.drawn(8, 0.01).lanes
        (True, 8)
        """
        if int(lanes) != lanes or lanes < 1:
            raise ValueError("lanes must be a whole number, at least 1")
        if not rms_ui >= 0:
            raise ValueError("rms_ui must be at least 0")
        rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(1,)))
        return cls(tuple(float(rms_ui) * rng.normal(size=int(lanes))))

    @property
    def lanes(self) -> int:
        """The number of lanes M."""
        return len(self.offsets_ui)

    @property
    def mean_ui(self) -> float:
        """The lanes' mean offset, UI, which is taken out: a delay of the whole clock."""
        return float(np.mean(self.offsets_ui))

    @property
    def values_ui(self) -> tuple:
        """Each lane's offset about the lanes' mean, UI: what moves the UIs."""
        if len(set(self.offsets_ui)) == 1:                         # equal lanes: none, whatever the mean's rounding
            return (0.0,) * self.lanes
        mean = self.mean_ui
        return tuple(v - mean for v in self.offsets_ui)

    @property
    def rms_ui(self) -> float:
        """The RMS of :attr:`values_ui` over the lanes, UI."""
        return float(np.sqrt(np.mean(np.square(self.values_ui))))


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
    level : DualDirac, DutyCycle, LaneSkew, BoundedJitter or PeriodicJitter
    n_bins : int, default 257
        Bins over the bound for the continuous levels (odd, so 0 is a bin centre).

    Returns
    -------
    tuple of numpy.ndarray
        ``(x_ui, p)``: values and probabilities. Dual-Dirac and duty-cycle levels are two lines at
        +-amplitude and +-pp/2; lane skew is a line per lane at its offset about the mean; a uniform
        source is flat over its bound; a PRBS source is +-1 per tap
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
    if isinstance(level, LaneSkew):
        return np.sort(level.values_ui), np.full(level.lanes, 1.0 / level.lanes)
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
    levels : sequence of DutyCycle, LaneSkew, BoundedJitter, PeriodicJitter, FrequencyOffset, SpreadSpectrum
        Duty-cycle distortions add (peak to peak), lane skews add (each with its own lanes, its mean taken out), tones
        are concatenated, frequency offsets add,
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
    >>> jitter_keywords([LaneSkew((0.01, -0.01, 0.0))])
    {'lane_skew_ui': ((0.01, -0.01, 0.0),)}
    """
    out: dict = {}
    skews: list = []
    tones: list = []
    ssc: list = []
    for lv in levels:
        if isinstance(lv, DutyCycle):
            out["dcd_ui"] = out.get("dcd_ui", 0.0) + float(lv.pp)
        elif isinstance(lv, LaneSkew):
            skews.append(lv.values_ui)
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
    if skews:
        out["lane_skew_ui"] = tuple(skews)
    if tones:
        out["pj"] = tuple(tones)
    if ssc:
        out["ssc"] = tuple(ssc)
    return {k: out[k] for k in ("dcd_ui", "lane_skew_ui", "buj_ui", "buj_kind", "buj_prbs_order", "buj_fir", "pj",
                                "freq_offset_ppm", "ssc") if k in out}


# ------------------------------------------------------------------ one home per jitter, and the band rule

class JitterNotTakenWarning(LinkElfWarning):
    """A run leaves out a jitter input that a block on its link holds: raised by the run, once per input it leaves
    out, naming the block and the input, and the same words are in the result's warnings (a walk's ``warnings``, a time-domain run's
    ``provenance.warnings``). Nothing is refused and no value changes: the run's figure holds everything else.

    Examples
    --------
    >>> issubclass(JitterNotTakenWarning, LinkElfWarning), issubclass(JitterNotTakenWarning, UserWarning)
    (True, True)
    """


class UntrackedJitterWarning(LinkElfWarning):
    """A run of a link that has no clock recovery, whose transmitter (the through path's, or a crosstalk path's) states jitter: that
    jitter reaches the decision untracked, its slow part counted in full where a receiver's clock recovery would follow it.
    Raised by the run (a walk, a time-domain run), once per transmitter, naming it and its inputs; the
    result's warnings are as before. Nothing is refused and no value changes.

    Quiet where the figure is already tracked (rule 3): a sheet's ``sigma_RJ`` and ``A_DD`` that the transmitter holds, a walk given
    a sheet's parameters, and the runs a compliance builder makes of its own stressed link, whose transmitter states the clause's
    stress as measured through a reference clock recovery (the builder says so explicitly). A :class:`~linkelf.blocks.clock.base.ClockRecovery`
    on the link tracks it, in ``mode="stated"`` through its design's transfer alone, with no jitter of its own.

    Examples
    --------
    >>> issubclass(UntrackedJitterWarning, LinkElfWarning), issubclass(UntrackedJitterWarning, UserWarning)
    (True, True)
    """


class JitterBandWarning(LinkElfWarning):
    """A clock's timing spectrum (a ``jitter_sources`` table) holds density above half the symbol rate (the band rule):
    a clock read once per UI aliases it into 0 to f_b / 2, so every engine folds it there (:func:`fold_to_band`) and the jitter per
    UI keeps the whole table's variance. Raised when the block is built, naming the block, the source and the share of its variance
    above f_b / 2.

    Examples
    --------
    >>> issubclass(JitterBandWarning, LinkElfWarning)
    True
    """


def _table(f_hz, psd):
    f = np.asarray(f_hz, dtype=float).ravel()
    s = np.asarray(psd, dtype=float).ravel()
    if f.size == 0 or f.size != s.size or np.any(np.diff(f) <= 0) or f[0] < 0:
        raise ValueError("a table's frequencies are 0 or above and increase strictly, one density each")
    return f, s


def _held(x, f, s):
    """The table read as every engine reads one: linear between its points, its first value below them, 0 above."""
    return np.interp(x, f, s, left=s[0], right=0.0)


#: a table whose last point lies within this relative distance of the band's top ends at it: 0.5 / ui_s and f_b / 2 differ by
#: rounding at some rates (64 GBd: 3.8e-6 Hz), and a table a profile tabulates to f_b / 2 is not past the band
BAND_RTOL = 1e-9


def past_band(f_last_hz, top_hz) -> bool:
    """Whether a table that ends at ``f_last_hz`` runs past the band's top ``top_hz``, beyond rounding (:data:`BAND_RTOL`).

    Examples
    --------
    >>> past_band(32e9, 0.5 / (1 / 64e9)), past_band(32.1e9, 32e9)
    (False, True)
    """
    return float(f_last_hz) > float(top_hz) * (1.0 + BAND_RTOL)


def fold_to_band(f_hz, psd, top_hz) -> tuple:
    """A one-sided density table with its part above ``top_hz`` folded into 0 to ``top_hz``, as reading a clock 2 ``top_hz`` times a
    second (once per UI, ``top_hz`` = f_b / 2) aliases it: S(f) + sum over m >= 1 of S(m f_s - f) + S(m f_s + f), f_s = 2
    ``top_hz`` (the band rule).

    The table is read as every engine reads one (linear between its points, its first value below them, 0 above); the folded table
    holds a point at every alias of the table's points, so read linearly it is the folded density exactly, and its variance over 0
    to ``top_hz`` is the whole table's. A table that ends at or below ``top_hz`` (within rounding, :func:`past_band`) is returned as
    it is.

    Parameters
    ----------
    f_hz, psd : array_like
        The table: increasing frequencies, 0 or above, and the one-sided density on them.
    top_hz : float
        The band's top, f_b / 2 for a timing table.

    Returns
    -------
    tuple of numpy.ndarray
        ``(f_hz, psd)`` on 0 to ``top_hz``.

    Examples
    --------
    A white table to twice the band's top keeps its variance, now in the band (and twice its density there):

    >>> f, s = fold_to_band([0.0, 2.0], [1.0, 1.0], 0.5)
    >>> f.tolist(), s.tolist()
    ([0.0, 0.5], [4.0, 4.0])
    >>> f, s = fold_to_band([0.0, 0.5], [1.0, 1.0], 0.5)
    >>> f.tolist(), s.tolist()
    ([0.0, 0.5], [1.0, 1.0])
    """
    f, s = _table(f_hz, psd)
    top = float(top_hz)
    if not top > 0:
        raise ValueError("the band's top is positive")
    if not past_band(f[-1], top):
        return f, s
    fs = 2.0 * top
    r = np.mod(f, fs)
    cuts = np.unique(np.r_[0.0, np.where(r <= top, r, fs - r), top, f[f <= top]])
    cuts = cuts[(cuts >= 0.0) & (cuts <= top)]
    terms = int(np.ceil(f[-1] / fs + 0.5))

    def folded(x):
        out = _held(x, f, s)
        for m in range(1, terms + 1):
            out = out + _held(m * fs - x, f, s) + _held(m * fs + x, f, s)
        return out

    # between two cuts every term is linear, so the folded density is too; at a cut it may jump (the table drops to 0 past its last
    # point), so each piece is read inside its interval and carried to its ends, and a jump is a step of a billionth of the piece
    a, b = cuts[:-1], cuts[1:]
    d = 1e-9 * (b - a)
    va, vb = folded(a + d), folded(b - d)
    slope = (vb - va) / (b - a - 2 * d)
    left, right = va - slope * d, vb + slope * d
    xs, ys = [a[0]], [left[0]]
    for i in range(a.size):
        if i + 1 < a.size and not np.isclose(right[i], left[i + 1], rtol=1e-12, atol=0.0):
            xs += [b[i] - d[i], b[i]]
            ys += [right[i], left[i + 1]]
        else:
            xs.append(b[i])
            ys.append(right[i] if i + 1 == a.size else 0.5 * (right[i] + left[i + 1]))
    return np.asarray(xs, dtype=float), np.maximum(np.asarray(ys, dtype=float), 0.0)


def share_above(f_hz, psd, top_hz) -> float:
    """The share of a table's variance above ``top_hz`` (read as every engine reads a table): what :func:`fold_to_band` moves into
    the band. 0 for a table that ends at or below ``top_hz`` or holds no variance.

    Examples
    --------
    >>> share_above([0.0, 2.0], [1.0, 1.0], 0.5), share_above([0.0, 0.5], [1.0, 1.0], 0.5)
    (0.75, 0.0)
    """
    f, s = _table(f_hz, psd)
    if not past_band(f[-1], top_hz):
        return 0.0
    total = _variance(f, s, 0.0, float(f[-1]))
    return 0.0 if total <= 0 else float(_variance(f, s, float(top_hz), float(f[-1])) / total)


def _variance(f, s, lo, hi) -> float:
    """A table's variance from ``lo`` to ``hi``, read as :func:`_held` reads it: its first value held below its first point, linear
    between its points (the trapezoid on them), as :func:`~linkelf.core.noise.phase_noise.spectrum_variance` integrates one."""
    total = float(s[0]) * max(0.0, min(hi, float(f[0])) - lo)
    a = max(lo, float(f[0]))
    if hi > a:
        x = np.r_[a, f[(f > a) & (f < hi)], hi]
        total += float(np.trapezoid(_held(x, f, s), x))
    return total


#: a timing spectrum has a white floor when, over its top octave in the band, its density stays within this ratio and above 0
_FLOOR_RATIO = 2.0


def _white_floor(spectrum, f_baud_hz) -> bool:
    """Whether a timing spectrum ends in a white floor: over the top octave of the band it covers (to f_b / 2) its density is above
    0 and within :data:`_FLOOR_RATIO` of itself, as a white random jitter's is."""
    f, s = _table(spectrum.f_hz, spectrum.psd)
    top = min(float(f[-1]), float(f_baud_hz) / 2)
    if not top > 0:
        return False
    x = np.r_[top / 2, f[(f > top / 2) & (f < top)], top]
    y = _held(x, f, s)
    return bool(np.all(y > 0) and y.max() <= _FLOOR_RATIO * y.min())


def overlapping_inputs(name, *, rj_ui=0.0, dd_ui=0.0, extra=(), sources=(), ddj_ui=(), f_baud_hz=None) -> tuple:
    """The pairs of one clock's jitter inputs that are often the same jitter given twice (the one-home rule), each as
    a sentence naming the block: a random jitter beside a timing spectrum with a white floor or beside a clock's phase-noise profile
    (a PLL's tracked jitter read from the profile it is given beside, say), a dual-Dirac beside a timing spectrum, a driver's
    data-dependent jitter beside a dual-Dirac, and two duty-cycle distortions, two lane skews or one of each. The
    pair of a dual-Dirac and the mechanisms it lumps is
    warned of by the block apart. Every input given is applied; these are warnings, not refusals.

    Parameters
    ----------
    name : str
        The block's name.
    rj_ui, dd_ui : float
        The lumped random and dual-Dirac jitter.
    extra : sequence
        The block's mechanisms (``jitter_extra``).
    sources : sequence of NoiseSource
        Its timing sources (``jitter_sources``).
    ddj_ui : sequence of float
        A transmitter's driver data-dependent jitter.
    f_baud_hz : float, optional
        The symbol rate, for the white floor's band; None reads each table to its end.

    Returns
    -------
    tuple of str

    Examples
    --------
    >>> from linkelf.core.types import NoiseSource
    >>> white = NoiseSource.timing("floor", f_hz=[0.0, 5e9], psd_ui2_per_hz=[1e-14, 1e-14])
    >>> [t[:60] for t in overlapping_inputs("tx", rj_ui=0.01, sources=(white,), f_baud_hz=1e10)]
    ['tx: its random jitter (jitter_rj_ui 0.01 UI RMS) is given be']
    >>> overlapping_inputs("tx", rj_ui=0.01, f_baud_hz=1e10), overlapping_inputs("tx", sources=(white,), f_baud_hz=1e10)
    ((), ())
    >>> len(overlapping_inputs("smp", extra=(DutyCycle(0.01), DutyCycle(0.02))))
    1
    """
    out = []
    spectra = [s for s in sources if getattr(s, "spectrum", None) is not None]
    fb = np.inf if f_baud_hz is None else float(f_baud_hz)
    if float(rj_ui):
        named = [s.source_id for s in spectra if getattr(s, "covers_hz", ()) or _white_floor(s.spectrum, fb)]
        if named:
            out.append(f"{name}: its random jitter (jitter_rj_ui {float(rj_ui):g} UI RMS) is given beside timing sources with a "
                       f"white floor or from a clock's phase-noise profile ({', '.join(named)}), and both are applied: if the RMS is "
                       "that spectrum's own (a floor's, or a PLL's tracked jitter), the same jitter is counted twice; give it once")
    if float(dd_ui) and spectra:
        out.append(f"{name}: its dual-Dirac jitter (jitter_dd_ui {float(dd_ui):g} UI) is given beside timing spectra "
                   f"({', '.join(s.source_id for s in spectra)}), and both are applied: if the dual-Dirac was fitted to the jitter "
                   "the spectra hold, the same jitter is counted twice; give it once")
    if float(dd_ui) and len(ddj_ui) and any(float(c) for c in ddj_ui):
        out.append(f"{name}: its driver's data-dependent jitter (ddj_ui) is given beside a dual-Dirac (jitter_dd_ui "
                   f"{float(dd_ui):g} UI), and both are applied: a dual-Dirac measured on the driver's output holds its "
                   "data-dependent jitter, so the same jitter may be counted twice; give it once")
    dcd = [lv for lv in extra if isinstance(lv, DutyCycle) and float(lv.pp)]
    if len(dcd) > 1:
        out.append(f"{name}: it holds {len(dcd)} duty-cycle distortions ({', '.join(f'{float(lv.pp):g}' for lv in dcd)} UI peak to "
                   "peak), which add: a clock path's duty_cycle() beside the block's own is the same distortion counted twice; "
                   "give the clock's duty-cycle distortion once")
    skews = [lv for lv in extra if isinstance(lv, LaneSkew) and _holds_any(lv)]
    if len(skews) > 1 or skews and dcd:
        held = ([f"{len(dcd)} duty-cycle distortion(s)"] if dcd else []) + [f"a skew of {lv.lanes} lanes" for lv in skews]
        out.append(f"{name}: it holds {' and '.join(held)} (jitter_extra), which add: a skew measured per lane holds the duty-cycle "
                   "distortion of the clock that times the lanes, so the same offsets may be counted twice; give each lane's offset once")
    return tuple(out)


def _same_table(a, b) -> bool:
    sa, sb = getattr(a, "spectrum", None), getattr(b, "spectrum", None)
    if a.source_id == b.source_id:
        return True
    if sa is None or sb is None:
        return False
    fa, fb_ = np.asarray(sa.f_hz, dtype=float), np.asarray(sb.f_hz, dtype=float)
    return fa.shape == fb_.shape and np.array_equal(fa, fb_) and np.array_equal(np.asarray(sa.psd, dtype=float),
                                                                                np.asarray(sb.psd, dtype=float))


def shared_between_clocks(tx, sampler) -> tuple:
    """The jitter a path's transmitter and sampler both hold as the same thing (the one-home rule): the same timing
    source (by its id or its table), the same duty-cycle distortion, lane skew or bounded jitter, or the same pair of lumped figures
    (its random
    and dual-Dirac jitter alike, not both 0). Each is a sentence naming both blocks. A tone on both clocks is not among them: the
    engines take the two tones by their phases (a common reference's spur on both clocks cancels where it is in phase).

    Parameters
    ----------
    tx, sampler
        Blocks with ``jitter_rj_ui``, ``jitter_dd_ui``, ``jitter_extra`` and ``jitter_sources`` (None: nothing shared).

    Returns
    -------
    tuple of str

    Examples
    --------
    >>> from types import SimpleNamespace as N
    >>> a = N(name="tx", jitter_rj_ui=0.01, jitter_dd_ui=0.02, jitter_extra=(), jitter_sources=())
    >>> b = N(name="smp", jitter_rj_ui=0.01, jitter_dd_ui=0.02, jitter_extra=(), jitter_sources=())
    >>> len(shared_between_clocks(a, b)), shared_between_clocks(a, N(**{**vars(b), "jitter_dd_ui": 0.0}))
    (1, ())
    """
    if tx is None or sampler is None:
        return ()
    out = []
    pair = (float(getattr(tx, "jitter_rj_ui", 0.0)), float(getattr(tx, "jitter_dd_ui", 0.0)))
    if any(pair) and pair == (float(getattr(sampler, "jitter_rj_ui", 0.0)), float(getattr(sampler, "jitter_dd_ui", 0.0))):
        out.append(f"{tx.name} and {sampler.name} hold the same lumped jitter (random {pair[0]:g} UI RMS, dual-Dirac {pair[1]:g} UI), "
                   "and both are applied: if it is one clock's jitter, the same jitter is counted twice; give it to the clock it "
                   "belongs to")
    for a in getattr(tx, "jitter_sources", ()):
        for b in getattr(sampler, "jitter_sources", ()):
            if _same_table(a, b):
                out.append(f"{tx.name} and {sampler.name} hold the same timing source ({a.source_id}, {b.source_id}), and both are "
                           "applied as independent: if it is one clock's phase noise, the same jitter is counted twice; give it to "
                           "the clock it belongs to")
    for kind in (DutyCycle, LaneSkew, BoundedJitter):
        mine = [lv for lv in getattr(tx, "jitter_extra", ()) if isinstance(lv, kind)]
        theirs = [lv for lv in getattr(sampler, "jitter_extra", ()) if isinstance(lv, kind)]
        same = [lv for lv in mine if lv in theirs and _holds_any(lv)]
        if same:
            out.append(f"{tx.name} and {sampler.name} hold the same {kind.__name__} ({same[0]}), and both are applied: if it is one "
                       "clock's, the same jitter is counted twice; give it to the clock it belongs to")
    return tuple(out)


def _holds_any(level) -> bool:
    if isinstance(level, DutyCycle):
        return float(level.pp) != 0
    if isinstance(level, LaneSkew):
        return any(level.values_ui)
    if isinstance(level, BoundedJitter):
        return float(level.amplitude) != 0
    return False


def supply_counted_twice(sources) -> tuple:
    """The supplies a clock's timing sources hold twice (the one-home rule): a PLL's oscillator supply kept in the
    PLL's output profile (:meth:`~linkelf.core.noise.pll.PllNoise.output_profile` without ``exclude``) and also in a supply jitter
    that takes the PLL's coupling (:meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings` given to
    :func:`~linkelf.core.noise.supply.supply_jitter` or to a clock path). Read from the parts each source names (``supply_parts``):
    empty where nothing is held twice. A block refuses a clock that holds one.

    Examples
    --------
    >>> from types import SimpleNamespace as N
    >>> supply_counted_twice([N(source_id="pll", supply_parts=("pll-1:vco supply",)), N(source_id="psij", supply_parts=("pll-1:vco supply",))])
    ('pll-1:vco supply',)
    >>> supply_counted_twice([N(source_id="pll", supply_parts=("pll-1:vco supply",)), N(source_id="psij", supply_parts=())])
    ()
    """
    seen: dict = {}
    for src in sources:
        for part in getattr(src, "supply_parts", ()) or ():
            seen.setdefault(part, set()).add(src.source_id)
    return tuple(p for p, ids in seen.items() if len(ids) > 1)
