"""The superclass of the clock recovery models and the contract every engine reads.

A clock recovery is a loop block off the through path: it observes the decisions, and the sampler's edge samples where its detector
needs them, and hands the sampler its phase. Every architecture (today the digital phase-interpolator loop,
:class:`~linkelf.blocks.clock.digital.DigitalCdr`; later a VCO-based or a DCO-based one) is a subclass of :class:`ClockRecovery`, and
the engines, the analysis and the system builders read a clock recovery through this contract only: none imports a concrete class or
branches on a detector's name.

**The contract** (every name a concrete class gives, the superclass's own where it says so):

- **Wiring.** ``name``, ``timebase``, ``n_levels`` (the levels of the decisions it reads), ``observe`` (the block it observes, None:
  the last of the through path), ``latency_ui`` (its route's latency), ``decision_delay_ui`` (None: the wiring's, which every engine
  binds), ``start_ui``, ``train_ui`` and ``known_delay_ui`` (its schedules), ``phase0_ui`` (the phase it starts at, which a jitter
  tolerance's builder sets to start a loop at its lock), and :attr:`ClockRecovery.phase_detector`, the detector as
  a component (:class:`PhaseDetector`): whether it reads the sampler's edge samples (:attr:`PhaseDetector.edge_samples`) or the
  slicer's input (:attr:`PhaseDetector.reads_slicer_input`), and whether its output is a sign, its gain set by the jitter and noise
  at what it reads (:attr:`PhaseDetector.sign`). :meth:`ClockRecovery.edge_timing` says whether the timing it hands out has a row of
  its own for the edge samples.
- **Live** (the time domain): ``init_state`` and ``forward``, the block's process view.
- **The detector alone**: :meth:`PhaseDetector.output`, its output per UI from the slicer's input, the decisions and the edge
  samples (the open-loop S-curve, :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`, reads any architecture's curve
  through it).
- **The model at the lock**: :meth:`ClockRecovery.loop_design`, the loop's linear model at a detector gain;
  :meth:`ClockRecovery.lock_model`, that model's figures (the jitter transfer H(f) and the error transfer 1 - H(f), the bandwidth,
  peaking, stability, the variance a white error per update leaves) with the clock's own jitter as a list of terms of their own kind
  (:class:`JitterTerm`); :meth:`ClockRecovery.settling_ui`, how long the loop takes to settle.
- **Large signal**: :meth:`ClockRecovery.slew_bound_ui_per_ui`, an upper estimate of the largest frequency offset its loop takes
  from a step at its lock with no slip (its lock-in range: an ideal saturated detector, the eye open to the unstable point; the
  time domain slips from 0.85 of it, and the walk's notes take
  :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of it), and :meth:`ClockRecovery.frequency_range_ppm`, the largest its
  integral can hold once there; :meth:`ClockRecovery.lock_model_omits`, the settings its model at the lock leaves out.
- **What it reports**: :meth:`ClockRecovery.lock_report`, whether a live run locked, when, and its slips (:class:`LockReport`),
  computed from the run's recorded updates; it changes nothing in the loop.
- **Its mode**: ``mode``, one of :data:`CLOCK_MODES`, a setting of the block that a profile names
  like any parameter. ``"live"`` (the default): a time-domain run closes the loop UI by UI on its own decisions (behaviour: lock,
  pull-in, slips, a frequency offset, large signals). ``"locked"``: no loop runs in the time domain; the loop's linear model at its
  lock (:class:`LockedClock`, which the time domain builds from the link) moves the sampler, its detector's gain and lock point measured on
  the link with the loop open or given (``lock_from``, :data:`LOCK_FROM`): the data's own timing followed through H(f), every clock
  inside the loop (its reference clock, its clock path, the sampler's own jitter) through 1 - H(f), the detector's own noise
  through the loop, and the interpolator's rounding as the loop holds it. ``"stated"`` (the bypass): the same transfer at the
  loop's design gain and its own ``phase0_ui``, the clock's jitter only what is stated (its :class:`ReferenceClock`, its clock
  path). The statistical engine reads every mode at its lock, as it always has. :meth:`ClockRecovery.locked_state` gives the
  time domain the locked mode's process state.

**Construction.** ``ClockRecovery(...)`` is not built directly: it raises a ``TypeError`` naming ``DigitalCdr(detector=...)``,
today's model.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from linkelf.blocks.base import Block, LinearView
from linkelf.blocks.stages import Decision
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.cdr import bb_phase_detector, mm_phase_detector
from linkelf.warn import LinkElfWarning

__all__ = ["ClockRecovery", "PhaseDetector", "LockModel", "JitterTerm", "LockReport", "JITTER_TERM_KINDS", "LOCK_BAND_FLOOR_UI",
           "LOCK_BAND_SIGMAS", "LOCK_BAND_MAX_UI", "SETTLING_TIME_CONSTANTS",
           "SLIP_UI", "CLOCK_MODES", "LOCK_FROM", "ReferenceClock", "LockedClock", "LockedClockWarning", "LOCKED_GAIN_SHARE"]

#: a clock recovery's modes: ``"live"`` the loop closed in the time domain, ``"locked"`` its linear model
#: at its lock, ``"stated"`` its transfer at its design gain with the jitter stated (the bypass)
CLOCK_MODES = ("live", "locked", "stated")
#: where the locked mode takes its detector's gain and lock point: ``"measure"`` the detector's S-curve on the
#: link with the loop open, ``"given"`` the block's own ``pd_gain`` and ``phase0_ui``
LOCK_FROM = ("measure", "given")
#: a locked or stated run warns where a tone's describing gain is off the detector's small-signal gain by more than this share, or a
#: tone's or a drift's slope passes the share of the loop's slew bound the walk's notes take (its large-signal rule)
LOCKED_GAIN_SHARE = 0.2


class LockedClockWarning(LinkElfWarning):
    """A locked or stated clock recovery's run where its linear model may not hold: a frequency offset or a
    spread spectrum (no drift is studied in the locked mode yet), a tone whose slope passes the loop's slew bound or whose
    describing gain is off the small-signal gain, an interpolator step whose pull at one code passes the curve's plateau, a setting
    its model leaves out. The live mode (``mode="live"``) runs the loop
    itself."""

#: the kinds of a clock's own jitter term (:class:`JitterTerm`)
JITTER_TERM_KINDS = ("random", "per-phase", "two-point", "bounded", "tone", "static", "spectrum")
#: the lock report's band, its floor (UI): the sampling offset within this of its final value counts as locked
LOCK_BAND_FLOOR_UI = 0.05
#: the lock report's widest band, UI: half the way from a lock point to the unstable point
LOCK_BAND_MAX_UI = 0.25
#: the lock report's band, in RMS of the offset about its final value over the run's last quarter, above the floor
LOCK_BAND_SIGMAS = 6.0
#: the time constants of a loop's slowest closed-loop pole a run's default skip waits (:meth:`ClockRecovery.settling_ui`)
SETTLING_TIME_CONSTANTS = 5.0
#: a slip in a lock report: the smoothed sampling offset 0.75 UI from its lock point (the unstable point half a UI away and a
#: quarter of a UI beyond it), UI
SLIP_UI = 0.75


@dataclass(frozen=True)
class PhaseDetector:
    """A clock recovery's phase detector as a component: the core detector it runs and what it reads.

    Parameters
    ----------
    name : {"bb", "mm"}
        The core detector: :func:`~linkelf.core.signal.dsp.cdr.bb_phase_detector` (bang-bang, Alexander, on the sampler's edge
        samples) or :func:`~linkelf.core.signal.dsp.cdr.mm_phase_detector` (Mueller-Muller, baud rate, on the slicer's input).
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"
        The transitions a bang-bang detector uses.
    edge_offset_v : float, default 0
        A bang-bang detector's edge comparator threshold, V: it reads sign(edge - ``edge_offset_v``).

    Examples
    --------
    >>> pd = PhaseDetector("bb")
    >>> pd.edge_samples, pd.sign, pd.reads_slicer_input
    (True, True, False)
    >>> y, a, edges = np.zeros(3), np.array([1.0, -1.0, 1.0]), np.array([0.2, -0.1, 0.3])
    >>> pd.output(y, a, edges, a_prev=-1.0).tolist()           # each edge already at its new level: late, -1 (+1 is early)
    [-1.0, -1.0, -1.0]
    """

    name: str
    transitions: str = "symmetric"
    edge_offset_v: float = 0.0

    def __post_init__(self):
        if self.name not in ("bb", "mm"):
            raise ValueError(f"a phase detector is 'bb' (bang-bang) or 'mm' (Mueller-Muller), not {self.name!r}")
        if self.edge_offset_v and self.name != "bb":
            raise ValueError("an edge comparator's offset is a bang-bang detector's; a Mueller-Muller detector reads no edge")

    @property
    def edge_samples(self) -> bool:
        """Whether it reads the sampler's edge samples, half a UI before each data sample (a ``Sampler(edge_samples=True)``)."""
        return self.name == "bb"

    @property
    def reads_slicer_input(self) -> bool:
        """Whether it reads the slicer's input with the decisions (a Mueller-Muller detector), so that what moves that input (an Rx
        FFE adapting, a DFE's first tap) moves its lock."""
        return self.name == "mm"

    @property
    def sign(self) -> bool:
        """Whether its output is a sign, whose mean against the phase (its S-curve and gain) is set by the jitter and noise at what it
        reads: an operating point, not a fixed gain (a bang-bang detector)."""
        return self.name == "bb"

    @property
    def label(self) -> str:
        """Its name for a reader: ``"bang-bang"`` or ``"Mueller-Muller"``."""
        return "bang-bang" if self.name == "bb" else "Mueller-Muller"

    def output(self, y, levels, edges=None, *, a_prev=np.nan, y_prev=np.nan) -> np.ndarray:
        """Its output per UI, raw (V for Mueller-Muller, a sign for bang-bang), NaN or 0 where it gives none.

        Parameters
        ----------
        y : array_like
            The slicer's input, one per UI (a Mueller-Muller detector's; a bang-bang one reads only its length).
        levels : array_like
            The decided levels normalized to [-1, 1] (``pam_levels(n)[decisions]``), aligned with ``y``.
        edges : array_like, optional
            A bang-bang detector's edge samples, aligned with ``levels``: ``edges[k]`` is taken half a UI before the data sample of
            UI k.
        a_prev, y_prev : float
            The level and the slicer input before the first (NaN: none).

        Returns
        -------
        numpy.ndarray
        """
        if self.name == "mm":
            return mm_phase_detector(y, levels, y_prev, a_prev)
        if edges is None:
            raise ValueError("a bang-bang detector reads the edge samples")
        e = np.asarray(edges, dtype=float)
        return bb_phase_detector(e - self.edge_offset_v if self.edge_offset_v else e, levels, a_prev, self.transitions)


class JitterTerm(NamedTuple):
    """One term of a clock's own jitter at its sampling instants, of its own kind (the clock path).

    ``kind`` (:data:`JITTER_TERM_KINDS`): ``"random"`` (Gaussian, ``size_ui`` its RMS), ``"per-phase"`` (one static offset per
    phase, ``values_ui``, UI k on phase k mod N, equally likely; their mean removed, since the loop locks to it), ``"two-point"``
    (+-``size_ui``, equally likely), ``"bounded"`` (a bounded distribution of peak ``size_ui``), ``"tone"`` (``size_ui`` peak at
    ``f_hz``), ``"static"`` (a fixed offset of ``size_ui``), ``"spectrum"`` (a timing spectrum, ``spectrum`` a
    :class:`~linkelf.core.types.NoiseSource`, ``size_ui`` its RMS over 0 to f_baud / 2). ``source``: where it comes from (a
    parameter's name). ``tracked``: True where the loop tracks it (it acts inside the loop, through 1 - H(f)); False where it
    reaches the sampling instant untracked. ``data``: True where it moves the data samples, False where it moves the edge samples
    only (an edge sampler's skew, whose effect on the data is the lock's move, a ``"static"`` term).
    """

    kind: str
    size_ui: float
    source: str
    tracked: bool = True
    data: bool = True
    values_ui: tuple = ()
    f_hz: float = 0.0
    spectrum: object = None


class LockModel(NamedTuple):
    """A clock recovery's linear model at its lock (:meth:`ClockRecovery.lock_model`).

    ``gain``: the detector's gain the loop runs at (``None``: as designed); ``loop``: the loop's design at that gain (a
    :class:`~linkelf.core.analysis.clock_path.LoopDesign` for a digital loop); ``bandwidth_hz`` the jitter transfer's -3 dB frequency
    (NaN where it has none below the update rate's half); ``peaking_db`` and ``f_peak_hz``; ``stable``; ``noise_gain`` the variance its
    phase takes per unit variance of a white error added once per update (NaN where unstable); ``slew_ui_per_ui`` its slew bound
    (:meth:`ClockRecovery.slew_bound_ui_per_ui`: an upper estimate of its lock-in range, which informs; the walk's notes take
    :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of it);
    ``range_ppm`` the frequency its integral can hold (inf: no register range); ``terms`` the clock's own jitter (:class:`JitterTerm`);
    ``f_baud_hz``. :meth:`transfer` and :meth:`error_transfer` give H(f) and 1 - H(f).
    """

    gain: float | None
    loop: object
    bandwidth_hz: float
    peaking_db: float
    f_peak_hz: float
    stable: bool
    noise_gain: float
    slew_ui_per_ui: float
    range_ppm: float
    terms: tuple
    f_baud_hz: float

    def transfer(self, f_hz) -> np.ndarray:
        """H(f), the sampling phase's response to the data's timing."""
        from linkelf.core.analysis.clock_path import loop_transfer

        return loop_transfer(self.loop, f_hz, self.f_baud_hz)

    def error_transfer(self, f_hz) -> np.ndarray:
        """1 - H(f), what the loop leaves of the data's timing at the sampling instants."""
        return 1.0 - self.transfer(f_hz)


class LockReport(NamedTuple):
    """Whether a live run's loop locked, when, and how many times it slipped (:meth:`ClockRecovery.lock_report`).

    ``locked``: it entered its band before the run's last quarter and stayed, with no slip after; ``lock_ui`` the first UI after
    which the sampling offset stays within ``band_ui`` of its final value (its last re-entry, after its last slip, not its first
    touch), None where it never stays before the last quarter; ``slips`` the whole UIs its lock point moved over the whole run
    (each net move of the smoothed offset past :data:`SLIP_UI` from its lock point); ``final_ui`` the offset's mean over the last
    quarter of what follows its last slip; ``band_ui``; ``criterion`` the rule in words.
    """

    locked: bool
    lock_ui: int | None
    slips: int
    final_ui: float
    band_ui: float
    criterion: str


@dataclass(frozen=True)
class ReferenceClock:
    """The clock a clock recovery's interpolator takes, with its jitter: it moves the data and the edge samples
    alike, inside the loop, so the loop follows its slow part and leaves the rest through 1 - H(f) in every mode and both engines.

    Parameters
    ----------
    rj_ui : float, default 0
        White random jitter, RMS, one value per UI.
    dd_ui : float, default 0
        Dual-Dirac jitter, +-``dd_ui`` with probability 1/2 each, independent per UI.
    phase_noise : PhaseNoiseProfile, PllNoise or NoiseSource, optional
        The clock's phase noise: a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` at its own carrier (``point="output"``;
        a half-rate clock's carrier is f_baud / 2, so its UI per radian is 1 / pi), the output of
        :func:`~linkelf.core.noise.pll.pll_noise` (its ``profile``), or a timing
        :class:`~linkelf.core.types.NoiseSource` with a spectrum in UI^2/Hz. A profile's spurs are tones (:meth:`tones`). Its
        spectrum stops at f_baud / 2 (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.timing_source`).
    name : str, default "reference_clock"
        The source's name in a run's jitter terms.

    Raises
    ------
    ValueError
        A jitter that is negative or not finite, or a source that is not a timing spectrum.
    TypeError
        A ``phase_noise`` of another type.

    Examples
    --------
    >>> ReferenceClock(rj_ui=0.003).terms(53.125e9)[0][:3]
    ('random', 0.003, 'reference_clock.rj_ui')
    """

    rj_ui: float = 0.0
    dd_ui: float = 0.0
    phase_noise: object = None
    name: str = "reference_clock"

    def __post_init__(self):
        for k in ("rj_ui", "dd_ui"):
            v = float(getattr(self, k))
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"{self.name}: {k} is finite and not negative, not {getattr(self, k)!r}")
        pn = self.phase_noise
        if pn is None:
            return
        from linkelf.core.noise.phase_noise import PhaseNoiseProfile

        if isinstance(getattr(pn, "profile", None), PhaseNoiseProfile) or isinstance(pn, PhaseNoiseProfile):
            return
        if getattr(pn, "spectrum", None) is not None and hasattr(pn, "quantity"):
            if pn.quantity != "timing":
                raise ValueError(f"{self.name}: a reference clock's phase noise is a timing spectrum, not a {pn.quantity} source")
            return
        raise TypeError(f"{self.name}: phase_noise is a PhaseNoiseProfile, a PllNoise or a timing NoiseSource with a spectrum, not "
                        f"{type(pn).__name__}")

    def _profile(self):
        from linkelf.core.noise.phase_noise import PhaseNoiseProfile

        pn = self.phase_noise
        return pn if isinstance(pn, PhaseNoiseProfile) else getattr(pn, "profile", None)

    def sources(self, f_baud_hz) -> tuple:
        """Its phase noise as timing sources in UI^2/Hz up to f_baud / 2 (one, or none)."""
        if self.phase_noise is None:
            return ()
        prof = self._profile()
        if prof is None:
            return (self.phase_noise,)
        return (prof.timing_source(f"{self.name}.phase_noise", float(f_baud_hz)),)

    def tones(self, f_baud_hz) -> tuple:
        """Its phase noise's spurs as tones, ``(amplitude_ui, f_hz)`` (a profile's, below f_baud / 2)."""
        prof = self._profile()
        return tuple(prof.spur_jitter(float(f_baud_hz)).tones) if prof is not None else ()

    def terms(self, f_baud_hz) -> tuple:
        """Its jitter as :class:`JitterTerm` values of their own kinds, every one tracked (inside the loop) and on the data."""
        from linkelf.core.noise.phase_noise import spectrum_variance

        out = []
        if self.rj_ui:
            out.append(JitterTerm("random", float(self.rj_ui), f"{self.name}.rj_ui"))
        if self.dd_ui:
            out.append(JitterTerm("two-point", float(self.dd_ui), f"{self.name}.dd_ui"))
        for s in self.sources(f_baud_hz):
            rms = math.sqrt(spectrum_variance(s.spectrum.f_hz, s.spectrum.psd, 0.0, float(f_baud_hz) / 2))
            out.append(JitterTerm("spectrum", rms, f"{self.name}.phase_noise", spectrum=s))
        for a, f in self.tones(f_baud_hz):
            out.append(JitterTerm("tone", float(a), f"{self.name}.spur", f_hz=float(f)))
        return tuple(out)

    def stream(self, f_baud_hz, rng):
        """Its jitter as one stream at one value per UI (None with none), drawn from ``rng``: the random jitter, the dual-Dirac, then
        the phase noise's source (:func:`~linkelf.core.noise.streams.jitter_new`'s order), the spurs as tones (which draw nothing)."""
        from linkelf.core.noise.streams import jitter_new

        src, tones = self.sources(f_baud_hz), self.tones(f_baud_hz)
        if not (self.rj_ui or self.dd_ui or src or tones):
            return None
        return tuple(jitter_new(float(f_baud_hz), rng, rj_rms_ui=float(self.rj_ui), dd_ui=float(self.dd_ui), sources=src, pj=tones))


class LockedClock(NamedTuple):
    """What the time domain hands a clock recovery in its locked or stated mode (:meth:`ClockRecovery.locked_state`): the loop's
    model at its lock, built from the link before the run.

    ``mode``: ``"locked"`` or ``"stated"``; ``gain``: the detector's gain K at the lock (per UI, or V per UI), the loop running at its
    design times K / its normalization; ``lock_ui``: where the detector's mean output crosses zero, falling; ``data``: the data's own
    timing at each sampler UI's edge, a stream at one value per UI from UI 0 (the transmitter's jitter drawn as the transmitter
    draws it, from a copy of its generator; None with none); ``data_mode``: the transmitter's ``jitter_mode`` (``"edge"``: the
    transition into symbol k moves by its offset; ``"pulse"``: by the mean of its two symbols'); ``sampler``: the sampler's own
    jitter, a stream drawn as the sampler draws it (None with none); ``self_rms``: the RMS of the detector's own noise about its
    slope in one update's mean output (Bussgang, zero in the stated mode); ``rounding``: whether the interpolator's
    rounding and the registers' word lengths act (the locked mode: yes; the stated mode: no); ``report``: what it reports (the lock,
    the gain, each term with its size and the share the loop tracks, the operating point's figures), a dict.
    """

    mode: str
    gain: float
    lock_ui: float
    data: object
    data_mode: str
    sampler: object
    self_rms: float
    rounding: bool
    report: dict


def _require_live(link, what: str) -> None:
    """Refuse a test that measures a receiver's large-signal behaviour (a jitter tolerance, a stressed input) where a clock recovery
    of ``link`` is not live: its locked or stated model is linear and has no slew limit or slip, which such a test
    exists to find. Raises :class:`~linkelf.blocks.link.LinkError` naming the block and the mode."""
    from linkelf.blocks.link import LinkError

    links = [link] if hasattr(link, "blocks") else list(link or ())
    blocks = [b for ln in links for b in getattr(ln, "blocks", {}).values()]
    for b in blocks:
        if isinstance(b, ClockRecovery) and getattr(b, "mode", "live") != "live":
            raise LinkError(f"{b.name}: {what} measures the clock recovery's large-signal behaviour (a slew limit, a slip), which its "
                            f"mode={b.mode!r} model does not have: run it with mode='live'")


def _smoothed(x: np.ndarray, w: int) -> np.ndarray:
    """A moving mean of ``x`` over ``w`` samples, centred, the ends over what there is."""
    if w <= 1 or x.size < 2:
        return x.astype(float)
    c = np.r_[0.0, np.cumsum(x, dtype=float)]
    i = np.arange(x.size)
    lo, hi = np.maximum(i - w // 2, 0), np.minimum(i + (w - w // 2), x.size)
    return (c[hi] - c[lo]) / (hi - lo)


def _smoothed_to_end(x: np.ndarray, w: int, floor: int) -> np.ndarray:
    """:func:`_smoothed`, its centred window shrinking over the last half window so that it stays centred (each point's half
    width at most the points after it), down to ``floor`` points: a move at the end shows as it is, not part way.
    Equal to :func:`_smoothed` before the last half window."""
    if w <= 1 or x.size < 2:
        return x.astype(float)
    c = np.r_[0.0, np.cumsum(x, dtype=float)]
    i = np.arange(x.size)
    half = np.maximum(np.minimum(w // 2, x.size - 1 - i), floor // 2)
    lo = np.maximum(i - np.minimum(half, w // 2), 0)
    hi = np.minimum(i + np.where(half >= w // 2, w - w // 2, half + 1), x.size)
    return (c[hi] - c[lo]) / (hi - lo)


class ClockRecovery(Block):
    """The superclass of the clock recovery models: the contract every engine reads (module notes).

    Not built directly: today's model is :class:`~linkelf.blocks.clock.digital.DigitalCdr`, a digital phase-interpolator loop with a
    bang-bang (``detector="bb"``) or Mueller-Muller (``detector="mm"``) detector. ``ClockRecovery(...)`` raises a ``TypeError`` that
    says so. A subclass is a dataclass with the wiring's fields (``name``, ``timebase``, ``n_levels``, ``observe``, ``latency_ui``,
    ``decision_delay_ui``, ``start_ui``, ``train_ui``, ``known_delay_ui``, ``phase0_ui``). It must write ``init_state`` and
    ``forward``, :attr:`phase_detector`, :meth:`loop_design` and :meth:`design_gain` (the superclass's raise
    ``NotImplementedError``). It may override :meth:`clock_terms` (default: none), :meth:`slew_bound_ui_per_ui` and
    :meth:`frequency_range_ppm` (default: inf, unbounded), :meth:`lock_model_omits` (default: none), :meth:`edge_timing` (default:
    False) and :meth:`lock_model`, :meth:`settling_ui` and :meth:`lock_report`, whose defaults are built from :meth:`loop_design`,
    :meth:`design_gain` and :attr:`phase_detector`.

    A clock recovery has no linear view: its linearized model is a transfer on timing (:meth:`lock_model`), not on the signal.

    Raises
    ------
    TypeError
        Built directly.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> ClockRecovery("cdr", TimeBase(ui_s=1e-10, samples_per_ui=8), kp=0.01)
    Traceback (most recent call last):
    ...
    TypeError: ClockRecovery is the superclass of the clock recovery models: build DigitalCdr(name, timebase, kp, detector='bb' or 'mm', ...), today's model, which took this name until 2026-12-13; linkelf.blocks exports both
    """

    curve_slot = False                       # a DSP block lists no curve
    views = frozenset({"process"})
    noise_dependent = True
    observables = frozenset({"updates"})
    input_kinds = frozenset({"samples"})
    output_kind = "timing"
    #: the superclass's defaults of the mode's settings (a subclass that gives no field of these names runs live, measures, has no
    #: reference clock's jitter)
    mode = "live"
    lock_from = "measure"
    reference_clock = None

    def __new__(cls, *args, **kwargs):
        if cls is ClockRecovery:
            raise TypeError("ClockRecovery is the superclass of the clock recovery models: build "
                            "DigitalCdr(name, timebase, kp, detector='bb' or 'mm', ...), today's model, which took this name until "
                            "2026-12-13; linkelf.blocks exports both")
        return super().__new__(cls)

    # ------------------------------------------------------------------ wiring
    @property
    def phase_detector(self) -> PhaseDetector:
        """Its phase detector as a component (:class:`PhaseDetector`)."""
        raise NotImplementedError(f"{type(self).__name__} gives its phase_detector")

    @property
    def needs_edge_samples(self) -> bool:
        """Whether its sampler must take edge samples (``Sampler(edge_samples=True)``)."""
        return self.phase_detector.edge_samples

    def edge_timing(self) -> bool:
        """Whether the timing it hands out has a second row, the edge samples' own offsets (an edge sampler's skew):
        the sampler then takes row 0 for its data samples and row 1 for its edge samples. False: one row for both."""
        return False

    def stages(self) -> tuple:
        return (Decision("clock", self.forward, acts="clock"),)

    def _linear(self, f_hz) -> LinearView:
        raise NotImplementedError(f"{self.name}: a CDR has no linear view (a clock recovery's model is a transfer on timing, lock_model)")

    # ------------------------------------------------------------------ the model at the lock
    def loop_design(self, gain=None):
        """The loop's linear model at a detector gain ``gain`` (per UI, or V per UI; None: the gain it is designed for)."""
        raise NotImplementedError(f"{type(self).__name__} gives its loop_design")

    def design_gain(self) -> float:
        """The detector gain its loop is designed for (a digital loop's ``pd_gain``): at this gain :meth:`loop_design` is the design."""
        raise NotImplementedError(f"{type(self).__name__} gives its design_gain")

    def clock_terms(self, f_baud_hz) -> tuple:
        """The clock's own jitter at its sampling instants beyond the loop's dither (its clock path), as
        :class:`JitterTerm` values; () where it has none."""
        return ()

    def slew_bound_ui_per_ui(self, gain=None, transition_density=None) -> float:
        """An upper estimate of the largest frequency offset (a steady drift, UI per UI) its loop takes from a step at its lock with
        no slip, its detector saturated meanwhile and the eye open to the unstable point half a UI away (its lock-in range, a real detector is a noisy mean in its linear region
        near the lock, so the time domain slips below it), at a detector of gain ``gain`` and a share ``transition_density`` of UIs
        giving an output (None: its detector's on equiprobable symbols): a drift past it slips, at least while an integral path
        builds; inf where nothing bounds it (a linear detector, which does not saturate). It informs (:class:`LockModel`); the
        walk's notes take :data:`~linkelf.core.analysis.clock_path.SLEW_SAFE_SHARE` of it."""
        return math.inf

    def frequency_range_ppm(self) -> float:
        """The largest frequency offset its integral can hold with no mean error, ppm (inf: no register range)."""
        return math.inf

    def locked_state(self, timebase, rng, locked: LockedClock):
        """Its process state in the locked or stated mode: the time domain calls it in place of ``init_state``, with
        the loop's model at its lock (:class:`LockedClock`) built from the link, and runs ``forward`` as in the live mode. A subclass
        that has no locked mode raises ``NotImplementedError`` (the superclass's), and a run of it in a mode other than
        ``"live"`` is refused."""
        raise NotImplementedError(f"{type(self).__name__} has no locked or stated mode: run it live (mode='live')")

    def lock_model_omits(self) -> tuple:
        """Its settings that its model at the lock (:meth:`loop_design`, :meth:`lock_model`) leaves out, each named with what it does
        (a register's word length, say): () where the model holds them all. The statistical walk, which reads the loop through that
        model, warns of each (:class:`~linkelf.engines.statistical.walk.ClockModelWarning`); a time-domain
        run holds them."""
        return ()

    def lock_model(self, f_baud_hz, gain=None, *, transition_density=None) -> LockModel:
        """Its linear model at its lock, at a detector of gain ``gain`` (None: as designed): H(f), 1 - H(f), bandwidth, peaking,
        stability, the white-error variance gain, the large-signal bounds and the clock's own jitter terms.

        Parameters
        ----------
        f_baud_hz : float
        gain : float, optional
            The detector's gain at the lock (per UI, or V per UI).
        transition_density : float, optional
            For the slew bound: the share of UIs whose detector gives an output (None: its detector's on equiprobable symbols).

        Returns
        -------
        LockModel
        """
        from linkelf.core.analysis import clock_path as CP
        from linkelf.core.signal.dsp.cdr import jitter_transfer_bandwidth

        d = self.loop_design(gain)
        stable = CP.loop_is_stable(d)
        try:
            bw = jitter_transfer_bandwidth(f_baud_hz, d.kp, d.ki, d.update_ui, d.latency_ui, d.decision_delay_ui) if stable else math.nan
        except ValueError:
            bw = math.nan
        peak_db, f_peak = CP.loop_peaking(d, f_baud_hz) if stable else (math.inf, math.nan)
        noise = CP.loop_noise_gain(d) if stable else math.nan
        return LockModel(gain, d, float(bw), float(peak_db), float(f_peak), bool(stable), float(noise),
                         self.slew_bound_ui_per_ui(gain, transition_density), self.frequency_range_ppm(),
                         tuple(self.clock_terms(f_baud_hz)), float(f_baud_hz))

    def settling_ui(self, gain=None) -> tuple:
        """How long its loop takes to settle from a start, UI: :data:`SETTLING_TIME_CONSTANTS` time constants of its slowest
        closed-loop pole at a detector of gain ``gain`` (None: as designed), plus its ``start_ui``; and what that is, in words.

        The slowest pole is the largest root magnitude r of the loop's update recursion
        (:func:`~linkelf.core.analysis.clock_path.loop_is_stable`'s polynomial): a time constant of -U / ln r UI, in UI (not in updates). For a first-order loop with no latency it is U / kp to first order. A second-order
        loop of natural frequency w_n and damping zeta (continuous time) has its slow pole at w_n (zeta - sqrt(zeta^2 - 1)) for
        zeta >= 1, a time constant of about 2 zeta / w_n for a large zeta, 4 zeta^2 times its proportional path's 1 / (2 zeta w_n);
        twice that path's at zeta = 1 (a double pole at w_n); and 1 / (zeta w_n) below 1, the envelope of its ringing, also twice
        the proportional path's at zeta = 1/2 ("about 4 zeta^2" held only for a large zeta). An unstable or
        marginal loop has none: (0, its reason).

        **The linear model only.** It is the time a small error takes to die away. From a large start a bang-bang loop slews at its
        proportional path's saturated rate, kp s / (``pd_gain`` U) UI per UI, and what its integral builds meanwhile, until its
        detector leaves saturation, which can take longer (0.4 UI at 1e-3 UI per UI is 400 UI more): that is not counted here. A time-domain run's lock report (:meth:`lock_report`) finds where the loop
        actually locked, and the run warns where that is after its count began (the engine's late-lock warning; its default skip
        is this settling, so a slew-limited acquisition shows there, not here).
        """
        from linkelf.core.analysis import clock_path as CP

        d = self.loop_design(gain)
        _, a = CP._polynomials(d)
        # a(x) is in powers of x = z^-1, lowest first; numpy's roots read it highest first, which gives the poles z themselves
        r = float(np.max(np.abs(np.roots(a)))) if a.size > 1 else 0.0
        if not 0 <= r < 1.0:
            return 0, f"{self.name}: its loop has no stable slow pole (r = {r:.6g}), so no settling is known"
        tc = -float(d.update_ui) / math.log(r) if r > 0 else float(d.update_ui)
        n = int(math.ceil(SETTLING_TIME_CONSTANTS * tc)) + int(getattr(self, "start_ui", 0) or 0)
        return n, (f"{self.name}'s lock in {n} UI ({SETTLING_TIME_CONSTANTS:g} time constants of its slowest closed-loop pole, each {tc:.4g} UI"
                   + (f", after its start_ui {int(self.start_ui)}" if getattr(self, "start_ui", 0) else "") + ")")

    # ------------------------------------------------------------------ what it reports
    def lock_report(self, updates, *, drift_ui=None, band_ui=None) -> LockReport:
        """Whether a live run's loop locked, when, and how many times it slipped, from its recorded updates.
        It changes nothing in the loop.

        **The criterion.** The sampling offset of update n is the loop's phase there, less the drift the run's clocks put between
        the data and the sampler where given (``drift_ui``: the data's deterministic timing less the sampler's own, a frequency offset,
        a spread spectrum or a deliberate sinusoidal jitter, at each update's UI): what the loop must follow, so that at its lock the
        offset stays put, and the report reads the loop's tracking error. Of a deliberate sinusoid only the part the loop follows is
        taken out: the tone through the loop's jitter transfer at its lock, read at its updates (the time
        domain's drift). Left in, a sinusoid of half a UI peak to peak or more that the loop tracks spreads the offset past the widest
        band, or across a slip's threshold, and an ideal tracking phase reads unlocked; taken out whole, one the loop does not follow
        (above its bandwidth) is put in the offset by the subtraction, and the band goes to its cap. So the offset holds what the loop
        does not follow, as the sampling instant against the data holds it, and no more.

        *Slips* are counted first, over the run after its start's hold: the offset smoothed over a window
        of updates (its slow time constant's length, its start's hold not counted, at least 16 updates) is followed on the lattice
        of lock points one UI apart to the run's end, from the first lock point the offset itself (not smoothed) comes within a
        quarter of a UI of, and each time it passes :data:`SLIP_UI` from its lock point (the unstable point half a UI away and a
        quarter of a UI beyond it, so that a dither about it is not counted) the lock point moves a UI, a slip, and again from
        there (a move of 1.6 UI is one slip, 1.8 two). Its pull-in from the start, to whichever lock point it first reaches, is not a slip: a start at
        0.55 UI pulled in to 0 crossed the unstable point before it was locked anywhere. That
        first lock point is read on the offset itself: a centred window looks half its length ahead, so a move in the run's first
        half window would put it on a later lock point and lose the slips between (7 of 8
        at 2,500 ppm from the lock on the clock-recovery bench, 2 of 3 on a ramp). The start's hold (``start_ui``: the updates up to it,
        the loop idle) is left out: a drift during it moves the offset with no loop there to slip (30,000 UI at 100 ppm were
        counted 3 slips). Over the run's last half window the smoothing's centred window shrinks with the updates left, down to an
        eighth of it (at least 4 updates), so that a move there shows whole: a window cut short at the end takes it only part way,
        and a slip 50 updates from the end of a 200-update window was counted none (the end's own check that replaced, two points compared, counted a move of 1.6 UI as two and an
        excursion out and back as one). A slip in the last few updates (half that eighth) is still taken only in part and not
        counted; the run reads unlocked, its last updates outside the band. The lattice is anchored where the run held: the
        circular mean of the offset after its start's hold, where it held (its resultant at least 1/2). Anchored at the smoothed
        end, a run ending mid-move lost its earlier slips: such a move leaves that end between lock points, the start then sat off
        the lattice and an earlier slip read as a pull-in, and an anchor off the lattice takes its distance off the 0.75 UI a slip
        needs. Where the run held too little to say (a run that slips throughout), the
        lattice is still the smoothed end's, and off the lattice the run started on it can take one slip for the pull-in (a
        recorded limit: 160 slips for 161 on a 2,022 ppm drift past a register's reach, the round-5 module record).

        *The lock* is then read on what follows the last slip: its final value is the offset's mean over the last quarter of those
        updates; the band is ``band_ui`` if given (a locked model's jitter), else :data:`LOCK_BAND_SIGMAS` times the offset's RMS
        about its final value there, at least :data:`LOCK_BAND_FLOOR_UI` and at most :data:`LOCK_BAND_MAX_UI` (an offset that spreads
        wider is not locked: it drifts or slips). The lock time is the UI of the first update after which the offset stays within
        the band for the rest of the run: its last re-entry, after the last slip, not its first touch (0 where it never leaves; with a
        start's hold, at the earliest the first update after it, where the loop starts). Locked: a lock time before the last
        quarter of the run after its start's hold begins. No slip can follow the lock time: a slip leaves the offset before it
        about a UI from the final value, past any band (below half a UI: :data:`LOCK_BAND_MAX_UI` read, a given one refused past
        it), so the last exit is after it; a slip before
        the lock time is reported in ``slips`` with the loop still locked (it slipped, then held). The report knows no lock point
        but where the run held and ends: a loop held anywhere reads locked, half a UI from where it started included, and whether that
        is the detector's lock point or its unstable one is the S-curve's to say (the walk's lock, or a measured curve:
        :func:`~linkelf.engines.timedomain.s_curve.measure_s_curve`).

        Parameters
        ----------
        updates : array_like
            Its recorded updates, rows ``(ui, error_ui, phase_ui, integral_ui)`` (the engine's ``values["loops"][name]["updates"]``).
        drift_ui : array_like, optional
            One value per update: what the loop must follow of the data's deterministic timing less the sampler's own at that
            update's UI (a clock drift; of a deliberate sinusoidal jitter, the part its jitter transfer at its lock follows); None: none.
        band_ui : float, optional
            The band about the final value, UI: above 0 and below half a UI, so that a slip, which leaves the offset about a UI from
            the final value before it, leaves the band. None: read from the run.

        Returns
        -------
        LockReport

        Raises
        ------
        ValueError
            A ``band_ui`` that is not above 0 and below 0.5.

        Examples
        --------
        >>> from linkelf.blocks.clock.digital import DigitalCdr
        >>> from linkelf.core.types import TimeBase
        >>> cdr = DigitalCdr("cdr", TimeBase(ui_s=1e-10, samples_per_ui=8), kp=0.1, update_ui=4)
        >>> n = np.arange(400)
        >>> phase = 0.3 * 0.9 ** n                        # from 0.3 UI into its lock at 0
        >>> rows = np.c_[4 * (n + 1), np.zeros(400), phase, np.zeros(400)]
        >>> r = cdr.lock_report(rows)
        >>> r.locked, r.lock_ui, r.slips
        (True, 76, 0)
        """
        if band_ui is not None and not 0.0 < float(band_ui) < 0.5:
            raise ValueError(f"{self.name}: band_ui is above 0 and below half a UI, not {band_ui!r}: a slip leaves the offset about a "
                             "UI from its final value, so a band of half a UI or more would hold a slip inside it")
        u = np.asarray(updates, dtype=float).reshape(-1, 4)
        crit = (f"slips: whole-UI moves of the smoothed offset's lock point past {SLIP_UI:g} UI, after the start's hold; lock: the first "
                f"update after which the offset stays within the band of its mean over the last quarter of what follows the last slip "
                f"(band {LOCK_BAND_SIGMAS:g} RMS there, at least {LOCK_BAND_FLOOR_UI:g} UI, or as given), before the last quarter of "
                "the run after the start's hold")
        if u.shape[0] < 4:
            return LockReport(False, None, 0, math.nan, math.nan, crit + "; too few updates to judge")
        off = u[:, 2].copy()
        if drift_ui is not None:
            off = off - np.asarray(drift_ui, dtype=float).ravel()[: off.size]
        w = 16
        try:
            n_lock, _ = self.settling_ui()
            n_lock -= int(getattr(self, "start_ui", 0) or 0)           # its time constants alone: the start's hold is no settling
            w = max(16, int(round(n_lock / SETTLING_TIME_CONSTANTS / max(float(u[1, 0] - u[0, 0]), 1.0))))
        except Exception:                                              # noqa: BLE001  a loop with no model: the floor
            pass
        # the slips, after the start's hold (the loop idle there): the smoothed offset followed on the
        # lattice of lock points through its smoothed end
        hold = int(np.count_nonzero(u[:, 0] <= int(getattr(self, "start_ui", 0) or 0)))
        if off.size - hold < 4:
            return LockReport(False, None, 0, math.nan, math.nan, crit + "; too few updates after its start's hold to judge")
        x = off[hold:]
        s = _smoothed(x, w)
        # the lattice's anchor: the lattice the run held, the circular mean of its offset after the hold, where it held (|R| at
        # least 1/2); else the smoothed end. A move in the run's last half window (a slip part way, an excursion, a ramp, an end at an
        # unstable point) leaves the smoothed end between lock points, and anchored there the start sat off the lattice and an
        # earlier slip read as a pull-in (their item 5 and item 1); and an anchor off the
        # lattice takes its distance off the 0.75 UI a slip needs
        anchor = float(s[-1])
        ring = complex(np.mean(np.exp(2j * np.pi * x)))
        if abs(ring) >= 0.5:
            held = math.atan2(ring.imag, ring.real) / (2.0 * math.pi)
            anchor = held + round(anchor - held)
        # the following, on the offset smoothed over the loop's time constant, its window shrinking over the run's last half window
        # (to an eighth of it, at least 4 updates) so that a move there shows whole, not part way (the end's own check it had compared two points without the 0.75 UI rule)
        rel, raw = _smoothed_to_end(x, w, max(4, w // 8)) - anchor, x - anchor
        near = np.flatnonzero(np.abs(raw - np.round(raw)) <= 0.25)
        first = int(near[0]) if near.size else 0      # the first lock point the offset itself reaches: its pull-in is no slip
        cur = float(np.round(raw[first]))
        slips, last_slip = 0, hold - 1
        for i in range(first, rel.size):      # past the unstable point by a quarter of a UI: the lock point moves a UI, and again
            d = rel[i]                        # from there (a move of 1.6 UI is one slip)
            while abs(d - cur) > SLIP_UI:
                cur += 1.0 if d > cur else -1.0
                slips += 1
                last_slip = hold + i
        # the lock, on what follows the last slip
        after = off[last_slip + 1:] if last_slip + 1 < off.size else off[-1:]
        tail = after[-max(after.size // 4, 1):]
        final = float(np.mean(tail))
        band = float(band_ui) if band_ui is not None else min(max(LOCK_BAND_FLOOR_UI, LOCK_BAND_SIGMAS * float(np.std(tail))),
                                                              LOCK_BAND_MAX_UI)
        outside = np.flatnonzero(np.abs(off[hold:] - final) > band)      # after the start's hold: no loop runs in it
        k = hold + (0 if outside.size == 0 else int(outside[-1]) + 1)
        quarter = off.size - max((off.size - hold) // 4, 1)              # the last quarter of the loop's run, after its hold
        lock_ui = 0 if k == 0 else int(u[k, 0]) if k < off.size and k <= quarter else None
        # a slip leaves the band (the offset before it about a UI from the final value, the band at most LOCK_BAND_MAX_UI), so the
        # lock time follows the last slip by construction (the check it had never fired)
        return LockReport(lock_ui is not None, lock_ui, int(slips), final, band, crit)
