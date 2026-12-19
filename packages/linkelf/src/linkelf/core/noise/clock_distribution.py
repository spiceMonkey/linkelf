"""The clock's distribution between its source and its use: N phases, their static offsets, the edge sampler's skew, the buffers'
random jitter and the jitter their supply pushes in (the module named ``clock_distribution``, since
the dual-loop study :mod:`linkelf.core.analysis.clock_path` holds the other name).

A clock leaves its source (a PLL, or a clock recovery's phase interpolator) and reaches the circuit that uses it (a sampler, a
transmitter's serializer, a time-interleaved ADC) through a path: buffers, dividers, a phase generator, wires. The path adds what
its source's phase noise does not hold: each of its N phases sits at its own static offset (a duty-cycle distortion at half rate,
an I/Q skew at quarter rate), the receiver's edge samples sit off the middle between two data samples, every stage adds random
jitter, and the supply moves every stage's delay (power-supply-induced jitter, PSIJ). This module computes those terms from the
circuit's parameters, as plain values in UI at the symbol rate; the clock recovery's clock-path type takes them (a connector after
both steps). It is not the dual-loop study of :mod:`linkelf.core.analysis.clock_path`, which takes a supplied spectrum through a
clock recovery loop.

**The circuit** (:class:`ClockPathCircuit`):

- clocking: the clock's frequency f_clk and the symbol rate f_baud; N phases (1 full rate, 2 half rate, 4 quarter rate, any N >= 1,
  so that a time-interleaved ADC can take it), with N f_clk = f_baud; which edges the phases use: ``"both"`` (N / 2 clocks, each
  used on its rising and its falling edge: phase k < N / 2 is clock k's rising edge, phase k + N / 2 its falling edge, so at half
  rate phase 0 rises and phase 1 falls, and at quarter rate the phases are I rising, Q rising, I falling, Q falling) or ``"rising"``
  (N clocks used on their rising edges only, which no duty-cycle error moves apart); how the phases are made (a divider, a
  polyphase filter, a DLL, a multi-phase oscillator), a label carried into the result and the source of the per-phase skews; the
  logic style (CML or CMOS), a label that sets no value;
- the stages (:class:`ClockStage`), in order from the source: each with its swing, its 10-90 % rise and fall times, its voltage
  noise sigma_v at its crossing (or a white phase-noise floor), its delay sensitivity K_d to its supply (s/V), its rise/fall delay
  mismatch t_pLH - t_pHL, whether it inverts, and the rail (:class:`~linkelf.core.noise.supply.Rail`) that feeds it;
  :meth:`ClockStage.repeat` for n identical stages;
- at the point of use: the receiving stage's threshold offset V_os and the slopes there (by default the last stage's), the
  per-phase skews (routing, an I/Q generator) in seconds, a duty-cycle or quadrature corrector's residual where one is present, and
  on a receiver the edge sampler's skew.

**What it gives** (:func:`clock_path_jitter`, a :class:`ClockPathJitter`), in UI at f_baud:

- **per-phase offsets**, one per phase, UI k sampled on phase k mod N (phase 0 is UI 0's), with their mean kept apart: the mean is
  a plain phase shift of every sample, which a clock recovery absorbs and a transmitter's eye does not see. Each phase's static
  offset is its edge's delay through the path plus its skew. A stage's output rising lags by Delta / 2 and falling leads by
  Delta / 2 for a mismatch Delta = t_pLH - t_pHL, so a non-inverting chain adds its mismatches and an inverting one alternates
  them: two identical inverters cancel and one does not. A threshold offset V_os moves a rising crossing by +V_os / S_r and a
  falling one by -V_os / S_f, so their difference is V_os (1 / S_r + 1 / S_f) exactly. A corrector's residual, where given,
  replaces all three static terms (the threshold offset's, the mismatch's and the skews): it is what a loop that measures the
  phases and trims them leaves; the edge sampler's skew, the random jitter and the PSIJ are not corrected by it.
- **the duty-cycle distortion** at N = 2, the difference of the two phases' offsets, peak to peak in the convention of
  :class:`~linkelf.core.noise.jitter.DutyCycle` (even UIs at +pp / 2), and :meth:`ClockPathJitter.duty_cycle` as one; at N = 4
  the four offsets carry the I/Q skew and each clock's duty cycle;
- **the edge sampler's skew**, the edge samples' distance from the middle between two data samples;
- **random jitter**: each stage's sigma_v over its slope at its crossing, S = 0.8 swing / t_r (or t_f) for a linear 10-90 % edge
  and asin(0.8) swing / t_r = 0.927 swing / t_r for a sine's (a stage at the top of its bandwidth, ``edge_shape="sine"``),
  summed in quadrature over the stages (independent), per edge kind; a stage's white phase-noise floor L (dBc/Hz on the clock at
  f_clk) is integrated from 0 to f_baud / 2, 2 L (f_baud / 2) (f_baud / (2 pi f_clk))^2 UI^2, as
  :func:`~linkelf.core.noise.phase_noise.white_level_dbc_hz` reads a white RMS;
- **PSIJ**: a timing spectrum K_d^2 S_v(f) (UI^2/Hz) and tones K_d A (UI), after each stage's regulators, summed coherently over
  the stages that share a supply (:func:`~linkelf.core.noise.supply.supply_jitter`), with any other parts on those supplies given
  as couplings (a PLL's oscillator, :meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings`).

**Not modelled** (later): coupled aggressors as tones on the path (crosstalk from neighbouring clocks or data), the jitter
amplification of a long or lossy distribution (a band-limited buffer chain that amplifies high-frequency jitter), and slow
temperature and voltage drift of the delays. A stage's rise and fall share one K_d.

**Timing only.** Nothing here becomes a voltage at the slicer: the statistical engine turns timing into voltage once, at the
slicer, and the time domain never does, it moves the sampling instant. The threshold offset and the stages' noise are voltages
inside the clock path, turned into time at their own crossings. No engine imports this module.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.jitter import DutyCycle
from linkelf.core.noise.supply import Rail, SupplyCoupling, SupplyJitter, SupplyNoise, supply_jitter

__all__ = ["LOGIC_STYLES", "PHASE_GENERATORS", "EDGES", "EDGE_SHAPES", "SLOPE_SHARE", "SINE_SLOPE_SHARE", "ClockStage",
           "ClockPathCircuit", "ClockPathJitter", "clock_path_jitter", "ClockPath"]

#: the logic style, a label
LOGIC_STYLES = ("cmos", "cml")
#: how the phases are made, a label
PHASE_GENERATORS = ("divider", "polyphase filter", "dll", "multi-phase oscillator", "single clock")
#: which edges the phases use
EDGES = ("both", "rising")
#: the share of a stage's swing its 10-90 % rise or fall time covers: a linear edge's slope is SLOPE_SHARE swing / t
SLOPE_SHARE = 0.8
#: the shapes of a stage's edge, for its slope at the crossing from its 10-90 % time: a straight line, or a sine's half period
EDGE_SHAPES = ("linear", "sine")
#: a sine edge's slope at its crossing over swing / t, t its 10-90 % time: half the swing times its angular frequency w, with
#: t = 2 asin(0.8) / w, so asin(0.8) = 0.9273 (a linear edge's 0.8 is 0.863 of it)
SINE_SLOPE_SHARE = math.asin(0.8)


def _finite(name, v, *, positive=False, non_negative=False) -> float:
    x = float(v)
    if not math.isfinite(x) or (positive and not x > 0) or (non_negative and x < 0):
        kind = "positive and finite" if positive else ("0 or positive and finite" if non_negative else "finite")
        raise ValueError(f"{name} is {kind}, not {v!r}")
    return x


@dataclass(frozen=True)
class ClockStage:
    """One stage of a clock path: a buffer, an inverter, a divider's output, a multiplexer.

    Parameters
    ----------
    swing_v : float
        Its output swing, low to high, V (a CML stage's single-ended swing at the next stage's input, or its differential swing
        with ``noise_v`` and the threshold offset taken differentially too).
    rise_s : float
        Its output's 10-90 % rise time.
    fall_s : float, optional
        Its 90-10 % fall time; default the rise time.
    noise_v : float, default 0
        sigma_v, the RMS voltage noise at its output crossing, referred to the swing it is given against.
    floor_dbc_hz : float, optional
        A white phase-noise floor of the stage, dBc/Hz on the clock at f_clk, in place of ``noise_v``. It is integrated from 0 to
        f_baud / 2 only, the band of one sample per UI (as a white RMS in UI is read): the floor beyond f_baud / 2 is not counted
        (the PLL article's finding 6).
    delay_per_v_s : float, default 0
        K_d, its delay's sensitivity to its supply, s/V; signed (a CMOS stage is faster on a higher supply: negative).
    rise_fall_mismatch_s : float, default 0
        t_pLH - t_pHL: how much later its output rises than it falls for the same input.
    inverts : bool, default False
    rail : Rail or SupplyNoise, optional
        What feeds it; needed for PSIJ, with ``delay_per_v_s``.
    name : str, default "stage"
    edge_shape : {"linear", "sine"}, default "linear"
        How its slope at the crossing follows from its 10-90 % times: a linear edge's 0.8 swing / t, or a sine's asin(0.8)
        swing / t (0.927 swing / t), for a stage running at the top of its bandwidth whose edge is its clock's sine.

    Raises
    ------
    ValueError
        A swing or an edge time that is not positive, a noise both as a voltage and as a floor, a rail that is not a rail, or an
        edge shape it does not know.

    Examples
    --------
    >>> st = ClockStage(0.8, 20e-12, noise_v=1e-3)
    >>> [round(s / 1e9, 6) for s in st.slopes()]                  # 0.8 * 0.8 V / 20 ps, rising and falling, in V/ns
    [32.0, 32.0]
    >>> round(ClockStage(0.8, 20e-12, edge_shape="sine").slopes()[0] / 1e9, 3)    # asin(0.8) * 0.8 V / 20 ps
    37.092
    >>> [s.name for s in st.repeat(3)]
    ['stage[0]', 'stage[1]', 'stage[2]']
    """

    swing_v: float
    rise_s: float
    fall_s: float | None = None
    noise_v: float = 0.0
    floor_dbc_hz: float | None = None
    delay_per_v_s: float = 0.0
    rise_fall_mismatch_s: float = 0.0
    inverts: bool = False
    rail: Rail | None = None
    name: str = "stage"
    edge_shape: str = "linear"

    def __post_init__(self):
        object.__setattr__(self, "swing_v", _finite("swing_v", self.swing_v, positive=True))
        object.__setattr__(self, "rise_s", _finite("rise_s", self.rise_s, positive=True))
        object.__setattr__(self, "fall_s", self.rise_s if self.fall_s is None else _finite("fall_s", self.fall_s, positive=True))
        object.__setattr__(self, "noise_v", _finite("noise_v", self.noise_v, non_negative=True))
        if self.floor_dbc_hz is not None:
            object.__setattr__(self, "floor_dbc_hz", _finite("floor_dbc_hz", self.floor_dbc_hz))
            if self.noise_v > 0:
                raise ValueError(f"{self.name}: give the stage's noise as noise_v or as floor_dbc_hz, not both")
        object.__setattr__(self, "delay_per_v_s", _finite("delay_per_v_s", self.delay_per_v_s))
        object.__setattr__(self, "rise_fall_mismatch_s", _finite("rise_fall_mismatch_s", self.rise_fall_mismatch_s))
        object.__setattr__(self, "inverts", bool(self.inverts))
        if isinstance(self.rail, SupplyNoise):
            object.__setattr__(self, "rail", Rail(self.rail))
        if self.rail is not None and not isinstance(self.rail, Rail):
            raise ValueError(f"{self.name}: a stage's rail is a Rail or a SupplyNoise")
        if self.edge_shape not in EDGE_SHAPES:
            raise ValueError(f"{self.name}: edge_shape is one of {EDGE_SHAPES}, not {self.edge_shape!r}")

    def slopes(self) -> tuple:
        """``(S_r, S_f)``: the slopes of its rising and falling outputs at the crossing, V/s: 0.8 swing over the edge's 10-90 %
        time for a linear edge, asin(0.8) swing over it for a sine's."""
        share = SINE_SLOPE_SHARE if self.edge_shape == "sine" else SLOPE_SHARE
        return (share * self.swing_v / self.rise_s, share * self.swing_v / self.fall_s)

    def repeat(self, n: int) -> tuple:
        """n identical stages in series, named ``name[i]``, on the same rail (so their PSIJ adds coherently and their random
        jitter in quadrature)."""
        if not (isinstance(n, (int, np.integer)) and n >= 1):
            raise ValueError("repeat a stage 1 or more times")
        return tuple(replace(self, name=f"{self.name}[{i}]") for i in range(int(n)))


@dataclass(frozen=True)
class ClockPathCircuit:
    """A clock path's circuit: its clocking, its stages and its point of use (module notes).

    Parameters
    ----------
    clock_hz : float
        f_clk, the clock's frequency on the path.
    symbol_rate_hz : float
        f_baud; N f_clk must equal it.
    n_phases : int, default 1
        N: 1 full rate, 2 half rate, 4 quarter rate, any N >= 1.
    edges : {"both", "rising"}, optional
        Default ``"both"`` for an even N, ``"rising"`` for an odd one (which needs it).
    phase_generator : str, default "divider"
        A label, one of :data:`PHASE_GENERATORS`.
    logic : {"cmos", "cml"}, default "cmos"
        A label; it sets no value.
    stages : sequence of ClockStage, default ()
        From the source to the point of use.
    threshold_offset_v : float, default 0
        V_os of the receiving stage, V: a positive one crosses above the middle of the swing.
    slopes_v_per_s : (float, float), optional
        (S_r, S_f) at the receiving stage's input; default the last stage's. Needed with a threshold offset and no stage.
    phase_skews_s : sequence of float, default ()
        One static skew per phase (routing, an I/Q generator), seconds, positive late; empty for none.
    corrector_residual_s : sequence of float, optional
        A duty-cycle or quadrature corrector's residual, one per phase, seconds: where given it replaces the threshold offset's,
        the mismatch's and the skews' static offsets.
    edge_sampler_skew_s : float, default 0
        On a receiver, the edge samples' distance from the middle between two data samples, seconds.
    name : str, default "clock path"

    Raises
    ------
    ValueError
        N f_clk not equal to f_baud, ``"both"`` edges with an odd N, a label not in its list, a skew or residual list of the
        wrong length, a stage that is not a :class:`ClockStage`, or a threshold offset with no slope to read it.

    Examples
    --------
    >>> c = ClockPathCircuit(26.5625e9, 53.125e9, 2, threshold_offset_v=0.01, slopes_v_per_s=(2e10, 1e10))
    >>> r = clock_path_jitter(c)
    >>> round(r.dcd_ui / 53.125e9 / 1e-12, 9)                    # V_os (1/S_r + 1/S_f) = 0.5 ps + 1 ps, in ps
    1.5
    """

    clock_hz: float
    symbol_rate_hz: float
    n_phases: int = 1
    edges: str | None = None
    phase_generator: str = "divider"
    logic: str = "cmos"
    stages: tuple = ()
    threshold_offset_v: float = 0.0
    slopes_v_per_s: tuple | None = None
    phase_skews_s: tuple = ()
    corrector_residual_s: tuple | None = None
    edge_sampler_skew_s: float = 0.0
    name: str = "clock path"

    def __post_init__(self):
        f_clk = _finite("clock_hz", self.clock_hz, positive=True)
        f_b = _finite("symbol_rate_hz", self.symbol_rate_hz, positive=True)
        n = self.n_phases
        if not (isinstance(n, (int, np.integer)) and n >= 1):
            raise ValueError("n_phases is a whole number, 1 or more")
        if abs(n * f_clk - f_b) > 1e-9 * f_b:
            raise ValueError(f"{self.name}: {n} phases of a {f_clk:.6g} Hz clock make {n * f_clk:.6g} edges a second, not the "
                             f"symbol rate {f_b:.6g}: N f_clk is f_baud")
        edges = ("both" if n % 2 == 0 else "rising") if self.edges is None else self.edges
        if edges not in EDGES:
            raise ValueError(f"edges is one of {EDGES}, not {self.edges!r}")
        if edges == "both" and n % 2:
            raise ValueError(f"{self.name}: phases on both edges come in pairs: an odd N ({n}) uses rising edges only")
        if self.phase_generator not in PHASE_GENERATORS:
            raise ValueError(f"phase_generator is one of {PHASE_GENERATORS}, not {self.phase_generator!r}")
        if self.logic not in LOGIC_STYLES:
            raise ValueError(f"logic is one of {LOGIC_STYLES}, not {self.logic!r}")
        stages = tuple(self.stages)
        if not all(isinstance(s, ClockStage) for s in stages):
            raise ValueError("a clock path's stages are ClockStage objects")
        vos = _finite("threshold_offset_v", self.threshold_offset_v)
        slopes = self.slopes_v_per_s
        if slopes is not None:
            slopes = tuple(_finite("a slope", v, positive=True) for v in slopes)
            if len(slopes) != 2:
                raise ValueError("slopes_v_per_s is (S_r, S_f)")
        elif vos != 0 and not stages:
            raise ValueError(f"{self.name}: a threshold offset needs the slopes at the receiving stage: give slopes_v_per_s or a "
                             "stage")
        skews = tuple(_finite("a phase skew", v) for v in self.phase_skews_s)
        if skews and len(skews) != n:
            raise ValueError(f"{self.name}: give one skew per phase ({n}), or none")
        res = self.corrector_residual_s
        if res is not None:
            res = tuple(_finite("a corrector residual", v) for v in res)
            if len(res) != n:
                raise ValueError(f"{self.name}: a corrector's residual is one offset per phase ({n})")
        for k, v in (("clock_hz", f_clk), ("symbol_rate_hz", f_b), ("n_phases", int(n)), ("edges", edges), ("stages", stages),
                     ("threshold_offset_v", vos), ("slopes_v_per_s", slopes), ("phase_skews_s", skews),
                     ("corrector_residual_s", res),
                     ("edge_sampler_skew_s", _finite("edge_sampler_skew_s", self.edge_sampler_skew_s))):
            object.__setattr__(self, k, v)

    def phase_edge(self, k: int) -> str:
        """Which edge phase k uses at the point of use: ``"rising"`` or ``"falling"`` (UI k is sampled on phase k mod N)."""
        k = int(k) % self.n_phases
        return "rising" if self.edges == "rising" or k < self.n_phases // 2 else "falling"


class ClockPathJitter(NamedTuple):
    """A clock path's timing terms in UI at the symbol rate (:func:`clock_path_jitter`).

    ``offsets_ui`` one static offset per phase with their mean removed (UI k on phase k mod N); ``mean_offset_ui`` that mean, a
    plain phase shift; ``static_terms`` the uncorrected static offsets per phase by cause (``"threshold offset"``, ``"rise/fall
    mismatch"``, ``"phase skews"``), UI; ``replaced`` the causes a corrector's residual replaced (empty with no corrector);
    ``dcd_ui`` at N = 2 the duty-cycle distortion peak to peak (phase 0's offset less phase 1's), else None; ``edge_sampler_skew_ui``;
    ``rj_ui`` the random jitter's RMS over the phases and ``rj_ui_per_phase`` each phase's; ``psij`` the supply's jitter (a
    :class:`~linkelf.core.noise.supply.SupplyJitter`, None with no stage on a rail), untracked, as every timing source is
    before a clock recovery's tracking applies where a link reads it; the labels ``n_phases``, ``edges``, ``phase_generator``,
    ``logic``.
    """

    offsets_ui: tuple
    mean_offset_ui: float
    static_terms: dict
    replaced: tuple
    dcd_ui: float | None
    edge_sampler_skew_ui: float
    rj_ui: float
    rj_ui_per_phase: tuple
    psij: SupplyJitter | None
    n_phases: int
    edges: str
    phase_generator: str
    logic: str

    def duty_cycle(self) -> DutyCycle:
        """The half-rate duty-cycle distortion as a :class:`~linkelf.core.noise.jitter.DutyCycle` (the bypassed form of this
        path).

        Raises
        ------
        ValueError
            N other than 2.
        """
        if self.n_phases != 2:
            raise ValueError(f"a DutyCycle is the two-phase case; this path has {self.n_phases} phases: read offsets_ui")
        return DutyCycle(self.dcd_ui)


def clock_path_jitter(circuit: ClockPathCircuit, *, extra_couplings=(), points_per_decade: int = 200) -> ClockPathJitter:
    """A clock path's per-phase offsets, edge sampler skew, random jitter and PSIJ, in UI (module notes).

    Parameters
    ----------
    circuit : ClockPathCircuit
    extra_couplings : sequence of SupplyCoupling, default ()
        Other parts on the stages' supplies, summed coherently with them: a PLL's oscillator
        (:meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings`), whose pushing is then left out of the PLL's profile
        (:meth:`~linkelf.core.noise.pll.PllNoise.output_profile` with ``exclude=("vco supply",)``) so the supply counts once.
    points_per_decade : int, default 200
        The PSIJ table's density (:func:`~linkelf.core.noise.supply.supply_jitter`).

    Returns
    -------
    ClockPathJitter

    Examples
    --------
    An empty path is exactly zero:

    >>> r = clock_path_jitter(ClockPathCircuit(13.28125e9, 53.125e9, 4))
    >>> r.offsets_ui, r.rj_ui, r.psij, r.edge_sampler_skew_ui
    ((0.0, 0.0, 0.0, 0.0), 0.0, None, 0.0)
    """
    if not isinstance(circuit, ClockPathCircuit):
        raise ValueError("clock_path_jitter takes a ClockPathCircuit")
    c = circuit
    n, fb = c.n_phases, c.symbol_rate_hz

    def walk(use_edge: str) -> tuple:
        """(the mismatch's static delay, the random variance in s^2) of an edge that reaches the point of use as ``use_edge``."""
        flips = sum(s.inverts for s in c.stages) % 2
        rising = (use_edge == "rising") != bool(flips)                  # the edge's kind at the path's start
        delay, var = 0.0, 0.0
        for s in c.stages:
            rising = rising != s.inverts                                # the stage's output transition
            delay += (0.5 if rising else -0.5) * s.rise_fall_mismatch_s
            sr, sf = s.slopes()
            var += (s.noise_v / (sr if rising else sf)) ** 2
        return delay, var

    slopes = c.slopes_v_per_s if c.slopes_v_per_s is not None else (c.stages[-1].slopes() if c.stages else None)
    kinds = {e: walk(e) for e in ("rising", "falling")}
    floor_ui2 = 0.0
    for s in c.stages:
        if s.floor_dbc_hz is not None:
            floor_ui2 += 2.0 * 10.0 ** (s.floor_dbc_hz / 10.0) * (fb / 2) * (fb / (2 * math.pi * c.clock_hz)) ** 2
    vos = c.threshold_offset_v

    def threshold(edge: str) -> float:
        if vos == 0:
            return 0.0
        return vos / slopes[0] if edge == "rising" else -vos / slopes[1]

    edges = [c.phase_edge(k) for k in range(n)]
    th = tuple(threshold(e) * fb for e in edges)
    mm = tuple(kinds[e][0] * fb for e in edges)
    sk = tuple(v * fb for v in c.phase_skews_s) if c.phase_skews_s else (0.0,) * n
    static = {"threshold offset": th, "rise/fall mismatch": mm, "phase skews": sk}
    if c.corrector_residual_s is not None:
        raw = [v * fb for v in c.corrector_residual_s]
        replaced = tuple(static)
    else:
        raw = [a + b + d for a, b, d in zip(th, mm, sk)]
        replaced = ()
    mean = sum(raw) / n
    offsets = tuple(v - mean for v in raw)
    if all(v == 0.0 for v in raw):
        offsets, mean = (0.0,) * n, 0.0
    rj_phase = tuple(math.sqrt(kinds[e][1] * fb**2 + floor_ui2) for e in edges)
    rj = math.sqrt(sum(v * v for v in rj_phase) / n)
    couplings = [SupplyCoupling(s.rail, s.delay_per_v_s, name=s.name) for s in c.stages
                 if s.rail is not None and s.delay_per_v_s != 0]
    couplings += list(extra_couplings)
    psij = supply_jitter(couplings, fb, name=f"{c.name} PSIJ", points_per_decade=points_per_decade) if couplings else None
    dcd = (offsets[0] - offsets[1]) if n == 2 else None
    return ClockPathJitter(offsets, mean, static, replaced, dcd, c.edge_sampler_skew_s * fb, rj, rj_phase, psij, n, c.edges,
                           c.phase_generator, c.logic)


@dataclass(frozen=True)
class ClockPath:
    r"""A clock path's timing at the samplers, the parameter both ends of a link take (the clock recovery's in the step): every term off by default, so an empty path changes nothing.

    It sits inside a clock recovery's loop, after its phase interpolator: each term moves the sampling instants the loop's detector
    reads, so the loop responds to it. Built from numbers, or from a circuit's analysis by :meth:`from_jitter`.

    Parameters
    ----------
    n_phases : int, default 1
        The phases the samplers take in turn: UI k is sampled on phase k mod N (absolute index), its data and its edge sample both.
    offsets_ui : sequence of float, default ()
        One static offset per phase, UI (positive: later), N of them (() for none). Kept as given, their mean included: a loop locks
        to the mean (its phase moves by minus the mean), so on a loop's link they act as their mean-removed values; on a sampler with no
        loop the mean is a plain shift. Two phases at +-d/2 are :class:`~linkelf.core.noise.jitter.DutyCycle`\ (d)'s convention: even
        UIs late.
    edge_skew_ui : float, default 0
        The edge samples' skew against the data samples, UI (positive: the edge sampler later than half a UI before its data
        sample). It moves only the edge samples: a bang-bang loop, which centres its edges on the crossings, moves the data
        samples by minus it.
    rj_ui : float, default 0
        The path's own random jitter, RMS, white, independent per UI, on both samples of a UI.
    sources : sequence of NoiseSource, default ()
        Timing sources of the path (UI^2/Hz spectra, a supply's jitter among them), on both samples.
    tones : sequence of (amplitude_ui, f_hz) or (amplitude_ui, f_hz, phase_rad), default ()
        Periodic jitter of the path, peak UI.

    Examples
    --------
    >>> ClockPath().empty, ClockPath(n_phases=2, offsets_ui=(0.01, -0.01)).empty
    (True, False)
    >>> ClockPath(n_phases=4, offsets_ui=(0.02, 0.0, 0.0, 0.0)).centred_offsets_ui
    (0.015, -0.005, -0.005, -0.005)
    """

    n_phases: int = 1
    offsets_ui: tuple = ()
    edge_skew_ui: float = 0.0
    rj_ui: float = 0.0
    sources: tuple = ()
    tones: tuple = ()

    def __post_init__(self):
        n = self.n_phases
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or int(n) < 1:
            raise ValueError(f"n_phases is a whole number of 1 or more, not {n!r}")
        offs = tuple(float(v) for v in self.offsets_ui)
        if offs and len(offs) != int(n):
            raise ValueError(f"offsets_ui holds one offset per phase: {int(n)} phases, {len(offs)} offsets")
        if not all(np.isfinite(offs)) or not np.isfinite(self.edge_skew_ui):
            raise ValueError("a clock path's offsets and skew are finite")
        if not (np.isfinite(self.rj_ui) and self.rj_ui >= 0):
            raise ValueError(f"rj_ui is 0 or more, not {self.rj_ui!r}")
        for src in self.sources:
            if getattr(src, "quantity", None) != "timing":
                raise ValueError(f"a clock path's sources are timing sources (UI^2/Hz), not {getattr(src, 'quantity', src)!r}")
        object.__setattr__(self, "offsets_ui", offs)
        object.__setattr__(self, "sources", tuple(self.sources))
        object.__setattr__(self, "tones", tuple(tuple(float(x) for x in t) for t in self.tones))

    @property
    def empty(self) -> bool:
        """Whether it moves nothing."""
        return not (any(self.offsets_ui) or self.edge_skew_ui or self.rj_ui or self.sources or self.tones)

    @property
    def centred_offsets_ui(self) -> tuple:
        """The per-phase offsets less their mean: what a loop leaves of them at the sampling instants."""
        if not self.offsets_ui:
            return ()
        m = float(np.mean(self.offsets_ui))
        return tuple(v - m for v in self.offsets_ui)

    @classmethod
    def from_jitter(cls, j: ClockPathJitter) -> "ClockPath":
        """The path of a circuit's analysis (:func:`clock_path_jitter`): its per-phase offsets with their mean put back, its edge
        sampler skew, its random jitter and its supply's jitter (a timing source and tones)."""
        offs = tuple(float(v) + float(j.mean_offset_ui) for v in j.offsets_ui)
        sources, tones = (), ()
        if j.psij is not None:
            sources = () if j.psij.source is None else (j.psij.source,)
            tones = tuple(getattr(j.psij.tones, "tones", ()) or ())
        return cls(int(j.n_phases), offs, float(j.edge_sampler_skew_ui), float(j.rj_ui), sources, tones)
