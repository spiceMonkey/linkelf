"""Linear blocks on the waveform grid: a long FIR (a channel), a rational filter (CTLE, receiver
filters) and an integer delay. Each offers both views, and its linear view is exactly the frequency
response of its process view (for the rational filter, of the discretized filter; its note gives the
discretization error against the analog response).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.convolution import overlap_save_chunk, overlap_save_init, overlap_save_plan
from linkelf.core.operators.filters import Zpk, sos_chunk, zpk_response
from linkelf.core.operators.sampled_filters import discretization_error, discretize_zpk, sos_response
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter

__all__ = ["AcCoupling", "ConvolutionFIR", "RationalFilter", "SampleDelay", "SlowCorner"]


def _same_kind(name, chunk, kinds=("waveform",)):
    if chunk.kind not in kinds:
        raise ValueError(f"{name} takes a {' or '.join(kinds)} chunk, not {chunk.kind}")


@dataclass
class ConvolutionFIR(Block):
    """A long FIR on the sample grid (a channel's impulse response), filtered by overlap-save.

    ``taps`` are impulse-response samples at ``timebase.dt_s`` (as the statistical engine's
    ``uneq_imp_response``: y = taps convolved with x on the grid).
    """

    name: str
    taps: np.ndarray
    timebase: TimeBase
    block_len: int | None = None
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    _plan: object = field(init=False, repr=False)

    def __post_init__(self):
        self._refuse_noise()
        self.taps = np.asarray(self.taps, dtype=float).ravel()
        self._plan = overlap_save_plan(self.taps, self.block_len or max(1024, self.taps.size))

    def stages(self) -> tuple:
        return Filter("taps", self.forward, h=self._h), self.curve_stage()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        n = np.arange(self.taps.size)
        h = np.exp(-2j * np.pi * f_hz[:, None] * n[None, :] * self.timebase.dt_s) @ self.taps
        return LinearView(f_hz=f_hz, h=h, noise=self.noise)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        return overlap_save_init(self._plan)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        _same_kind(self.name, chunk)
        y, state = overlap_save_chunk(chunk.values, self._plan, state)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "waveform", chunk.unit), state=state,
                             consumed=chunk.n)


@dataclass
class RationalFilter(Block):
    """An analog rational filter (CTLE, Butterworth, Bessel-Thomson) run as discrete sections.

    ``zpk`` may be one :class:`~linkelf.core.operators.filters.Zpk` or a sequence of them in cascade (e.g. a
    CTLE's main stage and low-frequency shelf, as the statistical engine applies them).
    ``discretization``: the rule of :func:`~linkelf.core.operators.sampled_filters.discretize_zpk` (its ``method``); the default
    ``"bilinear"`` is the statistical engine's operator. :class:`~linkelf.blocks.analog.Ctle` names its rule the same way. A walk
    filters a pulse with this block's own sections whatever the rule, as the time domain runs it (to 1e-15 of the
    pulse's peak), and a noise through it by its analytical form, the same as the sections to within the rule's error
    up to the band where the noise is (a noise flat to f_b within 1.5 % on a pole at 0.4 f_b with every rule at 8 samples per UI).

    **What the bilinear transform costs.** The default rule maps the analog frequency f to (fs / pi) tan(pi f / fs) with no
    prewarping, so the filter the samples run is the analog one read at a frequency a little higher: its corner sits low by
    about (pi f_c / fs)^2 / 3 of itself, and the error grows with f and falls four times with each doubling of the samples per
    UI. Every rational block runs it this way (this one, a :class:`~linkelf.blocks.analog.Tia`'s pole, a
    :class:`~linkelf.blocks.analog.TxDriver`'s response, a photodiode's pole) but the :class:`~linkelf.blocks.analog.Ctle`,
    which prewarps at f_b / 2 by default. For one pole, the worst gain error up to f_b / 2 (up to f_b in brackets), from
    :func:`~linkelf.core.operators.sampled_filters.discretization_error`:

    ===================  =================  =================  =================  =================
    pole at              8 samples per UI   16                 32                 64
    ===================  =================  =================  =================  =================
    0.5 f_b              0.057 dB (0.38)    0.014 dB (0.090)   0.004 dB (0.022)   0.001 dB (0.006)
    0.75 f_b             0.035 dB (0.30)    0.009 dB (0.072)   0.002 dB (0.018)   0.001 dB (0.004)
    1.0 f_b              0.023 dB (0.24)    0.006 dB (0.057)   0.001 dB (0.014)   0.000 dB (0.003)
    ===================  =================  =================  =================  =================

    The phase error up to f_b / 2 is 0.37 degrees at 8 samples per UI and 0.09 at 16 for the pole at 0.5 f_b. A higher-order
    filter adds its sections' errors. :meth:`discretization_note` gives this filter's own figures, and a time-domain run with
    jitter notes the worst of its link's in its provenance. Where it matters, give ``discretization="prewarp"``
    with ``f_match_hz``, or run more samples per UI.
    """

    name: str
    zpk: object
    timebase: TimeBase
    discretization: str = "bilinear"
    f_match_hz: float | None = None
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    sos: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        self._refuse_noise()
        stages = [self.zpk] if isinstance(self.zpk, Zpk) else list(self.zpk)
        self.zpk = tuple(stages)
        fs = 1 / self.timebase.dt_s
        self.sos = np.vstack([discretize_zpk(z, fs, self.discretization, f_match_hz=self.f_match_hz) for z in stages])

    def discretization_note(self, f_max_hz=None) -> str:
        fs = 1 / self.timebase.dt_s
        f = np.linspace(0, f_max_hz or 1 / self.timebase.ui_s, 201)
        errs = [discretization_error(z, fs, f, self.discretization, f_match_hz=self.f_match_hz) for z in self.zpk]
        return (f"{self.discretization} at {self.timebase.samples_per_ui} samples/UI: max error up to "
                f"{f[-1] / 1e9:.4g} GHz {max(e.max_mag_db for e in errs):.2e} dB, "
                f"{max(e.max_phase_deg for e in errs):.2e} deg per stage")

    def stages(self) -> tuple:
        return Filter("response", self.forward, form=self.zpk, h=self._h), self.curve_stage()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=sos_response(self.sos, f_hz, 1 / self.timebase.dt_s), noise=self.noise,
                          note="discrete response (what the process view does); " + self.discretization_note())

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        _same_kind(self.name, chunk)
        y, state = sos_chunk(self.sos, np.asarray(chunk.values, dtype=float), state)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "waveform", chunk.unit), state=state,
                             consumed=chunk.n)


class AcCoupling(NamedTuple):
    """What a link states of AC coupling. It cannot be detected from data that starts above the corner, so it is stated, with its values.

    Parameters
    ----------
    c_f : float
        The capacitor on each leg, in F.
    z_d_ohm : float, default 100
        The differential impedance of the path it looks into. A matched path has it at each end, and the two capacitors are in
        series, so the time constant is ``z_d_ohm * c_f``.
    h_dc : float, default 0
        |H(0)|: 0 for a capacitor, more for a leak, which makes the corner a shelf.

    Examples
    --------
    >>> round(AcCoupling(100e-9).corner_hz)
    15915
    """

    c_f: float
    z_d_ohm: float = 100.0
    h_dc: float = 0.0

    @property
    def tau_s(self) -> float:
        return float(self.z_d_ohm) * float(self.c_f)

    @property
    def corner_hz(self) -> float:
        return 1 / (2 * np.pi * self.tau_s)


@dataclass
class SlowCorner(Block):
    """The slow corner of AC coupling: H(s) = (h_dc + s tau) / (1 + s tau), far below the grid of a network section.

    A section's FIR cannot hold it: its window is 100 ns and this time constant is hundreds of thousands of UI. So it is a filter of its
    own, recursive in a time-domain run as a CTLE is, which shows the wander of a pattern that is not DC balanced, and a noise term in a
    statistical run: on random symbols of RMS sigma_a, (1 - h_dc) sigma_a sqrt(T / (2 tau)).

    :func:`~linkelf.system.config.configure` puts one after the section of an ``ac_cap``, or of a network that states ``ac_coupled``.

    Parameters
    ----------
    name : str
    coupling : AcCoupling
    timebase : TimeBase

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> c = SlowCorner("corner", AcCoupling(100e-9), tb)
    >>> [type(s).__name__ for s in c.stages()], c.stages()[0].slow
    (['Filter', 'TransferCurve'], True)
    >>> round(float(abs(c.linear([1e9]).h[0])), 6), round(float(abs(c.linear([c.coupling.corner_hz]).h[0])), 3)
    (1.0, 0.707)
    >>> round(c.wander_rms(1.0) * 1e3, 4)
    0.9701
    """

    name: str
    coupling: AcCoupling
    timebase: TimeBase
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("coupling", "value"),)

    def __post_init__(self):
        self._refuse_noise()
        c = self.coupling
        if not (c.c_f > 0 and c.z_d_ohm > 0):
            raise ValueError(f"{self.name}: AC coupling needs a capacitor and a load, not {c}")
        if not 0 <= c.h_dc < 1:
            raise ValueError(f"{self.name}: |H(0)| must be from 0 to below 1, not {c.h_dc}")
        tau = c.tau_s
        self.filter = RationalFilter(self.name, Zpk(np.array([-c.h_dc / tau]), np.array([-1 / tau]), 1.0), self.timebase)

    def stages(self) -> tuple:
        return Filter("corner", self.forward, form=self.filter.zpk, h=self._h, slow=True), self.curve_stage()

    def wander_rms(self, sigma_a: float) -> float:
        """RMS of the baseline wander on random symbols of RMS ``sigma_a``."""
        return (1 - self.coupling.h_dc) * float(sigma_a) * float(np.sqrt(self.timebase.ui_s / (2 * self.coupling.tau_s)))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=zpk_response(f_hz, self.filter.zpk[0]), note="the analytical corner; a run filters at its own sample rate")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return self.filter.init_state(timebase, rng)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        return self.filter.forward(chunk, state, settings)


@dataclass
class SampleDelay(Block):
    """A delay of a whole number of entries (samples of a waveform, or UIs of a samples chunk); used,
    e.g., to put a crosstalk aggressor at the phase the statistical engine assumes."""

    name: str
    n: int
    timebase: TimeBase
    kind: str = "waveform"
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("n", "index", "entries"),)

    def __post_init__(self):
        self._refuse_noise()

    @property
    def input_kinds(self):
        return frozenset({self.kind})

    @property
    def output_kind(self):
        return self.kind

    def stages(self) -> tuple:
        return Filter("delay", self.forward, h=self._h), self.curve_stage()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        step = self.timebase.dt_s if self.kind == "waveform" else self.timebase.ui_s
        return LinearView(f_hz=f_hz, h=np.exp(-2j * np.pi * f_hz * self.n * step), noise=self.noise)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return np.zeros(int(self.n))

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        _same_kind(self.name, chunk, (self.kind,))
        full = np.r_[state, np.asarray(chunk.values, dtype=float)]
        y = full[: chunk.n]
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, chunk.kind, chunk.unit),
                             state=full[chunk.n:], consumed=chunk.n)
