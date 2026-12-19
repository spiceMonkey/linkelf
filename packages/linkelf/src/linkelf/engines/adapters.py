"""Adaptation algorithms: what sets a block from what the blocks show, off the signal path.

The FFE, the DFE, the CTLE and the VGA hold their values and take updates. Everything that decides those values is an
:class:`Adapter` here, in the optimization engine, not a block. A link holds its adapters beside its blocks
(:attr:`Link.adapters <linkelf.blocks.link.Link>`), and the routes it already has say what each one drives. The clock is the
exception: :class:`~linkelf.blocks.clock.base.ClockRecovery` stays a loop block, since it is fast and runs on its own hardware loop.

**One interface, two moments.** An adapter declares what it reads, :meth:`Adapter.probes`, what it sets, :attr:`Adapter.sets`, how
often, :attr:`Adapter.interval_ui`, and how long a decision takes to act, ``latency_ui``. :meth:`Adapter.step` takes what it
observed and its state, and gives what it decided. During a closed-loop run the time-domain engine calls that as data arrives,
and the updates reach the blocks as :class:`~linkelf.core.types.SettingUpdate` values at absolute symbol indices, through the routes.
Between runs, :func:`~linkelf.system.adapt.between_runs` runs the link, reads the same probes, and calls the same ``step`` on the whole
record, as one interval. A solver and an adapter are the same kind of object, a named function of what the blocks show that sets
block settings, and they differ in when they run: both are in :data:`~linkelf.engines.base.SOLVERS`, adapters under the role
``"adaptation"``.

**Modes**. Each adapter here is Off, Fixed or Live. Off and Fixed have no feedback, so they are settled before a run, in
either engine mode: :func:`settle_adaptation` for the equalizers and the CTLE, and :func:`~linkelf.system.config.configure` for gain.
A Live one crosses blocks, so it runs in closed-loop mode, with a declared update interval and latency, updates at absolute symbol
indices (:mod:`linkelf.core.signal.dsp.adapt`, :mod:`linkelf.core.signal.dsp.agc`). A run that counts errors freezes a loop with ``freeze_ui``.

**State.** An adapter keeps its memory in the state :meth:`Adapter.init_state` gives and :meth:`Adapter.step` hands back, as a block
does, so results do not depend on how a run is cut. None of these draw random numbers, so the stream a run spawns for
each stays unused.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from functools import partial
from typing import ClassVar, Mapping, NamedTuple

import numpy as np

from linkelf.core.signal.dsp.taps import TapLimits, check_tap_limits, tap_limits, tap_violations
from linkelf.core.signal.dsp.adapt import (SOLVE_LIMITS, TAP_RULES, ctle_loop_chunk, ctle_loop_new, ctle_loop_settings,
                                           pulse_at_phase, solve_taps, tap_loop_chunk, tap_loop_new, tap_loop_taps,
                                           tap_loop_violations)
from linkelf.core.signal.ams.sampler import _SUPPORT
from linkelf.core.signal.dsp.basis import SolvePulse
from linkelf.core.signal.dsp.agc import AGC_DETECTORS, agc_chunk, agc_gains, agc_new
from linkelf.core.analysis.clipping import vga_solve_gain
from linkelf.core.operators.lut import Lut1d, Lut2d, lut2d_window_index
from linkelf.core.signal.dsp.dpd import (DPD_RULES, drive_response, ends_line, indirect_learning, lut1d_lms_step, lut2d_lms_step,
                                         lut2d_output_error_step, record_delay)
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.analog import Ctle
from linkelf.blocks.base import Knob, Probe, ProcessResult
from linkelf.blocks.equalizer import TapEqualizer
from linkelf.blocks.gain import Vga
from linkelf.blocks.link import LinkError
from linkelf.blocks.paths import noise_autocorrelation
from linkelf.blocks.receiver import AdcQuantizer, DecisionFeedback, MlseDetector, Sampler, SymbolFFE
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.engines.base import SOLVERS, EngineOptions

__all__ = ["Adapter", "Wired", "EqualizerAdaptation", "CtleAdaptation", "GainControl", "DpdAdaptation", "ADAPT_MODES",
           "ADAPT_ERRORS", "GAIN_MODES", "DPD_SETTINGS", "SOLVE_ON", "settle_adaptation", "limit_warning"]

#: the modes of the adaptation loops
ADAPT_MODES = ("off", "fixed", "live")

#: where an adaptation loop's target comes from
ADAPT_ERRORS = ("decisions", "known")

#: what Fixed by solve solves on: each driven block's own basis, or the ideal one
SOLVE_ON = ("hardware", "ideal")

#: the modes of a gain control
GAIN_MODES = ("off", "fixed", "live")

#: what a DPD adapter sets on a transmitter: its memoryless DPD (1D LUT) and its DPD FFE (2D LUT), by the route's setting
DPD_SETTINGS = ("dpd", "ffe")


class Wired(NamedTuple):
    """An adapter on a link: what :meth:`Adapter.wire` gives the engine for a closed-loop run.

    ``adapter`` is bound to the blocks around it, ``blocks`` holds the blocks it changed, by name, and ``loop`` says how the engine
    steps it: ``source``, ``kind``, ``targets`` (each ``target``, ``setting``, and ``columns``: the part of its output for this target),
    ``observe``, and ``columns``: the width of its update rows."""

    adapter: "Adapter"
    blocks: Mapping
    loop: dict


def _one_loop(route, kind: str, observe: str, columns: int) -> dict:
    """The ``loop`` of an adapter or loop block with one route (:class:`Wired`)."""
    return {"source": route.source, "kind": kind, "observe": observe, "columns": columns,
            "targets": [{"target": route.target, "setting": route.setting, "columns": None}]}


@dataclass
class Adapter:
    """An adaptation algorithm: one interface, between runs and during a closed-loop run.

    A subclass is a dataclass whose first field is ``name``, unique among a link's blocks and adapters, with a ``latency_ui``. It
    writes :meth:`step`, and :meth:`init_state` if it has memory. That is all a new algorithm needs: nothing in a block or an
    engine changes, and it is routed like any other, ``link.add_route(name, block, setting, latency_ui)``.

    Parameters
    ----------
    latency_samples : int, default 0, keyword only
        Delay it declares beyond ``latency_ui``, on the grid of the link, which counts in a route given without a latency
        (:meth:`Link.route_latency_ui <linkelf.blocks.link.Link.route_latency_ui>`).

    Attributes
    ----------
    sets : mapping
        {a route's setting: the knob of the route's target it changes}. :meth:`Link.adapter_sets
        <linkelf.blocks.link.Link.adapter_sets>` gives them as addresses.
    KNOBS : tuple of Knob
        Its own settings, each one a field.
    kind : str
        What it is to the engine, in :class:`Wired`.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
    >>> a = GainControl("agc", tb, mode="live", target=0.3, kp=0.1, update_ui=256)
    >>> a.interval_ui, a.latency_ui, a.sets
    (256, 1, {'gain': 'gain_db'})
    >>> GainControl("agc", tb).interval_ui is None
    True
    >>> a.with_settings(update_ui=512).update_ui, a.update_ui
    (512, 256)
    """

    latency_samples: int = field(default=0, kw_only=True)

    KNOBS: ClassVar[tuple[Knob, ...]] = ()
    sets: ClassVar[Mapping[str, str]] = {}
    kind: ClassVar[str] = "adapter"

    @property
    def interval_ui(self) -> int | None:
        """The update interval of a closed-loop run; None when it is not Live."""
        return self.update_ui if getattr(self, "mode", "live") == "live" else None

    def knobs(self) -> Mapping[str, Knob]:
        """Its settings by name."""
        return {k.name: k for k in self.KNOBS}

    def settings(self) -> Mapping[str, object]:
        """The present value of every knob."""
        return {n: getattr(self, n) for n in self.knobs()}

    def with_settings(self, **values) -> "Adapter":
        """The same adapter with these knobs changed; this one does not change.

        Raises
        ------
        ValueError
            A name is not a knob of this adapter.
        """
        unknown = sorted(set(values) - set(self.knobs()))
        if unknown:
            raise ValueError(f"{self.name}: no knob {unknown}; it has {sorted(self.knobs())}")
        return dataclasses.replace(self, **values)

    def probes(self, link) -> tuple[Probe, ...]:
        """What it reads on ``link``."""
        return (Probe(getattr(self, "observe", None) or link.through[-1]),)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None = None):
        """Its memory at the start of a run. Default: none."""
        return None

    def step(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """What it decided from what it observed.

        Parameters
        ----------
        chunk : Chunk
            The block it observes, what is new since the last call.
        state : object
            What :meth:`init_state` gave, or the last call's.
        settings : tuple of SettingUpdate
            The rest of what it reads, each at the absolute index of its first entry.

        Returns
        -------
        ProcessResult
            ``out``: what it has now decided for each UI, from the first not handed out before, which the routes carry to the
            blocks. ``observables["updates"]``: a row per update.
        """
        raise NotImplementedError(f"{type(self).__name__} has no step")

    def wire(self, link, routes, options: EngineOptions) -> Wired:
        """How a closed-loop run steps it. Default: one route, nothing to bind, rows of two columns."""
        route = routes[0]
        return Wired(self, {}, _one_loop(route, self.kind, getattr(self, "observe", None) or link.through[-1], 2))

    def report(self, loop: dict, rows: np.ndarray, state) -> tuple[dict, list]:
        """Its entry in ``values["loops"]`` after a closed-loop run, and any warnings."""
        return {"updates": rows}, []

    def outcome(self, row: np.ndarray, loop: dict) -> dict:
        """The settings an update row stands for, ``{"block.knob": value}``, which a step between runs applies."""
        raise NotImplementedError(f"{type(self).__name__} says nothing of its settings between runs")


@dataclass
class EqualizerAdaptation(Adapter):
    """FFE and DFE adaptation: fit, LMS and the oracle, off the through path.

    ``link.add_route(adapt, ffe, "taps", latency_ui)`` and ``link.add_route(adapt, dfe, "taps", latency_ui)`` say
    what it drives: a :class:`~linkelf.blocks.receiver.SymbolFFE`, a
    :class:`~linkelf.blocks.receiver.DecisionFeedback`, or both. One loop has one latency.

    - ``mode="off"``: the blocks keep the taps they were built with; this block does nothing.
    - ``mode="fixed"``: the taps are decided once and held, with no feedback: given for every block it drives
      (``ffe_taps``, ``dfe_taps``), or all solved once from ``pulse_v`` at the sampler's fixed phase by
      :func:`~linkelf.core.signal.dsp.adapt.solve_taps`, with ``noise_var_v2``. FFE and DFE taps
      belong together, so a mix of the two is refused. Runs in either engine mode.
    - ``mode="live"``: only in closed-loop mode. Every ``update_ui`` UI, at absolute symbol indices, ``rule``
      decides new taps, which apply ``latency_ui`` UI later. The blocks need ``taps_input=True``, and they
      start from the taps they were built with.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    mode : {"off", "fixed", "live"}, default "off"
    rule : {"fit", "lms", "oracle"}, default "fit"
        Live's update rule. ``"fit"``, the behavioural default: a pulse fit of the last
        ``fit_ui`` UIs, DFE taps at the post-cursors, the FFE solved again; on decisions it does not open a closed
        eye, see Notes. ``"lms"``: an LMS step.
        ``"oracle"``: the exact pulse ``pulse_v`` at the sampling phase now, solved, an upper bound.
    lms_rule : {"plain", "sign"}, default "plain"
        Plain LMS by default, sign-sign LMS as the hardware form.
    mu_ffe, mu_dfe : float
        ``"lms"``: step sizes per update; ``mu_dfe`` defaults to ``mu_ffe``. An update's direction is the mean
        over its interval, so the time constant in UI grows with ``update_ui``: halve the two together.
    update_ui : int, default 64
    latency_ui : int, default 1
    ffe_limits, dfe_limits : tuple, optional
        ``(lo, hi)`` on the taps, scalars or one value per tap. ``lo == hi`` pins a tap. An LMS step stays inside
        them. A solve is a plain MMSE and checks against them: any violation is reported and the taps stay as solved.
    solve_limits : {"check", "constrained"}, default "check"
        What the limits do in a solve, :func:`~linkelf.core.signal.dsp.adapt.solve_taps`. ``"constrained"``: the limits inside
        the solve, an option. A pinned or anchored tap needs neither: it is a smaller linear solve.
    start_ui, freeze_ui : int
        A mode schedule: the taps hold until ``start_ui``, and from ``freeze_ui`` the loop is
        Fixed at the taps it reached.
    anchor_taps : sequence of int, optional
        FFE taps held at the value they have at symbol index ``anchor_ui`` while the others float (the anchor tap): the tap before the cursor gives a Mueller-Mueller CDR a lock point, see Notes. None: the
        engine's default, which is the profile's ``ffe_anchor_tap`` with a Mueller-Mueller CDR while the FFE keeps moving,
        by default that same tap, and none otherwise. ``()``: none, every tap floats.
    anchor_ui : int, default 0
    error : {"decisions", "known"}, default "decisions"
        Where the target comes from. ``"known"``: the transmitted symbols, an explicit option (the baseline).
        This is the target only: what the DFE feeds back is its own ``feedback``, and the whole baseline, with no error propagation, takes ``feedback="known"`` on the DFE as well.
    known_delay_ui : int, optional
        The transmitted symbol of slicer UI k is symbol k - this. Default: the delay of the slicer's decisions as the wiring gives it,
        the cursors of the Rx FFEs before the slicer that are not bypassed (a bypassed one passes its input and delays nothing, as a data-aided DFE's).
    fit_ui, fit_np, fit_dp : int, optional
        ``"fit"``, see :func:`~linkelf.core.signal.dsp.adapt.tap_loop_new`.
    pulse_v : array_like, optional
        The pulse at the sampler's input on the waveform grid, for ``"oracle"`` and Fixed by solve
        (:func:`~linkelf.core.signal.dsp.adapt.pulse_at_phase`). It does not follow a Live VGA or CTLE.
    noise_var_v2 : float, optional
        Noise at the FFE's input for the solve. Default for a fit: its own error. ``"oracle"`` and Fixed by
        solve need it: without noise the solve can put the cursor on any symbol.
    noise_autocorr_v2 : array_like or "carried", optional
        Fixed by solve: the noise at the FFE's input as an autocorrelation in V^2 at UI lags 0, 1, ..., in place of the white
        ``noise_var_v2``. ``"carried"`` takes it from the spectra of what the link's blocks declare
        (:func:`~linkelf.blocks.paths.noise_autocorrelation`), which is the noise a statistical run solves against: at the sampler,
        and for an FFE in the continuous-time path before the sampler (an :class:`~linkelf.blocks.receiver.AnalogFfe`) with that
        FFE taken out, the noise at its input, over as many lags as its basis's noise paths reach.
    ffe_taps, dfe_taps : array_like, optional
        Fixed: the taps given.
    observe : str, optional
        The slicer, a :class:`~linkelf.blocks.receiver.DecisionFeedback`. Default: the last block of the
        through path.
    compliance : TapLimits, optional
        Bound by the engine: the profile's tap limits on the blocks this drives
        (:func:`linkelf.profiles.design.tap_limits_from_profile`), which every update is checked against and which
        move nothing.
    solve_on : {"hardware", "ideal"}, default "hardware"
        What Fixed by solve solves on: ``"hardware"``, each driven block's own basis, what each of its taps
        does at the decision (:meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`), as a hardware loop converges on what the
        hardware does; ``"ideal"``, the ideal UI-spaced FIR and feedback whatever the blocks are. The same for a block whose
        hardware is ideal (the DSP blocks), whose basis is the ideal one.
    ffe_basis, dfe_basis : FfeBasis, DfeBasis, optional
        Bound by the engine for Fixed by solve with ``solve_on="hardware"``: the driven blocks' bases
        (:mod:`~linkelf.core.signal.dsp.basis`), None for the ideal one.

    Notes
    -----
    :meth:`step`: input a ``"samples"`` chunk (the slicer input) with ``SettingUpdate("symbols", decisions,
    apply_at_symbol=start)``, and as needed ``"input"`` (the first driven block's input), ``"known"`` (transmitted symbols),
    ``"fed"`` (what a data-aided DFE fed back) and ``"timing"`` (the sampler's offsets; their mean over an update's interval
    is the oracle's phase). Output: a ``"samples"`` chunk of shape (n_ffe + n_dfe, n): the taps of the UIs the loop has now
    decided, one column per UI, from the first not handed out before. Observable ``"updates"``: rows ``(ui, mse, *ffe, *dfe)``.

    The engine binds the fields after ``observe`` (:meth:`bind`).

    Floating banks: the blocks' positions are read from them, as ``ffe_mask`` and ``dfe_mask``,
    and kept by every mode and rule: a Live or solved tap outside the fixed part and the banks stays exactly
    zero, and this block never moves a bank. ``ffe_limits``, ``dfe_limits``, ``anchor_taps`` and given
    ``ffe_taps`` and ``dfe_taps`` stay on the flat line of taps. A ``"fit"`` needs ``fit_ui`` of at least
    2 N_p - 1 with a bank, and N_p grows with its reach (:func:`~linkelf.core.signal.dsp.adapt.tap_loop_new`).

    Tap limits: a run reports the taps found outside the block's limits or the profile's in
    ``values["loops"][name]["limit_violations"]`` and warns. LMS keeps the block's limits by itself, so with LMS only
    the profile's can be found. 802.3ck 93A.1.6.1's limit on the root-sum-of-squares of the floating taps' tail is
    not checked; each floating tap's magnitude limit is.

    The limit of ``"fit"`` from a closed eye. The fit works from the decisions, so wrong decisions hide the
    ISI it has to find, and a closed eye gives bad ones. Measured from cursor-only taps on an impulse response
    n^2 exp(-n / tau), 16 samples per UI, PAM4 at 26.5625 GBd, 5 FFE and 2 DFE taps: tau
    of 6 samples (0.375 UI) settles in 4 fits and 9 samples (0.56 UI) in 10, against 2 with known symbols, and 12 samples
    (0.75 UI) fails, at SER 0.5. With the DFE alone from zero taps the fit stalls at 15 % of the solved tap, where LMS reaches
    99.7 %. It stays the default, and no schedule moves a run from one rule to another: on such a link start from taps that
    open the eye, run ``"lms"``, or give ``error="known"``. Known symbols in a real receiver come from a training pattern: the clock
    recovery and the DFE take a training schedule (``train_ui``), this block does not, its ``error`` holding for the
    whole run.

    A fit must span the link's response. ``"fit"`` fits ``fit_np`` UIs of pulse, ``fit_dp`` of them before the
    decision's own symbol, and the solve that follows sees only what the fit holds: a tail beyond it is left in the error, and the
    FFE's far taps cannot cancel it. The defaults follow the equalizer's own span (:func:`~linkelf.core.signal.dsp.adapt.tap_loop_new`),
    enough for a response about that long; a link with a slow tail, such as an AC coupling's, needs ``fit_np`` and ``fit_dp`` beyond
    them. On the 100G PAM4 pluggable reference design (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`: AC coupling at 5 MHz, an FFE of three
    pre-cursor and ten post-cursor taps) with no DFE taps and no converters, the defaults' trained taps read 4.06 dB of margin where a
    fit of 16 UI before the cursor and 32 after (``fit_dp`` 19, ``fit_np`` 52) read 4.89 dB. With the design's 2-tap
    DFE, which takes the first post-cursors, and its 5-bit ADC, whose noise dominates, the two spans read alike: the span a fit needs depends on the receiver.

    With a Mueller-Mueller CDR and a Live FFE the engine anchors the tap before the cursor unless told otherwise,
    so the phase keeps a lock point and the other taps keep tracking. A bang-bang CDR and frozen
    adaptation take no anchor. The run says which tap, in ``values["loops"][name]["anchor_taps"]`` and the provenance,
    and warns of a run where the phase can still walk.

    The blocks it drives are any of the equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`): one of
    role ``"ffe"`` and one of role ``"dfe"``, the DSP blocks or mixed-signal ones. It sets the taps they are asked for and each block
    applies what its hardware realizes (:meth:`~linkelf.blocks.equalizer.TapEqualizer.realized_taps`). Fixed by solve solves on the
    blocks' own bases (``solve_on``); ``pulse_v`` is then the pulse at the sampler's input with the driven blocks taken out, which for
    an FFE after the sampler is the pulse at the sampler's input as before. A Tx FFE (role ``"tx_ffe"``) takes its taps from its
    design's solve, not from this block. Live adaptation of a block whose hardware is not ideal is not built.

    Not modelled: everything a hardware loop adds beyond the update interval and the latency (tap
    quantization, accumulator width, tap leakage). The loop's stability is the caller's: mu well below 2 /
    (the regressor's power times the number of taps). The interaction with a bang-bang CDR is measured, not
    prevented.
    """

    name: str
    timebase: TimeBase
    mode: str = "off"
    rule: str = "fit"
    lms_rule: str = "plain"
    mu_ffe: float = 0.0
    mu_dfe: float | None = None
    update_ui: int = 64
    latency_ui: int = 1
    ffe_limits: tuple | None = None
    dfe_limits: tuple | None = None
    solve_limits: str = "check"
    start_ui: int = 0
    freeze_ui: int | None = None
    anchor_taps: tuple | None = None
    anchor_ui: int = 0
    error: str = "decisions"
    known_delay_ui: int | None = None
    fit_ui: int | None = None
    fit_np: int | None = None
    fit_dp: int | None = None
    pulse_v: np.ndarray | None = field(default=None, repr=False)
    noise_var_v2: float | None = None
    ffe_taps: tuple | None = None
    dfe_taps: tuple | None = None
    observe: str | None = None
    ffe0: tuple = ()
    dfe0: tuple = ()
    levels_v: np.ndarray | None = field(default=None, repr=False)
    cursor: int = 0
    phase_samples: float = 0.0
    interp: str = "cubic"
    moving_phase: bool = False
    ffe_mask: np.ndarray | None = field(default=None, repr=False)
    dfe_mask: np.ndarray | None = field(default=None, repr=False)
    compliance: TapLimits | None = field(default=None, repr=False)
    noise_autocorr_v2: object = field(default=None, repr=False)
    solve_on: str = "hardware"
    ffe_basis: object = field(default=None, repr=False)
    dfe_basis: object = field(default=None, repr=False)
    KNOBS = (Knob("mode", "choice"), Knob("mu_ffe", "value"), Knob("mu_dfe", "value"),
             Knob("update_ui", "value", "UI"), Knob("latency_ui", "value", "UI"), Knob("solve_on", "choice"))
    sets = {"taps": "taps"}
    kind = "taps"

    def __post_init__(self):
        if self.mode not in ADAPT_MODES:
            raise ValueError(f"{self.name}: mode must be one of {ADAPT_MODES}")
        if self.error not in ADAPT_ERRORS:
            raise ValueError(f"{self.name}: error must be one of {ADAPT_ERRORS}")
        if self.solve_limits not in SOLVE_LIMITS:
            raise ValueError(f"{self.name}: solve_limits must be one of {SOLVE_LIMITS}")
        if self.rule not in TAP_RULES:
            raise ValueError(f"{self.name}: rule must be one of {TAP_RULES}")
        if self.mode == "live" and self.rule == "lms" and not (self.mu_ffe > 0 or (self.mu_dfe or 0) > 0):
            raise ValueError(f"{self.name}: Live LMS needs a step size")
        if self.mode == "live" and self.rule == "oracle" and (self.pulse_v is None or self.noise_var_v2 is None):
            raise ValueError(f"{self.name}: the oracle needs the pulse, pulse_v, and the noise, noise_var_v2")
        coloured = self.noise_autocorr_v2 is not None
        if self.mode == "fixed" and self.ffe_taps is None and self.dfe_taps is None and \
                (self.pulse_v is None or (self.noise_var_v2 is None and not coloured)):
            raise ValueError(f"{self.name}: Fixed takes given taps, or pulse_v and noise_var_v2 to solve them once")
        if coloured and not self.solves_fixed:
            raise ValueError(f"{self.name}: noise_autocorr_v2 is the noise of a Fixed solve")
        if coloured and self.noise_var_v2 is not None:
            raise ValueError(f"{self.name}: give noise_var_v2 or noise_autocorr_v2, not both")
        if isinstance(self.noise_autocorr_v2, str) and self.noise_autocorr_v2 != "carried":
            raise ValueError(f"{self.name}: noise_autocorr_v2 is an autocorrelation or 'carried', not {self.noise_autocorr_v2!r}")
        if self.solve_on not in SOLVE_ON:
            raise ValueError(f"{self.name}: solve_on must be one of {SOLVE_ON}, not {self.solve_on!r}")

    @property
    def solves_fixed(self) -> bool:
        """Fixed by a solve from the pulse, not from given taps."""
        return self.mode == "fixed" and self.ffe_taps is None and self.dfe_taps is None

    def bind(self, ffe, dfe, slicer, sampler) -> "EqualizerAdaptation":
        """This block with the first taps, the slicer's levels and the sampler's phase of the blocks around it.

        ``ffe`` and ``dfe`` are the blocks it drives, or None; ``slicer`` is what it observes; ``sampler`` may
        be None for a link fed with samples. For Fixed by solve with ``solve_on="hardware"``, also the blocks' bases
        (:meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`), None for the ideal one.
        """
        bound = dataclasses.replace(
            self, ffe0=() if ffe is None else tuple(np.asarray(ffe.taps, dtype=float).tolist()),
            dfe0=() if dfe is None else tuple(np.asarray(dfe.taps, dtype=float).tolist()), levels_v=slicer.levels_v,
            cursor=0 if ffe is None else int(ffe.cursor), phase_samples=0.0 if sampler is None else sampler.phase_samples,
            interp="cubic" if sampler is None else sampler.interp,
            moving_phase=self.rule == "oracle" and sampler is not None and (sampler.timing_input or sampler.has_jitter),
            ffe_mask=None if ffe is None else ffe.tap_mask, dfe_mask=None if dfe is None else dfe.tap_mask)
        if not (bound.solves_fixed and bound.solve_on == "hardware"):
            return bound
        pulse = bound.solve_pulse()
        basis = [None if b is None or not isinstance(b, TapEqualizer) else b.tap_basis(pulse) for b in (ffe, dfe)]
        return dataclasses.replace(bound, ffe_basis=basis[0], dfe_basis=basis[1])

    def solve_pulse(self) -> SolvePulse:
        """The pulse Fixed by solve works from, on a bound block (:class:`~linkelf.core.signal.dsp.basis.SolvePulse`): ``pulse_v``
        at the sampler's phase and interpolation, ``d_p`` UI before the cursor and ``n_p`` UI long."""
        m = self.timebase.samples_per_ui
        d_p = int(np.ceil(self.phase_samples / m)) + 1
        return SolvePulse(self.pulse_v, m, self.phase_samples, d_p + int(np.ceil(np.size(self.pulse_v) / m)) + 1, d_p, self.interp)

    def fixed_taps(self):
        """Fixed's taps, ``(ffe, dfe)``, on a bound block: given, or solved once at the sampler's fixed phase."""
        n_ffe, n_dfe = len(self.ffe0), len(self.dfe0)
        if (self.ffe_taps is not None and not n_ffe) or (self.dfe_taps is not None and not n_dfe):
            raise ValueError(f"{self.name}: taps are given for a block with no route from this loop")
        if self.solves_fixed:
            sp = self.solve_pulse()
            p = pulse_at_phase(sp.pulse_v, sp.samples_per_ui, sp.phase_samples, sp.n_p, sp.d_p, interp=sp.interp)
            noise = {"noise_var_v2": self.noise_var_v2} if self.noise_autocorr_v2 is None else {"noise_autocorr_v2": self.noise_autocorr_v2}
            hardware = self.solve_on == "hardware"
            s = solve_taps(p, sp.d_p, n_ffe, self.cursor, n_dfe, self.levels_v[-1], np.size(self.levels_v),
                           ffe_limits=self.ffe_limits if n_ffe else None,
                           dfe_limits=self.dfe_limits if n_dfe else None, ffe_mask=self.ffe_mask, dfe_mask=self.dfe_mask,
                           solve_limits=self.solve_limits, ffe_basis=self.ffe_basis if hardware else None,
                           dfe_basis=self.dfe_basis if hardware else None, **noise)
            return s.ffe, s.dfe
        if (n_ffe and self.ffe_taps is None) or (n_dfe and self.dfe_taps is None):
            raise ValueError(f"{self.name}: Fixed gives the taps of every block it drives, or solves them all")
        return (np.asarray(self.ffe_taps if n_ffe else (), dtype=float), np.asarray(self.dfe_taps if n_dfe else (), dtype=float))

    def limit_violations(self, ffe, dfe) -> tuple:
        """Fixed's taps against the block's limits and ``compliance``; nothing moves."""
        found = ()
        if self.ffe_limits is not None and np.size(ffe):
            found += tap_violations(ffe, *self.ffe_limits, block="ffe", mask=self.ffe_mask)
        if self.dfe_limits is not None and np.size(dfe):
            found += tap_violations(dfe, *self.dfe_limits, block="dfe", mask=self.dfe_mask)
        if self.compliance is not None:
            found += check_tap_limits(self.compliance, ffe, dfe, ffe_mask=self.ffe_mask, dfe_mask=self.dfe_mask)
        return found

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None = None):
        if self.mode != "live":
            return None
        return tap_loop_new(self.ffe0, self.dfe0, self.levels_v, rule=self.rule, lms_rule=self.lms_rule, mu_ffe=self.mu_ffe,
                            mu_dfe=self.mu_dfe, update_ui=self.update_ui, latency_ui=self.latency_ui,
                            ffe_limits=self.ffe_limits, dfe_limits=self.dfe_limits, start_ui=self.start_ui,
                            freeze_ui=self.freeze_ui, anchor_taps=self.anchor_taps or (), anchor_ui=self.anchor_ui,
                            cursor=self.cursor, use_known=self.error == "known",
                            known_delay_ui=self.known_delay_ui or 0, fit_ui=self.fit_ui, fit_np=self.fit_np,
                            fit_dp=self.fit_dp, pulse_v=self.pulse_v, samples_per_ui=timebase.samples_per_ui,
                            phase_samples=self.phase_samples, interp=self.interp, noise_var_v2=self.noise_var_v2,
                            use_timing=self.moving_phase, ffe_mask=self.ffe_mask, dfe_mask=self.dfe_mask,
                            solve_limits=self.solve_limits, compliance=self.compliance)

    def step(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed slicer input (a samples chunk)")
        given = {s.name: s for s in settings}
        if chunk.n and "symbols" not in given:
            raise ValueError(f"{self.name}: decisions come as SettingUpdate('symbols', ...)")
        sym = given["symbols"].value if "symbols" in given else np.zeros(0, np.int64)
        x, known, timing, fed = given.get("input"), given.get("known"), given.get("timing"), given.get("fed")
        r = tap_loop_chunk(state, chunk.values, sym, chunk.start, None if x is None else x.value,
                           None if x is None else x.apply_at_symbol, None if known is None else known.value,
                           None if known is None else known.apply_at_symbol, None if timing is None else timing.value,
                           None if timing is None else timing.apply_at_symbol, None if fed is None else fed.value)
        first, ffe, dfe, st = tap_loop_taps(r.state)
        return ProcessResult(out=Chunk(np.concatenate((ffe, dfe)), first, chunk.timebase, "samples", "taps"), state=st,
                             consumed=chunk.n, observables={"updates": r.updates})

    def probes(self, link) -> tuple[Probe, ...]:
        observe = self.observe or link.through[-1]
        through = list(link.through)
        driven = [r.target for r in link.routes if r.source == self.name]
        first = min(driven, key=through.index) if driven else observe
        sampler = next((n for n in through if isinstance(link.blocks[n], Sampler)), None)
        return (Probe(observe), Probe(observe, "symbols"), Probe(first, point="in"), Probe(observe, "fed"),
                *(() if sampler is None or self.rule != "oracle" else (Probe(sampler, "timing"),)))

    def wire(self, link, routes, options) -> Wired:
        loop, bound = _tap_loop(link, self.name, routes, options)
        return Wired(bound, {}, loop)

    def report(self, loop, rows, state) -> tuple[dict, list]:
        found = list(tap_loop_violations(state))
        entry = {"updates": rows, "ffe": None, "dfe": None, "n_ffe": loop["n_ffe"], "anchor_taps": list(self.anchor_taps),
                 "limit_violations": found, **{t["role"]: t["target"] for t in loop["targets"]}}
        return entry, ([limit_warning(self.name, found)] if found else [])

    def outcome(self, row, loop) -> dict:
        n_ffe, by_role = loop["n_ffe"], {t["role"]: t["target"] for t in loop["targets"]}
        return {**({f"{by_role['ffe']}.taps": np.array(row[2: 2 + n_ffe])} if "ffe" in by_role else {}),
                **({f"{by_role['dfe']}.taps": tuple(row[2 + n_ffe:].tolist())} if "dfe" in by_role else {})}


@dataclass
class CtleAdaptation(Adapter):
    """CTLE adaptation: a slow walk on the slicer error, off the through path.

    ``link.add_route(loop, ctle, "setting", latency_ui)`` says which :class:`~linkelf.blocks.analog.Ctle`.

    - ``mode="off"``: the CTLE keeps its own setting, or is bypassed; this block does nothing.
    - ``mode="fixed"``: ``index`` given and held, with no feedback. Runs in either engine mode. Which setting
      is best is the system loop's question, not this block's.
    - ``mode="live"``: only in closed-loop mode. One metric, the **slicer error**: the mean square of the slicer
      input minus the decided level, over the last ``measure_ui`` UI of each ``update_ui`` UI interval. Every
      interval the main stage's setting moves ``index_step``, and the direction turns when the metric got worse
      (:func:`~linkelf.core.signal.dsp.adapt.ctle_loop_new`). The CTLE needs ``setting_input=True`` and it starts from
      the setting it was built with. ``freeze_ui``: Live until that symbol index, then Fixed at the setting
      reached.

    Run it far slower than the FFE and DFE, which must settle after each step: the metric reads what they
    leave, so they must be Live, or the level at the slicer moves with the setting. The engine warns below a
    ratio of 8 of the update intervals.

    :meth:`step`: input a ``"samples"`` chunk (the slicer input) with ``SettingUpdate("symbols", decisions,
    apply_at_symbol=start)``; output a ``"samples"`` chunk: the settings of the UIs the loop has now decided, one
    index per UI, from the first not handed out before. Observable ``"updates"``: rows ``(ui, metric, index)``.

    The engine binds ``index0``, ``n_settings`` and ``levels_v`` (:meth:`bind`).

    Not modelled: anything that decides a step from more than this one metric, and a loop on the shelf's setting.
    """

    name: str
    timebase: TimeBase
    mode: str = "off"
    index: int | None = None
    update_ui: int = 65536
    latency_ui: int = 256
    measure_ui: int | None = None
    index_step: int = 1
    direction: int = 1
    start_ui: int = 0
    freeze_ui: int | None = None
    observe: str | None = None
    index0: int = 0
    n_settings: int = 1
    levels_v: np.ndarray | None = field(default=None, repr=False)
    KNOBS = (Knob("mode", "choice"), Knob("index", "index"), Knob("update_ui", "value", "UI"),
             Knob("latency_ui", "value", "UI"))
    sets = {"setting": "index"}
    kind = "setting"

    def __post_init__(self):
        if self.mode not in ADAPT_MODES:
            raise ValueError(f"{self.name}: mode must be one of {ADAPT_MODES}")
        if self.mode == "fixed" and self.index is None:
            raise ValueError(f"{self.name}: Fixed takes the setting, index")

    def bind(self, ctle, slicer) -> "CtleAdaptation":
        """This block with the first setting and the table of ``ctle`` and the levels of ``slicer``."""
        return dataclasses.replace(self, index0=ctle.index, n_settings=ctle.n_settings, levels_v=slicer.levels_v)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None = None):
        if self.mode != "live":
            return None
        return ctle_loop_new(self.index0, self.n_settings, self.levels_v, update_ui=self.update_ui, latency_ui=self.latency_ui,
                             measure_ui=self.measure_ui, step=self.index_step, direction=self.direction, start_ui=self.start_ui,
                             freeze_ui=self.freeze_ui)

    def step(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed slicer input (a samples chunk)")
        given = {s.name: s for s in settings}
        if chunk.n and "symbols" not in given:
            raise ValueError(f"{self.name}: decisions come as SettingUpdate('symbols', ...)")
        sym = given["symbols"].value if "symbols" in given else np.zeros(0, np.int64)
        r = ctle_loop_chunk(state, chunk.values, sym, chunk.start)
        first, which, st = ctle_loop_settings(r.state)
        return ProcessResult(out=Chunk(which, first, chunk.timebase, "samples", "index"), state=st, consumed=chunk.n,
                             observables={"updates": r.updates})

    def probes(self, link) -> tuple[Probe, ...]:
        observe = self.observe or link.through[-1]
        return Probe(observe), Probe(observe, "symbols")

    def wire(self, link, routes, options) -> Wired:
        r = routes[0]
        observe, bound, ctle = _ctle_loop(link, r)
        return Wired(bound, {r.target: ctle}, _one_loop(r, "setting", observe, 3))

    def report(self, loop, rows, state) -> tuple[dict, list]:
        return {"updates": rows, "ctle": loop["targets"][0]["target"]}, []

    def outcome(self, row, loop) -> dict:
        return {f"{loop['targets'][0]['target']}.index": int(row[2])}


@dataclass
class GainControl(Adapter):
    """Gain control of a :class:`~linkelf.blocks.gain.Vga`, off the through path.

    The mode says how the gain is decided, and ``link.add_route(control, vga, "gain", latency_ui)`` says
    which VGA:

    - ``mode="off"``: the VGA holds its own ``gain_db``, or is bypassed; the block does nothing.
    - ``mode="fixed"``: the gain is decided once and held, with no feedback: ``gain_db`` given, or
      ``rule`` (one of :data:`~linkelf.core.analysis.clipping.VGA_RULES`) solved once by
      :func:`~linkelf.core.analysis.clipping.vga_solve_gain` with the keyword arguments ``rule_inputs`` (``h_sym_v``,
      ``n_levels``, ``full_scale_v``, ``p_qc``, ...); the VGA's own range and step apply. Runs in either
      engine mode.
    - ``mode="live"``: an AGC loop (:mod:`linkelf.core.signal.dsp.agc`), only in closed-loop mode. A detector
      (``detector``, ``target``, ``threshold_v``) at the ADC input (``observe``, default: the block
      before the first ADC after the sampler, else the sampler) gives an error each ``update_ui`` UI,
      the loop (``kp``, ``ki``) updates the gain, and the VGA, which needs ``gain_input=True``, applies
      it ``latency_ui`` UI later. ``freeze_ui``: a mode schedule, Live until that symbol index and then
      Fixed at the gain reached. The engine takes the initial gain, the range and the step
      from the VGA, and for the "clip" detector ``threshold_v`` from the ADC's clip level when not given.

    :meth:`step`: input a ``"samples"`` chunk (the observed level); output a ``"samples"`` chunk in dB:
    the gains of the UIs the loop has now decided, from the first not handed out before. Observable
    ``"updates"``: rows ``(ui, level, error, requested_db, gain_db)``.

    No linear view: its linearized model is :func:`~linkelf.core.signal.dsp.agc.agc_settling` and
    :func:`~linkelf.core.signal.dsp.agc.agc_transfer`, a transfer on the level.
    """

    name: str
    timebase: TimeBase
    mode: str = "off"
    gain_db: float | None = None
    rule: str | None = None
    rule_inputs: dict = field(default_factory=dict)
    detector: str = "rms"
    target: float | None = None
    threshold_v: float | None = None
    kp: float | None = None
    ki: float = 0.0
    update_ui: int = 1024
    latency_ui: int = 1
    freeze_ui: int | None = None
    observe: str | None = None
    gain0_db: float = 0.0
    gain_min_db: float = -np.inf
    gain_max_db: float = np.inf
    gain_step_db: float = 0.0
    KNOBS = (Knob("mode", "choice"), Knob("gain_db", "value", "dB"), Knob("kp", "value"), Knob("ki", "value"),
             Knob("update_ui", "value", "UI"), Knob("latency_ui", "value", "UI"))
    sets = {"gain": "gain_db"}
    kind = "gain"

    def __post_init__(self):
        if self.mode not in GAIN_MODES:
            raise ValueError(f"{self.name}: mode must be one of {GAIN_MODES}")
        if self.mode == "fixed" and (self.gain_db is None) == (self.rule is None):
            raise ValueError(f"{self.name}: Fixed takes a given gain_db or a rule, one of them")
        if self.mode == "live":
            if self.detector not in AGC_DETECTORS:
                raise ValueError(f"{self.name}: detector must be one of {AGC_DETECTORS}")
            if self.target is None or self.kp is None:
                raise ValueError(f"{self.name}: Live needs a target and kp")

    def fixed_gain_db(self, vga: Vga) -> float:
        """The requested gain of Fixed: given, or solved once on the VGA's range and step."""
        if self.rule is None:
            return float(self.gain_db)
        return vga_solve_gain(rule=self.rule, min_db=vga.gain_min_db, max_db=vga.gain_max_db,
                              step_db=vga.gain_step_db, **self.rule_inputs).gain.gain_db

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None = None):
        if self.mode != "live":
            return None
        return agc_new(self.detector, target=self.target, kp=self.kp, ki=self.ki, update_ui=self.update_ui,
                       latency_ui=self.latency_ui, threshold_v=self.threshold_v, gain0_db=self.gain0_db,
                       min_db=self.gain_min_db, max_db=self.gain_max_db, step_db=self.gain_step_db,
                       freeze_ui=self.freeze_ui)

    def step(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed level (a samples chunk)")
        r = agc_chunk(state, chunk.values, chunk.start)
        first, gains, st = agc_gains(r.state)
        return ProcessResult(out=Chunk(gains, first, chunk.timebase, "samples", "dB"), state=st, consumed=chunk.n,
                             observables={"updates": r.updates})

    def probes(self, link) -> tuple[Probe, ...]:
        through = list(link.through)
        at = next((i for i, n in enumerate(through) if isinstance(link.blocks[n], Sampler)), None)
        post = [] if at is None else through[at + 1:]
        adc = next((n for n in post if isinstance(link.blocks[n], AdcQuantizer)), None)
        default = None if at is None else (through[through.index(adc) - 1] if adc is not None else through[at])
        return (Probe(self.observe or default),)

    def wire(self, link, routes, options) -> Wired:
        r = routes[0]
        observe, bound, vga = _gain_loop(link, r)
        return Wired(bound, {r.target: vga}, _one_loop(r, "gain", observe, 5))

    def report(self, loop, rows, state) -> tuple[dict, list]:
        return {"updates": rows, "vga": loop["targets"][0]["target"]}, []

    def outcome(self, row, loop) -> dict:
        return {f"{loop['targets'][0]['target']}.gain_db": float(row[4])}


@dataclass
class DpdAdaptation(Adapter):
    """The transmit DPDs' adaptation: a transmitter's memoryless DPD (1D LUT) and its DPD FFE (2D LUT), off the through path.

    ``link.add_route(adapt, tx, "dpd", latency_ui)`` and ``link.add_route(adapt, tx, "ffe", latency_ui)`` say what it drives: the
    :class:`~linkelf.blocks.tx_dsp.MemorylessDpd` and the :class:`~linkelf.blocks.tx_dsp.TxFfe` in form ``"2d_lut"`` of a
    :class:`~linkelf.blocks.transmitter.PamTransmitter` on the through path. It calls the DPD recipe (:mod:`linkelf.core.signal.dsp.dpd`),
    as :class:`EqualizerAdaptation` calls the FFE's solve and LMS.

    - ``mode="off"``: the tables stay as built. A bypassed DPD or FFE takes no other mode (refused).
    - ``mode="fixed"``: the tables given, ``dpd_table`` and ``ffe_table``, are put on the transmitter before a run, in either engine
      mode.
    - ``mode="live"``: between runs (:class:`~linkelf.system.adapt.AdaptBetweenRuns`): each run's record gives one update. A closed-loop
      run does not take it: the transmitter's tables do not change during a run.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    mode : {"off", "fixed", "live"}, default "off"
    rule : {"indirect", "output_error", "lms"}, default "indirect"
        ``"indirect"``, the memoryless DPD only: indirect learning (:func:`~linkelf.core.signal.dsp.dpd.indirect_learning`), the
        least-squares 1D LUT from the device's output back to the DPD's output, copied in front. ``"output_error"``, the DPD FFE
        only: each entry of the 2D LUT moves by ``mu`` times its pattern's mean error
        (:func:`~linkelf.core.signal.dsp.dpd.lut2d_output_error_step`). ``"lms"``: an LMS step of either table on the output error,
        summed over a record's samples, each ``mu`` over the record's length (:func:`~linkelf.core.signal.dsp.dpd.lut1d_lms_step`,
        :func:`~linkelf.core.signal.dsp.dpd.lut2d_lms_step`): a slow walk that tracks a drift.
    mu : float, default 1
        The step of ``"output_error"`` and ``"lms"``.
    observe : str, optional
        The block whose output is the device's, one sample per UI: by default the sampler.
    delay_ui : int, optional
        The observed sample's delay behind the drive that it follows most, in UI (negative when the sampler's phase already holds
        the link's latency). Default: found from the record (:func:`~linkelf.core.signal.dsp.dpd.record_delay`, within
        ``max_delay_ui`` either way).
    max_delay_ui : int, default 64
    gain, offset : float, optional
        The straight line the output is aimed at. Default: from each record; for the memoryless DPD a line of its input through the
        outputs at its extremes (:func:`~linkelf.core.signal.dsp.dpd.ends_line`), for the DPD FFE the least-squares line of the
        output on the main symbol's level.
    response_ui : (int, int), default (2, 6)
        The DPD FFE's output error reaches the decisions this many UI before and after the one each drive follows most, through the
        response estimated from each record (:func:`~linkelf.core.signal.dsp.dpd.drive_response`): a Gauss-Newton step with the
        Jacobian's diagonal, which reaches the least-squares table when bandwidth follows the table. ``(0, 0)``: each entry by its
        own decisions alone, exact for a memoryless device.
    dpd_table, ffe_table : Lut1d, Lut2d, optional
        Fixed: the tables given.
    update_ui, latency_ui : int
        As for every adapter; between runs a run is one update and the latency is 0.

    Notes
    -----
    :meth:`step` takes the observed samples with the transmitted symbols (``SettingUpdate("known", ...)``), runs the transmitter's
    DSP on the symbols again (:meth:`~linkelf.blocks.transmitter.PamTransmitter.transmit_dsp`, the tables it holds now), lines the
    drive up with the output, and fits. Observable ``"updates"``: rows ``(ui, mse, *dpd entries, *ffe entries)``, the mean square
    error to the line before the step. Its state holds the tables, so a step between runs goes on from the last.

    Not modelled: an adaptation that runs while the symbols flow, a training sequence of its own, the tables' word length.
    """

    name: str
    timebase: TimeBase
    mode: str = "off"
    rule: str = "indirect"
    mu: float = 1.0
    observe: str | None = None
    delay_ui: int | None = None
    max_delay_ui: int = 64
    gain: float | None = None
    offset: float | None = None
    response_ui: tuple = (2, 6)
    dpd_table: Lut1d | None = None
    ffe_table: Lut2d | None = None
    update_ui: int = 65536
    latency_ui: int = 1
    tx0: object = field(default=None, repr=False)
    drives: tuple = ()
    KNOBS = (Knob("mode", "choice"), Knob("rule", "choice"), Knob("mu", "value"), Knob("update_ui", "value", "UI"),
             Knob("latency_ui", "value", "UI"))
    sets = {"dpd": "dpd", "ffe": "ffe"}
    kind = "dpd"

    def __post_init__(self):
        if self.mode not in ADAPT_MODES:
            raise ValueError(f"{self.name}: mode must be one of {ADAPT_MODES}")
        if self.rule not in DPD_RULES:
            raise ValueError(f"{self.name}: rule must be one of {DPD_RULES}")
        if self.mode == "fixed" and self.dpd_table is None and self.ffe_table is None:
            raise ValueError(f"{self.name}: Fixed puts the tables given on the transmitter: dpd_table, ffe_table or both")
        if not self.mu > 0:
            raise ValueError(f"{self.name}: mu is above 0")
        if len(self.response_ui) != 2 or min(self.response_ui) < 0:
            raise ValueError(f"{self.name}: response_ui is (UI before, UI after), neither negative")

    def probes(self, link) -> tuple[Probe, ...]:
        return (Probe(self.observe or _sampler_of(link)),)

    def bind(self, tx: PamTransmitter, drives: tuple) -> "DpdAdaptation":
        """This adapter with the transmitter it drives and what of it (``"dpd"``, ``"ffe"``)."""
        return dataclasses.replace(self, tx0=tx, drives=tuple(drives))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator | None = None):
        tx = self.tx0
        if tx is None:
            return None
        return {"dpd": tx.dpd.table if "dpd" in self.drives else None, "ffe": tx.tx_ffe.table if "ffe" in self.drives else None}

    def _tx_now(self, state) -> PamTransmitter:
        """The bound transmitter with the tables of the state."""
        tx = self.tx0
        if state.get("dpd") is not None:
            tx = tx.with_settings(dpd=tx.dpd.with_settings(table=state["dpd"]))
        if state.get("ffe") is not None:
            tx = tx.with_settings(ffe=tx.ffe.with_settings(table=state["ffe"]))
        return tx

    def step(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes the observed output, one sample per UI (a samples chunk)")
        if self.tx0 is None:
            raise ValueError(f"{self.name}: not bound to a transmitter (wire it on a link)")
        known = next((s for s in settings if s.name == "known"), None)
        if known is None:
            raise ValueError(f"{self.name}: it reads the transmitted symbols, SettingUpdate('known', ...)")
        tx = self._tx_now(state)
        symbols = np.asarray(known.value, dtype=np.int64)
        dsp = tx.transmit_dsp(symbols)
        y_all = np.asarray(chunk.values, dtype=float)
        k_y = chunk.start - known.apply_at_symbol + np.arange(y_all.size)        # each sample's UI, counted from the first symbol
        delay = self.delay_ui
        if delay is None:
            delay = _record_delay(dsp.drive_v, y_all, k_y, self.max_delay_ui)
        k = k_y - int(delay)                                                 # the drive's UI each sample follows
        span = tx.tx_ffe.table.span if tx.tx_ffe.is_lut else tx.ffe_taps.size
        main = tx.tx_ffe.main
        ok = (k >= span) & (k < symbols.size) & (k - main >= 0)
        k, y = k[ok], y_all[ok]
        if not k.size:
            raise ValueError(f"{self.name}: no observed sample lines up with the drive")
        level = dsp.levels_v[k - main]
        rows_dpd, rows_ffe, mse = (), (), np.nan
        new = dict(state)
        if "dpd" in self.drives:
            d = new["dpd"]
            if self.rule == "indirect":
                fit = indirect_learning(dsp.ffe_v[k], dsp.dpd_v[k], y, d.lo, d.hi, d.values.size, gain=self.gain, offset=self.offset)
                mse = float(np.mean((y - fit.gain * dsp.ffe_v[k] - fit.offset) ** 2))
                new["dpd"] = fit.dpd
            elif self.rule == "lms":                                     # aimed as indirect learning is: a line of the DPD's input
                x = dsp.ffe_v[k]
                a, b = ends_line(x, y) if self.gain is None or self.offset is None else (self.gain, self.offset)
                a, b = (a if self.gain is None else float(self.gain)), (b if self.offset is None else float(self.offset))
                e = a * x + b - y
                mse = float(np.mean(e ** 2))
                slope = float(np.polyfit(dsp.drive_v[k], y, 1)[0])
                new["dpd"] = lut1d_lms_step(d, x, e, self.mu / k.size, gain=slope)
            else:
                raise ValueError(f"{self.name}: the memoryless DPD adapts by 'indirect' or 'lms', not {self.rule!r}")
            rows_dpd = tuple(new["dpd"].values)
        if "ffe" in self.drives:
            t = new["ffe"]
            window = np.stack([symbols[k - j] for j in range(t.span)], axis=1)
            idx = lut2d_window_index(window, t.n_levels, t.main)
            a, b, slope = _line(y, level, dsp.drive_v[k], self.gain, self.offset)
            e = a * level + b - y
            mse = float(np.mean(e ** 2))
            # what each drive reaches: the response from the drive to the decisions around the one it follows most
            pre, post = self.response_ui
            h = drive_response(dsp.drive_v[k], y, -pre, pre + 1 + post) if pre or post else None
            if self.rule == "output_error":
                values = lut2d_output_error_step(t.flat, idx, e, mu=self.mu, gain=slope, response=h, first_lag=-pre)
            elif self.rule == "lms":
                values = lut2d_lms_step(t.flat, idx, e, self.mu / k.size, gain=slope, response=h, first_lag=-pre)
            else:
                raise ValueError(f"{self.name}: the DPD FFE adapts by 'output_error' or 'lms', not {self.rule!r}")
            new["ffe"] = t.with_values(values)
            rows_ffe = tuple(values)
        row = np.array([[float(chunk.start + y_all.size), mse, *rows_dpd, *rows_ffe]])
        return ProcessResult(out=Chunk(np.zeros(0), chunk.start, chunk.timebase, "samples", "table"), state=new, consumed=chunk.n,
                             observables={"updates": row})

    def wire(self, link, routes, options) -> Wired:
        through = list(link.through)
        targets = {r.target for r in routes}
        if len(targets) != 1:
            raise LinkError(f"{self.name!r} drives one transmitter; its routes reach {sorted(targets)}")
        target = routes[0].target
        tx = link.blocks.get(target)
        if not isinstance(tx, PamTransmitter) or target not in through:
            raise LinkError(f"route target {target!r} is not a PamTransmitter on the through path")
        drives = []
        for r in routes:
            if r.setting not in DPD_SETTINGS:
                raise LinkError(f"{self.name!r} sends 'dpd' or 'ffe', not {r.setting!r}")
            drives.append(r.setting)
        _check_dpd_targets(self, tx, target, drives)
        observe = self.observe or _sampler_of(link)
        if observe not in through:
            raise LinkError(f"{self.name!r} observes {observe!r}, which is not on the through path")
        bound = self.bind(tx, drives)
        n = (tx.dpd.table.values.size if "dpd" in drives else 0) + (tx.tx_ffe.table.size if "ffe" in drives else 0)
        loop = {"source": self.name, "kind": "dpd", "observe": observe, "columns": 2 + n, "known": True,
                "targets": [{"target": target, "setting": d, "columns": None} for d in drives]}
        return Wired(bound, {}, loop)

    def report(self, loop, rows, state) -> tuple[dict, list]:
        return {"updates": rows, "tx": loop["targets"][0]["target"]}, []

    def outcome(self, row, loop) -> dict:
        tx, target = self.tx0, loop["targets"][0]["target"]
        out, at = {}, 2
        if "dpd" in self.drives:
            n = tx.dpd.table.values.size
            out[f"{target}.dpd"] = tx.dpd.with_settings(table=tx.dpd.table.with_values(np.asarray(row[at: at + n])))
            at += n
        if "ffe" in self.drives:
            n = tx.tx_ffe.table.size
            out[f"{target}.ffe"] = tx.ffe.with_settings(table=tx.tx_ffe.table.with_values(np.asarray(row[at: at + n])))
        return out


def _sampler_of(link) -> str:
    """The sampler on the through path, else its last block."""
    return next((n for n in link.through if isinstance(link.blocks[n], Sampler)), link.through[-1])


def _record_delay(drive, y, k_y, max_delay) -> int:
    """The delay, in UI, of the observed samples (at UIs ``k_y``) behind the drive that they follow most; negative when a sampler's
    phase already holds the latency, so that a sample leads the drive it follows."""
    first = int(k_y[0]) if k_y.size else 0
    ref = np.asarray(drive, dtype=float)[max(first, 0):]
    obs = np.asarray(y, dtype=float)[max(-first, 0):]
    if not (ref.size and obs.size):
        return 0
    return record_delay(ref, obs, max_delay, min_lag=-max_delay)     # ref and obs both start at UI max(first, 0): the lag is the delay


def _line(y, level, drive, gain, offset) -> tuple[float, float, float]:
    """The line the output is aimed at, ``a level + b`` (given, or the least-squares line of y on the levels), and the output's
    change per unit of drive (the least-squares slope of y on the drive)."""
    a, b = np.polyfit(level, y, 1) if gain is None or offset is None else (gain, offset)
    a = float(a) if gain is None else float(gain)
    b = float(b) if offset is None else float(offset)
    slope = float(np.polyfit(drive, y, 1)[0])
    if slope == 0:
        raise ValueError("the output does not follow the drive")
    return a, b, slope


def _check_dpd_targets(adapter, tx, target, drives, *, fixed=False) -> None:
    """A DPD adapter that is not Off drives a table that acts: refuse a bypassed or missing one (a bypassed block's adapter is Off)."""
    for d in drives:
        if d == "dpd":
            if tx.dpd is None:
                raise LinkError(f"{adapter.name!r} drives the memoryless DPD of {target!r}, which has none")
            if tx.dpd.bypass:
                raise LinkError(f"{adapter.name!r} is {adapter.mode} but the memoryless DPD of {target!r} is bypassed: its adapter must be Off")
        else:
            f = tx.ffe
            if f is None or f.form != "2d_lut":
                raise LinkError(f"{adapter.name!r} drives the DPD FFE of {target!r}, whose Tx FFE is not a 2D LUT (form '2d_lut')")
            if f.bypass:
                raise LinkError(f"{adapter.name!r} is {adapter.mode} but the Tx FFE of {target!r} is bypassed: its adapter must be Off")
        if adapter.rule == "indirect" and d == "ffe" and not fixed:
            raise LinkError(f"{adapter.name!r}: indirect learning fits the memoryless DPD; the DPD FFE takes 'output_error' or 'lms'")
        if adapter.rule == "output_error" and d == "dpd" and not fixed:
            raise LinkError(f"{adapter.name!r}: the output error averaged per pattern fits the DPD FFE; the memoryless DPD takes "
                            "'indirect' or 'lms'")


def _tap_blocks(link, source: str, routes: list, options: EngineOptions) -> dict:
    """What an adaptation loop drives and reads: ``ffe``, ``dfe`` (names or None), ``slicer``, ``sampler``,
    and the block bound to them, with the run's tap limits on those blocks."""
    el = link.adapters[source]
    through = list(link.through)
    ffe = dfe = None
    for r in routes:
        target = link.blocks.get(r.target)
        if r.target not in through:
            raise LinkError(f"route target {r.target!r} is not on the through path")
        role = target.equalizer_role if isinstance(target, TapEqualizer) else None      # the equalizer contract
        if role == "ffe" and ffe is None:
            ffe = r.target
        elif role == "dfe" and dfe is None:
            dfe = r.target
        elif role == "tx_ffe":
            raise LinkError(f"{source!r} drives a receiver's FFE and DFE; {r.target!r} is a Tx FFE, whose taps come from its design's "
                            "solve (zf_ffe or solve_taps on its basis)")
        else:
            raise LinkError(f"{source!r} drives one SymbolFFE and one DecisionFeedback; {r.target!r} is another block")
    observe = el.observe or through[-1]
    # taps given or kept read nothing but the levels; a Live loop and a solve need a slicer (a sequence detector has its own target)
    given = el.mode == "off" or (el.mode == "fixed" and not el.solves_fixed)
    readable = (DecisionFeedback, MlseDetector) if given else DecisionFeedback
    if observe not in through or not (isinstance(link.blocks[observe], readable) or getattr(link.blocks[observe], "equalizer_role", None) == "dfe"):
        raise LinkError(f"{source!r} observes {observe!r}, which is not a DecisionFeedback on the through path")
    if dfe is not None and dfe != observe:
        raise LinkError(f"{source!r} drives the DFE {dfe!r} but observes the slicer {observe!r}")
    if ffe is not None and through.index(ffe) > through.index(observe):
        raise LinkError(f"the FFE {ffe!r} comes after the slicer {observe!r}")
    sampler = next((n for n in through if isinstance(link.blocks[n], Sampler)), None)
    f, d = None if ffe is None else link.blocks[ffe], None if dfe is None else link.blocks[dfe]
    bound = el.bind(f, d, link.blocks[observe], None if sampler is None else link.blocks[sampler])
    limits = tap_limits(options.tap_rules, 0 if f is None else np.size(f.taps), 0 if f is None else int(f.cursor),
                        0 if d is None else np.size(d.taps), ffe_banks=() if f is None else f.floating_banks,
                        dfe_banks=() if d is None else d.floating_banks)
    return {"ffe": ffe, "dfe": dfe, "slicer": observe, "bound": dataclasses.replace(bound, compliance=limits)}


def _check_solve(link, source: str, b: dict, from_pulse: bool) -> None:
    """A solve sees one FFE and one DFE: refuse a link where taps it does not set would stand in its way.

    ``from_pulse``: it works from the pulse at the sampler (oracle, Fixed by solve), not from the input of the first
    block it drives (a fit)."""
    through = list(link.through)
    ffe, dfe, slicer = b["ffe"], b["dfe"], b["slicer"]
    if ffe is not None and dfe is None and np.size(link.blocks[slicer].taps):
        raise LinkError(f"{source!r} solves the FFE with the DFE: route it to {slicer!r} as well")
    others = [n for n in through[: through.index(slicer)] if isinstance(link.blocks[n], SymbolFFE) and n != ffe]
    after = [n for n in others if ffe is not None and through.index(n) > through.index(ffe)]
    if after or (from_pulse and others):
        raise LinkError(f"{source!r} solves on the pulse, which does not cross the FFE {(after or others)[0]!r}: "
                        "drive it from this loop, or take rule 'lms'")


def _carried_noise(link, b: dict) -> np.ndarray:
    """The noise a solve takes as ``"carried"``: at the sampler, over the FFE's length of UI lags. For an FFE in the continuous-time
    path before the sampler (one that takes a waveform) the noise at its input: at the sampler with that FFE taken
    out (bypassed), over as many lags as its basis's noise paths reach, since the basis takes the noise through each of its taps'
    paths (a block between it and the sampler is then read as if before it)."""
    bound = b["bound"]
    n = max(1, len(bound.ffe0))
    ffe = None if b["ffe"] is None else link.blocks[b["ffe"]]
    if ffe is None or "waveform" not in ffe.input_kinds:
        return noise_autocorrelation(link, n_lags=n)
    if bound.ffe_basis is not None:
        n = max(n, int(np.shape(bound.ffe_basis.noise_paths)[1]))
    return noise_autocorrelation(link.replace(b["ffe"], dataclasses.replace(ffe, bypass=True)), n_lags=n)


def limit_warning(name: str, rows) -> str:
    """The provenance's line on what a loop's check found."""
    each = [f"{r['block']} tap {r['tap']} at {r['worst']:.4g}, limits {r['lo']:.4g} to {r['hi']:.4g}" for r in rows]
    return (f"{name}: {len(rows)} taps outside their limits, left as solved: " + "; ".join(each[:4])
            + (f"; and {len(each) - 4} more" if len(each) > 4 else ""))


def settle_adaptation(link, options: EngineOptions) -> tuple:
    """The link with every adaptation loop that is not Live settled: no feedback, so no route is left.

    Returns the link and what was settled ({loop name: {"mode", "ffe", "dfe", "ffe_taps", "dfe_taps",
    "limit_violations"}}, for a CTLE loop {"mode", "ctle", "index"})."""
    blocks, routes, settled = dict(link.blocks), list(link.routes), {}
    for name, el in link.adapters.items():
        if not isinstance(el, (EqualizerAdaptation, CtleAdaptation, DpdAdaptation)):
            continue
        mine = [r for r in link.routes if r.source == name]
        if el.mode == "off" and not mine:
            continue
        want = "taps" if isinstance(el, EqualizerAdaptation) else "setting" if isinstance(el, CtleAdaptation) else "dpd"
        if not mine:
            raise LinkError(f"adaptation {name!r} has no route: link.add_route({name!r}, block, {want!r}, latency_ui)")
        for r in mine:
            if r.setting != want and not (want == "dpd" and r.setting in DPD_SETTINGS):
                raise LinkError(f"adaptation {name!r} sends {want!r}, not {r.setting!r}")
        if el.mode == "live":
            continue
        for r in mine:
            routes.remove(r)
        if want == "dpd":
            settled[name] = _settle_dpd(blocks, el, mine)
            continue
        if want == "setting":
            ctle = blocks[mine[0].target]
            if len(mine) > 1 or not isinstance(ctle, Ctle):
                raise LinkError(f"{name!r} drives one Ctle")
            if el.mode == "fixed" and ctle.bypass:
                raise LinkError(f"{name!r} is Fixed but its CTLE {mine[0].target!r} is bypassed")
            blocks[mine[0].target] = dataclasses.replace(ctle, setting_input=False,
                                                           index=el.index if el.mode == "fixed" else ctle.index)
            settled[name] = {"mode": el.mode, "ctle": mine[0].target, "index": blocks[mine[0].target].index}
            continue
        b = _tap_blocks(link, name, mine, options)
        if b["bound"].solves_fixed:
            _check_solve(link, name, b, True)
        if isinstance(b["bound"].noise_autocorr_v2, str):
            b["bound"] = dataclasses.replace(b["bound"], noise_autocorr_v2=_carried_noise(link, b))
        ffe, dfe = b["bound"].fixed_taps() if el.mode == "fixed" else (b["bound"].ffe0, b["bound"].dfe0)
        found = b["bound"].limit_violations(ffe, dfe) if el.mode == "fixed" else ()
        if b["ffe"] is not None:
            blocks[b["ffe"]] = dataclasses.replace(blocks[b["ffe"]], taps=ffe, taps_input=False)
        if b["dfe"] is not None:
            blocks[b["dfe"]] = dataclasses.replace(blocks[b["dfe"]], taps=tuple(dfe), taps_input=False)
        settled[name] = {"mode": el.mode, "ffe": b["ffe"], "dfe": b["dfe"], "ffe_taps": np.asarray(ffe, dtype=float),
                         "dfe_taps": np.asarray(dfe, dtype=float),
                         "limit_violations": [{"block": v.block, "tap": v.tap, "updates": 1, "worst": v.value, "lo": v.lo,
                                               "hi": v.hi} for v in found]}
    if not settled:
        return link, {}
    return dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=routes), settled


def _settle_dpd(blocks: dict, el: DpdAdaptation, mine: list) -> dict:
    """An Off or Fixed DPD adapter before a run: Fixed puts its tables on the transmitter."""
    targets = {r.target for r in mine}
    if len(targets) != 1 or not isinstance(blocks.get(next(iter(targets))), PamTransmitter):
        raise LinkError(f"{el.name!r} drives one PamTransmitter; its routes reach {sorted(targets)}")
    target = next(iter(targets))
    drives = [r.setting for r in mine]
    if el.mode == "off":
        return {"mode": "off", "tx": target}
    tx = blocks[target]
    _check_dpd_targets(el, tx, target, drives, fixed=True)
    if "dpd" in drives:
        if el.dpd_table is None:
            raise LinkError(f"{el.name!r} is Fixed and drives the memoryless DPD of {target!r}, but gives no dpd_table")
        tx = tx.with_settings(dpd=tx.dpd.with_settings(table=el.dpd_table))
    if "ffe" in drives:
        if el.ffe_table is None:
            raise LinkError(f"{el.name!r} is Fixed and drives the DPD FFE of {target!r}, but gives no ffe_table")
        tx = tx.with_settings(ffe=tx.ffe.with_settings(table=el.ffe_table))
    blocks[target] = tx
    return {"mode": "fixed", "tx": target, "set": drives}


def _mm_cdr(link) -> bool:
    """Whether a CDR whose detector reads the slicer's input (a Mueller-Muller one) times the link, through the contract."""
    from linkelf.blocks.clock import ClockRecovery

    return any(r.setting == "timing" and isinstance(link.blocks.get(r.source), ClockRecovery)
               and link.blocks[r.source].phase_detector.reads_slicer_input for r in link.routes)


def _ffe_moves(el: EqualizerAdaptation) -> bool:
    """Whether a loop keeps moving the FFE: Live, never frozen, and an LMS with a step."""
    return el.mode == "live" and el.freeze_ui is None and (el.rule != "lms" or el.mu_ffe > 0)


def _tap_before_cursor(bound: EqualizerAdaptation) -> int | None:
    """The FFE's tap before its cursor, or None when it has none: a cursor at tap 0, or a gap there."""
    at = bound.cursor - 1
    return at if at >= 0 and (bound.ffe_mask is None or bound.ffe_mask[at]) else None


def _held_tap(bound: EqualizerAdaptation, tap: int) -> bool:
    """Whether a tap is anchored, or pinned by its limits."""
    if tap in (bound.anchor_taps or ()):
        return True
    if bound.ffe_limits is None:
        return False
    lo, hi = (np.broadcast_to(np.asarray(v, dtype=float), (len(bound.ffe0),)) for v in bound.ffe_limits)
    return bool(lo[tap] == hi[tap])


def _with_anchor(link, bound: EqualizerAdaptation, drives_ffe: bool, options: EngineOptions) -> EqualizerAdaptation:
    """A Live FFE under a Mueller-Mueller CDR anchors a tap, by default the one before the cursor, unless the
    block says what to anchor. Bang-bang CDRs, frozen loops and a block given ``anchor_taps`` stay as they are. Which tap
    is the profile's fixed index, and an index that names no tap of this FFE is refused."""
    offset = options.ffe_anchor
    if offset is None or not (drives_ffe and _mm_cdr(link) and _ffe_moves(bound)):
        return dataclasses.replace(bound, anchor_taps=())
    tap = bound.cursor + offset
    if not (0 <= tap < len(bound.ffe0) and (bound.ffe_mask is None or bound.ffe_mask[tap])):
        if options.ffe_anchor_given:
            raise LinkError(f"the profile anchors the FFE tap {offset} from the cursor, tap {tap}, which {bound.name!r} does not "
                            "have: it is past the line, or in a gap")
        return dataclasses.replace(bound, anchor_taps=())                  # nothing before the cursor to float
    return dataclasses.replace(bound, anchor_taps=() if _held_tap(bound, tap) else (tap,))


def _tap_loop(link, source: str, routes: list, options: EngineOptions) -> tuple[dict, EqualizerAdaptation]:
    """Check a Live adaptation's wiring. Returns how it runs (an entry of ``loops``) and the bound block."""
    el = link.adapters[source]
    b = _tap_blocks(link, source, routes, options)
    ffe, dfe, slicer = b["ffe"], b["dfe"], b["slicer"]
    for r in routes:
        if not link.blocks[r.target].taps_input:
            raise LinkError(f"{r.target!r} needs taps_input=True to take a Live adaptation's taps")
        if int(r.latency_ui) != el.latency_ui:
            raise LinkError(f"route latency {r.latency_ui} UI differs from the adaptation's latency_ui {el.latency_ui}")
    if el.rule != "lms":
        _check_solve(link, source, b, el.rule == "oracle")
    through = list(link.through)
    stop = through.index(slicer)
    # the known symbols' delay, from the wiring: the Rx FFEs before the slicer, a bypassed one delaying nothing
    delay = sum(int(link.blocks[n].cursor) for n in through[:stop] if isinstance(link.blocks[n], SymbolFFE) and not link.blocks[n].bypass)
    bound = dataclasses.replace(b["bound"], known_delay_ui=delay if el.known_delay_ui is None else el.known_delay_ui)
    n_ffe, n_dfe = len(bound.ffe0), len(bound.dfe0)
    by_default = el.anchor_taps is None
    if by_default:
        bound = _with_anchor(link, bound, ffe is not None, options)
    targets = []
    if ffe is not None:
        targets.append({"target": ffe, "setting": "taps", "columns": slice(0, n_ffe), "role": "ffe"})
    if dfe is not None:
        targets.append({"target": dfe, "setting": "taps", "columns": slice(n_ffe, n_ffe + n_dfe), "role": "dfe"})
    return ({"source": source, "kind": "taps", "targets": targets, "observe": slicer, "columns": 2 + n_ffe + n_dfe,
             "input": ffe or dfe, "known": el.error == "known", "timing": bound.moving_phase, "n_ffe": n_ffe,
             "default_anchor": by_default and bool(bound.anchor_taps)}, bound)


def _ui0_sample(link, target: str, latency_ui: int, source: str, what: str) -> int:
    """The waveform sample of UI 0 for a loop's target before the sampler: the sampling instant.

    An update of UI n U needs the waveform through the sample of UI n U - 1 plus the sampler's reach, and what it
    decides must act after that sample, or the sampler would wait for a setting that waits for it. The sampler emits
    UI k once the waveform reaches k M + phase + reach + its interpolator's last point + 1 (``sampler_chunk``)."""
    through = list(link.through)
    el = link.blocks[target]
    at = through.index(target)
    s_at = next((i for i, n in enumerate(through) if i > at and isinstance(link.blocks[n], Sampler)), None)
    if s_at is None:
        raise LinkError(f"no sampler follows the {what} {target!r} on the through path")
    smp = link.blocks[through[s_at]]
    m = el.timebase.samples_per_ui
    s0 = int(np.floor(smp.phase_samples)) if el.ui0_sample is None else int(el.ui0_sample)
    reach = (smp.max_offset_ui if (smp.has_jitter or smp.timing_input) else 0.0) * m + _SUPPORT[smp.interp][1] + 1
    if not reach + smp.phase_samples - s0 <= (latency_ui + 1) * m:
        raise LinkError(f"{source!r}: latency_ui {latency_ui} is below the sampler's reach of {reach / m:.3g} UI; the "
                        f"setting would apply before the sample it was decided from")
    return s0


def _ctle_loop(link, r) -> tuple[str, CtleAdaptation, Ctle]:
    """Check a Live CTLE loop's wiring (route ``r``). Returns the slicer it observes and the loop and CTLE bound."""
    through = list(link.through)
    loop, ctle = link.adapters[r.source], link.blocks[r.target]
    if not isinstance(ctle, Ctle) or r.target not in through:
        raise LinkError(f"route target {r.target!r} is not a Ctle on the through path")
    if not ctle.setting_input:
        raise LinkError(f"CTLE {r.target!r} needs setting_input=True to take a Live loop's setting")
    if ctle.bypass:
        raise LinkError(f"CTLE {r.target!r} is bypassed; a Live loop has nothing to drive")
    if int(r.latency_ui) != loop.latency_ui:
        raise LinkError(f"route latency {r.latency_ui} UI differs from the loop's latency_ui {loop.latency_ui}")
    observe = loop.observe or through[-1]
    if observe not in through[through.index(r.target) + 1:] or not isinstance(link.blocks[observe], DecisionFeedback):
        raise LinkError(f"{r.source!r} observes {observe!r}, which is not a DecisionFeedback after the CTLE")
    s0 = _ui0_sample(link, r.target, loop.latency_ui, r.source, "CTLE")
    return observe, loop.bind(ctle, link.blocks[observe]), dataclasses.replace(ctle, ui0_sample=s0)


def _gain_loop(link, r) -> tuple[str, GainControl, Vga]:
    """Check a Live gain control's wiring (route ``r``). Returns the block it observes and the control
    and VGA bound to each other: the initial gain, the VGA's range and step, the ADC's clip level for a
    clip detector, and the waveform sample of UI 0, the sampling instant."""
    through = list(link.through)
    gc, vga = link.adapters[r.source], link.blocks[r.target]
    if r.target not in through:
        raise LinkError(f"route target {r.target!r} is not on the through path")
    if not vga.gain_input:
        raise LinkError(f"VGA {r.target!r} needs gain_input=True to take a Live gain control's gain")
    if vga.bypass:
        raise LinkError(f"VGA {r.target!r} is bypassed; a Live gain control has nothing to drive")
    if int(r.latency_ui) != gc.latency_ui:
        raise LinkError(f"route latency {r.latency_ui} UI differs from the gain control's latency_ui {gc.latency_ui}")
    s0 = _ui0_sample(link, r.target, gc.latency_ui, r.source, "VGA")
    s_at = next(i for i, n in enumerate(through) if i > through.index(r.target) and isinstance(link.blocks[n], Sampler))
    post = through[s_at + 1:]
    adc = next((n for n in post if isinstance(link.blocks[n], AdcQuantizer)), None)
    observe = gc.observe or (through[through.index(adc) - 1] if adc is not None else through[s_at])
    if observe not in through[s_at:]:
        raise LinkError(f"the gain control observes {observe!r}, which does not come from the sampler on the through "
                        "path")
    threshold = gc.threshold_v
    if threshold is None and gc.detector == "clip":
        if adc is None or link.blocks[adc].adc is None:
            raise LinkError("a clip detector needs threshold_v, or an ADC with a full scale after the sampler")
        threshold = link.blocks[adc].adc.clip_v
    bound = dataclasses.replace(gc, gain0_db=vga.setting.gain_db, gain_min_db=vga.gain_min_db,
                                gain_max_db=vga.gain_max_db, gain_step_db=vga.gain_step_db, threshold_v=threshold)
    return observe, bound, dataclasses.replace(vga, ui0_sample=s0)


def _loop_warnings(link, loops: list) -> tuple[list, list]:
    """What a closed-loop run says of how its loops sit together: (warnings, notes for the provenance)."""
    warnings, notes = [], []
    slow = [link.loop(lp["source"]).update_ui for lp in loops if lp["kind"] == "setting"]
    fast = [link.loop(lp["source"]).update_ui for lp in loops if lp["kind"] == "taps"]
    if slow and (not fast or min(slow) < 8 * max(fast)):
        warnings.append("a CTLE loop reads what the FFE and DFE leave: run them Live, and give it at least 8 "
                        "times their update interval")
    warnings += [f"{lp['source']}: the oracle's pulse does not follow the Live {lp2['source']!r}"
                 for lp in loops if lp["kind"] == "taps" and link.loop(lp["source"]).rule == "oracle"
                 for lp2 in loops if lp2["kind"] in ("gain", "setting")]
    if _mm_cdr(link):
        for lp in loops:
            el = link.loop(lp["source"])
            if lp["kind"] != "taps" or not lp["n_ffe"] or not _ffe_moves(el):
                continue
            tap = _tap_before_cursor(el)
            if lp["default_anchor"]:
                notes.append(f"{lp['source']}: FFE taps {list(el.anchor_taps)} anchored at their value at UI {el.anchor_ui}, "
                             "the default with a Mueller-Mueller CDR")
            if tap is not None and not _held_tap(el, tap):
                warnings.append(f"{lp['source']}: the FFE's tap before the cursor floats, so a Mueller-Mueller CDR has no "
                                f"lock point and walks earlier: anchor tap {tap}, or give freeze_ui")
    return warnings, notes


#: the adaptation algorithms by name (:data:`~linkelf.engines.base.SOLVERS`, role ``"adaptation"``)
for _name, _entry in (("fit", partial(EqualizerAdaptation, mode="live", rule="fit")), ("lms", partial(EqualizerAdaptation, mode="live", rule="lms")),
                      ("oracle", partial(EqualizerAdaptation, mode="live", rule="oracle")), ("ctle_walk", partial(CtleAdaptation, mode="live")),
                      ("agc", partial(GainControl, mode="live")), ("dpd_indirect", partial(DpdAdaptation, mode="live", rule="indirect")),
                      ("dpd_output_error", partial(DpdAdaptation, mode="live", rule="output_error"))):
    SOLVERS.register("adaptation", _name, _entry)
