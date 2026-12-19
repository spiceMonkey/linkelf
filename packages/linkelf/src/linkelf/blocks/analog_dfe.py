"""The analog decision feedback equalizer at its system level.

:class:`AnalogDfe` is a :class:`~linkelf.blocks.receiver.DecisionFeedback` whose feedback is a summer's: its taps are set by a tap DAC,
launched by latches a delay after the clock edge, and settle at the summing node with its own response, which leaves part of each
tap on later post-cursors; the summer adds its own noise and has a linear range; its first tap may be loop-unrolled. Each is a
behavioural parameter (of the analog circuits only the TIA's and the CTLE's are modelled), and at its defaults it is
the DSP DFE to the bit. The physics is :mod:`linkelf.core.signal.ams.analog_dfe`'s.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Knob, ProcessResult
from linkelf.blocks.receiver import DecisionFeedback, Sampler, _named
from linkelf.blocks.stages import Source
from linkelf.core.noise.streams import iid_noise_new, noise_read, slicer_offset_draw, white_noise_new
from linkelf.core.signal.ams.analog_dfe import (FeedbackTiming, feedback_jitter_var, feedback_shares, feedback_taps_per_ui,
                                                summer_decide)
from linkelf.core.signal.ams.sampler import slicer_offsets
from linkelf.core.signal.ams.tap_dac import TAP_DAC_CODINGS, tap_dac, tap_dac_realize
from linkelf.core.signal.dsp.basis import DfeBasis, is_ideal_dfe
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase

__all__ = ["AnalogDfe"]

#: what an unrolled first tap's edge samplers see of tap 1: its ISI, or nothing (an edge comparator per level)
_UNROLLED_EDGES = ("physical", "speculative")


@dataclass
class AnalogDfe(DecisionFeedback):
    """A DFE whose feedback is an analog summer's, at its system level.

    It is a :class:`~linkelf.blocks.receiver.DecisionFeedback` (and not a block beside it) because it is one: the same slicer and
    levels, the same comparators with their offsets and minimum overdrive, the same data-aided feedback and training
    schedule, taken by every engine, adapter and builder that reads a DFE; what differs is what its hardware does with its taps, which
    it says through the equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`). At its defaults it is that block, to the
    bit, at the ``"ideal"`` level; any parameter below puts it at the ``"system"`` level.

    Parameters
    ----------
    name, levels_v, timebase, taps, ...
        As :class:`~linkelf.blocks.receiver.DecisionFeedback`'s; ``taps`` are asked of the tap DAC.
    feedback_delay_ui : float, default 0
        From the clock edge that latches a decision to its feedback's arrival at the summer (the latch's clock-to-Q and the tap
        DAC's delay), UI. A direct first tap needs it below 1 (UCB/EECS-2016-178, Eq. 3.1, p. 52).
    summer_tau_ui : float, default 0
        The summing node's time constant, UI; 0: it follows the feedback at once.
    summer_poles : {1, 2}, default 1
        One pole, or two coincident poles of ``summer_tau_ui`` each (a cascode summer's; Thakkar, UCB/EECS-2014-189, p. 36).
    summer_window_ui : float, default 0
        A current-integrating summer's window, ending at the sampling instant, up to 1 UI (Thakkar, pp. 51-60, 93); 0: not
        integrating. Not with ``summer_tau_ui``.
    unrolled : bool, default False
        A loop-unrolled (speculative) first tap: a comparator set for each level the previous decision may take, at the thresholds
        shifted by the tap times that level, the previous decision choosing one; tap 1 is then exact. With the offsets each set
        has its own: ``slicer_offsets_v`` holds a row per set in each group, group-major (rows = groups x levels), and
        ``slicer_offset_rms_v`` draws them so.
    unrolled_edges : {"physical", "speculative"}, default "physical"
        With ``unrolled``, what the clock recovery's edge samplers on the summer see of tap 1. ``"physical"``: the
        summer carries no tap-1 current, so they see tap 1's ISI, the later taps' feedback taken off as at the data samplers;
        ``"speculative"``: an edge comparator for each level the previous decision may take, the previous decision choosing one, so
        tap 1 is taken off exactly at the edge too. Only with ``unrolled``.
    mux_delay_ui : float, optional
        With ``unrolled``: the multiplexer's delay; tap 2 launches ``feedback_delay_ui + mux_delay_ui`` after its decision's edge and
        must land within 2 UI (UCB/EECS-2016-178, Eq. 3.3, p. 54). None: tap 2 retimed by the next edge, as the direct form's.
    tap_bits, tap_full_scale : int or tuple, float or tuple, optional
        The tap DAC (:func:`~linkelf.core.signal.ams.tap_dac.tap_dac`), one for every tap or one per tap, in the taps' unit (a share of
        the slicer's outer level): the taps applied are the codes, each rounded to the nearest and clipped at its range
        (:meth:`realized_taps`). None: the taps as asked.
    tap_coding : {"sign-magnitude", "twos-complement", "unsigned"}, default "sign-magnitude"
    summer_noise_rms_v : float, default 0
        The summer's own noise at the slicer, V RMS, one draw per UI at the data sample and another at the edge sample.
    summer_range_v : float, optional
        The summer's linear range: its output (the slicer's input, data and edges) clipped to +-this. Not linear, so a time-domain
        parameter: the walk refuses it.

    Notes
    -----
    **Its feedback.** The shares of each tap at the post-cursors, :attr:`shares`, are the feedback's own pulse response read at the
    slicer's instants (:func:`~linkelf.core.signal.ams.analog_dfe.feedback_shares`); :attr:`edge_shares` at the edge samples, half a
    UI before. The first tap's settled share is ``shares[0, 0]`` and its residue the rest of its column: one pole leaves ``exp(-(1 -
    feedback_delay_ui) / summer_tau_ui)``. :meth:`tap_basis` hands the shares to a solve (the fixed solve of
    :class:`~linkelf.engines.adapters.EqualizerAdaptation` solves on the hardware's response by default), so the taps it finds make up
    the settling; :meth:`realized_taps` are the tap DAC's codes. The time domain subtracts ``shares @ realized_taps()`` times the
    levels fed back; the walk cancels the same at the post-cursors.

    **The clock's jitter**. The feedback launches and is read at the sampler's own jittered edges: the time domain
    takes the offsets the sampler took (``SettingUpdate("timing", offsets, first_ui)``, which the engine routes to it), the walk the
    first-order term of the sampler's random jitter as a Gaussian at the slicer (:meth:`jitter_var_v2`). Nothing restates a jitter.

    **The clock recovery's edges.** The edge samplers sit on the summer as the data samplers do, so the block gives the edge samples
    with the feedback read at the edge instant (``observables["edges"]``, the sampler's form ``(first_ui, values)``, the edge before
    data UI ``first_ui`` first, each once the decision before it is made): the engine hands it the sampler's edges
    (``SettingUpdate("edges", values, first_ui)``) and its clock recovery reads its edges from this block. With an unrolled first tap
    the edge samplers see tap 1's ISI by default, as a summer with no tap-1 current gives them (``unrolled_edges="physical"``,
    :attr:`edge_shares` then has no tap-1 column); ``"speculative"`` takes the edge sample from the comparator the
    previous decision chooses, tap 1 off exactly. At the ``"ideal"`` level the block is the DSP DFE, whose clock recovery reads the
    sampler's edges, as before.

    **Where it sits.** At the system level it reads the sampler's clock and edges, so it follows the sampler directly on the through
    path, and anywhere else is refused. Its taps come from a fixed solve or are set by hand: a Live adaptation's route
    (``taps_input``) and floating banks are refused at the system level (the coefficients from the DSP solve).

    Raises
    ------
    ValueError
        A first tap whose loop does not close (``feedback_delay_ui`` 1 UI or more, direct), an unrolled tap 2 past 2 UI, a
        multiplexer's delay without ``unrolled``, ``unrolled_edges`` not one of its two forms or ``"speculative"`` without
        ``unrolled``, a summer with both a time constant and a window, a window over 1 UI, a pole count
        other than 1 or 2, a summer that leaves its feedback past 256 UI; a tap DAC's bits without its full scale or the reverse,
        an unknown coding, per-tap values not one per tap; a noise below 0, a range not above 0; at the system level,
        ``taps_input`` or floating banks; with ``unrolled``, offsets whose rows are not a multiple of the levels.

    Examples
    --------
    One tap whose feedback settles in three time constants: its settled share and residue, and the basis a solve takes:

    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> d = AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.4,), feedback_delay_ui=0.4, summer_tau_ui=0.2)
    >>> round(float(d.shares[0, 0]), 4), round(float(d.shares[1:, 0].sum()), 4), d.equalizer_level, d.tap_basis().shares.shape
    (0.9502, 0.0498, 'system', (6, 1))
    >>> AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.4,)).equalizer_level
    'ideal'
    """

    feedback_delay_ui: float = field(default=0.0, kw_only=True)
    summer_tau_ui: float = field(default=0.0, kw_only=True)
    summer_poles: int = field(default=1, kw_only=True)
    summer_window_ui: float = field(default=0.0, kw_only=True)
    unrolled: bool = field(default=False, kw_only=True)
    mux_delay_ui: float | None = field(default=None, kw_only=True)
    unrolled_edges: str = field(default="physical", kw_only=True)
    tap_bits: object = field(default=None, kw_only=True)
    tap_full_scale: object = field(default=None, kw_only=True)
    tap_coding: str = field(default="sign-magnitude", kw_only=True)
    summer_noise_rms_v: float = field(default=0.0, kw_only=True)
    summer_range_v: float | None = field(default=None, kw_only=True)
    KNOBS = DecisionFeedback.KNOBS + (Knob("feedback_delay_ui", "value", "UI"), Knob("summer_tau_ui", "value", "UI"),
                                      Knob("summer_window_ui", "value", "UI"), Knob("mux_delay_ui", "value", "UI"), Knob("unrolled", "flag"),
                                      Knob("unrolled_edges", "choice"),
                                      Knob("tap_bits", "value"), Knob("tap_full_scale", "value"), Knob("summer_noise_rms_v", "value", "V"),
                                      Knob("summer_range_v", "value", "V"))
    observables = frozenset({"symbols", "input", "fed", "edges"})
    timing: FeedbackTiming = field(init=False, repr=False)
    shares: np.ndarray = field(init=False, repr=False)
    edge_shares: np.ndarray = field(init=False, repr=False)
    dac: object = field(init=False, repr=False)

    def __post_init__(self):
        super().__post_init__()
        self.timing = FeedbackTiming(float(self.feedback_delay_ui), float(self.summer_tau_ui), self.summer_poles,
                                     float(self.summer_window_ui), bool(self.unrolled),
                                     None if self.mux_delay_ui is None else float(self.mux_delay_ui))
        n = int(np.size(self.taps))
        data = _named(self.name, feedback_shares, self.timing, n)
        edge = feedback_shares(self.timing, n, at_ui=-0.5)
        rows = max(data.shape[0], edge.shape[0])
        self.shares = data if data.shape[0] == rows else feedback_shares(self.timing, n, n_rows=rows)
        self.edge_shares = edge if edge.shape[0] == rows else feedback_shares(self.timing, n, at_ui=-0.5, n_rows=rows)
        if self.unrolled_edges not in _UNROLLED_EDGES:
            raise ValueError(f"{self.name}: unrolled_edges is one of {_UNROLLED_EDGES}, not {self.unrolled_edges!r}")
        if self.unrolled_edges == "speculative" and not self.unrolled:
            raise ValueError(f"{self.name}: speculative edge comparators (unrolled_edges='speculative') belong to a loop-unrolled first "
                             "tap (unrolled=True); a direct tap 1 is in the summer, its share at the edge as it settles")
        if self._edge_sees_tap1 and n:                  # No tap-1 current in the summer, so none taken off at the edges
            self.edge_shares = self.edge_shares.copy()
            self.edge_shares[:, 0] = 0.0
        if self.tap_coding not in TAP_DAC_CODINGS:
            raise ValueError(f"{self.name}: a tap DAC's coding is one of {TAP_DAC_CODINGS}, not {self.tap_coding!r}")
        if (self.tap_bits is None) != (self.tap_full_scale is None):
            raise ValueError(f"{self.name}: a tap DAC takes its bits (tap_bits) and its full scale (tap_full_scale) together")
        self.dac = None if self.tap_bits is None else _named(self.name, tap_dac, self.tap_bits, self.tap_full_scale, coding=self.tap_coding)
        if self.dac is not None and n:
            _named(self.name, tap_dac_realize, self.dac, np.asarray(self.taps, dtype=float))
        if not (np.isfinite(self.summer_noise_rms_v) and self.summer_noise_rms_v >= 0.0):
            raise ValueError(f"{self.name}: summer_noise_rms_v must be 0 or more, not {self.summer_noise_rms_v!r}")
        if self.summer_range_v is not None and not (np.isfinite(self.summer_range_v) and self.summer_range_v > 0.0):
            raise ValueError(f"{self.name}: summer_range_v is the summer's linear range, above 0, not {self.summer_range_v!r}")
        if self.summer:
            if self.taps_input:
                raise ValueError(f"{self.name}: an analog DFE at its system level takes its taps from a fixed solve on its basis or by hand"
                                 "; a Live adaptation's route (taps_input) is not built for it")
            if len(self.floating_banks):
                raise ValueError(f"{self.name}: an analog DFE at its system level has no floating banks")
            if self.summer_range_v is not None or self.comparators:
                self.views = frozenset({"process"})

    # ---------------------------------------------------------------- what it is

    @property
    def summer(self) -> bool:
        """Whether any parameter of its system level is set: its feedback's timing, a tap DAC, the summer's noise or range."""
        return (not self.timing.ideal or self.dac is not None or self.summer_noise_rms_v > 0.0
                or self.summer_range_v is not None)

    @property
    def _edge_sees_tap1(self) -> bool:
        """An unrolled first tap with physical edges: the edge samplers see tap 1's ISI."""
        return bool(self.unrolled) and self.unrolled_edges == "physical"

    @property
    def equalizer_level(self) -> str:
        """``"off"`` with no taps, ``"system"`` with any parameter of its system level, ``"ideal"`` otherwise."""
        if not np.size(self.taps):
            return "off"
        return "system" if self.summer else "ideal"

    @property
    def feedback_span_ui(self) -> int:
        """The post-cursors its feedback reaches (its taps', and the residue past them): the memory of an error it propagates."""
        return int(self.shares.shape[0]) if self.summer else int(np.size(self.taps))

    @property
    def reads_sampler(self) -> bool:
        """Whether it takes the sampler's clock offsets and edge samples (its system level): the engine routes them to it."""
        return self.summer

    def realized_taps(self, taps=None) -> np.ndarray:
        """The taps its tap DAC applies for ``taps`` (None: its own): each rounded to the nearest code and clipped at the range
        (:func:`~linkelf.core.signal.ams.tap_dac.tap_dac_realize`); with no DAC, as asked.

        Examples
        --------
        >>> from linkelf.core.types import TimeBase
        >>> d = AnalogDfe("d", np.array([-1.0, 1.0]), TimeBase(1e-10, 8), taps=(0.26, -0.9), tap_bits=4, tap_full_scale=0.7)
        >>> [round(float(t), 12) for t in d.realized_taps()]
        [0.3, -0.7]
        """
        t = np.asarray(self.taps if taps is None else taps, dtype=float)
        return t if self.dac is None or not t.size else tap_dac_realize(self.dac, t).taps

    def dac_codes(self, taps=None):
        """The tap DAC's codes, taps applied and saturated requests for ``taps`` (None: its own), or None with no DAC
        (:class:`~linkelf.core.signal.ams.tap_dac.RealizedTaps`)."""
        if self.dac is None:
            return None
        return tap_dac_realize(self.dac, np.asarray(self.taps if taps is None else taps, dtype=float))

    def tap_basis(self, pulse=None):
        """Its feedback's shares as a :class:`~linkelf.core.signal.dsp.basis.DfeBasis`, or None where they are the identity (the ideal
        feedback, on which a solve is as it was, to the bit; a tap DAC alone changes no share). The pulse is not read."""
        if not self.summer:
            return None
        basis = DfeBasis(self.shares)
        return None if is_ideal_dfe(basis, np.size(self.taps)) else basis

    def cancels(self, taps=None) -> np.ndarray:
        """What it subtracts at post-cursors 1, 2, ... per unit of its outer level: ``shares @ realized_taps()``; the taps at the
        ideal level."""
        b = self.realized_taps(taps)
        return b if not self.summer else self.shares @ b

    def jitter_var_v2(self, sigma_ui: float) -> float:
        """The variance its feedback's move under the clock's random jitter adds at the slicer, V^2, for a jitter of ``sigma_ui`` RMS
        white from UI to UI (:func:`~linkelf.core.signal.ams.analog_dfe.feedback_jitter_var`); 0 at the ideal level."""
        if not self.summer or not np.size(self.taps):
            return 0.0
        return feedback_jitter_var(self.timing, self.realized_taps(), self.levels_v, sigma_ui, n_rows=self.shares.shape[0])

    def summer_noise_source(self) -> NoiseSource | None:
        """The summer's noise as a source at the slicer, white to f_b / 2 of variance ``summer_noise_rms_v ** 2``; None with none."""
        if not self.summer_noise_rms_v:
            return None
        f_b = 1.0 / self.timebase.ui_s
        return NoiseSource.voltage(f"{self.name}.summer", f_hz=[0.0, f_b / 2], psd_v2_per_hz=[2 * self.summer_noise_rms_v ** 2 / f_b] * 2)

    def stages(self) -> tuple:
        src = self.summer_noise_source()
        if src is None:
            return super().stages()
        return (Source("summer noise", what="noise", declares=(src,)),           # drawn by the code of the decision
                self._slice_stage())

    # ---------------------------------------------------------------- its comparators, per set when unrolled

    def _sets(self) -> int:
        return int(np.size(self.levels_v)) if self.unrolled else 1

    def _check_comparators(self):
        if not self.unrolled:
            return super()._check_comparators()
        n_l = int(np.size(self.levels_v))
        n_t = n_l - 1
        if self.slicer_offsets_v is not None:
            if self.slicer_offset_rms_v > 0.0 or self.slicer_trim_lsb_v is not None:
                raise ValueError(f"{self.name}: give the slicer's offsets (slicer_offsets_v) or draw them (slicer_offset_rms_v, "
                                 "slicer_trim_lsb_v), not both")
            o = _named(self.name, slicer_offsets, self.slicer_offsets_v, n_t).offsets_v
            if o.shape[0] % n_l:
                raise ValueError(f"{self.name}: a loop-unrolled first tap has a comparator set for each of the {n_l} levels the previous "
                                 f"decision may take, in each interleaved group: slicer_offsets_v has groups x {n_l} rows, not {o.shape[0]}")
            if self.slicer_interleave is not None and int(self.slicer_interleave) != o.shape[0] // n_l:
                raise ValueError(f"{self.name}: slicer_offsets_v has {o.shape[0] // n_l} groups of {n_l} sets, slicer_interleave says "
                                 f"{self.slicer_interleave}")
            self.slicer_offsets_v = tuple(tuple(float(v) for v in row) for row in o)
        held = self.slicer_offsets_v
        self.slicer_offsets_v = None                         # the rest of the checks are the slicer's own
        try:
            super()._check_comparators()
        finally:
            self.slicer_offsets_v = held
        if self.comparators:
            self.views = frozenset({"process"})

    def _comparators_state(self, rng):
        n_t = int(np.size(self.levels_v)) - 1
        sets = self._sets()
        if self.slicer_offsets_v is not None:
            o = np.asarray(self.slicer_offsets_v, dtype=float)
        else:
            o = slicer_offset_draw((self.slicer_interleave or 1) * sets, n_t, self.slicer_offset_rms_v, rng, trim_lsb_v=self.slicer_trim_lsb_v)
        coins = iid_noise_new([0.0, 1.0], [0.5, 0.5], rng) if self.min_overdrive_v > 0.0 else None
        so = slicer_offsets(o, n_t, min_overdrive_v=self.min_overdrive_v)
        return {"offsets": so, "coins": coins, "sets": np.asarray(so.offsets_v).reshape(-1, sets, n_t)}

    # ---------------------------------------------------------------- the process view

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if not self.summer:
            return super().init_state(timebase, rng)
        st = {"known": np.zeros(0, np.int64), "known_start": 0, "prev": 0, "offsets": None, "coins": None, "sets": None}
        if self.comparators:
            st.update(self._comparators_state(rng))
        rows = int(self.shares.shape[0])
        sigma = float(self.summer_noise_rms_v)
        st.update(history=np.zeros(rows), noise=white_noise_new(sigma, rng) if sigma else None,
                  edge_noise=white_noise_new(sigma, rng) if sigma else None, tau=np.zeros(0), tau_start=0, edges=np.zeros(0),
                  edges_start=None, fed_v=np.zeros(0), fed_start=None)
        return st

    def _take(self, st, settings):
        """The sampler's clock offsets and edge samples given with this chunk, kept by UI."""
        for s in settings:
            if s.name == "timing":
                v = np.asarray(s.value, dtype=float)
                v = (v[0] if v.ndim == 2 else v).ravel()
                first = int(s.apply_at_symbol)
                if not st["tau"].size:
                    st["tau_start"] = first
                elif first != st["tau_start"] + st["tau"].size:
                    raise ValueError(f"{self.name}: the clock's offsets must continue at UI {st['tau_start'] + st['tau'].size}, not {first}")
                st["tau"] = np.r_[st["tau"], v]
            elif s.name == "edges":
                v = np.asarray(s.value, dtype=float).ravel()
                first = int(s.apply_at_symbol)
                if not v.size:
                    continue
                if st["edges_start"] is None:
                    st["edges_start"] = first
                if first != st["edges_start"] + st["edges"].size:
                    raise ValueError(f"{self.name}: the edge samples must continue at UI {st['edges_start'] + st['edges'].size}, not {first}")
                st["edges"] = np.r_[st["edges"], v]

    def _offsets(self, st, lo: int, hi: int) -> np.ndarray:
        """The clock's offsets of UIs ``lo`` .. ``hi - 1``: those given, 0 before any, the last given after them."""
        out = np.zeros(hi - lo)
        tau, t0 = st["tau"], int(st["tau_start"])
        if tau.size:
            k = np.arange(lo, hi) - t0
            inside = (k >= 0) & (k < tau.size)
            out[inside] = tau[k[inside]]
            out[k >= tau.size] = tau[-1]
        return out

    def _fed_known(self, st, settings, first, n):
        """What each UI feeds back: -2 its decision, else the known symbol (-1 none); None when every UI feeds its decision."""
        if self.feedback == "known":
            return self._known(st, settings, first, n)
        if not self.trains:
            return None
        if first >= self.train_ui:                                 # training is over: what still comes is not read
            if st["known"].size:
                st["known"] = np.zeros(0, np.int64)
            return None
        n_t = min(int(self.train_ui) - int(first), n)
        return np.r_[self._known(st, settings, first, n_t), np.full(n - n_t, -2, dtype=np.int64)]

    def _feedback(self, b, st, lo, n, rows, at_ui):
        """The feedback per post-cursor, constant (no offset given in the span) or per UI, for ``n`` UIs from ``lo``."""
        shares = self.shares if at_ui == 0.0 else self.edge_shares
        if at_ui != 0.0 and self._edge_sees_tap1 and np.size(b):     # Tap 1 not in the summer at the edges
            b = np.r_[0.0, np.asarray(b, dtype=float)[1:]]
        tau = self._offsets(st, lo - rows, lo + n + 1)
        if not np.any(tau):
            return shares @ b, None
        return None, feedback_taps_per_ui(self.timing, b, tau, n, history=rows, n_rows=rows, at_ui=at_ui)

    def _edges(self, st, b, rows, decided_end):
        """The edge samples the summer gives for every UI whose previous decision is made: the sampler's less the feedback read at
        the edge instant, with the summer's noise and range."""
        if st["edges_start"] is None or not st["edges"].size:
            return None
        u0 = int(st["edges_start"])
        n_e = min(st["edges"].size, int(decided_end) + 1 - u0)
        if n_e <= 0:
            return None
        raw = st["edges"][:n_e]
        if rows:
            fed = st["fed_v"]
            w = np.zeros(rows + n_e)
            k = np.arange(u0 - rows, u0 + n_e) - int(st["fed_start"] or 0)
            ok = (k >= 0) & (k < fed.size)
            w[ok] = fed[k[ok]]
            past = np.lib.stride_tricks.sliding_window_view(w, rows)[:n_e, ::-1]
            c, c_ui = self._feedback(b, st, u0, n_e, rows, -0.5)
            values = raw - (past @ c if c_ui is None else np.sum(c_ui * past, axis=1))
        else:
            values = raw.copy()
        if st["edge_noise"] is not None:
            st["edge_noise"], v = noise_read(st["edge_noise"], n_e)
            values = values + v
        if self.summer_range_v is not None:
            values = np.clip(values, -self.summer_range_v, self.summer_range_v)
        st["edges"], st["edges_start"] = st["edges"][n_e:], u0 + n_e
        return u0, values

    def _forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """One stretch of the slicer at one set of levels (:meth:`_levels_from` the stretch's first UI; a step in the levels splits a
        chunk at it, :meth:`~linkelf.blocks.receiver.DecisionFeedback.forward`)."""
        if not self.summer:
            return super()._forward(chunk, state, settings)
        if chunk.kind != "samples":
            raise ValueError(f"{self.name} takes a samples chunk")
        st = dict(state)
        start, n = int(chunk.start), int(chunk.n)
        self._take(st, settings)
        x = np.asarray(chunk.values, dtype=float)
        if st["noise"] is not None and n:
            st["noise"], v = noise_read(st["noise"], n)
            x = x + v
        b = self.realized_taps()
        rows = int(st["history"].size)
        taps = taps_ui = None
        if rows and n:
            taps, taps_ui = self._feedback(b, st, start, n, rows, 0.0)
        fed = self._fed_known(st, settings, start, n)
        coins = None
        if st["coins"] is not None:                     # every chunk, an empty one too (the DSP DFE's rule): no coins, no decision
            st["coins"], coins = noise_read(st["coins"], n * (int(np.size(self.levels_v)) - 1))
        lv = self._levels_from(start)                   # its levels, or after a step in them
        th = 0.5 * (lv[1:] + lv[:-1]) if self.thresholds_v is None else np.asarray(self.thresholds_v, dtype=float)
        r = summer_decide(x, start, st["history"], lv, th, taps=taps, taps_ui=taps_ui, fed=fed, offsets_v=st["sets"],
                          branches=self.unrolled, previous=st["prev"], coins=coins, min_overdrive_v=self.min_overdrive_v,
                          range_v=self.summer_range_v)
        st["history"] = r.history_v
        sent = r.fed[r.fed >= 0]
        if sent.size:
            st["prev"] = int(sent[-1])
        if n:                                                             # the levels fed back, by UI, for the edges
            if st["fed_start"] is None:
                st["fed_start"] = start
            if start != st["fed_start"] + st["fed_v"].size:
                raise ValueError(f"{self.name}: samples must continue at UI {st['fed_start'] + st['fed_v'].size}, not {start}")
            st["fed_v"] = np.r_[st["fed_v"], np.where(r.fed >= 0, lv[np.maximum(r.fed, 0)], 0.0)]
        observables = {"symbols": r.symbols}
        if fed is not None:
            observables["fed"] = r.fed
        edges = self._edges(st, b, rows, start + n)
        if edges is not None:
            observables["edges"] = edges
        keep = min(start + n, st["edges_start"] if st["edges_start"] is not None else start + n) - rows - 1
        if st["fed_start"] is not None and keep > st["fed_start"]:                                        # what a later edge or feedback still reads
            st["fed_v"], st["fed_start"] = st["fed_v"][keep - st["fed_start"]:], keep
        if st["tau"].size and keep > st["tau_start"] + 1:
            cut = min(keep - 1 - st["tau_start"], st["tau"].size - 1)
            st["tau"], st["tau_start"] = st["tau"][cut:], st["tau_start"] + cut
        out = Chunk(r.slicer_in, start, chunk.timebase, "samples", chunk.unit)
        return ProcessResult(out=out, state=st, consumed=n, observables=observables)


def _summer_place_refusal(link) -> str | None:
    """Why a link's analog DFE at its system level cannot run, or None: it reads the sampler's clock and edges, so it follows a
    :class:`~linkelf.blocks.receiver.Sampler` directly on the through path."""
    through = list(link.through)
    for i, n in enumerate(through):
        el = link.blocks[n]
        if isinstance(el, AnalogDfe) and el.summer and not (i and isinstance(link.blocks[through[i - 1]], Sampler)):
            before = link.blocks[through[i - 1]].name if i else "nothing"
            return (f"{n}: an analog DFE at its system level sits right after the sampler (its summer is the sampler's node, its feedback "
                    f"clocked by the sampler's clock, which it reads), not after {before}")
    return None


def _summer_notes(link) -> list[str]:
    """What a run says of each analog DFE on a link: its taps asked beyond its tap DAC's range, applied at the range's end."""
    out = []
    for n, el in link.blocks.items():
        r = el.dac_codes() if isinstance(el, AnalogDfe) and np.size(el.taps) else None
        if r is not None and np.any(r.clipped):
            at = np.flatnonzero(r.clipped)
            out.append(f"{n}: its taps {', '.join(str(int(i) + 1) for i in at)} asked {', '.join(f'{float(r.requested[i]):.4g}' for i in at)}, "
                       f"beyond its tap DAC's range; applied at {', '.join(f'{float(r.taps[i]):.4g}' for i in at)}")
    return out
