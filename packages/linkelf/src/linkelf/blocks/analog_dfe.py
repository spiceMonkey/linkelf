"""The analog decision feedback equalizer, at its system level and with its summer
built from its circuit.

:class:`AnalogDfe` is a :class:`~linkelf.blocks.receiver.DecisionFeedback` whose feedback is a summer's: its taps are set by a tap DAC,
launched by latches a delay after the clock edge, and settle at the summing node with its own response, which leaves part of each
tap on later post-cursors; the summer adds its own noise and has a linear range; its first tap may be loop-unrolled. Each is a
behavioural parameter, and at its defaults it is the DSP DFE to the bit. The physics is :mod:`linkelf.core.signal.ams.analog_dfe`'s.

Its summer may be a circuit (:meth:`AnalogDfe.with_circuit`), any topology of :mod:`linkelf.core.signal.analog.summer_contract`, derived
from the settling, the taps' range and the node's loading: the feedback settles as stated, and the summer's noise, its
cursor pair's compression and its power follow from the circuit.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from linkelf.blocks.analog import _SKIP_FRAMES, _rebuilt_from
from linkelf.blocks.base import Knob, ProcessResult
from linkelf.blocks.receiver import DecisionFeedback, Sampler, _named
from linkelf.blocks.stages import Source
from linkelf.core.noise.streams import iid_noise_new, noise_read, slicer_offset_draw, white_noise_new
from linkelf.core.signal.ams.analog_dfe import (FeedbackTiming, feedback_jitter_var, feedback_shares, feedback_taps_per_ui,
                                                summer_decide)
from linkelf.core.signal.ams.sampler import slicer_offsets
from linkelf.core.signal.ams.tap_dac import TAP_DAC_CODINGS, tap_dac, tap_dac_realize
from linkelf.core.signal.analog.circuit_contract import Figure, UnrealizableResponse
from linkelf.core.signal.analog.summer_contract import SummerCircuit, SummerFigures, SummerLoading, SummerResponse
from linkelf.core.signal.dsp.basis import DfeBasis, is_ideal_dfe
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase
from linkelf.warn import LevelDoubleCountWarning, NotFromCircuitWarning, _warn_outside

__all__ = ["AnalogDfe", "StatedSummer"]

#: what an unrolled first tap's edge samplers see of tap 1: its ISI, or nothing (an edge comparator per level)
_UNROLLED_EDGES = ("physical", "speculative")


class StatedSummer(NamedTuple):
    """The stated figures an :class:`AnalogDfe`'s circuit took over (:meth:`AnalogDfe.with_circuit`): compared in
    :meth:`AnalogDfe.figures`, and run only where the circuit models none or its switch is off.

    Attributes
    ----------
    noise_rms_v : float, default 0
        The stated ``summer_noise_rms_v``.
    range_v : float, optional
        The stated ``summer_range_v``.
    """

    noise_rms_v: float = 0.0
    range_v: float | None = None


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
    loading : SummerLoading, optional
        The capacitance the summing node drives (:class:`~linkelf.core.signal.analog.summer_contract.SummerLoading`), required to attach
        a circuit.
    circuit : SummerCircuit, optional
        The circuit its summer is built from, any topology of the contract; :meth:`with_circuit` derives it.
    circuit_noise : bool, default True
        With a circuit, whether its own noise is drawn. Off, the stated noise answers (none where none was stated).
    circuit_compression : bool, default True
        With a circuit whose cursor pair has a tail current, whether the pair's large-signal law runs: on the sample, before the feedback
        is subtracted. Not linear, so the walk refuses it. Off, the stated range answers (none where none was stated).
    stated : StatedSummer, optional
        The stated figures its circuit took over.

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

    **Its summer's circuit**. :meth:`with_circuit` derives a topology from this block's own settling (``summer_tau_ui`` or
    ``summer_window_ui``), its taps' full scale (``tap_full_scale``, or the taps themselves with no tap DAC) times the slicer's outer
    level, and ``loading``. The settling, and so the shares and the solve's basis, are unchanged. When one of those settings or the loading
    moves, the block derives the circuit again with the same devices, and the noise follows the taps applied. The feedback's
    delay stays the stated ``feedback_delay_ui``: the latch and the tap DAC are not part of the summer's circuit.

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
        ``taps_input`` or floating banks; with ``unrolled``, offsets whose rows are not a multiple of the levels; a circuit that is not
        one of the contract, or given by its own values whose settling, gain, tap range or load is not this block's, or a level step (``levels_step_ui``) with one;
        a loading not above 0, or stated figures with no circuit.
    UnrealizableResponse
        A setting for which no circuit of its topology exists.

    Warns
    -----
    LevelDoubleCountWarning
        A ``summer_noise_rms_v`` or ``summer_range_v`` given beside a circuit that models it: both run.
    NotFromCircuitWarning
        A stated noise or range that runs because the circuit models none.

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
    loading: SummerLoading | None = field(default=None, kw_only=True)
    circuit: SummerCircuit | None = field(default=None, kw_only=True)
    circuit_noise: bool = field(default=True, kw_only=True)
    circuit_compression: bool = field(default=True, kw_only=True)
    stated: StatedSummer | None = field(default=None, kw_only=True)
    KNOBS = DecisionFeedback.KNOBS + (Knob("feedback_delay_ui", "value", "UI"), Knob("summer_tau_ui", "value", "UI"),
                                      Knob("summer_window_ui", "value", "UI"), Knob("mux_delay_ui", "value", "UI"), Knob("unrolled", "flag"),
                                      Knob("unrolled_edges", "choice"),
                                      Knob("tap_bits", "value"), Knob("tap_full_scale", "value"), Knob("summer_noise_rms_v", "value", "V"),
                                      Knob("summer_range_v", "value", "V"), Knob("circuit_noise", "flag"),
                                      Knob("circuit_compression", "flag"))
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
        self._cursor_law = None
        self._level_notes = ()
        self._take_circuit()
        before = _rebuilt_from(self)                    # a copy at another setting does not warn again
        for text, twice in self._level_notes:
            if isinstance(before, AnalogDfe) and (text, twice) in before._level_notes:
                continue
            if twice:
                _warn_outside(text, LevelDoubleCountWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
            else:
                _warn_outside(text, NotFromCircuitWarning, stacklevel=2, skip_file_prefixes=_SKIP_FRAMES)
        if self.summer:
            if self.taps_input:
                raise ValueError(f"{self.name}: an analog DFE at its system level takes its taps from a fixed solve on its basis or by hand"
                                 "; a Live adaptation's route (taps_input) is not built for it")
            if len(self.floating_banks):
                raise ValueError(f"{self.name}: an analog DFE at its system level has no floating banks")
            if self.range_in_run_v is not None or self.compresses or self.comparators:
                self.views = frozenset({"process"})

    # ---------------------------------------------------------------- its summer's circuit

    def _asked_response(self) -> SummerResponse:
        """What this block asks of its summer, in volts and seconds: its settling, and each tap's full scale at the node (0 for a
        loop-unrolled tap, which puts no current there)."""
        n = int(np.size(self.taps))
        full = np.abs(np.asarray(self.taps, dtype=float)).ravel() if self.tap_full_scale is None else np.broadcast_to(
            np.asarray(self.tap_full_scale, dtype=float), (n,)).copy()
        if self.unrolled and n:
            full = np.r_[0.0, full[1:]]
        ui, level = self.timebase.ui_s, float(np.max(np.abs(self.levels_v)))
        return SummerResponse(float(self.summer_tau_ui) * ui, int(self.summer_poles), float(self.summer_window_ui) * ui,
                              tuple(float(v) * level for v in full))

    def _taps_v(self) -> np.ndarray:
        """Each applied tap's feedback at the node, V; 0 for a loop-unrolled first tap."""
        b = np.abs(np.asarray(self.realized_taps(), dtype=float)).ravel() * float(np.max(np.abs(self.levels_v)))
        return np.r_[0.0, b[1:]] if self.unrolled and b.size else b

    def _take_circuit(self):
        """Its circuit at this block's settings: as it is where it gives them, derived again where one moved."""
        if self.loading is not None:
            c = getattr(self.loading, "c_l_f", None)
            if c is None or not (np.isfinite(c) and c > 0):
                raise ValueError(f"{self.name}: loading is a SummerLoading of a capacitance above 0, not {self.loading!r}")
        if self.circuit is None:
            if self.stated is not None:
                raise ValueError(f"{self.name}: stated figures are a circuit's comparison; this block has no circuit")
            return
        if not isinstance(self.circuit, SummerCircuit):
            raise ValueError(f"{self.name}: circuit is a SummerCircuit, a topology of the contract (a ResistiveSummer, an IntegratingSummer or "
                             f"another), not {type(self.circuit).__name__}")
        if not np.size(self.taps):                      # off (bypassed, or a slicer alone): no summer runs
            return
        if self.levels_step_ui is not None:
            raise ValueError(f"{self.name}: a step in the slicer's levels (levels_step_ui) moves every tap's current during the run, and a "
                             "summer's circuit is sized and its noise read at one set of levels: run the step at the system level")
        ask, has, on = self._asked_response(), self.circuit.response, self.circuit.loading
        moved = self.loading is not None and on is not None and not math.isclose(self.loading.c_l_f, on.c_l_f, rel_tol=1e-9)
        if moved or not _same_response(ask, has):
            self.circuit = _circuit_for(self.name, self.circuit.with_response, ask, self.loading)
        if self.circuit_compression:
            self._cursor_law = self.circuit.cursor_law()
        models_noise, models_law = self.circuit.has_noise, self.circuit.cursor_law() is not None
        st = self.stated or StatedSummer()
        kind = type(self.circuit).__name__
        notes = []
        for on, models, own, stated, name in ((self.circuit_noise, models_noise, self.summer_noise_rms_v > 0, st.noise_rms_v > 0, "summer_noise_rms_v"),
                                              (self.circuit_compression, models_law, self.summer_range_v is not None, st.range_v is not None,
                                               "summer_range_v")):
            if on and models and own:
                notes.append((f"{self.name}: {name} is given beside a circuit ({kind}) that models it: both run, so it may be counted twice; "
                              "drop one, or switch the circuit's off", True))
            if on and not models and stated:
                notes.append((f"{self.name}: {name} is the stated one, not from the circuit: its topology ({kind}) models none here",
                              False))
        self._level_notes = tuple(notes)

    def with_circuit(self, topology, **device) -> "AnalogDfe":
        """The same DFE with its summer a circuit of ``topology``, derived from this block's settling and taps' range on its ``loading``.

        The stated noise and range move to ``stated``: the circuit's run in their place, and :meth:`figures` shows both.

        Parameters
        ----------
        topology : type
            A class meeting :class:`~linkelf.core.signal.analog.summer_contract.SummerCircuit`:
            :class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer` with ``summer_tau_ui``,
            :class:`~linkelf.core.signal.analog.summer_circuit.IntegratingSummer` with ``summer_window_ui``, or another.
        **device
            What the topology needs beside: the biases (``v_star_v``, ``tap_v_star_v``, ``tail_v_star_v``), the devices' figures
            (``omega_t_rad_per_s``, ``rho_dd``, ``rho_gd``, ``gamma``; ``topology.device_from_table`` reads them from a device table),
            ``temperature_k``, ``law`` and ``supply_v``.

        Returns
        -------
        AnalogDfe

        Raises
        ------
        ValueError
            A block with a circuit already, with no taps or no ``loading``, or a topology that is not a class of the contract.
        UnrealizableResponse
            No circuit of the topology gives the settling and the taps' range on the loading (the topology's reason).

        Examples
        --------
        >>> from linkelf.core.signal.analog.summer_circuit import ResistiveSummer
        >>> from linkelf.core.types import TimeBase
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
        >>> d = AnalogDfe("dfe", np.array([-0.2, 0.2]), tb, taps=(0.3,), feedback_delay_ui=0.5, summer_tau_ui=1 / 6, tap_bits=6,
        ...               tap_full_scale=0.5, summer_noise_rms_v=0.5e-3, loading=SummerLoading(20e-15))
        >>> c = d.with_circuit(ResistiveSummer, v_star_v=0.35, omega_t_rad_per_s=2 * np.pi * 300e9, rho_dd=0.5)
        >>> c.equalizer_level, round(c.circuit.r_d_ohm, 1), round(c.noise_in_run_v * 1e3, 3), c.stated.noise_rms_v
        ('circuit', 137.0, 0.823, 0.0005)
        """
        if self.circuit is not None:
            raise ValueError(f"{self.name}: it has a circuit already; with_circuit attaches one to a DFE of its system level")
        if not np.size(self.taps):
            raise ValueError(f"{self.name}: a DFE with no taps has no summer to build")
        if self.loading is None:
            raise ValueError(f"{self.name}: a circuit is derived from the settling and the node's loading, which sets its impedance level, and "
                             "so its noise and power: give loading=SummerLoading(c_l_f=...)")
        if not (isinstance(topology, type) and issubclass(topology, SummerCircuit)):
            raise ValueError(f"{self.name}: a topology is a class of the contract (SummerCircuit), not {topology!r}")
        circuit = _circuit_for(self.name, topology.from_response, self._asked_response(), self.loading, **device)
        return dataclasses.replace(self, circuit=circuit, stated=StatedSummer(float(self.summer_noise_rms_v), self.summer_range_v),
                                   summer_noise_rms_v=0.0, summer_range_v=None)

    def figures(self, *, supply_v: float | None = None) -> SummerFigures:
        """Its summer's figures, each given or derived, beside the stated ones the circuit took over: the circuit's values, its noise at
        the slicer with the taps applied (``noise_rms_v``), the input at which its cursor pair compresses 1 dB (``input_1db_v``, where it
        has a law) and its power at ``supply_v``.

        Raises
        ------
        ValueError
            A DFE with no circuit, or with no taps.
        """
        if self.circuit is None:
            raise ValueError(f"{self.name}: figures() reads a circuit's figures; attach one first (with_circuit)")
        if not np.size(self.taps):
            raise ValueError(f"{self.name}: with no taps (bypassed) no summer runs, so it has no figures")
        c, taps = self.circuit, self._taps_v()
        given = set(c.given())
        out = [Figure(n, v, u, "given" if n in given else "derived") for n, v, u in c.values()]
        if c.has_noise:
            out.append(Figure("noise_rms_v", float(c.noise_rms_v(taps)), "V", "derived"))
        law = c.cursor_law()
        if law is not None:
            out.append(Figure("input_1db_v", _one_db_input(law), "V", "derived"))
        if supply_v is not None:
            try:
                out.append(Figure("power_w", float(c.power_w(supply_v, taps)), "W", "derived"))
            except ValueError:                                                      # a topology that models none, or no bias given
                pass
        st = self.stated or StatedSummer()
        stated = [Figure("noise_rms_v", st.noise_rms_v, "V", "stated")] if st.noise_rms_v else []
        if st.range_v is not None:
            stated.append(Figure("summer_range_v", float(st.range_v), "V", "stated"))
        return SummerFigures(out, stated)

    @property
    def compresses(self) -> bool:
        """Whether its circuit's cursor pair's law runs (a pair with a tail current, ``circuit_compression`` on)."""
        return self._cursor_law is not None

    @property
    def noise_in_run_v(self) -> float:
        """The summer's noise a run draws, V RMS at the slicer: ``summer_noise_rms_v`` with its circuit's (at the taps applied), or with
        the stated one where the circuit models none or ``circuit_noise`` is off; 0 with no taps (bypassed: no summer runs)."""
        if not np.size(self.taps):
            return 0.0
        own = float(self.summer_noise_rms_v)
        if self.circuit is None:
            return own
        if self.circuit_noise and self.circuit.has_noise:
            return math.hypot(own, float(self.circuit.noise_rms_v(self._taps_v())))
        return math.hypot(own, float((self.stated or StatedSummer()).noise_rms_v))

    @property
    def range_in_run_v(self) -> float | None:
        """The linear range a run clips the summer's output to, V: ``summer_range_v``, and the stated one where the circuit's law does
        not run; None with neither, or with no taps (bypassed: no summer runs)."""
        if not np.size(self.taps):
            return None
        got = [self.summer_range_v]
        if self.circuit is not None and self.stated is not None and not self.compresses:
            got.append(self.stated.range_v)
        got = [float(v) for v in got if v is not None]
        return min(got) if got else None

    # ---------------------------------------------------------------- what it is

    @property
    def summer(self) -> bool:
        """Whether any parameter of its system level is set: its feedback's timing, a tap DAC, the summer's noise or range; or it has a
        circuit. With no taps (bypassed) none acts, so it is the plain slicer; a loop-unrolled one with comparator offsets still picks its
        set by the previous decision."""
        if not np.size(self.taps) and not (self.unrolled and self.comparators):
            return False
        return (not self.timing.ideal or self.dac is not None or self.summer_noise_rms_v > 0.0
                or self.summer_range_v is not None or self.circuit is not None)

    @property
    def _edge_sees_tap1(self) -> bool:
        """An unrolled first tap with physical edges: the edge samplers see tap 1's ISI."""
        return bool(self.unrolled) and self.unrolled_edges == "physical"

    @property
    def equalizer_level(self) -> str:
        """``"off"`` with no taps, ``"circuit"`` with its summer's circuit, ``"system"`` with any parameter of its system level,
        ``"ideal"`` otherwise."""
        if not np.size(self.taps):
            return "off"
        if self.circuit is not None:
            return "circuit"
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
        """The summer's noise as a source at the slicer, white to f_b / 2 of variance ``noise_in_run_v ** 2``; None with none."""
        sigma = self.noise_in_run_v
        if not sigma:
            return None
        f_b = 1.0 / self.timebase.ui_s
        return NoiseSource.voltage(f"{self.name}.summer", f_hz=[0.0, f_b / 2], psd_v2_per_hz=[2 * sigma ** 2 / f_b] * 2)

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
        sigma = self.noise_in_run_v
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
        """The edge samples the summer gives for every UI whose previous decision is made: the sampler's, through its cursor pair, less
        the feedback read at the edge instant, with the summer's noise and range."""
        if st["edges_start"] is None or not st["edges"].size:
            return None
        u0 = int(st["edges_start"])
        n_e = min(st["edges"].size, int(decided_end) + 1 - u0)
        if n_e <= 0:
            return None
        raw = st["edges"][:n_e] if self._cursor_law is None else self._cursor_law(st["edges"][:n_e])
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
        if self.range_in_run_v is not None:
            values = np.clip(values, -self.range_in_run_v, self.range_in_run_v)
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
        if self._cursor_law is not None:                                # the pair sees the whole sample, before the feedback
            x = self._cursor_law(x)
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
                          range_v=self.range_in_run_v)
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


def _circuit_for(name, make, *args, **kwargs):
    """``make(*args, **kwargs)``, a refusal naming the block and keeping its class."""
    try:
        return make(*args, **kwargs)
    except UnrealizableResponse as e:
        raise UnrealizableResponse(f"{name}: {e}") from None


def _same_response(a: SummerResponse, b: SummerResponse) -> bool:
    """Whether two responses are one, to rounding."""
    if int(a.poles) != int(b.poles) or len(a.tap_full_scale_v) != len(b.tap_full_scale_v):
        return False
    x, y = (np.r_[r.tau_s, r.window_s, r.gain, r.tap_full_scale_v] for r in (a, b))
    return bool(np.allclose(x, y, rtol=1e-9, atol=0.0))


def _one_db_input(law) -> float:
    """The input at which a memoryless law's gain falls 1 dB below its small-signal gain, V."""
    from scipy.optimize import brentq

    g0 = float(law(1e-6)) / 1e-6
    return float(brentq(lambda x: float(law(x)) / x - g0 * 10 ** (-1 / 20), 1e-4, 1e3))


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
