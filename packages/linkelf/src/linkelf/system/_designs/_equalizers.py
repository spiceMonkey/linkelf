"""A design's receive equalizers and phase interpolator at their circuit level, private: the builder of the
micro-ring co-packaged design states each block at its system level and passes it here, which attaches the circuit the profile names,
as :mod:`~linkelf.system._designs._ctle` does for the CTLE.

Each block's circuit is derived from its response and its loading, its devices from the receive side's device table
(:mod:`~linkelf.system._designs._devices`; its own row over the side's), its supply the receiver die's, ``die_vdd_v``:

- **the Rx FFE** (``rx_ffe_model`` ``"circuit"``): ``rx_ffe_topology`` ``"coil_line"`` or ``"buffer_line"``
  (:class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`, :class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`)
  from its cells' delay and its summer's pole, each cell of ``rx_ffe_cell_bandwidth_min_hz`` at least and losing
  ``rx_ffe_cell_loss_max_db`` at most: the system level's figures are a single pole's and ask more of coils than their Q gives. Each tap's pair is sized for its own range, ``rx_ffe_tap_range``,
  at the DAC's step (:func:`rx_ffe_dac`, the system level's too): one range for all three taps leaves the summer no headroom on the
  die's supply;
- **the DFE** (``rx_dfe_model`` ``"circuit"``): ``rx_dfe_topology`` ``"resistive"``
  (:class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer`) from its summer's settling and its tap's range. The range is a
  share of the slicer's level, so a count at another received power sizes the tap's pair again;
- **the phase interpolator** (``cdr_pi_model`` ``"circuit"``): ``cdr_pi_topology`` ``"current_summing"`` or ``"cmos"``
  (:class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator`,
  :class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`) on the slicer's interleaved clock, a turn of
  ``slicer_interleave`` UI. Its table of phases runs in the clock recovery, and its jitter, at its worst code, joins the sampling
  clock's own (``rx_clock_rj_ui``, taken as the clock's that feeds it) as a root sum of squares, outside the loop.

**Left out**: the stage that drives the line of coils. The FFE's input is the wave a source matched to the line sends into it, so a CTLE
that drives the line needs an output of the line's impedance. :func:`figures` gives an estimate of its power beside the circuits' own
(``line_drive_estimate_w``), of a unit-gain pair into its match and the line, V* (1 / Z0 + 1 / Z_in) of current; it runs nowhere. The DFE's
summer is given a held sample: the switches that hold it and their k T / C are in neither level.
"""

from __future__ import annotations

import dataclasses
import math

import numpy as np

from linkelf.blocks import AnalogDfe, AnalogFfe
from linkelf.core.signal.analog.interpolator_circuit import CmosInterpolator, CurrentSummingInterpolator
from linkelf.core.signal.analog.interpolator_contract import InterpolatorCircuit, InterpolatorLoading, InterpolatorResponse
from linkelf.core.signal.analog.rx_ffe_circuit import BufferLineFfe, LcLineFfe
from linkelf.core.signal.analog.rx_ffe_contract import RxFfeLoading
from linkelf.core.signal.analog.summer_circuit import ResistiveSummer
from linkelf.core.signal.analog.summer_contract import SummerLoading
from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator
from linkelf.core.signal.ams.tap_dac import TapDac, tap_dac
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.decision_circuit import ClockedDevice
from linkelf.devices import MissingFigureError
from linkelf.profiles.base import ProfileConflict
from linkelf.system._designs import _devices
from linkelf.system.receiver_power import DecisionPowerPlan, decision_power

__all__: list[str] = []

#: the topology classes by the names a profile gives them
RX_FFE_TOPOLOGIES = {"coil_line": LcLineFfe, "buffer_line": BufferLineFfe}
RX_DFE_TOPOLOGIES = {"resistive": ResistiveSummer}
PI_TOPOLOGIES = {"current_summing": CurrentSummingInterpolator, "cmos": CmosInterpolator}
#: what the clock's phase interpolator may be: its step alone, or its circuit
PI_MODELS = ("system", "circuit")


def _topology(p, row: str, classes: dict) -> type:
    name = p.value(row)
    if name not in classes:
        raise ProfileConflict(f"{p.name}: {row} is one of {tuple(classes)}, not {name!r}")
    return classes[name]


def range_dac(dac: TapDac, ranges) -> TapDac:
    """``dac`` with its step kept and each tap's codes held within ``ranges`` (V/V, one a tap), to the nearest step within the DAC's own.

    Raises
    ------
    ValueError
        A range below a step, or past the DAC's.

    Examples
    --------
    >>> from linkelf.core.signal.ams.tap_dac import tap_dac
    >>> d = range_dac(tap_dac(5, 1.5), (0.31, 1.5))
    >>> d.lsb, d.code_max
    (0.1, (3, 15))
    """
    r = np.asarray(ranges, dtype=float).ravel()
    lsb, most = float(dac.lsb), int(dac.code_max)
    codes = np.round(r / lsb)
    if not np.all((codes >= 1) & (codes <= most)):
        raise ValueError(f"a tap's range is from a step ({lsb:.4g}) to the DAC's own ({most * lsb:.4g}), not {tuple(float(v) for v in r)}")
    hi = tuple(int(c) for c in codes)
    return TapDac(lsb, tuple(-c for c in hi), hi)


def rx_ffe_dac(p) -> TapDac:
    """The Rx FFE's tap DAC: ``rx_ffe_tap_bits`` over ``rx_ffe_tap_full_scale``, each tap held within its ``rx_ffe_tap_range`` (None: the
    DAC's own).

    Raises
    ------
    ProfileConflict
        A range that is not one value a tap.
    """
    dac, ranges = tap_dac(int(p.value("rx_ffe_tap_bits")), float(p.value("rx_ffe_tap_full_scale"))), p.value("rx_ffe_tap_range")
    if ranges is None:
        return dac
    if np.size(ranges) != int(p.value("rx_ffe_taps")):
        raise ProfileConflict(f"{p.name}: rx_ffe_tap_range gives {np.size(ranges)} ranges for {int(p.value('rx_ffe_taps'))} taps (rx_ffe_taps)")
    return range_dac(dac, ranges)


def rx_ffe_at_circuit_level(ffe: AnalogFfe, p) -> AnalogFfe:
    """``ffe``, the design's Rx FFE at its system level, with the circuit ``p``'s rows name (module notes).

    Raises
    ------
    ProfileConflict
        A topology that is not one of :data:`RX_FFE_TOPOLOGIES`.
    UnrealizableResponse
        No circuit of the topology gives the response on the loading.
    """
    cls = _topology(p, "rx_ffe_topology", RX_FFE_TOPOLOGIES)
    ffe = dataclasses.replace(ffe, cell_loss_db=float(p.value("rx_ffe_cell_loss_max_db")),
                              cell_bandwidth_hz=float(p.value("rx_ffe_cell_bandwidth_min_hz")), loading=RxFfeLoading(float(p.value("rx_ffe_loading_c_f"))))
    device = _devices.equalizer_device(p, "rx_ffe", cls)
    if cls is LcLineFfe:
        device.update(z0_ohm=float(p.value("rx_ffe_line_z0_ohm")), coil_q=float(p.value("rx_ffe_coil_q")),
                      coil_q_f_hz=float(p.value("f_b")) * 1e9 / 2)
    return ffe.with_circuit(cls, v_star_v=float(p.value("rx_ffe_v_star_v")), **device)


def dfe_at_circuit_level(dfe: AnalogDfe, p) -> AnalogDfe:
    """``dfe``, the design's analog DFE at its system level, with the summer ``p``'s rows name (module notes).

    Raises
    ------
    ProfileConflict
        A topology that is not one of :data:`RX_DFE_TOPOLOGIES`.
    UnrealizableResponse
        No circuit of the topology gives the settling and the tap's range on the loading.
    """
    cls = _topology(p, "rx_dfe_topology", RX_DFE_TOPOLOGIES)
    device = _devices.equalizer_device(p, "rx_dfe", cls)
    device["supply_v"] = device.pop("v_dd_v")
    v_star = float(p.value("rx_dfe_v_star_v"))
    return dataclasses.replace(dfe, loading=SummerLoading(float(p.value("rx_dfe_loading_c_f")))).with_circuit(
        cls, v_star_v=v_star, tap_v_star_v=v_star, **device)


def interpolator_circuit(p) -> InterpolatorCircuit | None:
    """The clock recovery's phase interpolator as the circuit ``p``'s rows name (module notes); None at its system level.

    Raises
    ------
    ProfileConflict
        A model or a topology that is not one of :data:`PI_MODELS`, :data:`PI_TOPOLOGIES`.
    UnrealizableResponse
        No circuit of the topology gives the time constant on the loading.
    """
    model = p.value("cdr_pi_model") if "cdr_pi_model" in p.parameters else "system"
    if model not in PI_MODELS:
        raise ProfileConflict(f"{p.name}: cdr_pi_model is one of {PI_MODELS}, not {model!r}")
    if model == "system":
        return None
    return sized_interpolator(p)


def sized_interpolator(p) -> InterpolatorCircuit:
    """The interpolator the rows ``cdr_pi_*`` size, whether or not the clock recovery runs it (``cdr_pi_model``): the lane's power counts it."""
    cls = _topology(p, "cdr_pi_topology", PI_TOPOLOGIES)
    turn = float(p.value("slicer_interleave"))
    f_clk = float(p.value("f_b")) * 1e9 / turn
    tau = float(p.value("cdr_pi_tau_turn")) / f_clk
    device = _devices.equalizer_device(p, "cdr_pi", cls)
    if cls is CurrentSummingInterpolator:
        swing = float(p.value("cdr_pi_swing_v"))
        device.update(weights=str(p.value("cdr_pi_weights")), always_on=bool(p.value("cdr_pi_always_on")), v_star_v=float(p.value("cdr_pi_v_star_v")))
    else:
        swing = None                                     # rail to rail
        device["rise_s"] = tau                           # its input edges as slow as its output's
    return cls.from_response(InterpolatorResponse(int(round(float(p.value("cdr_pi_steps_per_ui")) * turn)), f_clk, tau, swing),
                             InterpolatorLoading(float(p.value("cdr_pi_loading_c_f"))), **device)


def clock_with(p, circuit: InterpolatorCircuit | None) -> tuple[dict, float]:
    """``(the clock recovery's interpolator fields, the sampling clock's random jitter in UI RMS)``: the step and ``rx_clock_rj_ui`` at the
    system level; with ``circuit``, its table, and the two jitters' root sum of squares (module notes)."""
    rj = float(p.value("rx_clock_rj_ui"))
    if circuit is None:
        return {"pi_steps_per_ui": float(p.value("cdr_pi_steps_per_ui"))}, rj
    own = float(circuit.performance().jitter_rms_s) * float(p.value("f_b")) * 1e9
    return {"interpolator": PhaseInterpolator.from_circuit(circuit, ui_per_turn=float(p.value("slicer_interleave")))}, math.hypot(rj, own)


def decision_power_of(link, p):
    """The power of the lane's decisions and clocks around its DFE's summer as built (:func:`~linkelf.system.receiver_power.decision_power`),
    on the receiver die's supply with the devices of ``rx_slicer_device_table``; None where the DFE is not at its circuit level. The interpolators
    are the rows' (:func:`sized_interpolator`), at the clock recovery's system level too.

    Raises
    ------
    UnrealizableResponse
        No comparator of these devices decides in ``rx_slicer_decision_ui`` within the load the summer is sized for, ``rx_dfe_loading_c_f``.
    """
    dfe = link.blocks["dfe"]
    if not (isinstance(dfe, AnalogDfe) and dfe.circuit is not None):
        return None
    vdd = float(p.value("die_vdd_v"))
    device = ClockedDevice.from_table(_devices.load(p.value("rx_slicer_device_table")), v_dd_v=vdd)
    plan = DecisionPowerPlan(slicer_noise_v=float(p.value("rx_slicer_noise_v")), decision_ui=float(p.value("rx_slicer_decision_ui")))
    return decision_power(float(p.value("f_b")) * 1e9, int(p.value("slicer_interleave")), device, summer_power_w=float(dfe.figures(supply_v=vdd)["power_w"].value),
                          interpolator=sized_interpolator(p), plan=plan, unrolled=bool(dfe.unrolled),
                          slice_load_max_f=float(p.value("rx_dfe_loading_c_f")))


def _rows(figs) -> dict:
    """A circuit's figures as plain data, ``{name: {"value", "unit", "origin"}}``."""
    return {n: {k: (list(v) if isinstance(v, (tuple, np.ndarray)) else v) for k, v in figs[n]._asdict().items() if k != "name"} for n in figs.names}


def stated_ffe_noise(p) -> float:
    """The Rx FFE's summer's stated noise at its output, V RMS: its density through its one pole."""
    return float(p.value("rx_ffe_summer_noise_v_per_rthz")) * math.sqrt(0.5 * math.pi * float(p.value("rx_ffe_summer_bandwidth_hz")))


def figures(link, p) -> dict:
    """The figures of the circuits in ``link`` at the taps it holds, by block (``"rx_ffe"``, ``"dfe"``, ``"cdr_pi"``), on the receiver
    die's supply; empty with none. Each holds its ``topology``, its ``power_w``, its noise at the slicer's side of its summer
    (``noise_rms_v``), the noise its system level states there (``stated_noise_rms_v``) and its own values as its block reports them; the
    interpolator's are one interpolator's, a clock phase's. ``"decisions"``, with the DFE's circuit, is the whole lane's decisions and clocks
    (:func:`decision_power_of`), the summers and the interpolators of every slice in it, or the reason these devices refuse it. ``power_fj_per_bit`` is the power over the lane's bit rate."""
    vdd, out = float(p.value("die_vdd_v")), {}
    ffe = link.blocks.get("rx_ffe")
    if isinstance(ffe, AnalogFfe) and ffe.circuit is not None:
        out["rx_ffe"] = {"topology": type(ffe.circuit).__name__, "figures": _rows(ffe.figures()),
                         "power_parts_w": {k: float(v) for k, v in ffe.circuit.power_w(ffe.realized_taps()).items()}}
        out["rx_ffe"]["power_w"] = float(sum(out["rx_ffe"]["power_parts_w"].values()))
        out["rx_ffe"]["noise_rms_v"] = float(ffe.figures()["noise_rms_v"].value)
        out["rx_ffe"]["stated_noise_rms_v"] = stated_ffe_noise(p)
        if isinstance(ffe.circuit, LcLineFfe):
            c = ffe.circuit
            out["rx_ffe"]["line_drive_estimate_w"] = float(c.v_star_v * (1.0 / c.z0_ohm + 1.0 / c.input_ohm) * vdd)
    dfe = link.blocks["dfe"]
    if isinstance(dfe, AnalogDfe) and dfe.circuit is not None:
        fig = dfe.figures(supply_v=vdd)
        out["dfe"] = {"topology": type(dfe.circuit).__name__, "figures": _rows(fig),
                      "power_w": float(fig["power_w"].value), "noise_rms_v": float(dfe.noise_in_run_v),
                      "stated_noise_rms_v": float(p.value("rx_dfe_summer_noise_rms_v"))}
    c = interpolator_circuit(p)
    if c is not None:
        out["cdr_pi"] = {"topology": type(c).__name__, **{k: (bool(v) if isinstance(v, (bool, np.bool_)) else float(v))
                                                         for k, v in c.performance()._asdict().items()}}
        out["cdr_pi"]["sampling_rj_ui"] = clock_with(p, c)[1]
    try:
        whole = decision_power_of(link, p)
    except (UnrealizableResponse, MissingFigureError) as e:                    # the simulated circuits' figures stand without it
        whole, out["decisions"] = None, {"refused": str(e)}
    if whole is not None:
        out["decisions"] = {"power_w": float(whole.power_w), "parts_w": {r.part: float(r.power_w) for r in whole.rows}, "counts": {r.part: r.count for r in whole.rows},
                            "slice_load_f": float(whole.slice_load_f), "interpolator_scale": float(whole.interpolator_scale), "decision_ui": float(whole.data_slicer.decision_time_s * float(p.value("f_b")) * 1e9),
                            "feedback_delay_ui": float(dfe.feedback_delay_ui)}
    for v in (x for x in out.values() if "power_w" in x):
        v["power_fj_per_bit"] = v["power_w"] / (float(p.value("f_b")) * 1e9) * 1e15       # two levels, a bit a UI
    return out
