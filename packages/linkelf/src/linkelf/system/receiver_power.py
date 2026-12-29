"""What a receiver's decisions and their clocks cost, part by part.

A decision feedback equalizer's summer and a phase interpolator's core are what the noise and the settling are simulated from, and a small
part of the power. :func:`decision_power` counts the rest for one lane of an M-way interleaved receiver, each part from its own circuit
(:mod:`~linkelf.core.signal.analog.decision_circuit`) or a stated count:

- a summer a slice, M of them, each the simulated one on its own load;
- the data comparators, M, decided in ``decision_ui``, or 2 M with a loop-unrolled first tap and a cell a slice to choose between them, decided as
  the edge comparators, M, are: within ``evaluate_share`` of the half cycle a slice's clock evaluates in; each slice's data and edge comparators and its wire are what its summer drives (``slice_load_f``);
- a latch and a retiming flop a comparator, ``cells`` of them;
- the clocks: the interpolators, one a differential phase, M with the edges, each scaled up (its impedance down, its phases as they were) where its
  converter loads it past what it was sized for; the buffers that hold the two quadrature clocks at their inputs;
  a level converter a differential phase, sized by the jitter it may add; and a chain a phase, 2 M of them, into the comparators' and the
  flops' clock gates and the wire;
- the clock recovery's logic as the capacitance it switches, and the bias circuits as a share of the static currents.

**It is an estimate at the plan's figures**, the converters' jitter above all, and a low one: every part just meets its figure at one corner, with
its wires as stated and no layout parasitics of its own, and these are **left out**: the clock's source and its distribution to the lane; duty-cycle and quadrature correction; the equalizers before the summer; the
demultiplexer and what follows it; the taps' adaptation and its comparators; the offsets' trimming; the regulators' loss.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from typing import NamedTuple

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.decision_circuit import ClockBuffer, ClockConverter, ClockedDevice, ClockTree, StrongArmSlicer

__all__ = ["DecisionPowerPlan", "PowerRow", "DecisionPower", "decision_power"]


#: the plan's figures that may be 0: a part left out
_MAY_BE_ZERO = ("logic_c_f", "bias_share", "slice_wire_f", "clock_wire_f", "quadrature_wire_f", "converter_wire_f")


@dataclass(frozen=True)
class DecisionPowerPlan:
    """What the circuits do not say: counts, wires and budgets, each an assumption to be set from a design.

    Parameters
    ----------
    slicer_noise_v : float
        Each comparator's input noise, V RMS, at most.
    slicer_input_v : float
        The input it must decide in time, V.
    decision_ui : float
        A data comparator's time from its clock's edge to a decision, UI.
    tap_drive_v : float
        The differential output that counts as a decision for a tap's pair, V.
    slicer_load_f : float
        Each comparator output's load, F.
    slice_wire_f : float
        The summing node's wire a slice, a side, F.
    clock_wire_f : float
        Each phase's wire from its converter to its comparators, F.
    quadrature_wire_f : float
        Each side of each quadrature clock's wire to the interpolators, F.
    converter_wire_f : float
        Each leg's wire from an interpolator to its converter, F.
    converter_jitter_ui : float
        What a level converter may add, UI RMS.
    cell_c_f, cell_clock_c_f : float
        A latch's or a flop's switched data capacitance (at one transition in two cycles) and its clock's gates, F.
    logic_c_f : float
        What the clock recovery's logic switches a cycle of the slices' clock, F: 0.3 pF, about 0.4 of what a published 65 nm quarter-rate
        receiver's draws (10 mW at 10 GHz and 1.2 V: X. Zheng et al., "A 40-Gb/s Quarter-Rate SerDes Transmitter and Receiver Chipset in
        65-nm CMOS", IEEE JSSC 2017, Figure 22).
    evaluate_share : float
        The share of half a slice's cycle a comparator may take to decide; the rest is its latch's.
    bias_share : float
        The bias circuits' current over the static currents they set.
    """

    slicer_noise_v: float = 1e-3
    slicer_input_v: float = 20e-3
    decision_ui: float = 0.65
    tap_drive_v: float = 0.4
    slicer_load_f: float = 4e-15
    slice_wire_f: float = 5e-15
    clock_wire_f: float = 20e-15
    quadrature_wire_f: float = 40e-15
    converter_wire_f: float = 3e-15
    converter_jitter_ui: float = 0.003
    cell_c_f: float = 6e-15
    cell_clock_c_f: float = 2e-15
    logic_c_f: float = 300e-15
    evaluate_share: float = 0.8
    bias_share: float = 0.1

    def __post_init__(self):
        for f in dataclasses.fields(self):
            v = getattr(self, f.name)
            if not (math.isfinite(float(v)) and float(v) >= 0) or (f.name not in _MAY_BE_ZERO and not float(v) > 0):
                raise ValueError(f"{f.name}={v!r}")


class PowerRow(NamedTuple):
    """One part: what it is, how many, each one's power and all of them's, W."""

    part: str
    count: int
    each_w: float
    power_w: float
    static: bool


class DecisionPower(NamedTuple):
    """:func:`decision_power`'s answer.

    Attributes
    ----------
    rows : tuple of PowerRow
    power_w, j_per_bit : float
    slice_load_f : float
        What a slice's summer drives a side beside its own drains, F.
    interpolator_scale : float
        How much larger each interpolator is than the one given, for its converter's load; 1 with none.
    data_slicer, edge_slicer : StrongArmSlicer
    """

    rows: tuple
    power_w: float
    j_per_bit: float
    slice_load_f: float
    interpolator_scale: float
    data_slicer: StrongArmSlicer
    edge_slicer: StrongArmSlicer | None

    def table(self) -> str:
        """The rows as text."""
        f_b = self.power_w / self.j_per_bit
        lines = [f"{'part':<34}{'count':>6}{'each, mW':>11}{'mW':>8}{'fJ/bit':>9}"]
        lines += [f"{r.part:<34}{r.count:>6}{r.each_w * 1e3:>11.3f}{r.power_w * 1e3:>8.2f}{r.power_w / f_b * 1e15:>9.1f}" for r in self.rows]
        return "\n".join([*lines, f"{'total':<34}{'':>6}{'':>11}{self.power_w * 1e3:>8.2f}{self.j_per_bit * 1e15:>9.1f}"])


def decision_power(f_b_hz: float, slices: int, device: ClockedDevice, *, summer_power_w: float, interpolator=None, plan: DecisionPowerPlan | None = None,
                   unrolled: bool = False, edges: bool = True, slice_load_max_f: float = math.inf) -> DecisionPower:
    """The power of one lane's decisions and clocks (module notes).

    Parameters
    ----------
    f_b_hz : float
        The bit rate of a two-level lane, which is its symbol rate, Hz.
    slices : int
        M, the interleaved slices, each clocked at ``f_b_hz`` / M.
    device : ClockedDevice
    summer_power_w : float
        One slice's summer with its taps, W; 0 for none.
    interpolator : InterpolatorCircuit, optional
        One interpolator at the slices' clock; None: the phases are given and none is counted, with the converters fed at
        ``plan.tap_drive_v``.
    plan : DecisionPowerPlan, optional
    unrolled : bool, default False
        A loop-unrolled first tap: two data comparators a slice, with the half cycle to decide.
    edges : bool, default True
        Edge comparators and their phases, as a bang-bang clock recovery takes.
    slice_load_max_f : float, default infinite
        The most a slice's summer may drive a side: what it was sized for, F.

    Returns
    -------
    DecisionPower

    Raises
    ------
    UnrealizableResponse
        A circuit these devices cannot build: its own reason.
    ValueError
        A value out of its range, or an interpolator at another clock.

    Examples
    --------
    >>> from linkelf.devices import load_device_table
    >>> d = ClockedDevice.from_table(load_device_table("example_finfet"))
    >>> r = decision_power(53.125e9, 4, d, summer_power_w=1.4e-3)
    >>> [x.part for x in r.rows][:3], r.power_w > 3 * r.rows[0].power_w
    (['summers', 'data slicers', 'edge slicers'], True)
    """
    p = plan or DecisionPowerPlan()
    f_b, m = float(f_b_hz), int(slices)
    if not (math.isfinite(f_b) and f_b > 0) or m < 1 or m != slices or not float(summer_power_w) >= 0:
        raise ValueError(f"f_b_hz={f_b_hz!r}, slices={slices!r}, summer_power_w={summer_power_w!r}")
    f, ui, v = f_b / m, 1 / f_b, device.v_dd_v
    window = p.evaluate_share * m / 2
    if not unrolled and p.decision_ui > window:
        raise UnrealizableResponse(f"a direct first tap's comparator has {window:.3g} UI of its {m}-way clock's half cycle, not the {p.decision_ui:.3g} asked: more slices")
    size = lambda t, end, most=math.inf: StrongArmSlicer.from_response(p.slicer_noise_v, t, p.slicer_load_f, f, device, decide_v=p.slicer_input_v, decision_v=end, c_in_max_f=most)       # noqa: E731
    edge = size(window * ui, v) if edges else None
    n_data = m * (2 if unrolled else 1)
    left = float(slice_load_max_f) - p.slice_wire_f - (edge.c_in_f if edges else 0.0)
    if left <= 0:
        raise UnrealizableResponse(f"a slice's wire and edge comparator take the {float(slice_load_max_f) * 1e15:.3g} fF its summer may drive: a larger load, or less wire")
    data = size((window if unrolled else p.decision_ui) * ui, v if unrolled else min(p.tap_drive_v, v), left / (n_data // m))
    phases, pairs = m * (2 if edges else 1), max(1, m * (2 if edges else 1) // 2)
    cells = 2 * (n_data + (m if edges else 0)) + (m if unrolled else 0)
    load = p.clock_wire_f + (n_data * data.c_clk_f + (m * edge.c_clk_f if edges else 0.0) + cells * p.cell_clock_c_f) / phases
    tree = ClockTree(f, load, device)
    if interpolator is None:
        amplitude = min(p.tap_drive_v, v)
    else:
        if not math.isclose(float(interpolator.response.f_clk_hz), f, rel_tol=1e-9):
            raise ValueError(f"the interpolator's clock is {float(interpolator.response.f_clk_hz) / 1e9:.6g} GHz and the slices' {f / 1e9:.6g} GHz")
        q = interpolator.performance()
        amplitude = min(float(q.amplitude_min_v), v)
    convert = ClockConverter(f, p.converter_jitter_ui * ui, amplitude, tree.c_in_f, device)
    own = quad = 0.0
    scale = 1.0
    if interpolator is not None:
        scale = max(1.0, (convert.c_in_f + p.converter_wire_f) / float(interpolator.c_l_f))
        own = scale * float(q.power_w)
        if hasattr(interpolator, "input_load_f"):                                                                    # inverters: its phases full swing
            quad = interpolator.phases * ClockTree(f, p.quadrature_wire_f + pairs * scale * float(interpolator.input_load_f), device).power_w / 2
        else:
            gate = 2 * scale * float(interpolator.i_t_a) / (float(interpolator.v_star_v) * float(interpolator.omega_t_rad_per_s))
            quad = ClockBuffer(f, float(interpolator.v_in_v), p.quadrature_wire_f + pairs * gate, device).power_w
    rows = [("summers", m, float(summer_power_w), True), ("data slicers", n_data, data.power_w, False)]
    if edges:
        rows.append(("edge slicers", m, edge.power_w, False))
    rows += [("latches and flops", cells, 0.5 * p.cell_c_f * v * v * f, False), ("clock trees", phases, tree.power_w, False),
             ("level converters", pairs, convert.power_w, True)]
    if interpolator is not None:
        rows += [("phase interpolators", pairs, own, True), ("quadrature clock buffers", 2, quad, True)]
    rows.append(("clock recovery logic", 1, p.logic_c_f * v * v * f, False))
    rows = [PowerRow(a, n, e, n * e, s) for a, n, e, s in rows if n * e > 0]
    static = sum(r.power_w for r in rows if r.static)
    if p.bias_share and static:
        rows.append(PowerRow("bias circuits", 1, p.bias_share * static, p.bias_share * static, True))
    total = sum(r.power_w for r in rows)
    return DecisionPower(tuple(rows), total, total / f_b, p.slice_wire_f + (n_data // m) * data.c_in_f + (edge.c_in_f if edges else 0.0), scale, data, edge)
