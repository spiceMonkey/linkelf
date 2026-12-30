"""Basic analog blocks: first versions, meant to be refined later.

Each block is the simplest honest model of what it names, and its docstring says what is left out
under "Not modelled". Each runs as a discrete filter on the engine grid
(:class:`~linkelf.blocks.linear.RationalFilter`, bilinear transform), so its linear view is the
frequency response of its process view.

- :class:`Tia`: transimpedance amplifier, current in, voltage out: a gain and one pole, or a shunt-feedback circuit
  (:meth:`Tia.from_shunt_feedback`); its own noise declared, in one of three forms;
- :class:`TxDriver`: transmitter output stage, a gain and one pole (or a Bessel-Thomson response), with an optional level mismatch;
  its own noise, input- or output-referred, which it draws itself (the driver half);
- :class:`DriverFfe`: the Tx FFE in the driver, an analog FIR of segment groups at its system level:
  its weights (continuous, normalized to the peak, or whole segments), each tap's skew and own jitter, the output node's pole;
  a :class:`~linkelf.blocks.transmitter.PamTransmitter`'s ``ffe``, its defaults a :class:`~linkelf.blocks.tx_dsp.TxFfe` to the bit;
- :class:`Ctle`: the CTLE family of :func:`~linkelf.core.signal.analog.filters.ctle_zpk` with its settings as knobs; or a CTLE built from
  its circuit, a source-degenerated differential pair, a passive RC network or a cascade of pairs (:meth:`Ctle.from_source_degenerated`,
  :meth:`Ctle.from_passive_rc`), with the pair's large-signal current; its own noise in the three forms,
  which it draws itself.

Each can instead be built from a measurement, with ``sparams=``: it then offers a two-port view, and with
``ports=4`` a four-port view, and joins the adjacent network section
(:class:`~linkelf.blocks.network.SparamsOption`).

:class:`TiaNoiseDoubleCountWarning` says where a TIA's noise may be counted twice, :class:`CtleNoiseDoubleCountWarning`
where a CTLE's may, :class:`TxFrontEndDoubleCountWarning` where a transmitter's front end may be.
"""

from __future__ import annotations

import copy
import dataclasses
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.noise.streams import noise_read, noise_source_stream
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.operators.filters import Zpk, allpole_zpk, bessel_thomson_3db_zpk, sos_chunk, zpk_response
from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.signal.analog.circuit_contract import (Figure, LinearPath, OutputCurvePath, SampleGrid,
                                                         UnrealizableResponse)
from linkelf.core.signal.analog.ctle_circuit import PassiveRcCtle, SourceDegeneratedCtle
from linkelf.core.signal.analog.ctle_contract import CtleCircuit, CtleFigures, CtleLoading
from linkelf.core.signal.analog.driver_circuit import QuotedLoad
from linkelf.core.signal.analog.driver_ffe_contract import DriverFfeCircuit, DriverFfeFigures, DriverFfeLoading, DriverFfeResponse
from linkelf.core.signal.analog.tia_circuit import (GainStages, OutputBuffer, QuotedSource, ShuntFeedbackTia,
                                                    natural_frequency_for_bandwidth, q_for_peaking)
from linkelf.core.signal.analog.tia_contract import TiaCircuit, TiaFigures, TiaLoading, TiaResponse
from linkelf.core.signal.ams.driver_ffe import (DriverWeights, SwingShare, driver_ffe_basis, driver_ffe_response, driver_weights,
                                                pole_sos, pole_tail_samples, swing_share)
from linkelf.core.signal.dsp.taps import fir_stream, pam_symbol_power
from linkelf.core.operators.sampled_filters import discretize_zpk, sos_df2_chunk, sos_df2_switch, sos_response
from linkelf.core.signal.sources.stimulus import hold_upsample, rlm_levels, symbol_levels
from linkelf.core.types import Chunk, NoiseSource, SettingUpdate, TimeBase, same_quantity
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult, _curved
from linkelf.blocks.linear import RationalFilter, _same_kind
from linkelf.blocks.network import SparamsOption
from linkelf.blocks.stages import Filter, Source, Stage, TransferCurve
from linkelf.blocks.tx_dsp import TxFfe
from linkelf.warn import _warn_outside, LevelDoubleCountWarning, LinkElfWarning, NotFromCircuitWarning, TableRangeWarning

__all__ = ["Tia", "TIA_DISCRETIZATIONS", "TiaNoiseDoubleCountWarning", "TxDriver", "SwitchingDriver", "LaserDriver", "DriverFfe", "StatedDriverFfe", "CtleStage", "Ctle", "CTLE_DISCRETIZATIONS", "CtleNoiseDoubleCountWarning",
           "CtleNonlinearityDoubleCountWarning", "CtleOverloadWarning", "StatedFigures", "TxFrontEndDoubleCountWarning"]


class TiaNoiseDoubleCountWarning(LevelDoubleCountWarning):
    """A :class:`Tia`'s own noise given twice: two of its forms on one block that describe the same amplifier (a flat
    input-referred density, an input-referred spectrum, an output-referred spectrum on a TIA with no circuit, or its circuit's),
    raised when the block is built; or a form on the block beside a voltage noise of another source declared at its output node,
    raised where :func:`~linkelf.blocks.noise.place_noise` places them. Every form given is placed once and added, so the same noise
    may be counted twice: keep one. An output-referred spectrum beside a circuit is not warned: it is what lies outside the
    circuit's loop, an output buffer's noise. A warning only; nothing is refused and no value changes."""


class CtleNoiseDoubleCountWarning(LevelDoubleCountWarning):
    """A :class:`Ctle`'s own noise given twice: two of its forms on one block that describe the same amplifier (a flat
    input-referred density, an input-referred spectrum, an output-referred spectrum or sources in its ``noise`` on a CTLE with no
    circuit, or its circuit's), raised when the block is built. The block draws every form given and adds them, so the same noise may
    be counted twice: keep one. An output-referred spectrum beside a circuit is not warned: it is what lies outside the circuit, an
    output buffer's noise; nor is a stated form a circuit took over (:meth:`Ctle.with_circuit`), which is compared, not drawn.
    A warning only; nothing is refused and no value changes."""


class CtleNonlinearityDoubleCountWarning(LevelDoubleCountWarning):
    """A :class:`Ctle`'s nonlinearity given twice: a ``transfer_curve`` on its output beside its
    circuit's own large-signal law (a pair's tail current, ``circuit_compression`` on), raised when the block is built. Both run, the
    law in the circuit's loop and the curve after the filter, so the same compression may be counted twice: keep one, or declare the
    curve to lie outside the circuit (``curve_outside_circuit=True``, an output buffer's), which is then not warned of. A stated curve
    a circuit took over (:meth:`Ctle.with_circuit`) is compared, not run, and is not warned of. A warning only; nothing is refused and
    no value changes."""


class CtleOverloadWarning(LinkElfWarning):
    """A :class:`Ctle`'s input swing past its input 1 dB compression point: raised by a design's run where the
    largest swing a short noisy run puts at the CTLE's input reaches the lowest input 1 dB point of its circuit at the setting (its
    own, or the circuit its design's rows name one row away). Where it is raised a run at the system level, which does not compress,
    reads the eye open wider than the circuit would; the run's ``ctle_overload`` holds the figures. A warning only; no value
    changes."""


class TxFrontEndDoubleCountWarning(LevelDoubleCountWarning):
    """A transmitter's front end given in two places, so the same noise, edge or capacitance may be counted twice (either level, never both). A :class:`~linkelf.warn.LevelDoubleCountWarning`, so the
    filter that reaches every block's double count reaches it too. Raised for each of these pairings:

    - two forms of a :class:`TxDriver`'s own noise on the one block (two of ``noise_v_per_rthz``, ``noise_input_v2_per_hz``,
      ``noise_output_v2_per_hz`` and ``noise``), when it is built: each is drawn and added;
    - a :class:`~linkelf.blocks.transmitter.PamTransmitter` with a noise per symbol (``noise_rms_v`` or ``snr_tx_db``) followed directly
      by a :class:`TxDriver` with noise of its own, when the link is built: a driver right after the transmitter, with no block between,
      is the transmitter's own output stage, and the noise per symbol is that stage's noise stated at the higher level, so the two are
      one noise given twice. Keep one. A driver behind a channel (a separate chip) is not warned;
    - the transmitter's own edge (``PamTransmitter.edge``, not the ideal hold) and a port's edge
      (:class:`~linkelf.blocks.network.TxPort` ``edge``: a port in the lane, a network section's source or a block's output port) on one
      lane, when the link is built: both act on the waveform. The transmitter's edge lives on the transmitter; a port's edge is a sheet's
      reference link's, whose transmitter holds none. A tolerance builder's test link given a ``transmitter=`` with
      its own edge meets its COM link's die port this way;
    - the transmitter's own edge followed directly by a :class:`TxDriver`'s response: a driver right after the transmitter is its own
      output stage (a DSP's driver), whose response already holds the stage's edge, a DAC's response among it, so the two stack.
      Keep one;
    - a transmitter whose :class:`DriverFfe` holds its output node's pole (``pole_hz``) followed directly by a :class:`TxDriver`'s
      response: the driver right after it is that output stage, whose response already holds the node's pole.
      Keep one;
    - a transmitter's noise per symbol (``snr_tx_db``, ``noise_rms_v``) beside the noise of its :class:`DriverFfe`'s circuit:
      a transmitter's total holds its driver's. Keep one;
    - a :class:`DriverFfe`'s circuit, built on its pad's capacitance and matched to its line (``loading``), beside a capacitance on the port or
      on the first shunt element right after its transmitter (the pad counted twice), or driving a port of another resistance;
    - a :class:`TxDriver` whose figures were quoted with its own output capacitance on its pad (``quoted_load`` with ``holds_c_out``,
      :class:`~linkelf.core.signal.analog.driver_circuit.QuotedLoad`) beside a capacitance on its output port (its ``output_port``, a
      :class:`~linkelf.blocks.network.TxPort` right after it, or the source of the section after it) or on the first shunt element of
      the piece after it (a :class:`~linkelf.blocks.network.PackageNetwork`'s die pad, a shunt capacitance): C_out counted twice, the
      twin of a TIA's quoted source; and a ``quoted_load`` whose resistance is not its port's: the response taken at
      another load than it was quoted into.

    A warning only; nothing is refused and no value changes. A link says each text once however often it is built again on the way to
    a run, as :class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning` does."""


#: frames a block's warning skips, so that it points at the line outside the package that built the block
_SKIP_FRAMES = (os.path.join(str(Path(__file__).parents[1]), ""), os.path.splitext(dataclasses.__file__)[0])


def _single_pole(gain, bandwidth_hz, timebase: TimeBase) -> Zpk:
    """gain / (1 + s / w_p), w_p = 2 pi ``bandwidth_hz``, which must lie below the grid's Nyquist frequency."""
    if not 0 < bandwidth_hz < 0.5 / timebase.dt_s:
        raise ValueError(f"bandwidth_hz must be between 0 and fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    pole = allpole_zpk((1.0, 1.0), bandwidth_hz)
    return pole._replace(gain=float(gain) * pole.gain)


#: values of :attr:`Tia.discretization`
TIA_DISCRETIZATIONS = ("bilinear", "matched")

#: a driver's response forms (:class:`TxDriver`'s ``response``)
_DRIVER_RESPONSES = ("pole", "bessel-thomson")


def _driver_response(gain, bandwidth_hz, timebase: TimeBase, response: str, order: int) -> Zpk:
    """A driver's analog response at its -3 dB ``bandwidth_hz``: one pole, or a Bessel-Thomson of ``order``."""
    if response == "pole":
        return _single_pole(gain, bandwidth_hz, timebase)
    if not 0 < bandwidth_hz < 0.5 / timebase.dt_s:
        raise ValueError(f"bandwidth_hz must be between 0 and fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    bt = bessel_thomson_3db_zpk(bandwidth_hz, int(order))
    return bt._replace(gain=float(gain) * bt.gain)


def _spectrum(name: str, what: str, value) -> NS.Psd | None:
    """A TIA's noise spectrum as a :class:`~linkelf.core.noise.declarations.Psd`: one given, a table ``(f_hz, density)`` or a
    callable ``density(f_hz)``; None stays None."""
    if value is None or isinstance(value, NS.Psd):
        return value
    if callable(value):
        return NS.Psd(fn=value)
    try:
        f, s = (np.asarray(a, dtype=float) for a in value)
    except (TypeError, ValueError):
        raise ValueError(f"{name}: {what} is a Psd, a table (f_hz, density) or a callable, not {value!r}") from None
    if f.ndim != 1 or f.shape != s.shape or f.size < 2 or np.any(np.diff(f) <= 0) or np.any(s < 0) or f[0] < 0:
        raise ValueError(f"{name}: {what} as a table is two arrays of one shape, its frequencies rising from 0 or more and its "
                         "densities not below 0")
    return NS.Psd(f, s)


def _values(psd: NS.Psd, f_hz) -> np.ndarray:
    """A :class:`~linkelf.core.noise.declarations.Psd`'s densities on ``f_hz``, as a declaration of it reads them."""
    decl = NS.NoiseDeclaration("_", "voltage", psd, NS.Node("_", "output"))
    return NS.density(decl, f_hz, math.inf).psd


def _warn_noise_tables(block, before=None) -> None:
    """Warn of a noise table of a block that draws its own noise (``noise_input_v2_per_hz``, ``noise_output_v2_per_hz``) that ends
    inside the band, where it falls to 0 (:func:`~linkelf.core.noise.declarations.noise_table_note`, rule 4); once: not
    again on a copy with the same table."""
    for what in ("noise_input_v2_per_hz", "noise_output_v2_per_hz"):
        value = getattr(block, what)
        if value is None or getattr(before, what, None) is value:
            continue
        text = NS.noise_table_note(f"{block.name}.{what}", _spectrum(block.name, what, value), 0.5 / block.timebase.dt_s)
        if text is not None:
            _warn_outside(text, TableRangeWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)


@dataclass(frozen=True)
class _SumDensity:
    """A density ``flat`` plus each of ``parts`` (Psds, read as a declaration reads them): a TIA's forms summed into one source.
    A module-level class, not a closure, so a declaration that holds it pickles (spawn-safe)."""

    flat: float
    parts: tuple

    def __call__(self, f_hz) -> np.ndarray:
        f_hz = np.asarray(f_hz, dtype=float)
        return self.flat + sum((_values(p, f_hz) for p in self.parts), np.zeros(f_hz.shape))


@dataclass(frozen=True)
class _CircuitOutputDensity:
    """A circuit's noise at the block's output: its input-referred density at f through the block's sampled Z_T at f, abs(Z_T)^2 from
    the block's second-order sections ``sos`` at the rate ``fs_hz``. Picklable (spawn-safe)."""

    circuit: TiaCircuit
    sos: object
    fs_hz: float

    def __call__(self, f_hz) -> np.ndarray:
        f_hz = np.asarray(f_hz, dtype=float)
        return self.circuit.input_density(f_hz) * np.abs(sos_response(self.sos, f_hz, self.fs_hz)) ** 2


@dataclass(frozen=True)
class _PinDensity:
    """A pin-form circuit TIA's noise at the block's output with what its pin sees: the circuit's own
    sources as node currents (when ``own``) and the front end's thermal noise (at ``front_end_temperature_k``, by Bosma's noise
    waves), times abs(share)^2 into the pin, through the block's sampled transfer (``sos`` at ``fs_hz``, the loop's Z_T,pin and the
    buffer). ``source``: what the pin sees looking back (a section's source side), None for an ideal current source. Picklable."""

    circuit: TiaCircuit
    source: object
    sos: object
    fs_hz: float
    own: bool
    front_end_temperature_k: float

    def __call__(self, f_hz) -> np.ndarray:
        f = np.asarray(f_hz, dtype=float)
        z_s = None if self.source is None else self.source.impedance(f)
        fe = (self.source.noise_current(f, self.front_end_temperature_k)
              if self.source is not None and self.front_end_temperature_k > 0 else np.zeros(f.shape))
        pin = self.circuit.pin_noise(f, z_s, front_end_a2_per_hz=fe)
        node = (sum(pin.node.values()) if self.own else 0.0) + pin.front_end
        return node * np.abs(pin.share) ** 2 * np.abs(sos_response(self.sos, f, self.fs_hz)) ** 2


@dataclass(frozen=True)
class _BufferDensity:
    """An output buffer's own noise at the block's output, e_n^2 abs(G H_b)^2 sampled (``sos`` at ``fs_hz``). Picklable."""

    e2: float
    sos: object
    fs_hz: float

    def __call__(self, f_hz) -> np.ndarray:
        f = np.asarray(f_hz, dtype=float)
        return self.e2 * np.abs(sos_response(self.sos, f, self.fs_hz)) ** 2


def _second_order(gain, bandwidth_hz, q: float, timebase: TimeBase) -> Zpk:
    """gain w0^2 / (s^2 + (w0 / Q) s + w0^2) whose -3 dB frequency is ``bandwidth_hz``, its poles below the grid's
    Nyquist frequency."""
    if not 0 < bandwidth_hz < 0.5 / timebase.dt_s:
        raise ValueError(f"bandwidth_hz must be between 0 and fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    f0 = natural_frequency_for_bandwidth(bandwidth_hz, q)
    if not f0 < 0.5 / timebase.dt_s:
        raise ValueError(f"the response's natural frequency {f0:g} Hz must lie below fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    pole = allpole_zpk((1.0, 1.0 / q, 1.0), f0)
    return pole._replace(gain=float(gain) * pole.gain)


def _noise_bandwidth_ratio(q: float | None, bandwidth_hz: float) -> float:
    """B_N / BW_3dB of a response normalized to its DC gain: pi / 2 through one pole (``q`` None), pi Q f0 / (2 BW) through the
    second order (form 1's convention)."""
    if q is None:
        return math.pi / 2
    return math.pi * q * natural_frequency_for_bandwidth(bandwidth_hz, q) / (2 * bandwidth_hz)


def _product(a: Zpk, b: Zpk) -> Zpk:
    """Two responses in cascade as one zeros-poles-gain."""
    return Zpk(np.concatenate([a.zeros_rad_s, b.zeros_rad_s]), np.concatenate([a.poles_rad_s, b.poles_rad_s]), a.gain * b.gain)


@dataclass
class Tia(SparamsOption):
    """Transimpedance amplifier, current in, voltage out: a gain ``z_t_ohm`` and one pole or a second-order response, a circuit, or a
    measurement.

    Z_T(s) = z_t_ohm / (1 + s / (2 pi bandwidth_hz)), in V/A; with ``q`` or ``peaking_db``, the second-order
    z_t_ohm w0^2 / (s^2 + (w0 / Q) s + w0^2) whose -3 dB frequency is ``bandwidth_hz``; or, built from its circuit
    (:meth:`with_circuit`, :meth:`from_response`, :meth:`from_shunt_feedback`), the circuit's Z_T(s), any
    topology of the contract (:class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`; the package's
    :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`); or, with ``sparams``, its measured two-port.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    z_t_ohm : float
        Transimpedance at DC, in ohms (V/A). None with ``circuit`` or ``sparams``.
    bandwidth_hz : float or None
        The pole, the -3 dB frequency of the analog response. None: no pole, a flat transimpedance, as the O/E converter
        of a reference receiver whose response a filter after it gives (:mod:`linkelf.system.tdecq`), and with ``circuit`` or
        ``sparams``.
    noise_a_per_rthz : float, default 0
        Form 1 of its noise: an input-referred current noise spectral density in A/sqrt(Hz), flat: noise_a_per_rthz^2 at every
        frequency, through the TIA's transfer. Not the averaged density a data sheet often quotes (Notes, "form 1's convention";
        give that as ``averaged_noise_a_per_rthz``).
    sparams : path or two-port block, optional
        A measurement of the block. It then offers the two-port view and only that one, joins the adjacent
        section, and needs neither ``z_t_ohm`` nor ``bandwidth_hz`` (:class:`~linkelf.blocks.network.SparamsOption`).
        A measured TIA has wave ports: what drives it is a section's source, in V or in A.
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    input_port : RxPort, optional
        The input a section ending at this block sees, normally with ``sense="current"``. Used only when a section
        ends here.
    noise_input_a2_per_hz : Psd, table or callable, optional, keyword only
        Form 2: an input-referred current spectrum, one-sided, A^2/Hz: a
        :class:`~linkelf.core.noise.declarations.Psd`, a table ``(f_hz, density)`` (linear between its points, its first value below
        them and 0 above its last frequency), or a callable ``density(f_hz)``. Referred to the output through the TIA's own transfer.
    noise_output_v2_per_hz : Psd, table or callable, optional, keyword only
        Form 3: an output-referred voltage spectrum, one-sided, V^2/Hz, in the same forms, added at the TIA's output
        as given: a circuit's, given with that circuit's transfer. Beside ``circuit``, what lies outside the circuit's loop (an output
        buffer's noise), added to the circuit's own and not warned. Refused with ``sparams``, where the output is inside a section.
    circuit : TiaCircuit, optional, keyword only
        The circuit the TIA is built from, any topology of the contract (:meth:`with_circuit`, :meth:`from_response`,
        :meth:`from_shunt_feedback`): its Z_T is the block's transfer, for the signal and every
        input noise alike, and its noise, each source through its own transfer, is the block's form 3. ``z_t_ohm`` and
        ``bandwidth_hz`` are then None, and neither is a knob of the block (:meth:`~linkelf.blocks.base.Block.knobs`): a
        ``z_t_ohm`` or ``bandwidth_hz`` given with it is refused. Where the circuit has noise of its own, ``noise_a_per_rthz`` is
        not a knob either (one home for the noise).
    buffer : OutputBuffer or GainStages, optional, keyword only
        With ``circuit``: an output stage after its loop, a gain and a pole with its own noise
        (:class:`~linkelf.core.signal.analog.tia_circuit.OutputBuffer`), or several in a row
        (:class:`~linkelf.core.signal.analog.tia_circuit.GainStages`): the block's transfer is the loop's times it.
        Its pole bounds the loop's noise (at 1.5 times the quoted bandwidth by default in :meth:`from_response`, the
        loop solved under it); an averaged figure is calibrated through it.
    front_end_temperature_k : float, default 300, keyword only
        A circuit referred to its pin (:attr:`pin_form`): the temperature of the passive network its pin sees, whose thermal noise
        it adds at its pin (Bosma's noise waves); 0 leaves it out.
    quoted_source : QuotedSource, optional, keyword only
        The source its figures were quoted with (:class:`~linkelf.core.signal.analog.tia_circuit.QuotedSource`): a
        photodiode's capacitance at its pin and a bond. On a TIA that is not a circuit, a link that models a source before it says
        that source is counted twice (:class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`).
    averaged_noise_a_per_rthz : float, optional, keyword only
        A data sheet's averaged input-referred figure, A/sqrt(Hz), i_rms / sqrt(BW_3dB). With ``circuit``, with the source it was
        quoted with (``quoted_source``, required in the pin form; a circuit that holds its C_pd is its own): the circuit's e_n is
        calibrated to it through the whole response, the buffer's pole included, when the block is built (Notes, "a data sheet's
        averaged figure"); a knob in place of ``noise_a_per_rthz``, the circuit recalibrated when it moves; skipped with
        ``circuit_noise`` off. Without a circuit, a flat equivalent density by form 1's convention, the figure
        times sqrt(BW_3dB / B_N) of the block's own response (B_N = pi BW / 2 through one pole, pi Q f0 / 2 through the second
        order), so the RMS noise through that response is the figure's; it needs ``bandwidth_hz``. Refused beside a stated
        ``noise_a_per_rthz``.
    circuit_noise : bool, default True, keyword only
        The switch of its derived noise, read only with ``circuit``: False, the circuit's own sources and, in the pin
        form, the front end's thermal noise at its pin are not declared, so nothing of them is placed, drawn or computed, and a run is
        the same, to the bit, as with the same circuit at 0 K and its front end at 0 K. It switches the derived noise only: a stated
        figure or spectrum (forms 1 to 3) and an output buffer's stated noise are given apart from the circuit and stay; a stated
        figure the circuit took over (:meth:`with_circuit`, ``stated``) comes back into the run.
    q, peaking_db : float, optional, keyword only
        The system level's response shape, at most one, with ``bandwidth_hz``: Q above 0, or the peaking in dB
        above 0 (:func:`~linkelf.core.signal.analog.tia_circuit.q_for_peaking`). Neither: one pole, as before. None with ``circuit``
        or ``sparams``.
    loading : TiaLoading, optional, keyword only
        The loading: C_T, the summing node's capacitance, and its photodiode part
        (:class:`~linkelf.core.signal.analog.tia_contract.TiaLoading`). Required to attach a circuit (:meth:`with_circuit`).
    circuit_compression : bool, default True, keyword only
        The switch of the circuit's large-signal path, where its topology has one; no TIA topology has one yet,
        so a curve stays the stated one and, with this on, a circuit TIA with a curve warns that it is not the circuit's.
    noise_source : FigureSource or str, optional, keyword only
        Where the stated noise comes from.
    stated : StatedFigures, optional, keyword only
        The system level's figures a circuit took over (:meth:`with_circuit`): kept for comparison
        (:meth:`figures`), drawn only where the circuit does not model the property or its switch is off.
    discretization : {"bilinear", "matched"}, optional, keyword only
        How its response runs on the samples (:func:`~linkelf.core.operators.sampled_filters.discretize_zpk`, rule 7).
        ``"bilinear"``, the default, squeezes the whole analog band under half the sample rate, so a white noise through one pole
        loses power where nothing filters it after the TIA: 6.9 % for a pole at 0.75 f_b and 32 samples per UI, and below 0.1 %
        once a receiver's filter follows, as in every design here. ``"matched"`` keeps the analog pole's noise (within 0.2 % there),
        for a chain with no filter after the TIA; the signal comes about half a sample earlier.

    Attributes
    ----------
    source : object or None
        What its pin sees looking back, set by the link for a circuit referred to its pin at the end of a network section (its
        ``impedance(f_hz)`` per leg and ``noise_current(f_hz, temperature_k)``); None otherwise.
    filter : RationalFilter or None
        Its transfer on the grid: the gain and pole's, or the circuit's Z_T (Z_T,pin in the pin form) times its buffer; None for
        a measured TIA (``sparams``), whose transfer is its section's.
    noise : tuple
        Empty: the block carries no noise source of its own; its noise is the declaration :meth:`block_noise` gives (or
        :class:`~linkelf.core.noise.declarations.OwnNoise`), placed by ``configure``.

    Raises
    ------
    ValueError
        Neither ``z_t_ohm``, ``circuit`` nor ``sparams``; ``z_t_ohm``, ``bandwidth_hz``, ``q`` or ``peaking_db`` with ``circuit``;
        a ``circuit`` that is not a topology of the contract, or with ``sparams``; an output-referred spectrum with ``sparams``; a
        pole at or above the grid's Nyquist frequency; both ``q`` and ``peaking_db``, or either without ``bandwidth_hz``; a spectrum
        that is none of a Psd, a table or a callable; a buffer with no circuit; a circuit referred to its pin that holds a
        photodiode's capacitance; an averaged figure without a circuit and with no bandwidth, beside a stated figure, in the pin form without its quoted
        source, below what R_F and i_n alone average, with a 1/f corner or an output stage's noise, with a buffer's own noise and
        no pole on it (its white noise unbounded over the whole response), or, on a circuit
        that holds its photodiode's capacitance, with a quoted source that has a bond (N6).

    Warns
    -----
    TiaNoiseDoubleCountWarning
        Two forms of its noise on the one block (two of ``noise_a_per_rthz``, ``noise_input_a2_per_hz``,
        ``noise_output_v2_per_hz`` and the circuit's own; an output spectrum beside a circuit is an output buffer's and is not
        warned), when it is built: each is placed once and added, so the same noise may be counted twice. :func:`~linkelf.blocks.noise.place_noise` gives it too, where a form on the block sits beside a
        voltage noise of another source declared at its output node. And a circuit whose own noise values may count one noise twice
        (its topology's :meth:`~linkelf.core.signal.analog.tia_contract.TiaCircuit.noise_double_count`: a shunt-feedback circuit with
        both an input current noise and a gate current's shot noise).
    NotFromCircuitWarning
        With a circuit and ``circuit_compression`` on, a curve that is the stated one, not the circuit's (its topology models no
        large-signal law); with ``circuit_noise`` on, a stated noise on a circuit with no noise of its own. Once.

    Notes
    -----
    Process view: a ``"waveform"`` chunk of unit ``"A"`` in, unit ``"V"`` out; any other unit is an
    error, so a voltage cannot reach the input by mistake. It is noiseless: the noise is a declaration,
    which configure places as for every block, on the output of the TIA, and every engine then takes::

        configure(link, profile, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                  noise_options={"transfers": {tia.name: tia.transfer}})

    or, in a profile's ``noise``, :class:`~linkelf.core.noise.declarations.OwnNoise` (the block's own noise as the link holds the
    block, through its own transfer). Without that declaration the block's noise reaches no run, and every run says
    so in its warnings (a walk and a time-domain run): a noise set on a TIA of a link that ``configure``
    did not place is not simulated.

    **Referred to its pin** (:meth:`from_shunt_feedback` with ``port``): its input port is the circuit's
    Z_in(f), its transfer Z_T,pin times the buffer, from the current into its pin. A section before it (the photodiode's port, bond
    wires, pads, packages, their files) ends in what the circuit presents, so the photocurrent reaches the pin with every reflection;
    the link gives the block what its pin sees (:attr:`source`), and its own noise is the circuit's with that source impedance, the
    amplifier's input voltage noise correlated through it (:func:`~linkelf.core.noise.devices.tia_pin_noise`), with the source side's
    thermal noise at ``front_end_temperature_k``. A stated figure (``noise_a_per_rthz``, the circuit then noiseless) is a current
    into its pin, with no source dependence.

    **A data sheet's averaged figure** (``averaged_noise_a_per_rthz``): the circuit
    calibrated, not a flat density. Its amplifier's e_n is set, each time the block is built, so that the circuit's averaged input
    noise with the source the figure was quoted with (``quoted_source``) is the stated figure, R_F's thermal noise and i_n kept
    (:func:`~linkelf.core.noise.devices.tia_e_n_for_averaged_noise`). The averaging is the textbook's: the output
    noise's RMS over the whole response (the circuit with its quoted source and its output buffer, every frequency; the buffer's
    pole bounds it), divided by the midband transimpedance and by the square root of the whole response's -3 dB
    bandwidth (:func:`~linkelf.core.noise.devices.tia_averaged_noise`). With no pole on its buffer the loop alone is averaged (the earlier form). With the link's own front end the
    same circuit then gives what that front end makes of its sources: e_n through the source impedance its pin sees, R_F's noise
    through its own transfer, so the spectrum as run is the circuit's, not flat.

    **Its own noise, three forms**. The combined noise at the output is the optical noise that reaches it as a current
    at its input (a laser's RIN and a photodiode's shot noise, which pass the TIA's transfer as the signal does), plus the TIA's own
    noise in the form given:

    1. ``noise_a_per_rthz``, flat and input-referred, the simple model: the source ``<name>.input_noise``, S_out(f) =
       noise_a_per_rthz^2 abs(Z_T(f))^2, exactly;
    2. ``noise_input_a2_per_hz``, an input-referred spectrum: the same source, S_out(f) = S_in(f) abs(Z_T(f))^2 (with form 1 the
       two densities are summed into that one source, and the block warns);
    3. ``noise_output_v2_per_hz``, or the circuit's own noise: the source ``<name>.output_noise``, a voltage at the output, added
       as given; the accurate form, from a circuit (an output spectrum given beside a circuit, an output buffer's, is summed into
       the same source).

    **Form 1's convention.** ``noise_a_per_rthz`` is a spectral density, applied flat. A data sheet or a paper often quotes the
    averaged input-referred density instead, i_rms / sqrt(BW_3dB): the output's RMS noise over the midband transimpedance R_T,
    over the square root of the -3 dB bandwidth (S. Palermo, "Transimpedance Amplifiers (TIAs)", lecture 5 of ECEN 689, Texas A&M
    University, slides 23 and 24). Applied flat through a response whose noise bandwidth is B_N = integral of abs(Z_T(f) / R_T)^2, it gives i_rms =
    noise_a_per_rthz sqrt(B_N), so the two are equal only for a brick-wall response, B_N = BW_3dB. An averaged figure given as form
    1 reads the RMS noise sqrt(B_N / BW_3dB) high: B_N / BW_3dB is pi / 2 through one pole (1.25 times, about 1 dB of
    sensitivity) and pi / (2 sqrt(2)) = 1.11 through a second-order Butterworth response (1.054 times). For form 1, divide such a
    figure by sqrt(B_N / BW_3dB) of the response it was measured with; or give its spectrum (form 2) or the circuit. For example,
    21.3 pA/sqrt(Hz) averaged over 26 GHz is 3.43 uA RMS; the same number as form 1 through one pole at 26 GHz integrates to
    4.30 uA.

    :meth:`block_noise` holds them, the input-referred one first: input-referred alone, as before; with an output-referred one,
    both, as separate sources, each placed once. Forms 1 and 2 are referred through the TIA's actual transfer, whichever form it
    takes: the pole, the circuit's Z_T (sampled as the signal's is), or, measured, its network section's
    (:func:`~linkelf.blocks.noise.place_noise`: the section's transfer from its current source to its load, the photocurrent's, and
    added after the section).

    Placed, the noise does not pass through the block. :func:`~linkelf.blocks.noise.place_noise` refers an input density
    to the block's output through the block's own response and a :class:`~linkelf.blocks.noise.NoiseAdder` after the block adds a
    stream of that shape. So the block's process view never sees the noise: its response shapes it by the magnitude squared, as it
    would, but a transfer curve on the block (an output compression) does not act on it, and the noise is not compressed with the
    signal. With a curve that is not linear the noise at the output is that of the small-signal gain.

    **From its circuit** (:meth:`from_shunt_feedback`): an amplifier of gain A0 with a pole, R_F with an optional C_F,
    and the summing node's C_T = C_pd + C_in. Its transfer is the circuit's second-order Z_T, with its Q and peaking, discretized
    by the bilinear transform; its noise is the feedback resistor's 4 k T / R_F, the amplifier's input current (with a gate or bias
    current's shot noise), its input voltage e_n (with a 1/f corner, and the e_n C_T term that rises as f^2) and an output stage's,
    each through its own transfer (:func:`linkelf.core.noise.devices.tia_noise`). On the run's grid the block's form 3 is the
    circuit's input-referred spectrum S_in at f through the block's own sampled Z_T, the transfer the signal takes. Only Z_T is the
    circuit's on the bilinear transform's warped frequency axis, (fs / pi) tan(pi f / fs), 0.7 % above f at fs / 21 (40 GHz at 16
    samples per UI and 53.125 GBd); S_in is read at f itself, so where its rising e_n C_T term leads, the output density differs from
    the circuit's on the warped axis by about twice that, about 1.5 % near the bandwidth.

    **The source a circuit holds for**. The circuit's Z_T and its noise gains (e_n's through Y_F + j w C_T above
    all) hold for a high-impedance current source at its summing node with every capacitance there in its C_T = C_pd + C_in: the
    photodiode at the TIA's pin, nothing between. A link refuses a circuit TIA at the end of a network section that is not that
    source: a section with pieces, a source that is not a Norton TxPort of at least 100 R_F with no capacitance and no file, or a
    load (its ``input_port``) with a capacitance or a file. A source admittance in the circuit (a package, bond wires, an electrical
    50 ohm source with its termination's 4 k T / R) is not built: a TIA behind one is the behavioural TIA or a measured one.
    A :class:`~linkelf.blocks.optical.Photodetector` that drives the TIA directly ends no section, so this rule
    does not read it. Before a circuit that holds C_pd the photodiode should hold only what C_pd is not, its transit term
    (``transit_time_s``); in its lumped form (``bandwidth_hz``, RC and transit time as one) its pole holds its RC
    too, and the link warns (:class:`~linkelf.blocks.optical.FrontEndDoubleCountWarning`), with or without
    a section between. The behavioural TIA (a gain and a pole) holds no capacitance; with a ``quoted_source``, a lumped photodiode
    driving it directly is warned the same way.

    Linear view: h = Z_T (the discretized filter, what the process view does), with the same noise
    referred to the output as voltage sources. ``noise`` stays empty, so the placed noise is not
    declared twice in a link.

    Not modelled: with the gain and pole, the frequency shape of real TIA noise (give form 2 or 3, or build the TIA from its
    circuit), input capacitance and source impedance (the bandwidth is given, not derived), a second pole and peaking; with the
    circuit, a source admittance, a second amplifier pole, the amplifier's output resistance, peaking
    inductors, a differential stage, correlation between e_n and i_n; with either, shot noise of its own beyond a gate current's, output swing limits and compression (a curve
    on the block, :meth:`~linkelf.blocks.base.Block.with_curve`, compresses the signal and not the noise), and DC offset.

    A negative ``z_t_ohm`` is taken as given: it inverts the link after the photodiode, so the received levels fall as the symbol
    rises (how each engine takes an inverting link is on the :class:`~linkelf.blocks.receiver.DecisionFeedback` block's
    page). A circuit's Z_T is positive: the photocurrent is drawn from its summing node.

    Its domain is A in and V out, so a link refuses a block that gives V before it when the link is built. What drives
    it is a network section closed by an :class:`~linkelf.blocks.network.RxPort` with ``sense="current"``, whose output
    is in A, or a :class:`~linkelf.blocks.optical.Photodetector`.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=40e9, noise_a_per_rthz=12e-12)
    >>> round(float(abs(tia.z_t(0.0))), 6)
    1000.0
    >>> [d.source_id for d in tia.block_noise().resolve([0.0, 1e9], 1e9)[0]]
    ['tia.input_noise']

    Built from its circuit, its transfer and its output-referred noise are the circuit's:

    >>> c = Tia.from_shunt_feedback("tia", tb, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15,
    ...                             e_n_v_per_rthz=0.58e-9)
    >>> round(float(abs(c.z_t(0.0))), 3), round(c.circuit.q, 4), round(c.circuit.bandwidth_hz / 1e9, 2)
    (355.556, 0.7103, 39.93)
    >>> [d.source_id for d in c.block_noise().resolve([0.0, 1e9], 1e9)[0]]
    ['tia.output_noise']
    """

    name: str
    timebase: TimeBase
    z_t_ohm: float | None = None
    bandwidth_hz: float | None = None
    noise_a_per_rthz: float = 0.0
    noise: tuple = field(default=(), init=False)
    views = frozenset({"linear", "process"})
    noise_dependent = False
    input_domain = "A"
    KNOBS = (Knob("z_t_ohm", "value", "ohm"), Knob("bandwidth_hz", "value", "Hz"),
             Knob("noise_a_per_rthz", "value", "A/rtHz"))
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    input_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)
    noise_input_a2_per_hz: object = field(default=None, kw_only=True)
    noise_output_v2_per_hz: object = field(default=None, kw_only=True)
    circuit: ShuntFeedbackTia | None = field(default=None, kw_only=True)
    buffer: OutputBuffer | GainStages | None = field(default=None, kw_only=True)
    front_end_temperature_k: float = field(default=300.0, kw_only=True)
    quoted_source: QuotedSource | None = field(default=None, kw_only=True)
    circuit_noise: bool = field(default=True, kw_only=True)
    averaged_noise_a_per_rthz: float | None = field(default=None, kw_only=True)
    q: float | None = field(default=None, kw_only=True)
    peaking_db: float | None = field(default=None, kw_only=True)
    loading: TiaLoading | None = field(default=None, kw_only=True)
    circuit_compression: bool = field(default=True, kw_only=True)
    noise_source: object = field(default=None, kw_only=True)
    stated: StatedFigures | None = field(default=None, kw_only=True, repr=False)
    discretization: str = field(default="bilinear", kw_only=True)
    source: object = field(default=None, init=False, repr=False, compare=False)
    _curves: tuple = field(default=(), init=False, repr=False)
    _level_notes: tuple = field(default=(), init=False, repr=False)

    def __post_init__(self):
        self.source = None
        if self.discretization not in TIA_DISCRETIZATIONS:
            raise ValueError(f"{self.name}: discretization must be one of {TIA_DISCRETIZATIONS}, not {self.discretization!r}")
        if self.sparams is not None and self.discretization != "bilinear":
            raise ValueError(f"{self.name}: a measured TIA (sparams) runs in its section's response: it has no pole to discretize")
        if self.loading is not None:
            if not isinstance(self.loading, TiaLoading):
                raise ValueError(f"{self.name}: loading is a TiaLoading, not {type(self.loading).__name__}")
            if not (math.isfinite(float(self.loading.c_t_f)) and float(self.loading.c_t_f) > 0
                    and 0.0 <= float(self.loading.c_pd_f) <= float(self.loading.c_t_f)):
                raise ValueError(f"{self.name}: a loading's c_t_f is above 0 and finite and its c_pd_f part of it, not "
                                 f"{self.loading!r}")
        if self.stated is not None and not isinstance(self.stated, StatedFigures):
            raise ValueError(f"{self.name}: stated is a StatedFigures (with_circuit sets it), not {type(self.stated).__name__}")
        if self.q is not None and self.peaking_db is not None:
            raise ValueError(f"{self.name}: give the response's q or its peaking_db, not both")
        if self.buffer is not None and not isinstance(self.buffer, (OutputBuffer, GainStages)):
            raise ValueError(f"{self.name}: buffer is an OutputBuffer or GainStages, not {type(self.buffer).__name__}")
        if self.buffer is not None and self.circuit is None:
            raise ValueError(f"{self.name}: an output buffer goes after a circuit's loop: give circuit (a behavioural TIA's gain and pole "
                             "are already the whole TIA's)")
        if self.quoted_source is not None and not isinstance(self.quoted_source, QuotedSource):
            raise ValueError(f"{self.name}: quoted_source is a QuotedSource, not {type(self.quoted_source).__name__}")
        if not self.front_end_temperature_k >= 0:
            raise ValueError(f"{self.name}: front_end_temperature_k is 0 or more")
        _spectrum(self.name, "noise_input_a2_per_hz", self.noise_input_a2_per_hz)            # checks the forms given
        _spectrum(self.name, "noise_output_v2_per_hz", self.noise_output_v2_per_hz)
        if self.circuit is not None and not isinstance(self.circuit, TiaCircuit):
            raise ValueError(f"{self.name}: circuit is a TiaCircuit, a topology of the contract (a ShuntFeedbackTia or another), not "
                             f"{type(self.circuit).__name__}")
        if self.sparams is not None:
            if self.circuit is not None:
                raise ValueError(f"{self.name}: a TIA is a measurement (sparams) or a circuit, not both")
            if self.noise_output_v2_per_hz is not None:
                raise ValueError(f"{self.name}: an output-referred noise on a measured TIA would join inside its network section; "
                                 "declare it after the section, at the block after its load")
            if self.averaged_noise_a_per_rthz is not None:
                raise ValueError(f"{self.name}: an averaged noise figure calibrates a circuit's amplifier noise; a measured TIA has no "
                                 "circuit to calibrate")
            if self.q is not None or self.peaking_db is not None or self.stated is not None:
                raise ValueError(f"{self.name}: a measured TIA's response is its file's: give no q, peaking_db or stated figures")
            self._take_sparams()
            self.filter = None
            self._warn_forms()
            return
        self._no_sparams_options()
        if self.circuit is not None:
            if self.z_t_ohm is not None or self.bandwidth_hz is not None:
                raise ValueError(f"{self.name}: a TIA built from its circuit takes its transimpedance and bandwidth from the circuit; "
                                 "leave z_t_ohm and bandwidth_hz None")
            if self.q is not None or self.peaking_db is not None:
                raise ValueError(f"{self.name}: a TIA built from its circuit takes its response's shape from the circuit; leave q and "
                                 "peaking_db None")
            sections = self.circuit.sections()
            zpk = sections[0]
            for more in sections[1:]:
                zpk = _product(zpk, more)
            if self.buffer is not None:
                zpk = _product(zpk, self.buffer.zpk())
            nyquist = 0.5 / self.timebase.dt_s
            if np.any(np.abs(zpk.poles_rad_s) / (2 * np.pi) >= nyquist):
                raise ValueError(f"{self.name}: the circuit's poles must lie below the grid's Nyquist frequency, fs / 2 = {nyquist:g} Hz")
            if self.pin_form and self.circuit.source_capacitance_f > 0:
                raise ValueError(f"{self.name}: a TIA referred to its pin (its input port the circuit's Z_in) holds no photodiode "
                                 "capacitance: C_pd is the photodiode's port's; give c_pd_f 0")
            if self.averaged_noise_a_per_rthz is not None:
                self._calibrate()
            self.filter = RationalFilter(self.name, zpk, self.timebase, discretization=self.discretization)
            # its transimpedance and bandwidth are the circuit's, not knobs (Block.knobs reads the block's KNOBS); and where the circuit
            # has noise of its own, a flat figure is not its knob either (one home for the noise)
            drop = ("z_t_ohm", "bandwidth_hz") + (("noise_a_per_rthz",) if self.circuit_noise and self.circuit.has_noise else ())
            self.KNOBS = tuple(k for k in type(self).KNOBS if k.name not in drop) + (
                (Knob("averaged_noise_a_per_rthz", "value", "A/rtHz"),) if self.averaged_noise_a_per_rthz is not None else ())
            twice = self.circuit.noise_double_count()
            if twice:
                _warn_outside(f"{self.name}: {twice}", TiaNoiseDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)
            self._curves = self._curves_in_run()
            self._warn_forms()
            self._level_notes = self._levels()
            self._warn_levels()
            return
        if self.z_t_ohm is None:
            raise ValueError(f"{self.name}: give z_t_ohm (and bandwidth_hz), circuit, or sparams")
        if (self.q is not None or self.peaking_db is not None) and self.bandwidth_hz is None:
            raise ValueError(f"{self.name}: a second-order response (q or peaking_db) has its -3 dB bandwidth: give bandwidth_hz")
        if self.averaged_noise_a_per_rthz is not None:
            self._flat_equivalent(self.averaged_noise_a_per_rthz)                       # checks it
        flat = Zpk(np.zeros(0), np.zeros(0), float(self.z_t_ohm))
        if self.bandwidth_hz is None:
            response = flat
        elif self.q is None and self.peaking_db is None:
            response = _single_pole(self.z_t_ohm, self.bandwidth_hz, self.timebase)
        else:
            response = _second_order(self.z_t_ohm, self.bandwidth_hz, self._shape_q(), self.timebase)
        self.filter = RationalFilter(self.name, response, self.timebase, discretization=self.discretization)
        self._curves = self._curves_in_run()
        self._warn_forms()

    @classmethod
    def from_shunt_feedback(cls, name: str, timebase: TimeBase, *, r_f_ohm: float, a0: float, f_a_hz: float, c_pd_f: float = 0.0,
                            c_in_f: float = 0.0, c_f_f: float = 0.0, e_n_v_per_rthz: float = 0.0, e_n_corner_hz: float = 0.0,
                            i_n_a_per_rthz: float = 0.0, i_gate_a: float = 0.0, e_out_v_per_rthz: float = 0.0,
                            temperature_k: float = 300.0, input_port=None, port: str | None = None, buffer_gain: float = 1.0,
                            buffer_bandwidth_hz: float | None = None, buffer_e_n_v_per_rthz: float = 0.0,
                            noise_a_per_rthz: float | None = None, front_end_temperature_k: float = 300.0,
                            quoted_source: QuotedSource | None = None, circuit_noise: bool = True,
                            averaged_noise_a_per_rthz: float | None = None) -> "Tia":
        """A shunt-feedback TIA built from its circuit: its transfer and its noise are the circuit's.

        Two forms. **At the summing node**: the photodiode's capacitance ``c_pd_f`` in the circuit, the diode at the pin with
        nothing between, behind a high-impedance current source. **Referred to its pin** (``port``): the circuit with
        no photodiode capacitance, its own input port an :class:`~linkelf.blocks.network.RxPort` of the circuit's Z_in(f)
        (:meth:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.input_impedance`), so the network section in front (the
        photodiode's port with its C_PD and R_sh, bond wires, pads, a package, its files) ends in what the circuit presents, and
        the block's transfer is Z_T,pin, from the current into the pin; the whole is the circuit's nodal solution. Its noise then
        takes the source impedance its pin sees (:func:`~linkelf.core.noise.devices.tia_pin_noise`), set by the link.

        Parameters
        ----------
        name : str
        timebase : TimeBase
        r_f_ohm, a0, f_a_hz, c_pd_f, c_in_f, c_f_f, e_n_v_per_rthz, e_n_corner_hz, i_n_a_per_rthz, i_gate_a, e_out_v_per_rthz, temperature_k
            The circuit, as :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia` takes it: R_F; the amplifier's DC
            gain A0 and its pole f_A; the photodiode's capacitance C_pd at the summing node (0, the default, with
            ``port``), the amplifier's input capacitance and C_F; e_n with its 1/f corner, i_n, a gate or bias current, an output
            stage's noise inside the loop; R_F's temperature. A data sheet's i_n often holds the bias current's shot noise already:
            give it there or as ``i_gate_a``, not both (the block warns when both are given).
        input_port : RxPort, optional
            The form: the input a section ending at this block sees, which must then be a high-impedance current source (a link
            refuses anything else, :class:`~linkelf.blocks.link.Link`).
        port : str, optional
            The pin form: the name of the circuit's own input port, built here. Refused with ``input_port`` or ``c_pd_f`` above 0.
        buffer_gain, buffer_bandwidth_hz, buffer_e_n_v_per_rthz : float
            An output buffer after the loop (:class:`~linkelf.core.signal.analog.tia_circuit.OutputBuffer`): its gain,
            its pole (None: none) and its input voltage noise. The TIA's transimpedance is the loop's R_T times the gain, and the pole
            band-limits the loop's output noise, as a real TIA's output stage does; an averaged figure is calibrated through it.
            Default: none. The circuit is taken as given: :meth:`from_response` solves the loop under the pole.
        noise_a_per_rthz : float, optional
            A stated input-referred figure, A/sqrt(Hz) spectral (form 1), in place of the circuit's own sources: the whole TIA's
            noise as quoted, R_F's included, so the circuit's R_F is then noiseless and its other sources must be 0. A current into
            the pin, with no source dependence (the convention of a data sheet's figure); a knob of the block. None,
            the default, states none: the circuit's own sources are its noise. 0 states a noiseless TIA (R_F at 0 K too), and keeps
            the knob.
        averaged_noise_a_per_rthz : float, optional
            A data sheet's averaged input-referred figure, A/sqrt(Hz), with the source it was quoted with (``quoted_source``, required
            in the pin form): the amplifier's e_n is calibrated so the circuit's own averaged noise with that source equals it
            (:func:`~linkelf.core.noise.devices.tia_averaged_noise` gives the definition: the output noise RMS over the quoted
            response, over the midband transimpedance and the square root of the -3 dB bandwidth), R_F's thermal noise and i_n kept
            as given. A knob of the block in place of ``noise_a_per_rthz``, recalibrated
            when it moves. Refused beside ``noise_a_per_rthz`` or a stated e_n, or with a 1/f corner or an output-stage noise.
        front_end_temperature_k : float, default 300
            The pin form: the temperature of the passive network the pin sees (the photodiode's R_sh and R_PD, lossy bonds and
            packages), whose thermal noise the block adds at its pin (Bosma's noise waves); 0 leaves it out.
        quoted_source : QuotedSource, optional
            The source its figures were quoted with, for the record: a pin-form circuit takes the link's own source,
            so it does not warn.
        circuit_noise : bool, default True
            The switch of its derived noise (the block's ``circuit_noise``).

        Returns
        -------
        Tia
            ``circuit`` set, ``z_t_ohm`` and ``bandwidth_hz`` None; the circuit's noise is form 3, ``<name>.output_noise``.

        Raises
        ------
        ValueError
            The circuit out of range (:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`), a pole at or above the
            grid's Nyquist frequency, ``port`` with ``input_port`` or with ``c_pd_f`` above 0, a stated figure beside the circuit's
            own sources, and what the block refuses of an averaged figure (the class's Raises: among them a buffer's own noise with
            no pole, and a bonded quoted source beside a circuit that holds its C_pd).

        Warns
        -----
        TiaNoiseDoubleCountWarning
            Both ``i_n_a_per_rthz`` and ``i_gate_a`` above 0.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
        >>> tia = Tia.from_shunt_feedback("tia", tb, r_f_ohm=400.0, a0=8.0, f_a_hz=45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15)
        >>> round(tia.circuit.dc_transimpedance_ohm, 3), tia.z_t_ohm, round(tia.circuit.input_resistance_ohm, 3)
        (355.556, None, 44.444)

        Referred to its pin, with a buffer: its own port is the circuit's Z_in, 50 ohm at DC, and its transimpedance 1 kohm:

        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> pin = Tia.from_shunt_feedback("tia", tb, r_f_ohm=450.0, a0=8.0, f_a_hz=57.7e9, c_in_f=57.7e-15, port="tia_in",
        ...                               buffer_gain=2.5, buffer_bandwidth_hz=100e9, noise_a_per_rthz=24.8e-12)
        >>> round(float(pin.input_port.impedance(np.array([0.0]))[0].real) / 2, 6), round(float(abs(pin.z_t(0.0))), 6)
        (50.0, 1000.0)
        """
        if port is not None and input_port is not None:
            raise ValueError(f"{name}: give its own port (port) or an input port (input_port), not both")
        if noise_a_per_rthz is not None and averaged_noise_a_per_rthz is not None:
            raise ValueError(f"{name}: a stated figure (noise_a_per_rthz) or an averaged one to calibrate the circuit "
                             "(averaged_noise_a_per_rthz), not both")
        if averaged_noise_a_per_rthz is not None and e_n_v_per_rthz:
            raise ValueError(f"{name}: an averaged figure (averaged_noise_a_per_rthz) sets the amplifier's e_n; leave e_n_v_per_rthz 0")
        circuit = ShuntFeedbackTia(r_f_ohm, a0, f_a_hz, c_pd_f, c_in_f=c_in_f, c_f_f=c_f_f, e_n_v_per_rthz=e_n_v_per_rthz,
                                   e_n_corner_hz=e_n_corner_hz, i_n_a_per_rthz=i_n_a_per_rthz, i_gate_a=i_gate_a,
                                   e_out_v_per_rthz=e_out_v_per_rthz, temperature_k=temperature_k)
        return cls._from_circuit(name, timebase, circuit, input_port=input_port, port=port, buffer_gain=buffer_gain,
                                 buffer_bandwidth_hz=buffer_bandwidth_hz, buffer_e_n_v_per_rthz=buffer_e_n_v_per_rthz,
                                 noise_a_per_rthz=noise_a_per_rthz, front_end_temperature_k=front_end_temperature_k,
                                 quoted_source=quoted_source, circuit_noise=circuit_noise,
                                 averaged_noise_a_per_rthz=averaged_noise_a_per_rthz)

    @classmethod
    def _from_circuit(cls, name: str, timebase: TimeBase, circuit, *, input_port=None, port: str | None = None,
                      buffer_gain: float = 1.0, buffer_bandwidth_hz: float | None = None, buffer_e_n_v_per_rthz: float = 0.0,
                      noise_a_per_rthz: float | None = None, front_end_temperature_k: float = 300.0, quoted_source=None,
                      circuit_noise: bool = True, averaged_noise_a_per_rthz: float | None = None, buffer=None) -> "Tia":
        """The block around a circuit of any topology (the contract's members only): its own port in the pin form, its output
        buffer (``buffer`` as built, else from the buffer's values), a stated figure in place of the circuit's own sources
        (:meth:`from_shunt_feedback`'s ``noise_a_per_rthz``)."""
        from linkelf.blocks.network import RxPort

        if port is not None and input_port is not None:
            raise ValueError(f"{name}: give its own port (port) or an input port (input_port), not both")
        if noise_a_per_rthz is not None and averaged_noise_a_per_rthz is not None:
            raise ValueError(f"{name}: a stated figure (noise_a_per_rthz) or an averaged one to calibrate the circuit "
                             "(averaged_noise_a_per_rthz), not both")
        if noise_a_per_rthz is not None:               # stated, 0 included: the whole TIA's noise
            try:
                circuit = circuit.without_noise()
            except ValueError as exc:
                raise ValueError(f"{name}: a stated figure (noise_a_per_rthz) is the whole TIA's noise, in place of its circuit's "
                                 f"sources; {exc}") from None
        if port is not None:
            if circuit.source_capacitance_f > 0:
                raise ValueError(f"{name}: a TIA referred to its pin (port) holds no photodiode capacitance: C_pd is the photodiode's "
                                 "port's; give c_pd_f 0")
            input_port = RxPort(port, z_ohm=circuit, sense="current")
        if buffer is None and (buffer_gain != 1.0 or buffer_bandwidth_hz is not None or buffer_e_n_v_per_rthz):
            buffer = OutputBuffer(buffer_gain, buffer_bandwidth_hz, buffer_e_n_v_per_rthz)
        return cls(name, timebase, noise_a_per_rthz=0.0 if noise_a_per_rthz is None else noise_a_per_rthz, input_port=input_port,
                   circuit=circuit, buffer=buffer, front_end_temperature_k=front_end_temperature_k, quoted_source=quoted_source,
                   circuit_noise=circuit_noise, averaged_noise_a_per_rthz=averaged_noise_a_per_rthz)

    @classmethod
    def from_response(cls, name: str, timebase: TimeBase, *, r_t_ohm: float, c_t_f: float, bandwidth_hz: float | None = None,
                      f0_hz: float | None = None, q: float | None = None, peaking_db: float | None = None, c_pd_f: float = 0.0,
                      c_f_f: float | None = None, a0: float | None = None, gbp_hz: float | None = None,
                      e_n_v_per_rthz: float | None = None, g_m_s: float | None = None, gamma: float = 2.0 / 3.0,
                      e_n_corner_hz: float = 0.0, i_n_a_per_rthz: float = 0.0, i_gate_a: float = 0.0, e_out_v_per_rthz: float = 0.0,
                      temperature_k: float = 300.0, port: str | None = None, input_port=None, buffer_gain: float = 1.0,
                      buffer_e_n_v_per_rthz: float = 0.0, noise_a_per_rthz: float | None = None,
                      front_end_temperature_k: float = 300.0, quoted_source: QuotedSource | None = None, circuit_noise: bool = True,
                      averaged_noise_a_per_rthz: float | None = None, buffer_pole_ratio: float | None = 1.5, topology=None,
                      **device) -> "Tia":
        """A shunt-feedback TIA built from its response and its loading: the circuit's R_F, A0 and f_A (or C_F, with
        A0 stated) derived in closed form by :meth:`ShuntFeedbackTia.from_response
        <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>`, then the block as :meth:`from_shunt_feedback`
        builds it, so its noise follows from the derived circuit: R_F's 4 k T / R_F and the amplifier's e_n through what its input
        sees (with the bond and every piece before the pin, in the pin form).

        Parameters
        ----------
        name : str
        timebase : TimeBase
        r_t_ohm : float
            The whole TIA's DC transimpedance, ohm: the loop's R_T times ``buffer_gain``.
        c_t_f : float
            The loading: C_T, every capacitance at the summing node with the response's source (the photodiode's, the amplifier's
            input with its pad), F. Required: the noise needs the impedance level, which a transfer does not fix.
        bandwidth_hz, f0_hz, q, peaking_db, c_pd_f, c_f_f, a0, gbp_hz, e_n_v_per_rthz, g_m_s, gamma
            The loop's response and the choices of :meth:`ShuntFeedbackTia.from_response
            <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>`: one of the bandwidth and f0, one of Q and
            the peaking; ``c_pd_f`` the photodiode's part of C_T; C_F stated (0 by default) or A0; the amplifier's technology's
            largest gain-bandwidth product; its e_n as stated or from its input device's g_m (4 k T gamma / g_m, gamma 2/3 by default).
        e_n_corner_hz, i_n_a_per_rthz, i_gate_a, e_out_v_per_rthz, temperature_k
            As :meth:`from_shunt_feedback` takes them.
        port : str, optional
            The pin form (:meth:`from_shunt_feedback`): the circuit referred to its pin, its ``c_pd_f`` part of C_T left to the link's
            photodiode, which must then carry it (its output port's C_PD).
        input_port, buffer_gain, buffer_e_n_v_per_rthz, noise_a_per_rthz, front_end_temperature_k, quoted_source, circuit_noise
            As :meth:`from_shunt_feedback` takes them.
        averaged_noise_a_per_rthz : float, optional
            As :meth:`from_shunt_feedback` takes it: a data sheet's averaged figure with ``quoted_source``, the derived circuit's e_n
            calibrated to it through the whole response, the buffer's pole included; refused
            beside ``e_n_v_per_rthz`` or ``g_m_s``.
        buffer_pole_ratio : float or None, default 1.5
            The output buffer's pole as a multiple of ``bandwidth_hz``, above 1: the loop is solved so that the loop
            times the pole is the response (:meth:`ShuntFeedbackTia.from_response
            <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>` with ``buffer_bandwidth_hz``), its -3 dB point
            the bandwidth and, with ``peaking_db``, its peaking; Q, where given, the loop's own. Each value derives the loop again
            and recalibrates an averaged figure through it. None: no pole, the loop alone the response (the
            same block to the bit). With ``f0_hz``, the loop alone's natural frequency, set it None: under a pole the response is
            given by its bandwidth.
        topology : type, optional
            A class of the contract (:class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`), whose
            ``from_response`` takes the response (:class:`~linkelf.core.signal.analog.tia_contract.TiaResponse`), the loading
            (:class:`~linkelf.core.signal.analog.tia_contract.TiaLoading`) and the device values given here at other than their
            defaults (with the buffer's pole as ``buffer_bandwidth_hz``); default the shunt-feedback circuit.
        **device
            Further values the topology takes.

        Returns
        -------
        Tia
            As :meth:`from_shunt_feedback` builds it, ``circuit`` the derived one (``circuit.at_pin()`` with ``port``).

        Raises
        ------
        UnrealizableResponse
            What the topology's ``from_response`` refuses as a response no circuit of it gives, with the reason (for the shunt-feedback
            circuit: above the transimpedance limit of ``gbp_hz``, a peaking no loop reaches under the buffer's pole, a response of
            one pole, neither ``q`` nor ``peaking_db``). A :class:`ValueError`.
        ValueError
            What :meth:`ShuntFeedbackTia.from_response <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response>`
            refuses otherwise (a pole at or below the bandwidth), ``buffer_gain`` not above 0, ``f0_hz`` with ``buffer_pole_ratio``
            set (set it None), a topology not of the contract, and what :meth:`from_shunt_feedback` refuses.

        Warns
        -----
        TiaNoiseDoubleCountWarning
            Both ``i_n_a_per_rthz`` and ``i_gate_a`` above 0.

        Examples
        --------
        The 100G pluggable's TIA from its quoted 1 kohm and 40 GHz with the 40 fF it was quoted with and 65.9 fF of input, a buffer of
        gain 2.5 with its pole at 1.5 times the bandwidth (the default), referred to its pin, its noise the data sheet's 30 pA/rtHz
        averaged with that source through the whole response, to which the amplifier's e_n is calibrated:

        >>> from linkelf.core.signal.analog.tia_circuit import QuotedSource
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> tia = Tia.from_response("tia", tb, r_t_ohm=1000.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5,
        ...                         port="tia_in", buffer_gain=2.5, quoted_source=QuotedSource(40e-15),
        ...                         averaged_noise_a_per_rthz=30e-12)
        >>> round(tia.circuit.r_f_ohm, 2), round(tia.circuit.a0, 3), tia.buffer.bandwidth_hz, round(float(abs(tia.z_t(0.0))), 6)
        (439.85, 10.037, 60000000000.0, 1000.0)
        >>> round(tia.circuit.e_n_v_per_rthz * 1e9, 4)
        1.241

        With no pole (``buffer_pole_ratio=None``), the loop alone is the response:

        >>> bare = Tia.from_response("tia", tb, r_t_ohm=1000.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5,
        ...                          port="tia_in", buffer_gain=2.5, quoted_source=QuotedSource(40e-15),
        ...                          averaged_noise_a_per_rthz=30e-12, buffer_pole_ratio=None)
        >>> c = bare.circuit
        >>> round(c.r_f_ohm, 2), round(c.a0, 3), bare.buffer.bandwidth_hz, round(c.e_n_v_per_rthz * 1e9, 4)
        (450.0, 8.0, None, 1.0413)
        """
        if not buffer_gain > 0:
            raise ValueError(f"{name}: buffer_gain is above 0, not {buffer_gain!r}")
        pole = None
        if buffer_pole_ratio is not None:
            if not (buffer_pole_ratio > 1 and math.isfinite(buffer_pole_ratio)):
                raise ValueError(f"{name}: buffer_pole_ratio is above 1 and finite, not {buffer_pole_ratio!r}: the buffer's pole lies "
                                 "above the bandwidth, or None for none")
            if bandwidth_hz is None:
                raise ValueError(f"{name}: the buffer's pole is placed at buffer_pole_ratio times the response's bandwidth, and "
                                 "f0_hz is the loop alone's natural frequency: give bandwidth_hz, or set buffer_pole_ratio=None for "
                                 "the loop alone with f0_hz (no buffer pole)")
            pole = float(buffer_pole_ratio) * float(bandwidth_hz)
        if averaged_noise_a_per_rthz is not None and (e_n_v_per_rthz is not None or g_m_s is not None):
            raise ValueError(f"{name}: an averaged figure (averaged_noise_a_per_rthz) sets the amplifier's e_n; give neither "
                             "e_n_v_per_rthz nor g_m_s beside it")
        topology = ShuntFeedbackTia if topology is None else topology     # the default topology
        if not (isinstance(topology, type) and issubclass(topology, TiaCircuit)):
            raise ValueError(f"{name}: a topology is a class of the contract (TiaCircuit), not {topology!r}")
        # the device values given, each at its own default left out, so a topology takes only what it is given
        given = dict(f0_hz=(f0_hz, None), c_f_f=(c_f_f, None), a0=(a0, None), gbp_hz=(gbp_hz, None),
                     e_n_v_per_rthz=(e_n_v_per_rthz, None), g_m_s=(g_m_s, None), gamma=(gamma, 2.0 / 3.0),
                     e_n_corner_hz=(e_n_corner_hz, 0.0), i_n_a_per_rthz=(i_n_a_per_rthz, 0.0), i_gate_a=(i_gate_a, 0.0),
                     e_out_v_per_rthz=(e_out_v_per_rthz, 0.0), temperature_k=(temperature_k, 300.0), buffer_bandwidth_hz=(pole, None))
        device = {**{k: v for k, (v, default) in given.items() if v != default}, **device}
        c = topology.from_response(TiaResponse(float(r_t_ohm) / float(buffer_gain), bandwidth_hz, q, peaking_db),
                                   TiaLoading(c_t_f, c_pd_f), **device)
        if port is not None:
            c = c.at_pin()
        return cls._from_circuit(name, timebase, c, input_port=input_port, port=port, buffer_gain=buffer_gain,
                                 buffer_bandwidth_hz=pole, buffer_e_n_v_per_rthz=buffer_e_n_v_per_rthz, noise_a_per_rthz=noise_a_per_rthz,
                                 front_end_temperature_k=front_end_temperature_k, quoted_source=quoted_source,
                                 circuit_noise=circuit_noise, averaged_noise_a_per_rthz=averaged_noise_a_per_rthz)

    @classmethod
    def from_network(cls, name: str, timebase: TimeBase, *, r_t_ohm: float, node, c_in_f: float, bandwidth_hz: float,
                     q: float | None = None, peaking_db: float | None = None, port: str = "tia_in", stages=None,
                     buffer_gain: float = 1.0, buffer_pole_ratio: float | None = 1.5, buffer_e_n_v_per_rthz: float = 0.0,
                     e_n_v_per_rthz: float = 0.0, i_n_a_per_rthz: float = 0.0, c_f_f: float = 0.0, temperature_k: float = 300.0,
                     a0_range: tuple = (1.01, 1e4), gbp_hz: float | None = None, closed_form: bool = True,
                     front_end_temperature_k: float = 300.0, quoted_source: QuotedSource | None = None,
                     circuit_noise: bool = True) -> "Tia":
        """A shunt-feedback TIA referred to its pin, its circuit solved on the exact network before the pin (:meth:`ShuntFeedbackTia.from_network <linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_network>`): ``node`` the
        network as its Norton equivalent (:func:`~linkelf.blocks.network.network_norton`), not a capacitance. Where the network is a
        capacitance the circuit is :meth:`from_response`'s closed form on it, to the bit.

        Parameters
        ----------
        name : str
        timebase : TimeBase
        r_t_ohm : float
            The whole TIA's DC transimpedance, ohm: the loop's times the stages' gain.
        node : NortonSource
        c_in_f : float
            The amplifier's input capacitance with its pad, F.
        bandwidth_hz, q, peaking_db
            The whole response: its -3 dB frequency, the loop's Q or the whole peaking.
        port : str, default "tia_in"
            Its own input port's name (the pin form).
        stages : sequence of OutputBuffer, optional
            The gain stages after the loop, in order; one is the output buffer. None: one buffer of ``buffer_gain``
            with its pole at ``buffer_pole_ratio`` times the bandwidth and noise ``buffer_e_n_v_per_rthz``, as :meth:`from_response`
            builds it.
        e_n_v_per_rthz, i_n_a_per_rthz, c_f_f, temperature_k, a0_range, gbp_hz, closed_form
            As the circuit's solve takes them.
        front_end_temperature_k, quoted_source, circuit_noise
            As :meth:`from_shunt_feedback` takes them.

        Returns
        -------
        Tia

        Raises
        ------
        UnrealizableResponse
            What the solve refuses, with the reason.
        ValueError
            ``buffer_gain`` not above 0, a ``buffer_pole_ratio`` not above 1, and what the solve refuses otherwise.

        Examples
        --------
        >>> from linkelf.blocks.network import network_norton, series_l, shunt_c
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> node = network_norton([shunt_c("pd", 60e-15, per_leg=True), series_l("bond", 100e-12, per_leg=True)])
        >>> t = Tia.from_network("tia", tb, r_t_ohm=1000.0, node=node, c_in_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5, buffer_gain=2.5)
        >>> round(float(abs(t.z_t(0.0))), 6), t.pin_form, t.buffer.bandwidth_hz
        (1000.0, True, 60000000000.0)
        """
        if stages is None:
            if not buffer_gain > 0:
                raise ValueError(f"{name}: buffer_gain is above 0, not {buffer_gain!r}")
            pole = None
            if buffer_pole_ratio is not None:
                if not (buffer_pole_ratio > 1 and math.isfinite(buffer_pole_ratio)):
                    raise ValueError(f"{name}: buffer_pole_ratio is above 1 and finite, not {buffer_pole_ratio!r}")
                pole = float(buffer_pole_ratio) * float(bandwidth_hz)
            post = (OutputBuffer(buffer_gain, pole, buffer_e_n_v_per_rthz)
                    if (buffer_gain != 1.0 or pole is not None or buffer_e_n_v_per_rthz) else None)
        else:
            from linkelf.core.signal.analog.tia_circuit import gain_stages

            post = gain_stages(stages)
        gain = 1.0 if post is None else float(post.gain)
        fit = ShuntFeedbackTia.from_network(float(r_t_ohm) / gain, node, c_in_f=c_in_f, bandwidth_hz=bandwidth_hz, q=q,
                                            peaking_db=peaking_db, post=post, c_f_f=c_f_f, e_n_v_per_rthz=e_n_v_per_rthz,
                                            i_n_a_per_rthz=i_n_a_per_rthz, temperature_k=temperature_k, a0_range=a0_range,
                                            gbp_hz=gbp_hz, closed_form=closed_form)
        return cls._from_circuit(name, timebase, fit.circuit, port=port, buffer=post, front_end_temperature_k=front_end_temperature_k,
                                 quoted_source=quoted_source, circuit_noise=circuit_noise)

    def _calibrate(self) -> None:
        """Set the circuit's e_n so that its averaged input noise with its quoted source is ``averaged_noise_a_per_rthz`` (the circuit calibrated, :func:`~linkelf.core.noise.devices.tia_e_n_for_averaged_noise`),
        through the whole response: its buffer's pole and own noise included where the buffer has a pole (with
        none, the loop alone, as before).
        Run again each time the block is built, so a moved figure or circuit recalibrates; skipped with ``circuit_noise`` off, where
        the circuit's sources are not declared (a switch off runs nothing of its part)."""
        if self.noise_a_per_rthz:
            raise ValueError(f"{self.name}: an averaged figure (averaged_noise_a_per_rthz) calibrates the circuit's own noise; a stated "
                             "spectral figure (noise_a_per_rthz) beside it would count the TIA's noise twice: give one")
        if not self.averaged_noise_a_per_rthz >= 0:
            raise ValueError(f"{self.name}: averaged_noise_a_per_rthz is 0 or more, not {self.averaged_noise_a_per_rthz!r}")
        if not self.circuit_noise:
            return
        source = None
        if self.pin_form:
            if self.quoted_source is None:
                raise ValueError(f"{self.name}: an averaged figure holds the source it was quoted with; a circuit referred to its pin "
                                 "needs that source to calibrate (quoted_source)")
            source = self.quoted_source
        elif self.quoted_source is not None and not np.isclose(self.quoted_source.c_pd_f, self.circuit.source_capacitance_f, rtol=1e-12,
                                                                atol=0.0):
            raise ValueError(f"{self.name}: a circuit that holds its photodiode's capacitance ({self.circuit.source_capacitance_f * 1e15:g} fF) is "
                             f"its own source; its quoted source ({self.quoted_source.c_pd_f * 1e15:g} fF) differs")
        elif self.quoted_source is not None and float(self.quoted_source.l_bond_h) > 0:
            raise ValueError(f"{self.name}: a circuit that holds its photodiode's capacitance is its own source, with no bond; its "
                             f"quoted source has a bond ({self.quoted_source.l_bond_h * 1e9:g} nH per leg), which it cannot hold: "
                             "refer it to its pin (from_shunt_feedback(..., port=...)) to calibrate with that source")
        try:
            buffer = (self.buffer if self.buffer is not None and (self.buffer.bandwidth_hz is not None
                                                                   or float(self.buffer.e_n_v_per_rthz) > 0) else None)
            self.circuit = self.circuit.calibrate_noise(float(self.averaged_noise_a_per_rthz), source, buffer=buffer)
        except ValueError as exc:                   # its own port's Z_in does not depend on its amplifier's noise
            raise ValueError(f"{self.name}: {exc}") from None

    @property
    def pin_form(self) -> bool:
        """Whether it is a circuit referred to its pin: its input port an impedance (the circuit's Z_in, :meth:`from_shunt_feedback`
        with ``port``)."""
        return self.circuit is not None and getattr(self.input_port, "z_ohm", None) is not None

    def at_source(self, source) -> "Tia":
        """The same TIA with what its pin sees looking back, ``source`` (an object with ``impedance(f_hz)`` per leg and
        ``noise_current(f_hz, temperature_k)``): the link sets it for a pin-form TIA at the end of a network section."""
        out = copy.copy(self)                       # not rebuilt: its checks and warnings ran when it was built
        out.source = source
        return out

    # ------------------------------------------------------------------ its noise

    def _noise_forms(self) -> tuple[str, ...]:
        """The forms of its own noise given, by the field that gives each: an averaged figure without a circuit (a flat equivalent) and the stated ones a circuit gave back to the run among them."""
        return tuple(name for name, on in (
            ("noise_a_per_rthz", bool(self.noise_a_per_rthz)),
            ("averaged_noise_a_per_rthz", self.circuit is None and self.averaged_noise_a_per_rthz is not None),
            ("noise_input_a2_per_hz", self.noise_input_a2_per_hz is not None),
            ("noise_output_v2_per_hz", self.noise_output_v2_per_hz is not None),
            ("circuit", self.circuit is not None and self.circuit_noise and self.circuit.has_noise)) if on) + tuple(
            f"{k} (stated)" for k, _ in self._stated_noise())

    def _stated_noise(self) -> tuple:
        """The stated noise forms that run: those a circuit took over (:meth:`with_circuit`) where it does not answer for its noise
        (none of its own, or ``circuit_noise`` off); empty otherwise."""
        st = self.stated
        if st is None or not st.noise or self.circuit is None:
            return ()
        if self.circuit_noise and self.circuit.has_noise:
            return ()
        return st.noise

    def _shape_q(self) -> float | None:
        """The system level's Q: ``q``, or the one ``peaking_db`` names; None for one pole."""
        if self.q is not None:
            if not (float(self.q) > 0 and math.isfinite(float(self.q))):
                raise ValueError(f"{self.name}: q is above 0 and finite, not {self.q!r}")
            return float(self.q)
        if self.peaking_db is not None:
            if not float(self.peaking_db) > 0:
                raise ValueError(f"{self.name}: peaking_db is above 0 (none: give q), not {self.peaking_db!r}")
            return q_for_peaking(float(self.peaking_db))
        return None

    def _flat_equivalent(self, averaged: float, response=None) -> float:
        """A data sheet's averaged figure as a flat density (form 1's convention): averaged times sqrt(BW / B_N)
        of ``response`` (a :class:`~linkelf.core.signal.analog.tia_contract.TiaResponse`; default the block's own)."""
        if not (float(averaged) >= 0 and math.isfinite(float(averaged))):
            raise ValueError(f"{self.name}: averaged_noise_a_per_rthz is 0 or more, not {averaged!r}")
        if response is None:
            if self.noise_a_per_rthz:
                raise ValueError(f"{self.name}: an averaged figure (averaged_noise_a_per_rthz) beside a stated spectral figure "
                                 "(noise_a_per_rthz) would count the TIA's noise twice: give one")
            if self.bandwidth_hz is None:
                raise ValueError(f"{self.name}: an averaged figure is the RMS noise over the -3 dB bandwidth: a flat transimpedance has "
                                 "none; give bandwidth_hz, or noise_a_per_rthz")
            bw, q = float(self.bandwidth_hz), self._shape_q()
        else:
            bw = float(response.bandwidth_hz)
            q = (None if response.q is None and response.peaking_db is None else
                 float(response.q) if response.q is not None else q_for_peaking(float(response.peaking_db)))
        return float(averaged) / math.sqrt(_noise_bandwidth_ratio(q, bw))

    def _input_level(self):
        """The input-referred level, forms 1 and 2: a flat density alone as before, a spectrum, or their sum; None with neither. An
        averaged figure without a circuit and the stated forms that run are added to them."""
        flat = float(self.noise_a_per_rthz) ** 2
        if self.circuit is None and self.sparams is None and self.averaged_noise_a_per_rthz is not None:
            flat = flat + self._flat_equivalent(self.averaged_noise_a_per_rthz) ** 2
        spec = _spectrum(self.name, "noise_input_a2_per_hz", self.noise_input_a2_per_hz)
        for k, v in self._stated_noise():
            if k == "noise_a_per_rthz":
                flat = flat + float(v) ** 2
            elif k == "averaged_noise_a_per_rthz":
                flat = flat + self._flat_equivalent(v, self.stated.response) ** 2
            elif k == "noise_input_a2_per_hz":
                spec = _spectrum(self.name, k, v) if spec is None else NS.Psd(fn=_SumDensity(0.0, (spec, _spectrum(self.name, k, v))))
        return self._level_of(flat, spec)

    @staticmethod
    def _level_of(flat: float, spec):
        """A flat density and a spectrum as one level."""
        if spec is None:
            return NS.FlatDensity(flat) if flat else None
        if not flat:
            return spec
        return NS.Psd(fn=_SumDensity(flat, (spec,)))

    def _warn_forms(self) -> None:
        forms = self._noise_forms()
        if "circuit" in forms:                      # form 3 beside a circuit: what lies outside its loop, an output buffer's
            forms = tuple(f for f in forms if f != "noise_output_v2_per_hz")
        if len(forms) > 1:
            _warn_outside(f"{self.name}: its noise is given in {len(forms)} forms ({', '.join(forms)}), and each is placed and added, "
                          "so the same noise may be counted twice: keep one", TiaNoiseDoubleCountWarning, stacklevel=3,
                          skip_file_prefixes=_SKIP_FRAMES)

    def z_t(self, f_hz) -> np.ndarray:
        """The old name of :meth:`z_t_sampled`, still accepted (rule 10): a circuit's ``z_t`` is the analog transfer."""
        return self.z_t_sampled(f_hz)

    def z_t_sampled(self, f_hz) -> np.ndarray:
        """The transimpedance at ``f_hz`` in V/A as a run applies it: the response of the process view, on the sample grid.

        The analog transfer is the circuit's own (``tia.circuit.z_t``): the two agree well below half the sample rate and part near it,
        by the bilinear transform's warp. In the same way ``bandwidth_hz`` is the bandwidth the block was given and
        ``circuit.bandwidth_hz`` the one its circuit has.

        Raises
        ------
        ValueError
            A measured TIA (``sparams``): its transfer is its network section's, which the block alone does not know.
        """
        if self.sparams is not None:
            raise ValueError(f"{self.name}: a measured TIA's transfer is its network section's; place_noise refers its input noise "
                             "through that section")
        return sos_response(self.filter.sos, f_hz, 1 / self.timebase.dt_s)

    @property
    def transfer(self) -> NS.Transfer:
        """The block's transfer, current to voltage, for :func:`~linkelf.core.noise.declarations.refer` and
        the ``transfers`` of :func:`~linkelf.blocks.noise.place_noise`."""
        return NS.Transfer(self.z_t_sampled, "current", "voltage")

    def _output_level(self):
        """The output-referred level, form 3: the spectrum given, the circuit's (with what its pin sees, in the pin form, and the front
        end's thermal noise there), an output buffer's own, or their sum; None with none."""
        spec = _spectrum(self.name, "noise_output_v2_per_hz", self.noise_output_v2_per_hz)
        parts = [spec] + [_spectrum(self.name, k, v) for k, v in self._stated_noise() if k == "noise_output_v2_per_hz"]
        if self.circuit is not None:
            fs = 1 / self.timebase.dt_s
            own = self.circuit.has_noise
            if not self.circuit_noise:                  # the derived noise, off with its switch
                pass
            elif self.pin_form:
                front = self.source is not None and self.front_end_temperature_k > 0
                if own or front:
                    parts.append(NS.Psd(fn=_PinDensity(self.circuit, self.source, self.filter.sos, fs, own,
                                                       float(self.front_end_temperature_k))))
            elif own:
                parts.append(NS.Psd(fn=_CircuitOutputDensity(self.circuit, self.filter.sos, fs)))
            for k, (e2, zpk) in enumerate(() if self.buffer is None else self.buffer.noise_parts()):
                parts.append(NS.Psd(fn=_BufferDensity(e2, RationalFilter(f"{self.name}.buffer" + (f".{k}" if k else ""), zpk,
                                                                         self.timebase, discretization=self.discretization).sos,
                                                          fs)))
        parts = tuple(p for p in parts if p is not None)
        if len(parts) <= 1:
            return parts[0] if parts else None
        return NS.Psd(fn=_SumDensity(0.0, parts))

    def block_noise(self) -> NS.BlockNoise:
        """The block's noise as a declaration: input-referred current (forms 1 and 2), output-referred voltage (form 3).

        With no output-referred form it is today's: the input-referred source ``<name>.input_noise`` (a flat density of 0 when no
        noise is given). With one, ``<name>.output_noise`` at the output, beside the input-referred source if there is one, as
        separate sources, each placed once (``same_noise=False``).
        """
        level = self._input_level()
        out = self._output_level()
        inp = NS.NoiseDeclaration(f"{self.name}.input_noise", "current", NS.FlatDensity(0.0) if level is None else level,
                                  NS.Node(self.name, "input"), referred="input")
        if out is None:
            return NS.BlockNoise(self.name, self.transfer, input=inp)
        outd = NS.NoiseDeclaration(f"{self.name}.output_noise", "voltage", out, NS.Node(self.name, "output"), referred="output")
        return NS.BlockNoise(self.name, self.transfer, input=inp if level is not None else None, output=outd, same_noise=False)

    def no_through(self) -> str:
        return "it turns a current into a voltage"

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        stated = tuple(c for c in self._curves if c is not self.transfer_curve)  # a stated curve the system level answers for
        return (Source("noise", declares=(self.block_noise(),)),            # placed in the link by the run
                Filter("response", self.forward, form=self.filter.zpk, h=self._h), *stated, self.curve_stage())

    # ------------------------------------------------------------------ the two levels

    def _curves_in_run(self) -> tuple:
        """The curves applied on its output: the stated one (its circuit models no large-signal law, so the system level answers for
        the nonlinearity whatever ``circuit_compression`` says), then ``transfer_curve``; linear ones dropped."""
        out = []
        st_curve = self.stated.curve if self.stated is not None else None
        if st_curve is not None and not st_curve.is_linear:
            out.append(st_curve)
        if self.transfer_curve is not None and not self.transfer_curve.is_linear:
            out.append(self.transfer_curve)
        return tuple(out)

    def _levels(self) -> tuple:
        """``(kind, text)`` of what :meth:`_warn_levels` warns of: a curve, or a stated noise, the system level answers
        for beside a circuit that does not model it, with that property's switch on."""
        if self.circuit is None:
            return ()
        notes = []
        if self.circuit_compression and self._curves:
            st_curve = self.stated.curve if self.stated is not None else None
            for c in self._curves:
                what = "the stated curve" if c is st_curve else "its transfer_curve"
                notes.append(("not_from_circuit", f"{self.name}: nonlinearity is {what} ({_kind(c.source)}), not from the circuit: its "
                                                  f"topology ({type(self.circuit).__name__}) models no large-signal law"))
        st = self.stated
        if st is not None and st.noise and self.circuit_noise and not self.circuit.has_noise:
            forms = ", ".join(k for k, _ in st.noise)
            notes.append(("not_from_circuit", f"{self.name}: noise is the stated {forms} ({_kind(st.noise_source)}), not from the "
                                              f"circuit: its topology ({type(self.circuit).__name__}) has no noise of its own here"))
        return tuple(notes)

    def _warn_levels(self) -> None:
        """Warn of each of :meth:`_levels`'s notes."""
        for kind, text in self._level_notes:
            _warn_outside(text, NotFromCircuitWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)

    def _running(self):
        """The code of a step: as every block's (its ``transfer_curve`` on its output), and a stated curve the system level answers for
        on its output before it."""
        if self.bypass or self.sparams is not None or all(c is self.transfer_curve for c in self._curves):
            return super()._running()
        return _with_curves(self, self._curves)

    def with_circuit(self, topology, *, port: str | None = None, buffer_gain: float = 1.0, buffer_pole_ratio: float | None = 1.5,
                     buffer_e_n_v_per_rthz: float = 0.0, **device) -> "Tia":
        """Step 2: the same TIA with a circuit of ``topology`` derived from its response (``z_t_ohm``,
        ``bandwidth_hz`` and ``q`` or ``peaking_db``) and its loading, as :meth:`from_response` builds it.

        Each stated figure the circuit models is handed over: its noise forms move to ``stated``, for comparison, and are not drawn;
        an averaged figure calibrates the circuit's amplifier noise. A spectral figure (``noise_a_per_rthz``) is
        compared only, not calibrated to: the circuit's noise is its own at its device values, beside the stated one in
        :meth:`figures`. The curve moves to ``stated`` and, since no TIA
        topology models a large-signal law yet, stays in the run with a :class:`~linkelf.warn.NotFromCircuitWarning` (with
        ``circuit_compression`` on). The stated response is unchanged: the circuit gives it back, to rounding.

        Parameters
        ----------
        topology : type
            A class of the contract (:class:`~linkelf.core.signal.analog.tia_contract.TiaCircuit`):
            :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`, or another.
        port, buffer_gain, buffer_pole_ratio, buffer_e_n_v_per_rthz
            As :meth:`from_response` takes them: the pin form, and an output buffer after the loop (its pole at 1.5 times the
            bandwidth by default; None for the loop alone).
        **device
            What the topology needs beside the response and the loading (a shunt-feedback circuit's ``gbp_hz``, ``a0`` or ``c_f_f``,
            ``g_m_s`` with ``gamma``, its noise values).

        Returns
        -------
        Tia

        Raises
        ------
        UnrealizableResponse
            No circuit of the topology gives the response (a one-pole TIA on a shunt-feedback circuit; past the
            transimpedance limit of ``gbp_hz``).
        ValueError
            A circuit already, a measured TIA, no ``loading``, a flat transimpedance (no bandwidth), a topology not of the contract.

        Examples
        --------
        >>> from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia
        >>> from linkelf.core.signal.analog.tia_contract import TiaLoading
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> sys_ = Tia("tia", tb, 400.0, 40e9, q=2 ** -0.5, loading=TiaLoading(100e-15), averaged_noise_a_per_rthz=12e-12)
        >>> c = sys_.with_circuit(ShuntFeedbackTia)
        >>> round(float(abs(c.z_t(0.0))), 6), c.stated.noise, round(c.circuit.averaged_noise(buffer=c.buffer) * 1e12, 6)
        (400.0, (('averaged_noise_a_per_rthz', 1.2e-11),), 12.0)

        An amplifier of 300 GHz gain-bandwidth product cannot give 400 ohm at 40 GHz on 100 fF (the transimpedance limit), and a
        one-pole TIA has no shunt-feedback circuit:

        >>> sys_.with_circuit(ShuntFeedbackTia, gbp_hz=300e9)
        Traceback (most recent call last):
        ...
        linkelf.core.signal.analog.circuit_contract.UnrealizableResponse: above the transimpedance limit: ...
        >>> Tia("tia", tb, 400.0, 40e9, loading=TiaLoading(100e-15)).with_circuit(ShuntFeedbackTia)
        Traceback (most recent call last):
        ...
        linkelf.core.signal.analog.circuit_contract.UnrealizableResponse: a shunt-feedback TIA's response is second order: ...
        """
        if self.circuit is not None:
            raise ValueError(f"{self.name}: it has a circuit already; with_circuit attaches one to a TIA of its system level")
        if self.sparams is not None:
            raise ValueError(f"{self.name}: a measured TIA (sparams) has no response to derive a circuit from")
        if self.loading is None:
            raise ValueError(f"{self.name}: a circuit is derived from the response and its loading, and its noise needs the loading's "
                             "impedance level: give loading=TiaLoading(c_t_f=...)")
        if self.bandwidth_hz is None:
            raise ValueError(f"{self.name}: a flat transimpedance (no bandwidth_hz) has no response a circuit gives")
        noise = tuple((k, v) for k, v in (("noise_a_per_rthz", float(self.noise_a_per_rthz) or None),
                                          ("averaged_noise_a_per_rthz", self.averaged_noise_a_per_rthz),
                                          ("noise_input_a2_per_hz", self.noise_input_a2_per_hz),
                                          ("noise_output_v2_per_hz", self.noise_output_v2_per_hz)) if v is not None)
        response = TiaResponse(float(self.z_t_ohm), float(self.bandwidth_hz), self.q, self.peaking_db)
        block = type(self).from_response(self.name, self.timebase, r_t_ohm=response.z_t_ohm, c_t_f=self.loading.c_t_f,
                                         c_pd_f=self.loading.c_pd_f, bandwidth_hz=response.bandwidth_hz, q=self.q,
                                         peaking_db=self.peaking_db, topology=topology, port=port,
                                         input_port=None if port is not None else self.input_port, buffer_gain=buffer_gain,
                                         buffer_e_n_v_per_rthz=buffer_e_n_v_per_rthz, buffer_pole_ratio=buffer_pole_ratio,
                                         front_end_temperature_k=self.front_end_temperature_k, quoted_source=self.quoted_source,
                                         circuit_noise=self.circuit_noise, **device)
        averaged = self.averaged_noise_a_per_rthz if block.circuit.has_noise else None   # it calibrates the circuit's own noise
        stated = StatedFigures(response, noise, self.noise_source, self.transfer_curve)
        return dataclasses.replace(block, averaged_noise_a_per_rthz=averaged, stated=stated, loading=self.loading,
                                   noise_source=self.noise_source, circuit_compression=self.circuit_compression)

    def figures(self) -> TiaFigures:
        """Step 3: its circuit's figures beside the stated figures it took over: the circuit's values (each given or
        derived; an e_n calibrated to an averaged figure is derived), its response's (R_T, the bandwidth, f0, Q, the peaking, the input resistance, the gain-bandwidth product), the
        input-referred noise density at 1 MHz and its averaged figure through the whole response (the buffer's included) with its
        quoted source, where its topology models noise.

        Raises
        ------
        ValueError
            A TIA with no circuit.
        """
        if self.circuit is None:
            raise ValueError(f"{self.name}: figures() reads a circuit's figures; attach one first (with_circuit)")
        c = self.circuit
        given = set(c.given())
        if self.averaged_noise_a_per_rthz is not None and self.circuit_noise:
            given.discard("e_n_v_per_rthz")                   # set by the calibration to the averaged figure, not given
        figs = [Figure(n, v, u, "given" if n in given else "derived") for n, v, u in c.values()]
        figs += [Figure(n, v, u, "derived") for n, v, u in c.response_figures()]
        if self.buffer is not None:
            figs.append(Figure("whole_z_t_ohm", float(abs(c.transfer(np.zeros(1))[0]) * self.buffer.gain), "ohm", "derived"))
            f3, pk = _whole_figures(self.filter.zpk)
            figs += [Figure("whole_bandwidth_hz", f3, "Hz", "derived"), Figure("whole_peaking_db", pk, "dB", "derived")]
        if c.has_noise:
            figs.append(Figure("input_noise_a_per_rthz", float(np.sqrt(c.input_density(np.array([1e6]))[0])), "A/rtHz", "derived"))
            source = self.quoted_source if self.pin_form else None
            if not self.pin_form or source is not None:
                buffer = (self.buffer if self.buffer is not None and (self.buffer.bandwidth_hz is not None
                                                                       or float(self.buffer.e_n_v_per_rthz) > 0) else None)
                figs.append(Figure("averaged_noise_a_per_rthz", c.averaged_noise(source, buffer=buffer), "A/rtHz", "derived"))
        return TiaFigures(tuple(figs), _stated_tia(self))

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        lv = self.filter.linear(f_hz)
        sources = []
        nyquist = 0.5 / self.timebase.dt_s
        bn = self.block_noise()
        if bn.input is not None and self._input_level() is not None:
            sources.append(NS.to_noise_source(NS.refer(bn.input, self.transfer, f_hz, nyquist), f_hz, nyquist))
        if bn.output is not None:
            sources.append(NS.to_noise_source(bn.output, f_hz, nyquist))
        return LinearView(f_hz=f_hz, h=lv.h, noise=tuple(sources), note=f"V/A; {lv.note}")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return self.filter.init_state(timebase, rng)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.unit != "A":
            raise ValueError(f"{self.name} takes a current (unit 'A'), not unit {chunk.unit!r}")
        r = self.filter.forward(chunk, state, settings)
        return dataclasses.replace(r, out=dataclasses.replace(r.out, unit="V"))


@dataclass
class TxDriver(SparamsOption):
    """Transmitter output stage: a gain and one pole (or a Bessel-Thomson response), on PAM symbols or on a waveform.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    bandwidth_hz : float
        The -3 dB frequency of the analog response: the pole's, or the Bessel-Thomson's with ``response="bessel-thomson"``.
    gain : float, default 1
        ``kind="symbols"``: the output swing, the peak level in V, so the outer levels are at +-gain
        (peak to peak 2 gain). ``kind="waveform"``: the gain in V/V; a negative one, an inverting stage, is taken as given.
    kind : {"symbols", "waveform"}, default "symbols"
        ``"symbols"``: the first block of a link. It takes a ``"symbols"`` chunk and holds each
        level for the UI. ``"waveform"``: it follows a :class:`~linkelf.blocks.transmitter.PamTransmitter`
        (which then owns the Tx FFE, noise and jitter) and takes a ``"waveform"`` chunk.
    n_levels : int, default 4
        ``kind="symbols"`` only.
    rlm : float, default 1
        Level separation mismatch ratio on the PAM levels (:func:`~linkelf.core.signal.sources.stimulus.rlm_levels`,
        PAM4), ``kind="symbols"`` only: a waveform carries no levels to move.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"
        Where the mismatch moves the inner levels: towards the middle, or towards the outer levels (the
        direction of a compressing driver). Both give the same R_LM. The default is provisional, as
        :func:`~linkelf.core.signal.sources.stimulus.rlm_levels` says.
    sparams : path or two-port block, optional
        A measurement of the block, with ``kind="waveform"`` behind a transmitter, because symbols are not waves.
        It then offers the two-port view and only that one, joins the adjacent section, and needs no
        ``bandwidth_hz`` (:class:`~linkelf.blocks.network.SparamsOption`).
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    output_port : TxPort, optional
        The source a section starting after this block sees: its output impedance and whether it is Thevenin
        or Norton. Used only when a section starts here.
    response : {"pole", "bessel-thomson"}, default "pole", keyword only
        The analog response's form at ``bandwidth_hz``: one pole, as before, or a Bessel-Thomson low-pass of
        ``response_order`` set by its -3 dB frequency (:func:`~linkelf.core.operators.filters.bessel_thomson_3db_zpk`), the
        maximally flat delay a linear driver's response is often modelled by. Another name is refused, with a
        ValueError, as an order below 1 is.
    response_order : int, default 4, keyword only
        The Bessel-Thomson's order, with ``response="bessel-thomson"``.
    noise : tuple of NoiseSource, default ()
        Voltage sources at the block's output, output-referred, as ``noise_output_v2_per_hz`` is: the block draws them (Notes). A timing
        source is refused: jitter goes to the transmitter or a sampler.
    noise_v_per_rthz : float, default 0, keyword only
        Its own noise, input-referred and flat (V/sqrt(Hz), the differential voltage at its input), through its response and, in a
        time-domain run, its curve. ``kind="waveform"`` only: a driver of symbols has no input voltage (give its noise output-referred).
    noise_input_v2_per_hz : Psd, table or callable, optional, keyword only
        Its own noise, input-referred, a one-sided spectrum in V^2/Hz: a :class:`~linkelf.core.noise.declarations.Psd`, a table
        ``(f_hz, density)`` (linear between its points, 0 above its last frequency) or a callable ``density(f_hz)``. Summed with
        ``noise_v_per_rthz`` into one source; ``kind="waveform"`` only.
    noise_output_v2_per_hz : Psd, table or callable, optional, keyword only
        Its own noise, output-referred, a one-sided spectrum in V^2/Hz in the same forms: the density of the voltage it drives into a
        matched load (the waveform's own unit, as its ``output_port`` and the section after it read the waveform; an open-circuit figure
        is twice the voltage, four times the density). Added after its response and its curve, so its curve does not compress it.
    quoted_load : QuotedLoad, optional, keyword only
        The load its response (``bandwidth_hz``, ``response``) and gain were quoted into
        (:class:`~linkelf.core.signal.analog.driver_circuit.QuotedLoad`, the twin of a TIA's quoted source): a data sheet's 50 ohm per leg, with or without the stage's own C_out on its pad. A port of another resistance
        warns (the response is taken at another load). Quoted with C_out, the response holds C_out's pole, and a capacitance beside it
        warns: on its output port, or on the first shunt element of the piece after it (a package's die pad, its ball where it is
        turned round; a shunt capacitance; a section's first piece's), where the link holds it as a number. None (the default): not
        stated, nothing checked.

    Notes
    -----
    Linear view: h = gain / (1 + j f / bandwidth_hz), or gain times the Bessel-Thomson, as the discretized filter (the bilinear
    transform); for ``kind="symbols"`` also the hold, so the input is one level per UI, as for
    :class:`~linkelf.blocks.transmitter.PamTransmitter`. With ``rlm != 1`` the block is not linear in
    the signal and it offers the process view only (the statistical engine keeps R_LM as its A_s).

    **Compression** goes in the block's curve slot, on its output (:meth:`~linkelf.blocks.base.Block.with_curve`): a tanh fitted to
    the 1 dB point or the intercept (:meth:`TransferCurve.compression <linkelf.blocks.stages.TransferCurve.compression>`), or to a
    data sheet's total harmonic distortion at full swing (:meth:`TransferCurve.compression_from_thd
    <linkelf.blocks.stages.TransferCurve.compression_from_thd>`). With a curve that is not linear the statistical engine refuses the
    link and the time-domain engine runs it, the driver's filter first and then its curve.

    **Its own noise** (the driver half): an input-referred density (``noise_v_per_rthz``, flat,
    and ``noise_input_v2_per_hz``, summed into one source ``<name>.input_noise``) and an output-referred one
    (``noise_output_v2_per_hz``, ``<name>.output_noise``, and the sources of ``noise``), the forms of a TIA's and a CTLE's.
    The block draws them itself, as a CTLE does (``realizes_noise``): in a time-domain run the input-referred source joins
    its input, before its response and its curve, so it is filtered and compressed with the signal, and the output-referred ones join
    its output after both; each on a grid of 4,097 points from 0 to fs / 2, drawn by a shaping filter of 4,096 points from the block's
    own generator (the input's first, then each output source in turn), so a driver's noise moves no other block's draws. A statistical
    walk weighs them all at its output, the input-referred one through the block's sampled response, gain included: |H(f)|^2 S(f).
    With no form given the block draws nothing and its state is its filter's, so a run is as before to the bit. :meth:`quiet` gives the
    same driver with none. A bypassed driver draws nothing. Once its noise is in the waveform it moves each edge's crossing by the
    noise's value over the edge's slope there, a random jitter the run holds of itself; it is not a second jitter to state on the
    transmitter.

    Not modelled: anything else a driver does. No Tx FFE or jitter of its own (they stay in ``PamTransmitter``), no asymmetric
    mismatch (ES_1 != ES_2) or level skew (R_LM moves the PAM levels, it is not a transfer curve), no rise-fall asymmetry. Without
    ``output_port`` or ``sparams``, no output impedance and no back-reflection.

    Raises
    ------
    ValueError
        A ``kind`` or ``response`` not listed, an order below 1, a level mismatch on a waveform, ``sparams`` on a driver of symbols, no
        ``bandwidth_hz`` and no ``sparams``; any of its noise with ``sparams`` (a network section draws none); an input-referred form on
        a driver of symbols; a source in ``noise`` that is not a voltage; a negative ``noise_v_per_rthz``; a spectrum that is none of a
        Psd, a table or a callable; a ``quoted_load`` that is not a QuotedLoad.

    Warns
    -----
    TxFrontEndDoubleCountWarning
        Two forms of its own noise on the one block, when it is built: each is drawn and added, so the same noise may be counted twice.
        Once: a copy of it with the same forms (``dataclasses.replace``, :meth:`with_curve`) does not warn again. In a link (raised by
        :class:`~linkelf.blocks.link.Link`): a transmitter's noise per symbol or its own edge right before it, its output stage; a
        ``quoted_load`` of another resistance than its port's; a capacitance on its output port or on the first shunt element after it
        (a package's die pad, a shunt capacitance) beside a response quoted with C_out.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tx = TxDriver("tx", tb, bandwidth_hz=60e9, gain=0.4)
    >>> r = tx.process(Chunk(np.array([3, 0]), 5, tb, "symbols", ""), tx.init_state(tb, None))
    >>> r.out.start, r.out.n, r.out.unit
    (80, 32, 'V')
    >>> sorted(TxDriver("tx", tb, bandwidth_hz=60e9, rlm=0.95).views)
    ['process']
    >>> bt = TxDriver("drv", tb, bandwidth_hz=45e9, kind="waveform", response="bessel-thomson")
    >>> (z,) = bt.filter.zpk                                                       # the analog response, one Zpk
    >>> round(float(20 * np.log10(abs(zpk_response(45e9, z)))), 4), len(z.poles_rad_s)
    (-3.0103, 4)

    Its own noise, output-referred, white at 10 nV/sqrt(Hz) into a matched load to fs / 2:

    >>> fs2 = 0.5 / tb.dt_s
    >>> nd = TxDriver("drv", tb, bandwidth_hz=45e9, kind="waveform", noise_output_v2_per_hz=([0.0, fs2], [1e-16, 1e-16]))
    >>> [s.source_id for s in nd.linear([1e9]).noise], nd.realizes_noise, nd.quiet().linear([1e9]).noise
    (['drv.output_noise'], True, ())
    """

    name: str
    timebase: TimeBase
    bandwidth_hz: float | None = None
    gain: float = 1.0
    kind: str = "symbols"
    n_levels: int = 4
    rlm: float = 1.0
    rlm_direction: str = "inner-in"
    noise: tuple = ()
    noise_dependent = False
    #: its process view draws its own noise, ``noise`` among it (the driver half): a time-domain run takes it
    realizes_noise = True
    KNOBS = (Knob("gain", "value"), Knob("bandwidth_hz", "value", "Hz"), Knob("rlm", "value"))
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    output_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)
    response: str = field(default="pole", kw_only=True)
    response_order: int = field(default=4, kw_only=True)
    noise_v_per_rthz: float = field(default=0.0, kw_only=True)
    noise_input_v2_per_hz: object = field(default=None, kw_only=True)
    noise_output_v2_per_hz: object = field(default=None, kw_only=True)
    quoted_load: QuotedLoad | None = field(default=None, kw_only=True)
    _drawn: tuple = field(default=((), ()), init=False, repr=False)

    def __post_init__(self):
        if self.kind not in ("symbols", "waveform"):
            raise ValueError('kind must be "symbols" or "waveform"')
        if self.response not in _DRIVER_RESPONSES:
            raise ValueError(f"{self.name}: response is one of {_DRIVER_RESPONSES}, not {self.response!r}")
        if self.response == "bessel-thomson" and int(self.response_order) < 1:
            raise ValueError(f"{self.name}: a Bessel-Thomson response's order is 1 or more, not {self.response_order!r}")
        if self.kind == "waveform" and self.rlm != 1:
            raise ValueError(f"{self.name}: a level mismatch needs the PAM levels, kind='symbols'")
        rlm_levels(self.n_levels, self.rlm, rlm_direction=self.rlm_direction)     # checks the mismatch
        if self.quoted_load is not None and not isinstance(self.quoted_load, QuotedLoad):
            raise ValueError(f"{self.name}: quoted_load is a QuotedLoad, not {type(self.quoted_load).__name__}")
        _spectrum(self.name, "noise_input_v2_per_hz", self.noise_input_v2_per_hz)            # checks the forms given
        _spectrum(self.name, "noise_output_v2_per_hz", self.noise_output_v2_per_hz)
        if not float(self.noise_v_per_rthz) >= 0:
            raise ValueError(f"{self.name}: noise_v_per_rthz is 0 or more, not {self.noise_v_per_rthz!r}")
        self.noise = tuple(self.noise)
        if self.noise and same_quantity(self.noise) != "voltage":
            raise ValueError(f"{self.name}: a driver's noise sources are voltages at its output; timing goes to the transmitter or a "
                             "sampler")
        if self.kind == "symbols" and (self.noise_v_per_rthz or self.noise_input_v2_per_hz is not None):
            raise ValueError(f"{self.name}: a driver of symbols has no input voltage to refer its noise to; give it output-referred "
                             "(noise_output_v2_per_hz)")
        if self.sparams is not None:
            if self.kind != "waveform":
                raise ValueError(f"{self.name}: a measured driver takes a waveform, kind='waveform' behind a "
                                 "transmitter: symbols are not waves")
            if self._noise_forms():
                raise ValueError(f"{self.name}: a network section draws no noise; declare it at the block after it")
            self._take_sparams()
            self.filter = None
            return
        self._no_sparams_options()
        if self.bandwidth_hz is None:
            raise ValueError(f"{self.name}: give bandwidth_hz, or sparams")
        self.views = frozenset({"linear", "process"} if self.rlm == 1 else {"process"})
        self.filter = RationalFilter(self.name, _driver_response(self.gain, self.bandwidth_hz, self.timebase, self.response,
                                                                 self.response_order), self.timebase)
        self._drawn = self._draws()
        self._warn_forms(_rebuilt_from(self))
        _warn_noise_tables(self, _rebuilt_from(self))

    @property
    def input_kinds(self):
        return frozenset({self.kind})

    # ------------------------------------------------------------------ its noise (the driver half)

    def _noise_forms(self) -> tuple[str, ...]:
        """The forms of its own noise given, by the field that gives each."""
        return tuple(name for name, on in (
            ("noise_v_per_rthz", bool(self.noise_v_per_rthz)), ("noise_input_v2_per_hz", self.noise_input_v2_per_hz is not None),
            ("noise_output_v2_per_hz", self.noise_output_v2_per_hz is not None), ("noise", bool(self.noise))) if on)

    def _warn_forms(self, before=None) -> None:
        """Warn of two forms, once: not again on a copy with the same forms (``dataclasses.replace``)."""
        forms = self._noise_forms()
        if isinstance(before, TxDriver) and before._noise_forms() == forms:
            return
        if len(forms) > 1:
            _warn_outside(f"{self.name}: its noise is given in {len(forms)} forms ({', '.join(forms)}), and each is drawn and added, "
                          "so the same noise may be counted twice: keep one",
                          TxFrontEndDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)

    def _draws(self) -> tuple:
        """``(input, output)``: the sources it draws, each on its grid, the input-referred one at its input and the output-referred
        ones (``noise_output_v2_per_hz``, ``noise``) at its output."""
        if not self._noise_forms():
            return (), ()
        grid = np.linspace(0.0, 0.5 / self.timebase.dt_s, _CTLE_NOISE_POINTS)
        flat = float(self.noise_v_per_rthz) ** 2
        spec = _spectrum(self.name, "noise_input_v2_per_hz", self.noise_input_v2_per_hz)
        inputs = ()
        if flat or spec is not None:
            psd = np.full(grid.shape, flat) + (_values(spec, grid) if spec is not None else 0.0)
            inputs = (NoiseSource.voltage(f"{self.name}.input_noise", f_hz=grid, psd_v2_per_hz=psd),)
        out_spec = _spectrum(self.name, "noise_output_v2_per_hz", self.noise_output_v2_per_hz)
        outputs = () if out_spec is None else (
            NoiseSource.voltage(f"{self.name}.output_noise", f_hz=grid, psd_v2_per_hz=_values(out_spec, grid)),)
        return inputs, outputs + self.noise

    def _output_referred(self) -> tuple:
        """Every source it draws, referred to its output: the input-referred one through its sampled response, gain included."""
        inputs, outputs = self._drawn
        if not inputs:
            return outputs
        f = inputs[0].spectrum.f_hz
        h2 = np.abs(sos_response(self.filter.sos, f, 1 / self.timebase.dt_s)) ** 2
        return tuple(NoiseSource.voltage(s.source_id, f_hz=f, psd_v2_per_hz=s.spectrum.psd * h2) for s in inputs) + outputs

    def quiet(self) -> "TxDriver":
        """The same driver with none of its own noise: no form given, no sources in ``noise``; the same response and curve."""
        if not self._noise_forms():
            return self
        return dataclasses.replace(self, noise=(), noise_v_per_rthz=0.0, noise_input_v2_per_hz=None, noise_output_v2_per_hz=None)

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        symbols = (Source("symbols", what="symbols"),) if self.kind == "symbols" else ()
        drawn = self._output_referred()
        noise = (Source("noise", declares=drawn),) if drawn else ()          # drawn by its own code, held at its output
        return (*symbols, Filter("response", self.forward, form=self.filter.zpk, h=self._h if self.rlm == 1 else None),
                self.curve_stage(), *noise)

    def _linear(self, f_hz) -> LinearView:
        if self.rlm != 1:
            raise NotImplementedError(f"{self.name}: with a level mismatch it is not linear in the signal")
        f_hz = np.asarray(f_hz, dtype=float)
        lv = self.filter.linear(f_hz)
        noise = self._output_referred()
        if self.kind == "waveform":
            return dataclasses.replace(lv, noise=noise)
        n = np.arange(self.timebase.samples_per_ui)
        hold = np.exp(-2j * np.pi * f_hz[..., None] * n * self.timebase.dt_s).sum(axis=-1)
        return LinearView(f_hz=f_hz, h=hold * lv.h, noise=noise,
                          note=f"per-symbol response: input is one level per UI at the symbol rate; {lv.note}")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        state = self.filter.init_state(timebase, rng)
        inputs, outputs = self._drawn
        if not (inputs or outputs):                                   # no noise: its filter's state, and nothing drawn (to the bit)
            return state
        fs = 1 / timebase.dt_s
        return {"filter": state,
                "noise_in": tuple(noise_source_stream(s, fs, rng, n_fft=_CTLE_NOISE_FFT) for s in inputs),
                "noise_out": tuple(noise_source_stream(s, fs, rng, n_fft=_CTLE_NOISE_FFT) for s in outputs)}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """Its input (the held levels, for a driver of symbols), the input-referred noise, its response. The output-referred noise
        is added by :meth:`process`, after its curve."""
        if chunk.kind != self.kind:
            raise ValueError(f"{self.name} takes a {self.kind} chunk, not {chunk.kind}")
        noisy = isinstance(state, dict)
        st = dict(state) if noisy else None
        filt = st["filter"] if noisy else state
        if self.kind == "waveform":
            x, start, unit = np.asarray(chunk.values, dtype=float), chunk.start, chunk.unit
        else:
            m = self.timebase.samples_per_ui
            levels = symbol_levels(np.asarray(chunk.values, dtype=np.int64), self.n_levels, rlm=self.rlm,
                                   rlm_direction=self.rlm_direction)
            x, start, unit = hold_upsample(levels, m), chunk.start * m, "V"
        if noisy and st["noise_in"]:
            st["noise_in"], v = noise_read(st["noise_in"], x.size)
            x = x + v
        y, filt = sos_chunk(self.filter.sos, x, filt)
        if noisy:
            st["filter"] = filt
        return ProcessResult(out=Chunk(y, start, self.timebase if self.kind == "symbols" else chunk.timebase, "waveform", unit),
                             state=st if noisy else filt, consumed=chunk.n)

    def process(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        """The step through its stages, then its output-referred noise, after its curve."""
        return self._with_output_noise(self._running())(chunk, state, settings)

    def runner(self):
        return self._with_output_noise(self._running())

    def _with_output_noise(self, run):
        """``run`` with the output-referred noise added to what it gives; ``run`` itself when there is none or the block is bypassed."""
        if self.bypass or self.sparams is not None or not self._drawn[1]:
            return run

        def step(chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
            r = run(chunk, state, settings)
            st = dict(r.state)
            st["noise_out"], v = noise_read(st["noise_out"], r.out.n)
            r.out = dataclasses.replace(r.out, values=np.asarray(r.out.values, dtype=float) + v)
            r.state = st
            return r

        return step


@dataclass
class SwitchingDriver(Block):
    """A switching driver of two levels as its circuit: a CMOS inverter, a stack or a push-pull pair whose output
    switches between its rails on its input's decisions, its circuit one of the topologies of
    :mod:`~linkelf.core.signal.analog.driver_circuit` over the contract
    :class:`~linkelf.core.signal.analog.driver_contract.DriverCircuit`, built from its system level and its
    loading.

    It follows a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels (``input_levels_v``), which keeps the jitter:
    each input edge's time, read to the fraction of a sample from the transmitter's samples, is where its output switches, after
    its direction's delay (the circuit's rise-fall skew between the two, :meth:`DriverCircuit.large_signal
    <linkelf.core.signal.analog.driver_contract.DriverCircuit.large_signal>`), toward its rail through one pole (the pre-driver's
    last stage). Its output levels are +-``swing / 4``, its open-circuit swing at the pin half of it each way into a matched load,
    as a :class:`~linkelf.blocks.network.TxPort`'s waveform is; its source port, ``output_port``, the conducting half's first switch
    and first node, and its further switches and inner nodes (a stack's) the ``rungs`` the section holds before the pin, so the
    section after it (the package's crossing and the junction) runs at the circuit's switch-level ladder. The rails bound the
    swing: the output is the rails whatever the input's size (its large-signal law, its curve :meth:`rails`, which its stage
    lists and which is not linear), so the block has no linear view and the statistical engine refuses a link that holds it, as
    it refuses every curve that is not linear.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    circuit : DriverCircuit
        Its circuit (:mod:`~linkelf.core.signal.analog.driver_circuit`).
    input_levels_v : (float, float), default (-0.5, 0.5)
        The transmitter's two levels, low first.
    output_scale : float, default 1.0
        Its output's levels as a share of its rails, 0 or more: 1 the circuit's. :meth:`small_signal` sets it, for a pass that
        reads what follows the driver at a small swing about its bias (a limiting driver's input at a small swing would not
        switch it as a decision does).

    Notes
    -----
    Each output sample is the waveform's mean over its interval, as the transmitter's samples are, so with no pole and no delay
    the block passes its input's edges to the bit (:func:`~linkelf.core.signal.analog.driver_contract.switching_chunk`). The
    pull-up's and the pull-down's strengths apart are taken as the rise-fall skew, a delay of the rising and the falling
    transitions apart, the section after it running at their mean resistance; their slopes apart are not modelled.

    Not modelled: noise of its own (the junction's k T / C_j, some 70 dB below its swing, is a figure of the circuit, not drawn), a
    supply's tone (the circuit's supply sensitivity is a reported figure; with no clock path's circuit the tone is not modelled and
    the transmitter's periodic jitter is a stated number), more than two levels, a Tx FFE (a segmented driver).

    Raises
    ------
    ValueError
        A circuit that is not a :class:`~linkelf.core.signal.analog.driver_contract.DriverCircuit`, input levels that do not rise,
        an output scale below 0.

    Examples
    --------
    >>> from linkelf.core.signal.analog.driver_contract import DeviceClass, DriveLoad, DriverResponse
    >>> from linkelf.core.signal.analog.driver_circuit import PushPullRingDriver
    >>> core = DeviceClass("core", "thin", 0.8, 0.88, 0.25, 600e-6, 1.0e-9, 0.8e-9, 1.1e-9, 18e-9)
    >>> c = PushPullRingDriver.from_response(DriverResponse(1.6, 13e-12, 53.125e9), DriveLoad((50e-15, 30e-15), (30.0,)), core,
    ...                                      side="inverter")
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
    >>> d = SwitchingDriver("drv", tb, c)
    >>> d.views, round(d.output_port.r_ohm, 3) == round(c.r_out_ohm, 3), d.levels_v
    (frozenset({'process'}), True, (-0.4, 0.4))
    """

    name: str
    timebase: TimeBase
    circuit: object = None
    input_levels_v: tuple = (-0.5, 0.5)
    output_scale: float = 1.0
    views = frozenset({"process"})
    curve_slot = False                       # its curve is its rails, the circuit's own law, not one to replace
    output_port: object = field(init=False, repr=False)

    def __post_init__(self):
        from linkelf.blocks.network import TxPort
        from linkelf.core.signal.analog.driver_contract import DriverCircuit

        if not isinstance(self.circuit, DriverCircuit):
            raise ValueError(f"{self.name}: circuit is a DriverCircuit, not {type(self.circuit).__name__}")
        lo, hi = (float(v) for v in self.input_levels_v)
        if not hi > lo:
            raise ValueError(f"{self.name}: input_levels_v rise, low first, not {self.input_levels_v!r}")
        self.input_levels_v = (lo, hi)
        if not float(self.output_scale) >= 0.0:
            raise ValueError(f"{self.name}: output_scale is 0 or more, not {self.output_scale!r}")
        r, c, _ = self.circuit.drive_ladder()
        self.output_port = TxPort(f"{self.name}_out", r_ohm=float(r), c_f=float(c))

    @property
    def rungs(self) -> tuple:
        """The circuit's further ``(r_ohm, c_f)`` rungs before its pin (a stack's switches and inner nodes,
        :meth:`DriverCircuit.drive_ladder <linkelf.core.signal.analog.driver_contract.DriverCircuit.drive_ladder>`), per leg: the
        section after the block holds them as a series resistance and a shunt capacitance each, before the package."""
        return tuple(self.circuit.drive_ladder()[2])

    @property
    def levels_v(self) -> tuple:
        """Its output's two levels, V: +-swing / 4, times ``output_scale``."""
        a = 0.25 * float(self.circuit.swing_v) * float(self.output_scale)
        return (-a, a)

    def small_signal(self, swing: float) -> "SwitchingDriver":
        """The driver at a small swing, for a small-signal response of what follows it: its output's levels times ``swing``, its
        edges where its input's are (its input at full swing). The twin of
        :meth:`PamTransmitter.small_signal <linkelf.blocks.transmitter.PamTransmitter.small_signal>` for a link whose
        transmitter drives a limiting driver: the small swing is taken at the driver's output, since its output is its rails
        whatever its input's size."""
        return dataclasses.replace(self, output_scale=float(self.output_scale) * float(swing))

    def figures(self):
        """Its circuit's figures (:meth:`DriverCircuit.figures <linkelf.core.signal.analog.driver_contract.DriverCircuit.figures>`)."""
        return self.circuit.figures()

    def no_through(self) -> str:
        return "a switching driver's output is its rails, not its input"

    def _delays(self) -> tuple:
        """Each direction's delay and the pole, samples: the skew split about the larger, so neither is below 0."""
        ls = self.circuit.large_signal()
        dt = self.timebase.dt_s
        half = 0.5 * float(ls.skew_s) / dt
        base = abs(half)
        return base + half, base - half, float(ls.tau_s) / dt

    def rails(self, x):
        """Its static curve: the rail its output settles at for an input level ``x`` held, +-swing / 4 on either side of the
        input's midpoint (0 at it), elementwise. Its large-signal law: the output is the rails whatever the input's size."""
        x = np.asarray(x, dtype=float)
        mid = 0.5 * (self.input_levels_v[0] + self.input_levels_v[1])
        return self.levels_v[1] * np.sign(x - mid)

    def stages(self) -> tuple:
        return (Source("decisions", what="the transmitter's two levels, its edges read to the fraction of a sample"),
                TransferCurve("rails", self.forward, curve=self.rails, takes="the transmitter's level, V",
                              gives="the drive into a matched load, V"))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        from linkelf.core.signal.analog.driver_contract import switching_chunk

        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes the transmitter's waveform, not a {chunk.kind} chunk")
        rise, fall, tau = self._delays()
        y, st = switching_chunk(chunk.values, int(chunk.start), state, levels_in=self.input_levels_v,
                                amplitude=self.levels_v[1], tau_samples=tau, delay_rise_samples=rise,
                                delay_fall_samples=fall)
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "waveform", "V"), state=st, consumed=chunk.n)


@dataclass
class LaserDriver(Block):
    """What drives a directly modulated laser, as its circuit: a current-steering stage or a voltage-mode push-pull one, over the contract
    :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit`, built from the laser's swing, bias and edge on the laser itself and its package.

    It follows a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels, which keeps the jitter, and stands before a :class:`~linkelf.blocks.optical.Vcsel` that takes its port and
    its package (:meth:`laser_port`): the driver's resistance, its capacitance and coil, the bump or the bond wire and the laser's junction are then one circuit, solved together. As a
    :class:`SwitchingDriver`'s, its output switches on its input's decisions, each edge at the time the transmitter's samples say, through one pole: the time constants of its pre-driver's last stage and its inner node together.

    Its output is what its port's waveform is: a Norton port's source current in A about the bias, a Thevenin port's half its open-circuit voltage in V. The two levels are the ones
    that settle the laser at its swing about its bias, so they are not quite symmetric: the laser's voltage follows a curve.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    circuit : LaserDriverCircuit
        :class:`~linkelf.core.signal.analog.laser_driver_circuit.CurrentSteeringLaserDriver`, :class:`~linkelf.core.signal.analog.laser_driver_circuit.PushPullLaserDriver` or another.
    input_levels_v : (float, float), default (-0.5, 0.5)
        The transmitter's two levels, low first, the high one for more light.
    circuit_noise : bool, default True
        Draw the circuit's own noise, at each level's density. Off, the run is the noiseless one to the bit.

    Raises
    ------
    ValueError
        A circuit that is not of the contract, input levels that do not rise.

    Notes
    -----
    Not modelled: the loop that holds the bias, the supplies' noise, an edge whose resistance moves with the gate, more than two levels, an FFE.

    Examples
    --------
    >>> from linkelf.blocks.optical import Vcsel
    >>> from linkelf.core.signal.analog.laser_driver_circuit import PushPullLaserDriver
    >>> from linkelf.core.signal.analog.laser_driver_contract import LaserDriverResponse, LaserLoad
    >>> from linkelf.devices import load_device_table
    >>> from linkelf.profiles.vcsel import laser_package, vcsel_law
    >>> tb, law = TimeBase(ui_s=1 / 32e9, samples_per_ui=32), vcsel_law("micro_1060nm_3um")
    >>> c = PushPullLaserDriver.from_response(LaserDriverResponse(3.4e-3, 5e-3, 32e9), LaserLoad(law, laser_package()), **PushPullLaserDriver.device_from_table(load_device_table("example_finfet")))
    >>> d = LaserDriver("drv", tb, c)
    >>> laser = Vcsel("vcsel", tb, law, 5e-3, **d.laser_port())
    >>> [round(float(abs(e)) ** 2 * 1e3, 3) for e in laser.steady_field(d.levels)]                # mW: 0.73 W/A about the bias
    [1.643, 4.125]
    """

    name: str
    timebase: TimeBase
    circuit: object = None
    input_levels_v: tuple = (-0.5, 0.5)
    circuit_noise: bool = True
    views = frozenset({"process"})
    KNOBS = (Knob("circuit_noise", "flag"),)
    curve_slot = False                       # its curve is its two levels, the circuit's own, not one to replace
    noise_dependent = False
    #: its process view draws its own noise
    realizes_noise = True

    def __post_init__(self):
        from linkelf.core.signal.analog.laser_driver_contract import LaserDriverCircuit

        if not isinstance(self.circuit, LaserDriverCircuit):
            raise ValueError(f"{self.name}: circuit is a LaserDriverCircuit (a CurrentSteeringLaserDriver, a PushPullLaserDriver or another), not {type(self.circuit).__name__}")
        lo, hi = (float(v) for v in self.input_levels_v)
        if not hi > lo:
            raise ValueError(f"{self.name}: input_levels_v rise, low first, not {self.input_levels_v!r}")
        self.input_levels_v = (lo, hi)

    @property
    def output_port(self):
        """Its port, the :class:`~linkelf.blocks.network.TxPort` the laser's block takes: its devices alone, the pad the package's."""
        from linkelf.blocks.network import TxPort

        return TxPort(f"{self.name}_out", r_ohm=float(self.circuit.r_port_ohm), c_f=float(self.circuit.c_port_f), kind=self.circuit.kind)

    def laser_port(self) -> dict:
        """What the :class:`~linkelf.blocks.optical.Vcsel` after it takes: ``drive_port``, ``package`` and ``peaking_h``."""
        return {"drive_port": self.output_port, "package": self.circuit.loading.package, "peaking_h": float(self.circuit.peaking_h)}

    @property
    def _per_source(self) -> float:
        """Its output per unit of its circuit's source."""
        return 1.0 if self.circuit.kind == "norton" else 0.5

    @property
    def output_domain(self) -> str:
        """``"A"`` for a Norton port, ``"V"`` for a Thevenin one."""
        return "A" if self.circuit.kind == "norton" else "V"

    @property
    def levels(self) -> tuple:
        """Its output's two levels, low light first, in ``output_domain``."""
        return tuple(self._per_source * float(x) for x in self.circuit.source_levels)

    def figures(self):
        """Its circuit's figures (:meth:`~linkelf.core.signal.analog.laser_driver_contract.LaserDriverCircuit.figures`)."""
        return self.circuit.figures()

    def quiet(self) -> "LaserDriver":
        """The same driver with no noise."""
        return dataclasses.replace(self, circuit_noise=False)

    def _noise_levels(self) -> tuple:
        """Its noise at its output at the two levels, one-sided, its output's unit squared per Hz."""
        if not (self.circuit_noise and self.circuit.has_noise):
            return 0.0, 0.0
        scale = 1.0 if self.circuit.kind == "norton" else (0.5 * float(self.circuit.r_port_ohm)) ** 2
        return tuple(scale * sum(v[k] for v in self.circuit.noise_a2_per_hz().values()) for k in (0, 1))

    def noise_declarations(self) -> tuple:
        """Its noise over the data, half the time at each level, as a declaration at its output; none without."""
        mean = sum(self._noise_levels()) / 2
        if not mean:
            return ()
        what = "current" if self.circuit.kind == "norton" else "voltage"
        return (NS.NoiseDeclaration(f"{self.name}.circuit_noise", what, NS.FlatDensity(mean), NS.Node(self.name, "output"), referred="output"),)

    def no_through(self) -> str:
        return "a laser driver's output is its levels, not its input"

    def rails(self, x):
        """Its static curve: the level its output settles at for an input held, by the side of the input's midpoint it is on."""
        x = np.asarray(x, dtype=float)
        lo, hi = self.levels
        return 0.5 * (lo + hi) + 0.5 * (hi - lo) * np.sign(x - 0.5 * sum(self.input_levels_v))

    def stages(self) -> tuple:
        noise = self.noise_declarations()
        return (Source("decisions", what="the transmitter's two levels, its edges read to the fraction of a sample"),
                TransferCurve("levels", self.forward, curve=self.rails, takes="the transmitter's level, V", gives=f"the drive, {self.output_domain}")) + (
                    (Source("circuit noise", what="noise", declares=noise),) if noise else ())

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return {"switch": None, "noise": rng.spawn(1)[0].bit_generator.state if any(self._noise_levels()) else None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        from linkelf.core.signal.analog.driver_contract import switching_chunk

        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes the transmitter's waveform, not a {chunk.kind} chunk")
        state = dict(state)
        side, state["switch"] = switching_chunk(chunk.values, int(chunk.start), state["switch"], levels_in=self.input_levels_v, amplitude=1.0,
                                                tau_samples=float(self.circuit.tau_before_s) / self.timebase.dt_s, delay_rise_samples=0.0, delay_fall_samples=0.0)
        lo, hi = self.levels
        y = 0.5 * (lo + hi) + 0.5 * (hi - lo) * side
        if state["noise"] is not None:
            rng = np.random.Generator(np.random.PCG64())
            rng.bit_generator.state = state["noise"]
            n_lo, n_hi = self._noise_levels()
            y = y + np.sqrt(0.5 / self.timebase.dt_s * np.maximum(n_lo + 0.5 * (1 + side) * (n_hi - n_lo), 0.0)) * rng.standard_normal(chunk.n)
            state["noise"] = rng.bit_generator.state
        return ProcessResult(out=Chunk(y, chunk.start, chunk.timebase, "waveform", self.output_domain), state=state, consumed=chunk.n)


class StatedDriverFfe(NamedTuple):
    """The stated figures a :class:`DriverFfe`'s circuit took over (:meth:`DriverFfe.with_circuit`), compared in
    :meth:`DriverFfe.figures`.

    Attributes
    ----------
    pole_hz : float, optional
        The stated ``pole_hz``: the least the circuit's own pole may be.
    output_ohm : float or callable, optional
        The stated ``output_ohm``.
    """

    pole_hz: float | None = None
    output_ohm: object = None


@dataclass
class DriverFfe(TxFfe):
    """The Tx FFE in the driver: an analog FIR of segment groups at the output, at its system level or
    with its output stage built from its circuit (:meth:`with_circuit`).

    A transmitter's FFE (role ``"tx_ffe"`` of the equalizer contract, :class:`~linkelf.blocks.equalizer.TapEqualizer`) built by its
    driver rather than its DSP: each tap is a group of the driver's segments driving a delayed copy of the data, and the copies add
    at the output node (:mod:`~linkelf.core.signal.ams.driver_ffe`; the thesis UCB/EECS-2016-178, Ch. 2). It goes where a
    :class:`~linkelf.blocks.tx_dsp.TxFfe` goes, a :class:`~linkelf.blocks.transmitter.PamTransmitter`'s ``ffe``, since the taps are
    retimed on the transmitter's clock: every tap shares that clock's jitter, the transmitter's own, and adds only its own.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    taps : array_like, default (1,)
        The taps asked, one per UI, as :class:`~linkelf.blocks.tx_dsp.TxFfe`'s: from the designs' solve, zero forcing or MMSE on the
        link's pulse (:func:`~linkelf.core.signal.dsp.taps.zf_ffe`, :func:`~linkelf.core.signal.dsp.adapt.solve_taps`), on this
        block's basis where it has one (:meth:`tap_basis`). Two taps (a main and one post-cursor) is the thesis's driver (PDF p. 40);
        any number is taken.
    segments : int, optional, keyword only
        N, the driver's segments: each tap a whole number of them, the main tap the rest, so the weights realized are k / N with
        magnitudes adding to 1 (:func:`~linkelf.core.signal.ams.driver_ffe.driver_weights`; the thesis's 15, PDF p. 40). None (the
        default): continuous weights.
    normalize_peak : bool, default False, keyword only
        The weights normalized to the driver's peak, sum |c| = 1, every segment driving; ``segments`` implies it. False: the taps as
        asked, which a design normalizes itself (the designs divide their zero-forced taps by the sum of their magnitudes).
    tap_skew_ui : tuple of float, default (), keyword only
        Each tap's delay error in UI, positive later, one per tap: its path's static skew against the others (the thesis matches the
        three buffer chains' delays, PDF p. 41, to a residue). Empty: none.
    tap_jitter_rms_ui : float or tuple of float, default 0, keyword only
        Each tap's own random jitter, RMS in UI, white and independent from tap to tap and from the clock (its flop's and buffer's):
        one value for every tap, or one per tap. Only the uncorrelated part: the clock's jitter, which every tap shares, is the
        transmitter's (Warns).
    pole_hz : float, optional, keyword only
        The output node's pole, which every tap's current sees (the pad's and the ESD's capacitance against the termination: about
        4 GHz from 1.3 pF in the thesis's test chip, PDF p. 46). None: none. A :class:`TxDriver` right after the transmitter, its
        output stage, holds the node's pole in its own response: give it in one place (Warns).
    output_ohm : float or callable, optional, keyword only
        The driver's output impedance per leg: a number (the shunt-branch driver keeps its termination at every setting, the thesis's
        about 52 ohm, PDF p. 47) or a function of the weights applied, ``output_ohm(taps)``, for a driver whose impedance moves with
        its setting. Reported (:attr:`output_impedance_ohm`) for the port that drives the link (:class:`~linkelf.blocks.network.TxPort`
        ``r_ohm``); the block does not change the port. None: not stated.
    swing_v : float, optional, keyword only
        The driver's swing for its circuit: the differential amplitude at a matched receiver with every segment driving one way, V. A
        :class:`~linkelf.blocks.transmitter.PamTransmitter` that holds the block sets it to its own outer level. No effect with no circuit.
    loading : DriverFfeLoading, optional, keyword only
        What its output drives (:class:`~linkelf.core.signal.analog.driver_ffe_contract.DriverFfeLoading`: the pad and the line), required
        to attach a circuit.
    circuit : DriverFfeCircuit, optional, keyword only
        The circuit its output stage is built from, any topology of the contract; :meth:`with_circuit` derives it. It gives the output
        node's pole and resistance, so ``pole_hz`` and ``output_ohm`` are refused beside it.
    circuit_noise : bool, default True, keyword only
        With a circuit, whether its own noise is drawn (by the transmitter that holds the block).
    stated : StatedDriverFfe, optional, keyword only
        The stated figures its circuit took over.

    Notes
    -----
    **Built with its defaults it is** :class:`~linkelf.blocks.tx_dsp.TxFfe` **to the bit**, in a transmitter and on its own: the taps
    applied as asked, at whole UIs, with no pole (``equalizer_level`` ``"ideal"``). A parameter away from its default makes it
    ``"system"``; bypassed (``"off"``) it is a through, its taps, skews, jitter, pole and circuit's noise all gone. With a circuit it is
    ``"circuit"``.

    **Its circuit** (:mod:`~linkelf.core.signal.analog.driver_ffe_circuit`). :meth:`with_circuit` derives a topology from the
    swing, the number of taps and the segments, on ``loading``. The weights applied are the system level's; they must fill the driver (their
    sizes add to 1). The circuit gives the output node's pole, which every engine and the solve's basis then read, its output resistance,
    its noise and its power. A stated ``pole_hz`` becomes the least that pole may be. When the swing, the taps' number, the segments or the
    loading moves, the block derives the circuit again with the same devices. The noise is white through the pole: the
    transmitter draws it per sample ahead of the pole, after every other draw, and the walk carries its density to the decision. The taps' skews and jitter stay stated figures: their flops and buffers are not part of the circuit.

    **The weights** (:meth:`realized_taps`): the taps asked go to the segments, which apply :attr:`weights`; with ``segments`` or
    ``normalize_peak`` the swing the cursor gives up to fit the other taps at the same peak is :attr:`swing`
    (:func:`~linkelf.core.signal.ams.driver_ffe.swing_share`). ``taps`` stays what was asked; a transmitter's ``ffe_taps`` are the
    weights applied.

    **In a transmitter** (the time domain): with no skew and no tap jitter the transmitter runs its FIR on the levels and holds the
    sum, as with a DSP FFE; with either, each tap's stream c_k a[n - k] is held on its own, its edges moved by the clock's offset (the
    transmitter's jitter), its skew and its own draw, and the holds add (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_chunk`;
    a fraction of a sample by the hold's linear blend); then the transmitter's edge and the node's pole. The transmitter's DAC and
    memoryless DPD act on a per-UI sum that a driver with its own tap timing does not form, and ``jitter_point="symbol"`` moves the
    symbols before the taps, which a driver retimes: each is refused beside a skew or a tap jitter. A skew past the transmitter's
    ``max_offset_ui`` is refused too; a draw that takes a tap past it is clipped and counted (``"jitter_clipped"``). Each tap's jitter
    is drawn from the transmitter's generator after everything it drew before, so with none given no other draw moves.

    **The statistical walk** takes the weights applied, each tap's skew in the pulse (:func:`~linkelf.core.signal.ams.driver_ffe.driver_pulse`)
    and the pole on the path's response, so its pulse is the time domain's; a tap's own jitter as a Gaussian voltage noise at the
    decision, each tap's moves exact under the transmitter's hold, weighted by its weight squared
    (:func:`~linkelf.core.signal.ams.driver_ffe.tap_jitter_autocorrelation`; to first order the step's slope), added to the
    transmitter's noise (``sigma_TX``; in Annex 178A's placement a density through the Rx FFE). The transmitter's jitter in edge mode is read at its edges as before, on the
    taps' unskewed edges: a skew's move of where the clock's jitter acts is second order and left out.

    On its own (process view, one value per UI) it runs its FIR with the weights applied, as a DSP FFE; a skew, a tap jitter or a
    pole acts on the waveform and is refused there: put it in a transmitter.

    Raises
    ------
    ValueError
        Form ``"2d_lut"`` or floating banks (a DSP FFE's); ``segments`` not a whole number of 1 or more, or taps other than the main
        taking more than N segments; skews not one per tap or not finite; a tap jitter negative, not finite or not one per tap; a pole
        not between 0 and fs / 2; an output impedance not above 0; taps with no magnitude to normalize. On its own, a chunk with a skew,
        a tap jitter or a pole. In a transmitter: as the Notes say. A circuit not of the contract, given by its own values that are not
        this block's, beside a ``pole_hz`` or an ``output_ohm``, or with weights it cannot apply; a loading or a swing out of its range;
        stated figures with no circuit.
    UnrealizableResponse
        A setting for which no circuit of its topology exists.

    Warns
    -----
    JitterDoubleCountWarning
        Raised by the transmitter it is in: a tap's own jitter equal to the transmitter's random jitter, the clock's: a
        tap's own is only its uncorrelated part.
    TxFrontEndDoubleCountWarning
        Raised by the link: its pole beside the response of a :class:`TxDriver` right after its transmitter (the same node's pole
        given twice).

    Examples
    --------
    >>> from linkelf.blocks.transmitter import PamTransmitter
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> d = DriverFfe("drv_ffe", tb, taps=(0.75, -0.375), segments=15)
    >>> d.realized_taps().tolist(), d.codes.tolist(), d.equalizer_level, round(d.swing.main_db, 3)
    ([0.6666666666666666, -0.3333333333333333], [10, -5], 'system', -3.522)
    >>> plain = DriverFfe("drv_ffe", tb, taps=(0.8, -0.2))
    >>> x = np.array([0, 3, 3, 1, 0, 2])
    >>> a = PamTransmitter("tx", tb, ffe=plain).process(Chunk(x, 0, tb, "symbols", ""), PamTransmitter("tx", tb, ffe=plain).init_state(tb, None))
    >>> dsp = PamTransmitter("tx", tb, ffe=TxFfe("dsp", tb, taps=(0.8, -0.2)))
    >>> b = dsp.process(Chunk(x, 0, tb, "symbols", ""), dsp.init_state(tb, None))
    >>> plain.equalizer_level, bool(np.array_equal(a.out.values, b.out.values))
    ('ideal', True)
    """

    segments: int | None = field(default=None, kw_only=True)
    normalize_peak: bool = field(default=False, kw_only=True)
    tap_skew_ui: tuple = field(default=(), kw_only=True)
    tap_jitter_rms_ui: object = field(default=0.0, kw_only=True)
    pole_hz: float | None = field(default=None, kw_only=True)
    output_ohm: object = field(default=None, kw_only=True)
    swing_v: float | None = field(default=None, kw_only=True)
    loading: DriverFfeLoading | None = field(default=None, kw_only=True)
    circuit: DriverFfeCircuit | None = field(default=None, kw_only=True)
    circuit_noise: bool = field(default=True, kw_only=True)
    stated: StatedDriverFfe | None = field(default=None, kw_only=True)
    KNOBS = (Knob("taps", "taps"), Knob("segments", "value"), Knob("normalize_peak", "flag"), Knob("tap_skew_ui", "value", "UI"),
             Knob("tap_jitter_rms_ui", "value", "UI"), Knob("pole_hz", "value", "Hz"), Knob("circuit_noise", "flag"))
    weights: DriverWeights = field(init=False, repr=False)

    def __post_init__(self):
        super().__post_init__()
        if self.form != "taps":
            raise ValueError(f"{self.name}: a driver's FFE is its taps (form 'taps'); a 2D LUT is a DSP FFE's (TxFfe)")
        if self.floating_banks:
            raise ValueError(f"{self.name}: a driver's taps are its segment groups, one per UI from the first; floating banks are a DSP "
                             "FFE's (TxFfe)")
        n = self.taps.size
        if self.segments is not None:
            if isinstance(self.segments, bool) or int(self.segments) != self.segments or int(self.segments) < 1:
                raise ValueError(f"{self.name}: segments is a whole number of 1 or more, not {self.segments!r}")
            self.segments = int(self.segments)
        skew = np.atleast_1d(np.asarray(self.tap_skew_ui, dtype=float)).ravel() if np.size(self.tap_skew_ui) else np.zeros(0)
        if skew.size and (skew.size != n or not np.all(np.isfinite(skew))):
            raise ValueError(f"{self.name}: tap_skew_ui is one finite delay per tap ({n}), not {self.tap_skew_ui!r}")
        self.tap_skew_ui = tuple(float(x) for x in skew)
        jit = np.atleast_1d(np.asarray(self.tap_jitter_rms_ui, dtype=float)).ravel()
        if jit.size not in (1, n) or not np.all(np.isfinite(jit)) or np.any(jit < 0):
            raise ValueError(f"{self.name}: tap_jitter_rms_ui is 0 or more, one value or one per tap ({n}), not {self.tap_jitter_rms_ui!r}")
        self.tap_jitter_rms_ui = float(jit[0]) if jit.size == 1 else tuple(float(x) for x in jit)
        if self.pole_hz is not None:
            self.pole_hz = float(self.pole_hz)
            pole_sos(self.pole_hz, 1.0 / self.timebase.dt_s)                     # checks it
        if self.output_ohm is not None and not callable(self.output_ohm) and not float(self.output_ohm) > 0:
            raise ValueError(f"{self.name}: output_ohm is above 0, or a function of the weights, not {self.output_ohm!r}")
        self.weights = driver_weights(self.taps, segments=self.segments, normalize=bool(self.normalize_peak))
        self._take_circuit()

    # ------------------------------------------------------------------ its circuit

    def _asked_response(self, pole_hz=None) -> DriverFfeResponse:
        return DriverFfeResponse(float(self.swing_v), int(self.taps.size), self.segments, pole_hz)

    def _take_circuit(self) -> None:
        """Its circuit at this block's settings: as it is where it gives them, derived again where one moved."""
        if self.swing_v is not None and not (math.isfinite(self.swing_v) and self.swing_v > 0):
            raise ValueError(f"{self.name}: swing_v is above 0, not {self.swing_v!r}")
        if self.loading is not None:
            c, r = getattr(self.loading, "c_pad_f", None), getattr(self.loading, "r_t_ohm", None)
            if c is None or r is None or not (math.isfinite(c) and c >= 0 and math.isfinite(r) and r > 0):
                raise ValueError(f"{self.name}: loading is a DriverFfeLoading, a capacitance of 0 or more and a line above 0 ohm, not "
                                 f"{self.loading!r}")
        if self.circuit is None:
            if self.stated is not None:
                raise ValueError(f"{self.name}: stated figures are a circuit's comparison; this block has no circuit")
            return
        if not isinstance(self.circuit, DriverFfeCircuit):
            raise ValueError(f"{self.name}: circuit is a DriverFfeCircuit, a topology of the contract (a SegmentedVoltageDriver, a "
                             f"ShuntBranchDriver, a CurrentModeFfeDriver or another), not {type(self.circuit).__name__}")
        if self.pole_hz is not None or self.output_ohm is not None:
            raise ValueError(f"{self.name}: its circuit gives the output node's pole and resistance; give no pole_hz or output_ohm beside it (a "
                             "stated pole is asked of the circuit when it is attached: with_circuit)")
        if self.swing_v is None:
            self.swing_v = float(self.circuit.response.swing_v)
        need = None if self.stated is None else self.stated.pole_hz
        ask, has, on = self._asked_response(need), self.circuit.response, self.circuit.loading
        moved = self.loading is not None and on is not None and not np.allclose(self.loading, on, rtol=1e-9, atol=0.0)
        same = (math.isclose(ask.swing_v, has.swing_v, rel_tol=1e-9) and ask.n_taps == has.n_taps and ask.segments == has.segments
                and (need is None or has.pole_hz is None or has.pole_hz >= need * (1 - 1e-9)))
        if moved or not same:
            self.circuit = self._derived(self.circuit.with_response, ask, self.loading)
        if self.circuit.pole_hz is not None:
            pole_sos(self.circuit.pole_hz, 1.0 / self.timebase.dt_s)             # checks it against the grid
        if not self.bypass:
            try:
                self.circuit.check_weights(self.weights.taps)
            except ValueError as e:
                raise ValueError(f"{self.name}: {e}") from None

    def _derived(self, make, *args, **kwargs):
        try:
            return make(*args, **kwargs)
        except UnrealizableResponse as e:
            raise UnrealizableResponse(f"{self.name}: {e}") from None

    def with_circuit(self, topology, **device) -> "DriverFfe":
        """The same driver's FFE with its output stage a circuit of ``topology``, derived from its swing, its taps and its segments on its
        ``loading``.

        A stated ``pole_hz`` is asked of the circuit as the least its pole may be, and with ``output_ohm`` moves to ``stated``: the
        circuit's own run in their place, and :meth:`figures` shows both.

        Parameters
        ----------
        topology : type
            A class meeting :class:`~linkelf.core.signal.analog.driver_ffe_contract.DriverFfeCircuit`:
            :class:`~linkelf.core.signal.analog.driver_ffe_circuit.SegmentedVoltageDriver`,
            :class:`~linkelf.core.signal.analog.driver_ffe_circuit.ShuntBranchDriver`,
            :class:`~linkelf.core.signal.analog.driver_ffe_circuit.CurrentModeFfeDriver`, or another.
        **device
            What the topology needs beside: its devices' figures and its supply (``topology.device_from_table`` reads them from a device
            table), its biases, ``c_logic_f``.

        Returns
        -------
        DriverFfe

        Raises
        ------
        ValueError
            A block with a circuit already, with no ``swing_v`` or no ``loading``, weights that do not fill the driver, or a topology that is
            not a class of the contract.
        UnrealizableResponse
            No circuit of the topology gives the swing and the stated pole on the loading (the topology's reason).

        Examples
        --------
        >>> from linkelf.core.signal.analog.driver_ffe_circuit import ShuntBranchDriver
        >>> from linkelf.devices import load_device_table
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> d = DriverFfe("drv_ffe", tb, taps=(0.75, -0.25), segments=16, swing_v=0.2, loading=DriverFfeLoading(100e-15), pole_hz=40e9)
        >>> c = d.with_circuit(ShuntBranchDriver, **ShuntBranchDriver.device_from_table(load_device_table("example_finfet")))
        >>> c.equalizer_level, round(c.pole_in_run_hz / 1e9, 1), c.output_impedance_ohm, c.stated.pole_hz
        ('circuit', 56.0, 50.0, 40000000000.0)
        """
        if self.circuit is not None:
            raise ValueError(f"{self.name}: it has a circuit already; with_circuit attaches one to a driver's FFE of its system level")
        if self.swing_v is None or self.loading is None:
            raise ValueError(f"{self.name}: a circuit is derived from the swing on what the output drives: give swing_v and "
                             "loading=DriverFfeLoading(c_pad_f=..., r_t_ohm=...)")
        if not (isinstance(topology, type) and issubclass(topology, DriverFfeCircuit)):
            raise ValueError(f"{self.name}: a topology is a class of the contract (DriverFfeCircuit), not {topology!r}")
        circuit = self._derived(topology.from_response, self._asked_response(self.pole_hz), self.loading, **device)
        return dataclasses.replace(self, circuit=circuit, stated=StatedDriverFfe(self.pole_hz, self.output_ohm), pole_hz=None, output_ohm=None)

    def without_circuit(self) -> "DriverFfe":
        """The same driver's FFE at its system level: its circuit's pole and resistance as stated figures, no noise of its own. Itself
        with no circuit."""
        if self.circuit is None:
            return self
        return dataclasses.replace(self, circuit=None, stated=None, pole_hz=self.circuit.pole_hz, output_ohm=float(self.circuit.output_ohm))

    def figures(self, *, n_levels: int = 2, levels=None) -> DriverFfeFigures:
        """Its driver's figures, each given or derived, beside the stated ones the circuit took over: the circuit's values, its output
        node's pole and resistance, its noise at the receiver (its density below the pole, and its RMS through it) and its power by part
        with the weights applied to random data at one symbol per UI: of ``n_levels`` equally spaced levels, two unless given (the block does
        not know its transmitter's), or of ``levels``, the outer ones +-1.

        Raises
        ------
        ValueError
            A block with no circuit, or bypassed; a power the circuit refuses to average.
        """
        if self.circuit is None:
            raise ValueError(f"{self.name}: figures() reads a circuit's figures; attach one first (with_circuit)")
        if self.bypass:
            raise ValueError(f"{self.name}: bypassed, no driver runs, so it has no figures")
        c, w = self.circuit, self.weights.taps
        given = set(c.given())
        out = [Figure(n, v, u, "given" if n in given else "derived") for n, v, u in c.values()]
        out.append(Figure("output_ohm", float(c.output_ohm), "ohm", "derived"))
        if c.pole_hz is not None:
            out.append(Figure("pole_hz", float(c.pole_hz), "Hz", "derived"))
        if c.has_noise:
            out.append(Figure("noise_v_per_rthz", math.sqrt(c.noise_v2_per_hz(w)), "V/rtHz", "derived"))
            if c.pole_hz is not None:
                out.append(Figure("noise_rms_v", math.sqrt(c.noise_v2_per_hz(w) * math.pi * c.pole_hz / 2.0), "V", "derived"))
        try:
            power = c.power_w(w, levels=pam_levels(int(n_levels)) if levels is None else levels, f_b_hz=1.0 / self.timebase.ui_s)
        except NotImplementedError:                                                          # a topology that models none
            power = {}
        out += [Figure(f"{k}_power_w", float(v), "W", "derived") for k, v in power.items()]
        st = self.stated or StatedDriverFfe()
        stated = [Figure("pole_hz", float(st.pole_hz), "Hz", "stated")] if st.pole_hz is not None else []
        if st.output_ohm is not None:
            stated.append(Figure("output_ohm", float(st.output_ohm(w) if callable(st.output_ohm) else st.output_ohm), "ohm", "stated"))
        return DriverFfeFigures(out, stated)

    @property
    def pole_in_run_hz(self) -> float | None:
        """The output node's pole every engine reads: its circuit's, or ``pole_hz``; None with none, or bypassed."""
        if self.bypass:
            return None
        return self.pole_hz if self.circuit is None else self.circuit.pole_hz

    @property
    def noise_in_run_v2_per_hz(self) -> float:
        """Its circuit's noise as a run takes it, ahead of the pole, V^2/Hz one-sided; 0 with no circuit, with ``circuit_noise`` off, or
        bypassed."""
        if self.circuit is None or not self.circuit_noise or self.bypass or not self.circuit.has_noise:
            return 0.0
        return float(self.circuit.noise_v2_per_hz(self.weights.taps))

    @classmethod
    def from_post_tap(cls, name, timebase, post, **parameters) -> "DriverFfe":
        """A two-tap driver's FFE from its post-tap alone, its peak normalized: taps (1 - |post|, post), whose magnitudes add to 1, so
        the post-tap is the one free value a search over a 2-tap Tx FFE moves (the brief, "The Tx FFE's taps with a receiver that
        equalizes"). Cheap: no solve, no pulse. Its weights, :attr:`swing` and :meth:`tap_basis` follow; the basis is per unit weight
        and does not depend on the post-tap, so a search takes it once.

        A post-tap of 0 is the ideal through: one tap, (1,), so that in a transmitter every engine gives the transmitter with no Tx
        FFE to the bit; a per-tap parameter (``tap_skew_ui``, ``tap_jitter_rms_ui`` per tap) keeps its main tap's entry.

        Parameters
        ----------
        name : str
        timebase : TimeBase
        post : float
            The post-tap, |post| below 0.5 (the main tap the larger); negative for de-emphasis.
        **parameters
            Its other parameters (``segments``, ``tap_skew_ui``, ``tap_jitter_rms_ui``, ``pole_hz``, ``output_ohm``, ``bypass``).

        Raises
        ------
        ValueError
            A post-tap not finite, or of 0.5 or more in magnitude; ``taps`` or ``normalize_peak`` among ``parameters``.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
        >>> d = DriverFfe.from_post_tap("drv_ffe", tb, -0.2)
        >>> d.realized_taps().tolist(), round(d.swing.main_db, 4), DriverFfe.from_post_tap("drv_ffe", tb, 0.0).taps.tolist()
        ([0.8, -0.2], -1.9382, [1.0])
        """
        p = float(post)
        if not (math.isfinite(p) and abs(p) < 0.5):
            raise ValueError(f"{name}: the post-tap is finite and below 0.5 in magnitude (the main tap the larger), not {post!r}")
        if {"taps", "normalize_peak"} & set(parameters):
            raise ValueError(f"{name}: from_post_tap sets the taps, normalized to the peak; give the others only")
        if p == 0.0:
            kept = {k: (v[:1] if k == "tap_skew_ui" or (k == "tap_jitter_rms_ui" and np.size(v) > 1) else v)
                    for k, v in parameters.items()}
            return cls(name, timebase, taps=(1.0,), **kept)
        return cls(name, timebase, taps=(1.0 - abs(p), p), **parameters)

    # ------------------------------------------------------------------ the equalizer contract

    def realized_taps(self, taps=None) -> np.ndarray:
        """The weights its segments apply for ``taps`` (None: its own): as asked, normalized to the peak, or whole segments
        (:func:`~linkelf.core.signal.ams.driver_ffe.driver_weights`)."""
        if taps is None:
            return self.weights.taps
        return driver_weights(taps, segments=self.segments, normalize=bool(self.normalize_peak)).taps

    @property
    def linear_taps(self) -> np.ndarray:
        """The weights applied, ``(1,)`` bypassed: what a transmitter takes as its ``ffe_taps``."""
        return np.ones(1) if self.bypass else self.weights.taps

    @property
    def codes(self):
        """Each tap's signed number of segments, with ``segments`` given; None for continuous weights."""
        return self.weights.codes

    @property
    def swing(self) -> SwingShare:
        """What the weights applied give up at the driver's peak (:func:`~linkelf.core.signal.ams.driver_ffe.swing_share`)."""
        return swing_share(self.linear_taps)

    @property
    def output_impedance_ohm(self) -> float | None:
        """The output impedance per leg at this setting: its circuit's, ``output_ohm``, or its function of the weights applied; None if
        not stated."""
        if self.circuit is not None:
            return float(self.circuit.output_ohm)
        if self.output_ohm is None:
            return None
        return float(self.output_ohm(self.weights.taps)) if callable(self.output_ohm) else float(self.output_ohm)

    @property
    def skews_ui(self) -> np.ndarray:
        """Each tap's delay error in UI (zeros with none given)."""
        return np.asarray(self.tap_skew_ui, dtype=float) if self.tap_skew_ui else np.zeros(self.taps.size)

    @property
    def jitters_ui(self) -> np.ndarray:
        """Each tap's own random jitter, RMS in UI."""
        return np.broadcast_to(np.asarray(self.tap_jitter_rms_ui, dtype=float), (self.taps.size,)).copy()

    @property
    def per_tap_timing(self) -> bool:
        """Whether each tap's edges are held on their own: a skew or a tap jitter, not bypassed."""
        return not self.bypass and bool(np.any(self.skews_ui) or np.any(self.jitters_ui))

    @property
    def node_sos(self):
        """The output node's pole, discretized at the grid's rate (:func:`~linkelf.core.signal.ams.driver_ffe.pole_sos`); None with none
        or bypassed."""
        pole = self.pole_in_run_hz
        return None if pole is None else pole_sos(pole, 1.0 / self.timebase.dt_s)

    @property
    def equalizer_level(self) -> str:
        """``"off"`` bypassed; ``"circuit"`` with a circuit; ``"system"`` with any of its parameters away from its default; else
        ``"ideal"``."""
        if self.bypass:
            return "off"
        if self.circuit is not None:
            return "circuit"
        stated = (self.segments is not None or bool(self.normalize_peak) or bool(np.any(self.skews_ui)) or bool(np.any(self.jitters_ui))
                  or self.pole_hz is not None or self.output_ohm is not None)
        return "system" if stated else "ideal"

    def tap_basis(self, pulse=None, *, n_levels=None, jitter_mode="edge"):
        """What each tap does at the decision, for the solve (:func:`~linkelf.core.signal.ams.driver_ffe.driver_ffe_basis`): None, the
        ideal basis, with no skew, no tap jitter and no pole (its weights' rounding is applied after the solve, by :meth:`realized_taps`);
        else each tap's path on ``pulse``.

        Parameters
        ----------
        pulse : SolvePulse
            The pulse at the sampler's input with this block bypassed (:class:`~linkelf.core.signal.dsp.basis.SolvePulse`), on its grid.
        n_levels : int, optional
            The symbols' levels: needed with a tap jitter, a noise in proportion to their power.
        jitter_mode : {"edge", "pulse"}, default "edge"
            Its transmitter's hold (``PamTransmitter.jitter_mode``), which a tap jitter moves.

        Returns
        -------
        FfeBasis or None

        Raises
        ------
        ValueError
            A basis to give and no pulse, a pulse on another grid, or a tap jitter and no ``n_levels``.
        """
        if self.bypass or not (np.any(self.skews_ui) or np.any(self.jitters_ui) or self.pole_in_run_hz is not None):
            return None
        if pulse is None:
            raise ValueError(f"{self.name}: its taps act through their own paths (skew, jitter, pole): give the SolvePulse")
        if int(pulse.samples_per_ui) != self.timebase.samples_per_ui:
            raise ValueError(f"{self.name}: the pulse is at {pulse.samples_per_ui} samples per UI, the block at {self.timebase.samples_per_ui}")
        fs = 1.0 / self.timebase.dt_s
        jit = self.jitters_ui
        if np.any(jit) and n_levels is None:
            raise ValueError(f"{self.name}: its taps' own jitter is a noise in proportion to the symbols' power: give n_levels")
        return driver_ffe_basis(pulse, self.taps.size, self.main, delays_ui=self.skews_ui, sos=self.node_sos,
                                tail_samples=pole_tail_samples(self.pole_in_run_hz, fs) if self.pole_in_run_hz is not None else 0,
                                jitter_rms_ui=jit if np.any(jit) else None, jitter_mode=jitter_mode,
                                symbol_power=None if n_levels is None else pam_symbol_power(int(n_levels)))

    def quiet(self) -> "DriverFfe":
        """The same driver's FFE with no tap jitter and none of its circuit's noise: its weights, skews and pole kept."""
        if not np.any(self.jitters_ui) and not self.noise_in_run_v2_per_hz:
            return self
        return dataclasses.replace(self, tap_jitter_rms_ui=0.0, circuit_noise=False)

    # ------------------------------------------------------------------ on its own: the FIR at one value per UI

    def run(self, levels, symbols, state):
        """One chunk at one value per UI: the FIR with the weights applied (as :meth:`TxFfe.run <linkelf.blocks.tx_dsp.TxFfe.run>`);
        bypassed, the levels as they are."""
        if self.bypass:
            return np.asarray(levels, dtype=float), state
        c = self.weights.taps
        r = fir_stream(c, levels, state=state if c.size > 1 else None)
        return r.y, r.state

    def _linear(self, f_hz) -> LinearView:
        """Its taps at whole UIs: :class:`~linkelf.blocks.tx_dsp.TxFfe`'s view, symbol-spaced, with the weights applied. With a skew
        or a pole, the analog FIR they make on the waveform it drives (:func:`~linkelf.core.signal.ams.driver_ffe.driver_ffe_response`),
        its transmitter's hold and edge apart: the transmitter's own view holds the whole."""
        if self.bypass or not (np.any(self.skews_ui) or self.pole_in_run_hz is not None):
            return super()._linear(f_hz)
        f_hz = np.asarray(f_hz, dtype=float)
        h = driver_ffe_response(f_hz, self.weights.taps, self.timebase.ui_s, delays_ui=self.skews_ui, pole_hz=self.pole_in_run_hz)
        return LinearView(f_hz=f_hz, h=h, note="the analog FIR on the waveform it drives: its taps' delays and the node's pole")

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if not self.bypass and (self.per_tap_timing or self.pole_in_run_hz is not None or self.noise_in_run_v2_per_hz):
            raise ValueError(f"{self.name}: its skews, tap jitter, pole and circuit act on the waveform, which one value per UI does not hold: "
                             "put it in a PamTransmitter (ffe=)")
        return super().forward(chunk, state, settings)


class CtleStage(NamedTuple):
    """One stage of a CTLE, the arguments of :func:`~linkelf.core.signal.analog.filters.ctle_zpk`: each field is one
    value, or one value per setting (a table), and a one-value field holds for every setting.
    ``(f_z, f_p1, f_p2, g_dc_db)`` tuples of
    :func:`linkelf.engines.statistical.chain.ctle_settings` have this form."""

    f_zero_hz: object
    f_pole1_hz: object
    f_pole2_hz: object = np.inf
    dc_gain_db: object = 0.0


def _n_settings(stage: CtleStage) -> int:
    return max(np.size(v) for v in stage)


def _setting(stage: CtleStage, i: int) -> tuple:
    n = _n_settings(stage)
    if not 0 <= i < n:
        raise ValueError(f"setting index {i} is outside 0 .. {n - 1}")
    return tuple(float(np.broadcast_to(np.asarray(v, dtype=float).ravel(), (n,))[i]) for v in stage)


#: values of :attr:`Ctle.discretization`
CTLE_DISCRETIZATIONS = ("prewarp", "bilinear")


#: the grid a CTLE's own noise is held on, as a VGA's: 4,097 points from 0 to fs / 2
_CTLE_NOISE_POINTS = (1 << 12) + 1
#: the length of the shaper that draws it in a time-domain run (:func:`~linkelf.core.noise.streams.noise_source_stream`)
_CTLE_NOISE_FFT = 4096
class StatedFigures(NamedTuple):
    """The system level's figures a block's circuit took over (:meth:`Ctle.with_circuit`, :meth:`Tia.with_circuit`):
    kept for comparison (the block's ``figures()``), drawn only where the circuit does not model the property or its switch is off.

    Attributes
    ----------
    response : object
        The stated response: a CTLE's :class:`CtleStage`; a TIA's
        :class:`~linkelf.core.signal.analog.tia_contract.TiaResponse`.
    noise : tuple
        ``((field, value), ...)``: the stated noise forms by the block field that gave each.
    noise_source : FigureSource or str, optional
        Where the stated noise comes from.
    curve : TransferCurve, optional
        The stated curve (its own ``source``).
    """

    response: object = None
    noise: tuple = ()
    noise_source: object = None
    curve: object = None


class _CtleForms(NamedTuple):
    """The noise forms a CTLE draws: its own fields, with the stated ones where they run (:meth:`Ctle._effective_forms`)."""

    v_per_rthz: float
    input: object
    output: object
    sources: tuple
    stated: tuple


def _summed(name: str, what: str, own, stated):
    """A block's own spectrum and a stated one in one: either as it is when the other is None; both summed (a double count, warned)."""
    if stated is None:
        return own
    if own is None:
        return stated
    return _SumDensity(0.0, (_spectrum(name, what, own), _spectrum(name, what, stated)))


def _kind(source) -> str:
    """A figure's source as a warning names it: a FigureSource's kind, a text as it is, ``"no source given"`` for none."""
    if source is None or source == "":
        return "no source given"
    return getattr(source, "kind", None) or str(source)


#: the points of a band the figures' noise is averaged over
_FIGURE_POINTS = 2049
#: a figure's tone solve: the samples it settles for, and the periods it reads the fundamental over
_FIGURE_SETTLE_UI = 64
_FIGURE_PERIODS = 16


def _path_gain(path, x0: float, f_hz: float, fs_hz: float) -> float:
    """The large-signal gain of ``path`` (process then finish) at a drive ``x0``: at 0 Hz the settled output of a constant over it, above
    0 Hz a tone's fundamental over its peak (a DFT over whole periods after the path settles)."""
    n_settle = int(round(_FIGURE_SETTLE_UI * fs_hz / max(f_hz, fs_hz / 64.0))) if f_hz > 0 else 4096
    if f_hz <= 0:
        y, _ = path.process(np.full(n_settle, float(x0)), path.init_state())
        return float(path.finish(y)[-1:][0] / x0)
    per = fs_hz / f_hz
    n_read = int(round(_FIGURE_PERIODS * per))
    t = np.arange(n_settle + n_read)
    y, _ = path.process(float(x0) * np.sin(2 * np.pi * f_hz * t / fs_hz), path.init_state())
    y = path.finish(y)[n_settle:]
    phase = np.exp(-2j * np.pi * f_hz * t[n_settle:] / fs_hz)
    return float(2 * abs(np.sum(y * phase)) / n_read / x0)


def _one_db_point(path, f_hz: float, fs_hz: float) -> float | None:
    """The drive at which the gain of ``path`` at ``f_hz`` falls 1 dB below its small-signal gain (a deterministic
    solve of the path, a constant at 0 Hz, a tone above); None when it does not fall 1 dB below a drive of 1e3 V."""
    from scipy.optimize import brentq

    g0 = _path_gain(path, 1e-6, f_hz, fs_hz)
    target = g0 * 10 ** (-1 / 20)

    def short(log_x):
        return _path_gain(path, 10 ** log_x, f_hz, fs_hz) - target
    if short(3.0) > 0:
        return None
    return float(10 ** brentq(short, -6.0, 3.0, xtol=1e-10))


def _tone_label(f_hz: float) -> str:
    """A tone's frequency as a figure's name holds it: ``0 Hz``, or in GHz."""
    return "0 Hz" if f_hz == 0 else f"{f_hz / 1e9:g} GHz"


def _ctle_figures(block: "Ctle", supply_v, tones) -> CtleFigures:
    """:meth:`Ctle.figures`: per setting, from its circuit through the contract, with the stated figures beside them."""
    c = block.circuit
    fs = 1 / block.timebase.dt_s
    f_band = np.linspace(0.0, 0.5 / block.timebase.ui_s, _FIGURE_POINTS)
    f_all = np.linspace(0.0, fs / 2, _CTLE_NOISE_POINTS)
    per = {}

    def put(name, unit, origin, value):
        per.setdefault((name, unit, origin), []).append(value)
    for i in range(c.n_settings):
        here = c.at(i)
        given = set(here.given())
        for name, value, unit in here.values():
            put(name, unit, "given" if name in given else "derived", value)
        if here.has_noise:
            v_in = here.noise(f_band).input_v2_per_hz
            put("input_noise_v_per_rthz", "V/rtHz", "derived", float(np.sqrt(np.trapezoid(v_in, f_band) / f_band[-1])))
            put("input_noise_rms_v", "V", "derived", float(np.sqrt(np.trapezoid(v_in, f_band))))
            put("output_noise_rms_v", "V", "derived", float(np.sqrt(np.trapezoid(here.noise(f_all).output_v2_per_hz, f_all))))
        if here.output_swing_v is not None:
            put("output_swing_v", "V", "derived", float(here.output_swing_v))
        if supply_v is not None:
            try:
                put("power_w", "W", "derived", float(here.power_w(supply_v)))
            except ValueError:
                pass
        put("peaking_db", "dB", "derived", float(here.peaking_db))
        put("dc_gain_db", "dB", "derived", float(20 * np.log10(abs(here.dc_gain))))
        path = dataclasses.replace(block, index=i).large_signal_path() if block.compresses or block._curves else None
        for f in tones:
            if path is not None:
                x = _one_db_point(path, f, fs)
                if x is not None:
                    put(f"input_1db_v at {_tone_label(f)}", "V", "derived" if block.compresses else "stated", x)
    figs = tuple(Figure(name, tuple(v) if len(v) > 1 else v[0], unit, origin) for (name, unit, origin), v in per.items())
    return CtleFigures(figs, _stated_ctle(block))


def _whole_figures(zpks) -> tuple[float, float]:
    """The -3 dB frequency and the peaking, dB, of an analog response given as its sections (a TIA's loop with its buffer): the first
    frequency where it falls to 1 / sqrt(2) of its DC value, and its rise above DC below it (0 where it has none)."""
    from scipy.optimize import brentq, minimize_scalar

    zpks = zpks if isinstance(zpks, tuple) else (zpks,)

    def mag(f):
        return float(abs(np.prod([zpk_response(np.array([f]), z)[0] for z in zpks])))
    h0 = mag(0.0)
    grid = np.geomspace(1e6, 1e14, 801)
    below = np.flatnonzero(np.array([mag(f) for f in grid]) < h0 / math.sqrt(2.0))
    hi = grid[below[0]]
    lo = grid[below[0] - 1] if below[0] else 0.0
    f3 = float(brentq(lambda f: mag(f) - h0 / math.sqrt(2.0), lo, hi, xtol=1e-6, rtol=1e-13))
    peak = minimize_scalar(lambda x: -mag(10.0 ** x), bounds=(6.0, math.log10(f3)), method="bounded", options={"xatol": 1e-10})
    return f3, max(0.0, 20.0 * math.log10(-float(peak.fun) / h0))


def _with_curves(block, curves):
    """A block's step with each curve of ``curves`` applied on its output in order, after its own step (a stated curve
    the system level answers for, then its ``transfer_curve``)."""
    problem = block.curve_problem()
    if problem:
        raise ValueError(problem)
    run = block.forward
    for curve in curves:
        run = _curved(run, curve, before=False)
    return run


def _stated_tia(block: "Tia") -> tuple:
    """The stated figures of :meth:`Tia.figures`: the response, the noise forms and the curve the circuit took over."""
    st = block.stated
    if st is None:
        return ()
    out = [Figure(n, v, u, "stated") for n, v, u in (("z_t_ohm", st.response.z_t_ohm, "ohm"),
                                                    ("bandwidth_hz", st.response.bandwidth_hz, "Hz"),
                                                    ("q", st.response.q, ""), ("peaking_db", st.response.peaking_db, "dB"))
           if v is not None] if st.response is not None else []
    for name, value in st.noise:
        unit = "A/rtHz" if name in ("noise_a_per_rthz", "averaged_noise_a_per_rthz") else ""
        out.append(Figure(name, value, unit, "stated", st.noise_source))
    if st.curve is not None and getattr(st.curve.curve, "limit", None) is not None:
        out.append(Figure("output_swing_v", float(st.curve.curve.limit), "V", "stated", st.curve.source))
    return tuple(out)


def _stated_ctle(block: "Ctle") -> tuple:
    """The stated figures of :meth:`Ctle.figures`: the response, the noise forms and the curve the circuit took over."""
    st = block.stated
    if st is None:
        return ()
    out = []
    if st.response is not None:
        for name, value in zip(("f_zero_hz", "f_pole1_hz", "f_pole2_hz", "dc_gain_db"), st.response):
            out.append(Figure(name, value, "dB" if name == "dc_gain_db" else "Hz", "stated"))
    for name, value in st.noise:
        if name == "noise_v_per_rthz":
            out.append(Figure("input_noise_v_per_rthz", float(value), "V/rtHz", "stated", st.noise_source))
        else:
            out.append(Figure(name, value, "", "stated", st.noise_source))
    if st.curve is not None:
        limit = getattr(st.curve.curve, "limit", None)
        if limit is not None:
            out.append(Figure("output_swing_v", float(limit), "V", "stated", st.curve.source))
    return tuple(out)


@dataclass(frozen=True)
class _CtleCircuitDensity:
    """A CTLE circuit's noise at the block's output: its input-referred density at f through the block's sampled response at f, abs(H)^2
    from the block's sections ``sos`` at the rate ``fs_hz`` (as a circuit TIA's). Picklable (spawn-safe)."""

    circuit: object
    sos: object
    fs_hz: float

    def __call__(self, f_hz) -> np.ndarray:
        f_hz = np.asarray(f_hz, dtype=float)
        return self.circuit.noise(f_hz).input_v2_per_hz * np.abs(sos_response(self.sos, f_hz, self.fs_hz)) ** 2


def _rebuilt_from(block):
    """The block a ``dataclasses.replace`` is copying into ``block``, read from the frame that builds it (its ``__post_init__`` called
    by ``__init__`` called by the replace); None when it is built directly. So that a copy at another setting does not warn again.

    The replace is found by its code object in the caller's frames, which ``sys._getframe`` gives on CPython; ``dataclasses.replace``
    calls no hook a class can take instead (it builds the copy with ``__init__``, and a field that carried the old forms would be a
    setting of the block). Where the frames are not there (another interpreter) or the replace's code is not found (another version of
    ``dataclasses``), this gives None, and the only change is that a copy warns again."""
    getframe = getattr(sys, "_getframe", None)
    codes = {getattr(f, "__code__", None) for f in (getattr(dataclasses, "_replace", None), dataclasses.replace)} - {None}
    if getframe is None or not codes:
        return None
    try:
        frame = getframe(3)
    except ValueError:
        return None
    if frame.f_code in codes:
        old = frame.f_locals.get("self", frame.f_locals.get("obj"))
        return old if old is not block else None
    return None


@dataclass
class Ctle(SparamsOption):
    """The CTLE family with its settings as knobs, a thin wrapper over :func:`~linkelf.core.signal.analog.filters.ctle_zpk` and
    :class:`~linkelf.blocks.linear.RationalFilter`; or a CTLE built from its circuit.

    One stage is H(s) = (g + s / w_z) / ((1 + s / w_p1) (1 + s / w_p2)), g = 10^(dc_gain_db / 20): the main
    stage and, with ``shelf``, the low-frequency stage of IEEE 802.3 Eq. (93A-22), in cascade. The transfer
    function is the one the statistical engine uses: ``ctle_zpk`` of the selected setting, nothing added.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    main : CtleStage
        The main stage; a value or a table per field. None with ``circuit`` or ``sparams``.
    shelf : CtleStage, optional
        The low-frequency stage. CL120d: ``CtleStage(f_lf, f_lf, np.inf, g_dc2)``, the table of g_DC2 with
        its own ``shelf_index``. CL120e: ``CtleStage(f_hp_z, f_hp_p)``, a table that moves with ``index``.
        None: CL93, the main stage alone.
    index : int, default 0
        Setting of the main stage, or of the circuit's tables, 0-based (:func:`~linkelf.engines.statistical.chain.ctle_settings`
        counts from 1).
    shelf_index : int, optional
        Setting of the shelf; None: the same as ``index``, or its only setting.
    bypass : bool, default False
        A through (h = 1): the loop's Off mode.
    setting_input : bool, default False
        The main stage's setting comes from a Live :class:`~linkelf.engines.adapters.CtleAdaptation`, routed by the
        engine in closed-loop mode as ``SettingUpdate("setting", indices, apply_at_symbol=first_ui)``, one index
        per UI; UI k covers the waveform samples from ``k M + ui0_sample``. The block holds back input it has no
        setting for and emits it when the setting arrives, as a timed sampler does. ``index`` is the first
        setting.
    ui0_sample : int, optional
        Default: the engine sets it to the sampling instant of UI 0, so a setting decided from a sample acts
        after that sample in simulated time.
    noise : tuple of NoiseSource, default ()
        Voltage sources at the block's output, output-referred (as a :class:`~linkelf.blocks.base.LinearView`'s): the block draws them
        with its own noise (Notes). A timing source is refused: jitter goes to a sampler or a transmitter.
    sparams : path, two-port block, or dict of them, optional
        A measurement of the block. It then offers the two-port view and only that one, joins the adjacent
        section, and needs no ``main`` (:class:`~linkelf.blocks.network.SparamsOption`). A CTLE has knobs, so this
        is a table of one measurement per setting: ``{index: file}``, or ``{(index, shelf_index): file}`` when
        ``shelf_index`` is set. A single measurement is the table of the present setting. :meth:`with_setting`
        moves along the table; the section is cascaded with the setting it finds when it is built, and a setting
        the table does not have is an error. ``setting_input`` is refused in a section, because a Live change would
        need the section cascaded again during the run. A section draws no noise, so every form of it is refused with ``sparams``,
        the sources of ``noise`` among them.
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    input_port : RxPort, optional
        The input a section ending at this block sees. Used only when a section ends here.
    discretization : {"prewarp", "bilinear"}, default "prewarp"
        How the analog stages become discrete sections (:func:`~linkelf.core.operators.sampled_filters.discretize_zpk`):
        ``"prewarp"``, the bilinear transform prewarped at half the symbol rate, f_b / 2, where the response is then exact;
        ``"bilinear"``, the plain bilinear transform, the form before it, whose frequency
        axis is warped by f_a = (f_s / pi) tan(pi f / f_s) (the CTLE's response at f_b / 2 read at 1.0008 f_b / 2 at 32
        samples per UI, 1.013 at 8). A grid of one sample per UI takes ``"bilinear"``: f_b / 2 is not below
        its Nyquist frequency.
    circuit : CtleCircuit, optional, keyword only
        The circuit the CTLE is built from, any topology of the contract
        (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`, a
        :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`, a
        :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`, a :class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade`
        or another; :meth:`with_circuit`, :meth:`from_response`, :meth:`from_source_degenerated`, :meth:`from_passive_rc`): its transfer at the setting ``index`` is the block's, its noise the block's form 3, and its large-signal path, where its
        topology has one (a pair's tail current), the block's compression. ``main``, ``shelf`` and ``shelf_index`` are then None.
    noise_v_per_rthz : float, default 0, keyword only
        Form 1 of its own noise (the forms, as a TIA's): an input-referred differential voltage density, V/sqrt(Hz), flat,
        through the CTLE's own transfer.
    noise_input_v2_per_hz : Psd, table or callable, optional, keyword only
        Form 2: an input-referred spectrum, one-sided, V^2/Hz: a :class:`~linkelf.core.noise.declarations.Psd`, a table ``(f_hz,
        density)`` (linear between its points, its first value below them and 0 above its last frequency), or a callable
        ``density(f_hz)``. Through the CTLE's own transfer.
    noise_output_v2_per_hz : Psd, table or callable, optional, keyword only
        Form 3: an output-referred spectrum, one-sided, V^2/Hz, in the same forms, added at the output as given. Beside ``circuit``,
        what lies outside the circuit (an output buffer's noise), added to the circuit's own and not warned.
    circuit_noise : bool, default True, keyword only
        The switch of the circuit's own noise. False: the block computes no noise spectrum or FIR for its circuit, draws
        none, recomputes none when its setting moves, and a walk weighs none; a run is then the same, to the bit, as with the same
        circuit at 0 K. It switches the circuit's noise only: the sources of ``noise`` and the forms given by the three fields above
        are given apart from the circuit and are drawn whatever it says. Read only with ``circuit``.
    circuit_compression : bool, default True, keyword only
        The switch of the circuit's large-signal path, which acts only where its topology has one (a pair's tail current,
        ``i_tail_a``). False: the circuit runs linear, its transfer only, with no fixed-point solve, and the statistical engine takes
        it; ``i_tail_a`` stays on the circuit for its power figure; a stated curve (:meth:`with_circuit`) runs in its place. A run is
        then the same, to the bit, as with the same circuit without ``i_tail_a``. Read only with ``circuit``.
    compression : bool, optional, keyword only
        ``circuit_compression``'s old name, accepted for one record version and held as it is given: the switch is
        on when neither says False (:attr:`compression_on`).
    loading : CtleLoading, optional, keyword only
        The loading: C_L, the capacitance at the node the CTLE drives
        (:class:`~linkelf.core.signal.analog.ctle_contract.CtleLoading`). Optional at the system level; required to attach a circuit
        (:meth:`with_circuit`). A link fills it in from the next block's circuit where it is not given (:meth:`Link.chain
        <linkelf.blocks.link.Link.chain>`'s loading).
    noise_source : FigureSource or str, optional, keyword only
        Where the stated noise forms come from: optional in a script, given in a design profile.
    curve_outside_circuit : bool, default False, keyword only
        Declares that ``transfer_curve`` lies outside the circuit (an output buffer's compression): beside a
        circuit's own large-signal law it is then not warned of.
    stated : StatedFigures, optional, keyword only
        The system level's figures a circuit took over (:meth:`with_circuit`): its response, its noise forms and its
        curve, kept for comparison (:meth:`figures`), and drawn only where the circuit does not model the property or its switch is
        off. Set by :meth:`with_circuit`.

    Raises
    ------
    ValueError
        Neither ``main``, ``circuit`` nor ``sparams``; ``main``, ``shelf`` or ``shelf_index`` with ``circuit``; ``circuit`` that is
        not a topology of the contract, or with ``sparams``; any noise or stated figure with ``sparams``; a source in ``noise`` that is
        not a voltage; a spectrum that is none of a Psd, a table or a callable; ``setting_input`` on a circuit whose large-signal path
        cannot change its setting during a run (a pair that compresses, ``circuit_compression`` on); a setting index outside the
        tables; a degeneration loop too fast for the grid (:func:`~linkelf.core.signal.analog.ctle_circuit.pair_sections`); a
        ``loading`` that is not a CtleLoading above 0.

    Warns
    -----
    CtleNoiseDoubleCountWarning
        Two forms of its own noise on the one block (two of ``noise_v_per_rthz``, ``noise_input_v2_per_hz``,
        ``noise_output_v2_per_hz``, ``noise`` and the circuit's own; an output spectrum beside a circuit is an output buffer's and is
        not warned), when it is built: each is drawn and added, so the same noise may be counted twice. Once: a copy
        of it at another setting (``dataclasses.replace``, :meth:`with_setting`, an adaptation's) with the same forms does not warn
        again. A stated form that :meth:`with_circuit` moved to the comparison is not drawn and draws no warning.
    CtleNonlinearityDoubleCountWarning
        A ``transfer_curve`` beside a circuit's own large-signal law that runs, not declared to lie outside the
        circuit (``curve_outside_circuit``): both are applied. Once, as above.
    NotFromCircuitWarning
        With a circuit and its switch on, a property its topology does not model taken from the system level: a curve
        (stated, or ``transfer_curve``) on a circuit with no large-signal law, or a stated noise on a circuit with no noise of its own.
        Once, as above.

    Notes
    -----
    Settings are by index (the fields above) or by value (:meth:`with_setting`). In this family the DC gain
    g_DC *is* the peaking knob: it lowers DC and leaves the high-frequency gain alone, so there are not
    two independent knobs per stage. :attr:`peaking_db` reads the peaking of a setting, and
    :meth:`with_setting` can pick a setting by it. A flat gain is the VGA's job.

    The linear view is the discretized filter (``discretization``), what the process view does.

    A setting that changes during a run keeps the filter's state (:func:`~linkelf.core.operators.sampled_filters.sos_df2_chunk`):
    where the poles stay, as they do when only g_DC moves, the output steps at once onto what the new setting
    gives on the same input, and nothing rings. The step itself is the physical glitch. A real circuit's step
    has a settling time of its own, which is not modelled.

    **Two levels**. The block keeps one system level, its response per setting
    (``main``, ``shelf``) with its loading (``loading``), its stated noise and its stated curve (``transfer_curve``,
    :meth:`~linkelf.blocks.stages.TransferCurve.saturation`), each with its source; and reaches a circuit only through the topology
    contract (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`). Step 1 is the system level alone. Step 2,
    :meth:`with_circuit`, derives the circuit from the response and the loading (or refuses with the reason) and hands over each stated
    figure the circuit models: it moves to ``stated``, for comparison, and is not drawn. A figure the circuit does not model stays in
    the run with a :class:`~linkelf.warn.NotFromCircuitWarning`. Step 3, :meth:`figures`, reads back the derived figures beside the
    stated ones. With a circuit's switch off (``circuit_noise``, ``circuit_compression``) the system level answers for that property,
    and the block is the same, to the bit, as the one without the circuit's part. The nonlinearity runs through one large-signal path,
    whichever level gives it: the circuit's law in its loop, or the stated curve after the filter.

    **From its circuit** (:mod:`linkelf.core.signal.analog.ctle_circuit`): a source-degenerated differential pair
    (g_m, R_S and C_S between the sources, R_D and C_L at each drain, an optional r_o), whose exact transfer is the textbook zero, two
    poles and DC gain g_m R_D / (1 + g_m R_S / 2) when r_o is infinite; a passive RC network; or a cascade of pairs, each node's
    capacitance counted once. The circuit's values may be tables, one value per setting: ``index`` selects one, and
    :class:`~linkelf.engines.adapters.CtleAdaptation` and :meth:`with_setting` move along them as along ``main``'s. Or from the system's
    figures (:meth:`from_response`): a family setting's f_z, f_p1, f_p2 and g_DC with the load capacitance C_L give the pair whose
    transfer is that setting's, so that its noise follows from the circuit.

    **A setting that moves recomputes the circuit**. A CTLE whose circuit is derived takes, at each setting k, the circuit
    ``circuit.at(k)``: its transfer, its large-signal path and its own noise spectrum, in both engines. :meth:`with_setting`, a Fixed
    adaptation and a solved one build the block again at the new setting, so every part of it is the new setting's. A Live setting
    (``setting_input``) on a circuit with noise draws, from the sample where a setting takes over, that setting's output noise: one
    white sequence, drawn from a seed the block takes once from its own generator, shaped by the FIR of the setting in force (each
    setting's spectrum and FIR built when the setting is first reached, and kept), read at the output's own sample index. So the noise
    switches as if the new setting had always been in force, while the signal carries its filter's state across the switch (above); a
    switch starts no new stream and has no start-up, the draws do not depend on how the run is cut into chunks, and no other block's
    draws move. A Live setting on a circuit that compresses is refused: the pair's large-signal
    state across a change of its sections is not built. The statistical walk reads a block at the setting it holds (a Live loop's is
    the one it starts from, and the walk says so), with that setting's noise.

    **Its own noise, three forms** (as a TIA's). 1. ``noise_v_per_rthz``, flat and input-referred;
    2. ``noise_input_v2_per_hz``, an input-referred spectrum (with form 1 summed into one source, ``<name>.input_noise``, and warned);
    3. ``noise_output_v2_per_hz``, or the circuit's own noise (each source through its own transfer,
    :func:`~linkelf.core.noise.devices.ctle_noise`), at the output, ``<name>.output_noise``; and the sources of ``noise``, at the
    output as given. On the run's grid the circuit's form 3 is its input-referred spectrum at f through the block's own sampled
    response, the transfer the signal takes, as a circuit TIA's. So it is the sampled (prewarped) circuit's noise, not the analog
    circuit's: the 100G pluggable's pair at g_DC -11 dB, at 32 samples per UI, holds 0.946 of the analog circuit's variance integrated
    to fs / 2 and 0.9995 of it within f_b: the bilinear map compresses the analog frequencies above its prewarp frequency into those
    below fs / 2, so the sampled response falls faster there. Both engines take the same spectrum. The block draws them itself, as a VGA does: in a time-domain run the
    input-referred forms join its input, before the filter (and before the pair's large-signal law, so they compress with the
    signal), and the output-referred ones its output; a statistical run weighs them all referred to its output, on a grid of 4,097
    points from 0 to fs / 2, joined after its filter. Each block draws from its own stream, so a CTLE's noise moves no other block's
    draws; within the block the circuit's own noise is keyed after every other source, so ``circuit_noise`` on gives the run with it
    off plus the circuit's own stream. :meth:`quiet` gives the same CTLE with none. A bypassed CTLE draws nothing. The flicker term
    of a circuit's noise is 0 at f = 0 and read on the grid's points: the time domain draws it on its shaper's bins, spaced fs / 4,096
    (415 MHz at 32 samples per UI of 53.125 GBd), the walk weighs it on its 4,097 points, linear between 0 and fs / 8,192; what lies
    below the first bin above 0 is neither drawn nor weighed, so a flicker corner far above that bin is cut there in both engines
    alike.

    **Compression.** A circuit whose pair has a tail current (``i_tail_a``) limits its differential current to +-I_T by the pair's
    large-signal law: the law sits on the pair's current inside the degeneration's loop and before the load's filter,
    solved sample by sample (:func:`~linkelf.core.signal.analog.ctle_circuit.pair_output`); its small-signal limit is the linear
    filter, to rounding. Such a CTLE is a curve that is not linear: the statistical engine refuses the link and names it,
    and the time-domain engine runs it. In a cascade each compressing stage runs its own loop, in order, and :meth:`stages`
    names each one's law. The circuit's own noise is added at the output, after the large-signal path, so the pair does not
    compress it; the input-referred forms join before the pair and compress with the signal. Otherwise, output compression is the
    block's transfer curve, on its output after the filter: ``ctle.with_curve(TransferCurve.compression(input_1db_v=...,
    source=...))`` gives y = L tanh(x / L) on what the filter makes, and a time-domain run applies it sample by sample (a steady 1 V
    through a curve whose 1 dB point is 0.3 V comes out at 0.474 V). That curve takes the block's whole output, its output-referred
    noise included, so it compresses that noise with the signal. With neither the block is linear: no swing limit.

    Not modelled: real silicon's pole and zero movement with the setting is there only if the table (or the circuit's tables)
    says so; a circuit's offset, its process, voltage and temperature corners, inductive or active-inductor loads, the devices' own
    capacitances beyond C_L and ``c_in_f``, the pair's compression of its own output-referred noise (the noise of a device inside
    the loop is added at the output, as in the small-signal circuit), and a Live setting on a pair that compresses.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> c = Ctle("ctle", tb, CtleStage(10.625e9, 26.5625e9, 53.125e9, (-9.0, -6.0, -3.0, 0.0)), index=1)
    >>> c.dc_gain_db, c.with_setting(index=3).dc_gain_db, c.with_setting(dc_gain_db=-9.0).index
    (-6.0, 0.0, 0)
    >>> bool(c.with_setting(index=0).peaking_db > c.peaking_db > c.with_setting(index=3).peaking_db)
    True
    >>> c.with_setting(bypass=True).linear([1e9]).h.tolist()
    [(1+0j)]

    From its circuit, tuned by R_S with C_S keeping the zero:

    >>> d = Ctle.from_source_degenerated("ctle", tb, g_m_s=20e-3, r_s_ohm=(100.0, 200.0, 400.0), c_s_f=(318.3e-15, 159.15e-15, 79.58e-15),
    ...                                  r_d_ohm=250.0, c_l_f=15.9e-15, index=1)
    >>> d.n_settings, round(d.dc_gain_db, 3), [s.source_id for s in d.linear([1e9]).noise]
    (3, 4.437, ['ctle.output_noise'])

    The system level, then a circuit from it (the three steps):

    >>> from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle
    >>> from linkelf.core.signal.analog.ctle_contract import CtleLoading
    >>> sys_ = Ctle("ctle", tb, CtleStage(13.28125e9, 13.28125e9, 53.125e9, (-12.0, -11.0, -6.0)), index=1,
    ...             loading=CtleLoading(59.917e-15))
    >>> c = sys_.with_circuit(SourceDegeneratedCtle, v_star_v=0.2)
    >>> round(c.dc_gain_db, 6), round(c.circuit.at(1).r_s_ohm, 1), round(c.figures()["output_swing_v"].value[1], 4)
    (-11.0, 254.8, 0.2)
    """

    name: str
    timebase: TimeBase
    main: CtleStage | None = None
    shelf: CtleStage | None = None
    index: int = 0
    shelf_index: int | None = None
    setting_input: bool = False
    ui0_sample: int | None = None
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    #: its process view draws its own noise, ``noise`` among it: a time-domain run takes it
    realizes_noise = True
    KNOBS = (Knob("index", "index"), Knob("shelf_index", "index"))
    observables = frozenset({"setting"})
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    input_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)
    discretization: str = field(default="prewarp", kw_only=True)
    circuit: object = field(default=None, kw_only=True)
    noise_v_per_rthz: float = field(default=0.0, kw_only=True)
    noise_input_v2_per_hz: object = field(default=None, kw_only=True)
    noise_output_v2_per_hz: object = field(default=None, kw_only=True)
    circuit_noise: bool = field(default=True, kw_only=True)
    circuit_compression: bool = field(default=True, kw_only=True)
    compression: bool | None = field(default=None, kw_only=True)
    loading: CtleLoading | None = field(default=None, kw_only=True)
    noise_source: object = field(default=None, kw_only=True)
    curve_outside_circuit: bool = field(default=False, kw_only=True)
    stated: StatedFigures | None = field(default=None, kw_only=True, repr=False)
    _drawn: tuple = field(default=((), ()), init=False, repr=False)
    _path: object = field(default=None, init=False, repr=False)
    _forms: tuple = field(default=None, init=False, repr=False)
    _curves: tuple = field(default=(), init=False, repr=False)
    _level_notes: tuple = field(default=(), init=False, repr=False)

    def __post_init__(self):
        if self.discretization not in CTLE_DISCRETIZATIONS:
            raise ValueError(f"{self.name}: discretization must be one of {CTLE_DISCRETIZATIONS}, not {self.discretization!r}")
        if self.loading is not None:
            if not isinstance(self.loading, CtleLoading):
                raise ValueError(f"{self.name}: loading is a CtleLoading, not {type(self.loading).__name__}")
            if not (math.isfinite(float(self.loading.c_l_f)) and float(self.loading.c_l_f) > 0):
                raise ValueError(f"{self.name}: a loading's c_l_f is above 0 and finite, not {self.loading.c_l_f!r}")
        if self.stated is not None and not isinstance(self.stated, StatedFigures):
            raise ValueError(f"{self.name}: stated is a StatedFigures (with_circuit sets it), not {type(self.stated).__name__}")
        _spectrum(self.name, "noise_input_v2_per_hz", self.noise_input_v2_per_hz)            # checks the forms given
        _spectrum(self.name, "noise_output_v2_per_hz", self.noise_output_v2_per_hz)
        if not float(self.noise_v_per_rthz) >= 0:
            raise ValueError(f"{self.name}: noise_v_per_rthz is 0 or more, not {self.noise_v_per_rthz!r}")
        self.noise = tuple(self.noise)
        if self.noise and same_quantity(self.noise) != "voltage":
            raise ValueError(f"{self.name}: a CTLE's noise sources are voltages at its output; timing goes to a sampler or a "
                             "transmitter")
        if self.circuit is not None and not isinstance(self.circuit, CtleCircuit):
            raise ValueError(f"{self.name}: circuit is a CtleCircuit, a topology of the contract (a SourceDegeneratedCtle, a PassiveRcCtle, "
                             f"a CtleCascade or another), not {type(self.circuit).__name__}")
        self._forms = self._effective_forms()
        if self.sparams is not None:
            if self.circuit is not None:
                raise ValueError(f"{self.name}: a CTLE is a measurement (sparams) or a circuit, not both")
            if self.stated is not None:
                raise ValueError(f"{self.name}: stated figures are a circuit's comparison; a measured CTLE has no circuit")
            if self._noise_forms():
                raise ValueError(f"{self.name}: a network section draws no noise; declare it at the block after it")
            self._take_sparams(self.sparams_setting())
            self.filter = None
            return
        self._no_sparams_options()
        f_match = 0.5 / self.timebase.ui_s                                       # f_b / 2
        prewarp = self.discretization == "prewarp" and f_match < 0.5 / self.timebase.dt_s * (1 - 1e-9)
        path = None
        if self.circuit is not None:
            if self.main is not None or self.shelf is not None or self.shelf_index is not None:
                raise ValueError(f"{self.name}: a CTLE built from its circuit takes its transfer from the circuit; leave main, shelf and "
                                 "shelf_index None")
            here = self.circuit.at(self.index)
            if here.input_load_f > 0:
                raise ValueError("the first stage's input capacitance (c_in_f) loads what drives the CTLE: give it to the RxPort that "
                                 "closes the section before it (its c_f), once, and c_in_f 0 here")
            stages = list(here.sections())
            if self.compression_on:
                grid = SampleGrid(1 / self.timebase.dt_s, *(("prewarp", f_match) if prewarp else ("bilinear", None)))
                path = here.large_signal(grid)
                if path is not None and self.setting_input and not path.supports_live_setting:
                    raise ValueError(f"{self.name}: a Live setting on a CTLE whose circuit's large-signal path cannot change its setting "
                                     "during a run (a pair that compresses) is not built; give circuit_compression=False (or the circuit "
                                     "no i_tail_a), or a fixed index")
        else:
            if self.main is None:
                raise ValueError(f"{self.name}: give main, circuit, or sparams")
            self.main = CtleStage(*self.main)
            stages = [ctle_zpk(*_setting(self.main, self.index))]
            if self.shelf is not None:
                self.shelf = CtleStage(*self.shelf)
                j = self.shelf_index
                if j is None:
                    j = self.index if _n_settings(self.shelf) > 1 else 0
                stages.append(ctle_zpk(*_setting(self.shelf, j)))
        if prewarp:
            self.filter = RationalFilter(self.name, stages, self.timebase, discretization="prewarp", f_match_hz=f_match)
        else:
            self.filter = RationalFilter(self.name, stages, self.timebase)
        self._path = path
        self._curves = self._curves_in_run(path)
        self._drawn = self._draws()
        before = _rebuilt_from(self)
        self._level_notes = self._levels()
        self._warn_forms(before)
        self._warn_levels(before)
        _warn_noise_tables(self, before)

    # ------------------------------------------------------------------ the two levels

    def _effective_forms(self) -> "_CtleForms":
        """The noise forms it draws: its own fields, and the stated ones (:meth:`with_circuit`) where the system level answers for its
        noise: its circuit models none, or ``circuit_noise`` is off. Without stated figures, its fields as they are."""
        own = _CtleForms(float(self.noise_v_per_rthz), self.noise_input_v2_per_hz, self.noise_output_v2_per_hz, self.noise, ())
        st = self.stated
        if st is None or not st.noise or not self._stated_noise_runs():
            return own
        got = dict(st.noise)
        stated_flat = float(got.get("noise_v_per_rthz", 0.0))
        flat = (stated_flat if not own.v_per_rthz else own.v_per_rthz if not stated_flat
                else math.sqrt(own.v_per_rthz ** 2 + stated_flat ** 2))            # the one given, as it is (bit for bit)
        names = tuple(f"{k} (stated)" for k, _ in st.noise)
        return _CtleForms(flat,
                          _summed(self.name, "noise_input_v2_per_hz", own.input, got.get("noise_input_v2_per_hz")),
                          _summed(self.name, "noise_output_v2_per_hz", own.output, got.get("noise_output_v2_per_hz")),
                          own.sources + tuple(got.get("noise", ())), names)

    def _stated_noise_runs(self) -> bool:
        """Whether the stated noise is drawn: no circuit that models noise with its switch on."""
        return not (self.circuit is not None and self.circuit_noise and self.circuit.has_noise)

    def _curves_in_run(self, path) -> tuple:
        """The curves applied on its output, in order: the stated one where the system level answers for the nonlinearity (no circuit
        law runs: its switch off or its topology models none), then ``transfer_curve``; linear ones dropped."""
        out = []
        st_curve = self.stated.curve if self.stated is not None else None
        if st_curve is not None and not st_curve.is_linear and not (path is not None and path.laws()):
            out.append(st_curve)
        if self.transfer_curve is not None and not self.transfer_curve.is_linear:
            out.append(self.transfer_curve)
        return tuple(out)

    def _levels(self) -> tuple:
        """``(kind, text)`` of what :meth:`_warn_levels` warns of: a property its circuit does not model taken from the system level
        (``"not_from_circuit"``), a curve beside the circuit's own law (``"nonlinearity_twice"``)."""
        if self.circuit is None:
            return ()
        notes = []
        laws = self.compresses
        if self.compression_on and not laws and self._curves:
            st_curve = self.stated.curve if self.stated is not None else None
            for c in self._curves:
                what = "the stated curve" if c is st_curve else "its transfer_curve"
                notes.append(("not_from_circuit", f"{self.name}: nonlinearity is {what} ({_kind(c.source)}), not from the circuit: its "
                                                  f"topology ({type(self.circuit).__name__}) models no large-signal law here"))
        if laws and self.transfer_curve is not None and not self.transfer_curve.is_linear and not self.curve_outside_circuit:
            notes.append(("nonlinearity_twice", f"{self.name}: its nonlinearity is given twice, the circuit's large-signal law and a "
                                                f"transfer_curve ({_kind(self.transfer_curve.source)}) on its output, and both are applied, so "
                                                "the same compression may be counted twice: keep one, or declare the curve outside the "
                                                "circuit (curve_outside_circuit=True, an output buffer's)"))
        st = self.stated
        if st is not None and st.noise and self.circuit_noise and not self.circuit.has_noise:
            forms = ", ".join(k for k, _ in st.noise)
            notes.append(("not_from_circuit", f"{self.name}: noise is the stated {forms} ({_kind(st.noise_source)}), not from the "
                                              f"circuit: its topology ({type(self.circuit).__name__}) has no noise of its own here"))
        return tuple(notes)

    def _warn_levels(self, before=None) -> None:
        """Warn of each of :meth:`_levels`'s notes, once: not again on a copy that has the same."""
        if isinstance(before, Ctle) and before._level_notes == self._level_notes:
            return
        for kind, text in self._level_notes:
            if kind == "not_from_circuit":
                _warn_outside(text, NotFromCircuitWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)
            else:
                _warn_outside(text, CtleNonlinearityDoubleCountWarning, stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)

    def with_circuit(self, topology, **device) -> "Ctle":
        """Step 2: the same CTLE with a circuit of ``topology`` derived from its response and its loading.

        It calls ``topology.from_response(main, loading, **device)``
        (:meth:`CtleCircuit.from_response <linkelf.core.signal.analog.ctle_contract.CtleCircuit.from_response>`), so the circuit's
        transfer at every setting is the stated response, to rounding, and holds it in ``circuit``. Each stated figure the circuit
        models is handed over: it moves to ``stated``, is not drawn, and :meth:`figures` shows it beside the derived one (no warning:
        one level runs and one is compared). A figure the circuit does not model stays in the run, with a
        :class:`~linkelf.warn.NotFromCircuitWarning`, raised only with that property's switch on.

        Parameters
        ----------
        topology : type
            A class meeting :class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`:
            :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`, or another.
        **device
            What the topology needs beside the response and the loading: for a pair, ``gamma``, ``flicker_corner_hz``,
            ``g_m_tail_s``, ``temperature_k``, its tail current (``i_tail_a``, or ``v_star_v``), ``law`` and the devices' transit
            frequency ``omega_t_rad_per_s``.

        Returns
        -------
        Ctle
            ``circuit`` set, ``main`` None, ``stated`` the step-1 figures; the setting, the switches and the rest as here.

        Raises
        ------
        ValueError
            A block with a circuit already, a measured one, no ``loading``, a ``shelf`` (one stage per circuit), or a topology that is
            not a class of the contract.
        UnrealizableResponse
            No circuit of the topology gives the response on the loading (the topology's reason).

        Examples
        --------
        >>> from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle
        >>> from linkelf.core.signal.analog.ctle_contract import CtleLoading
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> sys_ = Ctle("ctle", tb, CtleStage(13.28125e9, 13.28125e9, 53.125e9, -11.0), loading=CtleLoading(59.917e-15),
        ...             noise_v_per_rthz=5e-9)
        >>> c = sys_.with_circuit(SourceDegeneratedCtle)
        >>> c.noise_v_per_rthz, c.stated.noise, [s.source_id for s in c.linear([1e9]).noise]
        (0.0, (('noise_v_per_rthz', 5e-09),), ['ctle.output_noise'])
        """
        if self.circuit is not None:
            raise ValueError(f"{self.name}: it has a circuit already; with_circuit attaches one to a CTLE of its system level")
        if self.sparams is not None:
            raise ValueError(f"{self.name}: a measured CTLE (sparams) has no response to derive a circuit from")
        if self.loading is None:
            raise ValueError(f"{self.name}: a circuit is derived from the response and its loading, and its noise needs the loading's "
                             "impedance level: give loading=CtleLoading(c_l_f=...)")
        if self.shelf is not None:
            raise ValueError(f"{self.name}: a circuit of one topology takes one stage; this CTLE has a shelf as well: build the "
                             "two stages' cascade from their circuits (CtleCascade)")
        if not (isinstance(topology, type) and issubclass(topology, CtleCircuit)):
            raise ValueError(f"{self.name}: a topology is a class of the contract (CtleCircuit), not {topology!r}")
        circuit = topology.from_response(self.main, self.loading, **device)
        noise = tuple((k, v) for k, v in (("noise_v_per_rthz", float(self.noise_v_per_rthz)),
                                          ("noise_input_v2_per_hz", self.noise_input_v2_per_hz),
                                          ("noise_output_v2_per_hz", self.noise_output_v2_per_hz), ("noise", self.noise))
                      if (v if k != "noise_v_per_rthz" else v > 0) is not None and (k != "noise" or v) and (k != "noise_v_per_rthz" or v))
        stated = StatedFigures(self.main, noise, self.noise_source, self.transfer_curve)
        return dataclasses.replace(self, main=None, circuit=circuit, stated=stated, noise_v_per_rthz=0.0, noise_input_v2_per_hz=None,
                                   noise_output_v2_per_hz=None, noise=(), transfer_curve=None)

    def curve_from_input(self, *, input_1db_v: float | None = None, input_ip3_v: float | None = None, thd: float | None = None,
                         hd2: float | None = None, amplitude_v: float | None = None, output_swing_v: float | None = None,
                         f_ref_hz: float = 0.0, source, name: str = "saturation") -> TransferCurve:
        """The output curve (:meth:`TransferCurve.saturation <linkelf.blocks.stages.TransferCurve.saturation>`) from figures stated at
        the CTLE's input (a data sheet's 1 dB point, intercept or THD amplitude), carried to its output by its own gain abs(H) at
        ``f_ref_hz`` (DC by default) at the setting it holds, once: the curve sits on the filter's output, so an input
        amplitude x becomes abs(H(f_ref)) x there. The input 1 dB point at another setting is then a derived figure,
        output_1db / abs(H) (:meth:`figures`). ``output_swing_v`` is the output's already and is taken as it is.

        Raises
        ------
        ValueError
            As :meth:`TransferCurve.saturation <linkelf.blocks.stages.TransferCurve.saturation>`, or a measured CTLE.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> c = Ctle("ctle", tb, CtleStage(13.28125e9, 13.28125e9, 53.125e9, -6.0))
        >>> k = c.curve_from_input(input_1db_v=0.4, source="data sheet")
        >>> round(k.curve.limit / (0.4 * 10 ** (-6 / 20)), 4)          # L = g x_1dB / 0.6125 at the output
        1.6327
        """
        if self.sparams is not None:
            raise ValueError(f"{self.name}: a measured CTLE's gain is its network section's")
        g = float(np.abs(np.prod([zpk_response(np.array([float(f_ref_hz)]), z) for z in self.filter.zpk], axis=0))[0])
        scale = (lambda v: None if v is None else g * float(v))
        return TransferCurve.saturation(output_swing_v=output_swing_v, input_1db_v=scale(input_1db_v), input_ip3_v=scale(input_ip3_v),
                                        thd=thd, hd2=hd2, amplitude_v=scale(amplitude_v), source=source, name=name)

    def figures(self, *, supply_v: float | None = None, tone_hz=(0.0,)) -> CtleFigures:
        """Step 3: its circuit's figures per setting, each given or derived, beside the stated figures it took over.

        Per setting: the input-referred noise, its average density over the link's band (0 to f_b / 2) and its RMS there, and the
        output noise's RMS to fs / 2, from the circuit's own noise (:meth:`CtleCircuit.noise
        <linkelf.core.signal.analog.ctle_contract.CtleCircuit.noise>`, analog); the output swing at DC; the input 1 dB point at each
        frequency of ``tone_hz`` (a deterministic solve of the large-signal path, a static sweep at 0 Hz and a tone's
        fundamental above, where the circuit has a path; the stated curve's limit over abs(H) where only that runs); the power at
        ``supply_v``; the peaking (the block's, 0 to f_baud). A figure the topology does not model is left out.

        Parameters
        ----------
        supply_v : float, optional
            The supply, for the power; without it, no power.
        tone_hz : sequence of float, default (0.0,)
            The frequencies of the 1 dB point, Hz, each below fs / 2.

        Returns
        -------
        CtleFigures

        Raises
        ------
        ValueError
            A CTLE with no circuit (its figures are the stated ones).
        """
        if self.circuit is None:
            raise ValueError(f"{self.name}: figures() reads a circuit's figures; attach one first (with_circuit)")
        return _ctle_figures(self, supply_v, tuple(float(f) for f in tone_hz))

    @property
    def input_load_f(self) -> float | None:
        """The capacitance it presents at its input, F (a link takes the block before's loading from it): its
        circuit's at its setting (the topology's ``input_load_f``) where the circuit holds it, else the capacitance of the input port
        that holds it once (the ``c_f`` of ``input_port``, where a lone stage's input capacitance is given); None with no circuit."""
        if self.circuit is None:
            return None
        own = float(self.circuit.at(self.index).input_load_f)
        if own > 0:
            return own
        c_port = getattr(self.input_port, "c_f", None)
        return float(c_port) if c_port is not None else own

    def with_loading(self, loading) -> "Ctle":
        """The same CTLE with ``loading`` (a :class:`~linkelf.core.signal.analog.ctle_contract.CtleLoading`)."""
        return dataclasses.replace(self, loading=loading)

    @staticmethod
    def _loading_for(c_next_f: float) -> CtleLoading:
        """The family's loading for a node that drives ``c_next_f`` (a link's resolution)."""
        return CtleLoading(float(c_next_f))

    def _loading_capacitance(self) -> float:
        return float(self.loading.c_l_f)

    @classmethod
    def from_source_degenerated(cls, name: str, timebase: TimeBase, *, g_m_s, r_s_ohm, c_s_f, r_d_ohm, c_l_f, r_o_ohm=math.inf,
                                gamma: float = 2.0 / 3.0, flicker_corner_hz: float = 0.0, g_m_tail_s: float = 0.0,
                                temperature_k: float = 300.0, i_tail_a=None, law: str = "square", index: int = 0,
                                input_port=None, discretization: str = "prewarp", circuit_noise: bool = True,
                                compression: bool = True) -> "Ctle":
        """A CTLE built from one source-degenerated differential pair: its transfer, its noise (form 3) and, with
        ``i_tail_a``, its compression are the circuit's. A wrapper kept for its callers: ``Ctle(name, timebase,
        circuit=SourceDegeneratedCtle(...))``.

        Parameters
        ----------
        name : str
        timebase : TimeBase
        g_m_s, r_s_ohm, c_s_f, r_d_ohm, c_l_f, r_o_ohm, gamma, flicker_corner_hz, g_m_tail_s, temperature_k, i_tail_a, law
            The circuit, as :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle` takes it: R_S and C_S the total
            values between the two sources, R_D and C_L each side's, C_L the output node's whole capacitance with what the CTLE
            drives, once; any of g_m to I_T a table of one value per setting.
        index : int, default 0
            The setting.
        input_port : RxPort, optional
            The input a section ending at this block sees; its ``c_f`` holds the pair's input capacitance, once.
        discretization : {"prewarp", "bilinear"}, default "prewarp"
        circuit_noise, compression : bool, default True
            The two switches of the block (its own noise; the large-signal path, which acts only with ``i_tail_a``: the block's
            ``circuit_compression``).

        Returns
        -------
        Ctle
            ``circuit`` set, ``main`` None; its noise is form 3, ``<name>.output_noise``.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> c = Ctle.from_source_degenerated("ctle", tb, g_m_s=20e-3, r_s_ohm=200.0, c_s_f=159.15e-15, r_d_ohm=250.0, c_l_f=15.9e-15)
        >>> round(c.dc_gain_db, 4), round(c.peaking_db, 3), c.circuit.textbook().ideal_peaking
        (4.437, 6.965, 3.0)
        """
        from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle       # the wrapper's own topology

        return cls(name, timebase, index=index, input_port=input_port, discretization=discretization, circuit_noise=circuit_noise,
                   circuit_compression=compression, circuit=SourceDegeneratedCtle(
                       g_m_s, r_s_ohm, c_s_f, r_d_ohm, c_l_f, r_o_ohm=r_o_ohm, gamma=gamma, flicker_corner_hz=flicker_corner_hz,
                       g_m_tail_s=g_m_tail_s, temperature_k=temperature_k, i_tail_a=i_tail_a, law=law))

    @classmethod
    def from_response(cls, name: str, timebase: TimeBase, *, f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db, c_l_f: float,
                      gamma: float = 2.0 / 3.0, flicker_corner_hz: float = 0.0, g_m_tail_s: float = 0.0, temperature_k: float = 300.0,
                      i_tail_a=None, law: str = "square", index: int = 0, input_port=None,
                      discretization: str = "prewarp", circuit_noise: bool = True, compression: bool = True, topology=None,
                      omega_t_rad_per_s: float | None = None, **device) -> "Ctle":
        """A CTLE given by its system-level response, a family setting's f_z, f_p1, f_p2 and g_DC (as :class:`CtleStage` holds them),
        and its load capacitance C_L, built from the circuit of ``topology`` derived from them (:meth:`with_circuit` on the block these arguments describe at the system level). The default topology is the source-degenerated
        pair (:meth:`SourceDegeneratedCtle.from_response
        <linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.from_response>`). Its transfer is the family's, to rounding;
        its noise is the derived circuit's (form 3), so the system's figures give the noise; with ``i_tail_a`` it compresses as the
        pair does.

        Parameters
        ----------
        name : str
        timebase : TimeBase
        f_zero_hz, f_pole1_hz, f_pole2_hz : float or sequence
            One value each, or a table whose values are all one: they set g_m and R_D, shared by every setting.
        dc_gain_db : float or sequence
            g_DC, one value or a table, one per setting: each setting's R_S and C_S.
        c_l_f : float
            C_L, each output node's capacitance, F: what the CTLE drives, its drains and wiring, once (its ``loading``).
        gamma, flicker_corner_hz, g_m_tail_s, temperature_k, i_tail_a, law
            The noise values (gamma 2/3, an ideal tail by default) and the large-signal law, as the circuit takes them.
        index : int, default 0
        input_port : RxPort, optional
        discretization : {"prewarp", "bilinear"}, default "prewarp"
        circuit_noise : bool, default True
            The derived circuit's own noise drawn and weighed; False: none (the switch).
        compression : bool, default True
            With ``i_tail_a``, the pair's large-signal path (the block's ``circuit_compression``); False: the circuit runs linear,
            ``i_tail_a`` kept for its power figure.
        topology : type, optional
            A class of the contract (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`); default the source-degenerated
            pair.
        omega_t_rad_per_s : float, optional
            The devices' transit frequency: a response whose gain-bandwidth reaches it is refused (the topology's
            ``from_response``).
        **device
            Further values the topology takes (a pair's ``v_star_v``).

        Returns
        -------
        Ctle
            ``circuit`` the derived one, ``main`` None, ``loading`` ``CtleLoading(c_l_f)``.

        Raises
        ------
        UnrealizableResponse
            As the topology's ``from_response``: a setting whose first pole lies below its zero (f_p1 < g f_z); a gain-bandwidth past
            the transit frequency. A :class:`ValueError`.
        ValueError
            Tables of f_z, f_p1 or f_p2 whose values differ or whose length is not ``dc_gain_db``'s, a C_L not above 0.

        Warns
        -----
        CtleDegenerationCapacitanceWarning
            As the circuit's ``from_response``
            (:class:`~linkelf.core.signal.analog.ctle_circuit.CtleDegenerationCapacitanceWarning`): a setting whose derived C_S is more
            than 100 times C_L, its peaking so near 0 dB that no capacitor the circuit can be built with holds its zero.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> c = Ctle.from_response("ctle", tb, f_zero_hz=13.28125e9, f_pole1_hz=13.28125e9, f_pole2_hz=53.125e9,
        ...                        dc_gain_db=(-12.0, -11.0, -6.0), c_l_f=59.917e-15, index=1)
        >>> round(c.dc_gain_db, 6), round(c.peaking_db, 2), round(c.circuit.at(1).r_s_ohm, 1)
        (-11.0, 9.15, 254.8)
        """
        from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle       # the wrapper's default topology

        topology = SourceDegeneratedCtle if topology is None else topology
        if not (isinstance(topology, type) and issubclass(topology, CtleCircuit)):
            raise ValueError(f"{name}: a topology is a class of the contract (CtleCircuit), not {topology!r}")
        device = dict(device, gamma=gamma, flicker_corner_hz=flicker_corner_hz, g_m_tail_s=g_m_tail_s, temperature_k=temperature_k,
                      i_tail_a=i_tail_a, law=law)
        if omega_t_rad_per_s is not None:
            device["omega_t_rad_per_s"] = omega_t_rad_per_s
        circuit = topology.from_response(CtleStage(f_zero_hz, f_pole1_hz, f_pole2_hz, dc_gain_db), CtleLoading(c_l_f), **device)
        return cls(name, timebase, index=index, input_port=input_port, discretization=discretization, circuit_noise=circuit_noise,
                   circuit_compression=compression, circuit=circuit, loading=CtleLoading(c_l_f))

    @classmethod
    def from_passive_rc(cls, name: str, timebase: TimeBase, *, r1_ohm, c1_f, r2_ohm, c2_f, temperature_k: float = 300.0,
                        index: int = 0, input_port=None, discretization: str = "prewarp", circuit_noise: bool = True) -> "Ctle":
        """A CTLE built from the passive RC network: R1 with C1 in series, R2 with C2 in shunt, each leg's, any a table.
        ``circuit_noise`` False: its resistors' noise is not drawn. A wrapper kept for its callers.

        Returns
        -------
        Ctle
            ``circuit`` a :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`; its noise, its resistors', is form 3.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> p = Ctle.from_passive_rc("ctle", tb, r1_ohm=1000.0, c1_f=100e-15, r2_ohm=500.0, c2_f=100e-15)
        >>> round(p.dc_gain_db, 4), round(p.circuit.ideal_peaking_db, 4)
        (-9.5424, 3.5218)
        """
        from linkelf.core.signal.analog.ctle_circuit import PassiveRcCtle               # the wrapper's own topology

        return cls(name, timebase, index=index, input_port=input_port, discretization=discretization, circuit_noise=circuit_noise,
                   circuit=PassiveRcCtle(r1_ohm, c1_f, r2_ohm, c2_f, temperature_k=temperature_k))

    def sparams_setting(self):
        return self.index if self.shelf_index is None else (self.index, self.shelf_index)

    @property
    def n_settings(self) -> int:
        """Settings of the main stage or of the circuit's tables; measured, the entries of its table."""
        if self.sparams is not None:
            return len(self.sparams)
        return self.circuit.n_settings if self.circuit is not None else _n_settings(self.main)

    @property
    def dc_gain_db(self) -> float:
        """g_DC of the selected setting: the circuit's DC gain in dB when built from one."""
        if self.circuit is not None:
            return float(20 * np.log10(abs(self.circuit.at(self.index).dc_gain)))
        return _setting(self.main, self.index)[3]

    @property
    def compression_on(self) -> bool:
        """The circuit's large-signal switch in force: ``circuit_compression``, and ``compression`` (its old name) where given."""
        return bool(self.circuit_compression and self.compression is not False)

    @property
    def compresses(self) -> bool:
        """Whether its circuit's own large-signal law runs (a pair with a tail current, ``circuit_compression`` on): then the
        statistical engine refuses it, and the time domain runs the pair's law inside the degeneration's loop on the signal with the
        input-referred noise, adding the circuit's own noise and the output-referred forms after the pair, uncompressed. Read from
        its large-signal path; a stated curve alone is not this."""
        return self._path is not None and bool(self._path.laws())

    @property
    def peaking_db(self) -> float:
        """Largest gain over 0 to f_baud against the DC gain, in dB, of the analog response (0 when bypassed): the peaking in the
        link's band, the figure a setting is named by and the one :meth:`with_setting` picks by. A circuit's own
        ``peaking_db`` (:class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`'s and the others') is the response's
        rise over every frequency, the device's figure with no band: the two agree where the peak lies below f_baud, as a pair's does
        with its second pole near f_b, and this one is lower where the response still rises at f_baud (the passive network of
        :meth:`from_passive_rc`'s example: 3.517 dB here, 3.522 dB its own, which it approaches only far above its pole)."""
        if self.bypass:
            return 0.0
        f_baud = 1 / self.timebase.ui_s
        f = np.r_[0.0, np.geomspace(1e-4, 1.0, 801) * f_baud]
        mag = np.abs(np.prod([zpk_response(f, z) for z in self.filter.zpk], axis=0))
        return float(20 * np.log10(np.max(mag) / mag[0]))

    def with_setting(self, *, index=None, shelf_index=None, dc_gain_db=None, shelf_dc_gain_db=None, peaking_db=None,
                     bypass=None) -> "Ctle":
        """The same CTLE at another setting, by index or by value.

        Parameters
        ----------
        index, shelf_index : int, optional
            The setting.
        dc_gain_db, shelf_dc_gain_db : float, optional
            By value: the entry of the stage's table with this g_DC (or g_DC2), an error if it has none. A
            stage with a single value takes the new value as it is, so it is a continuous knob. Built from a circuit: the setting
            whose DC gain is within 1e-6 dB of it, an error if none is.
        peaking_db : float, optional
            The main stage's setting whose :attr:`peaking_db` is nearest; needs a table.
        bypass : bool, optional

        Returns
        -------
        Ctle
            A new block; this one does not change.
        """
        changes = {k: v for k, v in (("index", index), ("shelf_index", shelf_index), ("bypass", bypass))
                   if v is not None}
        if peaking_db is not None:
            n = self.n_settings
            if n == 1:
                raise ValueError(f"{self.name}: peaking is chosen from a table of settings, and this one has one entry")
            live = dataclasses.replace(self, bypass=False)
            got = [dataclasses.replace(live, index=i).peaking_db for i in range(n)]
            changes["index"] = int(np.argmin(np.abs(np.asarray(got) - peaking_db)))
        if dc_gain_db is not None:
            if self.circuit is not None:
                got = np.array([20 * np.log10(abs(self.circuit.at(i).dc_gain)) for i in range(self.n_settings)])
                found = np.flatnonzero(np.abs(got - float(dc_gain_db)) <= 1e-6)
                if not found.size:
                    raise ValueError(f"{self.name}: {dc_gain_db:g} dB is not the DC gain of a setting of its circuit "
                                     f"{np.round(got, 6).tolist()}")
                changes["index"] = int(found[0])
            else:
                changes.update(self._by_value("main", "index", dc_gain_db))
        if shelf_dc_gain_db is not None:
            if self.shelf is None:
                raise ValueError(f"{self.name} has no shelf")
            changes.update(self._by_value("shelf", "shelf_index", shelf_dc_gain_db))
        return dataclasses.replace(self, **changes)

    def _by_value(self, stage_name, index_name, value) -> dict:
        stage = getattr(self, stage_name)
        table = np.atleast_1d(np.asarray(stage.dc_gain_db, dtype=float))
        if table.size == 1:
            return {stage_name: stage._replace(dc_gain_db=float(value))}
        found = np.flatnonzero(np.isclose(table, value, rtol=0.0, atol=1e-9))
        if not found.size:
            raise ValueError(f"{self.name}: {value:g} dB is not one of the settings {table.tolist()}")
        return {index_name: int(found[0])}

    # ------------------------------------------------------------------ its noise

    def _noise_forms(self) -> tuple[str, ...]:
        """The forms of its own noise it draws, by the field that gives each, the stated ones a circuit gave back to the run (its
        switch off, or a topology with no noise) among them."""
        f = self._forms if self._forms is not None else self._effective_forms()
        own = (("noise_v_per_rthz", bool(self.noise_v_per_rthz)), ("noise_input_v2_per_hz", self.noise_input_v2_per_hz is not None),
               ("noise_output_v2_per_hz", self.noise_output_v2_per_hz is not None), ("noise", bool(self.noise)))
        return tuple(name for name, on in own if on) + f.stated + (("circuit",) if self._circuit_draws() else ())

    def _circuit_draws(self) -> bool:
        """Whether its circuit's own noise is drawn: a circuit with noise, and ``circuit_noise`` on."""
        return bool(self.circuit is not None and self.circuit_noise and self.circuit.has_noise)

    def _counted_forms(self) -> tuple[str, ...]:
        forms = self._noise_forms()
        if "circuit" in forms:                      # form 3 beside a circuit: what lies outside it, an output buffer's
            forms = tuple(f for f in forms if f != "noise_output_v2_per_hz")
        return forms

    def _warn_forms(self, before=None) -> None:
        """Warn of two forms, once: not again on a copy (``dataclasses.replace``: another setting, the same forms)."""
        forms = self._counted_forms()
        if isinstance(before, Ctle) and before._counted_forms() == forms:
            return
        if len(forms) > 1:
            _warn_outside(f"{self.name}: its noise is given in {len(forms)} forms ({', '.join(forms)}), and each is drawn and added, "
                          "so the same noise may be counted twice: keep one", CtleNoiseDoubleCountWarning,
                          stacklevel=3, skip_file_prefixes=_SKIP_FRAMES)

    def _draws(self) -> tuple:
        """``(input, output)``: the sources it draws, each on its grid, the input-referred ones (forms 1 and 2) at its input and the
        output-referred ones (form 3, the circuit's, ``noise``) at its output."""
        fs = 1 / self.timebase.dt_s
        grid = np.linspace(0.0, fs / 2, _CTLE_NOISE_POINTS)
        forms = self._forms
        flat = float(forms.v_per_rthz) ** 2
        spec = _spectrum(self.name, "noise_input_v2_per_hz", forms.input)
        inputs = ()
        if flat or spec is not None:
            psd = np.full(grid.shape, flat) + (_values(spec, grid) if spec is not None else 0.0)
            inputs = (NoiseSource.voltage(f"{self.name}.input_noise", f_hz=grid, psd_v2_per_hz=psd),)
        out_spec = _spectrum(self.name, "noise_output_v2_per_hz", forms.output)
        parts = []
        if out_spec is not None:
            parts.append(_values(out_spec, grid))
        if self._circuit_draws():
            parts.append(self._circuit_density()(grid))
        outputs = (NoiseSource.voltage(f"{self.name}.output_noise", f_hz=grid, psd_v2_per_hz=sum(parts)),) if parts else ()
        return inputs, outputs + forms.sources

    def _circuit_source(self):
        """The circuit's own noise at the output, ``<name>.circuit_noise``, as :meth:`_draws` adds it into ``<name>.output_noise``; None
        when the block draws none (no circuit, ``circuit_noise`` off, or a circuit with no noise)."""
        if not self._circuit_draws():
            return None
        fs = 1 / self.timebase.dt_s
        grid = np.linspace(0.0, fs / 2, _CTLE_NOISE_POINTS)
        return NoiseSource.voltage(f"{self.name}.circuit_noise", f_hz=grid, psd_v2_per_hz=self._circuit_density()(grid))

    def _circuit_density(self) -> _CtleCircuitDensity:
        """The circuit's own noise density at the output, at the setting the block holds, through that setting's sampled response."""
        return _CtleCircuitDensity(self.circuit.at(self.index), self.filter.sos, 1 / self.timebase.dt_s)

    def _streams_drawn(self) -> tuple:
        """``(input, output, circuit)``: the sources a time-domain run draws, in the order it keys them from the block's generator. The
        circuit's own noise is drawn apart from the output spectrum it is declared with and after every other source, so switching
        ``circuit_noise`` or adding a circuit moves no other source's draws: with it on the run is the run with
        it off plus the circuit's stream. Without the circuit's noise these are :meth:`_draws`'s own, drawn as before."""
        inputs, outputs = self._drawn
        circuit = self._circuit_source()
        if circuit is None:
            return inputs, outputs, None
        out_spec = _spectrum(self.name, "noise_output_v2_per_hz", self._forms.output)
        alone = ()
        if out_spec is not None:                                        # the output spectrum as it is drawn without the circuit
            grid = circuit.spectrum.f_hz
            alone = (NoiseSource.voltage(f"{self.name}.output_noise", f_hz=grid, psd_v2_per_hz=sum([_values(out_spec, grid)])),)
        return inputs, alone + self._forms.sources, circuit

    def _output_referred(self) -> tuple:
        """Every source it draws, referred to its output: the input-referred ones through its sampled response."""
        inputs, outputs = self._drawn
        if not inputs:
            return outputs
        f = inputs[0].spectrum.f_hz
        h2 = np.abs(sos_response(self.filter.sos, f, 1 / self.timebase.dt_s)) ** 2
        return tuple(NoiseSource.voltage(s.source_id, f_hz=f, psd_v2_per_hz=s.spectrum.psd * h2) for s in inputs) + outputs

    def quiet(self) -> "Ctle":
        """The same CTLE with none of its own noise: ``circuit_noise`` off (every stage of a cascade with it), no other form, no
        sources in ``noise``, no stated noise; the same circuit, transfer and compression."""
        if not self._noise_forms():
            return self
        stated = self.stated._replace(noise=()) if self.stated is not None and self.stated.noise else self.stated
        return dataclasses.replace(self, noise=(), noise_v_per_rthz=0.0, noise_input_v2_per_hz=None, noise_output_v2_per_hz=None,
                                   circuit_noise=False, stated=stated)

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        drawn = self._output_referred()
        noise = (Source("noise", declares=drawn),) if drawn else ()          # drawn by the code before it, joining after its curves
        stated = tuple(c for c in self._curves if c is not self.transfer_curve)  # a stated curve the system level answers for
        if self.compresses:
            laws = self._path.describe()
            curves = tuple(TransferCurve(name, self.forward if k == 0 else None, curve=law.curve, takes=law.takes, gives=law.gives)
                           for k, (name, law) in enumerate(laws))   # each law of its path, its own loop run by the one forward
            return (*curves, Filter("response", form=self.filter.zpk, h=self._h), *stated, self.curve_stage(), *noise)
        return (Filter("response", self.forward, form=self.filter.zpk, h=self._h), *stated, self.curve_stage(), *noise)

    def large_signal_path(self):
        """Its one large-signal path, whichever level gives it: its circuit's (a pair's law in the degeneration's
        loop, :meth:`CtleCircuit.large_signal <linkelf.core.signal.analog.ctle_contract.CtleCircuit.large_signal>`), and on its
        output each curve that runs, the system level's (:class:`~linkelf.core.signal.analog.circuit_contract.OutputCurvePath`); None
        when it runs linear. A time-domain run applies the same: the circuit's path in its step, then the curves, then its output noise
        (rule 1).

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
        >>> c = Ctle("ctle", tb, CtleStage(13.28125e9, 13.28125e9, 53.125e9, -6.0),
        ...          transfer_curve=TransferCurve.saturation(output_swing_v=0.35, source="design"))
        >>> p = c.large_signal_path()
        >>> p.level, p.laws(), round(float(p.finish(np.array([10.0]))[0]), 6)
        ('system', (), 0.35)
        """
        if self.sparams is not None or self.bypass:
            return None
        path = self._path if self.compresses else None
        for curve in self._curves:
            path = OutputCurvePath(path if path is not None else LinearPath(self.filter.sos, "system"), curve)
        return path

    def _running(self):
        """The code of a step: as every block's (:meth:`Block._running <linkelf.blocks.base.Block._running>`, its ``transfer_curve``
        on its output), and a stated curve the system level answers for on its output before it."""
        if not self.bypass and self._curves_inside:
            return self.forward
        if self.bypass or self.sparams is not None or all(c is self.transfer_curve for c in self._curves):
            return super()._running()
        return _with_curves(self, self._curves)

    @property
    def _curves_inside(self) -> bool:
        """Whether :meth:`forward` applies the block's curves itself, before its output noise joins (rule 1)."""
        return bool(self._curves and self.sparams is None and (self._drawn[1] or self._recomputes_noise()))

    def _bent(self, x):
        """``x`` through the curves that run on the output, where :meth:`forward` applies them itself; else ``x``."""
        if self._curves_inside:
            for curve in self._curves:
                x = curve.output(x)
        return x

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        lv = self.filter.linear(f_hz)
        note = lv.note if not self.compresses else f"{lv.note}; the small-signal response of a pair that compresses"
        return dataclasses.replace(lv, noise=self._output_referred(), note=note)

    def _recomputes_noise(self) -> bool:
        """A Live setting on a circuit with noise: its output noise is recomputed at each setting the loop moves it to."""
        return bool(self.setting_input and self._circuit_draws())

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        self.filter.init_state(timebase, rng)                          # checks the grid
        inputs, outputs, circuit = self._streams_drawn()
        fs = 1 / timebase.dt_s
        streams = {"noise_in": tuple(noise_source_stream(s, fs, rng, n_fft=_CTLE_NOISE_FFT) for s in inputs),
                   "noise_out": tuple(noise_source_stream(s, fs, rng, n_fft=_CTLE_NOISE_FFT) for s in outputs)}
        if self._recomputes_noise():
            # one white sequence, shaped by the FIR of the setting in force: each setting's stream is built when the setting is first
            # reached, from the one seed the block draws here from its own generator, last, so every setting's stream shapes the same
            # white samples, read at the output's own sample index
            streams["noise_set"] = {"seed": int(rng.integers(0, 2 ** 63 - 1)), "streams": {}}
        elif circuit is not None:                                       # keyed last: no other source's key depends on it
            streams["noise_out"] += (noise_source_stream(circuit, fs, rng, n_fft=_CTLE_NOISE_FFT),)
        if self.compresses:
            return {"pairs": self._path.init_state(), **streams}
        if not self.setting_input:
            return None if not (inputs or outputs or circuit is not None) else {"filter": None, **streams}
        return {"w": None, "index": self.index, "held": np.zeros(0), "held_start": 0, "chosen": np.zeros(0, np.int64),
                "chosen_start": 0, "at": {}, **streams}

    def _setting_noise(self, noise_set: dict, block: "Ctle", at: int, n: int) -> tuple:
        """The output noise of the setting ``block`` holds (this block rebuilt at that setting: its circuit there, through its response
        there) at the output's samples ``at`` to ``at + n``, shaping the one white sequence every setting shares. A
        setting's stream is moved on to ``at`` when it comes back into force, so its noise is what it would be had that setting been in
        force from the start of the run, and a switch has no start-up of its own."""
        stream, pos = noise_set["streams"].get(block.index, (None, 0))
        if stream is None:
            stream = noise_source_stream(block._circuit_source(), 1 / self.timebase.dt_s, np.random.default_rng(noise_set["seed"]),
                                         n_fft=_CTLE_NOISE_FFT)
        while pos < at:                                                   # the samples while another setting was in force
            stream, _ = noise_read(stream, min(at - pos, 1 << 18))
            pos = min(at, pos + (1 << 18))
        stream, v = noise_read(stream, n)
        return {**noise_set, "streams": {**noise_set["streams"], block.index: (stream, at + n)}}, v

    def _setting_block(self, st, i) -> "Ctle":
        """This block at setting ``i``, built once and kept in the state (a setting takes part again and again): its sections and, with
        a circuit's noise, its noise spectrum."""
        if i not in st["at"]:
            st["at"][i] = dataclasses.replace(self, index=i)
        return st["at"][i]

    def _sos_of(self, st, i):
        """The sections of setting ``i``, kept in the state."""
        return self._setting_block(st, i).filter.sos

    def _process_scheduled(self, chunk, state, settings):
        """Emit the held waveform up to the last sample whose UI has a setting."""
        st = dict(state)
        m = self.timebase.samples_per_ui
        s0 = int(self.ui0_sample or 0)
        x = np.asarray(chunk.values, dtype=float)
        if st.get("noise_in"):
            st["noise_in"], v = noise_read(st["noise_in"], x.size)
            x = x + v
        held = np.r_[st["held"], x]
        start, chosen = st["held_start"], st["chosen"]
        for s in settings:
            if s.name != "setting":
                continue
            if s.apply_at_symbol != st["chosen_start"] + chosen.size:
                raise ValueError(f"{self.name}: settings must continue at UI {st['chosen_start'] + chosen.size}")
            chosen = np.r_[chosen, np.asarray(s.value, dtype=np.int64)]
        n = 0
        if chosen.size:
            n = int(np.clip(s0 + m * (st["chosen_start"] + chosen.size) - start, 0, held.size))
        if n == 0:
            st.update(held=held, chosen=chosen)
            return ProcessResult(out=Chunk(np.zeros(0), start, chunk.timebase, "waveform", chunk.unit), state=st,
                                 consumed=chunk.n, observables={"setting": st["index"]})
        ui = np.floor_divide(start + np.arange(n) - s0, m)             # samples before UI 0 take UI 0's setting
        which = chosen[np.maximum(ui - st["chosen_start"], 0)]
        cuts = np.flatnonzero(np.diff(which)) + 1
        y = np.empty(n)
        for a, b in zip(np.r_[0, cuts], np.r_[cuts, n]):
            i = int(which[a])
            if i != st["index"]:
                st["w"] = None if st["w"] is None else sos_df2_switch(self._sos_of(st, st["index"]), self._sos_of(st, i), st["w"])
                st["index"] = i
            y[a:b], st["w"] = sos_df2_chunk(self._sos_of(st, i), held[a:b], st["w"])
            y[a:b] = self._bent(y[a:b])
            if st.get("noise_set") is not None:                        # the output noise of the setting in force
                st["noise_set"], v = self._setting_noise(st["noise_set"], self._setting_block(st, i), int(start + a), int(b - a))
                y[a:b] += v
        if st.get("noise_out"):
            st["noise_out"], v = noise_read(st["noise_out"], n)
            y = y + v
        stop = start + n
        drop = max(int((stop - s0) // m) - st["chosen_start"], 0)
        st.update(held=held[n:], held_start=stop, chosen=chosen[drop:], chosen_start=st["chosen_start"] + drop)
        return ProcessResult(out=Chunk(y, start, chunk.timebase, "waveform", chunk.unit), state=st, consumed=chunk.n,
                             observables={"setting": st["index"]})

    def _process_noisy(self, chunk, state):
        """Input noise, the filter (or the circuit's large-signal path), output noise."""
        _same_kind(self.name, chunk)
        st = dict(state)
        x = np.asarray(chunk.values, dtype=float)
        if st["noise_in"]:
            st["noise_in"], v = noise_read(st["noise_in"], x.size)
            x = x + v
        if self.compresses:
            x, st["pairs"] = self._path.process(x, st["pairs"])
        else:
            x, st["filter"] = sos_chunk(self.filter.sos, x, st["filter"])
        x = self._bent(x)
        if st["noise_out"]:
            st["noise_out"], v = noise_read(st["noise_out"], x.size)
            x = x + v
        return ProcessResult(out=Chunk(x, chunk.start, chunk.timebase, "waveform", chunk.unit), state=st, consumed=chunk.n)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if self.setting_input:
            _same_kind(self.name, chunk)
            return self._process_scheduled(chunk, state, settings)
        if self.compresses or self._drawn[0] or self._drawn[1]:        # the circuit's own noise is in _drawn's output source
            return self._process_noisy(chunk, state)
        return self.filter.forward(chunk, state, settings)
