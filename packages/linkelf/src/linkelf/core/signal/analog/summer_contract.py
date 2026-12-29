"""The equalizer summer's topology contract: what an :class:`~linkelf.blocks.analog_dfe.AnalogDfe`
asks of any circuit its summer is built from, and the response, loading and figures that go with it.

A summer takes the sampled signal through a cursor pair and subtracts each tap's current at the same node before the slicer. A topology
is a class that meets :class:`SummerCircuit`. The block holds an object of it in ``AnalogDfe.circuit`` and calls it: the response it
gives (:attr:`SummerCircuit.response`), its own noise with the taps applied (:meth:`SummerCircuit.noise_rms_v`, read with the block's
``circuit_noise`` on), its cursor pair's large-signal law (:meth:`SummerCircuit.cursor_law`, read with ``circuit_compression`` on; None
when it models none) and its figures. The block never asks which class it holds. The package's topologies are
:class:`~linkelf.core.signal.analog.summer_circuit.ResistiveSummer` and
:class:`~linkelf.core.signal.analog.summer_circuit.IntegratingSummer`.

**From the response**. :meth:`SummerCircuit.from_response` builds the circuit whose settling, tap range and gain are the
stated ones (:class:`SummerResponse`) on its loading (:class:`SummerLoading`, the capacitance the summing node drives), with the device
values the topology needs, or refuses with the reason
(:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`). The settling alone fixes only R C: the loading fixes the
impedance level, and with it the noise and the power.

**A setting that moves recomputes the circuit**. The time constant, the window, the tap DAC's full scale and the slicer's
levels are settings of the block, and so is its loading; when one moves, the block asks :meth:`SummerCircuit.with_response` for the
circuit of the new response on that loading and the same devices. A circuit given by its own values derives nothing, so a block whose
settings are not the circuit's refuses it.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import CircuitFigures, UnrealizableResponse

__all__ = ["SummerCircuit", "SummerLoading", "SummerResponse", "SummerFigures"]


class SummerLoading(NamedTuple):
    """A summer's loading condition: the capacitance at each side of its summing node that is not its own.

    Attributes
    ----------
    c_l_f : float
        C_L, F, above 0, each side to ground: the inputs of every comparator on the node (data, edge and error samplers) and the
        wiring. The summer's own drains are added by the topology, once.

    Examples
    --------
    >>> SummerLoading(20e-15).c_l_f
    2e-14
    """

    c_l_f: float


class SummerResponse(NamedTuple):
    """A summer's system-level response: how its node follows a current, the most each tap may ask of it, and its gain.

    Attributes
    ----------
    tau_s : float, default 0
        The node's time constant, s; 0 for a summer that integrates.
    poles : int, default 1
        One pole, or two coincident poles of ``tau_s`` each.
    window_s : float, default 0
        The window an integrating summer integrates over, s; 0 for one that settles.
    tap_full_scale_v : tuple of float, default ()
        The largest feedback of each tap at the summing node, V differential: its share of the slicer's outer level times that level. 0
        for a loop-unrolled tap, which puts no current in the summer.
    gain : float, default 1
        The cursor path's voltage gain. An :class:`~linkelf.blocks.analog_dfe.AnalogDfe` passes its input at unit gain, so it asks for 1.

    Examples
    --------
    >>> SummerResponse(3e-12, tap_full_scale_v=(0.1,)).gain
    1.0
    """

    tau_s: float = 0.0
    poles: int = 1
    window_s: float = 0.0
    tap_full_scale_v: tuple = ()
    gain: float = 1.0


class SummerFigures(CircuitFigures):
    """A summer's figures (:meth:`~linkelf.blocks.analog_dfe.AnalogDfe.figures`): the circuit's values, its noise and power with the taps
    applied, each given or derived, and the stated figures it took over beside them
    (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class SummerCircuit(ABC):
    """The interface every summer topology meets (module notes). A topology's own class may hold whatever values it needs; the block
    reads it only through these members.

    Subclasses give :attr:`response`; the rest have defaults: no noise, no large-signal law, not derived from a response.
    """

    @classmethod
    def from_response(cls, response: SummerResponse, loading: SummerLoading, **device) -> "SummerCircuit":
        """The circuit of this topology that gives ``response`` on ``loading``, with the device values ``device``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives the response on that loading, with the reason; here, a topology that is built from its
            values only.
        """
        raise UnrealizableResponse(f"a {cls.__name__} is built from its own values; it derives no circuit from a response")

    @property
    @abstractmethod
    def response(self) -> SummerResponse:
        """The response the circuit gives, computed from its values and every load on its node."""

    @property
    def loading(self) -> SummerLoading | None:
        """The loading it was built on; None when it states none (here)."""
        return None

    def with_response(self, response: SummerResponse, loading: SummerLoading | None = None) -> "SummerCircuit":
        """The circuit of the same topology and devices for another response, on ``loading`` (None: its own) (module notes).

        Raises
        ------
        UnrealizableResponse
            A circuit that derives none from a response (here).
        """
        raise UnrealizableResponse(f"a {type(self).__name__} is built from its own values; it derives no circuit from a response")

    # ------------------------------------------------------------------ its noise

    @property
    def has_noise(self) -> bool:
        """Whether it has noise of its own: none here."""
        return False

    def noise_rms_v(self, taps_v=()) -> float:
        """Its own noise at the slicer, V RMS differential, with ``taps_v`` applied (each tap's feedback at the node, V): 0 here."""
        return 0.0

    # ------------------------------------------------------------------ its large-signal law

    def cursor_law(self):
        """Its cursor path's large-signal law, input volts to volts at the summing node before the feedback is subtracted; None when the
        topology models none (here)."""
        return None

    # ------------------------------------------------------------------ its loads and figures

    @property
    def input_load_f(self) -> float:
        """The capacitance each side of its cursor input presents to what drives it, F: 0 here."""
        return 0.0

    def power_w(self, supply_v: float, taps_v=()) -> float:
        """Its power from a supply of ``supply_v`` with ``taps_v`` applied, W.

        Raises
        ------
        ValueError
            A topology that models no power (here).
        """
        raise ValueError(f"a {type(self).__name__} models no power")

    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``: none here."""
        return ()

    def given(self) -> tuple:
        """The names of :meth:`values` that were given, as against derived from the response and the loading: all here."""
        return tuple(name for name, _, _ in self.values())


def _taps_v(taps_v) -> np.ndarray:
    """The taps' feedback at the node as magnitudes, V."""
    return np.abs(np.asarray(taps_v, dtype=float)).ravel()
