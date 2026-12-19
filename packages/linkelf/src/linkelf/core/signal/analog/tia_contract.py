"""The TIA's topology contract: what a :class:`~linkelf.blocks.analog.Tia` asks of any
circuit it holds, and the response, loading and figures that go with it.

A topology is a class that meets :class:`TiaCircuit`. The block holds an object of it in ``Tia.circuit`` and calls it: its analog
sections (:meth:`TiaCircuit.sections`, the loop's transimpedance; an output buffer is the block's own part after it), the photodiode
capacitance it holds at its summing node (:attr:`TiaCircuit.source_capacitance_f`), what the section in front sees at its pin
(:meth:`TiaCircuit.input_impedance`, the pin form), its own noise (:meth:`TiaCircuit.input_density`, and
:meth:`TiaCircuit.pin_noise` with what its pin sees, read with the block's ``circuit_noise`` on), the calibration of its amplifier's
noise to a data sheet's averaged figure (:meth:`TiaCircuit.calibrate_noise`), a double count within its own noise
form (:meth:`TiaCircuit.noise_double_count`), its large-signal path (:meth:`TiaCircuit.large_signal`, None while no TIA topology
models one) and its figures. The block never asks which class it holds. The package's topology is
:class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`.

**From the response**. :meth:`TiaCircuit.from_response` builds the circuit whose transimpedance is the stated response
(:class:`TiaResponse`: R_T, the -3 dB bandwidth, and Q or the peaking) on its loading (:class:`TiaLoading`: C_T, the summing node's
capacitance), with the device values the topology needs, or refuses with the reason
(:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import zpk_response
from linkelf.core.signal.analog.circuit_contract import CircuitFigures, SampleGrid, UnrealizableResponse

__all__ = ["TiaCircuit", "TiaLoading", "TiaResponse", "TiaFigures"]


class TiaLoading(NamedTuple):
    """A TIA's loading condition: the capacitance at its summing node.

    Attributes
    ----------
    c_t_f : float
        C_T, every capacitance at the summing node (the photodiode's where it sits at the pin with nothing between, the amplifier's
        input with its pad), F, above 0.
    c_pd_f : float, default 0
        The part of ``c_t_f`` that is the photodiode's.

    Examples
    --------
    >>> TiaLoading(100e-15).c_pd_f
    0.0
    """

    c_t_f: float
    c_pd_f: float = 0.0


class TiaResponse(NamedTuple):
    """A TIA's system-level response: its DC transimpedance, its -3 dB bandwidth and its shape, Q or the peaking.

    Attributes
    ----------
    z_t_ohm : float
        R_T, the DC transimpedance, ohm.
    bandwidth_hz : float
        The -3 dB bandwidth, Hz.
    q, peaking_db : float, optional
        The second-order response's Q, or its peaking in dB; neither: one pole.

    Examples
    --------
    >>> TiaResponse(400.0, 40e9, q=2 ** -0.5).peaking_db is None
    True
    """

    z_t_ohm: float
    bandwidth_hz: float
    q: float | None = None
    peaking_db: float | None = None


class TiaFigures(CircuitFigures):
    """A TIA's figures (:meth:`~linkelf.blocks.analog.Tia.figures`): the circuit's transimpedance, bandwidth, Q, peaking, input
    resistance and input-referred noise (its density at a low frequency and its averaged figure, as a data sheet quotes it), each given
    or derived, and the stated figures it took over beside them
    (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class TiaCircuit(ABC):
    """The interface every TIA topology meets (module notes). A topology's own class may hold whatever values it needs; the block
    reads it only through these members.

    Subclasses give :meth:`sections`; the rest have defaults: no photodiode capacitance held, no pin form, no noise, no large-signal
    law, not derived from a response.
    """

    @classmethod
    def from_response(cls, response: TiaResponse, loading: TiaLoading, **device) -> "TiaCircuit":
        """The circuit of this topology whose transimpedance is ``response`` on ``loading``, with the device values ``device``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives the response on that loading, with the reason; here, a topology that is built from its
            values only.
        """
        raise UnrealizableResponse(f"a {cls.__name__} is built from its own values; it derives no circuit from a response")

    # ------------------------------------------------------------------ the transfer

    @abstractmethod
    def sections(self) -> tuple:
        """Its analog transimpedance as zero-pole-gain sections in signal order, ohm (each a :class:`~linkelf.core.operators.filters.Zpk`)."""

    def transfer(self, f_hz) -> np.ndarray:
        """Its analog transimpedance on ``f_hz``, ohm: the product of its sections'."""
        f = np.atleast_1d(np.asarray(f_hz, dtype=float))
        return np.prod([zpk_response(f, z) for z in self.sections()], axis=0)

    @property
    def source_capacitance_f(self) -> float:
        """The photodiode capacitance it holds at its summing node, F: 0 here (none)."""
        return 0.0

    def input_impedance(self, f_hz) -> np.ndarray:
        """What a section in front sees at its pin, per leg, ohm (the pin form).

        Raises
        ------
        ValueError
            A topology with no pin form (here).
        """
        raise ValueError(f"a {type(self).__name__} has no pin form: its input impedance is not modelled")

    def at_pin(self) -> "TiaCircuit":
        """The same circuit referred to its pin, holding no photodiode capacitance.

        Raises
        ------
        ValueError
            A topology with no pin form (here).
        """
        raise ValueError(f"a {type(self).__name__} has no pin form")

    # ------------------------------------------------------------------ its noise

    @property
    def has_noise(self) -> bool:
        """Whether any of its own noise sources is on: none here."""
        return False

    def input_density(self, f_hz) -> np.ndarray:
        """Its equivalent input-referred noise current on ``f_hz``, A^2/Hz, with the photodiode capacitance it holds: 0 here."""
        return np.zeros(np.shape(np.asarray(f_hz, dtype=float)))

    def pin_noise(self, f_hz, z_source_ohm=None, *, front_end_a2_per_hz=None):
        """Its noise referred to its pin with the source impedance its pin sees.

        Raises
        ------
        ValueError
            A topology with no pin form (here).
        """
        raise ValueError(f"a {type(self).__name__} has no pin form: its noise at the pin is not modelled")

    def calibrate_noise(self, averaged_a_per_rthz: float, source=None, *, buffer=None) -> "TiaCircuit":
        """The same circuit with its amplifier's noise set so its averaged input-referred noise with ``source`` (and ``buffer``) is a
        data sheet's ``averaged_a_per_rthz``.

        Raises
        ------
        ValueError
            A topology with no amplifier noise to set (here).
        """
        raise ValueError(f"a {type(self).__name__} has no amplifier noise to calibrate to an averaged figure")

    def averaged_noise(self, source=None, *, buffer=None) -> float:
        """Its input-referred noise averaged as a data sheet quotes it, A/sqrt(Hz).

        Raises
        ------
        ValueError
            A topology that models no noise (here).
        """
        raise ValueError(f"a {type(self).__name__} models no noise")

    def without_noise(self) -> "TiaCircuit":
        """The same circuit with none of its own noise sources, for a stated figure that is the whole TIA's noise in its place: itself
        here (none).

        Raises
        ------
        ValueError
            A topology whose noise values cannot all be switched off at once beside a stated figure (one would count it twice), with
            the reason.
        """
        return self

    def noise_double_count(self) -> str:
        """Why its own noise values may count one noise twice, or ``""``: none here."""
        return ""

    # ------------------------------------------------------------------ large signal and figures

    def large_signal(self, grid: SampleGrid):
        """Its large-signal path on ``grid`` (a :class:`~linkelf.core.signal.analog.circuit_contract.LargeSignalPath`), or None when
        it models none: here, and for every TIA topology."""
        return None

    @property
    def output_swing_v(self) -> float | None:
        """Its output's limit, V; None when it models none (here)."""
        return None

    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``: none here."""
        return ()

    def response_figures(self) -> tuple:
        """Its response's figures, ``((name, value, unit), ...)``: R_T, the bandwidth, Q, the peaking and the input resistance, as
        a topology gives them; none here."""
        return ()

    def given(self) -> tuple:
        """The names of :meth:`values` that were given, as against derived from the response and the loading: all here."""
        return tuple(name for name, _, _ in self.values())
