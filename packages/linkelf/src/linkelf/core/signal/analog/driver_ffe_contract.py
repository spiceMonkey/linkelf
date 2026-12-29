"""The driver FFE's topology contract: what a :class:`~linkelf.blocks.analog.DriverFfe` asks of any
circuit its output stage is built from, and the response, loading and figures that go with it.

A transmitter's FFE in its driver adds its taps at a terminated output: every segment, or every tail current, drives the line at once, so
the taps' sizes add to 1 and the peak is the driver's swing. A topology is a class that meets :class:`DriverFfeCircuit`. The block holds
an object of it in ``DriverFfe.circuit`` and calls it: the response it gives (:attr:`DriverFfeCircuit.response`), its output node's pole
and resistance, its noise and power at the weights applied, and its values. The block never asks which class it holds. The package's
topologies are :class:`~linkelf.core.signal.analog.driver_ffe_circuit.SegmentedVoltageDriver`,
:class:`~linkelf.core.signal.analog.driver_ffe_circuit.ShuntBranchDriver` and
:class:`~linkelf.core.signal.analog.driver_ffe_circuit.CurrentModeFfeDriver`.

**From the response**. :meth:`DriverFfeCircuit.from_response` builds the circuit that gives the stated swing with the stated
taps and segments (:class:`DriverFfeResponse`) on its loading (:class:`DriverFfeLoading`: the pad's capacitance and the line it must
match), or refuses with the reason (:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`). The termination fixes the
impedance level, so the output node's pole follows from the loading and the devices: a pole stated beside them is the least the driver
must reach, and a driver that does not is refused.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

from linkelf.core.signal.analog.circuit_contract import CircuitFigures, UnrealizableResponse

__all__ = ["DriverFfeCircuit", "DriverFfeLoading", "DriverFfeResponse", "DriverFfeFigures"]


class DriverFfeLoading(NamedTuple):
    """What a driver's output drives.

    Attributes
    ----------
    c_pad_f : float
        Each output's capacitance that is not the driver's own, F, 0 or more: the pad, the clamp, the wiring.
    r_t_ohm : float, default 50
        R_t, each output's line impedance and far-end termination, ohm, above 0, which the driver matches.

    Examples
    --------
    >>> DriverFfeLoading(100e-15).r_t_ohm
    50.0
    """

    c_pad_f: float
    r_t_ohm: float = 50.0


class DriverFfeResponse(NamedTuple):
    """A driver FFE's system-level response.

    Attributes
    ----------
    swing_v : float
        V_sig, the differential amplitude at a matched receiver with every segment driving one way (+-V_sig, half the peak to peak), V.
    n_taps : int, default 1
    segments : int, optional
        The driver's segments; None: continuous weights.
    pole_hz : float, optional
        Asked of a circuit: the least its output node's pole may be, Hz (None: any). Given by one: its pole.

    Examples
    --------
    >>> DriverFfeResponse(0.2, 2, 15).pole_hz is None
    True
    """

    swing_v: float
    n_taps: int = 1
    segments: int | None = None
    pole_hz: float | None = None


class DriverFfeFigures(CircuitFigures):
    """A driver FFE's figures (:meth:`~linkelf.blocks.analog.DriverFfe.figures`): the circuit's values, its output resistance, pole and
    noise, and its power at the weights applied, each given or derived, and the stated figures it took over beside them
    (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class DriverFfeCircuit(ABC):
    """The interface every driver FFE topology meets (module notes). A topology's own class may hold whatever values it needs; the block
    reads it only through these members.

    Subclasses give :attr:`response`, :attr:`pole_hz` and :attr:`output_ohm`; the rest have defaults: no noise, no power, not derived
    from a response.
    """

    @classmethod
    def from_response(cls, response: DriverFfeResponse, loading: DriverFfeLoading, **device) -> "DriverFfeCircuit":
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
    def response(self) -> DriverFfeResponse:
        """The response the circuit gives, computed from its values, its own pole in ``pole_hz``."""

    @property
    def loading(self) -> DriverFfeLoading | None:
        """The loading it was built on; None when it states none (here)."""
        return None

    def with_response(self, response: DriverFfeResponse, loading: DriverFfeLoading | None = None) -> "DriverFfeCircuit":
        """The circuit of the same topology and devices for another response, on ``loading`` (None: its own).

        Raises
        ------
        UnrealizableResponse
            A circuit that derives none from a response (here).
        """
        raise UnrealizableResponse(f"a {type(self).__name__} is built from its own values; it derives no circuit from a response")

    @property
    @abstractmethod
    def pole_hz(self) -> float | None:
        """Its output node's pole, Hz, every load on the node included; None for none."""

    @property
    @abstractmethod
    def output_ohm(self) -> float:
        """Each output's resistance, ohm."""

    def check_weights(self, weights) -> None:
        """Refuse weights it cannot apply.

        Raises
        ------
        ValueError
            Weights the topology cannot apply, with the reason; none here.
        """

    @property
    def has_noise(self) -> bool:
        """Whether it has noise of its own: none here."""
        return False

    def noise_v2_per_hz(self, weights=(1.0,)) -> float:
        """Its own noise at the matched receiver below its pole, one-sided, V^2/Hz differential, with ``weights`` applied: 0 here."""
        return 0.0

    def power_w(self, weights=(1.0,), *, levels=(-1.0, 1.0), f_b_hz: float) -> dict:
        """Its power by part, W, with ``weights`` applied to equiprobable, independent symbols of ``levels`` (the outer ones +-1).

        Raises
        ------
        NotImplementedError
            A topology that models no power (here).
        """
        raise NotImplementedError(f"a {type(self).__name__} models no power")

    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``: none here."""
        return ()

    def given(self) -> tuple:
        """The names of :meth:`values` that were given, as against derived from the response and the loading: all here."""
        return tuple(name for name, _, _ in self.values())
