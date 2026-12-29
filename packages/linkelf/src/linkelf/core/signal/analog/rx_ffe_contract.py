"""The topology contract of an analog receive FFE's circuit: what the block asks of any circuit of a tapped delay
line and the summer that weights its taps.

**The response** (:class:`RxFfeResponse`): each cell's delay, its gain and the least bandwidth it may have; each tap's largest weight; the
summer's time constant. **The loading** (:class:`RxFfeLoading`): what each side of the summer drives.

The block reads a circuit as :class:`RxFfeCircuit`: each tap's signal at the summer's gates per volt at the line's input
(:meth:`RxFfeCircuit.line_response`), the summer's pole, the noise of the line and of the summer with the weights applied, the law a tap's pair
and a line's stage put on the signal, its power and what it asks of the stage before it. Another topology is another class: no block
changes for it.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import CircuitFigures, UnrealizableResponse

__all__ = ["RxFfeCircuit", "RxFfeFigures", "RxFfeLoading", "RxFfeResponse"]


class RxFfeLoading(NamedTuple):
    """What a receive FFE's summer drives.

    Attributes
    ----------
    c_l_f : float
        Each side's capacitance that is not the summer's own, F: the sampler's or a DFE summer's gate, and wiring.
    """

    c_l_f: float


class RxFfeResponse(NamedTuple):
    """What a receive FFE's circuit is sized to.

    Attributes
    ----------
    cell_delay_s : tuple of float
        Each cell's delay toward DC, s; one less than the taps.
    tap_full_scale : tuple of float
        The largest magnitude of each tap's weight, V/V, which sizes its pair; 0 for a tap that is never used.
    summer_tau_s : float
        The summer's time constant, s.
    cell_gain : tuple of float, optional
        Each cell's gain toward DC; None: 1 each.
    cell_bandwidth_hz : float, optional
        The least -3 dB bandwidth a cell may have, Hz; None: none asked.
    """

    cell_delay_s: tuple
    tap_full_scale: tuple
    summer_tau_s: float
    cell_gain: tuple | None = None
    cell_bandwidth_hz: float | None = None


class RxFfeFigures(CircuitFigures):
    """A receive FFE's figures (:meth:`~linkelf.blocks.receiver.AnalogFfe.figures`): the circuit's values, its cells' bandwidth and gain, its
    noise and its power at the weights applied, each given or derived, and the stated figures it took over beside them
    (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class RxFfeCircuit(ABC):
    """The interface every receive FFE topology meets (module notes). The block reads a circuit only through these members."""

    @classmethod
    def from_response(cls, response: RxFfeResponse, loading: RxFfeLoading, **device) -> "RxFfeCircuit":
        """The circuit of this topology that gives ``response`` on ``loading``, with the device values ``device``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives it, with the reason; here, a topology that is built from its values only.
        """
        raise UnrealizableResponse(f"a {cls.__name__} is built from its own values; it derives no circuit from a response")

    @property
    @abstractmethod
    def response(self) -> RxFfeResponse:
        """The response the circuit gives, its own cells' bandwidth in ``cell_bandwidth_hz``."""

    @property
    @abstractmethod
    def loading(self) -> RxFfeLoading:
        """The loading it was built on."""

    def with_response(self, response: RxFfeResponse, loading: RxFfeLoading | None = None) -> "RxFfeCircuit":
        """The circuit of the same topology and devices for another response, on ``loading`` (None: its own).

        Raises
        ------
        UnrealizableResponse
            A circuit that derives none from a response (here).
        """
        raise UnrealizableResponse(f"a {type(self).__name__} is built from its own values; it derives no circuit from a response")

    @property
    def n_taps(self) -> int:
        """The taps."""
        return len(self.response.tap_full_scale)

    @abstractmethod
    def line_response(self, f_hz) -> np.ndarray:
        """Each tap's signal at the summer's gates over the line's input, complex, shape (taps, frequencies)."""

    @abstractmethod
    def line_firs(self, samples_per_ui: int, ui_s: float) -> list:
        """:meth:`line_response` on a run's grid: each tap's FIR, the summer's pole not in it.

        Raises
        ------
        ValueError
            A grid too coarse for the line.
        """

    @property
    def has_noise(self) -> bool:
        """Whether it has noise of its own: none here."""
        return False

    def noise_v2_per_hz(self, f_hz, taps) -> dict:
        """Its own noise at the summer's output ahead of its pole, one-sided, V^2/Hz differential, by part (``"line"``, ``"summer"``), each an
        array on ``f_hz``, with ``taps`` applied: none here."""
        return {}

    def tap_laws(self, taps):
        """Each tap's pair's law, volts at the summer's settled output for volts at its gate, sign included, with ``taps`` applied; None for a
        linear circuit (here)."""
        return None

    def stage_laws(self):
        """The line's stages in order as ``(law, time constant s, taps_after)`` each, ``taps_after`` the tap its output feeds or None; None for a
        linear line (here)."""
        return None

    def power_w(self, taps) -> dict:
        """Its power by part, W, with ``taps`` applied.

        Raises
        ------
        NotImplementedError
            A topology that models none (here).
        """
        raise NotImplementedError(f"a {type(self).__name__} models no power")

    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``: none here."""
        return ()

    def given(self) -> tuple:
        """The names of :meth:`values` that were given, as against derived: all here."""
        return tuple(n for n, _, _ in self.values())
