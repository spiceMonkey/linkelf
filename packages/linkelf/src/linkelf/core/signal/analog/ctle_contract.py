"""The CTLE's topology contract: what a :class:`~linkelf.blocks.analog.Ctle` asks of any circuit it
holds, and the loading and figures that go with it.

A topology is a class that meets :class:`CtleCircuit`. The block holds an object of it in ``Ctle.circuit`` and calls it: the
setting it is at (:meth:`CtleCircuit.at`), its analog sections in signal order (:meth:`CtleCircuit.sections`), its own noise
(:meth:`CtleCircuit.noise`, read with the block's ``circuit_noise`` on), its large-signal path (:meth:`CtleCircuit.large_signal`,
read with ``circuit_compression`` on; None when the topology models none) and its figures. The block never asks which class it
holds, so a topology the package does not ship (a test's toy one, a user's) runs with no edit to the block. The package's are
:class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle`, :class:`~linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle`
and :class:`~linkelf.core.signal.analog.ctle_circuit.CtleCascade` (any topologies in cascade).

**From the response**. :meth:`CtleCircuit.from_response` builds the circuit whose transfer is a CTLE family's setting
(``response``, a :class:`~linkelf.blocks.analog.CtleStage` or any object with its four fields) on its loading (:class:`CtleLoading`),
with the device values the topology needs (``**device``), or refuses with the reason
(:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`). A circuit's transfer is unchanged by impedance scaling
and its noise is not, so the loading is required.

**Loads.** A topology's :attr:`CtleCircuit.input_load_f` is the capacitance it presents at its input, which loads what drives it; its
:meth:`CtleCircuit.with_output_load` is the same circuit with a capacitance more at its output node (the next stage's input, in a
cascade). Each capacitance is counted in one place.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.devices import CtleNoise, ctle_noise_from_sources
from linkelf.core.signal.analog.circuit_contract import CircuitFigures, SampleGrid, UnrealizableResponse

__all__ = ["CtleCircuit", "CtleLoading", "CtleFigures"]


class CtleLoading(NamedTuple):
    """A CTLE's loading condition: the capacitance at the node it drives.

    Attributes
    ----------
    c_l_f : float
        C_L, each output node's capacitance to ground, F, above 0: what the CTLE drives (the next block's input), its own drains and
        wiring, once. With a transit frequency given to a topology that takes one, the devices' own drain capacitance is added to it
        by the topology (:meth:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.from_response`).

    Examples
    --------
    >>> CtleLoading(15.9e-15).c_l_f
    1.59e-14
    """

    c_l_f: float


class CtleFigures(CircuitFigures):
    """A CTLE's figures (:meth:`~linkelf.blocks.analog.Ctle.figures`): per setting, the input-referred noise density (its average over
    the link's band, 0 to f_b / 2) and RMS, the output noise RMS, the input 1 dB point at each tone frequency asked for, the output
    swing, the power at a stated supply and the peaking; each given or derived, and the stated figures the circuit took over beside
    them (:class:`~linkelf.core.signal.analog.circuit_contract.CircuitFigures`)."""


class CtleCircuit(ABC):
    """The interface every CTLE topology meets (module notes). A topology's own class may hold whatever values it needs; the block
    reads it only through these members.

    Subclasses give :attr:`n_settings`, :meth:`at`, :meth:`with_output_load`, :meth:`sections`, :meth:`transfer` and :attr:`dc_gain`;
    the rest have defaults: no input load, no noise, no large-signal law, not derived from a response.
    """

    # ------------------------------------------------------------------ built from the response

    @classmethod
    def from_response(cls, response, loading: CtleLoading, **device) -> "CtleCircuit":
        """The circuit of this topology whose transfer is ``response`` (each field a value or a table per setting) on ``loading``,
        with the device values ``device``.

        Raises
        ------
        UnrealizableResponse
            No circuit of this topology gives the response on that loading, with the reason; here, a topology that is built from its
            values only.
        """
        raise UnrealizableResponse(f"a {cls.__name__} is built from its own values; it derives no circuit from a response")

    # ------------------------------------------------------------------ settings

    @property
    @abstractmethod
    def n_settings(self) -> int:
        """The settings its values' tables hold; 1 with none."""

    @abstractmethod
    def at(self, index: int) -> "CtleCircuit":
        """Setting ``index``: a circuit of one setting.

        Raises
        ------
        ValueError
            An index outside 0 .. ``n_settings`` - 1.
        """

    # ------------------------------------------------------------------ loads

    @property
    def input_load_f(self) -> float:
        """The capacitance it presents at its input, F, which loads what drives it: 0 here."""
        return 0.0

    @abstractmethod
    def with_output_load(self, c_f: float) -> "CtleCircuit":
        """The same circuit with ``c_f`` more at its output node (one setting); itself when ``c_f`` is 0."""

    # ------------------------------------------------------------------ transfer (one setting)

    @abstractmethod
    def sections(self) -> tuple:
        """Its analog transfer as zeros-poles-gain sections in signal order (:class:`~linkelf.core.operators.filters.Zpk`), every load
        included: their product is :meth:`transfer`."""

    @abstractmethod
    def transfer(self, f_hz) -> np.ndarray:
        """H(j 2 pi f), the differential voltage gain, exact for the circuit."""

    @property
    @abstractmethod
    def dc_gain(self) -> float:
        """H(0), V/V."""

    @property
    def peaking_db(self) -> float:
        """The largest abs(H) over abs(H(0)) over every frequency, dB, 0 when it never rises: from :meth:`transfer` on a dense grid
        around its sections' corners."""
        zs = self.sections()
        corners = np.abs(np.concatenate([np.r_[z.zeros_rad_s, z.poles_rad_s] for z in zs])) / (2 * np.pi)
        corners = corners[(corners > 0) & np.isfinite(corners)]
        if corners.size == 0:
            return 0.0
        f = np.r_[0.0, np.geomspace(corners.min() / 100.0, corners.max() * 100.0, 8001)]
        m = np.abs(self.transfer(f))
        return float(max(20 * math.log10(float(np.max(m)) / float(m[0])), 0.0))

    # ------------------------------------------------------------------ its noise

    @property
    def has_noise(self) -> bool:
        """Whether it has noise of its own: none here."""
        return False

    def noise_sources(self, f_hz) -> dict:
        """Each of its noise sources at its output, one-sided, V^2/Hz, by name: none here."""
        return {}

    def noise(self, f_hz) -> CtleNoise:
        """Its noise on ``f_hz`` (one setting): each source at the output, their sum, and both referred to the input through
        :meth:`transfer` (:class:`~linkelf.core.noise.devices.CtleNoise`)."""
        f = np.asarray(f_hz, dtype=float)
        return ctle_noise_from_sources(f, self.transfer(f), self.noise_sources(f))

    # ------------------------------------------------------------------ its large-signal law

    def large_signal(self, grid: SampleGrid):
        """Its large-signal path on ``grid``
        (:class:`~linkelf.core.signal.analog.circuit_contract.LargeSignalPath`), one setting; None when the topology models no
        large-signal law (here)."""
        return None

    # ------------------------------------------------------------------ its figures

    @property
    def output_swing_v(self) -> float | None:
        """Its differential output's limit at DC, V (one setting); None when it models none (here)."""
        return None

    def power_w(self, supply_v: float) -> float:
        """Its power from a supply of ``supply_v``, W (one setting).

        Raises
        ------
        ValueError
            A topology that models no power (here).
        """
        raise ValueError(f"a {type(self).__name__} models no power")

    def values(self) -> tuple:
        """Its circuit values at one setting, ``((name, value, unit), ...)``, for :meth:`~linkelf.blocks.analog.Ctle.figures`; none
        here."""
        return ()

    def given(self) -> tuple:
        """The names of :meth:`values` that were given to it, as against derived from the response and the loading
        (:meth:`~linkelf.blocks.analog.Ctle.figures` marks each); none derived here, so every name is given."""
        return tuple(name for name, _, _ in self.values())
