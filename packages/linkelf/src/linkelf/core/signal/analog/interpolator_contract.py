"""The phase interpolator's topology contract: what a
:class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator` asks of any circuit its table is computed from, and the response and
loading that go with it.

An interpolator blends clock phases a fixed spacing apart by weights its code sets, and its output crosses in between. A topology is a class
that meets :class:`InterpolatorCircuit`: it gives the phase of every code over a turn (:meth:`InterpolatorCircuit.phases_turn`), from which
the table, its integral and differential nonlinearity and its tones follow
(:meth:`PhaseInterpolator.from_circuit <linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator.from_circuit>`), its output's size and
slope at the crossing, the jitter its own noise leaves there, and its power. The package's topologies are
:class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator` and
:class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`.

**From the response**. :meth:`InterpolatorCircuit.from_response` builds the circuit whose output node has the time constant asked
at the clock's rate (:class:`InterpolatorResponse`) on its loading (:class:`InterpolatorLoading`, what the output drives), or refuses with the
reason (:class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`). The time constant is a system choice: slow enough
to blend the two edges, fast enough to settle in half a period; the loading then fixes the impedance level, and with it the noise and
the power.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse

__all__ = ["InterpolatorCircuit", "InterpolatorLoading", "InterpolatorResponse", "InterpolatorPerformance"]


class InterpolatorLoading(NamedTuple):
    """An interpolator's loading condition.

    Attributes
    ----------
    c_l_f : float
        C_L, each output's capacitance that is not the interpolator's own (the clock buffer after it, the wiring), F, above 0.

    Examples
    --------
    >>> InterpolatorLoading(10e-15).c_l_f
    1e-14
    """

    c_l_f: float


class InterpolatorResponse(NamedTuple):
    """An interpolator's system-level response.

    Attributes
    ----------
    codes_per_turn : int
        N, the codes of one period of its clock.
    f_clk_hz : float
        Its clocks' frequency, Hz: the baud rate over the UI of a turn, a quarter of it for a quarter-rate clock.
    tau_s : float
        The output node's time constant, s.
    swing_v : float, optional
        For a current-summing one: the output's differential amplitude, V, its fundamental's with one clock at its full weight. A CMOS one
        swings toward its supply's rails, and its response says the supply whether or not its node settles there (``amplitude_v`` is what it
        reaches).

    Examples
    --------
    >>> InterpolatorResponse(128, 13.28125e9, 10e-12).swing_v is None
    True
    """

    codes_per_turn: int
    f_clk_hz: float
    tau_s: float
    swing_v: float | None = None


class InterpolatorPerformance(NamedTuple):
    """What an interpolator's circuit does over a turn (:meth:`InterpolatorCircuit.performance`).

    Attributes
    ----------
    inl_peak_lsb, dnl_peak_lsb : float
        The largest integral and differential nonlinearity, in steps of 1 / N of a turn, the table held about its mean.
    monotonic : bool
        Whether every step is forward (every DNL above -1).
    amplitude_min_v, amplitude_max_v : float
        The output's smallest and largest amplitude over the codes, V (half its peak to peak).
    jitter_rms_s : float
        The largest RMS jitter its own noise leaves at the crossing over the codes, s.
    power_w : float
        Its mean power over the codes, W.
    """

    inl_peak_lsb: float
    dnl_peak_lsb: float
    monotonic: bool
    amplitude_min_v: float
    amplitude_max_v: float
    jitter_rms_s: float
    power_w: float


class InterpolatorCircuit(ABC):
    """The interface every interpolator topology meets (module notes). Subclasses give :attr:`response`, :meth:`phases_turn`,
    :meth:`amplitude_v`, :meth:`slope_v_per_s`, :meth:`noise_rms_v` and :meth:`power_w`."""

    @classmethod
    def from_response(cls, response: InterpolatorResponse, loading: InterpolatorLoading, **device) -> "InterpolatorCircuit":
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
    def response(self) -> InterpolatorResponse:
        """The response the circuit gives, computed from its values and every load on its node."""

    @property
    def codes_per_turn(self) -> int:
        """N, the codes of one turn."""
        return int(self.response.codes_per_turn)

    @abstractmethod
    def phases_turn(self, seed=None) -> np.ndarray:
        """The phase of the output's rising crossing at each code, 0 to N - 1, in turns of the clock, unwrapped, code 0's its reference.
        ``seed``: draw the weights' elements' mismatch from it; None: matched."""

    @abstractmethod
    def amplitude_v(self) -> np.ndarray:
        """The output's amplitude at each code, V."""

    @abstractmethod
    def slope_v_per_s(self) -> np.ndarray:
        """The output's slope at its rising crossing at each code, V/s."""

    @abstractmethod
    def noise_rms_v(self) -> np.ndarray:
        """Its own noise at the output at each code, V RMS."""

    @abstractmethod
    def power_w(self) -> np.ndarray:
        """Its power at each code, W."""

    def jitter_rms_s(self) -> np.ndarray:
        """The RMS jitter its own noise leaves at the crossing at each code, s: the noise over the slope there, a small-noise figure (it means
        nothing where the output rests at its middle)."""
        return self.noise_rms_v() / self.slope_v_per_s()

    def performance(self, seed=None) -> InterpolatorPerformance:
        """Its nonlinearity, amplitude, jitter and power over a turn; ``seed`` as :meth:`phases_turn`'s."""
        n = self.codes_per_turn
        e = self.phases_turn(seed) * n - np.arange(n)
        e = e - e.mean()
        dnl = np.roll(e, -1) - e
        a = self.amplitude_v()
        return InterpolatorPerformance(float(np.max(np.abs(e))), float(np.max(np.abs(dnl))), bool(np.all(dnl > -1.0)), float(a.min()),
                                       float(a.max()), float(np.max(self.jitter_rms_s())), float(np.mean(self.power_w())))

    def values(self) -> tuple:
        """Its circuit values, ``((name, value, unit), ...)``: none here."""
        return ()
