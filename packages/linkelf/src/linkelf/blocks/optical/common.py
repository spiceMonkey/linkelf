"""What the optical blocks share: the optical noise declaration (:class:`OpticalNoise`) and the private helpers.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy import signal

from linkelf.blocks.analog import _single_pole
from linkelf.blocks.base import ProcessResult
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.optical.electrodes import _check_eo_s21, _Electrode, _table_filter
from linkelf.blocks.stages import Filter
from linkelf.core.operators.convolution import overlap_save_chunk, overlap_save_init
from linkelf.core.signal.optical.field import total_power_w
from linkelf.core.types import Chunk, TimeBase

__all__ = ["OpticalNoise"]


_FIELD_UNIT = "sqrt(W)"


@dataclass(frozen=True)
class OpticalNoise:
    """A noise an optical block declares and realizes in its own code.

    Parameters
    ----------
    source_id : str
        Unique id, ``"<block>.<what>"``.
    quantity : {"intensity", "phase", "current"}
        What it disturbs: the optical power (relative intensity noise), the field's phase (a laser's linewidth), or the
        photocurrent (shot noise).
    level : float, pair, callable or profile
        RIN: one-sided density in dB/Hz, flat, or a pair ``(f_hz, dB/Hz)``, a callable or a
        :class:`~linkelf.core.noise.optical.laser.RinProfile`; phase: the Lorentzian linewidth in Hz, or a
        :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` (unit ``"dBc/Hz"``); shot noise: 2 q, the one-sided density
        per ampere of the instantaneous current.
    unit : str
        Of ``level``.
    signal_dependent : bool, default True
        Its size follows the signal: RIN the power, shot noise the current; the phase noise is the laser's alone.
    note : str
    """

    source_id: str
    quantity: Literal["intensity", "phase", "current"]
    level: object
    unit: str
    signal_dependent: bool = True
    note: str = ""


def _field_chunk(name: str, chunk: Chunk) -> Chunk:
    if chunk.kind != "field":
        raise ValueError(f"{name} takes a field chunk, not {chunk.kind}")
    return chunk


def _check_grid(name: str, mine: TimeBase, timebase: TimeBase) -> None:
    if timebase != mine:
        raise ValueError(f"{name}: built for {mine}, run uses {timebase}")


def _pole(bandwidth_hz, timebase: TimeBase, name: str) -> RationalFilter | None:
    """A single pole at ``bandwidth_hz`` on the sample grid, gain 1, or None."""
    return None if bandwidth_hz is None else RationalFilter(name, _single_pole(1.0, bandwidth_hz, timebase), timebase)


def _filtered(rf: RationalFilter | None, x: np.ndarray, zi):
    """``x`` through the sections of ``rf`` along its last axis, any shape and type, with the state carried."""
    if rf is None:
        return x, None
    if zi is None:
        zi = np.zeros((rf.sos.shape[0], *x.shape[:-1], 2), dtype=np.result_type(x, float))
    return signal.sosfilt(rf.sos, x, axis=-1, zi=zi)


_ELECTRICAL = ("bandwidth_hz", "input_port", "eo_s21")


def _electrical_filter(owner: str, timebase: TimeBase, name: str, *, bandwidth_hz=None, input_port=None, eo_s21=None):
    """A modulator's electrical filter before its curve, from one of three forms: ``bandwidth_hz``, a pole (the
    voltage form); ``input_port``, the electrode a driver's network ends in, whose own response it runs; ``eo_s21``, a measured
    response of driver and modulator together. None: no filter. More than one is refused."""
    given = [n for n, v in zip(_ELECTRICAL, (bandwidth_hz, input_port, eo_s21)) if v is not None]
    if len(given) > 1:
        raise ValueError(f"{owner}: give one electrical response, not {' and '.join(given)}: bandwidth_hz (a pole), input_port (the "
                         "electrode a driver's network ends in, which holds its own response) or eo_s21 (a measured end-to-end response)")
    if bandwidth_hz is not None:
        return _pole(bandwidth_hz, timebase, name)
    if input_port is not None:
        if not isinstance(input_port, _Electrode):
            raise ValueError(f"{owner}: an input_port is a LumpedElectrode or a TravellingWaveElectrode, not {type(input_port).__name__}")
        return input_port.electrical_filter(timebase, name)
    if eo_s21 is not None:
        _check_eo_s21(owner, eo_s21)
        return _table_filter(eo_s21.f_hz, np.asarray(eo_s21.values, dtype=complex), timebase, name)
    return None


def _electrical_stage(name: str, filt, form=None) -> Filter:
    """The modulator's electrical filter as its stage: a pole's poles and zeros, or an FIR's response (``form``: its table, if any)."""
    if filt is None:
        return Filter(name)
    if isinstance(filt, RationalFilter):
        return Filter(name, form=filt.zpk, h=filt._h)
    return Filter(name, form=form, h=filt._h)


def _electrical_run(filt, x: np.ndarray, state):
    """The drive through the electrical filter, a pole or an FIR, with its state carried."""
    if filt is None or isinstance(filt, RationalFilter):
        return _filtered(filt, x, state)
    return overlap_save_chunk(x, filt._plan, overlap_save_init(filt._plan) if state is None else state)


class _PowerReport(Mapping):
    """A step's observables: ``"power_w"``, the optical power summed over the components, worked out only when asked for, so a
    run that does not probe it pays nothing."""

    __slots__ = ("_field", "_power")

    def __init__(self, field_values):
        self._field, self._power = field_values, None

    def __getitem__(self, key):
        if key != "power_w":
            raise KeyError(key)
        if self._power is None:
            self._power = total_power_w(self._field)
        return self._power

    def __iter__(self):
        return iter(("power_w",))

    def __len__(self) -> int:
        return 1


class _OpticalPower:
    """What every optical block observes: ``"power_w"``, the power at its optical port (the output; the photodetector's input),
    per sample, summed over the polarization components. A bypassed block reports its input's."""

    observables = frozenset({"power_w"})
    curve_slot = False                       # an optical device's curve is its physics; a passive part's is linear on the field

    def _through(self, chunk: Chunk, state) -> ProcessResult:
        r = super()._through(chunk, state)
        r.observables = _PowerReport(chunk.values)
        return r


_PHASES = ("carrier", "random")


def _phase_setting(name: str, value):
    """A phase given as a number, or one of the named ways: "carrier", "random"."""
    if isinstance(value, str):
        if value not in _PHASES:
            raise ValueError(f"{name}: a phase is a number in rad or one of {_PHASES}, not {value!r}")
        return value
    return float(value)


def _apply_2x2(m: np.ndarray, x: np.ndarray) -> np.ndarray:
    """``m @ x`` for a 2x2 matrix and two components, written out so that every sample's sum is the same whatever the chunks."""
    return np.stack([m[0, 0] * x[0] + m[0, 1] * x[1], m[1, 0] * x[0] + m[1, 1] * x[1]])
