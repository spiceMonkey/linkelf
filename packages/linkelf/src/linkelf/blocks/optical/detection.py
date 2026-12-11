"""Detection: the PIN photodetector, field in and current out.
"""

from __future__ import annotations

import dataclasses

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.stages import Filter, Source, TransferCurve
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, field_power_w
from linkelf.core.noise.optical.shot import shot_noise_density_a2_per_hz
from linkelf.core.noise.streams import noise_read, white_noise_new
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (OpticalNoise, _OpticalPower, _PowerReport, _check_grid, _field_chunk,
                                           _filtered, _pole)

__all__ = ["Photodetector"]


@dataclass
class Photodetector(_OpticalPower, Block):
    """A PIN photodiode: field in, current out. The square law, the diode's bandwidth, its dark current and shot noise.

    i(t) = h_pd * (R sum_p |E_p(t)|^2) + I_d + i_shot(t): the square law sums the power of every polarization component
    (:func:`~linkelf.core.signal.optical.photodetector.photocurrent_a`), a single pole at ``bandwidth_hz`` filters the photocurrent, the
    dark current adds, and shot noise is drawn per sample from the instantaneous noiseless current i: Gaussian with
    variance 2 q i B, B = fs / 2 the band of the samples (:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`),
    so it is larger on the higher levels. What follows, the :class:`~linkelf.blocks.analog.Tia`, shapes it as it shapes the
    signal. The output is a ``"waveform"`` chunk in A.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    responsivity_a_per_w : float, default 1
        R in A/W; :func:`~linkelf.core.signal.optical.photodetector.quantum_responsivity_a_per_w` gives it from a quantum efficiency.
    bandwidth_hz : float, optional
        The diode's pole (RC and transit time as one); None: none.
    dark_current_a : float, default 0
        I_d, which carries shot noise as the photocurrent does.
    shot_noise : bool, default True
        Whether the shot noise it declares is realized.

    Notes
    -----
    A current below 0, which a filter's ringing could give, carries no shot noise. The Gaussian form holds while a sample
    holds many electrons, i / (q fs) >> 1 (:mod:`linkelf.core.noise.optical.shot`). Not modelled: an APD's gain and excess
    noise, the diode's capacitance as a load on the TIA, saturation.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> pd = Photodetector("pd", tb, responsivity_a_per_w=0.8, dark_current_a=1e-8, shot_noise=False)
    >>> x = Chunk(np.full((2, 3), np.sqrt(0.5e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> out = pd.process(x, pd.init_state(tb, np.random.default_rng(1))).out
    >>> out.kind, out.unit, np.round(out.values * 1e3, 9).tolist()
    ('waveform', 'A', [0.80001, 0.80001, 0.80001])
    """

    name: str
    timebase: TimeBase
    responsivity_a_per_w: float = 1.0
    bandwidth_hz: float | None = None
    dark_current_a: float = 0.0
    shot_noise: bool = True
    views = frozenset({"process"})
    KNOBS = (Knob("responsivity_a_per_w", "value", "A/W"), Knob("bandwidth_hz", "value", "Hz"), Knob("dark_current_a", "value", "A"),
             Knob("shot_noise", "flag"))
    input_kinds = frozenset({"field"})
    input_domain = "field"
    output_domain = "A"
    pole: RationalFilter | None = field(init=False, repr=False)

    def __post_init__(self):
        if self.responsivity_a_per_w < 0 or self.dark_current_a < 0:
            raise ValueError(f"{self.name}: responsivity_a_per_w and dark_current_a cannot be negative")
        self.pole = _pole(self.bandwidth_hz, self.timebase, f"{self.name}.bandwidth")

    def square_law(self, field_values) -> np.ndarray:
        """The curve: R times the power summed over the components, A."""
        e = np.asarray(field_values)
        p = field_power_w(e)
        return self.responsivity_a_per_w * (p if e.ndim < 2 else p.sum(axis=0))

    def noise_declarations(self) -> tuple:
        """Its shot noise, :class:`OpticalNoise`, when it realizes it."""
        if not self.shot_noise:
            return ()
        return (OpticalNoise(f"{self.name}.shot", "current", 2.0 * ELEMENTARY_CHARGE_C, "A^2/Hz per A",
                             note="one-sided density 2 q i of the instantaneous current, drawn per sample"),)

    def no_through(self) -> str:
        return "it turns a field into a current"

    def quiet(self) -> "Photodetector":
        """The same photodetector with no shot noise; the dark current stays."""
        return dataclasses.replace(self, shot_noise=False)

    def stages(self) -> tuple:
        return (TransferCurve("square law", self.forward, curve=self.square_law, takes="field, sqrt(W)", gives="current, A"),
                Filter("bandwidth", form=None if self.pole is None else self.pole.zpk, h=None if self.pole is None else self.pole._h),
                Source("shot noise", declares=self.noise_declarations()))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"pole": None, "shot": white_noise_new(1.0, rng) if self.shot_noise else None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        state = dict(state)
        i, state["pole"] = _filtered(self.pole, self.square_law(x), state["pole"])
        i = i + self.dark_current_a
        if state["shot"] is not None:
            got = noise_read(state["shot"], chunk.n)
            state["shot"] = got.stream
            fs = 1 / self.timebase.dt_s
            i = i + np.sqrt(shot_noise_density_a2_per_hz(np.maximum(i, 0.0)) * fs / 2.0) * got.samples
        return ProcessResult(out=Chunk(i, chunk.start, self.timebase, "waveform", "A"), state=state, consumed=chunk.n,
                             observables=_PowerReport(x))
