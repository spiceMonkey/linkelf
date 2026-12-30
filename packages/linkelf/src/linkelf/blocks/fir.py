"""A minimal linear block that implements both views: an FIR filter on the sample grid.

It exists to exercise the block contract: its linear
view and its process view must agree, and its process view must give the same output however the
run is cut into chunks.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.signal import lfilter

from linkelf.core.types import Chunk, SettingUpdate, NoiseSource, TimeBase
from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter

__all__ = ["FIRBlock"]


@dataclass
class FIRBlock(Block):
    """y[n] = sum_k taps[k] * x[n - k], taps on the engine's sample grid (spacing dt_s)."""

    name: str
    taps: np.ndarray
    timebase: TimeBase
    noise: tuple[NoiseSource, ...] = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("taps", "taps"),)

    def __post_init__(self):
        self._refuse_noise()
        self.taps = np.asarray(self.taps, dtype=float)

    # linear view
    def stages(self) -> tuple:
        return Filter("taps", self.forward, h=self._h), self.curve_stage()

    def _linear(self, f_hz: np.ndarray) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        k = np.arange(self.taps.shape[-1])
        h = np.exp(-2j * np.pi * f_hz[:, None] * k[None, :] * self.timebase.dt_s) @ self.taps
        return LinearView(f_hz=f_hz, h=h, noise=self.noise)

    # process view
    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        if timebase != self.timebase:
            raise ValueError(f"{self.name}: built for {self.timebase}, run uses {timebase}")
        return np.zeros(max(len(self.taps) - 1, 0))

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk")
        y, zf = lfilter(self.taps, [1.0], chunk.values, zi=state)
        out = Chunk(values=y, start=chunk.start, timebase=chunk.timebase, kind="waveform", unit=chunk.unit)
        return ProcessResult(out=out, state=zf, consumed=chunk.n)
