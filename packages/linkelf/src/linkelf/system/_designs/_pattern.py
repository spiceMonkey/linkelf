"""An optical NRZ lane's bit error ratio read bit by bit from one repeating pattern: private, for a design whose target no count reaches
and whose noise grows with its light.

:func:`~linkelf.system._designs._counted.extrapolated` counts errors at less light and runs a straight line of Q against the received power to the target. The
line leaves out what grows with the light, and each of its points costs minutes. This reading takes the same link, the same blocks and the same engine, and

1. runs a PRBS15 once with every block quiet: each of its 32,767 bits' value at the slicer, its neighbours' interference in it, none of it assumed Gaussian;
2. runs it again with one group of noise sources on at a time, and takes from the difference each bit's own variance, pooled over the bits with the same
   neighbours (three before, one after): the laser's noise is larger at its bright level, an edge's jitter only counts where there is an edge. What is bounded, a
   dual-Dirac jitter, is run so too but kept as it is: the errors it makes, in eight equal shares of their distribution, bit class by bit class;
3. gives the bit error ratio at any loss after the laser in closed form,

.. math:: \\mathrm{BER}(a) = \\Big\\langle \\Phi\\Big(-\\frac{a\\, (d_k + e_{k,j})}{\\sqrt{\\sigma_0^2 + a\\, \\sigma_{1,k}^2 + a^2 \\sigma_{2,k}^2}}\\Big) \\Big\\rangle_{k,j} ,

:math:`a` the share of the light left, :math:`d_k` bit k's distance from the threshold, :math:`e_{k,j}` the bounded errors, :math:`\\sigma_0` the receiver's own noise, :math:`\\sigma_1` the
photocurrent's shot noise and :math:`\\sigma_2` what scales with the light: the laser's, the driver's, the jitters' and the baseline's.

What it assumes: each bit's noise is Gaussian but for the bounded jitter's; the noises add; and the receiver is linear, so that less light changes nothing but the size. A run of the whole link counts errors where they can be counted and checks it.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import log_ndtr

from linkelf.blocks.base import Probe
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import Stimulus

__all__: list[str] = []

PERIOD = 2 ** 15 - 1
#: UIs run before the pattern's period that is read, and after it
WARM_UI, TAIL_UI = 400, 8
#: the bits before and after a bit whose values its noise is pooled by
BEFORE, AFTER = 3, 1
#: the equal shares a bounded error's distribution is read in
SHARES = 8
_LN10 = math.log(10.0)


@dataclass(frozen=True)
class PatternReading:
    """One lane's bits at its slicer at the loss it was run at, and their noise (module notes).

    ``bits`` the symbols, ``x_v`` each one's value with no noise, ``fixed_v2`` the variance that does not follow the light, ``shot_v2`` the variance that
    follows it, by bit, ``light_v2`` the variances that follow its square, by bit and by source; ``threshold_v``, ``phase_samples`` where it is read;
    ``settled_v`` the two levels it settles to; ``folded_v`` ``(bits, samples per UI)`` the noiseless waveform about each bit's instant; ``bounded_v`` ``(bits,
    shares)`` what bounded jitter adds to each bit's value; ``offset_v`` how far the slicer's threshold may stand off, V, which no change of the light moves: the worse side is read.
    """

    bits: np.ndarray
    x_v: np.ndarray
    fixed_v2: float
    shot_v2: np.ndarray
    light_v2: Mapping[str, np.ndarray]
    threshold_v: float
    phase_samples: float
    settled_v: tuple
    folded_v: np.ndarray = field(repr=False, default=None)
    bounded_v: np.ndarray | None = field(repr=False, default=None)
    offset_v: float = 0.0

    def _log_ratio(self, loss_db: float, threshold: float | None = None) -> float:
        if not self.offset_v:
            return self._ratio(loss_db, threshold, 0.0)
        return max(self._ratio(loss_db, threshold, self.offset_v), self._ratio(loss_db, threshold, -self.offset_v))

    def _ratio(self, loss_db: float, threshold: float | None, offset_v: float) -> float:
        t = self.threshold_v if threshold is None else threshold
        a = 10 ** (-float(loss_db) / 10)
        d = np.where(self.bits == 1, self.x_v - t, t - self.x_v)
        s = np.sqrt(self.fixed_v2 + a * self.shot_v2 + a * a * sum(self.light_v2.values()))
        side = np.where(self.bits == 1, 1.0, -1.0) * float(offset_v)
        if self.bounded_v is not None:
            d, s, side = d[:, None] + np.where(self.bits == 1, 1.0, -1.0)[:, None] * self.bounded_v, s[:, None], side[:, None]
        ln = log_ndtr(-(a * d - side) / s)
        top = float(ln.max())
        return (top + math.log(float(np.mean(np.exp(ln - top))))) / _LN10

    def log10_ber(self, loss_db: float = 0.0) -> float:
        """log10 of the bit error ratio with ``loss_db`` more loss after the laser."""
        return self._log_ratio(loss_db)

    def loss_at(self, target: float) -> float:
        """The loss at which the bit error ratio is ``target``, dB, from more light than it was run at to less; nan where no light reaches it, which is an
        eye that noise growing with the light, or interference, closes."""
        t = math.log10(target)
        grid = np.arange(-10.0, 40.01, 2.0)
        y = np.array([self._log_ratio(x) for x in grid])
        ok = np.flatnonzero(y <= t)
        if not ok.size or ok[-1] == grid.size - 1:
            return math.nan
        k = int(ok[-1])
        return float(brentq(lambda x: self._log_ratio(x) - t, grid[k], grid[k + 1], xtol=1e-6))

    @property
    def opening(self) -> float:
        """The worst bits' eye, over the swing it settles to: the lowest one less the highest zero, no noise. Below 0, closed."""
        lo, hi = self.settled_v
        return float((self.x_v[self.bits == 1].min() - self.x_v[self.bits == 0].max()) / (hi - lo))

    @property
    def open_ui(self) -> float:
        """How long that eye is open, UI."""
        w = self.folded_v
        gap = w[self.bits == 1].min(axis=0) - w[self.bits == 0].max(axis=0)
        m = w.shape[1]
        c = m // 2
        if gap[c] <= 0:
            return 0.0
        left = next((c - i for i in range(1, c + 1) if gap[c - i] <= 0), -1)
        right = next((c + i for i in range(1, m - c) if gap[c + i] <= 0), m)
        return float(right - left - 1) / m

    def noise_v(self, loss_db: float = 0.0) -> dict:
        """RMS noise at the slicer by source, over the bits, V."""
        a = 10 ** (-float(loss_db) / 10)
        out = {"receiver": math.sqrt(self.fixed_v2), "shot": math.sqrt(a * float(np.mean(self.shot_v2)))}
        out.update({k: a * math.sqrt(float(np.mean(v))) for k, v in self.light_v2.items()})
        if self.bounded_v is not None:
            out["bounded jitter"] = a * math.sqrt(float(np.mean(self.bounded_v ** 2)))
        return out


def _run(conf, sources, n_ui: int, seed: int):
    """The sampler's input on PRBS15 with ``sources`` making their noise, names of blocks or ``{name: the block in its place}``, and every other block quiet, and
    the symbols."""
    from linkelf.engines.timedomain import TimeDomainEngine

    link = conf.link
    own = dict(sources) if isinstance(sources, Mapping) else {n: link.blocks[n] for n in sources}
    blocks = {n: own.get(n) or b.quiet() for n, b in link.blocks.items()}
    q = dataclasses.replace(conf, link=dataclasses.replace(link, blocks=blocks, aggressors=list(link.aggressors), routes=list(link.routes)))
    r = TimeDomainEngine().run(q, Stimulus("PRBS15"), n_ui, record=(Probe("sampler", point="in", kind="waveform"),), seed=seed, skip_ui=0)
    first, y = r.values["inputs"]["sampler"]
    return np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)], np.asarray(r.values["symbols"], dtype=int)


@dataclass(frozen=True)
class Capture:
    """What the runs of a lane give before any noise of its receiver is put to them (:func:`capture`): the noiseless waveform, its bits, and the square of
    what each noisy group adds, at every instant of a UI about the delay; ``moved`` what the bounded one adds, itself."""

    clean: np.ndarray = field(repr=False)
    rows: np.ndarray = field(repr=False)
    phases: np.ndarray = field(repr=False)
    bits: np.ndarray = field(repr=False)
    window: np.ndarray = field(repr=False)
    square: Mapping[str, np.ndarray] = field(repr=False)
    samples_per_ui: int = 32
    moved: np.ndarray | None = field(repr=False, default=None)

    def read(self, *, fixed_v2: float, settled_v: tuple, target: float, shot_v2_per_v: float = 0.0, dark_v: float = 0.0, wander: float = 0.0,
             clock_rj_ui: float = 0.0, offset_v: float = 0.0, light_noise: float = 0.0, at: tuple | None = None) -> PatternReading:
        """The reading at the sampling phase and the threshold that are the best at ``target``, or at those given.

        Parameters
        ----------
        fixed_v2 : float
            The receiver's own noise at the slicer, V^2.
        settled_v : (float, float)
            What a zero and a one settle to.
        target : float
        shot_v2_per_v, dark_v : float
            The shot noise's variance per volt of the settled signal, and the dark current's own volts.
        wander : float
            The baseline's RMS over half the settled swing.
        clock_rj_ui : float
            The sampler's random jitter, RMS.
        offset_v : float
            The slicer's offset, V, either way.
        light_noise : float
            More noise on the light, RMS, a share of the light at each bit's own level: a set-up's that no block makes.
        at : (float, float), optional
            The sampling phase, in whole samples of the capture, and the threshold, V: a run's own.
        """
        m, bits, window, phases = self.samples_per_ui, self.bits, self.window, self.phases
        n_class = 1 << (BEFORE + AFTER + 1)
        count = np.maximum(np.bincount(window, minlength=n_class), 1)
        seen, slope = self.clean[self.rows], np.gradient(self.clean) * m          # V, V/UI
        half = 0.5 * (settled_v[1] - settled_v[0])

        def there(j: int, whole: bool = False) -> PatternReading:
            """The reading at an instant; its bounded errors as a variance while the instant is looked for, themselves once it is found (``whole``)."""
            x = seen[:, j]
            light = {name: (np.bincount(window, weights=v[:, j], minlength=n_class) / count)[window] for name, v in self.square.items()}
            if self.moved is not None and not whole:
                light["bounded"] = (np.bincount(window, weights=self.moved[:, j] ** 2, minlength=n_class) / count)[window]
            light["sampler jitter"] = (slope[self.rows[:, j]] * float(clock_rj_ui)) ** 2
            light["baseline"] = np.full(bits.size, (float(wander) * half) ** 2)
            if light_noise:
                light["added"] = (float(light_noise) * x) ** 2
            shot = float(shot_v2_per_v) * np.maximum(x, 0.0)
            return PatternReading(bits, x, float(fixed_v2) + float(shot_v2_per_v) * float(dark_v), shot, light, float(np.mean(x)), float(phases[j]),
                                  tuple(float(v) for v in settled_v), bounded_v=self._shares(j) if whole and self.moved is not None else None, offset_v=float(offset_v))

        def best_threshold(r: PatternReading, loss: float) -> PatternReading:
            ones, zeros = r.x_v[r.bits == 1], r.x_v[r.bits == 0]
            lo, hi = sorted((float(np.percentile(ones, 1)), float(np.percentile(zeros, 99))))
            pad = 0.25 * max(hi - lo, 0.05 * half)
            t = minimize_scalar(lambda v: r._log_ratio(loss, v), bounds=(lo - pad, hi + pad), method="bounded", options={"xatol": 1e-4 * half}).x
            return dataclasses.replace(r, threshold_v=float(t))

        def folded(r: PatternReading, j: int) -> PatternReading:
            c = int(phases[j])
            w = self.clean[(self.rows[:, 0] - int(phases[0]))[:, None] + np.arange(c - m // 2, c + m // 2)[None, :]]
            return dataclasses.replace(r, folded_v=w)

        if at is not None:
            j = int(round(float(at[0]))) - int(phases[0])
            if not 0 <= j < phases.size:
                raise ValueError(f"a sampling phase of {at[0]!r} samples lies outside the bit the capture holds, {int(phases[0])} to {int(phases[-1])}")
            return folded(dataclasses.replace(there(j, True), threshold_v=float(at[1])), j)
        gap = seen[bits == 1].min(axis=0) - seen[bits == 0].max(axis=0)
        j = int(np.argmax(gap))
        r = best_threshold(there(j), 0.0)
        loss = r.loss_at(target)
        for last in (False, True):
            here = loss if math.isfinite(loss) else 0.0
            trial = [(best_threshold(there(i), here), i) for i in range(max(j - 6, 0), min(j + 7, phases.size), 2)]
            r, j = min(trial, key=lambda q: q[0]._log_ratio(here))
            if last and self.moved is not None:
                r = best_threshold(there(j, True), here)
            for _ in range(3):                                              # the threshold moves the loss, and the loss the best threshold
                loss = r.loss_at(target)
                r = best_threshold(r, loss if math.isfinite(loss) else 0.0)
        return folded(r, j)

    def _shares(self, j: int) -> np.ndarray:
        """What the bounded group adds at an instant, by bit: the middles of :data:`SHARES` equal shares of its distribution over the bits of one class."""
        out = np.zeros((1 << (BEFORE + AFTER + 1), SHARES))
        for w in np.unique(self.window):
            out[w] = np.quantile(self.moved[self.window == w, j], (np.arange(SHARES) + 0.5) / SHARES)
        return out[self.window]


def capture(conf, noisy: Mapping[str, object], bounded=None, *, seeds: int = 1, seed: int = 5) -> Capture:
    """The runs of a configured two-level lane (module notes): PRBS15 through its transmitter ``tx`` to its ``sampler``, without its AC coupling, whose wander
    a reading takes as a figure since the pattern is shorter than its time constant.

    Parameters
    ----------
    conf : ConfiguredLink
    noisy : mapping
        ``{source: blocks}``: the groups run noisy, one at a time, each the names of its blocks or ``{name: the block in its place}``; what they make
        follows the light.
    bounded : the same, one group, optional
        What makes bounded errors, a dual-Dirac jitter.
    seeds : int
        How many times each group is run.
    """
    m = conf.link.blocks["tx"].timebase.samples_per_ui
    n = WARM_UI + PERIOD + TAIL_UI
    clean, sym = _run(conf, (), n, seed)
    k = np.arange(WARM_UI - 40, WARM_UI - 40 + PERIOD)                       # clear of the start and of the delay's end
    level = pam_levels(2)[sym]
    lags = np.arange(0, 38 * m)
    c0 = int(np.argmax([clean[k[:4000] * m + c] @ level[k[:4000]] for c in lags]))
    window = sum(sym[k + j].astype(int) << (j + BEFORE) for j in range(-BEFORE, AFTER + 1))
    phases = np.arange(c0 - m // 2, c0 + m // 2 + 1)
    rows = k[:, None] * m + phases[None, :]
    square: dict = {}
    for i, (name, blocks) in enumerate(noisy.items()):
        square[name] = sum((_run(conf, blocks, n, seed + 100 * (i + 1) + s)[0][rows] - clean[rows]) ** 2 for s in range(int(seeds))) / int(seeds)
    moved = None if bounded is None else _run(conf, bounded, n, seed + 50)[0][rows] - clean[rows]
    return Capture(clean, rows, phases, sym[k], window, square, m, moved)
