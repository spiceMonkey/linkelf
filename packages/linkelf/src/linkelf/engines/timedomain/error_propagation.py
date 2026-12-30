"""How a link's errors propagate, measured on the link itself, for the verdicts drawn from few errors.

A DFE fed its own decisions, a sequence detector and a precoder's decoder make one wrong decision into several, so their errors
come in events and a count of them holds less information than its number: its dispersion D, the variance over the mean of the
errors counted, is above 1 (:func:`~linkelf.core.analysis.measure.error_clustering`). A run measures D from its own events, which a
run with few of them, or none, cannot. This module measures it where the same link errs often:

- :func:`errors_propagate`: whether a link's errors can cluster, decided from its blocks and never from a count;
- :func:`propagation_sample`: the link run with noise added ahead of its decisions until it errs by the hundreds, and D there;
- :class:`PropagationFloor`: D as a function of nothing, measured the first time it is asked for and 1 with no run on a link
  whose errors cannot cluster, which :func:`~linkelf.core.analysis.measure.verdict_dispersion` takes.

**Where the noise goes.** On the waveform ahead of the receiver's sampler, or of the analog FFE before it, flat to half the symbol
rate: it is white from one symbol to the next there, and what follows (a converter, an FFE, a partial-response target) shapes it as
it shapes the receiver's own noise. A link with no sampler takes it at the deciding block's input.

**What it stands for.** The added noise makes the first error of an event likelier, which does not enter D, and it also changes how
often a wrong decision makes the next one wrong. Where the feedback alone does not cross a threshold (a tap well under half the
cursor), more noise propagates more and the figure is an upper one; where it does (a tap near 1), the next decision is wrong about
half of the time at any noise and the figure is the link's. Two errors within the feedback's span by chance alone also read as one
event: their share, about 2 (span + 1) times the symbol error ratio, is taken off.
"""

from __future__ import annotations

import dataclasses
import warnings
from typing import NamedTuple

import numpy as np
from scipy.special import ndtri

from linkelf.blocks.base import Probe
from linkelf.blocks.link import Link
from linkelf.blocks.noise import NoiseAdder
from linkelf.blocks.receiver import DecisionFeedback, MlseDetector, Sampler
from linkelf.core.analysis.measure import ErrorClustering, error_clustering
from linkelf.core.types import NoiseSource, Stimulus
from linkelf.warn import LinkElfWarning

__all__ = ["errors_propagate", "PropagationSample", "propagation_sample", "PropagationFloor", "PropagationNotMeasuredWarning"]

#: the symbol error ratio the added noise is set for: hundreds of errors in a short run, few of them neighbours by chance
STRESSED_SER = 4e-3
#: a stressed run is read where its symbol error ratio is at most this
STRESSED_SER_MAX = 1e-2
#: and where it holds at least this many symbol errors, in at least this many events
STRESSED_ERRORS, STRESSED_EVENTS = 200, 50
#: the symbols a stressed run counts, doubled where its errors come in too few events
STRESSED_SYMBOLS = 60_000
#: the stressed runs made at most
STRESSED_RUNS = 12
#: the first run's added noise, over the standard deviation of what the sampler takes
_FIRST_SHARE = 0.15
_STRESS = "zz propagation stress"            # late in name order: the blocks before it keep their random streams


class PropagationNotMeasuredWarning(LinkElfWarning):
    """A link whose errors can cluster did not reach a countable error ratio with added noise, so its dispersion is not known and
    a verdict from few errors takes them as independent."""


def errors_propagate(link: Link) -> bool:
    """Whether one symbol error of a link can cause another, read from its through path's blocks.

    True with a DFE fed its own decisions that has a tap other than 0 or an adapter that may give it one, a sequence detector with
    a target other than 1, or a precoder or its decoder. False otherwise: a plain slicer, a DFE fed the symbols sent, a precoder
    that is off. A clustering of another cause (a wandering clock, a slow corner) is not counted here: a run's own batch means
    look for it (:func:`~linkelf.core.analysis.measure.error_clustering`).

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> def rx(*taps, **kw):
    ...     return Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4.0),
    ...                       DecisionFeedback("dfe", [-1.0, 1.0], tb, taps=taps, **kw))
    >>> errors_propagate(rx()), errors_propagate(rx(0.0)), errors_propagate(rx(0.3)), errors_propagate(rx(0.3, feedback="known"))
    (False, False, True, False)
    """
    adapted = {r.target for r in link.routes}
    for name in link.through:
        el = link.blocks[name]
        if el.bypass:
            continue
        if isinstance(el, DecisionFeedback):
            if el.feedback == "decisions" and (np.any(np.asarray(el.taps, dtype=float)) or (np.size(el.taps) and name in adapted)):
                return True
        elif isinstance(el, MlseDetector):
            if np.any(np.asarray(el.taps, dtype=float)) or name in adapted:
                return True
        elif getattr(el, "precodes", False):
            return True
    return False


class PropagationSample(NamedTuple):
    """A link's errors where it errs often (:func:`propagation_sample`): ``dispersion``, at least 1; ``clustering``, the run's own
    (:class:`~linkelf.core.analysis.measure.ErrorClustering`), chance neighbours included; ``decided`` and ``sent``, the symbols
    counted, for a count in another unit; ``ser``, the symbol error ratio; ``noise_v``, the added noise's standard deviation at the
    sampler; ``runs`` and ``symbols``, the runs made and the symbols they took in all."""

    dispersion: float
    clustering: ErrorClustering
    decided: np.ndarray
    sent: np.ndarray
    ser: float
    noise_v: float
    runs: int
    symbols: int


def chance_corrected(clustering: ErrorClustering, ser: float) -> float:
    """The dispersion of a clustering less the share of errors that neighbour by chance: errors at a ratio ``ser`` fall within
    ``span + 1`` UIs of each other often enough to add 2 (span + 1) ser to their events' index. Where the batch means are what the
    clustering takes, they stand: they count no events. At least 1.

    Examples
    --------
    >>> c = ErrorClustering(100, 210, 2.5, 2.5, 2.0, 50, 4)
    >>> round(chance_corrected(c, 4e-3), 4), chance_corrected(c._replace(dispersion=6.0), 4e-3)
    (2.46, 6.0)
    """
    if clustering.dispersion > max(clustering.dispersion_events, 1.0):
        return float(clustering.dispersion)
    return max(float(clustering.dispersion_events) - 2.0 * (clustering.span_ui + 1) * float(ser), 1.0)


def _stress_point(link: Link) -> tuple[str, str]:
    """The block the noise goes ahead of, and its kind: the analog FFE before the first sampler of the through path, or that sampler
    (``"waveform"``); with none, the block that decides (``"samples"``)."""
    through = [n for n in link.through if not link.blocks[n].bypass]
    at = next((i for i, n in enumerate(through) if isinstance(link.blocks[n], Sampler)), None)
    if at is not None:
        ffe = next((n for n in through[:at] if getattr(link.blocks[n], "equalizer_role", None) == "ffe"), None)
        return ffe or through[at], "waveform"
    decides = next((n for n in through if isinstance(link.blocks[n], (DecisionFeedback, MlseDetector))), None)
    if decides is None:
        raise ValueError("the link's through path has no sampler and no block that decides: there is nowhere to add the noise")
    return decides, "samples"


def _noise(link: Link, before: str, kind: str, sigma_v: float) -> NoiseAdder:
    tb = link.blocks[before].timebase
    f_n = 0.5 / tb.ui_s
    top = f_n if kind == "samples" else 0.5 / tb.dt_s
    f = np.linspace(0.0, top, 2049)
    psd = np.where(f <= f_n * (1 + 1e-12), sigma_v ** 2 / f_n, 0.0)
    return NoiseAdder(_STRESS, (NoiseSource.voltage("propagation.stress", f_hz=f, psd_v2_per_hz=psd),), tb, kind=kind)


def propagation_sample(conf, stimulus: Stimulus | None = None, *, engine=None, mode: str | None = None, seed: int = 0,
                       skip_ui: int | None = None, n_symbols: int = STRESSED_SYMBOLS) -> PropagationSample:
    """A configured link's error events and their dispersion, measured with noise added until it errs by the hundreds.

    Parameters
    ----------
    conf : ConfiguredLink
        The link whose verdict is drawn, at the settings it is drawn at.
    stimulus : Stimulus, optional
        Default independent symbols.
    engine : TimeDomainEngine, optional
    mode : {"open_loop", "closed_loop"}, optional
        Default closed loop where the link has routes.
    seed : int, default 0
        The runs' seed, the same for each, so that only the added noise's level differs between them.
    skip_ui : int, optional
        The UIs left out at each run's start; default the engine's.
    n_symbols : int, default 60,000
        The symbols counted a run, after ``skip_ui``.

    Returns
    -------
    PropagationSample

    Raises
    ------
    ValueError
        No level of added noise gave a countable run (:data:`STRESSED_RUNS` tried), or the link has nowhere to add it.

    Notes
    -----
    The cost: two to five runs of ``skip_ui`` and ``n_symbols`` UI. Each run's error ratio sets the next one's noise by the Q factor
    (a Gaussian's, Q in inverse proportion to the noise).
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine
    from linkelf.engines.timedomain.objective import decided_and_sent

    engine = TimeDomainEngine() if engine is None else engine
    stimulus = Stimulus("random") if stimulus is None else stimulus
    link = conf.link
    mode = ("closed_loop" if link.routes else "open_loop") if mode is None else mode
    before, kind = _stress_point(link)
    extra = 0 if skip_ui is None else int(skip_ui)
    count, total, sigma = int(n_symbols), 0, 0.0

    def run(noise_v, n, record=()):
        lk = link if noise_v is None else link.insert(_noise(link, before, kind, noise_v), before=before)
        with warnings.catch_warnings():                              # the stressed runs' own remarks are not the verdict's
            warnings.simplefilter("ignore", LinkElfWarning)
            return engine.run(dataclasses.replace(conf, link=lk), stimulus, n, mode=mode, seed=int(seed), skip_ui=skip_ui, record=record)

    probe = run(None, max(4096, extra + 2048) if skip_ui is not None else 4096, (Probe(before, point="in"),))
    x = np.asarray(probe.values["inputs"][before][1], dtype=float)
    first = float(np.std(x[x.size // 2:]))
    sigma, floor_v = _FIRST_SHARE * first, 1e-3 * first
    levels = 2
    for made in range(1, STRESSED_RUNS + 1):
        r = run(sigma, extra + count)
        total += extra + count
        decided, sent = decided_and_sent(r.values)
        levels = max(levels, int(sent.max(initial=1)) + 1)
        c = r.values.get("error_clustering") or error_clustering(decided, sent)
        ser = c.errors / max(sent.size, 1)
        held = c.errors >= STRESSED_ERRORS and c.events >= STRESSED_EVENTS
        if held and (ser <= STRESSED_SER_MAX or sigma <= floor_v):   # the link itself errs that often: no noise added to speak of
            return PropagationSample(chance_corrected(c, ser), c, decided, sent, ser, sigma, made, total)
        if STRESSED_SER / 2 <= ser <= STRESSED_SER_MAX:
            count *= 2                                               # often enough, in too few events
            continue
        share = 2.0 * (1.0 - 1.0 / levels)
        q = -ndtri(min(max(ser, 0.5 / max(sent.size, 1)) / share, 0.499))
        sigma *= float(np.clip(q / -ndtri(STRESSED_SER / share), 1 / 4, 4.0))
        sigma = max(sigma, floor_v)
    raise ValueError(f"the link's errors were not countable with noise added ahead of {before}: a symbol error ratio of {ser:.3g} "
                     f"with {sigma:.3g} V, after {STRESSED_RUNS} runs")


class PropagationFloor:
    """The dispersion a verdict from few errors takes on a link, as a function of nothing
    (:func:`~linkelf.core.analysis.measure.verdict_dispersion`): 1, with no run, where its errors cannot cluster
    (:func:`errors_propagate`); else :func:`propagation_sample`'s, measured the first time it is asked for and kept. A link that errs
    above :data:`STRESSED_SER_MAX` with no noise added to speak of (a shut eye) has 1 too: any run of it holds events enough to
    measure its own dispersion, and errors so close together would read as one long burst.

    Parameters
    ----------
    conf : ConfiguredLink
    stimulus, engine, mode, seed, skip_ui
        As :func:`propagation_sample`.

    Attributes
    ----------
    sample : PropagationSample or None
        What was measured; None before it is asked for, where nothing had to be, and where it could not be.

    Warns
    -----
    PropagationNotMeasuredWarning
        The link's errors can cluster and could not be counted with noise added: the floor is 1.
    """

    def __init__(self, conf, stimulus: Stimulus | None = None, **options):
        self.conf, self.stimulus, self.options = conf, stimulus, options
        self.sample: PropagationSample | None = None
        self._value: float | None = None

    @property
    def needed(self) -> bool:
        """Whether the link's errors can cluster, so that its dispersion has to be measured."""
        return errors_propagate(self.conf.link)

    def of(self, errors, span: int = 0) -> float:
        """The floor of a count in another unit than the symbol: ``errors(decided, sent)`` gives one entry a trial of that unit (a
        bit, a FEC symbol), not 0 where it is in error, and errors within ``span`` trials of each other are one event."""
        self()
        if self.sample is None or self.sample.ser > STRESSED_SER_MAX:
            return 1.0
        hit = np.asarray(errors(self.sample.decided, self.sample.sent)) != 0
        c = error_clustering(hit, np.zeros(hit.shape, dtype=bool), span_ui=int(span))
        return chance_corrected(c, c.errors / max(hit.size, 1))

    def __call__(self) -> float:
        if self._value is None:
            self._value = 1.0
            if self.needed:
                try:
                    self.sample = propagation_sample(self.conf, self.stimulus, **self.options)
                    self._value = self.sample.dispersion if self.sample.ser <= STRESSED_SER_MAX else 1.0
                except ValueError as e:
                    warnings.warn(f"the errors of this link can cluster and their dispersion was not measured ({e}): a verdict from "
                                  "few errors takes them as independent and is too sure of itself", PropagationNotMeasuredWarning,
                                  stacklevel=2)
        return self._value
