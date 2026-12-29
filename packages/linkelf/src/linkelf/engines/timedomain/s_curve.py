"""A phase detector's S-curve measured on a link with its loop open: the mean output, the lock point, the gain.

:func:`measure_s_curve` takes the configured link a closed-loop run would take and holds the sampling
phase at each offset instead of letting the CDR move it: the through path runs once up to the sampler, and
the part from the sampler to the observed decision block runs once per offset on that same waveform, with
the same random streams at every offset. The mean detector output against the offset is the S-curve, for
either detector of :class:`~linkelf.blocks.clock.base.ClockRecovery`.

Offsets are the CDR's phase: in UI, from the sampler's ``phase_samples``, positive later. A positive output
means the clock is early, so the loop's stable point is a falling zero crossing and the gain is minus the
slope there, in the detector's units per UI: dE[z]/de with e = theta - phi, which is what ``pd_gain`` is.

A measurement above the blocks: ``ClockRecovery`` runs its detector and loop and holds no
selection logic, this tool reads a link and returns numbers, and the designer decides what to do with
them, typically ``dataclasses.replace(cdr, pd_gain=curve.gain, phase0_ui=curve.lock_ui)``.

``decisions`` says how the detector learns the symbols. ``"decision-directed"`` is what the loop does: the
slicer's own decisions, and a DFE that feeds them back, so that errors propagate once the eye closes (or the
transmitted symbols in the feedback alone, for a data-aided DFE, as in a run).
``"known"`` gives both the transmitted symbols (data-aided, as a training pattern would): the two agree
near lock on an open eye, and ``pull_range_ui`` shows how far from lock each still pulls the right way.
A training schedule (``train_ui`` on the loop or on its DFE) plays no part: each offset is held over the whole
run, so the curve with ``"known"`` is the one a loop that trains reads while it trains (its DFE trained with it), and the
curve with ``"decision-directed"`` the one it reads after.

A CDR that observes a sequence detector (:class:`~linkelf.blocks.receiver.MlseDetector`) is measured on what its loop
reads (:func:`~linkelf.core.signal.dsp.cdr.mlse_observer_chunk`): each decision with its own sample, less the target's post-cursors
times the decisions before it, the slicer input a DFE with the target's taps would have; with ``"known"`` the transmitted symbols
stand for the decisions there too. The decisions' delay, which a bang-bang detector pairs its edges by, is taken from the wiring as
a run takes it: the Rx FFEs' cursors before the observed block and a sequence detector's depth.

An analog DFE at its system level or its circuit reads the sampler's clock and gives the edges on its summer, less its feedback at the
edge instant, and those are the edges the loop reads in a run: the curve is measured on them too. A direct
first tap whose feedback comes half a UI after its decision or later leaves the decision before last on the edge, so the crossings part in
two groups; with a large tap the curve is flat between them, and its slope at the lock then says little of the loop.

New for the time-domain loops; Annex 93A defines no CDR loop.
"""

from __future__ import annotations

import dataclasses
from typing import NamedTuple

import numpy as np

from linkelf.core.noise import jitter as NS
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.analysis.measure import symbol_delay
from linkelf.core.signal.dsp.detection import dfe_chunk
from linkelf.core.types import Chunk, SettingUpdate
from linkelf.engines.adapters import GainControl
from linkelf.blocks.analog_dfe import AnalogDfe
from linkelf.blocks.linear import SampleDelay
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.receiver import DecisionFeedback, MlseDetector
from linkelf.engines._jitter_account import jitter_already_tracked
from linkelf.engines.timedomain.engine import TimeDomainEngine, _bound_clock, _clock_loop, _known_feedback

__all__ = ["SCurve", "measure_s_curve", "s_curve_readout"]

_DECISIONS = ("decision-directed", "known")


class SCurve(NamedTuple):
    """A measured S-curve.

    ``offsets_ui``: the held sampling offsets, increasing, on the CDR's phase axis. ``mean``: the mean detector
    output at each (MM: V, BB: a sign, zeros included on UIs it does not use, as the loop averages).
    ``lock_ui``: the falling zero crossing nearest offset 0, interpolated. ``gain``: minus the slope there, a
    straight-line fit within ``fit_ui``, positive, the value for ``pd_gain``. ``pull_range_ui``: ``(low, high)``,
    the outermost measured offsets on either side of the lock point out to which every point has the sign that
    moves the phase towards it. ``lock_ui``, ``gain`` and the range are NaN when the curve has no falling crossing.
    """

    offsets_ui: np.ndarray
    mean: np.ndarray
    lock_ui: float
    gain: float
    pull_range_ui: tuple
    detector: str
    decisions: str


def s_curve_readout(offsets_ui, mean, fit_ui=0.05):
    """Lock point, gain and pull range of an S-curve.

    Parameters
    ----------
    offsets_ui : array_like
        Sampling offsets, increasing.
    mean : array_like
        Mean detector output at each.
    fit_ui : float, default 0.05
        Half width of the straight-line fit around the crossing (always at least the two points around it).

    Returns
    -------
    tuple
        ``(lock_ui, gain, pull_range_ui)``, as in :class:`SCurve`.

    Examples
    --------
    >>> o = np.linspace(-0.5, 0.5, 11)
    >>> lock, gain, pull = s_curve_readout(o, 2.0 * (0.05 - o), fit_ui=0.2)
    >>> round(lock, 12), round(gain, 12), pull
    (0.05, 2.0, (-0.5, 0.5))
    >>> s_curve_readout([0.0, 1.0], [1.0, 2.0])
    (nan, nan, (nan, nan))
    """
    o = np.asarray(offsets_ui, dtype=float)
    z = np.asarray(mean, dtype=float)
    falling = np.flatnonzero((z[:-1] > 0) & (z[1:] <= 0))
    if falling.size == 0:
        return float("nan"), float("nan"), (float("nan"), float("nan"))
    i = int(falling[np.argmin(np.abs(o[falling]))])
    lock = float(o[i] + z[i] / (z[i] - z[i + 1]) * (o[i + 1] - o[i]))
    near = np.abs(o - lock) <= fit_ui
    near[[i, i + 1]] = True
    gain = float(-np.polyfit(o[near], z[near], 1)[0])
    low, high = i, i + 1
    while low > 0 and z[low - 1] > 0:
        low -= 1
    while high < z.size - 1 and z[high + 1] < 0:
        high += 1
    return lock, gain, (float(o[low]), float(o[high]))


def measure_s_curve(conf, stimulus, n_symbols=40000, *, offsets_ui=None, decisions="decision-directed", skip_ui=100, fit_ui=0.05,
                    seed=0, engine=None):
    """Measure the S-curve of a link's phase detector with the loop open.

    Parameters
    ----------
    conf : ConfiguredLink
        The closed-loop link: a :class:`~linkelf.blocks.clock.base.ClockRecovery` routed to a
        ``Sampler(timing_input=True)``, wired as the engine's closed-loop mode requires. Its detector,
        levels, transitions and observed block are the ones measured; ``kp``, ``ki`` and ``pd_gain`` play
        no part, so a placeholder gain will do. A gain control must not be Live: Off and Fixed are settled
        as in a run, a Live one has no gain to hold. Its noise is what configure placed.
    stimulus : Stimulus
    n_symbols : int, default 40000
        UI run at each offset; the waveform at the sampler is kept in memory.
    offsets_ui : array_like, optional
        Sampling offsets on the CDR's phase axis; default -0.5 to 0.5 UI in 41 steps. They are sorted. With
        a bang-bang detector ``phase_samples`` must leave half a UI before the earliest.
    decisions : {"decision-directed", "known"}, default "decision-directed"
        See the module notes. ``"known"`` aligns the transmitted symbols with the correlation at the offset
        nearest 0, a latency below 0 too where the sampler's phase is past the link's own delay (its samples lead the symbols).
    skip_ui : int, default 100
        Detector outputs left out at the start.
    fit_ui : float, default 0.05
        As :func:`s_curve_readout`.
    seed : int, default 0
        As :meth:`TimeDomainEngine.run <linkelf.engines.timedomain.TimeDomainEngine.run>`: the transmitted
        symbols and everything up to the sampler are those of a closed-loop run with this seed.
    engine : TimeDomainEngine, optional

    Returns
    -------
    SCurve

    Raises
    ------
    LinkError
        When the link has no CDR wired, or more than one, a Live gain control, a sampler with a frequency offset or spread
        spectrum (its phase drifts, so it cannot be held), a CDR that observes a block that makes no decisions, or one that declares
        a ``decision_delay_ui`` other than the wiring's, as a run refuses it (None takes it from the wiring).
    ValueError
        A ``decisions`` that is not one of the measurement's, fewer than two offsets, or ``n_symbols`` not above ``skip_ui``.

    Examples
    --------
    >>> from linkelf.core.types import Stimulus, TimeBase
    >>> from linkelf.blocks import ConvolutionFIR, DigitalCdr, PamTransmitter, Sampler
    >>> from linkelf.profiles.design import design_profile
    >>> from linkelf.system import configure
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=16)
    >>> tx = PamTransmitter("tx", tb, n_levels=2)
    >>> h = (np.arange(200) / 6.0) ** 2 * np.exp(-np.arange(200) / 6.0)
    >>> ch = ConvolutionFIR("channel", h / h.sum(), tb, 64)
    >>> pulse = np.convolve(tx.symbol_response(), ch.taps)
    >>> peak = int(np.argmax(pulse))
    >>> link = Link.chain(tx, ch, Sampler("sampler", tb, phase_samples=peak, timing_input=True, max_offset_ui=0.6),
    ...                   DecisionFeedback("dfe", pulse[peak] * pam_levels(2), tb))
    >>> link.blocks["cdr"] = DigitalCdr("cdr", tb, kp=0.05, n_levels=2)
    >>> link = link.add_route("cdr", "sampler", "timing", 1)
    >>> c = measure_s_curve(configure(link, design_profile("nrz", values={"n_levels": 2})), Stimulus("random"), 6000,
    ...                     offsets_ui=np.linspace(-0.3, 0.3, 13), seed=1)
    >>> c.detector, c.decisions, bool(c.gain > 0)
    ('mm', 'decision-directed', True)
    """
    if decisions not in _DECISIONS:
        raise ValueError(f"decisions must be one of {_DECISIONS}")
    offsets = np.sort(np.asarray(np.linspace(-0.5, 0.5, 41) if offsets_ui is None else offsets_ui, dtype=float).ravel())
    if offsets.size < 2:
        raise ValueError("an S-curve needs at least two offsets")
    if int(n_symbols) <= int(skip_ui):
        raise ValueError("n_symbols must exceed skip_ui")
    link = conf.link
    timing = [r for r in link.routes if r.setting == "timing"]
    if len(timing) != 1:
        raise LinkError(f"an S-curve is measured on a link with one CDR routed to its sampler, found {len(timing)}")
    route = timing[0]
    observe = _clock_loop(link, route)
    cdr, sampler = _bound_clock(link, route, observe, link.blocks[route.source]), link.blocks[route.target]   # its delay
    live = [n for n, el in link.adapters.items() if isinstance(el, GainControl) and el.mode == "live"]
    if live:
        raise LinkError(f"gain control {live[0]!r} is Live; the S-curve holds the gain: make it Off or Fixed")
    if any(isinstance(lv, NS.FrequencyOffset) for lv in sampler.jitter_extra):
        raise LinkError(f"sampler {route.target!r} has a frequency offset: a drifting phase cannot be held")
    if any(isinstance(lv, NS.SpreadSpectrum) for lv in sampler.jitter_extra):
        raise LinkError(f"sampler {route.target!r} has spread spectrum: a drifting phase cannot be held")
    dec = link.blocks[observe]
    if not isinstance(dec, (DecisionFeedback, MlseDetector)):
        raise LinkError(f"the CDR observes {observe!r}, which makes no decisions")
    mlse = isinstance(dec, MlseDetector)
    if not mlse:                         # a DFE's training schedule plays no part: each phase is held over the whole run
        dec = dataclasses.replace(_known_feedback(link)[0].blocks[observe], train_ui=None)
    # the target's feedback: a DFE's own, or a sequence detector's target fed back as a DFE's (the loop's view)
    plain = DecisionFeedback(dec.name, dec.levels_v, dec.timebase, taps=tuple(dec.taps)) if mlse else \
        dataclasses.replace(dec, feedback="decisions")

    # the through path up to the sampler, once: the same block names, so the same streams as a run
    tb, m = sampler.timebase, sampler.timebase.samples_per_ui
    through = list(link.through)
    at = through.index(route.target)
    blocks = {n: (SampleDelay(n, 0, tb) if n == route.target else el) for n, el in link.blocks.items()
                if n != route.source}
    prefix = Link(blocks, tuple(through[: at + 1]), list(link.aggressors), [r for r in link.routes if r is not route],
                  adapters=dict(link.adapters), feeds=dict(link.feeds), feed_symbols=dict(link.feed_symbols))
    with jitter_already_tracked():       # the prefix leaves the clock recovery out, which the link has
        run = (engine or TimeDomainEngine()).run(dataclasses.replace(conf, link=prefix), stimulus, int(n_symbols), seed=seed,
                                                 record=(route.target,))
    start, values = run.values["outputs"][route.target]
    wave = Chunk(values, start, tb, "waveform", "V")
    tx = run.values["symbols"].astype(np.int64)
    levels = pam_levels(cdr.n_levels)
    between = through[at + 1: through.index(observe)]
    summer = isinstance(dec, AnalogDfe) and dec.reads_sampler                  # its loop reads the edges on its summer

    def sample(offset):
        """The input of the decision block at a held offset, the edge samples and the sampler's timing; the same streams at each."""
        held = dataclasses.replace(sampler, timing_input=False, phase_samples=sampler.phase_samples + offset * m)
        r = held.process(wave, held.init_state(tb, np.random.default_rng((seed, 0))))
        x = r.out
        for k, name in enumerate(between):
            el = link.blocks[name]
            x = el.process(x, el.init_state(tb, np.random.default_rng((seed, k + 1)))).out
        return x, r.observables.get("edges"), r.observables.get("timing")

    delay = 0
    if decisions == "known":
        held0 = float(offsets[np.argmin(np.abs(offsets))])
        x0 = sample(held0)[0].values
        # the samples lead the symbols where the phase is past the link's own delay (a negative delay), at most this many UI
        lead = int(np.ceil(float(sampler.phase_samples) / m + abs(held0) + (float(sampler.max_offset_ui) if sampler.has_jitter
                                                                             else 0.0))) + 1
        longest = min(1024, max(1, x0.size // 4))
        delay = symbol_delay(x0, levels[tx], longest, min_delay=-min(lead, longest))

    mean = np.empty(offsets.size)
    for i, offset in enumerate(offsets):
        x, edges, timing = sample(offset)
        rng = np.random.default_rng((seed, len(between) + 1))
        if summer:
            given = tuple(SettingUpdate(name, e[1], e[0]) for name, e in (("timing", timing), ("edges", edges)) if e is not None and np.size(e[1]))
            if decisions == "known":                                # its summer fed the symbol each UI holds, from the first that has one
                lead = max(-delay, 0)
                blk = dataclasses.replace(dec, feedback="known", known_delay_ui=max(delay, 0))
                x = dataclasses.replace(x, values=x.values[: tx.size - lead])
                given += (SettingUpdate("known", tx[lead:], 0),)
            else:
                blk = dec
                given += (SettingUpdate("known", tx, 0),) if dec.feedback == "known" else ()
            r = blk.process(x, blk.init_state(tb, rng), given)
            edges, cut = r.observables.get("edges"), max(delay, 0) if decisions == "known" else 0
            y, symbols = r.out.values[cut:], (r.observables["fed"] if decisions == "known" else r.observables["symbols"])[cut:]
        elif decisions == "known" and delay < 0:                    # sample j belongs to symbol j - delay
            known = tx[-delay: -delay + x.n]
            y, symbols = dfe_chunk(plain.init_state(tb, rng), x.values[: known.size], known_symbols=known).slicer_in, known
        elif decisions == "known":
            known = tx[: x.n - delay]
            y, symbols = dfe_chunk(plain.init_state(tb, rng), x.values[delay:], known_symbols=known).slicer_in, known
        elif mlse:                               # each decision with its own sample, less the target's post-cursors
            symbols = dec.process(x, dec.init_state(tb, rng)).observables["symbols"]
            y = dfe_chunk(plain.init_state(tb, rng), x.values[: symbols.size], known_symbols=symbols).slicer_in
        else:
            r = dec.process(x, dec.init_state(tb, rng), (SettingUpdate("known", tx, 0),) if dec.feedback == "known" else ())
            y, symbols = r.out.values, r.observables["symbols"]
        # a sequence detector's decisions reach the loop depth UI after their samples, which its decision_delay_ui holds (from the
        # wiring)
        first, a = x.start + max(delay, 0) + (int(dec.depth) if mlse else 0), levels[symbols]
        pd = cdr.phase_detector                                   # the detector alone, through the contract
        if not pd.edge_samples:
            z = pd.output(y, a)
        else:                                                     # decision k: the edge of UI k - decision_delay_ui
            e_first, e = edges[0] + cdr.decision_delay_ui, edges[1]
            lo, hi = max(first, e_first), min(first + a.size, e_first + e.size)
            z = pd.output(np.zeros(hi - lo), a[lo - first: hi - first], e[lo - e_first: hi - e_first])
        mean[i] = np.nanmean(z[int(skip_ui):])
    return SCurve(offsets, mean, *s_curve_readout(offsets, mean, fit_ui), cdr.phase_detector.name, decisions)
