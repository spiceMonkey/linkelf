"""A link's paths to the decision: their stages, what they do to a pulse, and the noise they carry.

Both engines read a link through these, so that they see the same signal path and the same noise. A block is known here only by its
stages (:mod:`linkelf.blocks.stages`):

- a **Filter** shapes a pulse, and the spectrum of whatever enters before it. Its analytical form is the model: a pulse
  takes the block's sampled form, and a spectrum takes H(f);
- a **Source** of voltage noise is carried through the Filters after it to the sampler; a Source of jitter goes through the pulse's
  slope;
- a **TransferCurve** that is linear changes nothing; any other is refused here, since a pulse does not describe the path: such a link
  runs in the time-domain engine (:func:`nonlinear_blocks` names its blocks). So is a Filter that is not linear, a DPD
  FFE's 2D LUT whose entries are not a linear FFE's.

The four terms of :func:`noise_spectra` are those of 802.3 Annex 178A at the input of the Rx FFE (receiver, Eq. (178A-19); crosstalk,
Tx and jitter, Eqs. (178A-20), (178A-21), (178A-24)), for sources a link declares. :func:`noise_autocorrelation` takes them to the UI lags a
solve of the taps reads (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`), so that a time-domain run solved open loop sees the noise of
the statistical run. A receiver calibration's injected noise is not a block and is not here.

Examples
--------
>>> import numpy as np
>>> from linkelf.blocks import ConvolutionFIR, Link, PamTransmitter, Sampler
>>> from linkelf.core.types import TimeBase
>>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
>>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), ConvolutionFIR("channel", np.array([1.0]), tb), Sampler("sampler", tb, phase_samples=4))
>>> [s.block.name for s in path_stages(link)[0].steps if isinstance(s.stage, Filter)]
['tx', 'channel']
"""

from __future__ import annotations

import dataclasses
import math
import warnings
from typing import NamedTuple

import numpy as np

from linkelf.blocks.stages import Decision, Filter, Source, TransferCurve
from linkelf.core.signal.dsp import taps as E
from linkelf.core.operators import filters as F
from linkelf.core.operators import transforms as R
from linkelf.core.analysis import slicer_noise as SLN
from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.noise.jitter import PeriodicJitter, fold_to_band, past_band
from linkelf.core.noise.phase_noise import spectrum_variance
from linkelf.core.signal.ams.driver_ffe import driver_pulse, step_response, tap_jitter_autocorrelation, tap_jitter_psd
from linkelf.core.operators.filters import Zpk, zpk_response
from linkelf.core.operators.distributions import pam_power
from linkelf.warn import LinkElfWarning

__all__ = ["Step", "Path", "NoiseSpectra", "path_stages", "nonlinear_blocks", "path_pulse", "carried_psd", "sampling_sample",
           "sampling_instant", "clock_spectra", "clock_tones", "noise_spectra", "noise_autocorrelation", "PulseSpan",
           "PulseSpanWarning", "PULSE_TOLERANCE", "PULSE_SPAN_LIMIT_UI", "link_reach"]

#: at least this many UI of pulse, for a link with no FIR to say how long its response is
_MIN_UI = 64
#: what a pulse's span may leave out: the UI-spaced samples of the path's response past the span add, in magnitude and
#: at the worst phase, to at most this fraction of the pulse's peak. The value of a section's cut and of a pattern window's cursors
PULSE_TOLERANCE = 1e-3
#: the longest stretch past a path's FIRs that a span found from the link takes, in UI: the time domain's longest section. A
#: response that runs on past it is said (:class:`PulseSpanWarning`); a corner that slow is a
#: :class:`~linkelf.blocks.linear.SlowCorner`. The response is followed a quarter further, to see one that ends there end
PULSE_SPAN_LIMIT_UI = 4096
#: how far below :data:`PULSE_TOLERANCE` a response is followed: a rational filter's slowest pole to this fraction of it, and on while
#: what lies past the stretch followed, estimated from its decay there, is more than this fraction of it
_FOLLOWED = 0.1
#: how far past the longest span a response is followed, in UI, so that one that ends late (a long delay's) is seen to end
_FOLLOW_ROOM_UI = PULSE_SPAN_LIMIT_UI // 4
#: a stretch that holds less than this fraction of :data:`PULSE_TOLERANCE` is rounding, not a tail whose decay says what follows
_FLOOR = 1e-4
#: the shortest stretch a decay is read over, in UI: each of the two halves whose sums give it, where the response was followed
#: that far past its FIRs (the least it is followed there is twice this). A single UI holds one lobe of a ripple, not a decay
_DECAY_UI = 4


class Step(NamedTuple):
    """One stage of one block on a path."""

    block: object
    stage: object


class Path(NamedTuple):
    """One path of a link to the decision: ``kind`` is ``"THRU"``, ``"FEXT"`` or ``"NEXT"``."""

    name: str
    kind: str
    steps: tuple


class PulseSpanWarning(LinkElfWarning):
    """A pulse's span leaves out more of its path's response than :data:`PULSE_TOLERANCE`: a span given that is
    shorter than the response, or a response that runs on past :data:`PULSE_SPAN_LIMIT_UI`."""


class PulseSpan(NamedTuple):
    """The span a path's pulse was formed over, and what the path's response holds past it.

    Attributes
    ----------
    span_ui : float
        The span, in UI, from the path's first sample (the transmitter's start): the pulse's length without its ``lead``.
    rule : {"link", "given", "firs"}
        How it was set: found from the link (the default), given, or the path's FIRs' own length (at least 64 UI), which a
        sheet's link keeps.
    followed_ui : float
        How far the response was followed, in UI from the same start, to measure what the span leaves out: the same stretch
        whatever the span's rule, so that a span found and the same span given hold the same figures. At most
        :data:`PULSE_SPAN_LIMIT_UI` and a quarter past the FIRs, or a longer span given.
    left_sum : float
        The sum of the magnitudes of the response's UI-spaced samples past the span: as far as it was followed, and past that an
        estimate from the response's own decay over the last stretch followed (two halves of it, whose sums' ratio continues as a
        geometric series), whatever the Filter that leaves the tail, a rational one or one applied through its H(f): exact for an
        exponential tail, about 3 times low for one that falls as t^-1.5 (a skin effect's). Infinite
        where that stretch does not decay, or where the path's delays put the whole response past what was followed: nothing is
        known of what lies past. From :func:`path_pulse`: at the worst phase, over the pulse's peak. In a walk's result: at the
        sampling phase (a crosstalk path's worst), through the Rx FFE, over the main cursor.
    left_rms : float
        The root of the sum of their squares, over the same.
    limited : bool
        The response had not died out where following it stopped (the estimate of what lies past is more than a tenth of the
        tolerance), or no span within :data:`PULSE_SPAN_LIMIT_UI` past the FIRs leaves the tolerance at most: the span stops at
        the limit, and the run says so.
    tail : numpy.ndarray or None
        From :func:`path_pulse`: the pulse past the span, as far as it was followed, at the pulse's amplitude. None in a result.
    """

    span_ui: float
    rule: str
    followed_ui: float
    left_sum: float
    left_rms: float
    limited: bool
    tail: np.ndarray | None = None


class NoiseSpectra(NamedTuple):
    """Two-sided densities in V^2/Hz at the UI rate, at a link's sampler, on ``k f_b / N``, k = 0..N-1."""

    receiver: np.ndarray
    tx: np.ndarray
    crosstalk: np.ndarray
    jitter: np.ndarray
    f_baud_hz: float

    @property
    def total(self) -> np.ndarray:
        """Their sum: what an MMSE solve of the Rx FFE works against."""
        return self.receiver + self.tx + self.crosstalk + self.jitter


def _bent(stage) -> bool:
    """A stage a pulse does not describe: a curve, or a 2D LUT, that is not linear."""
    return isinstance(stage, (TransferCurve, Filter)) and not stage.is_linear


def _check(block, stage) -> None:
    if _bent(stage):
        what = "transfer curve" if isinstance(stage, TransferCurve) else "2D LUT"
        raise NotImplementedError(f"{block.name}: its {what} is not linear, so a pulse does not describe the link: run it in the "
                                  "time-domain engine (TimeDomainEngine), which runs each block's filter and then its curve")


def nonlinear_blocks(link) -> tuple:
    """The blocks of a link whose curve is not linear, or whose 2D LUT is not, on the through path, its
    side chains and its crosstalk paths' own blocks, in signal order (the through path's, then each crosstalk path's). A bypassed
    block is a through and counts for none.

    Parameters
    ----------
    link : Link

    Returns
    -------
    tuple of str
        Their names. Empty: the link is taken by its pulse. Otherwise the statistical engine refuses the link, naming them, and the
        time-domain engine runs it.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler, TxDriver
    >>> from linkelf.blocks.stages import TransferCurve
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> drv = TxDriver("drv", tb, bandwidth_hz=20e9, kind="waveform")
    >>> link = Link.chain(PamTransmitter("tx", tb), drv, Sampler("smp", tb, phase_samples=4))
    >>> nonlinear_blocks(link)
    ()
    >>> squeezed = drv.with_curve(TransferCurve.compression(input_1db_v=0.6, source="data sheet"))
    >>> nonlinear_blocks(link.replace("drv", squeezed))
    ('drv',)
    """
    names = [*(n for chain in link.feeds.values() for n in chain), *link.through, *(n for a in link.aggressors for n in a.blocks)]
    return tuple(n for n in dict.fromkeys(names) if not link.blocks[n].bypass and any(_bent(s) for s in link.blocks[n].stages()))


def path_stages(link, *, curves: str = "linear") -> tuple:
    """The paths of a link, each its steps in signal order up to and including the decision. A bypassed block has none.

    Parameters
    ----------
    link : Link
    curves : {"linear", "any"}, default "linear"
        ``"linear"``: a curve that is not linear is refused, since a pulse does not describe the path. ``"any"``: every curve is
        listed, for code that runs the blocks themselves.

    Returns
    -------
    tuple of Path
        The through path, then the crosstalk paths.

    Raises
    ------
    NotImplementedError
        A transfer curve that is not linear, with ``curves="linear"``.
    """
    through = list(link.through)

    def steps(names):
        out = []
        for n in names:
            block = link.blocks[n]
            if block.bypass:
                continue
            for stage in block.stages():
                if curves == "linear":
                    _check(block, stage)
                out.append(Step(block, stage))
        return tuple(out)

    paths = [Path("through", "THRU", steps(through))]
    for a in link.aggressors:
        paths.append(Path(a.name, a.kind.upper(), steps([*a.blocks, *through[through.index(a.join_before):]])))
    return tuple(paths)


def is_sampler(step) -> bool:
    return isinstance(step.stage, Decision) and step.stage.acts == "sample"


def before_sampler(path) -> tuple:
    out = []
    for step in path.steps:
        if is_sampler(step):
            break
        out.append(step)
    return tuple(out)


def after_sampler(path) -> tuple:
    for i, step in enumerate(path.steps):
        if is_sampler(step):
            return path.steps[i + 1:]
    return ()


def pulse_filters(steps, *, aggressor=False) -> list:
    """The Filters of some steps that shape a pulse, past the transmitter. A delay on a crosstalk path only says when its symbols arrive, and a
    statistical run reads a crosstalk path at its own phase, so it takes no such delay. A slow corner is longer than any pulse: it is noise."""
    return [s for s in steps if isinstance(s.stage, Filter) and "symbols" not in s.block.input_kinds and not s.stage.slow
            and not (aggressor and s.stage.name == "delay")]


def _zpks(stage) -> tuple:
    return (stage.form,) if isinstance(stage.form, Zpk) else tuple(stage.form)


def _is_rational(stage) -> bool:
    return stage.form_name == "analytical"


def transmitter(steps):
    """The block that takes symbols, or None."""
    return next((s.block for s in steps if isinstance(s.stage, Filter) and "symbols" in s.block.input_kinds), None)


def main_tap(tx) -> int:
    """The transmitter FFE's largest tap, or 0 with no transmitter."""
    return int(np.argmax(np.abs(tx.ffe_taps))) if tx is not None else 0


def rx_ffe(after) -> object:
    """The Rx FFE among the steps after the sampler, or None."""
    return next((s.block for s in after if isinstance(s.stage, Filter) and hasattr(s.block, "taps")), None)


def _own_sections(block):
    """The second-order sections a block's rational Filter runs in the time domain when it discretizes the filter otherwise than by
    the bilinear transform; None with the bilinear transform. The sections are the block's own (a
    :class:`~linkelf.blocks.linear.RationalFilter`'s ``sos``) or those of the filter it holds (a
    :class:`~linkelf.blocks.analog.Ctle`'s ``filter``, prewarped by default)."""
    if getattr(block, "discretization", "bilinear") == "bilinear":
        return None
    own = getattr(block, "filter", None)
    own = block if own is None else own
    return getattr(own, "sos", None)


def _apply(y, f_b, m, step):
    """One Filter on a sampled response: a sampled rational filter, a FIR, or the block's H(f) on the response's own grid. A rational
    filter is the bilinear transform at the sample rate, the statistical engine's operator, unless its block discretizes it another way
    (a :class:`~linkelf.blocks.analog.Ctle` prewarped; a :class:`~linkelf.blocks.linear.RationalFilter` by any rule of
    its ``discretization``): then the block's own sections, what the time domain runs (:func:`_own_sections`)."""
    if _is_rational(step.stage):
        sos = _own_sections(step.block)
        if sos is not None:
            return F.sos_chunk(sos, y).y
        for z in _zpks(step.stage):
            y = F.sos_chunk(F.zpk_to_sos(z, f_b * m), y).y
        return y
    n = 2 * y.size
    f = np.arange(n // 2 + 1) * f_b * m / n
    return np.fft.irfft(np.fft.rfft(y, n) * step.block.linear(f).h, n)[: y.size]


def _waveform_fir(block) -> np.ndarray:
    """The FIR a block that holds taps runs on the waveform's grid: its ``waveform_taps()`` where it has one (an
    :class:`~linkelf.blocks.receiver.AnalogFfe`, whose ``taps`` are its delay line's coefficients), else its
    ``taps``."""
    wave = getattr(block, "waveform_taps", None)
    return wave() if callable(wave) else block.taps


def _firs(tx, steps, m, aggressor=False) -> np.ndarray:
    """The path's FIRs convolved, at the transmitter's amplitude: one sample with no FIR."""
    firs = [_waveform_fir(s.block) for s in pulse_filters(steps, aggressor=aggressor)
            if hasattr(s.block, "taps") and not _is_rational(s.stage)]
    if tx is not None and tx.edge.taps.size > 1:
        firs.append(tx.edge.taps)
    amplitude = 1.0 if tx is None else tx.amplitude_v
    if not firs:
        return np.array([amplitude], dtype=float)
    ir = firs[0] * amplitude
    for fir in firs[1:]:
        ir = np.convolve(ir, fir)
    return ir


def _impulse(tx, steps, m, aggressor=False) -> np.ndarray:
    """The path's FIRs, at the transmitter's amplitude, over at least 64 UI."""
    ir = _firs(tx, steps, m, aggressor)
    return np.r_[ir, np.zeros(max(0, _MIN_UI * m - ir.size))]


def _on_pulse(taps, main, m, pulse) -> np.ndarray:
    """A symbol-spaced FFE on a sampled pulse, lined up with its main tap."""
    y = E.ffe(taps, pulse, step=m)
    start = int(main) * m
    return np.r_[y, np.zeros(max(0, start + pulse.size - y.size))][start: start + pulse.size]


def _applied(steps, aggressor) -> list:
    """The Filters a pulse takes after its FIRs: the rational ones, and those applied through H(f)."""
    return [s for s in pulse_filters(steps, aggressor=aggressor) if _is_rational(s.stage) or not hasattr(s.block, "taps")]


def _ahead(tx, m) -> int:
    """The samples at the end of a stretch that a Tx FFE applied over it does not give as the response's: its taps before the main one
    read the pulse that much later, past the stretch's end (up to the earliest of them that is not 0). A linear FFE
    (:func:`_on_pulse`) reads zeros there, so the stretch's last UIs lack those taps; one applied circularly (a
    statistical run's verification switch) reads the stretch's start, which a path whose response starts at once (a crosstalk path
    of a sheet) does not have at 0. Either way what is read there is no tail."""
    if tx is None or tx.ffe_taps.size < 2:
        return 0
    before = np.flatnonzero(tx.ffe_taps[:main_tap(tx)])
    return (main_tap(tx) - int(before[0])) * m if before.size else 0


def _formed(base, n, steps, f_baud_hz, m, tx, ffe) -> tuple:
    """The impulse response and the pulse over ``n`` samples, from the FIRs' own response ``base`` (with its lead): the rational
    and other filters, then the hold and the Tx FFE. A driver's FFE (:class:`~linkelf.blocks.analog.DriverFfe`)
    puts its output node's pole on the response, as its transmitter does after its edge, and each tap at its own skew on the pulse
    (:func:`~linkelf.core.signal.ams.driver_ffe.driver_pulse`), as its transmitter's holds do."""
    ir = base[:n] if base.size >= n else np.r_[base, np.zeros(n - base.size)]
    node = getattr(getattr(tx, "tx_ffe", None), "node_sos", None)
    if node is not None:
        ir = F.sos_chunk(node, ir).y
    for s in steps:
        ir = _apply(ir, f_baud_hz, m, s)
    pulse = R.boxcar_pulse(ir, m)
    if tx is not None and getattr(tx, "_per_tap", False):
        pulse = driver_pulse(pulse, m, tx.ffe_taps, tx.tx_ffe.skews_ui, main=main_tap(tx))
    elif tx is not None and tx.ffe_taps.size > 1:
        pulse = ffe(tx.ffe_taps, main_tap(tx), m, pulse)
    return ir, pulse


def _decay_samples(sos, tolerance) -> float:
    """The samples the slowest pole of some second-order sections takes to fall to ``tolerance``: ln(1 / tolerance) time
    constants, a pole of radius r decaying as r^n. Infinite for a pole on the unit circle or outside it."""
    radius = max((float(np.max(np.abs(np.roots(row[3:])))) for row in np.atleast_2d(np.asarray(sos, dtype=float)) if np.any(row[4:])),
                 default=0.0)
    if radius <= 0.0:
        return 0.0
    return math.inf if radius >= 1.0 else math.log(1.0 / tolerance) / -math.log(radius)


def _group_delay(step, f1, f_baud_hz, m) -> float:
    """A Filter's group delay toward DC in samples, from its phase over one step of ``f1``. A gain has none; a response that
    leads, 0."""
    try:
        h = np.asarray(step.block.linear(np.array([0.0, f1, 2.0 * f1])).h, dtype=complex)
    except (ValueError, TypeError, IndexError, ZeroDivisionError, FloatingPointError):
        return 0.0
    a, b = (h[0], h[1]) if abs(h[0]) > 0 else (h[1], h[2])
    if not (np.isfinite(a) and np.isfinite(b)) or abs(a) == 0 or abs(b) == 0:
        return 0.0
    return max(0.0, -float(np.angle(b * np.conj(a))) / (2.0 * np.pi * f1) * f_baud_hz * m)


def _delay_samples(step, f_baud_hz, m) -> float:
    """The delay of a Filter applied through H(f), in samples: its group delay toward DC, read on three frequencies low enough
    that a delay of the span's limit turns the phase by less than half a turn. A delay past 4 times the limit turns it further and
    reads short there: where two reads far lower in frequency (1 / 64 and 1 / 4096 of the step) agree within a quarter on a
    delay past twice the limit, the delay is theirs."""
    f1 = f_baud_hz / (8.0 * PULSE_SPAN_LIMIT_UI)
    fine = _group_delay(step, f1, f_baud_hz, m)
    low = [_group_delay(step, f1 / k, f_baud_hz, m) for k in (64.0, 4096.0)]
    if min(low) > 2 * PULSE_SPAN_LIMIT_UI * m and abs(low[0] - low[1]) <= 0.25 * max(low):
        return max(fine, low[0])
    return fine


def _reach(path, f_baud_hz, m, tolerance) -> tuple:
    """:func:`link_reach` in samples; the part of it that follows the FIRs whatever the path's other Filters are (one UI of hold
    and the Tx FFE's taps after its main one); and the part that is the delays of the Filters applied through H(f)."""
    steps = before_sampler(path)
    tx = transmitter(steps)
    own = float(m)
    if tx is not None and tx.ffe_taps.size > 1:
        own += (tx.ffe_taps.size - 1 - main_tap(tx)) * m
    decays = delay = 0.0
    if getattr(tx, "_per_tap", False):                       # a driver's FFE: a tap's skew
        own += math.ceil(float(np.max(np.abs(tx.tx_ffe.skews_ui))) * m)
    node = getattr(getattr(tx, "tx_ffe", None), "node_sos", None)
    if node is not None:                                     # and its output node's pole, a rational filter of the transmitter's
        decays += _decay_samples(node, _FOLLOWED * tolerance)
    for s in _applied(steps, path.kind != "THRU"):
        if _is_rational(s.stage):
            sections = _own_sections(s.block)
            sections = [sections] if sections is not None else [F.zpk_to_sos(z, f_baud_hz * m) for z in _zpks(s.stage)]
            decays += max(_decay_samples(sos, _FOLLOWED * tolerance) for sos in sections)
        else:
            delay += _delay_samples(s, f_baud_hz, m)
    return own + decays + delay, own, delay


def link_reach(path, f_baud_hz, m, *, tolerance: float = PULSE_TOLERANCE) -> float:
    """How far past its FIRs a path's response reaches before the sampler, in UI, from its blocks: the delay of each
    Filter applied through H(f) (a :class:`~linkelf.blocks.linear.SampleDelay`, a measured response's), ln(10 / ``tolerance``) times
    the slowest time constant of each rational Filter (of its sections as the pulse takes them, so a pole of radius r in z counts
    -1 / ln r samples), the Tx FFE's taps after its main one, and one UI for the hold. :func:`path_pulse` follows the response that
    far to find the span its pulse needs. Infinite for a rational Filter with a pole that does not decay.

    Examples
    --------
    A CTLE's shelf at f_b / 400 has a time constant of 400 / (2 pi) = 63.7 UI, and ln(1e4) of them are 586 UI (580 as the pulse's
    sections place the pole):

    >>> from linkelf.blocks import Ctle, CtleStage, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> shelf = Ctle("ctle", tb, CtleStage(2.5e9, 5e9, 1e10, -6.0), shelf=CtleStage(1e10 / 400, 1e10 / 400, np.inf, -6.0))
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), shelf, Sampler("sampler", tb, phase_samples=4))
    >>> round(link_reach(path_stages(link)[0], 1e10, 8))
    580
    """
    return _reach(path, f_baud_hz, m, tolerance)[0] / m


def _left(tail, m, scale) -> tuple:
    """The sum of the magnitudes of a tail's UI-spaced samples and the root of the sum of their squares, each at its worst phase,
    over ``scale``; and the sums from every UI on, for a search of where the tail falls within a tolerance."""
    if not tail.size or not scale:
        return 0.0, 0.0, np.zeros(1)
    rows = -(-tail.size // m)
    t = np.zeros(rows * m)
    t[: tail.size] = np.abs(tail)
    t = t.reshape(rows, m)
    after = np.cumsum(t[::-1], axis=0)[::-1].max(axis=1) / scale                # from each UI on, the worst phase's sum
    return float(after[0]), float(np.sqrt((t ** 2).sum(axis=0).max()) / scale), after


def _beyond(far, start, m, peak, tolerance) -> tuple:
    """What a response holds past where it was followed to, estimated from its decay there: the sum of the
    magnitudes of its UI-spaced samples and the root of the sum of their squares, at the worst phase, over ``peak``, as
    :func:`_left` gives them. The end of ``far[start:]`` (``start``: where the FIRs, the hold and the Tx FFE have ended, so
    that what follows is the other Filters' tails) is read in two halves: its last quarter, or its last 2 :data:`_DECAY_UI`
    where a quarter is shorter than that (all of a stretch no longer), so that no single UI says how the response decays. Sums
    S1 and then S2 fall by rho = S2 / S1 from one to the next, and what follows adds to S2 rho / (1 - rho), an exponential
    tail's sum exactly. A last stretch at rounding's level has nothing after it. One that does not fall (rho of 1 or more) says
    nothing of what follows: infinite where it holds more than a tenth of the tolerance, its own sum once more below that.

    A tail that falls as a power of time (a skin effect's, t^-1.5) falls ever more slowly than its last ratio says, and is read
    low: at 0.29 of what follows for t^-1.5 and 0.43 for t^-2, the windows a quarter of the time since it began, lower still for a
    stretch short against that time.

    ``far`` is the response alone: the end of the stretch a Tx FFE is applied over, where its taps before the main one read past
    that end (:func:`_ahead`), is cut off before this reads it."""
    ui = (far.size - start) // m
    w = max(ui // 8, min(_DECAY_UI, ui // 2)) * m
    if w <= 0 or not peak:
        return 0.0, 0.0
    s1, r1, _ = _left(far[far.size - 2 * w: far.size - w], m, peak)
    s2, r2, _ = _left(far[far.size - w:], m, peak)
    if s2 <= _FLOOR * tolerance:
        return 0.0, 0.0
    if s2 >= s1:
        return (math.inf, math.inf) if s2 > _FOLLOWED * tolerance else (s2, r2)
    rho = s2 / s1
    return s2 * rho / (1.0 - rho), r2 * rho / math.sqrt(1.0 - rho * rho)


def _spanned(path, f_baud_hz, m, *, length=None, lead=0, ffe=_on_pulse, span_ui=None, tolerance=PULSE_TOLERANCE) -> tuple:
    """:func:`path_pulse` with no warning: ``(impulse response, pulse, transmitter, PulseSpan)``."""
    steps = before_sampler(path)
    tx = transmitter(steps)
    aggressor = path.kind != "THRU"
    applied = _applied(steps, aggressor)
    firs = _firs(tx, steps, m, aggressor)
    base = np.r_[np.zeros(lead), firs] if lead else firs
    n0 = max(lead + max(firs.size, _MIN_UI * m), 0 if length is None else int(length))        # the FIRs' own span
    limit = n0 + PULSE_SPAN_LIMIT_UI * m
    if isinstance(span_ui, str):
        if span_ui not in ("firs", "link"):
            raise ValueError(f'span_ui is a number of UI, "link" (the link\'s own, as None), or "firs", not {span_ui!r}')
        rule, n = span_ui, n0
    elif span_ui is not None:
        if not float(span_ui) > 0:
            raise ValueError(f"span_ui is a number of UI above 0, not {span_ui!r}")
        rule, n = "given", max(lead + int(math.ceil(float(span_ui) * m - 1e-9)), 0 if length is None else int(length))
    else:
        rule, n = "link", n0
    # the response followed as far as the link's blocks say it reaches, and on while what lies past that, by its decay, is more
    # than a tenth of the tolerance, to a quarter past the limit: the same stretch whatever the span, so that a span found and
    # the same span given are measured on the same samples
    reach, own, delay = _reach(path, f_baud_hz, m, tolerance)
    cap = limit + _FOLLOW_ROOM_UI * m
    if applied:
        reach = max(reach, own + 2 * _DECAY_UI * m)        # room for a decay to be read past the FIRs, the hold and the Tx FFE
    end = int(min(cap, n0 + reach)) if math.isfinite(reach) else cap

    # the last UIs of a stretch, where the Tx FFE's taps before its main one read past the stretch's end (_ahead), are not the
    # response's: the stretch is formed that much longer and cut, so that neither the decay nor what a span leaves out is read there
    ahead = _ahead(tx, m)

    def followed(size):
        far_ir, far = _formed(base, size + ahead, applied, f_baud_hz, m, tx, ffe)
        if ahead:
            far_ir, far = far_ir[:size], far[:size]
        peak = float(np.max(np.abs(far)))
        return far_ir, far, peak, (_beyond(far, n0 + int(own), m, peak, tolerance) if applied else (0.0, 0.0))

    while True:
        far_ir, far, peak, more = followed(end)
        if more[0] <= _FOLLOWED * tolerance or end >= cap:
            break
        end = int(min(cap, 2 * end))
    if n > end:                                           # a span given past all that: followed to its end
        end = n
        far_ir, far, peak, more = followed(end)
    if lead + delay >= end:                               # the delays alone put the response past what was followed: none of it seen
        more = (math.inf, math.inf)
    if rule == "link":                                    # the shortest span, in whole UI from the FIRs' own, within the tolerance
        ok = np.flatnonzero(_left(far[n0:], m, peak)[2] + more[0] <= tolerance)
        n = min(n0 + int(ok[0]) * m if ok.size else end, limit, end)
    tail = far[n:]
    left_sum, left_rms, _ = _left(tail, m, peak)
    left_sum, left_rms = left_sum + more[0], float(np.hypot(left_rms, more[1]))
    if rule == "firs" or (n == n0 and left_sum <= tolerance):
        ir, pulse = _formed(base, n, applied, f_baud_hz, m, tx, ffe)       # formed over the span itself,, to the bit
    else:                                                 # cut from the response as followed: nothing past the span wraps into it
        ir, pulse = far_ir[:n].copy(), far[:n].copy()
    span = PulseSpan(span_ui=(n - lead) / m, rule=rule, followed_ui=(end - lead) / m, left_sum=left_sum, left_rms=left_rms,
                     limited=bool(more[0] > _FOLLOWED * tolerance or (rule == "link" and left_sum > tolerance)), tail=tail)
    return ir, pulse, tx, span


def _span_said(name, span, tolerance=PULSE_TOLERANCE, against="the pulse's peak") -> str:
    """What a span that leaves out too much says; empty for one within the tolerance, and for the FIRs' own span,
    which a sheet's link keeps as its sheet's run takes it, unless what lies past that span is as large as the pulse's own peak:
    a delay longer than the span, or a tail that long, of a response applied through its H(f), which folds back into the span
    it is formed over, so that the pulse formed is not the path's. Where what lies past it could not be measured (the response
    does not decay where it was followed to, or starts later than that) the text says that, and no figure."""
    if span.rule == "firs":
        if span.left_sum < 1.0:
            return ""
        folds = ("The pulse formed over such a span is not the path's (a rational filter's response is cut there, and one applied "
                 "through its H(f) folds back into a span it runs past): span_ui=None forms it over a span that follows the link")
        if math.isinf(span.left_sum):                     # not a figure: what lies past the span could not be measured
            return (f"{name}: its pulse is formed over its FIRs' own span, {span.span_ui:g} UI, and what the path's response holds "
                    f"past that is not known: where it was followed to, {span.followed_ui:g} UI, it does not decay, or it starts "
                    f"later than that. {folds}")
        return (f"{name}: its pulse is formed over its FIRs' own span, {span.span_ui:g} UI, and the path's response past that holds "
                f"{span.left_sum:.3g} of {against} in the sum of its UI-spaced samples, as much as the pulse itself: a delay longer "
                f"than the span, or a tail that long. {folds}")
    if span.left_sum <= tolerance:
        return ""
    if math.isinf(span.left_sum):                         # not a figure, here either
        return (f"{name}: its pulse is formed over {span.span_ui:g} UI and what the path's response holds past that is not known: where "
                f"it was followed to, {span.followed_ui:g} UI, it does not decay, or it starts later than that (the response has not "
                f"died out within the {PULSE_SPAN_LIMIT_UI} UI past its FIRs that a span takes, so interference, or the pulse itself, "
                "is left out). A corner that slow is a SlowCorner, whose wander a statistical run takes as noise; the time domain runs "
                "the filter, or a delay that long, itself")
    out = (f"{name}: its pulse is formed over {span.span_ui:g} UI and the path's response past that, followed to {span.followed_ui:g} UI, "
           f"holds {span.left_sum:.3g} of {against} in the sum of its UI-spaced samples (root sum of squares {span.left_rms:.3g}), "
           f"above {tolerance:g}, so interference is left out")
    if span.limited:
        more = "the figures add an estimate of what lies past where it was followed to, from its decay there"
        return out + (f" (the response has not died out within the {PULSE_SPAN_LIMIT_UI} UI past its FIRs that a span takes; {more}): "
                      "a corner that slow is a SlowCorner, whose wander a statistical run takes as noise; the time domain runs the "
                      "filter itself")
    return out + (": give a longer span_ui, or None for the span the link's blocks need" if span.rule == "given" else "")


def _outside_pulse(cursor, size, span=None) -> str:
    """What a sampling instant that is no sample of the pulse says: the sample and the pulse's length, and where the pulse was cut at
    the limit of a span, or at the FIRs' own, that this is why."""
    out = f"the sampling instant is sample {int(cursor)}, outside a pulse of {int(size)}"
    if span is None or int(cursor) < int(size):
        return out
    if span.limited and span.rule == "link":
        return out + (f": the pulse stops at the {PULSE_SPAN_LIMIT_UI} UI past its FIRs that a span takes at most (PULSE_SPAN_LIMIT_UI, "
                      "its PulseSpanWarning), and the link's delay puts the sampler later; take the delay out of the link, or run the "
                      "time domain, which follows any delay")
    if span.left_sum > PULSE_TOLERANCE:
        return out + (f": the pulse is formed over {span.span_ui:g} UI (span_ui) and the path's response runs on past that; "
                      "span_ui=None follows the link")
    return out


class _PathPulse(tuple):
    """What :func:`path_pulse` returns: the tuple ``(impulse response, pulse, transmitter)``, with the pulse's :class:`PulseSpan`
    as its attribute ``span``, so that what unpacks the three values is as it was."""

    def __new__(cls, ir, pulse, tx, span):
        self = super().__new__(cls, (ir, pulse, tx))
        self.span = span
        return self

    def __reduce__(self):                                  # pickled, copied and deep-copied with its span
        return _PathPulse, (self[0], self[1], self[2], self.span)


def path_pulse(path, f_baud_hz, m, *, length=None, lead=0, ffe=_on_pulse, span_ui=None) -> tuple:
    """A path's pulse before the sampler, by cost: FIRs, then rational and other filters, then the hold and the Tx FFE.

    **The span**. The pulse is formed over a span that follows the link. The path's FIRs convolved, at least 64
    UI, are its start. The response is then followed as far as the link's blocks say it reaches (:func:`link_reach`: the delays of
    Filters applied through H(f), ln(10 / tolerance) time constants of each rational Filter's slowest pole, the Tx FFE's taps
    after its main one), and on while what lies past, estimated from its decay over the last stretch followed, is more than a
    tenth of the tolerance, at most :data:`PULSE_SPAN_LIMIT_UI` and a quarter past the FIRs. The decay is the response's own, so
    a slow tail is measured alike whether its Filter is rational or applied through its H(f) (a measured response, an
    S-parameter section). The span is the shortest, in whole UI from the FIRs' own, past which the UI-spaced samples add, in
    magnitude at the worst phase and with that estimate, to at most :data:`PULSE_TOLERANCE` of the pulse's peak: a path whose
    FIRs' span already leaves out no more keeps it and its pulse, to the bit, and a slow tail or a delay lengthens it. A span
    given is taken as it is, and what it leaves out is measured on the same samples: the link's own span given back as a number
    is the same pulse with the same figures, and says nothing.

    A span longer than the FIRs' own is cut from the response as followed, so nothing past it folds back into the pulse. The
    FIRs' own span (``"firs"``, or a path within the tolerance there) is formed over that span itself, as before the decision:
    a response applied through H(f) that runs past it, a delay longer than the span among them, folds back into it there, and
    ``"firs"`` says nothing of what it leaves out (its :class:`PulseSpan` holds it) unless that is as large as the pulse's own
    peak, a delay longer than the span or a tail that long: the pulse formed is then not the path's, and it is said. The decay
    is read over 4 UI or more at a time, never a single UI, and never on the end of the stretch where a Tx FFE's taps before its
    main one read past it. The estimate is an exponential tail's; one that falls as t^-1.5 (a skin effect's) holds about 3 times
    more.

    Parameters
    ----------
    path : Path
    f_baud_hz : float
        Symbol rate in Hz.
    m : int
        Samples per UI.
    length : int, optional
        Pad the impulse response to at least this many samples.
    lead : int, default 0
        Zeros at the start, so that what an FFE's precursor taps put before the channel's first sample is not cut off.
    ffe : callable, optional
        ``ffe(taps, main, m, pulse)``: how the Tx FFE is applied. Its taps before the main one read past the end of the stretch it is
        applied over (zeros, or the response's start where it filters circularly): the response is followed over a stretch that
        much longer and cut, so that neither is read as its tail.
    span_ui : float, "link" or "firs", optional
        The pulse's span in UI, from the path's first sample (``lead`` comes on top of it). Default None, or ``"link"``: found from
        the link, as above. ``"firs"``: the FIRs' own length, at least 64 UI, with nothing followed into the pulse: the span a walk
        of a sheet's link keeps, since a sheet's run cuts its responses there.

    Returns
    -------
    tuple
        ``(impulse response, pulse, transmitter)``. The tuple's attribute ``span`` holds the
        :class:`PulseSpan`: the span used and what the path's response holds past it.

    Warns
    -----
    PulseSpanWarning
        A span given leaves out more than :data:`PULSE_TOLERANCE`; the response has not died out within the limit (its tail
        still decaying there, whatever the Filter, or not decaying at all); or the path's delays put it past all that was
        followed. ``"firs"`` says nothing of what it leaves out, which its :class:`PulseSpan` holds, unless that is as large as
        the pulse's peak (a delay longer than the span folds back into it) or is not known (the response does not decay where it
        was followed to, or starts later).

    Raises
    ------
    ValueError
        A ``span_ui`` that is not above 0, or a text other than ``"link"`` and ``"firs"``.

    Examples
    --------
    A CTLE's shelf at f_b / 400 settles over hundreds of UI. The FIRs' span, 64 UI here, leaves 1.7 % of the peak out, and the
    link's own span, 243 UI, leaves 0.1 % at most:

    >>> from linkelf.blocks import Ctle, CtleStage, Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> shelf = Ctle("ctle", tb, CtleStage(2.5e9, 5e9, 1e10, -6.0), shelf=CtleStage(1e10 / 400, 1e10 / 400, np.inf, -1.0))
    >>> path = path_stages(Link.chain(PamTransmitter("tx", tb, n_levels=2), shelf, Sampler("sampler", tb, phase_samples=4)))[0]
    >>> before = path_pulse(path, 1e10, 8, span_ui="firs").span
    >>> before.span_ui, round(before.left_sum, 3)
    (64.0, 0.017)
    >>> own = path_pulse(path, 1e10, 8).span
    >>> own.rule, own.span_ui, own.left_sum <= PULSE_TOLERANCE
    ('link', 243.0, True)
    """
    ir, pulse, tx, span = _spanned(path, f_baud_hz, m, length=length, lead=lead, ffe=ffe, span_ui=span_ui)
    said = _span_said(path.name, span)
    if said:
        warnings.warn(said, PulseSpanWarning, stacklevel=2)
    return _PathPulse(ir, pulse, tx, span)


def sampling_sample(sampler, tx, lead) -> int:
    """The sample of a walked pulse that a sampler takes: it counts from the transmitter's own start, which leads the pulse by its FFE's
    main tap, and its delay, and a pulse carries ``lead`` zeros. A phase between grid samples gives the nearest
    (:func:`sampling_instant` gives the fraction too)."""
    return int(round(float(sampler.phase_samples))) - main_tap(tx) * sampler.timebase.samples_per_ui - int(tx.delay_samples) + lead


def sampling_instant(sampler, tx, lead) -> tuple[int, float]:
    """The instant of a walked pulse that a sampler takes: :func:`sampling_sample`, the grid sample nearest its phase, and the
    fraction, where the phase lies from it, in samples, in [-1/2, 1/2] (a setting carries the instant).

    Examples
    --------
    >>> from linkelf.blocks import PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> sampling_instant(Sampler("s", tb, phase_samples=12.25), PamTransmitter("tx", tb), 0)      # less the hold's delay, 4 samples
    (8, 0.25)
    >>> sampling_instant(Sampler("s", tb, phase_samples=12.75), PamTransmitter("tx", tb), 0)
    (9, -0.25)
    """
    phase = float(sampler.phase_samples)
    return sampling_sample(sampler, tx, lead), phase - round(phase)


def lead_of(tx, rxffe, m) -> int:
    """The zeros a pulse needs for the FFEs' precursors."""
    return (main_tap(tx) + (0 if rxffe is None else int(rxffe.cursor))) * m


def analog_response(steps, f) -> np.ndarray:
    """The response of Filters on ``f``: the analytical form of a rational one, the model's, and the block's for any other."""
    h = np.ones(f.size, dtype=complex)
    for s in pulse_filters(steps):
        if _is_rational(s.stage):
            h = h * np.prod([zpk_response(f, z) for z in _zpks(s.stage)], axis=0)
        else:
            h = h * s.block.linear(f).h
    return h


def rational_response(steps, f) -> np.ndarray:
    """The analytical response of the rational Filters alone."""
    h = np.ones(f.size, dtype=complex)
    for s in pulse_filters(steps):
        if _is_rational(s.stage):
            for z in _zpks(s.stage):
                h = zpk_response(f, z) * h
    return h


def _voltage_sources(path) -> list:
    """Voltage noise on a path: (index in the path, source) for what is not the transmitter's per-UI noise. A block that declares noise for
    its own code to draw holds it referred to its output, so that noise joins after the block's Filter. A transmitter's driver built from
    its circuit has an analog noise at its output, which joins after the transmitter's own Filter."""
    out = []
    for i, step in enumerate(path.steps):
        if isinstance(step.stage, Source) and step.stage.what == "noise" and "symbols" not in step.block.input_kinds:
            voltage = [d for d in step.stage.declares if getattr(d, "quantity", None) == "voltage"]
            if all(hasattr(d, "spectrum") for d in voltage):
                out += [(i, d) for d in voltage]
            else:
                realized = step.block._noise if hasattr(step.block, "_noise") else step.block.noise        # worked out, or given
                out += [(i + 1, d) for d in realized]
        elif isinstance(step.stage, Filter) and callable(getattr(step.block, "driver_noise_source", None)):
            d = step.block.driver_noise_source()
            if d is not None and (i, d.source_id) not in [(j, e.source_id) for j, e in out]:
                out.append((i, d))
    return out


def _coherence_of(block) -> np.ndarray | None:
    """A noise adder's coherence between its sources (:class:`~linkelf.blocks.noise.NoiseAdder`), None when they are independent."""
    c = getattr(block, "coherence", None)
    return None if c is None else np.asarray(c, dtype=float)


def _coherent_psd(spectra, coherence, f) -> np.ndarray:
    """The density of a sum of Gaussian sources whose white inputs are correlated, on ``f``: sum_ij C_ij sqrt(S_i(f) S_j(f)).

    The time domain makes each source from the white inputs ``coherence`` correlates, each shaped by its own zero-phase filter of
    magnitude sqrt(S_i) (:func:`~linkelf.core.noise.streams.correlated_noise_new`), so the cross density of sources i and j is
    C_ij sqrt(S_i S_j) and their sum's density is the sum of every cross density. Independent sources (the identity)
    give the sum of the densities; two of one density fully correlated four times it, anticorrelated none.

    Parameters
    ----------
    spectra : sequence of (f_hz, psd)
        Each source's one-sided density, read on ``f`` linearly and 0 beyond its last frequency.
    coherence : array_like
        One row per source, as the noise adder holds it.
    f : numpy.ndarray
        Frequencies in Hz.

    Returns
    -------
    numpy.ndarray
        One-sided density in V^2/Hz.

    Examples
    --------
    >>> f = np.array([0.0, 1e9])
    >>> one = (f, np.array([1e-12, 1e-12]))
    >>> [(_coherent_psd([one, one], c, f) / 1e-12).round(12).tolist() for c in ([[1.0, 1.0], [1.0, 1.0]], [[1.0, -1.0], [-1.0, 1.0]])]
    [[4.0, 4.0], [0.0, 0.0]]
    """
    root = np.sqrt(np.array([np.maximum(np.interp(f, fs, s, right=0.0), 0.0) for fs, s in spectra]))
    return np.maximum(np.einsum("if,ij,jf->f", root, np.asarray(coherence, dtype=float), root), 0.0)


def carried_psd(path, f) -> tuple:
    """The sources of a path on ``f``, each through what follows it to the sampler; and the variance of per-UI sources at the slicer.

    The sources of a noise adder that correlates them (its ``coherence``) join as one density, :func:`_coherent_psd`'s, as the time
    domain draws them; independent sources add.

    Parameters
    ----------
    path : Path
    f : numpy.ndarray
        Frequencies in Hz.

    Returns
    -------
    tuple
        ``(one-sided density in V^2/Hz, variance in V^2)``.
    """
    total = np.zeros(f.size)
    at_slicer = 0.0
    n_steps = len(before_sampler(path))
    sources = _voltage_sources(path)
    done = set()
    for i, d in sources:
        coherence = _coherence_of(path.steps[i].block)
        at_samples = path.steps[i].block.input_kinds == frozenset({"samples"}) or i >= n_steps
        if coherence is not None:                       # a noise adder's correlated sources, as one density
            if i in done:
                continue
            done.add(i)
            spectra = [(e.spectrum.f_hz, e.spectrum.psd) for j, e in sources if j == i]
            if at_samples:
                grid = np.unique(np.concatenate([np.asarray(fs, dtype=float) for fs, _ in spectra]))
                at_slicer += float(np.trapezoid(_coherent_psd(spectra, coherence, grid), grid))
            else:
                total = total + _coherent_psd(spectra, coherence, f) * np.abs(analog_response(path.steps[i + 1: n_steps], f)) ** 2
            continue
        if d.spectrum is None:
            at_slicer += float(d.distribution.std_v) ** 2 if hasattr(d.distribution, "std_v") else 0.0
            continue
        s = np.interp(f, d.spectrum.f_hz, d.spectrum.psd, right=0.0)
        if at_samples:
            at_slicer += float(np.trapezoid(d.spectrum.psd, d.spectrum.f_hz))
            continue
        total = total + s * np.abs(analog_response(path.steps[i + 1: n_steps], f)) ** 2
    return total, at_slicer


def jitter_levels(path) -> tuple:
    """RJ and dual-Dirac levels on a path's clocks, in UI: both add over the transmitter and the sampler."""
    rj2 = dd = 0.0
    for step in path.steps:
        if hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision)) and step.stage.name in ("tx jitter", "sample"):
            rj2 += float(step.block.jitter_rj_ui) ** 2
            dd += float(step.block.jitter_dd_ui)
    return float(np.sqrt(rj2)), dd


def _clock_blocks(path) -> list:
    """The blocks of a path's clocks, the transmitter and the sampler, read where :func:`jitter_levels` reads them."""
    return [step.block for step in path.steps if hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision))
            and step.stage.name in ("tx jitter", "sample")]


def clock_spectra(path) -> tuple:
    """The timing sources a path's clocks list in ``jitter_sources`` (a phase-noise profile's, say), the transmitter's and the
    sampler's, in path order. A table that runs past half the symbol rate is given folded into 0 to f_b / 2
    (:func:`~linkelf.core.noise.jitter.fold_to_band`, the band rule), as the time domain's generators fold it, so
    the jitter per UI keeps the whole table's variance; every other source is given as it is.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> pll = NoiseSource.timing("pll", f_hz=[0.0, 5e9], psd_ui2_per_hz=[1e-14, 1e-14])
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("smp", tb, phase_samples=4, jitter_sources=(pll,)))
    >>> [s.source_id for s in clock_spectra(path_stages(link)[0])]
    ['pll']
    """
    return tuple(_in_band(src, block) for block in _clock_blocks(path) for src in getattr(block, "jitter_sources", ()))


def _in_band(source, block):
    """A clock's timing source with its table folded into 0 to f_b / 2 where it runs past it (the band rule)."""
    spectrum = getattr(source, "spectrum", None)
    tb = getattr(block, "timebase", None)
    if spectrum is None or tb is None or not past_band(np.asarray(spectrum.f_hz)[-1], 0.5 / tb.ui_s):
        return source
    f, s = fold_to_band(spectrum.f_hz, spectrum.psd, 0.5 / tb.ui_s)
    return dataclasses.replace(source, spectrum=dataclasses.replace(spectrum, f_hz=f, psd=s))


def _clock_tone_list(path) -> list:
    """Every tone of a path's clocks as ``(amplitude_ui, f_hz, phase_rad or None, at_the_sampler)``, in path order."""
    return [(float(t[0]), float(t[1]), float(t[2]) if len(t) > 2 else None, step.stage.name == "sample")
            for step in path.steps if hasattr(step.block, "jitter_rj_ui") and isinstance(step.stage, (Source, Decision))
            and step.stage.name in ("tx jitter", "sample")
            for lv in getattr(step.block, "jitter_extra", ()) if isinstance(lv, PeriodicJitter) for t in lv.tones]


def _phased_frequencies(tones) -> tuple:
    """The frequencies at which both clocks hold a tone, split by whether every tone there gives its phase."""
    both = {f for _, f, _, s in tones if s} & {f for _, f, _, s in tones if not s}
    phased = {f for f in both if all(ph is not None for _, g, ph, _ in tones if g == f)}
    return phased, both - phased


def clock_tones(path) -> tuple:
    """The tones ``(amplitude_ui, f_hz)`` of the periodic jitter levels a path's clocks hold in ``jitter_extra``, in path order.

    The eye sees the sampler's timing less the transmitter's (each clock's tone drawn on its own UIs, the sampler's UI k the one that
    reads symbol k, as a time-domain run draws them). So where the transmitter and the sampler both hold a tone at one frequency and
    every tone there gives its phase, they are one tone of the relative timing, sum A_s e^(j phi_s) - sum A_tx e^(j phi_tx), given once
    at that frequency's first place: a tone common to both clocks in phase cancels. Where a phase is not
    given, each tone is given as it is, and a walk takes them at the sum of their peaks, the bound
    (:func:`~linkelf.engines.statistical.walk.clock_jitter` says so).

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter, Sampler
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> tx = PamTransmitter("tx", tb, n_levels=2, jitter_extra=(PeriodicJitter(((0.01, 1e6), (0.02, 3e6, 0.5))),))
    >>> clock_tones(path_stages(Link.chain(tx, Sampler("smp", tb, phase_samples=4)))[0])
    ((0.01, 1000000.0), (0.02, 3000000.0))

    The same tone on both clocks, in phase, cancels; a quarter turn apart it is sqrt(2) of either:

    >>> smp = Sampler("smp", tb, phase_samples=4, jitter_extra=(PeriodicJitter(((0.02, 3e6, 0.5 + np.pi / 2),)),))
    >>> [(round(a, 6), f) for a, f in clock_tones(path_stages(Link.chain(tx, smp))[0])]
    [(0.01, 1000000.0), (0.028284, 3000000.0)]
    """
    tones = _clock_tone_list(path)
    phased, _ = _phased_frequencies(tones)
    out, done = [], set()
    for a, f, _, _ in tones:
        if f not in phased:
            out.append((a, f))
        elif f not in done:
            z = sum((1 if s else -1) * b * np.exp(1j * ph) for b, g, ph, s in tones if g == f)
            out.append((float(abs(z)), f))
            done.add(f)
    return tuple(out)


def receiver_spectrum(path, num_ui, m, f_b) -> np.ndarray:
    """A path's carried sources at the UI rate: Eq. (178A-19) for what the blocks declare. A density is one-sided on a block and two-sided here."""
    psd, slicer = carried_psd(path, np.arange(num_ui * m // 2 + 1) * f_b / num_ui)
    return SLN.fold_to_ui_rate(psd / 2, num_ui, m) + slicer / f_b


def tx_spectrum(tx, tx_pulse, phase, num_ui, m, f_b, *, rms_v=None) -> np.ndarray:
    """The transmitter's noise per symbol through its pulse at the cursor's phase, at the UI rate. ``rms_v``: the noise per symbol
    (default the transmitter's Tx noise; a walk adds its DAC's quantization noise)."""
    rms = (0.0 if tx is None else float(tx.tx_noise_rms_v)) if rms_v is None else float(rms_v)
    if not rms:
        return np.zeros(num_ui)
    samples = np.zeros(num_ui)
    taken = tx_pulse[phase::m][:num_ui] / tx.amplitude_v
    samples[: taken.size] = taken
    return SLN.response_psd(samples, rms ** 2, f_b)


def tap_jitter_autocorrelation_v2(tx, tx_pulse, phase, m) -> np.ndarray | None:
    """A driver's FFE's own tap jitter at the decisions (:class:`~linkelf.blocks.analog.DriverFfe`): the
    autocorrelation over UI lags of the voltage it puts there, V^2, each tap's
    (:func:`~linkelf.core.signal.ams.driver_ffe.tap_jitter_autocorrelation`, its moves as the transmitter's hold makes them, from the
    transmitter's pulse with no Tx FFE, ``tx_pulse``, at the tap's skew) times its weight squared, the taps' added (independent).
    None with none."""
    if tx is None or not getattr(tx, "_tap_jitter_v2", 0.0):
        return None
    f = tx.tx_ffe
    mode = getattr(tx, "jitter_mode", "edge")
    one = np.asarray(tx_pulse, dtype=float) / tx.amplitude_v
    unit = step_response(one, m) if mode == "edge" else one
    levels = np.asarray(tx.mapper.levels_v, dtype=float)
    total = np.zeros(1)
    for c, sig, d in zip(tx.ffe_taps, f.jitters_ui, f.skews_ui):
        if c and sig:
            r = float(c) ** 2 * tap_jitter_autocorrelation(unit, phase, m, float(d) * m, float(sig) * m, mode=mode,
                                                           level_var=float(np.var(levels)), level_mean=float(np.mean(levels)))
            total = np.r_[total, np.zeros(max(0, r.size - total.size))]
            total[: r.size] += r
    return total


def tap_jitter_rms_v(tx, tx_pulse, phase, m) -> float:
    """The RMS voltage a driver's FFE's own tap jitter puts at a decision (:func:`tap_jitter_autocorrelation_v2`); 0 with none."""
    r = tap_jitter_autocorrelation_v2(tx, tx_pulse, phase, m)
    return 0.0 if r is None else float(np.sqrt(max(float(r[0]), 0.0)))


def tap_jitter_spectrum(tx, tx_pulse, phase, num_ui, m, f_b) -> np.ndarray | float:
    """A driver's FFE's own tap jitter at the UI rate, as :func:`tx_spectrum` gives the transmitter's noise
    (:func:`tap_jitter_autocorrelation_v2` as a density, :func:`~linkelf.core.signal.ams.driver_ffe.tap_jitter_psd`); 0 with none."""
    r = tap_jitter_autocorrelation_v2(tx, tx_pulse, phase, m)
    return 0 if r is None else tap_jitter_psd(r, num_ui, f_b)


def noise_spectra(link, *, num_ui: int = 2 ** 12, span_ui="firs") -> NoiseSpectra:
    """The noise of a link at its sampler, from the sources its blocks declare, before an Rx FFE.

    Parameters
    ----------
    link : Link
    num_ui : int, default 4096
        UIs of the spectra.
    span_ui : float, "firs" or "link", default "firs"
        The span of the pulses the transmitter's noise, the jitter and the crosstalk are read through, as :func:`path_pulse` takes it.
        Default: each path's FIRs' own length, at least 64 UI, so that the spectra a taps'
        solve reads do not move (they take the pulse's slope and its samples' squares, where a slow tail counts little). ``"link"``
        (or None): the span each path's blocks need; a number: that many UI.

    Returns
    -------
    NoiseSpectra

    Warns
    -----
    PulseSpanWarning
        As :func:`path_pulse`, per path, for a span given or the link's own.

    Raises
    ------
    ValueError
        A link with no sampler, or a sampling instant outside the pulse.
    NotImplementedError
        A transfer curve.

    Examples
    --------
    White noise of 10 mV RMS at the slicer, on a link with no other source:

    >>> from linkelf.blocks import Link, NoiseAdder, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> f = np.linspace(0.0, 5e9, 9)
    >>> white = NoiseSource.voltage("n", f_hz=f, psd_v2_per_hz=np.full(9, 1e-4 / 5e9))
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), Sampler("sampler", tb, phase_samples=4), NoiseAdder("n", (white,), tb))
    >>> s = noise_spectra(link, num_ui=8)
    >>> s.total.round(16).tolist() == [1e-14] * 8
    True
    """
    link = link.with_sections() if hasattr(link, "with_sections") else link
    paths = path_stages(link)
    sampler = next((s.block for s in paths[0].steps if is_sampler(s)), None)
    if sampler is None:
        raise ValueError("a link needs a sampler to reach a decision")
    m, f_b = int(sampler.timebase.samples_per_ui), 1 / sampler.timebase.ui_s
    receiver = receiver_spectrum(paths[0], num_ui, m, f_b)
    tx = transmitter(before_sampler(paths[0]))
    none = np.zeros(num_ui)
    if tx is None:
        return NoiseSpectra(receiver, none, none, none, f_b)
    lead = lead_of(tx, rx_ffe(after_sampler(paths[0])), m)
    walked = [path_pulse(p, f_b, m, lead=lead, span_ui=span_ui) for p in paths]
    ir, pulse = walked[0][:2]
    cursor = sampling_sample(sampler, tx, lead)
    if not 0 <= cursor < pulse.size:
        raise ValueError(_outside_pulse(cursor, pulse.size, walked[0].span))
    power = pam_power(int(tx.n_levels))
    rj_ui, dd_ui = jitter_levels(paths[0])
    spectra, tones = clock_spectra(paths[0]), clock_tones(paths[0])
    if spectra or tones:                                   # a clock's spectra add to RJ, its tones to the dual-Dirac bound; no loop here
        variance = sum(spectrum_variance(s.spectrum.f_hz, s.spectrum.psd, 0.0, f_b / 2) for s in spectra if s.spectrum is not None)
        rj_ui, dd_ui = float(np.sqrt(rj_ui ** 2 + variance)), dd_ui + sum(abs(a) for a, _ in tones)
    jitter = JV.jitter_to_voltage_psd(JV.jitter_response(pulse, cursor, m, num_ui), np.hypot(dd_ui, rj_ui), power, f_b)
    crosstalk = none
    for w in walked[1:]:
        crosstalk = crosstalk + SLN.xtalk_psd(w[1], m, num_ui, power, f_b).psd_v2_per_hz
    tx_pulse = R.boxcar_pulse(ir, m)
    transmitted = tx_spectrum(tx, tx_pulse, cursor % m, num_ui, m, f_b) + tap_jitter_spectrum(tx, tx_pulse, cursor % m, num_ui, m, f_b)
    return NoiseSpectra(receiver, transmitted, crosstalk, jitter, f_b)


def noise_autocorrelation(link, *, n_lags: int, num_ui: int = 2 ** 12, span_ui="firs") -> np.ndarray:
    """The noise autocorrelation at a link's sampler, in V^2 at UI lags 0, 1, ...: what an open-loop solve of its taps needs.

    Parameters
    ----------
    link : Link
    n_lags : int
        At least the Rx FFE's length.
    num_ui : int, default 4096
        UIs of the spectra, as for :func:`noise_spectra`.
    span_ui : float, "firs" or "link", default "firs"
        The pulses' span, as for :func:`noise_spectra`.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> from linkelf.blocks import Link, NoiseAdder, PamTransmitter, Sampler
    >>> from linkelf.core.types import NoiseSource, TimeBase
    >>> tb = TimeBase(ui_s=1e-10, samples_per_ui=8)
    >>> f = np.linspace(0.0, 4e10, 9)
    >>> white = NoiseSource.voltage("n", f_hz=f, psd_v2_per_hz=np.full(9, 1e-14))
    >>> link = Link.chain(PamTransmitter("tx", tb, n_levels=2), NoiseAdder("n", (white,), tb), Sampler("sampler", tb, phase_samples=4))
    >>> r = noise_autocorrelation(link, n_lags=3)
    >>> round(float(r[0] / (1e-14 * 4e10)), 3), abs(float(r[1] / r[0])) < 1e-6
    (1.0, True)
    """
    s = noise_spectra(link, num_ui=num_ui, span_ui=span_ui)
    return E.psd_to_autocorr(s.total, s.f_baud_hz)[: int(n_lags)]
