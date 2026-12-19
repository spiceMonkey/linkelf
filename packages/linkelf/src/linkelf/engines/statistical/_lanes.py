"""Interleaved converters in a walk: the link read at each lane's own decision (private).

Lanes that differ make a link periodic. A receiver's M_r lanes take the samples in turn, each with its own gain g, offset o, timing
skew tau and track response h; a transmitter's M_t lanes send the symbols in turn. The decision on sample s then repeats every
P = lcm(M_t, M_r) UIs, and at each of these P phases the link is an ordinary one, whose equalized pulse and shift are

    c(j) = sum_i w_i g_l p_k(t_i - j T + tau_l),    l = (s + rho - i) mod M_r,    k = j mod M_t,
    v    = sum_i w_i (g_l x(t_i + tau_l) + o_l),

over the Rx FFE's taps w_i (rho its cursor), each tap's sample through the lane that took it, at that lane's instant: p_k the pulse of a
symbol sent by lane k and x the waveform the transmitter's offsets leave, periodic in M_t UIs (:class:`TxLanes`). The walk's PDF, and so
its margin, and its error ratio are the means over the phases.

What is common to the phases is the slicer's and the DFE's: one set of levels and one set of feedback taps for every symbol, the **mean
link's** (the mean over the lanes of each path's pulse). A phase whose main cursor differs from the mean link's moves each level by the
difference times the level, and its interference holds that term; a shift moves every level alike, towards one threshold and away
from the other, so the PDF, which the margin reads on one side, holds it with either sign, as the two signs of a symbol see it. The
mean of the shifts stays in, as a slicer with fixed thresholds sees it.

**Noise.** The noise ahead of the sampler reaches each tap through its lane's gain, instant and track response: its variance at a phase is
the sum over the taps' pairs of its autocorrelation between their two instants (:func:`tap_noise`). The noise of the ADC after the lanes'
gains (its quantization) goes through the FFE's own taps.

**Jitter.** Each clock's jitter goes through its own kernel (:mod:`~linkelf.engines.statistical._jitter_kernels`) with the phase's
taps w_i g_l, each tap's sample moved about its own lane's instant. The pulse it moves is the mean over the transmitter's lanes and over
the track responses: what those change of a jittered sample is left out (second order).

With no lanes, or lanes all equal, nothing here runs: the walk is the plain one, to the bit."""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from scipy.signal import freqz, lfilter
from scipy.special import ndtr

from linkelf.core.analysis.jitter_to_voltage import _read, pdf_mixture
from linkelf.core.noise.jitter import LaneSkew
from linkelf.core.operators import distributions as P
from linkelf.core.signal.ams.sampler import track_coefficients
from linkelf.engines.statistical.records import Rec

__all__ = ["RxLanes", "TxLanes", "Taps", "transmitter_lanes", "LanePlan", "lane_plan", "mean_pulse", "without_gain_and_skew",
           "lane_mixture", "lane_error_ratio", "tap_noise", "lane_notes", "skew_lead_ui", "skews"]

#: UIs of the noise's frequency grid a phase's noise is integrated on: what the lanes change of it is smooth over a few taps' span
NOISE_UI = 256


class RxLanes(NamedTuple):
    """A receiver's lanes, the sample s taken by lane s mod M: each one's ``gains``, ``offsets_v`` (at the ADC's input), ``skew_ui``
    (positive: later) and ``track_hz``, its track bandwidth (a one-pole response; empty: none)."""

    gains: np.ndarray
    offsets_v: np.ndarray
    skew_ui: np.ndarray
    track_hz: tuple = ()

    @property
    def size(self) -> int:
        return int(np.size(self.gains))


class TxLanes(NamedTuple):
    """A transmitter's lanes at the sampler's input, full rate, M samples per UI.

    ``pulses``: one through pulse per lane, of the size and on the samples of the walk's own (its lead included), ``pulses[k]`` the
    response to a symbol j with j mod M_t = k. ``offset_wave_v``: the waveform the lanes' offsets leave there, periodic in M_t UIs, its
    sample t the one t samples after symbol 0's start, as a pulse's sample t + lead is; empty where they leave none."""

    pulses: tuple
    offset_wave_v: np.ndarray = np.zeros(0)


class Taps(NamedTuple):
    """An Rx FFE as a walk's functions read one: its ``taps`` and its ``cursor``; at one phase of the lanes also how late each tap's
    sample is taken, UI (``late_ui``; empty: none)."""

    taps: np.ndarray
    cursor: int
    late_ui: np.ndarray = np.zeros(0)

    def on_pulse(self, pulse, m, interp) -> np.ndarray:
        """The pulse after the FFE, each tap's sample at its own instant."""
        p = np.asarray(pulse, dtype=float)
        late = self.late_ui if np.size(self.late_ui) else np.zeros(np.size(self.taps))
        t = np.arange(p.size, dtype=float)
        return sum(w * _read(p, t + (self.cursor - i + d) * m, interp) for i, (w, d) in enumerate(zip(self.taps, late)))


class LanePlan(NamedTuple):
    """The lanes of a link: its receiver's (:class:`RxLanes`) and its transmitter's (:class:`TxLanes` or None), never both ideal."""

    rx: RxLanes
    tx: TxLanes | None

    @property
    def period(self) -> int:
        """P, the decision phases."""
        return math.lcm(self.rx.size, 1 if self.tx is None else len(self.tx.pulses))


def _at(response, at) -> np.ndarray:
    """A sampled response at any instants, linearly between samples, as the transmitter's hold places an offset between two samples
    (:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_chunk`): 0 before its first sample, its last value from there on."""
    i = np.floor(at).astype(np.int64)
    padded = np.r_[0.0, response]
    return ((1.0 - (at - i)) * padded[np.clip(i + 1, 0, response.size)] + (at - i) * padded[np.clip(i + 2, 0, response.size)])


def _one_ui_sent(tx, one_ui, skew_ui, m, size) -> list:
    """What one UI of the transmitter's output held at 1 gives over ``size`` samples, for each lane it is sent by: the whole pulse moved
    by the lane's offset in pulse mode; in edge mode its leading edge by that lane's and its trailing edge by the next lane's."""
    u, n = np.arange(size, dtype=float), len(skew_ui)
    if tx.jitter_mode == "pulse":
        r = np.r_[one_ui, 0.0]
        return [_at(r, u - t * m) for t in skew_ui]
    uis = -(-one_ui.size // m)
    steps = np.cumsum(np.r_[one_ui, np.zeros(uis * m - one_ui.size)].reshape(uis, m), axis=0)
    step = np.r_[steps.ravel(), np.tile(steps[-1], max(0, -(-size // m) - uis) + 2)]      # settled, each phase of the UI its own sum
    return [_at(step, u - skew_ui[k] * m) - _at(step, u - (1.0 + skew_ui[(k + 1) % n]) * m) for k in range(n)]


def transmitter_lanes(tx, one_ui, pulse, lead, m) -> TxLanes | None:
    """The transmitter's lanes as the walk reads them, None where it has none to take: no DAC error, no skew.

    A DAC of M lanes gives UI u of the Tx FFE's output through lane u mod M, d_u = g_u y_u + o_u
    (:class:`~linkelf.core.signal.ams.converter.ConverterErrors`), and its clock launches it tau_u late
    (:class:`~linkelf.core.noise.jitter.LaneSkew`). The FFE comes before the DAC, so a symbol's taps leave through different lanes: the
    pulse of symbol j is sum_i c_i g_(j+i) w_(j+i), w_u what UI u's unit output gives (:func:`_one_ui_sent`), read as the hold places it
    and not expanded. Where the offsets move each symbol ahead of the FFE (``jitter_point="symbol"``) its whole pulse moves by its own
    lane's. A part whose lanes are all alike but not ideal, a common gain or offset, is one lane.

    Parameters
    ----------
    tx : PamTransmitter
    one_ui : numpy.ndarray
        The response at the sampler's input to one UI of the transmitter's output at its amplitude ``amplitude_v`` (no Tx FFE).
    pulse : numpy.ndarray
        The through pulse, the Tx FFE in it, lined up with the FFE's main tap.
    lead : int
        The samples ahead of symbol 0's start in both.
    m : int

    Returns
    -------
    TxLanes or None
        Over P = lcm(DAC lanes, skew lanes) UIs. Symbol j is the j-th sent, its main tap in UI j + main.
    """
    if tx is None or getattr(tx, "disabled", False):
        return None
    dac = tx.dac if getattr(tx, "dac_on", False) and tx.dac.has_errors else None
    skews = [np.asarray(lv.values_ui) for lv in getattr(tx, "jitter_extra", ()) if isinstance(lv, LaneSkew) and any(lv.values_ui)]
    gain, offset = (np.ones(1), np.zeros(1)) if dac is None else (dac.errors.gains, dac.lane_offsets_v)
    if not skews and not np.any(offset) and np.all(gain == 1.0):
        return None
    if np.ptp(gain) == 0 and np.ptp(offset) == 0:
        gain, offset = gain[:1], offset[:1]
    n = math.lcm(gain.size, *(s.size for s in skews))
    gain, offset, taps, size = np.resize(gain, n), np.resize(offset, n), np.asarray(tx.ffe_taps, dtype=float), np.size(pulse)
    reach = float(tx.max_offset_ui)
    skew = np.clip(np.sum([np.resize(s, n) for s in skews], axis=0), -reach, reach) if skews else np.zeros(n)
    pulse, one_ui, main = np.asarray(pulse, dtype=float), np.asarray(one_ui, dtype=float), int(np.argmax(np.abs(tx.ffe_taps)))
    if skews and tx.jitter_point == "symbol" and taps.size > 1:                  # the symbol moved, then filtered: no DAC there
        return TxLanes(tuple(_one_ui_sent(tx, pulse, skew, m, size)))
    sent = _one_ui_sent(tx, one_ui, skew, m, size + taps.size * m)
    pulses = []
    for j in range(n):
        p = np.zeros(size)
        for i, c in enumerate(taps):                                             # tap i leaves i - main UIs after the main tap
            u, late = (j + i) % n, (i - main) * m
            q = c * gain[u] * sent[u]
            p += np.r_[np.zeros(late), q[: size - late]] if late >= 0 else q[-late: size - late]
        pulses.append(p)
    wave = np.zeros(0)
    if np.any(offset):
        wave = np.zeros(n * m)
        for u in range(n):                                                       # UI u starts (u - main) UIs after symbol 0's
            at = np.arange(sent[u].size) - lead + (u - main) * m
            wave += np.bincount(at % wave.size, offset[u] / float(tx.amplitude_v) * sent[u], minlength=wave.size)
    return TxLanes(tuple(pulses), wave)


def skew_lead_ui(tx, rx, m) -> int:
    """The whole UIs a walk's grid needs ahead of what :func:`~linkelf.blocks.paths.lead_of` gives where lanes are skewed, 0 where none
    are: a symbol sent early, or a sample taken late, brings the symbols after the decided one into it, as far as the two reach together
    (and the two samples an interpolation reads past the instant)."""
    reach = max((-v for x in getattr(tx, "jitter_extra", ()) if isinstance(x, LaneSkew) for v in x.values_ui), default=0.0)
    late = float(np.max(rx.skew_ui)) if rx is not None else 0.0
    return int(math.ceil(max(reach, 0.0) + max(late, 0.0) + 2 / m)) if reach > 0 or late > 0 else 0


def skews(block) -> bool:
    """Whether a transmitter's or a sampler's jitter levels hold lanes' skew."""
    return any(isinstance(x, LaneSkew) and any(x.values_ui) for x in getattr(block, "jitter_extra", ()))


def lane_notes(plan, cdr, sampler) -> list:
    """What a walk over lanes says in its warnings."""
    out, reach, most = [], float(np.max(np.abs(plan.rx.skew_ui))), float(getattr(sampler, "max_offset_ui", math.inf))
    if reach > most and not getattr(sampler, "offset_wrap", False):
        out = [f"{sampler.name}: a lane's skew of {reach:.3g} UI is past max_offset_ui = {most:g}: the walk reads the lane at its skew, "
               "and the time domain clips it there; raise max_offset_ui"]
    if cdr is None:
        return out
    return out + [f"{cdr.name}: the loop's lock and its jitter are the mean link's over the {plan.period} phases of the interleaved "
                  "lanes; the pattern the lanes' errors leave at its detector, which repeats far above the loop's bandwidth, is not in them"]


def lane_plan(rx, tx) -> LanePlan | None:
    """The plan of a receiver's and a transmitter's lanes, None where neither has any that differ."""
    if rx is None and tx is None:
        return None
    return LanePlan(RxLanes(np.ones(1), np.zeros(1), np.zeros(1)) if rx is None else rx, tx)


def _tracked(x, rx, lane, m, f_b):
    """A waveform or pulse through one lane's track response, as the sampler's own."""
    return lfilter(*track_coefficients(rx.track_hz[lane], m * f_b), x) if rx.track_hz else x


def mean_pulse(plan, pulse, m, f_b, interp, *, through=False) -> np.ndarray:
    """A path's pulse averaged over the lanes: the mean link's."""
    rx = plan.rx
    given = (pulse,) if plan.tx is None or not through else plan.tx.pulses
    t = np.arange(np.size(pulse), dtype=float)
    out = np.zeros(t.size)
    for p in given:
        for l in range(rx.size):
            q = _tracked(np.asarray(p, dtype=float), rx, l, m, f_b)
            out += rx.gains[l] * (_read(q, t + rx.skew_ui[l] * m, interp) if rx.skew_ui[l] else q)
    return out / (len(given) * rx.size)


def without_gain_and_skew(plan) -> LanePlan:
    """The plan whose lanes keep their track responses alone: its :func:`mean_pulse` is the pulse a phase's :class:`Taps` read."""
    rx = plan.rx
    return plan._replace(rx=rx._replace(gains=np.ones(rx.size), skew_ui=np.zeros(rx.size)))


def _tap_lanes(plan, s, taps) -> np.ndarray:
    """The lane that took each Rx FFE tap's sample, for the decision on sample s."""
    return (s + int(taps.cursor) - np.arange(np.size(taps.taps))) % plan.rx.size


def _coefficients(pulses, plan, s, taps, cursor, m, n, interp) -> np.ndarray:
    """c(j) at each of the n UI-spaced samples at the decision's phase, the cursor's at ``cursor // m``: the symbol read at index u was sent
    u - cursor // m UIs before the decided one. ``pulses[k][l]``: the pulse of transmit lane k through the track response of lane l."""
    i_c, base = int(cursor) // m, int(cursor) % m
    sender = (s - (np.arange(n) - i_c)) % len(pulses)
    out = np.zeros(n)
    for i, (w, l) in enumerate(zip(taps.taps, _tap_lanes(plan, s, taps))):
        if not w:
            continue
        t = base + (np.arange(n) + int(taps.cursor) - i) * m + plan.rx.skew_ui[l] * m
        for k, p in enumerate(pulses):
            mine = sender == k
            out[mine] += w * plan.rx.gains[l] * _read(p[l], t[mine], interp)
    return out


def _shift(wave, plan, s, taps, cursor, lead, m, interp) -> float:
    """v, the decision's shift at sample s. ``wave[l]``: the transmitter's offsets' waveform through lane l's track response, or None."""
    v = 0.0
    for i, (w, l) in enumerate(zip(taps.taps, _tap_lanes(plan, s, taps))):
        x = 0.0
        if wave is not None:
            t = (int(cursor) - int(lead) + (s + int(taps.cursor) - i) * m + plan.rx.skew_ui[l] * m) % wave[l].size
            x = float(_read(np.r_[wave[l][-2:], wave[l], wave[l][:3]], np.array([t + 2.0]), interp)[0])
        v += float(w) * (plan.rx.gains[l] * x + plan.rx.offsets_v[l])
    return v


def tap_noise(psd_v2_per_hz, f_hz, plan, taps, f_b, per_sample_v2=0.0, *, m=None):
    """``(plain, lanes)``: the variance after the Rx FFE of the noise ahead of the sampler, one-sided density ``psd_v2_per_hz`` on
    ``f_hz``, with one ideal lane and for each phase s of the receiver's period with its lanes. ``per_sample_v2``: the variance of a noise
    that takes its own value at every sample, ahead of the lanes' gains. ``m``: the samples per UI the lanes' track responses run at."""
    f, w, rx = np.asarray(f_hz, dtype=float), np.asarray(taps.taps, dtype=float), plan.rx
    M, nt = rx.size, w.size
    weight = np.asarray(psd_v2_per_hz, dtype=float) * np.gradient(f)
    weight[[0, -1]] *= 0.5 if f.size > 1 else 1.0
    track = [freqz(*track_coefficients(b, m * f_b), worN=2 * np.pi * f / (m * f_b))[1] for b in rx.track_hz] if rx.track_hz else None
    plain = np.array([np.dot(weight, np.cos(2 * np.pi * f * k / f_b)) for k in range(nt)])
    # R[k, l]: the correlation of the sample lane l takes with the one k UIs before it, lane l - k's
    R = np.zeros((nt, M))
    for k in range(nt):
        for l in range(M):
            b = (l - k) % M
            lag = (k + rx.skew_ui[l] - rx.skew_ui[b]) / f_b
            if track is None:
                R[k, l] = plain[k] if rx.skew_ui[l] == rx.skew_ui[b] else np.dot(weight, np.cos(2 * np.pi * f * lag))
            else:
                R[k, l] = np.dot(weight, np.real(track[l] * np.conj(track[b]) * np.exp(2j * np.pi * f * lag)))
    plain[0] += per_sample_v2
    R[0] += per_sample_v2
    one = sum((1 if k == 0 else 2) * plain[k] * float(np.dot(w[:nt - k], w[k:])) for k in range(nt))
    each = np.zeros(M)
    for s in range(M):
        lane = _tap_lanes(plan, s, taps)
        a = w * rx.gains[lane]
        each[s] = sum((1 if k == 0 else 2) * float(np.dot(a[:nt - k] * a[k:], R[k, lane[:nt - k]])) for k in range(nt))
    return float(one), each


def _moved(pdf, v) -> P.BinnedPdf:
    """A PDF moved by v, split between the two bins either side so that its mean moves by v."""
    k = math.floor(v / pdf.bin_v)
    r = v / pdf.bin_v - k
    if r < 1e-12:
        return pdf._replace(min_bin=pdf.min_bin + k)
    return P.BinnedPdf(pdf.min_bin + k, np.r_[(1 - r) * pdf.y, 0.0] + np.r_[0.0, r * pdf.y], pdf.bin_v)


def lane_mixture(plan, *, walked, advances, one_ui, rxffe, cursor, lead, m, f_b, interp, n_levels, cancelled, eq, xt_phases, xt_pdfs, chans,
                 ns, bin_v, noise, kernel, pdf_of, through_ffe=True) -> tuple:
    """The walk at each phase: ``(pdf, record)``, the mean PDF and what the error ratio reads (:func:`lane_error_ratio`).

    Parameters
    ----------
    walked : list of numpy.ndarray
        Each path's pulse at the sampler's input before the lanes, the through path's first.
    advances : list of callable
        What moved the mean link's through pulse to its instant between grid samples.
    one_ui : numpy.ndarray
        The mean link's response to one UI of the transmitter's output, through which its noise goes.
    cancelled : numpy.ndarray
        The mean link's main cursor and what the DFE takes off each later one, V.
    eq : list of numpy.ndarray
        The mean link's equalized pulses.
    noise : tuple
        ``(f_hz, psd_v2_per_hz, per_sample_v2)`` of the noise ahead of the lanes' gains.
    kernel : callable or None
        ``kernel(taps, eq, residual)``: the jitter through each clock's kernel with the phase's taps; None with no jitter.
    pdf_of : callable
        ``pdf_of(chans, ns)``: a budget's PDF.
    through_ffe : bool
        Whether the noise goes through the Rx FFE (the "physical" placement); False: it is stated at the slicer, and takes the gain of
        the lane of the FFE's cursor alone.
    """
    taps = Taps(np.ones(1), 0) if rxffe is None else Taps(np.asarray(rxffe.taps, dtype=float), int(rxffe.cursor))
    rx = plan.rx

    def lanes_of(p, moves=()):
        p = np.asarray(p, dtype=float)
        for move in moves:
            p = move(p)
        return [_tracked(p, rx, l, m, f_b) for l in range(rx.size)] if rx.track_hz else [p] * rx.size

    thru = [lanes_of(p, advances) for p in ((walked[0],) if plan.tx is None else plan.tx.pulses)]
    others = [[lanes_of(p)] for p in walked[1:]]
    wave = None
    if plan.tx is not None and np.any(plan.tx.offset_wave_v):
        x = np.asarray(plan.tx.offset_wave_v, dtype=float)
        wave = [_tracked(np.tile(x, 64), rx, l, m, f_b)[-x.size:] for l in range(rx.size)]
    n, i_c, main = len(np.asarray(eq[0])[int(cursor) % m:: m]), int(cursor) // m, float(cancelled[0])
    levels = P.pam_levels(int(n_levels))
    at = taps if through_ffe else Taps(np.ones(1), 0)
    one, each = tap_noise(noise[1], noise[0], plan, at, f_b, noise[2], m=m)
    tx_noise = [1.0] * rx.size                                      # the transmitter's noise at each phase, over the plain link's
    if float(np.real(ns.sigma_TX)):
        plain = LanePlan(RxLanes(np.ones(1), np.zeros(1), np.zeros(1)), None)
        ui = np.asarray(one_ui, dtype=float)
        through = float(np.linalg.norm(_coefficients([[ui]], plain, 0, at, cursor, m, n, interp)))
        tx_noise = [float(np.linalg.norm(_coefficients([[ui] * rx.size], plan._replace(tx=None), s, at, cursor, m, n, interp))) / through
                    for s in range(rx.size)]
    phases, seen = [], {}
    for s in range(plan.period):
        c = _coefficients(thru, plan, s, taps, cursor, m, n, interp)
        base = c.copy()
        base[i_c] -= main
        k = min(len(cancelled) - 1, n - i_c - 1)
        base[i_c + 1: i_c + 1 + k] -= cancelled[1: 1 + k]
        xt = [_coefficients(p, plan, s, taps, phase, m, len(np.asarray(e)[int(phase) % m:: m]), interp)
              for p, phase, e in zip(others, xt_phases, eq[1:])]
        shift = _shift(wave, plan, s, taps, cursor, lead, m, interp)
        key = (base.tobytes(), tuple(x.tobytes() for x in xt), shift, float(each[s % rx.size]))
        if key in seen:
            phases[seen[key]].weight += 1
            continue
        seen[key] = len(phases)
        own = float(base[i_c])
        b = Rec(ns)
        b.sigma_N = math.sqrt(max(float(np.real(ns.sigma_N)) ** 2 + float(each[s % rx.size]) - one, 0.0))
        mine = [Rec(ch) for ch in chans]
        took = _tap_lanes(plan, s, taps)
        lane = Taps(taps.taps * rx.gains[took], taps.cursor, rx.skew_ui[took])
        if kernel is not None:
            residual = np.zeros(int(cursor) % m + n * m)
            residual[int(cursor) % m:: m] = base
            kj = kernel(lane, residual)
            mine[0].pdfr, b.kernels, b.sigma_rjit = kj.pdf, kj.record, kj.sigma_v
        else:
            mine[0].pdfr = P.pdf_peak_distortion(base, levels.size, bin_v)
        for i, x in enumerate(xt):
            q = P.pdf_peak_distortion(x, levels.size, bin_v)
            mine[i + 1].pdfr = q if xt_pdfs[i] is None else P.pdf_convolve(q, xt_pdfs[i])
        b.sigma_TX = float(np.real(ns.sigma_TX)) * tx_noise[s % rx.size]
        terms = ("sigma_N", "sigma_TX", "sigma_rjit")
        b.sigma_G = math.sqrt(max(float(np.real(ns.sigma_G)) ** 2 + sum(float(np.real(b[t])) ** 2 - float(np.real(ns[t])) ** 2
                                                                        for t in terms), 0.0))
        pdf = pdf_of(mine, b)
        if shift:                                        # against the decided symbol: each of its two signs sees the shift on one side
            pdf = pdf_mixture([(1.0, _moved(pdf, shift)), (1.0, _moved(pdf, -shift))])
        phases.append(Rec(phase=s, weight=1, coefficients_v=c, base_v=base, own_v=own, shift_v=shift, budget=b, pdf=pdf))
    record = Rec(phases=tuple(phases), period=plan.period, bin_v=float(bin_v), levels=levels, index=i_c)
    return pdf_mixture([(p.weight, p.pdf) for p in phases]), record


def lane_error_ratio(budget, a_s) -> float:
    """The symbol error ratio of a walk over its lanes: the mean over the phases of each one's own, the levels and the thresholds half-way
    between them the mean link's. A phase moves the level a by own a + shift. With jitter, each phase's kernels
    (:func:`~linkelf.engines.statistical._jitter_kernels.kernel_error_ratio`); without, its interference with the Gaussian terms in closed
    form, each level's own."""
    from linkelf.engines.statistical._jitter_kernels import kernel_error_ratio

    r = budget.lanes
    lv, total = r.levels, 0.0
    for p in r.phases:
        if "kernels" in p.budget:
            e = kernel_error_ratio(p.budget, a_s, own_v=p.own_v, shift_v=p.shift_v)
        else:
            others = np.array(p.base_v, copy=True)
            others[r.index] = 0.0
            q = P.pdf_peak_distortion(others, lv.size, r.bin_v)
            if p.budget.get("cci_pdf") is not None:
                q = P.pdf_convolve(q, p.budget.cci_pdf)
            y = np.asarray(q.y, dtype=float) / np.sum(q.y)
            sigma = float(np.real(p.budget.sigma_G))
            e = 0.0
            for i, a in enumerate(lv):
                x = q.x_v + p.own_v * a + p.shift_v
                if i < lv.size - 1:
                    e += float(np.dot(y, ndtr((x - a_s) / sigma) if sigma > 0 else x >= a_s))
                if i > 0:
                    e += float(np.dot(y, ndtr((-x - a_s) / sigma) if sigma > 0 else x < -a_s))
            e /= lv.size
        total += p.weight * e
    return total / sum(p.weight for p in r.phases)
