"""The mixed-signal equalizers' taps on a design run in the time domain: the Tx FFE in the
driver, the analog Rx FFE before the sampler and the analog DFE's summer, each solved by the DSP's direct solve on its own basis.

Private: the micro-ring co-packaged design (:mod:`~linkelf.system._designs.mrm_cpo_nrz`) calls :func:`solve_equalizers` from its
receiver's solve.

**What the solve sees.** The link's small-signal pulse at the Rx FFE's input (the sampler's input with the Rx FFE bypassed and every
lane's Tx FFE at its through), per unit of symbol level, from two noiseless time-domain passes
(:func:`~linkelf.system._designs.nrz_optical_reference._small_signal_pulse`), and the noise there: two runs of the same symbols on
two seeds, their difference over sqrt(2), sampled once per UI at the solve's instant, its autocorrelation at UI lags
(:func:`noise_autocorrelation`). The noise holds every source the link draws (the TIA's, the photocurrent's shot noise, the lasers'
RIN and phase noise through the ring and the reflections that arrive within the run, the neighbours' leaked light), referred to the
FFE's input; it does not scale with the transmitter's swing, which is the point of the joint solve below. The solve's instant is the
pulse's peak, or that moved by the clock's lock (``offset_ui``, the taps solved where the loop locks).

**The receiver's solve.** :func:`~linkelf.core.signal.dsp.adapt.solve_taps` (MMSE, unit gain at the cursor) on the blocks' bases:
the Rx FFE's (:meth:`AnalogFfe.tap_basis <linkelf.blocks.receiver.AnalogFfe.tap_basis>`; None for the ideal
line), the DFE's (:meth:`AnalogDfe.tap_basis <linkelf.blocks.analog_dfe.AnalogDfe.tap_basis>`; None for the ideal feedback).

**The Tx FFE's joint solve**: a 2-tap driver FFE normalized to its peak has one free value, its
post-tap w, the weights (1 - |w|, w). The solve searches w over :data:`TX_POST_GRID` with the receiver's MMSE solve at each value on
the pulse the driver's taps make (each tap's own path: its skew and the output node's pole, computed once), the post-tap 0
included, and keeps the w with the largest signal to noise and residual ISI at the slicer (:func:`slicer_snr`). The zero-forcing
rule (the post-tap that forces the noiseless pulse's first post-cursor to 0 with no DFE, then normalized: the study) is reported
beside it, with each one's swing cost, -20 log10(1 - |w|) dB.

Not modelled in the solve: the DFE summer's own noise and the slicer's offsets (neither depends on the taps); a Tx tap's own jitter
enters as a white noise at the Rx FFE's input, each tap's in proportion to its weight squared (its share at the slicer, to first
order); the reflections that arrive after the noise's run.
"""

from __future__ import annotations

import dataclasses
import math
import warnings

import numpy as np

from linkelf.blocks import AnalogDfe, AnalogFfe, DriverFfe, PamTransmitter
from linkelf.blocks.base import Probe
from linkelf.core.operators.filters import sos_chunk
from linkelf.core.signal.ams.driver_ffe import pole_tail_samples, shift_on_grid
from linkelf.core.signal.dsp.adapt import pulse_at_phase, solve_taps
from linkelf.core.signal.dsp.basis import SolvePulse, ideal_ffe_basis
from linkelf.core.types import Stimulus

__all__: list[str] = []

#: the Tx FFE's post-tap values the joint solve searches, 0 included
TX_POST_GRID = tuple(float(x) for x in np.round(np.arange(0.0, -0.5001, -0.01), 4))
#: the noise's runs: UIs, the UIs left out at the start, and the seeds (the symbols', then the two runs')
NOISE_UI, NOISE_SKIP_UI, NOISE_SEEDS = 8_000, 200, (101, 102, 103)


def transmitters(link) -> list[str]:
    """Every block of ``link`` that is a transmitter with a driver's FFE: each lane's and the bus rings' copies."""
    return [n for n, b in link.blocks.items() if isinstance(b, PamTransmitter) and isinstance(b.ffe, DriverFfe)]


def _with_tx_ffe(link, weights) -> dict:
    """The settings that put ``weights`` in every driver's FFE of ``link``."""
    return {f"{n}.ffe": dataclasses.replace(link.blocks[n].ffe, taps=tuple(float(w) for w in weights)) for n in transmitters(link)}


def _peak(pulse: np.ndarray) -> float:
    """The pulse's peak, between the samples by a parabola through the three about the largest (as the design's)."""
    k = int(np.argmax(pulse))
    if 0 < k < pulse.size - 1:
        a, b, c = pulse[k - 1], pulse[k], pulse[k + 1]
        den = a - 2.0 * b + c
        if den < 0:
            return k + float(np.clip(0.5 * (a - c) / den, -0.5, 0.5))
    return float(k)


def noise_autocorrelation(conf, phase_samples: float, n_lags: int) -> np.ndarray:
    """The noise at the sampler's input of ``conf`` (the loop out), UI-sampled at ``phase_samples``, as its autocorrelation at 0 to
    ``n_lags`` - 1 UI, V^2 (module notes)."""
    from linkelf.engines.timedomain import TimeDomainEngine

    m = int(conf.link.blocks["tx"].timebase.samples_per_ui)
    sym = np.random.default_rng(NOISE_SEEDS[0]).integers(0, 2, NOISE_UI)
    probe = (Probe("sampler", point="in", kind="waveform"),)

    def wave(seed):
        r = TimeDomainEngine().run(conf, Stimulus("symbols", symbols=sym), NOISE_UI, record=probe, seed=seed, skip_ui=0, mode="open_loop")
        first, y = r.values["inputs"]["sampler"]
        return np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a, b = wave(NOISE_SEEDS[1]), wave(NOISE_SEEDS[2])
    n = min(a.size, b.size)
    d = (a[:n] - b[:n]) / math.sqrt(2.0)
    idx = np.arange(NOISE_SKIP_UI, NOISE_UI) * m + int(round(phase_samples))
    x = d[idx[idx < n]]
    return np.array([float(np.mean(x[: x.size - j] * x[j:])) for j in range(int(n_lags))])


def _solve_pulse(pulse: np.ndarray, m: int, phase: float, interp: str) -> SolvePulse:
    d_p = int(np.ceil(phase / m)) + 1
    return SolvePulse(pulse, m, phase, d_p + int(np.ceil(pulse.size / m)) + 1, d_p, interp)


def slicer_snr(sp: SolvePulse, rx_ffe: AnalogFfe | None, dfe, noise_v2: np.ndarray, *, extra_white_v2: float = 0.0) -> tuple:
    """The receiver's MMSE solve on its bases for the pulse ``sp`` (V per unit symbol level at the Rx FFE's input) and the noise there
    (autocorrelation ``noise_v2``, plus ``extra_white_v2``), and what it leaves at the slicer: ``(snr, solved, view)``, the cursor's
    square over the residual ISI and the noise, the residual taken after the DFE's feedback on its shares."""
    p = pulse_at_phase(sp.pulse_v, sp.samples_per_ui, sp.phase_samples, sp.n_p, sp.d_p, interp=sp.interp)
    n_dfe = 0 if dfe is None else int(np.size(dfe.taps))
    dfe_basis = dfe.tap_basis() if isinstance(dfe, AnalogDfe) and n_dfe else None
    rn = np.asarray(noise_v2, dtype=float).copy()
    rn[0] += float(extra_white_v2)
    if rx_ffe is None:
        n_ffe, cursor, basis = 0, 0, None
        rows, dec, paths = p[None, :], int(sp.d_p), np.eye(1)
    else:
        n_ffe, cursor = int(np.size(rx_ffe.taps)), int(rx_ffe.cursor)
        basis = rx_ffe.tap_basis(sp)
        b = basis if basis is not None else ideal_ffe_basis(p, sp.d_p, n_ffe, cursor)
        rows, dec, paths = b.responses, int(b.decision), np.asarray(b.noise_paths, dtype=float)
    level = float(p[sp.d_p])
    if n_ffe:
        if rn.size < paths.shape[1]:
            rn = np.r_[rn, np.zeros(paths.shape[1] - rn.size)]
        s = solve_taps(p, sp.d_p, n_ffe, cursor, n_dfe, level, 2, noise_autocorr_v2=rn[: max(n_ffe, paths.shape[1])],
                       ffe_basis=basis, dfe_basis=dfe_basis)
        c = np.asarray(s.ffe, dtype=float)
    else:
        s = solve_taps(p, sp.d_p, 0, 0, n_dfe, level, 2, noise_var_v2=float(rn[0]), dfe_basis=dfe_basis) if n_dfe else None
        c = np.ones(1)
    e = c @ rows
    u = paths.shape[1]
    r = np.r_[rn, np.zeros(max(0, u - rn.size))][:u]
    t = r[np.abs(np.subtract.outer(np.arange(u), np.arange(u)))]
    noise = float(c @ paths @ t @ paths.T @ c)
    resid = e.copy()
    cursor_v = float(e[dec])
    if n_dfe:
        b_taps = np.asarray(s.dfe, dtype=float)
        shares = np.eye(n_dfe) if dfe_basis is None else np.asarray(dfe_basis.shares, dtype=float)
        fb = shares @ b_taps * level
        hi = min(resid.size, dec + 1 + fb.size)
        resid[dec + 1: hi] -= fb[: hi - dec - 1]
    resid[dec] = 0.0
    isi = float(np.sum(resid ** 2))
    snr = cursor_v ** 2 / (isi + noise) if isi + noise > 0 else math.inf
    view = {"cursor_v": cursor_v, "isi_v2": isi, "noise_v2": noise, "decision_delay_ui": int(dec - sp.d_p), "snr_db": 10 * math.log10(snr) if snr > 0 else -math.inf,
            "ffe": c.tolist() if n_ffe else [], "dfe": [] if not n_dfe else np.asarray(s.dfe, dtype=float).tolist(), "level_v": level}
    return snr, s, view


def _tx_paths(pulse: np.ndarray, m: int, ffe: DriverFfe) -> list:
    """Each Tx tap's path on the waveform grid at the Rx FFE's input, per unit weight: the pulse (the driver's FFE bypassed) through
    the output node's pole, moved by the tap's place and its skew, as
    :func:`~linkelf.core.signal.ams.driver_ffe.driver_ffe_basis` builds them before it samples them."""
    n = int(np.size(ffe.taps))
    skew = ffe.skews_ui
    fs = 1.0 / ffe.timebase.dt_s
    tail = pole_tail_samples(ffe.pole_in_run_hz, fs) if ffe.pole_in_run_hz is not None else 0
    reach = int(math.ceil(float(np.max(np.abs(skew))) * m)) + 1
    w0 = np.r_[np.asarray(pulse, dtype=float), np.zeros(n * m + reach + tail)]
    if ffe.node_sos is not None:
        w0 = sos_chunk(ffe.node_sos, w0).y
    return [shift_on_grid(w0, (i + skew[i]) * m) for i in range(n)]


def _tap_jitter(ffe: DriverFfe, sp: SolvePulse, jitter_mode: str) -> np.ndarray:
    """Each Tx tap's own jitter at the Rx FFE's input per unit weight squared, V^2 (the block's own basis,
    :meth:`DriverFfe.tap_basis <linkelf.blocks.analog.DriverFfe.tap_basis>`; zeros with none)."""
    n = int(np.size(ffe.taps))
    if not np.any(ffe.jitters_ui):
        return np.zeros(n)
    basis = ffe.tap_basis(sp, n_levels=2, jitter_mode=jitter_mode)
    return np.zeros(n) if basis.own_cov_v2 is None else np.diag(np.asarray(basis.own_cov_v2, dtype=float)).copy()


def _post(w: float) -> tuple:
    return (1.0 - abs(float(w)), float(w))


def tx_post_search(paths: list, m: int, phase: float, interp: str, rx_ffe, dfe, noise_v2, own_v2, grid=TX_POST_GRID) -> dict:
    """The joint solve's search over the Tx FFE's post-tap (module notes): each grid value's slicer SNR, the pick, and the
    zero-forcing rule's post-tap beside it. ``paths`` each tap's path (:func:`_tx_paths`), ``own_v2`` each tap's own jitter per unit
    weight squared (:func:`_tap_jitter`)."""
    def at(w):
        weights = _post(w)
        pw = sum(a * b for a, b in zip(weights, paths))
        extra = float(sum(a * a * b for a, b in zip(weights, own_v2)))
        return slicer_snr(_solve_pulse(pw, m, phase, interp), rx_ffe, dfe, noise_v2, extra_white_v2=extra)[2]

    rows = []
    for w in grid:
        view = at(w)
        rows.append({"post": float(w), "snr_db": view["snr_db"], "cursor_v": view["cursor_v"], "isi_v2": view["isi_v2"],
                     "noise_v2": view["noise_v2"], "swing_cost_db": float(-20 * math.log10(1.0 - abs(w)))})
    best = max(rows, key=lambda r: (r["snr_db"], r["post"]))
    # the zero-forcing rule (the study): the noiseless pulse's first post-cursor forced to 0 by the Tx FFE alone, normalized
    sp0 = _solve_pulse(paths[0], m, phase, interp)
    h = pulse_at_phase(sp0.pulse_v, m, phase, sp0.n_p, sp0.d_p, interp=interp)
    c = np.asarray(solve_taps(h, sp0.d_p, 2, 0, 0, float(h[sp0.d_p]), 2).ffe, dtype=float)
    zf = float(c[1] / np.sum(np.abs(c)))
    view = at(zf)
    return {"grid": rows, "pick": best,
            "zero_forcing": {"post": zf, "snr_db": view["snr_db"], "swing_cost_db": float(-20 * math.log10(1.0 - abs(zf)))}}


def solve_equalizers(conf, settings: dict, *, offset_ui: float = 0.0) -> tuple[dict, dict]:
    """Every mixed-signal equalizer's taps on ``conf`` (its received power as it stands) at ``settings`` (the CTLE's setting among
    them), the loop out, solved at the small-signal pulse's peak moved by ``offset_ui`` (module notes). Returns ``(settings, view)``:
    the taps as settings (every lane's ``<tx>.ffe``, ``rx_ffe.taps``, ``dfe.taps`` relative to the solve's cursor) and
    ``sampler.phase_samples``, the pulse's peak in the sampler's convention (the loop's lock adds the offset); the view holds what
    the solve saw."""
    from linkelf.system._designs.nrz_optical_reference import _replaced, _small_signal_pulse
    from linkelf.system._designs.nrz_reference import _at, _without_loop

    base = _at(_without_loop(conf), settings)
    link = base.link
    m = int(link.blocks["tx"].timebase.samples_per_ui)
    txs = transmitters(link)
    rx_ffe = link.blocks.get("rx_ffe")
    dfe = link.blocks["dfe"]
    dfe_solved = dfe if np.size(dfe.taps) else None
    out_of_line = {n: link.blocks[n].with_settings(ffe=dataclasses.replace(link.blocks[n].ffe, bypass=True)) for n in txs}
    if rx_ffe is not None:
        out_of_line["rx_ffe"] = dataclasses.replace(rx_ffe, bypass=True)
    q = _replaced(base, out_of_line) if out_of_line else base
    pulse, phase_link = _small_signal_pulse(q)
    peak = _peak(pulse)
    phase = peak + float(offset_ui) * m                      # the solve's instant, on the pulse's own grid
    interp = link.blocks["sampler"].interp
    n_lags = (int(np.size(rx_ffe.taps)) if rx_ffe is not None else 1) + 8
    rn = noise_autocorrelation(q, phase_link + float(offset_ui) * m, n_lags)
    view: dict = {"phase_samples": float(phase_link), "offset_ui": float(offset_ui), "noise_autocorr_v2": rn.tolist(),
                  "noise_rms_v": float(math.sqrt(max(rn[0], 0.0)))}
    out: dict = {}
    pw, extra = pulse, 0.0
    if txs:
        ffe = link.blocks[txs[0]].ffe
        if int(np.size(ffe.taps)) != 2:
            raise ValueError(f"{ffe.name}: the joint solve searches one post-tap, a main and one post-cursor (tx_ffe_taps 2), not "
                             f"{int(np.size(ffe.taps))} taps")
        paths = _tx_paths(pulse, m, ffe)
        own = _tap_jitter(ffe, _solve_pulse(pulse, m, phase, interp), str(link.blocks[txs[0]].jitter_mode))
        search = tx_post_search(paths, m, phase, interp, rx_ffe, dfe_solved, rn, own)
        weights = _post(search["pick"]["post"])
        out.update(_with_tx_ffe(link, weights))
        pw = sum(a * b for a, b in zip(weights, paths))
        extra = float(sum(a * a * b for a, b in zip(weights, own)))
        view["tx_ffe"] = {**search, "taps": list(weights), "tap_jitter_v2_per_unit_weight": own.tolist()}
    _, solved, rx_view = slicer_snr(_solve_pulse(pw, m, phase, interp), rx_ffe, dfe_solved, rn, extra_white_v2=extra)
    view["rx"] = rx_view
    if rx_ffe is not None:
        out["rx_ffe.taps"] = tuple(float(x) for x in solved.ffe)
    if dfe_solved is not None:
        out["dfe.taps"] = tuple(float(x) for x in solved.dfe)
    # the Rx FFE's cursor delays the decided symbol by whole UIs: the sampler's phase counts them, so that its sample of UI k is
    # symbol k's (the same instants, the UIs named as the slicer's fit and the clock recovery read them)
    out["sampler.phase_samples"] = float(phase_link) + int(rx_view["decision_delay_ui"]) * m
    return out, view
