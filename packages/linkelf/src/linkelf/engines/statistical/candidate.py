"""One candidate equalizer setting: CTLE, Tx FFE, sampling instant, Rx FFE, DFE, noise and figure of merit.

The search's evaluator (:mod:`linkelf.engines.statistical.evaluate`) takes candidate settings through
these steps, each a composition of :mod:`linkelf.core` functions, the solvers among them reached through their
names (:mod:`linkelf.engines.statistical.solvers`):

- :func:`apply_ctle` filters every channel's impulse response with one CTLE setting;
- :func:`tx_ffe_pulses` / :func:`apply_tx_ffe` apply a Tx FFE setting (shifted pulse copies are
  built once per CTLE setting and reused for every Tx FFE setting);
- :func:`sampling_instant` chooses the sampling instant (Mueller-Muller, peak or maximum slope);
- :func:`rx_ffe` solves the Rx FFE (MMSE against the noise spectra, or zero forcing);
- :func:`dfe` the DFE taps (fixed and floating), with the tail RSS limit;
- :func:`candidate_noise` the noise terms and their RSS; :func:`figure_of_merit` the FOM;
- :func:`pdf_bin` the bin of a run's PDFs, which the walk, the pattern path and the final figures take too.

Also the Rx FFE and linear FFE helpers the final steps reuse (:func:`ffe_on_pulse`,
:func:`mmse_rxffe`, :func:`zero_forcing_rxffe`). Hook functions (leading underscore, documented as
hooks) hold one modelling choice each.
"""

from __future__ import annotations

import functools
import math
from typing import NamedTuple

import numpy as np

from linkelf.core.signal.dsp import taps as E
from linkelf.core.analysis import margin as MG
from linkelf.core.operators import transforms as R
from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.analysis import budget as NB
from linkelf.engines.statistical import chain
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical._records import annex178a, fvec, quirks, truth, vec
from linkelf.engines.statistical.records import Rec

__all__ = ["ffe_on_pulse", "ctf_response", "apply_ctle", "INSTANT_STEP", "instant_fraction", "fractional_advance", "tx_ffe_pulses", "apply_tx_ffe",
           "sampling_instant", "mmse_rxffe", "mmse_fom_bounds", "zero_forcing_rxffe", "rxffe_illegal", "rx_ffe", "dfe", "dfe_bank_placement",
           "fom_xtalk_model", "candidate_noise", "PDF_BIN_FLOOR", "PdfBin", "pdf_bin", "figure_of_merit"]

#: the step the sampling instant between grid samples is resolved to, in samples: 2^-30, about the root solve's tolerance (1e-9), and a
#: binary fraction, so that whole samples plus the fraction (a sampler's phase, a setting) is exact in double precision while the whole
#: part is below 2^22 samples, and a setting given back reads the instant the search read, to the bit
INSTANT_STEP = 2.0 ** -30


# ------------------------------------------------------------------ linear FFE on a pulse

def _aligned(y_full, start, n, circular=False):
    """The ``n`` FFE output samples lined up with the input.

    ``circular``: verification switch (``eq-circular-ffe``). True folds the whole output back onto
    the input length, a circular filter."""
    if circular:
        idx = (np.arange(y_full.shape[-1]) - start) % n
        rows = y_full.reshape(-1, y_full.shape[-1])
        out = np.zeros((rows.shape[0], n), dtype=y_full.dtype)
        for o, y in zip(out, rows):
            np.add.at(o, idx, y)
        return out.reshape(y_full.shape[:-1] + (n,))
    short = start + n - y_full.shape[-1]
    if short > 0:
        y_full = np.concatenate([y_full, np.zeros(y_full.shape[:-1] + (short,))], axis=-1)
    return y_full[..., start: start + n]


def _ffe_at(c, n_precursors, samples_per_ui, x, idx, circular=False):
    """FFE output aligned with the input, at the samples ``idx`` only, zero outside the input. Taps are added
    in order, as :func:`E.ffe` does. ``circular``: verification switch (``eq-circular-ffe``).
    True wraps the output around the input."""
    nz = np.flatnonzero(c)
    if circular:
        return c[nz] @ x[(idx[None, :] + (int(n_precursors) - nz[:, None]) * int(samples_per_ui)) % x.size]
    src = idx[None, :] + (int(n_precursors) - nz[:, None]) * int(samples_per_ui)
    ok = (src >= 0) & (src < x.size)
    terms = np.where(ok, c[nz, None] * x[np.clip(src, 0, x.size - 1)], 0.0)
    return np.add.reduce(terms, axis=0) if nz.size else np.zeros(idx.size, dtype=np.result_type(c, x, float))


def _ffe_at_phases(c, n_precursors, samples_per_ui, x, phases, out):
    """Linear FFE output at every sample of the given phases, written into ``out``.

    The same sums as :func:`_ffe_at`, bit for bit: one (taps x phases x samples) array of terms, built
    tap by tap from one slice for all the phases with as many samples (at most two groups), and summed
    along its first axis, which :func:`numpy.add.reduce` adds row after row, in tap order. A single
    output is the exception (the reduction would run along the only axis left, pairwise), so it is
    accumulated. The terms of the taps that fall outside the input are +0.0, which change nothing in a
    sum; the final ``+ 0.0`` gives a zero output the sign of a sum started from +0.0.
    """
    M, n_pre = int(samples_per_ui), int(n_precursors)
    nz = np.flatnonzero(c)
    if nz.size == 0 or x.size == 0:
        return out
    dtype = np.result_type(c, x, float)
    phases = np.asarray(phases)
    n_samples = (x.size - 1 - phases) // M + 1  # samples of each phase in the input
    for n in np.unique(n_samples[n_samples > 0]).tolist():
        cols = phases[n_samples == n]
        xs = np.stack([x[p::M] for p in cols])  # one row per phase, n samples each
        terms = np.zeros((nz.size, cols.size, n), dtype=dtype)
        for j, k in enumerate(nz.tolist()):
            d = n_pre - k  # output i reads input i - (k - n_pre) = i + d
            lo, hi = max(0, -d), min(n, n - d)
            if lo < hi:
                np.multiply(c[k], xs[:, lo + d: hi + d], out=terms[j, :, lo:hi])
        total = np.add.reduce(terms, axis=0) if terms[0].size > 1 else np.add.accumulate(terms, axis=0)[-1]
        for p, row in zip(cols, total + 0.0):
            out[p::M] = row
    return out


def ffe_on_pulse(taps, n_precursors, samples_per_ui, pulse, phases=None, *, circular=False):
    """A symbol-spaced FFE applied to a sampled pulse response, aligned with the input.

    With ``phases`` (0-based sampling phases) only the samples at those phases are computed; the
    others are 0. The filter is linear: 93A-21 applies the FFE as a product in frequency with a continuous
    inverse transform, which has no wrap.

    ``circular``: verification switch (``eq-circular-ffe``). True filters circularly, the tail
    wrapping to the start.

    Examples
    --------
    >>> ffe_on_pulse([-0.1, 1.0], 1, 2, [0.0, 0.0, 1.0, 0.5, 0.0, 0.0]).round(3).tolist()
    [-0.1, -0.05, 1.0, 0.5, 0.0, 0.0]
    >>> ffe_on_pulse([-0.1, 1.0], 1, 2, [0.0, 0.0, 1.0, 0.5, 0.0, 0.0], phases=[1]).round(3).tolist()
    [0.0, -0.05, 0.0, 0.5, 0.0, 0.0]
    """
    c = vec(taps)
    x = fvec(pulse)
    if not np.any(c):
        return np.zeros(x.size)
    step = int(samples_per_ui)
    if phases is None:
        return _aligned(E.ffe(c, x, step=step), int(n_precursors) * step, x.size, circular)
    phases = sorted({int(p) % step for p in phases})
    out = np.zeros(x.size, dtype=np.result_type(c, x, float))
    if not circular:
        return _ffe_at_phases(c, n_precursors, step, x, phases, out)
    idx = np.concatenate([np.arange(p, x.size, step) for p in phases])
    out[idx] = _ffe_at(c, n_precursors, step, x, idx, circular)
    return out


def _response_fields(par):
    """The names of the response fields: pulse responses in time-domain mode, impulse responses otherwise."""
    if truth(par.file.td_input):
        return "uneq_pulse_response", "ctle_pulse_response"
    return "uneq_imp_response", "ctle_imp_response"


# ------------------------------------------------------------------ CTLE

def ctle_on_response(x, par, main, shelf):
    """The CTLE (main stage, then its low-frequency shelf) on a sampled response."""
    fb, M = 1 / par.signal.ui_s, int(par.signal.samples_per_ui)
    y = chain.ctle_filter(x, fb, M, *main)
    return y if shelf is None else chain.ctle_filter(y, fb, M, *shelf)


def ctf_response(par, ctle_index, lf_index, f_hz) -> np.ndarray:
    """H_ctf of one CTLE setting (1-based indices) at ``f_hz``: the main stage and the low-frequency shelf of
    :func:`~linkelf.engines.statistical.chain.ctle_settings`, the CTF :func:`apply_ctle` applies (Equation (93A-22); with a shelf,
    IEEE Std 802.3ck-2022's form)."""
    main, shelf = chain.ctle_settings(par, ctle_index, lf_index)
    f = fvec(f_hz)
    return (1 if shelf is None else chain.ctle_response(f, *shelf)) * chain.ctle_response(f, *main)


def apply_ctle(chans, par, ctle_index, lf_index, ctle_gain):
    """Apply one CTLE setting to every channel (in place).

    Sets ``ctle_imp_response`` (``ctle_pulse_response`` in TD mode) and ``sdd21ctf`` on the first
    ``num_s4p_files`` channels and returns ``(H_ctf, H_ctf2)``: the CTF on the THRU's frequency axis,
    and on the calibration noise path's (Rx calibration; else 1).

    ``ctle_gain`` is the main stage's response on the THRU's frequency axis. ``sdd21ctf`` is each channel's
    transfer function times the CTF at the same frequencies (Equation 93A-22 sampled where the channel is): with
    S-parameter input every channel is on the THRU's axis; with pulse-response input each channel's response is
    estimated from its own record, so on the first bins of its own spectrum (up to 0.75 times the signaling
    rate), and the CTF is evaluated there.
    """
    main, shelf = chain.ctle_settings(par, ctle_index, lf_index)
    f = fvec(chans[0].faxis)

    def low(freq):
        return 1 if shelf is None else chain.ctle_response(freq, *shelf)

    H_ctf = low(f) * np.asarray(ctle_gain)

    def ctf_at(ch, s21):
        if s21.size == f.size:
            return H_ctf
        f_ch = fvec(ch.faxis)[: s21.size]
        if f_ch.size != s21.size:
            raise ValueError(f"channel {ch.get('filename')!r}: {s21.size} transfer function points, "
                             f"{f_ch.size} frequencies")
        return low(f_ch) * chain.ctle_response(f_ch, *main)

    uneq, eq = _response_fields(par)
    for ch in chans[: int(par.file.n_files)]:
        if par.ctle.include == 1:
            ch[uneq] = R.truncate_tail(vec(ch[uneq]), par.response.truncation_threshold)
            ch[eq] = ctle_on_response(ch[uneq], par, main, shelf)
        else:
            ch[eq] = ch[uneq]
        s21 = vec(ch.sdd21)
        ch.sdd21ctf = s21 * ctf_at(ch, s21)
    H_ctf2 = 1
    if truth(par.calibration.rx):
        f2 = fvec(chans[1].faxis)
        H_ctf2 = low(f2) * chain.ctle_response(f2, *main)
    return H_ctf, H_ctf2


# ------------------------------------------------------------------ Tx FFE

def _shifted_copies(pulse, n_taps, n_pre, M, circular=False):
    """Row i: the pulse as tap i of a symbol-spaced FFE with the cursor at tap ``n_pre`` sees it."""
    rows = []
    for i in range(n_taps):
        unit = np.zeros(n_taps)
        unit[i] = 1.0
        rows.append(_aligned(E.ffe(unit, pulse, step=M), n_pre * M, pulse.size, circular))
    return np.array(rows)


def tx_ffe_pulses(chans, par, n_taps, thru_pulse=None):
    """Per channel the CTLE output pulse and its shifted copies for a Tx FFE of ``n_taps`` taps.

    ``thru_pulse``: the THRU's pulse if already computed (:func:`SN.tx_noise_pulse`: the same boxcar of
    the same response)."""
    _, eq = _response_fields(par)
    M = int(par.signal.samples_per_ui)
    n_ch = int(par.file.n_files) if truth(par.run.rx_ffe_with_mmse) else 1
    out = []
    for i in range(n_ch):
        ir = fvec(chans[i][eq])
        if truth(par.file.td_input):
            pulse = ir
        else:
            pulse = thru_pulse if i == 0 and thru_pulse is not None else R.boxcar_pulse(ir, M)
        out.append(Rec(pulse_ctle=pulse, copies=_shifted_copies(pulse, n_taps, int(par.run.cursor_index) - 1, M,
                                                                quirks(par).circular_ffe)))
    return out


def apply_tx_ffe(chans, pulses, tx_ffe, *, tied=("FEXT",)):
    """THRU pulse with the Tx FFE (returned) and every channel's ``pulse_response_w_CFT_TXFFE_noRxFFE``.

    ``tied``: the kinds of aggressor whose transmitter moves with the THRU's; the others keep their pulse."""
    taps = vec(tx_ffe)
    sbr = E.ffe_shifted(taps, pulses[0].copies)
    chans[0].pulse_response_w_CFT_TXFFE_noRxFFE = sbr
    for i in range(1, len(pulses)):
        chans[i].pulse_response_w_CFT_TXFFE_noRxFFE = (E.ffe_shifted(taps, pulses[i].copies)
                                                     if chans[i].type == "THRU" or chans[i].type in tied
                                                     else pulses[i].pulse_ctle)
    return sbr


# ------------------------------------------------------------------ sampling instant

def _timing_rule(par):
    mm = "mod_mm" if par.rx.cdr == "Mod-MM" else "mm"
    if par.rx.ts_anchor not in (0, 1, 2):
        raise ValueError("ts_anchor parameter must be 0, 1, or 2")
    return {0: mm, 1: "peak", 2: "max_dv"}[int(par.rx.ts_anchor)]


def _cubic_weights(f):
    """The weights of 4-point (cubic) Lagrange interpolation at ``f`` in [0, 1) between the second and third of four samples."""
    return (-f * (f - 1) * (f - 2) / 6, (f + 1) * (f - 1) * (f - 2) / 2, -(f + 1) * f * (f - 2) / 2, (f + 1) * f * (f - 1) / 6)


def instant_fraction(sbr, cursor_1based, par, *, on_grid=False) -> float:
    """Where the root of Equation (93A-25) lies, in samples from the grid instant ``cursor_1based`` the Mueller-Muller rule chose
    (:func:`sampling_instant`, rule ``"mm"``): delta in (-1, 1), so that the instant is t_s + delta.

    IEEE Std 802.3-2022 93A.1.6 b) sets t_s where the first precursor equals the first post-cursor left after the DFE, Equation
    (93A-25); the text gives M but not how finely t_s is resolved. On the grid of M samples per UI the chosen sample is up to
    half a sample from the root, and COM changes by up to 0.5 dB per sample early of the root on the recorded cases (0.05 to
    0.15 dB on four of the five that take t_s from Equation (93A-25) alone). The pulse is read between its samples by 4-point
    (cubic) Lagrange interpolation, as :func:`fractional_advance` reads it, and the function of Equation (93A-25), as the rule
    evaluates it on the grid, is solved for its zero between the grid instant and the neighbour where it changes sign. The zero is
    given to the nearest multiple of :data:`INSTANT_STEP` (2^-30 of a sample, the solve's own tolerance), a binary fraction, so that
    the instant held as a sampler's phase, whole samples plus the fraction, is exact, and a setting that carries it reads the same
    instant again.

    Parameters
    ----------
    sbr : array_like
        The THRU's pulse the instant was chosen on (M samples per UI).
    cursor_1based : int
        The grid instant.
    par : Parameters
    on_grid : bool, default False
        Verification switch (``eq-ts-grid``). True gives 0: t_s on the grid.

    Returns
    -------
    float
        A multiple of :data:`INSTANT_STEP`; 0 with ``on_grid``, or when the function does not change sign next to the instant.
    """
    if on_grid:
        return 0.0
    from scipy.optimize import brentq

    p = fvec(sbr)
    M, c = int(par.signal.samples_per_ui), int(cursor_1based) - 1
    if c - M - 3 < 0 or c + M + 4 > p.size:
        return 0.0
    b1_min, b1_max = (0.0, 0.0) if par.dfe.n_taps == 0 else (float(vec(par.dfe.bmin)[0]), float(vec(par.dfe.bmax)[0]))

    def at(t):
        k = int(np.floor(t))
        w = _cubic_weights(t - k)
        return w[0] * p[k - 1] + w[1] * p[k] + w[2] * p[k + 1] + w[3] * p[k + 2]

    def g(t):                                       # (93A-25): h(t - T) minus the first post-cursor the DFE leaves
        h0, h1 = at(t), at(t + M)
        a0 = abs(h0)
        lo, hi = (b1_max * h0, b1_min * h0) if h0 < 0 else (b1_min * a0, b1_max * a0)    # h1 / h0 within the limits (93A-26)
        return at(t - M) - (h1 - min(hi, max(lo, h1)))

    here = g(c)
    if here == 0:
        return 0.0
    for side in (-1, 1):
        there = g(c + side)
        if np.sign(there) != np.sign(here):
            a, b = (c + side, c) if side < 0 else (c, c + side)
            delta = float(brentq(g, a, b, xtol=1e-9) - c)
            return math.ldexp(round(math.ldexp(delta, 30)), -30)      # to INSTANT_STEP, exactly
    return 0.0


def fractional_advance(x, delta):
    """The record ``x`` read ``delta`` samples later, x(n + delta), by 4-point (cubic) Lagrange interpolation between its samples (the
    record 0 beyond its ends). An integer ``delta`` is a shift of whole samples.

    Examples
    --------
    >>> x = np.cos(2 * np.pi * np.arange(64) / 64)
    >>> y = fractional_advance(x, 0.5)
    >>> bool(np.allclose(y[2:-3], np.cos(2 * np.pi * (np.arange(2, 61) + 0.5) / 64), atol=1e-5))
    True
    """
    x = fvec(x)
    n = x.size
    if delta == 0 or n < 2:
        return x
    k = int(np.floor(delta))
    w = _cubic_weights(float(delta) - k)
    pad = np.zeros(n + 2 * (abs(k) + 3))
    o = abs(k) + 3
    pad[o:o + n] = x
    base = o + k                                    # y[i] reads pad[base + i - 1 ... base + i + 2]
    return (w[0] * pad[base - 1: base - 1 + n] + w[1] * pad[base: base + n] + w[2] * pad[base + 1: base + 1 + n]
            + w[3] * pad[base + 2: base + 2 + n])


def sampling_instant(sbr, par, search_1based, *, rule=None):
    """Sampling instant on the THRU pulse: ``(cursor, peak)`` 1-based; cursor None without a crossing.

    ``rule``: ``rule`` of :func:`linkelf.core.signal.dsp.taps.sample_point`; None takes the run's (``par.rx.ts_anchor``)."""
    r = vec(search_1based).astype(int)
    b1 = (0.0, 0.0) if par.dfe.n_taps == 0 else (float(vec(par.dfe.bmin)[0]), float(vec(par.dfe.bmax)[0]))
    rule = _timing_rule(par) if rule is None else rule
    s = E.sample_point(sbr, int(par.signal.samples_per_ui), rule=rule, search=(r[0] - 1, r[-1]),
                       dfe_b1_min=b1[0], dfe_b1_max=b1[1], rise_fraction=0.01,
                       mm_limit_residue=quirks(par).mm_limit_residue)
    return (None if s.cursor is None else s.cursor + 1), s.peak + 1


# ------------------------------------------------------------------ Rx FFE

def _mmse_solve(h, rn, rhh, Nb, d, taps, limits, sigma_X2, dw, signal, system=None, method="sequential",
                limit_scale="abs", unconstrained_w=None):
    wmax, wmin, bmax, bmin = limits
    n = taps.shape[-1]
    s = E.mmse_system(h, rn, d, Nb, taps, sigma_X2, rhh=rhh) if system is None else system
    t = E.mmse_ffe_dfe(*s, w_max=wmax[:n], w_min=wmin[:n], b_max=bmax, b_min=bmin, ref_tap=dw, method=method,
                       limit_scale=limit_scale, unconstrained_w=unconstrained_w)
    sigma_e = E.mmse_error(*s, *t, sigma_X2)
    with np.errstate(divide="ignore", invalid="ignore"):
        return sigma_e, E.snr_db(signal, sigma_e), t.w, t.b


#: candidates whose unconstrained FOM is within this of the best found are always solved in full
BOUND_MARGIN_DB = 1e-9
#: candidates solved first in the bound search (highest bounds); the rest are solved together
BOUND_CHUNK = 8


def _bound_search(bound, solve, floor=-np.inf):
    """The candidates the bound search solves, and their FOMs (-inf for the others).

    ``solve(rows)`` returns the FOMs with tap limits of the candidates ``rows``. The candidates with
    the highest bounds (:data:`BOUND_CHUNK`) are solved first; then every other candidate whose bound
    is not below the best FOM so far (less :data:`BOUND_MARGIN_DB`). NaN bounds are never solved.
    ``floor``: a FOM found before, which a candidate must reach to be solved (the best so far starts there).
    """
    out = np.full(bound.size, -np.inf)
    best = floor
    order = np.argsort(-np.where(np.isfinite(bound), bound, -np.inf), kind="stable")
    start, size = 0, BOUND_CHUNK
    while start < order.size:  # a first chunk sets a best that prunes; the rest are solved together
        chunk = order[start: start + size]
        start, size = start + size, order.size  # then every candidate the best so far does not rule out
        chunk = chunk[bound[chunk] >= best - BOUND_MARGIN_DB]
        if chunk.size == 0:
            continue
        out[chunk] = solve(chunk)
        best = max(best, float(np.nanmax(np.r_[out[chunk], -np.inf])))
    return out


def _floating_bank_search(par, h, rn, rhh, Nb, dw, d, limits, sigma_X2, n_isi, method="sequential",
                          limit_scale="abs"):
    """Floating Rx FFE banks placed where the MMSE FOM with tap limits is highest: one at a time (below; the reference form), or
    together (178A.1.8.1, switch ``rx_ffe_banks_joint``, after the next paragraphs).

    One at a time, each where the MMSE FOM with tap limits is highest, by branch and bound: the FOM without tap limits bounds the FOM with them from above (the taps
    without limits minimize the cost under unit cursor gain; the taps of either tap-limit method,
    ``method`` of :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe`, also have unit cursor gain), so a candidate
    whose bound is below the best FOM found cannot win and is not solved with its limits. The
    candidates with the highest bounds are solved first; the best among them rules out the rest
    of the candidates it can, and those left are solved together (one batch). The choice is the one
    an exhaustive evaluation makes.

    The unconstrained FFE taps of the bound are reused for the limits (not solved again). The
    candidates are still solved in the same two batches, in the same order: ``b = Hb w`` and the
    DFE update of the sequential procedure are BLAS dot products whose last bit can depend on where
    a row sits in memory (Accelerate), so a score is reproduced bit for bit only in the same batch
    layout. One batch of every candidate would change scores in their last bits, and where several
    candidates' FOMs agree to rounding, the bank chosen.

    With the switch ``rx_ffe_banks_joint`` of :class:`~linkelf.core.methods.TextSwitches` (``par.run.text_switches``; on by default in a run
    whose annex is 178A, off in a run of any other annex) the banks are placed together instead (IEEE P802.3dj D3.3
    178A.1.8.1): every placement is scored at once by
    :func:`_joint_bank_choice`, and where those scores cannot decide the placement (a tie to within :data:`JOINT_TIE_DB`, a tap at
    a branch of the sequential procedure, a figure that is not finite, or the constrained tap-limit method) the search above
    decides it, every placement through ``score`` (:func:`_joint_bank_search`). Either way the placement is the one
    :func:`_joint_bank_search` chooses.
    """
    cmx, cpx = int(par.ffe.cmx), int(par.ffe.cpx)
    fixed = np.arange(cmx + 1 + cpx)
    signal = par.signal.rlm / (par.signal.n_levels - 1)

    def score(offsets, floor=-np.inf):
        taps = np.concatenate([np.tile(fixed, (offsets.shape[0], 1)), offsets + cmx + cpx + 1], axis=1)
        s = E.mmse_system(h, rn, d, Nb, taps, sigma_X2, rhh=rhh)
        free = E.mmse_ffe_dfe(*s)
        with np.errstate(divide="ignore", invalid="ignore"):
            bound = np.asarray(E.snr_db(signal, E.mmse_error(*s, *free, sigma_X2)), dtype=float)

        def solve(rows):
            sub = E.MmseSystem(s.R[rows], s.h0[rows], s.Hb[rows])  # the same rows of the same system
            return _mmse_solve(h, rn, rhh, Nb, d, taps[rows], limits, sigma_X2, dw, signal, sub, method, limit_scale,
                               unconstrained_w=free.w[rows])[1]

        return _bound_search(bound, solve, floor)

    bank = int(par.dfe.n_bf)
    if annex178a(par).rx_ffe_banks_joint:
        chosen = None
        if method == "sequential":
            chosen = _joint_bank_choice(h, rn, rhh, Nb, d, fixed.size, n_isi, bank, int(par.dfe.n_bg), limits, sigma_X2, dw,
                                        signal, limit_scale)
        if chosen is not None:
            return chosen
        return _joint_bank_search(score, n_isi - bank + 1, bank, int(par.dfe.n_bg))
    return E.greedy_bank_search(score, n_isi - bank + 1, bank, int(par.dfe.n_bg))


#: placements of the floating Rx FFE banks scored in one batch by the joint search
JOINT_BANK_CHUNK = 2048


def _joint_bank_search(score, n_starts, bank_size, n_banks, chunk=None):
    """The floating banks placed together where the MMSE FOM with tap limits is highest: every placement of non-overlapping banks
    (:func:`linkelf.core.signal.dsp.taps.bank_placements`), as IEEE P802.3dj D3.3 178A.1.8.1 (a draft) chooses the floating tap
    indices by the minimum mean-squared error, every group together. Switch ``rx_ffe_banks_joint`` of
    :class:`~linkelf.core.methods.TextSwitches`; off, the banks are placed one at a time (:func:`linkelf.core.signal.dsp.taps.greedy_bank_search`).

    ``score(placements, floor)`` gives each placement's FOM with tap limits, -inf for one whose bound is below ``floor``: the
    placements are scored :data:`JOINT_BANK_CHUNK` at a time, each chunk against the best FOM of the chunks before, so the bound
    search prunes across them. The first placement with the highest FOM wins (lexicographic order of the starts). Returns its
    sorted positions, empty when no bank fits."""
    placements = E.bank_placements(n_starts, bank_size, n_banks)
    if placements.shape[0] == 0:
        return np.zeros(0, dtype=int)
    size = JOINT_BANK_CHUNK if chunk is None else int(chunk)
    best, at = -np.inf, 0
    for start in range(0, placements.shape[0], size):
        f = np.asarray(score(placements[start: start + size], best), dtype=float)
        f = np.where(np.isnan(f), -np.inf, f)
        k = int(np.argmax(f))
        if f[k] > best:
            best, at = float(f[k]), start + k
    return placements[at]


# ------------------------------------------------------------------ the joint placement, every placement scored at once

#: placements whose figures of merit with tap limits :func:`_joint_scores` puts within this of the best (dB) are a tie there,
#: which :func:`_joint_bank_choice` leaves to :func:`_joint_bank_search`. On every placement of 145 recorded solves the two routes'
#: figures agree to 1.6e-10 dB, more than 6,000 times less
JOINT_TIE_DB = 1e-6
#: a feed-forward tap of a placement whose DFE taps were clipped, within this of one of its limits (relative to the cursor tap),
#: is at a branch of the sequential procedure (steps 5 and 6 run or not), where the figure of merit steps
JOINT_LIMIT_TOL = 1e-9
#: placements :func:`_joint_scores` scores in one batch
JOINT_SCORE_CHUNK = 8192


class _JointLayout(NamedTuple):
    """The placements of :func:`linkelf.core.signal.dsp.taps.bank_placements` (``k`` of ``m`` taps, ``m = b g`` for ``g`` groups of
    ``b``) and the indices :func:`_joint_scores` reads them by, among the ``n_isi = n_starts + b - 1`` floating positions."""
    placements: np.ndarray   #: (k, m), the tap positions, sorted
    pos: np.ndarray          #: (m, k), the same, one row per floating tap
    first: np.ndarray        #: (k,), the start of the first group
    rest: np.ndarray         #: (m - b, k), the positions of the other groups' taps
    rest_pairs: np.ndarray   #: (m - b, m - b, k): their pairs' entries of an (n_isi, n_isi) array, raveled
    first_rest: np.ndarray   #: (b, m - b, k): the entries (first, i, rest) of an (n_starts, b, n_isi) array, raveled
    first_pairs: np.ndarray  #: (b, b, k): the entries (first, i, j) of an (n_starts, b, b) array, raveled


@functools.lru_cache(maxsize=8)
def _joint_layout(n_starts, bank_size, n_banks) -> _JointLayout:
    """:class:`_JointLayout` of the placements of ``n_banks`` groups of ``bank_size`` taps on starts 0 .. ``n_starts`` - 1. Kept,
    read-only, for the next solve with the same groups."""
    n_starts, b = int(n_starts), int(bank_size)
    n_isi = n_starts + b - 1
    placements = E.bank_placements(n_starts, b, n_banks)
    pos = np.ascontiguousarray(placements.T)
    first, rest = pos[0] if pos.size else np.zeros(0, dtype=int), pos[b:]
    rest_pairs = rest[:, None, :] * n_isi + rest[None, :, :]
    first_rest = (first * b + np.arange(b)[:, None, None]) * n_isi + rest[None, :, :]
    first_pairs = (first * b + np.arange(b)[:, None, None]) * b + np.arange(b)[:, None]
    out = _JointLayout(placements, pos, np.ascontiguousarray(first), np.ascontiguousarray(rest), rest_pairs, first_rest, first_pairs)
    for a in out:
        a.setflags(write=False)
    return out


def _cholesky_solve(L, y):
    """``S^-1 y`` for a batch of small symmetric positive definite systems, the batch on the last axis.

    ``L``: shape (m, m, k), ``S``, of which the lower triangle is read; it is overwritten by its Cholesky factor. ``y``: shape
    (m, r, k), overwritten by the solution and returned. Each step is one array operation over the batch, so for many small systems
    it costs a fraction of a stacked :func:`numpy.linalg.solve`. A system that is not positive definite gives NaN.

    Examples
    --------
    >>> S = np.array([[4.0, 2.0], [2.0, 3.0]])[:, :, None]
    >>> _cholesky_solve(S.copy(), np.array([[2.0], [1.0]])[:, :, None])[:, 0, 0].tolist()
    [0.5, 0.0]
    """
    m = L.shape[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        for j in range(m):
            for p in range(j):
                L[j:, j] -= L[j:, p] * L[j, p]
            L[j, j] = np.sqrt(L[j, j])
            L[j + 1:, j] /= L[j, j]
        for p in range(m):                                          # L x = y, a column at a time
            y[p] /= L[p, p]
            y[p + 1:] -= L[p + 1:, p, None] * y[p]
        for i in range(m - 1, -1, -1):                              # L' z = x
            y[i] /= L[i, i]
            y[:i] -= L[i, :i, None] * y[i]
    return y


class _JointSystem(NamedTuple):
    """The normal equations over every tap position a placement may hold (the ``n_fixed`` fixed taps, then the ``n_isi``
    floating positions), with the fixed taps eliminated, and each start's group of ``b`` floating taps factored
    (:func:`_joint_system`)."""
    R: np.ndarray        #: (n_u, n_u), ``n_u = n_fixed + n_isi``: the entries :func:`linkelf.core.signal.dsp.taps.mmse_system` gives
    h0: np.ndarray       #: (n_u,)
    Hb: np.ndarray       #: (Nb, n_u)
    YP: np.ndarray       #: (n_fixed, n_isi): R_FF^-1 R_FP
    Yr: np.ndarray       #: (n_fixed, 1 + Nb): R_FF^-1 [h0_F, Hb_F'], of the right-hand sides [h0, Hb']
    S: np.ndarray        #: (n_isi, n_isi): R_PP - R_PF YP, the Schur complement of the fixed taps
    r: np.ndarray        #: (n_isi, 1 + Nb): [h0_P, Hb_P'] - R_PF Yr
    X: np.ndarray        #: (n_starts, b, n_isi): L_s^-1 S[s rows], with S[s, s] = L_s L_s' the block of the group at start s
    Y: np.ndarray        #: (n_starts, b, 1 + Nb): L_s^-1 r[s rows]
    LT: np.ndarray       #: (n_starts, b, b): L_s^-T


def _joint_system(h, rn, rhh, Nb, d, n_fixed, n_isi, sigma_X2, bank_size) -> _JointSystem:
    """:class:`_JointSystem` of a UI-spaced pulse ``h`` and noise ``rn`` at decision delay ``d`` (as :func:`mmse_rxffe` gives them).
    Raises :class:`numpy.linalg.LinAlgError` where a group's block is not positive definite."""
    n_u, b = n_fixed + n_isi, int(bank_size)
    t = np.arange(n_u)
    R = (rhh[:n_u] + rn[:n_u] / sigma_X2)[np.abs(t[:, None] - t[None, :])]
    lo, hi = d - (n_u - 1), d + Nb + 1                              # h read at d - t (h0) and d + 1 + j - t (Hb), zero outside
    win = np.zeros(hi - lo)
    a, z = max(lo, 0), min(hi, h.size)
    if a < z:
        win[a - lo: z - lo] = h[a:z]
    h0 = win[d - lo - t]
    Hb = win[(d + 1 + np.arange(Nb) - lo)[:, None] - t[None, :]]
    rhs = np.concatenate([h0[:, None], Hb.T], axis=1)
    RFP = R[:n_fixed, n_fixed:]
    Y = np.linalg.solve(R[:n_fixed, :n_fixed], np.concatenate([RFP, rhs[:n_fixed]], axis=1))
    YP, Yr = Y[:, :n_isi], Y[:, n_isi:]
    S, r = R[n_fixed:, n_fixed:] - RFP.T @ YP, rhs[n_fixed:] - RFP.T @ Yr
    rows = np.arange(n_isi - b + 1)[:, None] + np.arange(b)         # each start's group
    L = np.linalg.cholesky(S[rows[:, :, None], rows[:, None, :]])
    XY = np.concatenate([S[rows], r[rows]], axis=2)                 # L^-1 [S, r] at the group's rows, by forward substitution
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(b):
            XY[:, i] -= np.sum(L[:, i, :i, None] * XY[:, :i], axis=1)
            XY[:, i] /= L[:, i, i, None]
    return _JointSystem(R, h0, Hb, YP, Yr, S, r, XY[:, :, :n_isi], XY[:, :, n_isi:], np.linalg.inv(L).transpose(0, 2, 1))


def _floating_solve(js, lay):
    """The floating taps' part of ``R_TT^-1 [h0_T, Hb_T']`` for every placement ``T`` of ``lay`` (a :class:`_JointLayout`, or a
    slice of one along its placements), shape (m, 1 + Nb, k). With the fixed taps eliminated (``js.S``, ``js.r``) the system of a
    placement is ``S`` at its floating taps. The first group's block is factored per start (``js.X``, ``js.Y``, ``js.LT``); per
    placement the other groups' block, less the first group's part (a Schur complement), is factored (:func:`_cholesky_solve`), and
    the first group follows by back substitution."""
    b, nr = js.LT.shape[1], js.r.shape[1]
    m, k = lay.pos.shape
    f = lay.first
    y = js.Y.ravel().take(((f * b + np.arange(b)[:, None, None]) * nr + np.arange(nr)[:, None]))    # (b, 1 + Nb, k)
    out = np.empty((m, nr, k))
    if m > b:
        X = js.X.ravel().take(lay.first_rest)                       # (b, m - b, k): the first group's part of the rest's rows
        C = js.S.ravel().take(lay.rest_pairs)                       # (m - b, m - b, k)
        c = js.r.ravel().take(lay.rest[:, None, :] * nr + np.arange(nr)[:, None])                       # (m - b, 1 + Nb, k)
        C -= np.einsum("pik,pjk->ijk", X, X)
        for p in range(b):
            c -= X[p, :, None] * y[p, None]
        rest = _cholesky_solve(C, c)
        out[b:] = rest
        for j in range(m - b):
            y -= X[:, j, None] * rest[j]
    LT = js.LT.ravel().take(lay.first_pairs)                        # (b, b, k)
    out[:b] = LT[:, 0, None] * y[0]
    for j in range(1, b):
        out[:b] += LT[:, j, None] * y[j]
    return out


def _joint_scores(js, lay, limits, dw, signal, sigma_X2, limit_scale="abs"):
    """Every placement's figure of merit with tap limits, computed together: ``(fom, undecided)``, one each per placement.

    The quantities :func:`_mmse_solve` computes for one placement (the solve of Equation (178A-33), the sequential tap limits of
    178A.1.8.1, Equations (178A-34) to (178A-36), the mean-squared error of Equation (178A-37) and the figure of merit), by other
    arithmetic, so they agree with it to rounding only. Every placement's normal equations are a principal submatrix of ``js.R``,
    solved against ``h0`` and ``Hb'`` by block elimination: the fixed taps, the same in every placement, once; the first group per
    start; the other groups per placement (:func:`_floating_solve`). The taps without limits follow by the Woodbury identity (the
    matrix of (178A-33) with the feedback taps eliminated is ``R - Hb'Hb``), and the re-solve with the feedback taps fixed
    (178A-35) from the same two solutions.

    ``lay``: the placements to score (:class:`_JointLayout`). ``limits``: ``(w_max, w_min, b_max, b_min)``, columns of shape (n, 1)
    and (Nb, 1). ``undecided``: True where the figure is not finite, or where a placement's feedback taps were clipped and a
    feed-forward tap ends within :data:`JOINT_LIMIT_TOL` of one of its limits, or the cursor tap within it of 0: there the sequential
    procedure branches and its figure steps between the branches, so that rounding could decide it. Elsewhere the figure is
    continuous in the rounding of the arithmetic."""
    wx, wn, bx, bn = limits
    pos = lay.pos
    nf, n_isi = js.YP.shape
    m, k = pos.shape
    n, Nb = nf + m, js.Hb.shape[0]
    at = pos * k + np.arange(k)                                     # each floating tap's entry of an (n_isi, k) array, raveled
    h0F, h0G = js.h0[:nf], js.h0[nf:][pos]                          # (nf,), (m, k)
    HbF, HbG = js.Hb[:, :nf], js.Hb[:, nf:][:, pos]                 # (Nb, nf), (Nb, m, k)

    def cursor(x):                                                  # h0 . x per placement
        return h0F @ x[:nf] + np.sum(h0G * x[nf:], axis=0)

    def feedback(x):                                                # Hb x per placement, (Nb, k)
        return HbF @ x[:nf] + np.sum(HbG * x[nf:], axis=1)

    V = np.empty((n, 1 + Nb, k))                                    # R^-1 h0 and R^-1 Hb' of every placement
    with np.errstate(divide="ignore", invalid="ignore"):
        V[nf:] = _floating_solve(js, lay)
    dense = np.zeros((1 + Nb) * n_isi * k)                          # the floating taps on their positions, (1 + Nb, n_isi, k)
    dense[(at + np.arange(0, (1 + Nb) * n_isi * k, n_isi * k)[:, None, None]).ravel()] = V[nf:].transpose(1, 0, 2).ravel()
    V[:nf] = js.Yr[:, :, None] - (js.YP @ dense.reshape(1 + Nb, n_isi, k)).transpose(1, 0, 2)
    v1, V2 = V[:, 0], V[:, 1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        z = v1
        if Nb:                                                      # (R - Hb'Hb)^-1 h0, by Woodbury
            G = np.stack([feedback(V2[:, i]) for i in range(Nb)], axis=1)       # G[j, i] = Hb_j R^-1 Hb_i'
            if Nb == 1:
                c = feedback(v1) / (1.0 - G[0])
            else:
                try:
                    c = np.linalg.solve(np.moveaxis(np.eye(Nb)[:, :, None] - G, -1, 0), feedback(v1).T[:, :, None])[:, :, 0].T
                except np.linalg.LinAlgError:
                    c = np.full((Nb, k), np.nan)
            z = v1 + np.sum(V2 * c, axis=1)
        q = cursor(z)
        free = 1.0 / q - 1.0                                        # the error of the taps without limits, over sigma_X^2
        w = z / q                                                   # (178A-33)
        b = feedback(w)
        blim = np.fmin(bx, np.fmax(bn, b))                          # (178A-34)
        clipped = np.any(blim != b, axis=0)
        if clipped.any():                                           # (178A-35): (1 + lambda) R^-1 h0 + R^-1 Hb' blim
            u = np.sum(V2 * blim, axis=1)
            w = np.where(clipped, (1.0 - cursor(u)) / cursor(v1) * v1 + u, w)
        scale = np.abs(w[dw]) if limit_scale == "abs" else w[dw]    # (178A-36), relative to the cursor tap
        hi, lo = wx * scale, wn * scale
        hi[dw], lo[dw] = np.inf, -np.inf
        wlim = np.fmin(hi, np.fmax(lo, w))
        changed = np.any(wlim != w, axis=0)
        tol = JOINT_LIMIT_TOL * np.abs(scale)
        near = np.any((np.abs(w - hi) <= tol) | (np.abs(w - lo) <= tol), axis=0)
        undecided = (clipped & near) | (np.abs(w[dw]) <= JOINT_LIMIT_TOL * np.max(np.abs(w), axis=0))
        wn1 = wlim / cursor(wlim)                                   # unit cursor gain
        w = np.where(changed, wn1, w)
        if Nb:                                                      # b = Hb w, clipped
            blim = np.where(changed, np.fmin(bx, np.fmax(bn, feedback(wn1))), blim)
        W = np.zeros((nf + n_isi) * k)                              # the taps on their positions, (nf + n_isi, k)
        W[: nf * k] = w[:nf].ravel()
        W[nf * k + at.ravel()] = w[nf:].ravel()
        W = W.reshape(nf + n_isi, k)
        e2 = np.sum((js.R @ W) * W, axis=0) + 1 + np.sum(blim * blim, axis=0) - 2 * cursor(w) - 2 * np.sum(feedback(w) * blim, axis=0)
        fom = np.asarray(E.snr_db(signal, np.sqrt(sigma_X2 * e2)), dtype=float)   # (178A-37)
    return fom, undecided | ~(np.isfinite(fom) & np.isfinite(free) & (free > 0))


def _limit_column(v, n, fill):
    """A tap limit as :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe` reads it, one per tap, as a column."""
    v = np.full(n, fill) if v is None else np.broadcast_to(np.asarray(v, dtype=float), (n,))
    return v[:, None]


def _joint_bank_choice(h, rn, rhh, Nb, d, n_fixed, n_isi, bank_size, n_banks, limits, sigma_X2, dw, signal, limit_scale="abs"):
    """The placement of the floating Rx FFE groups that :func:`_joint_bank_search` chooses, found from every placement's figure of
    merit at once (:func:`_joint_scores`); None where those figures cannot decide it.

    They decide it when no placement is undecided and the best figure is above every other by more than :data:`JOINT_TIE_DB`. The
    reference search chooses the first placement of the highest figure among its own scores, which differ from these by rounding
    (and by the last bits a batch's layout gives, :func:`_floating_bank_search`), far less than that margin; a placement it prunes
    has a bound, and so a figure, below its best. So where these figures decide, it chooses the same placement. As a check of the
    arithmetic the deciding placements (the best and the next) are also solved as :func:`mmse_rxffe` solves one
    (:func:`_mmse_solve`), and the choice is left to the reference search if a figure differs from that by more than a quarter of
    the margin. Returns the sorted positions, empty when no group fits.

    The arguments are :func:`_floating_bank_search`'s, with ``n_fixed`` the fixed taps (``cmx + 1 + cpx``), ``bank_size`` and
    ``n_banks`` the groups' (``N_bf``, ``N_bg``) and ``signal`` ``R_LM / (L - 1)``; the tap limits by Annex 178A's sequential
    procedure (``method="sequential"`` of :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe`)."""
    lay = _joint_layout(n_isi - bank_size + 1, bank_size, n_banks)
    placements = lay.placements
    k, m = placements.shape
    if k == 0:
        return np.zeros(0, dtype=int)
    n_u, n = n_fixed + n_isi, n_fixed + m
    if min(np.size(rhh), np.size(rn)) < n_u or any(np.iscomplexobj(x) for x in (h, rn, rhh)):
        return None
    wmax, wmin, bmax, bmin = limits
    columns = (_limit_column(wmax[:n], n, np.inf), _limit_column(wmin[:n], n, -np.inf), _limit_column(bmax, Nb, np.inf),
               _limit_column(bmin, Nb, -np.inf))
    try:
        js = _joint_system(np.asarray(h, dtype=float), np.asarray(rn), np.asarray(rhh), int(Nb), int(d), int(n_fixed), int(n_isi),
                           sigma_X2, bank_size)
    except np.linalg.LinAlgError:
        return None
    fom, undecided = np.full(k, np.nan), np.ones(k, dtype=bool)        # a placement left unscored is undecided
    for start in range(0, k, JOINT_SCORE_CHUNK):
        part = slice(start, start + JOINT_SCORE_CHUNK)
        sub = lay if k <= JOINT_SCORE_CHUNK else _JointLayout(lay.placements[part], *(a[..., part] for a in lay[1:]))
        fom[part], undecided[part] = _joint_scores(js, sub, columns, dw, signal, sigma_X2, limit_scale)
    if undecided.any():
        return None
    best = int(np.argmax(fom))
    rows = [best]
    if k > 1:
        others = fom.copy()
        others[best] = -np.inf
        rows.append(int(np.argmax(others)))
        if not fom[best] - fom[rows[1]] > JOINT_TIE_DB:
            return None
    taps = np.concatenate([np.tile(np.arange(n_fixed), (len(rows), 1)), placements[rows] + n_fixed], axis=1)
    check = np.asarray(_mmse_solve(h, rn, rhh, Nb, d, taps, limits, sigma_X2, dw, signal, None, "sequential", limit_scale)[1],
                       dtype=float)
    if not np.all(np.abs(check - fom[rows]) <= JOINT_TIE_DB / 4):
        return None
    return placements[best].copy()


def mmse_rxffe(psd, sbr, cursor_1based, par, *, noise_autocorr=None) -> Rec:
    """MMSE Rx FFE (with floating banks) and DFE against the noise autocorrelation (802.3 178A).

    The tap limits follow ``par.run.mmse_tap_limits`` (default ``"sequential"``, Annex 178A's procedure;
    ``"constrained"`` for design exploration; see :attr:`SheetSetup.mmse_tap_limits
    <linkelf.engines.statistical.setup.SheetSetup>` and :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe`).
    Returns a record with ``C`` (taps, cursor 1), ``FOM`` (dB), ``sigma_e``, ``blim`` (DFE taps),
    ``floating_tap_locations`` (1-based) and ``Nw``.

    ``noise_autocorr``: the noise autocorrelation at the Rx FFE's input in V^2, UI lags 0, 1, ...; at least as many
    lags as the FFE spans. For a caller whose noise comes as an autocorrelation, white or coloured. None: the
    candidate's own, from ``psd.S_n``.
    """
    method = str(par.run.mmse_tap_limits or "sequential")
    limit_scale = "signed" if quirks(par).mmse_signed_limits else "abs"  # quirk eq-mmse-inverted-limits
    L, fb = par.signal.n_levels, par.signal.f_baud_hz
    sigma_X2 = E.pam_symbol_power(L)
    M = int(par.signal.samples_per_ui)
    cmx, cpx, n_ui = int(par.ffe.cmx), int(par.ffe.cpx), int(par.ffe.noise_ui)
    h, dh = E.ui_pulse(sbr, int(cursor_1based) - 1, M, n_ui)
    dw = cmx
    Nfix = cmx + 1 + cpx
    floating = par.dfe.n_bg != 0
    if floating:
        Nmax, n_float = int(par.dfe.n_bmax), int(par.dfe.n_bf * par.dfe.n_bg)
        Nw = dw + Nmax + 1
    else:
        Nw, n_float = Nfix, 0
    wmax, wmin = E.ffe_tap_limits(cmx, cpx, par.ffe.pre_tap1_max, par.ffe.post_tap1_max, par.ffe.tapn_max,
                                  n_floating=n_float, floating_max=par.dfe.bmaxg if floating else 0.0)
    limits = (wmax, wmin, fvec(par.dfe.bmax), fvec(par.dfe.bmin))
    Nb = int(par.dfe.n_taps)
    d = dw + dh
    if dh - dw + Nw > h.size:
        raise ValueError(f"num_ui_RXFF_noise ({n_ui}) is too small")
    if noise_autocorr is None:
        rn = E.psd_to_autocorr(psd.S_n, fb)[:Nw]
    else:
        rn = fvec(noise_autocorr)[:Nw]
        if rn.size < Nw:
            raise ValueError(f"noise_autocorr has {rn.size} lags, the Rx FFE spans {Nw}")
    rhh = E.pulse_autocorr(h, Nw)
    taps = np.arange(Nfix)
    offsets = np.zeros(0, dtype=int)
    if floating:
        if str(par.ffe.float_ctl).lower() == "isi":
            hisi = h[dh + 1: dh - dw + Nw]
            offsets = np.sort(E.find_banks(hisi, cpx, Nmax, int(par.dfe.n_bf), int(par.dfe.n_bg), np.inf, par.dfe.bmaxg))
        else:
            offsets = _floating_bank_search(par, h, rn, rhh, Nb, dw, d, limits, sigma_X2, max(Nmax - cpx, 0),
                                            method, limit_scale) + cpx
        taps = np.concatenate([taps, offsets + cmx + 1])
    sigma_e, fom, w, blim = _mmse_solve(h, rn, rhh, Nb, d, taps, limits, sigma_X2, dw, par.signal.rlm / (L - 1),
                                        method=method, limit_scale=limit_scale)
    craw = w / w[dw]
    r = Rec(sigma_e=sigma_e, FOM=fom)
    if floating:
        r.floating_tap_locations = offsets + cmx + 2.0
        r.C = E.place_taps(craw, taps, Nmax + int(par.ffe.pre_len) + 1)
    else:
        r.floating_tap_locations = np.zeros(0)
        r.C = craw
    r.blim = blim
    r.Nw = float(taps.size)
    return r


def mmse_fom_bounds(sbr, cursors_1based, par, rx_psd, xt_psd, tx_pulse, *, memo=None):
    """Upper bounds on the MMSE figure of merit of candidates that share a CTLE and a Tx FFE setting, one per sampling instant.

    Each bound is the figure of the Rx FFE and DFE solved without tap limits on every tap position the Rx FFE may hold (the fixed
    taps and every position a floating tap may take, up to the highest allowed index, 178A.1.8.1), against the noise of
    178A.1.7 without the quantization noise: S_rn, S_in, S_xn, S_tn and S_jn (IEEE P802.3dj D3.3 Equations (178A-17) to
    (178A-24), a draft). It bounds the candidate's figure from above (:func:`mmse_rxffe`): the taps of any placement and of either
    tap-limit method are a feasible point of the same cost with unit cursor gain, and the left-out noise only adds to the error.
    The pulse's autocorrelation is computed by FFT, so a bound agrees with the same solve on :func:`mmse_rxffe`'s terms to about
    1e-12 dB; a search keeps a margin above that.

    Parameters
    ----------
    sbr : array_like
        The THRU pulse with CTLE and Tx FFE (the Tx FFE scope's ``sbr_tx``).
    cursors_1based : array_like of int
        Sampling instants, 1-based samples of ``sbr``.
    par : Parameters
        The search's working records.
    rx_psd, xt_psd : Rec
        :func:`~linkelf.engines.statistical.noise.psd_rx_sources` of the CTLE setting and
        :func:`~linkelf.engines.statistical.noise.xtalk_sources` of the Tx FFE setting.
    tx_pulse : array_like
        :func:`~linkelf.engines.statistical.noise.tx_noise_pulse` of the CTLE setting.
    memo : CandidateMemo, optional
        The CTLE setting's memo: the Tx noise spectrum by sampling phase is shared with the candidates.

    Returns
    -------
    numpy.ndarray
        One bound in dB per instant.
    """
    from linkelf.core.analysis import slicer_noise as SLN
    from linkelf.core.operators import distributions as P

    sbr = fvec(sbr)
    cursors = np.atleast_1d(np.asarray(cursors_1based, dtype=int)) - 1
    M, L, num_ui = int(par.signal.samples_per_ui), int(par.signal.n_levels), int(par.ffe.noise_ui)
    fb = par.signal.f_baud_hz
    power = P.pam_power(L)
    sigma_X2 = E.pam_symbol_power(L)
    dw = int(par.ffe.cmx)
    Nw = dw + int(par.dfe.n_bmax) + 1 if par.dfe.n_bg != 0 else dw + 1 + int(par.ffe.cpx)
    Nb = int(par.dfe.n_taps)
    base = np.asarray(rx_psd.S_rn) + np.asarray(rx_psd.S_in) + np.asarray(xt_psd.S_xn)
    span = int(par.dfe.n_taps) if truth(par.noise.limit_jitter_to_dfe_span) else None
    S = np.empty((cursors.size, num_ui))
    for i, c in enumerate(cursors.tolist()):
        tn = None if memo is None else memo.tx_noise.get(c % M)
        if tn is None:
            S_tn = SLN.tx_noise_psd(tx_pulse, c % M, M, num_ui, par.run.snr_tx_db, fb, symbol_power=power ** par.tx.snr_tx_on_signal)
            tn = S_tn, SLN.psd_rms_v(S_tn, fb / num_ui)
            if memo is not None:
                memo.tx_noise[c % M] = tn
        S[i] = base + tn[0]
    h_j = np.stack([JV.jitter_response(sbr, c, M, num_ui, dfe_span_ui=span) for c in cursors.tolist()])
    S += JV.jitter_to_voltage_psd(h_j, np.hypot(par.noise.a_dd_ui, par.noise.sigma_rj_ui), power, fb)
    rn = E.psd_to_autocorr(S, fb)[:, :Nw]
    # the UI-spaced pulses, one row per instant, cut after the last sample any row holds
    first, phases = cursors // M, cursors % M
    n_ui = min(max(-(-(sbr.size - int(p)) // M) for p in set(phases.tolist())), num_ui)   # as E.ui_pulse cuts at num_ui
    H = np.zeros((cursors.size, max(n_ui, int(first.max()) + Nb + 2)))
    for i, p in enumerate(phases.tolist()):
        row = sbr[p::M][:n_ui]
        H[i, : row.size] = row
    n2 = 1 << int(np.ceil(np.log2(2 * H.shape[1] + Nw)))
    spectrum = np.fft.rfft(H, n2, axis=-1)
    rhh = np.fft.irfft(spectrum * spectrum.conj(), n2, axis=-1)[:, :Nw]
    taps = np.arange(Nw)
    lag = np.abs(taps[:, None] - taps[None, :])
    R = rhh[:, lag] + rn[:, lag] / sigma_X2
    d = first + dw                                                      # the decision delay of each instant
    cols = np.arange(H.shape[1])

    def at(index):                                                      # H[i, index[i, ...]], zero outside the pulse
        ok = (index >= 0) & (index < H.shape[1])
        return np.where(ok, np.take_along_axis(H, np.clip(index, 0, cols[-1]).reshape(H.shape[0], -1), axis=1).reshape(index.shape), 0.0)

    h0 = at(d[:, None] - taps[None, :])
    Hb = at(d[:, None, None] + 1 + np.arange(Nb)[None, :, None] - taps[None, None, :])
    s = E.MmseSystem(R, h0, Hb)
    t = E.mmse_ffe_dfe(*s)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(E.snr_db(par.signal.rlm / (L - 1), E.mmse_error(*s, *t, sigma_X2)), dtype=float)


def zero_forcing_rxffe(pulse, par, cursor_1based=None):
    """Zero-forcing Rx FFE with floating banks: ``(taps, floating offsets 1-based)``.

    With a DFE the target keeps the first post-cursor, limited in magnitude to b_max(1) times the cursor's magnitude, so that a
    pulse and its negation (an inverting link) take the same taps. The cursor, when not given, is the pulse's largest
    sample: a normal polarity is taken."""
    v = fvec(pulse)
    ix = int(np.argmax(v)) + 1 if cursor_1based is None else int(cursor_1based)
    cmx = int(par.ffe.cmx)
    cpx = int(par.dfe.n_bmax) if par.dfe.n_bg != 0 else int(par.ffe.cpx)
    spui = int(par.signal.samples_per_ui)
    h, i = E.ui_pulse(v, ix - 1, spui)
    if ix >= v.size:
        i = int(np.argmax(h))  # the UI peak when the instant is the last sample
    if str(par.ffe.opt_method).upper() == "WIENER-HOPF":
        raise NotImplementedError("Wiener-Hopf Rx FFE is not defined in COM 4.17.0")
    target = np.zeros(cmx + cpx + 1)
    target[cmx] = h[i]
    if par.dfe.n_taps != 0 and cpx > 0:
        nxt = h[i + 1] if i + 1 < h.size else 0.0
        target[cmx + 1] = min(vec(par.dfe.bmax)[0] * abs(target[cmx]), abs(nxt)) * np.sign(nxt)   # |cursor|: an inverting link's too
    c, VV = E.zf_ffe(h, i, cmx, cpx, target=target)
    search = c if str(par.ffe.float_ctl).lower() == "taps" else VV[cmx, :]
    idx = E.find_banks(search, int(par.dfe.n_tail_start) - 1, int(par.dfe.n_bmax), int(par.dfe.n_bf),
                       int(par.dfe.n_bg), c[cmx], par.dfe.bmaxg) + 1.0
    cmod = c / c[cmx] if str(par.ffe.tap_constraint).lower() == "unity cursor" else c
    cmod = E.quantize_taps(cmod, par.ffe.stepz)
    if idx.size:
        idx = np.sort(idx)
        pos = (cmx + idx).astype(int)
        kept = np.concatenate([np.arange(cmx + int(par.ffe.cpx) + 1), pos])
        kept = kept[kept < cmod.size]
        cmod = E.place_taps(cmod[kept], kept, max(cmod.size, int(pos.max()) + 1))
    return cmod, idx


def rxffe_illegal(C, par) -> bool:
    """Whether Rx FFE taps break the profile's tap limits."""
    C = np.atleast_1d(np.asarray(C))
    return bool(E.ffe_limits_violated(C, int(par.ffe.cmx), n_pre=par.ffe.pre_len,
                                      n_post=par.ffe.post_len, cursor_min=par.ffe.main_cursor_min,
                                      pre1_max=par.ffe.pre_tap1_max, post1_max=par.ffe.post_tap1_max,
                                      tapn_max=par.ffe.tapn_max))


def rx_ffe(sbr, cand, chans, par, rx_psd=None, xt_psd=None, tx_pulse=None, phases=None, memo=None, *,
           method=None, clip=None, noise_autocorr=None):
    """Solve the candidate's Rx FFE and apply it. Returns the equalized pulse, or None when illegal.

    Sets ``C``, ``floating_tap_locations``, ``FOM`` (MMSE), ``PSD_results`` and ``MMSE_results`` on
    the candidate record. With ``phases`` the pulse is computed at those sampling phases only.
    ``memo``: :class:`linkelf.engines.statistical.noise.CandidateMemo`. ``method``: ``"MMSE"`` or anything else for
    zero forcing; None takes the run's (``par.ffe.opt_method``). ``clip``: the ADC clip solver of the noise spectra
    (:func:`~linkelf.engines.statistical.noise.psd_candidate`). ``noise_autocorr``: see :func:`mmse_rxffe`.
    """
    if str(par.ffe.opt_method if method is None else method).upper() == "MMSE":
        psd = SN.psd_candidate(rx_psd, xt_psd, sbr, cand.cursor_i, par, chans, tx_pulse, memo=memo, clip=clip)
        mmse = mmse_rxffe(psd, sbr, cand.cursor_i, par, noise_autocorr=noise_autocorr)
        C, locations, fom = mmse.C, mmse.floating_tap_locations, mmse.FOM
    else:
        C, locations = zero_forcing_rxffe(sbr, par, cand.cursor_i)
        psd, mmse, fom = cand.get("PSD_results"), None, 0.0
    if not truth(par.run.rx_ffe_with_mmse) and rxffe_illegal(C, par):
        return None
    cand.C, cand.floating_tap_locations, cand.FOM, cand.PSD_results, cand.MMSE_results = C, locations, fom, psd, mmse
    return ffe_on_pulse(C, par.ffe.cmx, par.signal.samples_per_ui, sbr, phases, circular=quirks(par).circular_ffe)


# ------------------------------------------------------------------ DFE

def dfe(sbr, cand, par, do_c2m, t_o, *, placement="contiguous"):
    """DFE taps of the candidate (fixed, floating banks, tail-RSS limit) and the cursors left over.

    ``placement``: how the floating banks are placed (:func:`linkelf.core.signal.dsp.taps.floating_dfe`):
    ``"contiguous"`` or ``"ck_greedy"`` (802.3ck 93A.1.6.1), selected by the profile's annex: an option
    of the DFE solver (:mod:`linkelf.engines.statistical.solvers`).

    Sets ``dfetaps``, ``floating_tap_coef``, ``floating_tap_locations`` (floating DFE),
    ``tail_RSS`` and ``excess_dfe_cursors`` on ``cand``; returns ``(use_bmax, use_bmin)``, the tap
    limits in force.
    """
    sbr = fvec(sbr)
    cur = int(cand.cursor_i) - 1
    M, ndfe = int(par.signal.samples_per_ui), int(par.dfe.n_taps)
    v0 = sbr[cur]
    cursors = E.postcursors(sbr, cur, M, ndfe)
    coef = np.array([])
    if truth(par.dfe.floating):
        f = E.floating_dfe(sbr[cur + M:: M], int(par.run.n_dfe_passed), int(par.dfe.n_bf), int(par.dfe.n_bg),
                           int(par.dfe.n_bmax), par.dfe.bmaxg, v0, delta=par.dfe.step, placement=placement)
        extra = f.limits[int(par.run.n_dfe_passed): int(par.dfe.n_bmax)]
        use_bmax = np.concatenate([fvec(par.dfe.bmax), extra])
        use_bmin = np.concatenate([fvec(par.dfe.bmin), -extra])
        cand.floating_tap_locations = f.positions + 1.0
        coef = f.taps
    else:
        use_bmax, use_bmin = par.dfe.bmax, par.dfe.bmin
    d = E.dfe_taps(cursors, v0, fvec(use_bmax), fvec(use_bmin), delta=par.dfe.step)
    tail_rss = 0.0
    nt = int(par.dfe.n_tail_start)
    if nt != 0 and d.taps.size >= nt:
        t = E.tail_rss_limits(d.taps, use_bmax, use_bmin, nt - 1, par.dfe.b_float_rss_max)
        tail_rss, use_bmax, use_bmin = t.rss, t.b_max, t.b_min
        d = E.dfe_taps(cursors, v0, fvec(use_bmax), fvec(use_bmin), delta=par.dfe.step)
    target = E.postcursors(sbr, cur, M, ndfe, offset=-int(t_o)) if truth(do_c2m) else cursors
    cand.dfetaps = d.taps
    cand.floating_tap_coef = coef
    cand.tail_RSS = tail_rss
    cand.excess_dfe_cursors = target - d.cancelled
    return use_bmax, use_bmin


# ------------------------------------------------------------------ noise and figure of merit

def _jitter_response(sbr, cursor, M, par):
    """h_J of the candidate's equalized pulse (:func:`linkelf.core.analysis.jitter_to_voltage.jitter_response`).

    Reading of the text (P802.3dj D3.3 178A.1.9.3, the dual-Dirac paragraph, a draft): the slope at the
    feed-forward filter's output is computed "with Equation (178A-23) substituting h^(J)(n) for h^(k)(n)", but (178A-23) has
    no h^(k)(n); it is read as Equation (178A-41), the feed-forward filter applied to h^(J)(n), which taking the slope of the
    equalized pulse gives. The text cites 93A.1.7.3 for the procedure, which 93A.1.7.1 defines."""
    if truth(par.noise.limit_jitter_to_dfe_span):
        span = int(par.dfe.n_taps)
        return JV.jitter_response(sbr, cursor, M, span + 2, dfe_span_ui=span)
    start = cursor % M or M
    return JV.jitter_response(sbr, cursor, M, len(range(start, sbr.size - 1, M)))  # every UI to the end


def _rxffe_response(C, par, f_hz):
    cmx, cpx = int(par.ffe.cmx), int(par.ffe.cpx)
    delays = np.arange(-cmx, cpx + 1)
    return E.fir_response(vec(C)[: delays.size], np.exp(-2j * np.pi * np.outer(f_hz / par.signal.f_baud_hz, delays)))


def dfe_bank_placement(par) -> str:
    """The floating DFE bank placement of the run: the annex's (``par.run.dfe_bank_placement``, default ``"contiguous"``), as
    the DFE solver's option. Only :func:`~linkelf.engines.statistical.solvers.from_parameters` reads it.

    A verification switch (``eq-floating-bank-search``):
    it gives ``"contiguous"`` whatever the annex."""
    if quirks(par).floating_bank_search:
        return "contiguous"
    return str(par.run.dfe_bank_placement or "contiguous")


def fom_xtalk_model(par) -> str:
    """The FOM crosstalk model of the run: the annex's (``par.run.fom_xtalk_model``, default ``"spectral"``), as
    :class:`~linkelf.engines.statistical.objective.SignalToNoise`'s option. Only
    :func:`~linkelf.engines.statistical.solvers.from_parameters` reads it.

    A verification switch (``noise-fom-xtalk-icn``): it
    gives ``"spectral"`` whatever the annex."""
    if quirks(par).fom_xtalk_spectral:
        return "spectral"
    return str(par.run.fom_xtalk_model or "spectral")


def candidate_noise(cand, sbr, settings, chans, par, *, xtalk, stop=None):
    """Noise terms of the candidate and their RSS (802.3 93A).

    Sets ``sigma_isi``, then ``h_J``, ``sigma_TX``, ``ISI_N``, ``sigma_N`` and ``total_noise_rms`` on ``cand``.

    ``xtalk``: the crosstalk term's ``model`` (:func:`~linkelf.engines.statistical.noise.fom_xtalk_sigma_v`).
    ``stop``: called once ``sigma_isi`` is known. True ends the budget there, and the rest of ``cand`` is left as it
    was. Returns whether it did.
    """
    sbr = fvec(sbr)
    M, L = int(par.signal.samples_per_ui), int(par.signal.n_levels)
    power = par.signal.sigma_x ** 2
    txffe = vec(cand.txffe)
    h_j = _jitter_response(sbr, int(cand.cursor_i) - 1, M, par)
    cursor_v = (L - 1) * cand.A_s
    if truth(par.tx.snr_with_c0):
        cursor_v = cursor_v / txffe[int(par.run.cursor_index) - 1]
    sigma_tx = NB.tx_noise_rms_v(cursor_v / par.signal.rlm, par.run.snr_tx_db)
    isi = np.concatenate([vec(cand.precursors), vec(cand.excess_dfe_cursors), vec(cand.far_cursors)])
    sigma_isi = NB.isi_rms_v(isi, power)
    isi_n = NB.isi_rms_v(vec(cand.far_cursors), power)
    cand.sigma_isi = sigma_isi
    if stop is not None and stop():
        return True
    mmse = truth(par.run.rx_ffe_with_mmse)
    sigma_j = NB.jitter_rms_v(h_j, np.hypot(par.noise.a_dd_ui, par.noise.sigma_rj_ui), power)
    if truth(par.calibration.rx):
        sigma_xt = 0.0
    elif not truth(par.ffe.use):
        sigma_xt = SN.fom_xtalk_sigma_v(txffe, par, chans, model=xtalk, unsquared_equalizers=quirks(par).xtalk_weight_unsquared,
                                        normalize_by_f2=quirks(par).icn_f2_normalization)
    elif str(par.ffe.opt_method) != "MMSE":
        sigma_xt = SN.fom_xtalk_sigma_v(txffe, par, chans, cand.C, model=xtalk, unsquared_equalizers=quirks(par).xtalk_weight_unsquared,
                                        normalize_by_f2=quirks(par).icn_f2_normalization)
    else:
        sigma_xt = cand.PSD_results.S_xn_rms
    sigma_n = cand.sigma_N
    if not mmse and truth(par.ffe.use):
        f_hz = fvec(chans[0].faxis)
        H = vec(settings.H_r) * vec(cand.H_ctf) * _rxffe_response(cand.C, par, f_hz)
        sigma_n = float(NB.rx_noise_rms_v(f_hz, par.noise.eta_0_v2_per_ghz / 1e9, H, psd_shape=fvec(settings.H_sy)))
    if mmse:
        total = NB.noise_rss_v([sigma_isi, cand.PSD_results.S_n_rms, cand.sigma_ne])
    else:
        total = NB.noise_rss_v([sigma_isi, sigma_j, sigma_xt, sigma_n, sigma_tx, cand.sigma_ne])
    cand.h_J, cand.sigma_TX, cand.ISI_N, cand.sigma_N, cand.total_noise_rms = h_j, sigma_tx, isi_n, sigma_n, total
    return False


# ------------------------------------------------------------------ the PDFs' bin

#: the least bin of a run's interference and noise PDFs, as a share of the pulse's peak: 0.1 % of the
#: signal amplitude down to here and no further, so that a cursor sample near zero cannot make a PDF of unbounded size. 0.1 % of the
#: signal amplitude is below it only where the signal amplitude is below 0.1 % of the peak; on every gate case and recorded run it is
#: at least 4 times above it, so it sets no bin there.
PDF_BIN_FLOOR = 1e-6


class PdfBin(NamedTuple):
    """The bin of a run's PDFs, from :func:`pdf_bin`.

    Attributes
    ----------
    bin_v : float
        The bin, in V.
    floored : bool
        Whether the floor set it: 0.1 % of the signal amplitude was below :data:`PDF_BIN_FLOOR` of the peak (and below the largest
        bin), so the bin is larger than the rule gives.
    rule_v : float
        What the rule alone gives: the smaller of 0.1 % of the signal amplitude and the largest bin; the bin itself unless
        ``floored``.
    """

    bin_v: float
    floored: bool
    rule_v: float


def pdf_bin(signal_v, peak_v, bin_v, *, forced=False) -> PdfBin:
    """The bin of the interference and noise PDFs: 0.1 % of the signal amplitude, at most ``bin_v``, and at least
    :data:`PDF_BIN_FLOOR` of the peak.

    IEEE Std 802.3-2022 93A.1.7.1, NOTE 1, recommends an amplitude step of at most 0.1 % of A_s or 0.01 mV, whichever is the
    smaller, since the step's quantization error grows through the convolutions; IEEE P802.3dj D3.3 178A.1.9.2, NOTE 1 (a draft),
    at most 0.1 % of A_s. Neither text sets a least step. The rule alone has none either, so a signal amplitude near zero (a
    sampling instant far from the pulse's main cursor, as a reference link's sampler at its neutral phase has) makes a bin near
    zero, and the PDFs of the run grow without bound: a PDF of a sum of symbols times K samples h_k (Equation (93A-39)), its levels
    within +-1, spans 2 sum |h_k|, which is at most 2 sum |h_k| / bin + K + 1 bins (a bin a sample for the rounding to the grid).
    The floor holds that at 2 / :data:`PDF_BIN_FLOOR` bins per unit of sum |h_k| over the peak (which is at most the pulse's length
    in UI), and K + 1; a Gaussian of sigma cut at +-k sigma at most 2 k sigma / (:data:`PDF_BIN_FLOOR` peak) + 1 bins. A candidate of a search below the floor is scored on it, not refused;
    a run says once that the floor set a bin it reports (the walk, the pattern path, a package case's final figures), not per
    candidate.

    Parameters
    ----------
    signal_v : float
        The signal amplitude the rule reads, in V: A_s of Equation (93A-31), or on the pattern path the least distance of a level's
        mean to its threshold.
    peak_v : float
        The amplitude the PDFs' support scales with, in V: the largest magnitude of the equalized pulse, or on the pattern path half
        the spread of the decision samples.
    bin_v : float
        The largest bin, in V (the sheet's ``PDF bin size``).
    forced : bool, default False
        The sheet's ``Force PDF bin size``: the bin is ``bin_v``, whatever the signal.

    Returns
    -------
    PdfBin
        With no floor reached, the rule's bin, the same value as min(signal_v / 1000, bin_v) to the bit.

    Examples
    --------
    >>> pdf_bin(0.3, 0.9, 1e-5)                      # 0.1 % of A_s above the largest bin: the largest bin
    PdfBin(bin_v=1e-05, floored=False, rule_v=1e-05)
    >>> pdf_bin(0.003, 0.09, 1e-5).bin_v             # 0.1 % of A_s
    3e-06
    >>> b = pdf_bin(1e-12, 0.9, 1e-5)                # a cursor sample near zero: held at the floor
    >>> b.floored, b.bin_v == PDF_BIN_FLOOR * 0.9, b.rule_v
    (True, True, 1e-15)
    >>> pdf_bin(1e-12, 0.9, 1e-5, forced=True).bin_v
    1e-05
    """
    if forced:
        return PdfBin(bin_v, False, bin_v)
    rule = min(signal_v / 1000, bin_v)
    least = min(PDF_BIN_FLOOR * peak_v, bin_v)
    if rule < least:
        return PdfBin(least, True, rule)
    return PdfBin(rule, False, rule)


def _pdf_bin_warning(where, guard: PdfBin, signal_v, peak_v, *, sizes=None) -> str:
    """The one warning of a run whose reported PDFs took :func:`pdf_bin`'s floor; ``where`` names what took it. ``sizes``: the
    interference PDF's and the final PDF's bins, which the walk adds with that such a run is slow.

    Examples
    --------
    >>> _pdf_bin_warning("the walk", pdf_bin(1e-12, 0.9, 1e-5), 1e-12, 0.9)[:70]
    "the walk: the PDFs' bin is held at the floor, 1e-06 of the pulse's pea"
    >>> _pdf_bin_warning("the walk", pdf_bin(1e-12, 0.9, 1e-5), 1e-12, 0.9, sizes=(2360000, 2480000))[-60:]
    'e product of 1e10), so a run here takes seconds, not a tenth'
    """
    share = signal_v / peak_v if peak_v else float("nan")
    out = (f"{where}: the PDFs' bin is held at the floor, {PDF_BIN_FLOOR:g} of the pulse's peak ({guard.bin_v:.3g} V), above 0.1 % "
           f"of the signal amplitude ({signal_v:.3g} V, {share:.3g} of the peak: a sampling instant far from the main cursor?), so "
           "that the PDFs stay bounded; the figures read from them are coarser than the amplitude step the text recommends (IEEE "
           "Std 802.3-2022 93A.1.7.1 NOTE 1, IEEE P802.3dj D3.3 178A.1.9.2 NOTE 1)")
    if sizes is not None:
        isi, final = (int(n) for n in sizes)
        out += (f"; the interference PDF spans {isi:,} bins and the final one {final:,} (the convolutions of PDFs that large are "
                "taken by FFT above a size product of 1e10), so a run here takes seconds, not a tenth")
    return out


def figure_of_merit(cand, par, do_c2m, thru=None, sbr=None):
    """The candidate's FOM in dB (802.3 93A-36), or None when the candidate is dropped.

    With ``do_c2m`` (a timing window ``T_O`` and a VEO limit) the FOM is read from the eye: the
    candidate is dropped when a Gaussian estimate of the eye height is already below the limit
    (less 1 mV), otherwise the eye is scanned over the timing window (:func:`eye.eye_width`) and
    the noise amplitude is half the eye closure, on the PDFs' bin of :func:`pdf_bin` (a candidate below its floor is scored on it,
    and says nothing: the run's warning is its final figures').
    """
    if not truth(do_c2m):
        return E.snr_db(cand.A_s, cand.total_noise_rms)
    if MG.gaussian_eye_height_v(cand.A_s, cand.total_noise_rms, par.signal.der_target) <= par.search.min_veo_test_mv / 1000 - 0.001:
        return None
    from linkelf.core.operators import distributions as P
    from linkelf.engines.statistical import eye

    crest = None if par.noise.crest_factor == 0 else par.noise.crest_factor
    delta_y = pdf_bin(cand.A_s, float(np.max(np.abs(fvec(sbr)))), par.noise.bin_v, forced=truth(par.noise.force_bin)).bin_v
    noise = Rec(sigma_N=cand.sigma_N, sigma_TX=cand.sigma_TX,
                gaussian_half_span=SN.gaussian_half_span(par, crest, doubled=quirks(par).gaussian_span_doubled),
                ne_noise_pdf=P.pdf_delta(delta_y), cci_pdf=P.pdf_delta(delta_y))
    e = eye.eye_width(Rec(thru, eq_pulse_response=sbr), delta_y, cand.cursor_i, par, noise, partial=True)
    eh = e.top_v - e.bottom_v
    if eh <= par.search.min_veo_test_mv / 1000:
        return None
    with np.errstate(divide="ignore", invalid="ignore"):
        return 20 * np.log10(cand.A_s / ((cand.A_s * 2 - eh) / 2))
