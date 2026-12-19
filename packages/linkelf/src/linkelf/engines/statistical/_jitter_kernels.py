"""Each clock's jitter through its own kernel at the decision, as a walk takes it.

The annexes' slope term (Equation (93A-28)) moves each symbol's whole pulse by its own offset: it is the transmitter of
``jitter_mode="pulse"`` at the symbol point. Two other homes of an offset reach the decision otherwise:

- **A transmitter that moves its transitions** (``jitter_mode="edge"``, a driver's or a DAC's on a jittered clock): the waveform is
  sum_k d_k s(t - kT - tau_k T), d_k = a_k - a_(k-1), s the step response of everything after the point the jitter is applied at.
  Each offset is shared by the two symbols either side of its edge. At ``jitter_point="symbol"`` the steps are the symbols' and s
  holds the Tx FFE; at ``"output"`` the steps are the FFE output's, y_k - y_(k-1) with y = c * a, and s is the step response after
  the FFE (the symbols' filter is then the taps' steps, c_i - c_(i-1)).
- **A sampler ahead of a symbol-spaced Rx FFE**: the FFE does not change the jitter; it changes how the sampling offsets become
  voltage error. Each tap's sample is taken at its own UI's instant, so each is moved by its own offset and weighted by its tap and
  by the slope at its own sample (thesis Eq. 2.10); a walk that moves the whole window by one offset is right only for jitter slow
  against the FFE's span.

Every kind of offset takes its home's kernel. The random ones (a block's RJ, its timing spectra and what a clock recovery leaves of
them) take their own correlation from UI to UI (:func:`~linkelf.core.analysis.jitter_to_voltage.timing_correlation`) into the
variance (:func:`~linkelf.core.analysis.jitter_to_voltage.kernel_variance`): with no Tx FFE ahead of the jitter, an edge-mode
transmitter's is 2 sigma_X^2 sum s'^2 (R(0) - R(1) rho_s), the white extreme twice the step slope's sum of squares and the slow one
the pulse's. The bounded ones (a dual-Dirac, a bounded uncorrelated jitter, a duty-cycle distortion) take their exact law, the
transmitter's as a chain over its shared offsets and the sampler's enumerated over its taps' offsets, every pulse or step read where
its offset moves it (:func:`~linkelf.core.analysis.jitter_to_voltage.chain_pdf`), jointly with the residual interference of the same
symbols. A tone is taken at its peak in the walk's own law, as every tone is (:func:`~linkelf.engines.statistical.walk.clock_jitter`),
each symbol's coefficient at its own peak through its home's kernel; the error ratio reads it by its arcsine law (below, "A tone").
What a clock recovery adds of its own (its dither, hunting, rounding, an interpolator's tones) moves the sampling instant alike over the
FFE's span, as before.

A walk takes this form where it changes anything: an edge-mode transmitter with jitter, or a sampler with jitter ahead of an Rx FFE
of more than one tap (:func:`uses_kernels`). Elsewhere the slope term is this form exactly. A sheet's walk keeps its annex's terms.

**The error ratio** (:func:`kernel_error_ratio`). Given the symbols, a random offset's voltage error is Gaussian, of a variance
a^T Q a that depends on them: an edge moves only where the symbols step, and a sampler's offset is weighted by the waveform's slope
at its sample. The unconditional law is a mixture, with more weight in its tails than one Gaussian of the average variance, and the
patterns that close the eye are the ones whose variance is largest (a transition into the decided symbol both lowers the eye through
the post-cursor and moves with its edge). The walk's own figures (its PDF, the margin at the target) keep one Gaussian of the average
variance; the error ratio conditions on the symbols that matter most: the decided symbol at each level, and the neighbours with the
largest share of Q, enumerated, each pattern's interference law exact over the bounded offsets (:func:`~linkelf.core.analysis.
jitter_to_voltage.chain_pdf` with those symbols held) and its random error Gaussian in closed form, of the pattern's own variance
(Q's block over the held symbols, the rest of Q averaged over the other symbols). Its tails are a Gaussian's, so no offset's tail is
cut: a few points of a Gauss-Hermite rule in the chain would read the ratio 0.08 of the truth at 1e-5 when the random term is five
times the noise. Q is taken from the same moments as the variance (the hold's exact moves, the offsets' correlation), at the unmoved
instant: a bounded offset's move of the slope a random offset sees is left out (second order). Where the random offsets are read
exactly (white, below) it is not: each exactly read edge's white offset is read where its deterministic offsets put the edge, its
dual-Dirac points and a tone's phase (:func:`joint_moves`, read apart, a dual-Dirac of 0.1 UI
with 0.02 UI RMS read 0.91 of the time domain's count on the one-pole link with its 0.3 UI edge, and 1.35 with a sharp edge; read
together 0.998 and 0.99). Under a clock recovery the transmitter's random offsets are correlated (its error transfer) and stay in
the Gaussian term, at the unmoved instant: read so on the one-pole link, the same dual-Dirac and random jitter read 0.92 of the time
domain, and KR4's 0.05 UI with 0.01 UI RMS 1.00 at 2.4e-6 and 0.94 at 5e-9 (open).

Given the symbols, a white offset of a transmitter that moves its transitions is not Gaussian in volts: its edge's step bends over the
offset's range, so the error has one tail heavier than a Gaussian of its variance (on a one-pole link at 0.05 UI RMS one Gaussian
read 0.67 of the time domain's count at 1e-5). The error ratio reads the :data:`EXACT_OFFSETS` white offsets whose moves vary most
(the edges nearest the instant) exactly (:func:`white_moves`): each on a fine grid of its normal's weight to :data:`GRID_SIGMAS`
standard deviations, read as the hold moves its unit response, times its edge's step in the pattern (both symbols of its edge held),
convolved into the pattern's law, its share taken out of Q. A sampler's white offsets are read exactly too (:func:`white_sampler`):
each Rx FFE tap's sample takes its own offset, independent of the others', so given the held symbols the error is a sum over the taps
of independent terms, each tap's the pulse ahead of the FFE read where its offset puts the instant times the held symbols, less its
mean, on the same grid; their laws are convolved into the pattern's and their share over the held symbols taken out of Q (the symbols
not held stay in the Gaussian term by their average). Where a sampler's own jitter closes the eye this matters most: the decided
symbol's sample falls off the pulse's peak whichever way its offset moves it, an error with one tail no Gaussian of its moments
holds (at 0.23 UI RMS through a three-tap Rx FFE on the one-pole link one Gaussian given the symbols read 0.07 of the time domain's
count). Correlated offsets (a timing spectrum, a clock recovery's error transfer, what a loop adds of its own over the FFE's span) and
the other edges stay Gaussian.

**A tone**. What a clock recovery leaves of a periodic tone, A sin(2 pi f k T + phi) at UI k, has one phase for every
symbol: its offsets are not independent from edge to edge, and at any UI their law is the arcsine law of A sin, whose weight lies at
its extremes but not all at the peak. The walk's own law (its PDF, its margin) takes the tone at its peak, each symbol's coefficient
at its own, as the annexes take a dual-Dirac (the annex's form for the margin, not a bound: on a one-pole link at 1e-3 it read 0.92
and 0.49 of the time domain's count for a tone of 0.1 and 0.25 UI, the arcsine reading 0.96 to 1.00). The error ratio reads the
largest tone over its phase instead, as pulse mode's moved pulses read it (:func:`~linkelf.system.link_analysis.moved_jitter`): at
phases equally spaced over its period, each a deterministic offset of every edge (a transmitter's tone, through its hold,
:func:`tx_moves`) or of every Rx FFE tap's sample (a sampler's, :func:`sampler_moves`) at the tone's own value at its UI, read where
it puts the response, jointly with the bounded offsets and the symbols held, the error ratio the mean over the phases. Beyond first
order, so the decided symbol's own fall off the pulse's peak is counted (at a jitter tolerance's residual of 0.2 to 0.4 UI the slope
alone reads the tolerance high); at each UI the phases are the Gauss-Chebyshev nodes of the arcsine law. Other tones stay at their
peak. How many phases: the record holds :data:`TONE_PHASES_MAX`, nested, and the error ratio reads :func:`tone_phases` of them, 16
up to 128 by the tone's swing at the decision over the least Gaussian sigma of the patterns, u. Where the tone dominates at a low
error ratio the law peaks over about 1 / sqrt(u) of its period, and 16 phases fall short (at
u = 20 and 1e-12 they read 0.26 of the exact law); about 10 sqrt(u) hold it within 0.5 % from 1e-3 to 1e-17, and where 16 do the
reading is the 16 midpoints it was.

The walk's own law and its error ratio differ for a tone in two ways at once: the law takes it at its peak (every symbol's
coefficient at once) and to first order, through the slope at the instant, and the error ratio over its phase (arcsine) and by the
exact moves, the response read where each offset puts it. Neither is a bound on the other in general: the peak is pessimistic
against the phase, the slope optimistic against the exact moves once the decided symbol falls off its pulse's peak.
"""

from __future__ import annotations

from typing import NamedTuple

import math

import numpy as np

from linkelf.core.analysis import jitter_to_voltage as JV
from linkelf.core.analysis.jitter_to_voltage import _read, _read_moved
from linkelf.core.noise.jitter import BoundedJitter, DutyCycle, PeriodicJitter
from linkelf.core.operators.distributions import pdf_convolve, pdf_peak_distortion
from linkelf.engines.statistical.records import Rec

#: a symbol-spaced FFE's taps enumerated exactly in a sampler's bounded offsets: at most this many configurations, the rest of
#: its taps' offsets taken in the Gaussian term by their variance
MAX_CONFIGURATIONS = 256


def _taps(rxffe) -> np.ndarray:
    return np.ones(1) if rxffe is None else np.asarray(rxffe.taps, dtype=float)


def _jitter_on(block) -> bool:
    return block is not None and bool(float(getattr(block, "jitter_rj_ui", 0.0)) or float(getattr(block, "jitter_dd_ui", 0.0))
                                      or getattr(block, "jitter_extra", ()) or getattr(block, "jitter_sources", ()))


def uses_kernels(tx, sampler, rxffe) -> bool:
    """Whether a walk takes the link's jitter through each clock's own kernel (the module notes): an edge-mode transmitter with
    jitter, or a sampler with jitter ahead of an Rx FFE of more than one tap that is not 0."""
    edge = tx is not None and getattr(tx, "jitter_mode", None) == "edge" and _jitter_on(tx)
    window = rxffe is not None and np.count_nonzero(_taps(rxffe)) > 1 and _jitter_on(sampler)
    return bool(edge or window)


def _step(pulse, m) -> np.ndarray:
    """The step response of a sampled one-UI pulse: at each sample, the sum of the pulse there and every UI before it."""
    n = -(-pulse.size // m) * m
    return np.cumsum(np.r_[pulse, np.zeros(n - pulse.size)].reshape(-1, m), axis=0).ravel()


class TxKernel(NamedTuple):
    """A transmitter's jitter at the decision (:func:`tx_kernel`): ``unit`` the response each offset moves (a pulse, or a step),
    after the Rx FFE, at full rate, with ``tail`` samples of its settled value after it (a step) or of 0; ``weights`` the
    symbols' filter b; ``shift_ui`` how far the unit response's UIs lie from the symbols' (a Tx FFE's main tap, at the output
    point); ``form`` its name."""

    unit: np.ndarray
    weights: np.ndarray
    shift_ui: int
    form: str


def tx_kernel(tx, pulse_eq, one_ui_eq, m, pad_ui) -> TxKernel:
    """The kernel of a transmitter's offsets (the module notes): ``pulse_eq`` the through pulse at the decision (its Tx FFE in it, after
    the Rx FFE) and ``one_ui_eq`` the one-UI pulse with no Tx FFE, after the Rx FFE. A pulse-mode transmitter keeps the annexes'
    form, each symbol's whole pulse moved, at either point (the slope of the whole pulse; at the output point a time-domain run moves
    each UI of the FFE's output, which reads otherwise for fast jitter). ``pad_ui``: UIs added after the unit response, so that a
    read past its end finds a step settled and a pulse ended."""
    taps = np.asarray(tx.ffe_taps, dtype=float).ravel()
    edge = getattr(tx, "jitter_mode", None) == "edge"
    output = getattr(tx, "jitter_point", "output") == "output" and taps.size > 1
    if not edge:
        return TxKernel(np.r_[pulse_eq, np.zeros(pad_ui * m)], np.ones(1), 0, "pulse")
    if output:
        unit, b, shift, form = _step(one_ui_eq, m), np.r_[taps, 0.0] - np.r_[0.0, taps], _main(tx), "edge, output"
    else:
        unit, b, shift, form = _step(pulse_eq, m), np.array([1.0, -1.0]), 0, "edge, symbol"
    return TxKernel(np.r_[unit, np.tile(unit[-m:], pad_ui)], b, shift, form)


def _main(tx) -> int:
    """The transmitter FFE's largest tap (as :func:`~linkelf.blocks.paths.main_tap` gives it; a walk's modules but its own read no
    block module), or 0 with no transmitter."""
    return int(np.argmax(np.abs(tx.ffe_taps))) if tx is not None else 0


def _positions(cursor, m, n, shift_ui) -> np.ndarray:
    """The samples of a unit response each symbol index 0 .. n - 1 reads at the decision (index c // M the cursor's)."""
    return (int(cursor) % m) + (np.arange(n) + int(shift_ui)) * m


def tx_moves(kernel, cursor, m, n, offsets_ui, interp, det_ui=None) -> np.ndarray:
    """D (P, n): each index's unit response moved later by each offset (plus its deterministic offset ``det_ui``, per index), less
    its unmoved value, read at the decision as the sampler reads (the hold moves a symbol linearly between samples)."""
    t = _positions(cursor, m, n, kernel.shift_ui).astype(float)
    x = np.asarray(offsets_ui, dtype=float).ravel()
    det = np.zeros(n) if det_ui is None else np.asarray(det_ui, dtype=float)
    q = kernel.unit
    still = _read(q, t, interp)
    return _read_moved(q, t[None, :], (x[:, None] + det[None, :]) * m, interp) - still[None, :]


def hold_moments(kernel, cursor, m, n, sigma_ui, interp) -> tuple:
    """``(mu, G)``: over a Gaussian offset of ``sigma_ui`` RMS, each index's mean move E[D_j] and the second moments
    E[D_j D_k] (n, n) when every index takes the same offset, D a held unit response moved as a time-domain hold moves it
    (:func:`tx_moves`). A hold moved by a fraction of a sample splits its area between two samples, so D is linear in the offset
    between whole samples: the moments are exact, interval by interval, from the normal's truncated moments."""
    from scipy.special import ndtr

    s = float(sigma_ui) * m                                          # samples
    if s <= 0:
        return np.zeros(n), np.zeros((n, n))
    t = _positions(cursor, m, n, kernel.shift_ui).astype(float)
    q = kernel.unit
    still = _read(q, t, interp)
    k_max = int(np.ceil(8 * s)) + 1
    mu, G = np.zeros(n), np.zeros((n, n))
    phi = lambda x: np.exp(-x * x / 2) / np.sqrt(2 * np.pi)                                          # noqa: E731
    for k in range(-k_max, k_max):
        a_, b_ = k / s, (k + 1) / s
        p0 = float(ndtr(b_) - ndtr(a_))
        if p0 < 1e-16:
            continue
        m1 = s * float(phi(a_) - phi(b_))
        m2 = s * s * float(p0 + a_ * phi(a_) - b_ * phi(b_))
        lo, hi = _read(q, t - k, interp), _read(q, t - k - 1, interp)     # the moved response at k and k + 1 samples
        beta = hi - lo
        alpha = lo - still - k * beta                                     # D = alpha + beta tau on [k, k + 1)
        mu += alpha * p0 + beta * m1
        G += np.outer(alpha, alpha) * p0 + (np.outer(alpha, beta) + np.outer(beta, alpha)) * m1 + np.outer(beta, beta) * m2
    return mu, G


def tx_random(kernel, cursor, m, n, correlation_ui2, symbol_power, interp) -> tuple:
    """``(variance, mean)``: a transmitter's random offsets of autocorrelation R through its kernel, read as its hold moves its
    unit response (:func:`hold_moments`), beyond first order. The error is sum_j D_j(tau_j) z_j, z_j = sum_m b_m a_(j+m); with
    the offsets Gaussian, E[D_j D_k] is taken at the offsets' correlation rho = R(j - k) / R(0) between its two exact extremes,
    rho G_jk + (1 - rho) mu_j mu_k (exact for independent offsets and for one shared). ``mean``: each symbol's coefficient's mean
    move, sum_m b_m mu_(i-m) (first order in the offsets' size where the hold splits a sample), for the interference's law; the
    variance is of the rest. With a response linear between samples over the offsets' range it is
    :func:`~linkelf.core.analysis.jitter_to_voltage.kernel_variance`."""
    r = np.asarray(correlation_ui2, dtype=float)
    b = kernel.weights
    B = b.size
    if r[0] <= 0:
        return 0.0, np.zeros(n)
    mu, G = hold_moments(kernel, cursor, m, n + B, math.sqrt(r[0]), interp)
    rho = r / r[0]
    rz = np.array([symbol_power * float(np.sum(b[: B - d] * b[d:])) for d in range(B)])
    var = float(np.sum((np.diag(G) - mu ** 2) * rz[0]))
    for d in range(1, B):
        cdj = np.diagonal(G, d) - mu[:-d] * mu[d:]
        var += 2 * rz[d] * float(rho[d] * np.sum(cdj))
    mean = np.zeros(n + B)
    for k, bk in enumerate(b):
        mean[k:] += bk * mu[: n + B - k]
    return max(var, 0.0), mean[:n]


def _slope(q, t, m) -> np.ndarray:
    """A sampled response's slope at samples ``t``, V per UI: a central difference over a sample on each side (as h_J, Equation
    (93A-28)), the response 0 before its start (a pulse's and a step's alike; a step's end is padded with its last UI)."""
    t = np.asarray(t, dtype=float)
    return (_read(q, t + 1, "linear") - _read(q, t - 1, "linear")) * (m / 2)


def tx_slopes(kernel, cursor, m, n) -> np.ndarray:
    """u: the unit response's slope at each index's sample (:func:`_slope`)."""
    return _slope(kernel.unit, _positions(cursor, m, n, kernel.shift_ui), m)


def sampler_slopes(pulse, cursor, m, n_ui) -> np.ndarray:
    """h0: the pulse's slope ahead of the Rx FFE at the sampling phase, every UI (index c // M the cursor's)."""
    return _slope(np.asarray(pulse, dtype=float), (int(cursor) % m) + np.arange(n_ui) * m, m)


def _late(rxffe) -> np.ndarray | None:
    """How late each Rx FFE tap's sample is taken, samples' offsets in UI, where the taps hold it (interleaved lanes' skew,
    :class:`~linkelf.engines.statistical._lanes.Taps`); None where every sample is at the decision's phase."""
    late = getattr(rxffe, "late_ui", None)
    return None if late is None or not np.any(late) else np.asarray(late, dtype=float)


def _late_moves(pulse, cursor, m, n, rxffe, late_ui, tau, w, interp) -> np.ndarray:
    """(taps, points, n): each tap's move of each index's coefficient over the offsets ``tau`` (samples) about its own instant, less its
    mean over their weights ``w``, the tap's value not in it; and that mean, (taps, n)."""
    rho = int(rxffe.cursor)
    p, i = np.asarray(pulse, dtype=float), np.arange(int(n))
    D = np.empty((_taps(rxffe).size, tau.size, i.size))
    for r in range(D.shape[0]):
        t = (int(cursor) % m) + (i + rho - r + late_ui[r]) * m
        D[r] = _read(p, t[None, :] + tau[:, None], interp) - _read(p, t, interp)[None, :]
    mu = np.einsum("p,rpi->ri", w, D)
    return D - mu[:, None, :], mu


def sampler_moves(pulse, cursor, m, n, rxffe, offsets_ui, interp) -> np.ndarray:
    """The move of each index's coefficient after the Rx FFE when each tap's sample is taken late by its own offset
    (``offsets_ui``, one per tap), each tap reading the pulse ahead of the FFE where its offset puts the instant."""
    taps = _taps(rxffe)
    rho, late = 0 if rxffe is None else int(rxffe.cursor), _late(rxffe)
    base = (int(cursor) % m) + np.arange(n) * m
    out = np.zeros(n)
    for r, (c, o) in enumerate(zip(taps, np.asarray(offsets_ui, dtype=float))):
        if not c or not o:
            continue
        t = base + (rho - r) * m
        if late is not None:
            t = t + late[r] * m
        out += c * (_read(pulse, t + o * m, interp) - _read(pulse, t.astype(float), interp))
    return out


def sampler_random(pulse, cursor, m, n, rxffe, correlation_ui2, symbol_power, interp) -> tuple:
    """``(variance, mean)``: a sampler's random offsets of autocorrelation R (over its UIs, so over the Rx FFE's taps) through the
    pulse ahead of the FFE, read as the sampler reads it (its interpolation), beyond first order: each tap's sample moved by its own
    offset, E[Delta_a Delta_b] taken at the taps' correlation between its two exact extremes as :func:`tx_random` takes it, the
    moments over a Gaussian offset on a fine grid (a twentieth of its RMS, at most a sixteenth of a sample). ``mean``: each
    coefficient's mean move, for the interference's law; the variance is of the rest."""
    r = np.asarray(correlation_ui2, dtype=float)
    taps = _taps(rxffe)
    rho0 = 0 if rxffe is None else int(rxffe.cursor)
    nt = taps.size
    if r[0] <= 0:
        return 0.0, np.zeros(n)
    sd = math.sqrt(r[0]) * m                                        # samples
    step = min(sd / 20, 1 / 16)
    tau = np.arange(-8 * sd, 8 * sd + step / 2, step)
    w = np.exp(-0.5 * (tau / sd) ** 2)
    w /= w.sum()
    if _late(rxffe) is not None:                                     # each tap's sample at its own lane's instant
        D, mu = _late_moves(pulse, cursor, m, n, rxffe, _late(rxffe), tau, w, interp)
        at = np.array([[r[abs(x - y)] / r[0] if abs(x - y) < r.size else 0.0 for y in range(nt)] for x in range(nt)])
        var = sum(taps[x] * taps[y] * at[x, y] * float(np.einsum("p,pi,pi->", w, D[x], D[y]))
                  for x in range(nt) for y in range(nt) if taps[x] and taps[y] and at[x, y])
        return max(float(var) * symbol_power, 0.0), taps @ mu
    a = np.arange(rho0 - nt + 1, n + rho0)                           # the pulse's UIs the taps read, index a - a[0]
    t = (int(cursor) % m) + a * m
    still = _read(np.asarray(pulse, dtype=float), t.astype(float), interp)
    D = _read(np.asarray(pulse, dtype=float), t[None, :] + tau[:, None], interp) - still[None, :]     # (points, UIs)
    mu = w @ D
    G = (D * w[:, None]).T @ D
    C = G - np.outer(mu, mu)
    var, mean = 0.0, np.zeros(n)
    i = np.arange(n)
    for rr, c in enumerate(taps):
        mean += c * mu[i + rho0 - rr - a[0]]
        for r2, c2 in enumerate(taps):
            if c and c2:
                lagc = abs(rr - r2)
                cr = r[lagc] / r[0] if lagc < r.size else 0.0
                var += c * c2 * cr * float(np.sum(C[i + rho0 - rr - a[0], i + rho0 - r2 - a[0]]))
    return max(var * symbol_power, 0.0), mean


def tx_symbol_covariance(kernel, cursor, m, n_offsets, correlation_ui2, interp) -> np.ndarray:
    """Q (S, S), S = ``n_offsets`` + len(b) - 1 symbols: the variance of a transmitter's random error given the symbols is a^T Q a
    (the module notes, "The error ratio"). The error is sum_j D_j(tau_j) z_j, z_j = sum_m b_m a_(j+m): with Cov(D_j, D_k) =
    rho(j - k) (G_jk - mu_j mu_k) from the hold's exact moments (:func:`hold_moments`, as :func:`tx_random` takes them), Q = B^T C B.
    A pulse-mode kernel keeps the annexes' first order, each symbol's own offset through its pulse's slope. Its trace times the
    symbols' power is :func:`tx_random`'s variance (the slope term's, in pulse mode)."""
    r = np.asarray(correlation_ui2, dtype=float)
    b = kernel.weights
    B = b.size
    J = int(n_offsets)
    out = np.zeros((J + B - 1, J + B - 1))
    if r.size == 0 or r[0] <= 0:
        return out
    rho = np.zeros(J)
    rho[: min(J, r.size)] = r[: min(J, r.size)] / r[0]
    lag = np.abs(np.arange(J)[:, None] - np.arange(J)[None, :])
    if kernel.form == "pulse":
        u = tx_slopes(kernel, cursor, m, J)
        C = r[0] * rho[lag] * np.outer(u, u)
    else:
        mu, G = hold_moments(kernel, cursor, m, J, math.sqrt(r[0]), interp)
        C = rho[lag] * (G - np.outer(mu, mu))
    Bm = np.zeros((J, J + B - 1))
    for k, bk in enumerate(b):
        Bm[np.arange(J), np.arange(J) + k] = bk
    return Bm.T @ C @ Bm


def sampler_symbol_covariance(pulse, cursor, m, n, rxffe, correlation_ui2, interp) -> np.ndarray:
    """Q (n, n): the variance of a sampler's random error after the Rx FFE given the symbols is a^T Q a (the module notes, "The error
    ratio"): each tap's sample moved by its own offset, Cov(Delta_u(tau_r), Delta_u'(tau_r')) = rho(r - r') C_uu' with C the moved
    pulse's covariance over one offset, from the same fine grid as :func:`sampler_random`, whose variance is its trace times the
    symbols' power."""
    r = np.asarray(correlation_ui2, dtype=float)
    taps = _taps(rxffe)
    rho0 = 0 if rxffe is None else int(rxffe.cursor)
    nt = taps.size
    out = np.zeros((n, n))
    if r.size == 0 or r[0] <= 0:
        return out
    sd = math.sqrt(r[0]) * m
    step = min(sd / 20, 1 / 16)
    tau = np.arange(-8 * sd, 8 * sd + step / 2, step)
    w = np.exp(-0.5 * (tau / sd) ** 2)
    w /= w.sum()
    if _late(rxffe) is not None:
        D, _ = _late_moves(pulse, cursor, m, n, rxffe, _late(rxffe), tau, w, interp)
        for rr, c in enumerate(taps):
            for r2, c2 in enumerate(taps):
                cr = r[abs(rr - r2)] / r[0] if abs(rr - r2) < r.size else 0.0
                if c and c2 and cr:
                    out += c * c2 * cr * ((D[rr] * w[:, None]).T @ D[r2])
        return out
    a = np.arange(rho0 - nt + 1, n + rho0)
    t = (int(cursor) % m) + a * m
    still = _read(np.asarray(pulse, dtype=float), t.astype(float), interp)
    D = _read(np.asarray(pulse, dtype=float), t[None, :] + tau[:, None], interp) - still[None, :]
    mu = w @ D
    C = (D * w[:, None]).T @ D - np.outer(mu, mu)
    i = np.arange(n)
    for rr, c in enumerate(taps):
        for r2, c2 in enumerate(taps):
            if c and c2:
                lagc = abs(rr - r2)
                cr = r[lagc] / r[0] if lagc < r.size else 0.0
                if cr:
                    out += c * c2 * cr * C[np.ix_(i + rho0 - rr - a[0], i + rho0 - r2 - a[0])]
    return out


#: a clock tone's phases in an error ratio (:func:`kernel_error_ratio`): the largest tone a walk took is read at this many phases,
#: equally spaced over its period at the midpoints, so that at each UI they are the Gauss-Chebyshev nodes of its arcsine law and
#: across the UIs each is the tone's own shape
TONE_PHASES = 16
#: the most phases a tone's arcsine law is read at: the record holds the tone's parts at this many, and an error ratio reads a nested
#: subset of :func:`tone_phases` of them (every ``TONE_PHASES_MAX / N``-th), so its rule converges where the tone dominates
TONE_PHASES_MAX = 128


def tone_phases(u: float) -> int:
    """The phases an error ratio reads a tone's arcsine law at: the least of 16, 32, 64 and :data:`TONE_PHASES_MAX` (powers of two from
    :data:`TONE_PHASES`) of at least 12 sqrt(u), u the tone's swing at the decision over the smallest Gaussian sigma of the patterns.

    The phases are equally spaced over the tone's period, a rule exact for a smooth periodic law to high order; but where the tone
    dominates at a low error ratio the law peaks where the tone does, over about 1 / sqrt(u) of a radian, and too few phases miss it
    (16 read 0.26 of the exact law at u = 20 and 1e-12). For an error ratio Q((d - u sin phi)) averaged over phi, the phases that hold
    it within 0.5 % from 1e-3 to 1e-17 are about 10 sqrt(u) (u = 5: 24, 20: 44, 40: 64, 80: 88, 160: 124); 12 sqrt(u) keeps a margin.
    Past u = 113 it is :data:`TONE_PHASES_MAX`.

    Examples
    --------
    >>> [tone_phases(u) for u in (0.0, 1.0, 2.0, 5.0, 20.0, 40.0, 1e3, float("inf"))]
    [16, 16, 32, 32, 64, 128, 128, 128]
    """
    need = 12.0 * math.sqrt(max(float(u), 0.0)) if math.isfinite(u) else float("inf")
    n = TONE_PHASES
    while n < need and n < TONE_PHASES_MAX:
        n *= 2
    return int(min(n, TONE_PHASES_MAX))
#: an error ratio's patterns per level of the decided symbol, at most (:func:`kernel_error_ratio`): the neighbours held are as many
#: as this allows
MAX_PATTERNS = 32
#: the candidates kept in a walk's record for an error ratio's held symbols: the decided symbol and those of Q's largest diagonal
CANDIDATES = 12


#: the white random offsets of a transmitter that moves its transitions, read exactly in the error ratio: at most this many, those
#: whose moved response varies most at the decision (the edges nearest the instant)
EXACT_OFFSETS = 4
#: the patterns per level the error ratio may hold for the first exactly read offset (the edge whose move varies most), whatever
#: ``max_patterns``: four levels behind a Tx FFE of three taps at the output point need three symbols beside the decided one for
#: its step, 64 patterns, and with it left Gaussian a sharp edge's one-sided bend read 1.16 of the time domain's count at 0.03 UI
#: RMS (1.005 with it read exactly)
EXACT_FIRST_PATTERNS = 64
#: an exactly read offset's grid: this many points over +-GRID_SIGMAS of its standard deviation, each of its normal's weight
GRID_POINTS, GRID_SIGMAS = 801, 8.0


def white_moves(kernel, cursor, m, n_offsets, correlation_ui2):
    """The transmitter's white random offsets read exactly (the module notes, "The error ratio"): a Rec of ``index``, the
    :data:`EXACT_OFFSETS` offsets whose move varies most at the decision; ``moves`` (K, P), each one's move less its mean over the
    grid ``tau_ui`` (P) of weights ``weights``, read as the hold moves its unit response (linear between whole samples, as
    :func:`hold_moments` reads it); ``variance`` (K), each one's variance. None where the offsets are not white (a clock recovery's
    error transfer or a timing spectrum correlates them) or the kernel is the annexes' pulse."""
    r = np.asarray(correlation_ui2, dtype=float)
    if kernel.form == "pulse" or r.size == 0 or r[0] <= 0 or np.any(np.abs(r[1:]) > 1e-4 * r[0]):     # white (to its spectrum's grid)
        return None
    sigma = math.sqrt(float(r[0]))
    tau = np.linspace(-GRID_SIGMAS, GRID_SIGMAS, GRID_POINTS) * sigma
    w = np.exp(-0.5 * (tau / sigma) ** 2)
    w = w / w.sum()
    t = _positions(cursor, m, int(n_offsets), kernel.shift_ui).astype(float)
    q = kernel.unit
    x = tau * m                                                               # samples later
    k = np.floor(x)
    f = x - k
    lo = _read(q, t[None, :] - k[:, None], "linear")                          # at whole samples the reading is exact
    hi = _read(q, t[None, :] - k[:, None] - 1, "linear")
    D = lo + (hi - lo) * f[:, None] - _read(q, t, "linear")[None, :]
    mu = w @ D
    D = D - mu[None, :]
    var = w @ (D * D)
    order = np.argsort(-var, kind="stable")[:EXACT_OFFSETS]
    order = order[var[order] > 0]
    return Rec(index=tuple(int(i) for i in order), moves=D[:, order].T.copy(), weights=w, tau_ui=tau, variance=var[order].copy(),
               mean=mu[order].copy(), t=t[order].copy())


def joint_moves(record, j, rows, p, det_ui) -> tuple:
    """``(values, weights)``: exactly read white offset ``j``'s edge (:func:`white_moves`) moved by its bounded offset's points
    ``rows`` (UI, of probabilities ``p``, the rows of a part's D) plus its deterministic offset ``det_ui`` and its random offset on the
    grid, together: the unit response read where their sum puts it, less its unmoved value and the random offset's mean move (which
    the interference's base holds). The bounded and the random offset of one edge are one move of that edge, so the response bends
    over their sum, not over each apart."""
    wh = record.white
    q = record.tx_unit
    x = (np.asarray(rows, dtype=float)[:, None] + float(det_ui) + np.asarray(wh.tau_ui, dtype=float)[None, :]) * int(record.m)
    v = _read_moved(q, float(wh.t[j]), x, record.interp) - float(_read(q, np.array([float(wh.t[j])]), record.interp)[0])
    return (v - float(wh.mean[j])).ravel(), (np.asarray(p, dtype=float)[:, None] * np.asarray(wh.weights)[None, :]).ravel()


def white_sampler(pulse, cursor, m, n, rxffe, correlation_ui2, interp, q_sampler):
    """A sampler's white random offsets read exactly (the module notes, "The error ratio"): a Rec of ``taps`` the Rx FFE's (one tap of
    1 with none) and ``rho`` its cursor tap; ``ui0`` the first of the pulse's UIs the taps read (symbol index i at tap r reads UI
    i + rho - r); ``moves`` (P, U): the pulse ahead of the FFE at each of those UIs read where an offset of ``tau_ui`` (P) puts the
    instant, as the sampler reads it (its interpolation), less its unmoved value and its mean over the grid of weights ``weights``;
    ``q`` (n, n) the sampler's share of Q (:func:`sampler_symbol_covariance`), from which the error ratio takes out the share it reads
    exactly. None where the offsets are not white (a clock recovery's error transfer, a timing spectrum, or what a loop adds of its own
    over the FFE's span correlates them)."""
    r = np.asarray(correlation_ui2, dtype=float)
    if r.size == 0 or r[0] <= 0 or np.any(np.abs(r[1:]) > 1e-4 * r[0]):          # white (to its spectrum's grid)
        return None
    taps = _taps(rxffe)
    rho0 = 0 if rxffe is None else int(rxffe.cursor)
    sigma = math.sqrt(float(r[0]))
    tau = np.linspace(-GRID_SIGMAS, GRID_SIGMAS, GRID_POINTS) * sigma
    w = np.exp(-0.5 * (tau / sigma) ** 2)
    w = w / w.sum()
    if _late(rxffe) is not None:
        D, _ = _late_moves(pulse, cursor, m, n, rxffe, _late(rxffe), tau * m, w, interp)
        return Rec(taps=taps.copy(), rho=rho0, ui0=0, moves=None, tap_moves=D, weights=w, tau_ui=tau, q=np.asarray(q_sampler, dtype=float))
    a = np.arange(rho0 - taps.size + 1, int(n) + rho0)
    p = np.asarray(pulse, dtype=float)
    t = ((int(cursor) % m) + a * m).astype(float)
    D = _read(p, t[None, :] + tau[:, None] * m, interp) - _read(p, t, interp)[None, :]
    D = D - (w @ D)[None, :]
    return Rec(taps=taps.copy(), rho=rho0, ui0=int(a[0]), moves=D, weights=w, tau_ui=tau, q=np.asarray(q_sampler, dtype=float))


def _sampler_tap_moves(ws, fixed):
    """Each Rx FFE tap's exactly read move given the held symbols ``fixed`` ({index: level}): c_r sum_i a_i D(i + rho - r), (taps, P)."""
    out = []
    if ws.get("tap_moves") is not None:                              # each tap's own (interleaved lanes' skew)
        for c, D in zip(ws.taps, ws.tap_moves):
            mv = sum((float(a) * D[:, int(i)] for i, a in fixed.items() if a and 0 <= int(i) < D.shape[1]), np.zeros(D.shape[0]))
            if c and np.any(mv):
                out.append(float(c) * mv)
        return out
    U = ws.moves.shape[1]
    for r_, c in enumerate(ws.taps):
        if not c:
            continue
        mv = np.zeros(ws.moves.shape[0])
        for i, a in fixed.items():
            u = int(i) + ws.rho - r_ - ws.ui0
            if a and 0 <= u < U:
                mv += float(a) * ws.moves[:, u]
        if np.any(mv):
            out.append(float(c) * mv)
    return out


def _binned(values, weights, bin_v):
    """A law of ``values`` of probabilities ``weights`` on the bins of ``bin_v``."""
    from linkelf.core.operators.distributions import BinnedPdf

    j = np.floor(np.asarray(values, dtype=float) / bin_v + 0.5).astype(np.int64)
    lo = int(j.min())
    return BinnedPdf(lo, np.bincount(j - lo, weights=np.asarray(weights, dtype=float)), float(bin_v))


#: below this many multiplications a part's laws are convolved directly, above it by one FFT (:func:`_convolve_all`)
DIRECT_CONVOLUTION_OPS = 200_000


def _convolve_all(pdf, laws):
    """``pdf`` convolved with each of ``laws`` (binned laws on its bin): directly while the multiplications stay under
    :data:`DIRECT_CONVOLUTION_OPS`, else by one real FFT of them all, its round-off (about 1e-16 of the peak a bin) clipped at 0.

    The FFT's cost is the error ratio's with exact edges under a tone: each phase's part takes its edges' joint laws,
    and directly they took 60 of 70 s on the one-pole link at 32 phases. A bin's round-off of 1e-18 at a
    peak of 1e-2, over the few hundred bins past a threshold, moves an error ratio by under 1e-15.
    """
    from linkelf.core.operators.distributions import BinnedPdf

    if not laws:
        return pdf
    sizes = [int(q.y.size) for q in laws]
    ops, n = 0, int(pdf.y.size)
    for s in sizes:
        ops, n = ops + n * s, n + s - 1
    if ops <= DIRECT_CONVOLUTION_OPS:
        for q in laws:
            pdf = pdf_convolve(pdf, q)
        return pdf
    from scipy import fft as sfft

    size = sfft.next_fast_len(n, real=True)
    spec = sfft.rfft(np.asarray(pdf.y, dtype=float), size)
    for q in laws:
        spec = spec * sfft.rfft(np.asarray(q.y, dtype=float), size)
    y = np.maximum(sfft.irfft(spec, size)[:n], 0.0)
    return BinnedPdf(pdf.min_bin + sum(q.min_bin for q in laws), y, pdf.bin_v)


def correlations(blocks_sources, rj_by_block, f_b, n_lags, weight, white_left) -> dict:
    """Each clock's offsets' autocorrelation at lags 0 .. n_lags - 1: its white RJ through the loop (``white_left``, the variance
    left of a unit white jitter, at lag 0) and each timing spectrum on it, folded into the band, through ``weight``."""
    flat = JV.timing_correlation([0.0, f_b / 2], [2.0 / f_b, 2.0 / f_b], f_b, n_lags, weight)
    flat[0] = white_left
    out = {}
    for key, rj in rj_by_block.items():
        r = float(rj) ** 2 * flat
        for src in blocks_sources.get(key, ()):
            r = r + JV.timing_correlation(src.spectrum.f_hz, src.spectrum.psd, f_b, n_lags, weight)
        out[key] = r
    return out


def tone_envelope_tx(kernel, cursor, m, n, f_hz, f_b) -> np.ndarray:
    """|G_i|: each symbol's coefficient's peak over a tone's phase, per UI of tone amplitude, through a transmitter's kernel."""
    u = tx_slopes(kernel, cursor, m, n)
    w = 2 * np.pi * float(f_hz) / float(f_b)
    b = kernel.weights
    g = np.zeros(n, dtype=complex)
    for k, bk in enumerate(b):
        g[k:] += bk * u[: n - k] * np.exp(-1j * w * (np.arange(n - k)))
    return np.abs(g)


def tone_envelope_sampler(h0, rxffe, n, f_hz, f_b) -> np.ndarray:
    """|G_i| of a sampler's tone: each tap's sample moved by the tone at its own UI, through the slope ahead of the FFE."""
    taps = _taps(rxffe)
    rho = 0 if rxffe is None else int(rxffe.cursor)
    w = 2 * np.pi * float(f_hz) / float(f_b)
    g = np.zeros(n, dtype=complex)
    for r, c in enumerate(taps):
        k = np.arange(n) + rho - r
        ok = (k >= 0) & (k < h0.size)
        g[ok] += c * h0[k[ok]] * np.exp(-1j * w * r)
    return np.abs(g)


def short_points(x, p) -> tuple:
    """A bounded offset's law at five points, its bound's and half its bound's either side and 0, with its own second and fourth
    moments (for a uniform law Boole's weights, 7, 32, 12, 32, 7 over 90): the support the true bound and the moves' curvature
    taken, for a chain or an enumeration. Three points (the bound and 0, the variance kept) where five cannot hold the moments."""
    x, p = np.asarray(x, dtype=float), np.asarray(p, dtype=float)
    a = float(np.max(np.abs(x)))
    m2, m4 = float(np.sum(p * x ** 2)) / a ** 2, float(np.sum(p * x ** 4)) / a ** 4
    p1 = (m2 - m4) / (3 / 8)
    p2 = (m4 - p1 / 8) / 2
    p0 = 1 - 2 * p1 - 2 * p2
    if min(p0, p1, p2) < 0:
        return np.array([-a, 0.0, a]), np.array([m2 / 2, 1 - m2, m2 / 2])
    return np.array([-a, -a / 2, 0.0, a / 2, a]), np.array([p2, p1, p0, p1, p2])


def bounded_points(dd_ui, bounded, short) -> tuple | None:
    """A clock's per-UI bounded offsets ``(values, probabilities)``: a dual-Dirac and a bounded uncorrelated jitter, independent
    and added (a filtered one by its marginal); ``short``: the bounded jitter at five points (:func:`short_points`), for a chain or
    an enumeration."""
    if not short or bounded is None:
        return JV.clock_offsets(dd_ui, bounded)
    from linkelf.core.noise.jitter import timing_distribution

    x, p = short_points(*timing_distribution(bounded, n_bins=JV.BOUNDED_POINTS))
    if dd_ui:
        x = (np.array([-dd_ui, dd_ui])[:, None] + x[None, :]).ravel()
        p = (np.array([0.5, 0.5])[:, None] * p[None, :]).ravel()
    return x, p


def alternating(levels) -> float:
    return float(sum(float(lv.pp) for lv in levels if isinstance(lv, DutyCycle))) / 2


def bounded_of(levels):
    return next((lv for lv in levels if isinstance(lv, BoundedJitter) and lv.amplitude), None)


def clock_residues(alternating: bool, clock_phases, tap_lag) -> list:
    """The decision UI's residues a walk mixes over, each as ``(s, clock, count, total)``: ``s`` the parity's sign of a duty-cycle
    distortion (+1 on even UIs, -1 on odd; 0 with none, ``alternating`` False), ``clock`` each Rx FFE tap's sample's offset from a
    clock path of N phases (``clock_phases``, centred, UI; UI k on phase k mod N, ``tap_lag`` each tap's sample's UI after the
    decision's; None with none), and the residue's weight ``count`` / ``total``: the residues over the period (2 for a duty-cycle
    distortion, N for the phases, their least common multiple with both), those that move every edge and tap alike merged in the
    order they first come (so a path of four phases alternating at +-d is two phases at +-d, to the bit, train C's
    merge with the kernels). With neither: one residue of weight 1.

    Examples
    --------
    >>> [(s, c, k, t) for s, c, k, t in clock_residues(True, (), np.array([0, -1]))]
    [(1.0, None, 1, 2), (-1.0, None, 1, 2)]
    >>> [(s, c.tolist(), k, t) for s, c, k, t in clock_residues(False, (0.04, -0.04, 0.04, -0.04), np.array([0, -1]))]
    [(0.0, [0.04, -0.04], 2, 4), (0.0, [-0.04, 0.04], 2, 4)]
    """
    phases = tuple(float(v) for v in clock_phases)
    if not phases:
        return [(1.0, None, 1, 2), (-1.0, None, 1, 2)] if alternating else [(0.0, None, 1, 1)]
    n_ph = len(phases)
    period = math.lcm(n_ph, 2) if alternating else n_ph
    lag = np.asarray(tap_lag, dtype=int)
    out, seen = [], {}
    for r in range(period):
        s = (1.0 if r % 2 == 0 else -1.0) if alternating else 0.0
        clock = np.array([phases[(r + int(t)) % n_ph] for t in lag], dtype=float)
        key = (s, clock.tobytes())
        if key in seen:
            i = seen[key]
            out[i] = (out[i][0], out[i][1], out[i][2] + 1, period)
        else:
            seen[key] = len(out)
            out.append((s, clock, 1, period))
    return out


class KernelJitter(NamedTuple):
    """What :func:`kernel_jitter` gives a walk: ``sigma_v`` the random jitter's RMS at the decision (the transmitter's and the
    sampler's, each through its kernel), ``pdf`` the interference with the bounded offsets in it (the residual interference and
    each bounded offset's exact move, jointly), and ``record`` what was taken, for the budget."""

    sigma_v: float
    pdf: object
    record: Rec


def kernel_jitter(*, tx, sampler, rxffe, pulse, one_ui_eq, eq, cursor, m, base, levels, bin_v, f_b, symbol_power, interp, weight,
                  white_left, rj_total, dd_total, tones_left, homes, spectra, drop_small_cursors=False, clock_phases=()) -> KernelJitter:
    """The walk's jitter through each clock's kernel (the module notes).

    ``pulse`` is the through pulse ahead of the Rx FFE (its Tx FFE in it), ``eq`` the same after the Rx FFE and ``one_ui_eq`` the
    one-UI pulse with no Tx FFE after the Rx FFE, all at the walk's instant; ``base`` the residual interference's UI-spaced samples at the sampling
    phase (index c // M the cursor's); ``weight`` and ``white_left`` the clock recovery's |1 - H|^2 and the share of a white jitter's
    variance it leaves (None and 1 with none); ``rj_total`` and ``dd_total`` the walk's random jitter and dual-Dirac at the sampling
    instants (everything a loop adds of its own is what lies beyond the clocks' stated jitter there, taken as one offset over the FFE's
    span); ``tones_left`` each clock tone's peak after the loop, ``homes`` their homes (``"tx"`` for a tone only the transmitter
    holds at its frequency, ``"sampler"`` otherwise, as the walk gives them); ``spectra`` each clock's timing sources folded into
    the band, ``{"tx": (...), "sampler": (...)}``; ``drop_small_cursors`` a
    verification switch (``noise-small-cursor-drop``), passed to
    :func:`~linkelf.core.analysis.jitter_to_voltage.chain_pdf`; ``clock_phases`` a clock recovery's clock path of more than two
    phases, each phase's offset (centred, UI): UI k is sampled on phase k mod N, so each Rx FFE tap's sample is moved
    by its own UI's phase offset, and the decision's phase is mixed over the N phases (:func:`clock_residues`)."""
    # one UI of nothing ahead of the record: an offset brings the next symbol's edge (or the sampler's next sample) to the instant,
    # which the record misses where it starts within a UI of the cursor; that index has no interference of its own
    pulse, eq, one_ui_eq = (np.r_[np.zeros(m), np.asarray(x, dtype=float)] for x in (pulse, eq, one_ui_eq))
    cursor, base = int(cursor) + m, np.r_[0.0, np.asarray(base, dtype=float)]
    n = int(base.size)
    taps = _taps(rxffe)
    n_taps = taps.size
    b_size = np.asarray(tx.ffe_taps).size + 2
    kernel = tx_kernel(tx, eq, one_ui_eq, m, pad_ui=8 + b_size + _main(tx))
    b_size = kernel.weights.size
    n_lags = max(b_size, n_taps)
    rj_tx = float(getattr(tx, "jitter_rj_ui", 0.0))
    rj_s = float(getattr(sampler, "jitter_rj_ui", 0.0))
    corr = correlations(spectra, {"tx": rj_tx, "sampler": rj_s}, f_b, n_lags, weight, white_left)
    stated = float(corr["tx"][0] + corr["sampler"][0])
    common = max(float(rj_total) ** 2 - stated, 0.0)
    if common < 1e-12 * max(float(rj_total) ** 2, 1e-30):
        common = 0.0
    r_s = corr["sampler"] + common
    if kernel.form == "pulse":                                   # the annexes' slope term, as a pulse-mode walk takes it
        var_tx, mean_tx = JV.kernel_variance(tx_slopes(kernel, cursor, m, n + b_size), kernel.weights, corr["tx"], symbol_power), 0.0
    else:                                                        # each moved edge read as the hold moves it, beyond first order
        var_tx, mean_tx = tx_random(kernel, cursor, m, n, corr["tx"], symbol_power, interp)
    h0 = sampler_slopes(pulse, cursor, m, n + n_taps)
    var_s, mean_s = sampler_random(pulse, cursor, m, n, rxffe, r_s, symbol_power, interp)
    # the bounded offsets: the transmitter's chain, the sampler's taps enumerated, a duty-cycle distortion's two parities, and what
    # a loop adds of its own at its peak (one offset over the FFE's span)
    tx_levels = tuple(getattr(tx, "jitter_extra", ()))
    s_levels = tuple(getattr(sampler, "jitter_extra", ())) if sampler is not None else ()
    dd_tx, dd_s = float(getattr(tx, "jitter_dd_ui", 0.0)), float(getattr(sampler, "jitter_dd_ui", 0.0))
    a_tx, a_s = alternating(tx_levels), alternating(s_levels)
    bnd_tx, bnd_s = bounded_of(tx_levels), bounded_of(s_levels)
    peaks = [float(p) for p, _ in tones_left]
    loop_dd = max(float(dd_total) - dd_tx - dd_s - sum(peaks), 0.0)
    tx_pts = bounded_points(dd_tx, bnd_tx, short=b_size > 1)
    s_pts = bounded_points(dd_s, bnd_s, short=n_taps > 1)
    notes = []
    rho = 0 if rxffe is None else int(rxffe.cursor)
    tap_lag = rho - np.arange(n_taps)                                 # each Rx FFE tap's sample, UIs after the decision's
    residues = clock_residues(bool(a_tx or a_s), clock_phases, tap_lag)   # the parities and a clock path's phases
    exact, extra_var = list(range(n_taps)), 0.0
    if s_pts is not None:
        order = np.argsort(-np.abs(taps))
        k = n_taps
        while k > 1 and s_pts[0].size ** k * (2 if loop_dd else 1) * len(residues) > MAX_CONFIGURATIONS:
            k -= 1
        exact = sorted(int(i) for i in order[:k])
        if k < n_taps:
            rest = np.zeros(n_taps)
            rest[[i for i in range(n_taps) if i not in exact]] = taps[[i for i in range(n_taps) if i not in exact]]
            v = float(np.sum(s_pts[1] * s_pts[0] ** 2))
            extra_var = JV.kernel_variance(rest, h0, np.r_[v, np.zeros(n_lags - 1)], symbol_power)
            notes.append(f"{sampler.name}: its bounded jitter is taken exactly on the {k} largest of the Rx FFE's {n_taps} taps and by "
                         "its variance in the Gaussian term on the rest")
    tx_x, tx_p = tx_pts if tx_pts is not None else (np.zeros(1), np.ones(1))
    lag = np.arange(n) - int(cursor) // m + kernel.shift_ui           # from the UI that carries the decision's main tap
    configs = [((), 1.0)]
    if s_pts is not None:
        configs = [(c, float(np.prod([s_pts[1][j] for j in c]))) for c in np.ndindex(*([s_pts[0].size] * len(exact)))]
    commons = ((-loop_dd, 0.5), (loop_dd, 0.5)) if loop_dd else ((0.0, 1.0),)

    def moved_parts(tx_extra=None, s_extra=None, weight=1.0) -> list:
        """(weight, the sampler's moves, D, its probabilities) over the parities and a clock path's phases (:func:`clock_residues`),
        the sampler's configurations and the loop's own offset; ``tx_extra`` a deterministic offset of each index's edge or pulse and
        ``s_extra`` one of each tap's sample (a tone at one phase), UI."""
        out = []
        for s, clock, count, total in residues:
            det_tx = s * a_tx * np.where(lag % 2 == 0, 1.0, -1.0) if a_tx else None
            if tx_extra is not None:
                det_tx = tx_extra if det_tx is None else det_tx + tx_extra
            if tx_pts is not None:
                D, p_tx = tx_moves(kernel, cursor, m, n, tx_x, interp, det_tx), tx_p
            elif det_tx is not None:
                D, p_tx = tx_moves(kernel, cursor, m, n, np.zeros(1), interp, det_tx), np.ones(1)
            else:
                D, p_tx = np.zeros((1, n)), np.ones(1)
            for c, wc in configs:
                for o_c, wo in commons:
                    offsets = np.full(n_taps, o_c)
                    for j, tap in zip(c, exact):
                        offsets[tap] += s_pts[0][j]
                    if a_s:
                        offsets = offsets + s * a_s * np.where(tap_lag % 2 == 0, 1.0, -1.0)
                    if clock is not None:
                        offsets = offsets + clock
                    if s_extra is not None:
                        offsets = offsets + s_extra
                    det = sampler_moves(pulse, cursor, m, n, rxffe, offsets, interp) if np.any(offsets) else np.zeros(n)
                    out.append((weight * wc * wo * count / total, det, D, p_tx, det_tx))
        return out

    parts = moved_parts()
    # each tone at its peak through its home's kernel, for the walk's own law; the largest also at TONE_PHASES phases over its
    # period, every edge or tap moved by the tone's own value at its UI, for the error ratio (the module notes, "A tone")
    tones, rest, phased, tone_parts = [], [], None, []
    lit = [(float(peak), float(f), home) for (peak, f), home in zip(tones_left, homes) if peak]
    first = max(range(len(lit)), key=lambda i: lit[i][0]) if lit else None
    for i, (peak, f, home) in enumerate(lit):
        g = tone_envelope_tx(kernel, cursor, m, n, f, f_b) if home == "tx" else tone_envelope_sampler(h0, rxffe, n, f, f_b)
        tones.append(peak * g)
        if i != first:
            rest.append(peak * g)
    phase_of = []
    if first is not None:
        peak, f, home = phased = lit[first]
        w = 2 * np.pi * f / float(f_b)
        n_max = int(TONE_PHASES_MAX)
        for j in range(n_max):
            # nested: every (n_max / N)-th phase is an equally spaced rule of N, at N = TONE_PHASES the midpoints (j + 0.5) / N
            phi = 2 * np.pi * (j + 0.5 * n_max / TONE_PHASES) / n_max
            got = (moved_parts(tx_extra=peak * np.sin(w * lag + phi), weight=1.0 / n_max) if home == "tx"
                   else moved_parts(s_extra=peak * np.sin(w * tap_lag + phi), weight=1.0 / n_max))
            tone_parts += got
            phase_of += [j] * len(got)
    # the random error's variance given the symbols, a^T Q a, for the error ratio (module notes): Q's diagonal ranks the symbols an
    # error ratio holds, the decided symbol's first; the record keeps Q over those candidates and its trace
    corr_q = correlations(spectra, {"tx": rj_tx, "sampler": rj_s}, f_b, n + b_size, weight, white_left)["tx"] if b_size > 1 \
        or kernel.form == "pulse" else corr["tx"]
    Q = tx_symbol_covariance(kernel, cursor, m, n + b_size, corr_q, interp)
    q_s = sampler_symbol_covariance(pulse, cursor, m, n, rxffe, r_s, interp)
    Q[:n, :n] += q_s
    i_c = int(cursor) // m
    others = [int(i) for i in np.argsort(-np.diag(Q)[:n], kind="stable") if int(i) != i_c][: CANDIDATES - 1]
    q_index = (i_c, *others)
    base_v = base + mean_tx + mean_s
    record = Rec(form=kernel.form, var_tx_v2=float(var_tx), var_sampler_v2=float(var_s + extra_var), r_tx_ui2=corr["tx"],
                 r_sampler_ui2=r_s, common_ui2=common, loop_dd_ui=loop_dd, exact_taps=tuple(exact), notes=tuple(notes),
                 parts=tuple(parts), weights=kernel.weights, levels=np.asarray(levels, dtype=float), bin_v=float(bin_v),
                 tones=tuple(tones), tone_parts=tuple(tone_parts), tones_rest=tuple(rest), tone_phased=phased,
                 tone_phase_of=tuple(phase_of), tone_phases_max=int(TONE_PHASES_MAX), tone_first=first,
                 drop_small_cursors=bool(drop_small_cursors), mean_tx_v=np.asarray(mean_tx, dtype=float) * np.ones(n),
                 mean_sampler_v=np.asarray(mean_s, dtype=float),
                 symbol_power=float(symbol_power), var_extra_v2=float(extra_var), base_v=np.asarray(base_v, dtype=float),
                 q_index=q_index, q_sub=Q[np.ix_(q_index, q_index)].copy(), q_trace=float(np.trace(Q)), q_full=Q,
                 white=white_moves(kernel, cursor, m, n + b_size, corr_q), tx_unit=kernel.unit, m=int(m), interp=interp,
                 tx_rows=np.asarray(tx_x, dtype=float) if tx_pts is not None else np.zeros(1),
                 white_sampler=white_sampler(pulse, cursor, m, n, rxffe, r_s, interp, q_s))
    law = bounded_law(record, base_v)
    sigma = float(np.sqrt(var_tx + var_s + extra_var))
    return KernelJitter(sigma, law, record)


def bounded_law(record, base=None, fixed=None, *, tones: str = "peak", exact=(), phases=None):
    """The law of the bounded offsets a walk took through the kernels (its budget's ``kernels`` record): with ``base``, the residual
    interference's UI-spaced samples, jointly with it, the walk's own; with None, the offsets' own voltage error alone, what a
    time-domain run's output less the same run without them reads. ``fixed``: ``{index: level}``, symbols held (the error ratio's
    patterns, :func:`kernel_error_ratio`). ``tones``: ``"peak"``, each clock tone at its peak, each symbol's coefficient at its own
    (the walk's law, beside its margin), or ``"arcsine"``, the largest tone over its phases, each edge or tap moved by the tone's
    value at its UI and read where it puts it, jointly with the rest, the others at their peak (the error ratio's). ``exact``:
    ``((j, z), ...)``, exactly read white offsets (:func:`white_moves`) whose edge's symbols ``fixed`` holds, ``z`` its step: each
    edge's bounded, deterministic and random offsets read together as one move of it (:func:`joint_moves`), taken out of the chain
    and convolved in (given its symbols, an edge's term is independent of the others'). ``phases``: with ``"arcsine"``, the tone read
    at this many of the record's phases (a power of two up to its ``tone_phases_max``, every n-th of them); None, all it holds."""
    if tones not in ("peak", "arcsine"):
        raise ValueError(f'tones is "peak" or "arcsine", not {tones!r}')
    lv, bin_v = record.levels, record.bin_v
    phased = tones == "arcsine" and bool(record.get("tone_parts"))
    chosen = record.parts
    if phased:
        chosen = record.tone_parts
        held = int(record.get("tone_phases_max", 0) or 0)
        if phases is not None and held and record.get("tone_phase_of"):
            if int(phases) < 1 or held % int(phases):
                raise ValueError(f"phases is a divisor of the record's {held}, not {phases!r}")
            stride = held // int(phases)
            chosen = tuple((w * stride, *rest) for (w, *rest), j in zip(record.tone_parts, record.tone_phase_of) if j % stride == 0)
    pdfs, weights = [], []
    for w, det, D, p, *more in chosen:
        b0 = np.zeros(det.size) if base is None else np.asarray(base, dtype=float)
        det_tx = more[0] if more else None
        if exact:
            D = np.array(D, dtype=float, copy=True)
            for j, _ in exact:
                off = int(record.white.index[j])
                if off < D.shape[1]:
                    D[:, off] = 0.0
        pdf = JV.chain_pdf(b0 + det, D, record.weights, p, lv, bin_v, drop_small_cursors=record.drop_small_cursors, fixed=fixed)
        laws = []
        for j, z in exact:
            off = int(record.white.index[j])
            inside = off < np.asarray(D).shape[1]
            rows, prob = (record.tx_rows, p) if inside and np.asarray(p).size == np.asarray(record.tx_rows).size else (np.zeros(1), np.ones(1))
            d_off = float(det_tx[off]) if det_tx is not None and off < np.asarray(det_tx).size else 0.0
            v, pw = joint_moves(record, j, rows, prob, d_off)
            laws.append(_binned(float(z) * v, pw, bin_v))
        pdfs.append(_convolve_all(pdf, laws))
        weights.append(w)
    law = pdfs[0] if len(pdfs) == 1 else JV.pdf_mixture(list(zip(weights, pdfs)))
    for g in (record.tones_rest if phased else record.tones):
        law = pdf_convolve(law, pdf_peak_distortion(g, lv.size, bin_v, levels=lv))
    return law


def kernel_error_ratio(budget, a_s, *, max_patterns: int = MAX_PATTERNS, thresholds: str = "means", tones: str = "arcsine",
                       own_v: float = 0.0, shift_v: float = 0.0) -> float:
    """The symbol error ratio of a walk that took its jitter through the kernels (its budget's ``kernels`` record), with each random
    offset's error Gaussian given the symbols (the module notes, "The error ratio").

    The decided symbol a_0 at each level, then both symbols of each white transmitter offset read exactly (:func:`white_moves`), then
    the neighbours of Q's largest diagonal, as many as ``max_patterns`` patterns allow, are held; for each pattern the interference is
    the exact law over the bounded offsets with them held (:func:`bounded_law`), convolved with each exactly read offset's move times
    its edge's step, with each Rx FFE tap's exactly read sampler offset over the held symbols (:func:`white_sampler`) and with the
    crosstalk's, and the rest of the random error is a Gaussian of a_S^T Q_SS a_S plus the rest of Q averaged over the other symbols
    (Q less the exactly read offsets' share), beside the walk's other Gaussian terms (its noise, the crosstalk's random jitter, a
    wander). Each level errs past the thresholds half-way to its neighbours: SER = (1 / L) sum over levels and patterns of the
    pattern's share of Q((up - x) / sigma) and Q((down + x) / sigma), x the interference. For two levels it is the bit error ratio.
    The thresholds sit
    half-way between the levels' means at the decision, as a slicer's thresholds adapted to the levels do: an edge-mode
    transmitter's jitter moves a level's mean where the symbols step into it (a second-order move), which on four levels moves the
    inner thresholds (with the nominal places a 0.07 UI RMS jitter on the one-pole link read 1.20 of the time domain's count, whose
    thresholds sit at the levels' means; 1.00 with them); two levels' moves are equal and opposite, so the threshold stays at 0.

    Parameters
    ----------
    budget : Rec
        A walk's budget holding ``kernels`` (:func:`kernel_jitter`), ``sigma_G`` and ``sigma_rjit``; its ``cci_pdf`` where the link
        has crosstalk.
    a_s : float
        The walk's ``A_s``, R_LM h(0) / (L - 1) at the decision, V: half the spacing of two neighbouring levels of equal spacing.
    max_patterns : int, default :data:`MAX_PATTERNS`
    thresholds : {"means", "nominal"}, default "means"
        Where the thresholds sit: half-way between the levels' means at the decision, or between their nominal places.
    tones : {"arcsine", "peak"}, default "arcsine"
        How a clock tone the walk took is read (:func:`bounded_law`): the largest over its phases, by its arcsine law,
        or each at its peak, as the walk's own law takes it.
    own_v, shift_v : float, default 0
        At one phase of interleaved lanes (:mod:`~linkelf.engines.statistical._lanes`): what its main cursor differs from the mean
        link's by (the record's interference holds it already) and the shift of every level. The thresholds stay the mean link's:
        neither moves them.

    Returns
    -------
    float
    """
    from scipy.special import ndtr

    k = budget.kernels
    lv = np.asarray(k.levels, dtype=float)
    L = lv.size
    top = float(np.max(np.abs(lv)))
    sp = float(k.symbol_power)
    idx = tuple(int(i) for i in k.q_index)
    Q = np.asarray(k.q_full, dtype=float)
    b = np.asarray(k.weights, dtype=float)
    B = b.size
    # the symbols held: the decided one, then both symbols of each exactly read offset (its edge), then Q's largest, while the
    # patterns per level stay within max_patterns
    S, exact = [idx[0]], []
    white = k.get("white")
    for j, off in enumerate(() if white is None else white.index):
        need = [i for i in range(off, off + B) if i not in S]
        allow = max(int(max_patterns), EXACT_FIRST_PATTERNS) if j == 0 else int(max_patterns)
        if off + B <= Q.shape[0] and L ** (len(S) - 1 + len(need)) <= allow:
            S += need
            exact.append(j)
    for i in idx[1:]:
        if i not in S and L ** len(S) <= int(max_patterns):
            S.append(i)
    held = len(S) - 1
    Qr = Q.copy()                                       # the random part left Gaussian: Q less each exactly read offset's
    for j in exact:
        off = white.index[j]
        e = np.zeros(Q.shape[0])
        e[off:off + B] = b
        Qr -= float(white.variance[j]) * np.outer(e, e)
    ws = k.get("white_sampler")
    Q_SS = Qr[np.ix_(S, S)]
    if ws is not None:                                  # the sampler's share over the held symbols, read exactly per tap
        n_s = ws.q.shape[0]
        inside = [j for j, i in enumerate(S) if i < n_s]
        sub = np.zeros((len(S), len(S)))
        sub[np.ix_(inside, inside)] = ws.q[np.ix_([S[j] for j in inside], [S[j] for j in inside])]
        Q_SS = Q_SS - sub
    rest = sp * (float(np.trace(Qr)) - float(np.sum(np.diag(Qr)[S])))
    other = max(float(np.real(budget.sigma_G)) ** 2 - float(np.real(budget.sigma_rjit)) ** 2, 0.0) + float(k.get("var_extra_v2", 0.0))
    xt = budget.get("cci_pdf")
    if budget.get("p_DD") is not None:
        xt = budget.p_DD if xt is None else pdf_convolve(xt, budget.p_DD)
    weight = 1.0 / L ** held
    phases = None                                       # the tone's phases: by its swing over the least Gaussian sigma
    if tones == "arcsine" and k.get("tone_phase_of") and k.get("tone_first") is not None:
        q_min = min((float(a @ Q_SS @ a) for lev in range(L) for pattern in np.ndindex(*([L] * held))
                     for a in [np.r_[lv[lev], lv[list(pattern)]] if held else np.array([lv[lev]])]), default=0.0)
        sigma_min = math.sqrt(max(other + rest + q_min, 0.0))
        swing = top * float(np.sum(np.abs(k.tones[int(k.tone_first)])))
        phases = tone_phases(swing / sigma_min if sigma_min > 0 else float("inf"))
    # the walk's A_s is R_LM h(0) / (L - 1): the volts of a unit of level at the decision
    rlm = (L - 1) * float(np.min(np.diff(lv))) / float(lv[-1] - lv[0]) if L > 2 else 1.0
    unit_v = float(a_s) * (L - 1) / rlm / top
    laws = []                                           # each level's patterns: (x, y, sigma)
    for lev in range(L):
        mine = []
        for pattern in np.ndindex(*([L] * held)):
            a = np.r_[lv[lev], lv[list(pattern)]] if held else np.array([lv[lev]])
            fixed = {i: float(v) for i, v in zip(S, a)}
            steps = [(j, float(sum(bm * fixed[white.index[j] + i] for i, bm in enumerate(b)))) for j in exact]
            joint = k.get("tx_unit") is not None
            q = bounded_law(k, k.base_v, fixed=fixed, tones=tones, exact=tuple((j, z) for j, z in steps if z) if joint else (),
                            phases=phases)
            if xt is not None:
                q = pdf_convolve(q, xt)
            for j, z in (() if joint else steps):       # each exactly read offset's move times its edge's step
                if z:
                    q = pdf_convolve(q, _binned(z * white.moves[j], white.weights, k.bin_v))
            if ws is not None:                          # each Rx FFE tap's own offset, read exactly over the held symbols
                for mv in _sampler_tap_moves(ws, fixed):
                    q = pdf_convolve(q, _binned(mv, ws.weights, k.bin_v))
            y = np.asarray(q.y, dtype=float)
            mine.append((np.asarray(q.x_v, dtype=float), y / y.sum(), math.sqrt(max(other + rest + float(a @ Q_SS @ a), 0.0))))
        laws.append(mine)
    # each threshold half-way between two neighbouring levels: their nominal places ("nominal"), or their means at the decision,
    # as a slicer's thresholds adapted to the levels sit ("means"; a level's mean moves with the jitter where the symbols step)
    at = unit_v * lv
    if thresholds == "means":
        at = at + np.array([np.mean([float(np.dot(x, y)) for x, y, _ in mine]) for mine in laws])
        if own_v:
            at = at - float(own_v) * lv
    elif thresholds != "nominal":
        raise ValueError(f"thresholds is 'means' or 'nominal', not {thresholds!r}")
    cut = (at[1:] + at[:-1]) / 2
    ser = 0.0
    for lev, mine in enumerate(laws):
        up = cut[lev] - unit_v * lv[lev] if lev < L - 1 else None
        down = unit_v * lv[lev] - cut[lev - 1] if lev > 0 else None
        for x, y, sigma in mine:
            e = 0.0
            if shift_v:
                x = x + float(shift_v)
            if up is not None:
                e += float(np.dot(y, ndtr(-(up - x) / sigma))) if sigma > 0 else float(np.sum(y[x > up]))
            if down is not None:
                e += float(np.dot(y, ndtr(-(down + x) / sigma))) if sigma > 0 else float(np.sum(y[x < -down]))
            ser += weight * e / L
    return float(ser)
