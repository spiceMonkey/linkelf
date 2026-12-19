"""The error ratios of a walk at its slicer, for any number of equally spaced levels (private).

A walk (:func:`~linkelf.engines.statistical.walk.walk`) keeps its interference as a binned PDF and its noise as terms. The error ratio
far down a tail is read from the parts, not from the final binned PDF, whose Gaussian ends where its tails hold a set small fraction
of the target (:data:`~linkelf.engines.statistical.noise.GAUSSIAN_TAIL_FRACTION`): :func:`error_ratios` takes the form that fits how the
walk took its jitter, and both the walk's own ``ser`` and ``ber`` and :func:`~linkelf.system.link_analysis.walk_ber` are read here, so
that they are one figure."""

from __future__ import annotations

import math

import numpy as np
from scipy.special import ndtr

from linkelf.core.operators import distributions as P

__all__ = ["error_ratios", "bit_ratio", "gaussian_ser", "moved_jitter", "pdf_changed"]


def pdf_changed(result) -> bool:
    """Whether the walk's PDF was changed after its budget (an ADC's quantization or clipping), which the closed forms do not hold."""
    before = result.budget.get("pdf_before_quantization")
    return before is not None and before is not result.pdf


def bit_ratio(ser, n_levels) -> float | None:
    """The bit error ratio of a symbol error ratio with Gray-coded levels, one bit per error to a neighbouring level: ``ser / log2(L)``.
    None where L is not a power of two: the bits an error costs are then the mapping's, over more than one symbol."""
    L = int(n_levels)
    if ser is None or L < 2 or L & (L - 1):
        return None
    return float(ser) / (L.bit_length() - 1)


def error_ratios(result) -> tuple:
    """The symbol and bit error ratios of a walk of equally spaced levels, ``(ser, ber)``, each level equally likely and the thresholds
    half-way between the levels; ``ber`` None where the number of levels is not a power of two (:func:`bit_ratio`).

    - A walk over interleaved lanes that differ: the mean over their phases
      (:func:`~linkelf.engines.statistical._lanes.lane_error_ratio`).
    - A walk that took its jitter through each clock's own kernel: the error ratio given the symbols
      (:func:`~linkelf.engines.statistical._jitter_kernels.kernel_error_ratio`).
    - Two levels whose transmitter's jitter moves each symbol's pulse: the moved pulses (:func:`moved_ber`).
    - Otherwise the binned interference with the Gaussian terms in closed form (:func:`gaussian_ser`); on more than two levels a
      pulse-mode transmitter's jitter is in them to first order, through the slope.
    - A PDF an ADC changed after the budget: summed from the binned PDF
      (:func:`~linkelf.core.analysis.patterns.shared_pdf_errors`), which ends where its Gaussian does."""
    L = int(result.fom.n_levels)
    b, a = result.budget, float(result.A_s)
    if "lanes" in b:
        from linkelf.engines.statistical._lanes import lane_error_ratio

        ser = lane_error_ratio(b, a)
    elif pdf_changed(result):
        from linkelf.core.analysis.patterns import shared_pdf_errors

        levels = a * (2.0 * np.arange(L) - (L - 1))
        ser = shared_pdf_errors(result.pdf, levels, (levels[1:] + levels[:-1]) / 2).ser
    elif "kernels" in b:
        from linkelf.engines.statistical._jitter_kernels import kernel_error_ratio

        ser = kernel_error_ratio(b, a)
    else:
        moved = moved_jitter(result) if L == 2 else None
        ser = gaussian_ser(b, a, a, L) if moved is None else moved_ber(result, moved)
    return float(ser), bit_ratio(ser, L)


def gaussian_ser(budget, up_v, down_v, n_levels=2) -> float:
    """The symbol error ratio with the interference's binned PDF (the residual ISI, the crosstalk and the dual-Dirac jitter) and the
    Gaussian terms, ``sigma_G``, in closed form: each of the ``n_levels - 1`` eyes is crossed from below where the sum passes ``up_v``
    and from above where it passes ``down_v``, SER = (L - 1) / L sum_x q(x) [Q((up - x) / sigma_G) + Q((down + x) / sigma_G)]."""
    q = P.pdf_convolve(budget.isi_and_xtalk_pdf, budget.p_DD)
    y = np.asarray(q.y, dtype=float)
    y = y / y.sum()
    x = q.x_v
    sigma = float(np.real(budget.sigma_G))
    if sigma > 0:
        low = ndtr(-(up_v - x) / sigma)                                 # the lower level crosses up: x + g > up
        high = ndtr(-(down_v + x) / sigma)                              # the upper level crosses down: x + g < -down
    else:
        low, high = (x >= up_v).astype(float), (x < -down_v).astype(float)
    return float((n_levels - 1) / n_levels * (np.dot(y, low) + np.dot(y, high)))


def moved_jitter(result) -> dict | None:
    """As :func:`linkelf.system.link_analysis.moved_jitter`, which calls it."""
    from linkelf.core.analysis.jitter_to_voltage import BOUNDED_POINTS, clock_offsets
    from linkelf.core.noise.jitter import PeriodicJitter, timing_distribution

    t = result.budget.get("timing")
    if t is None:
        return None
    tx_dd = float(t.tx_dd_ui) if t.tx_moves else 0.0
    offsets = clock_offsets(tx_dd, t.tx_bounded) if t.tx_moves else None
    alternating = float(t.tx_alternating_ui) if t.tx_moves else 0.0
    shifts = clock_offsets(0.0, t.sampler_bounded, phases_ui=t.get("clock_phases_ui") or ())   # The phases
    tones = tuple((abs(float(b)), float(f)) for b, f in (t.get("clock_tones") or ()) if b)
    if tones:
        sine = timing_distribution(PeriodicJitter(tones), n_bins=BOUNDED_POINTS)
        shifts = sine if shifts is None else _combined(shifts, sine, BOUNDED_POINTS)
    if offsets is None and not alternating and shifts is None and not t.sampler_alternating_ui:
        return None
    dd = float(result.jitter_ui[1]) if result.jitter_ui is not None else 0.0
    return {"offsets_ui": offsets, "alternating_ui": alternating, "shifts_ui": shifts,
            "alternating_shift_ui": float(t.sampler_alternating_ui), "sampling_dd_ui": max(dd - tx_dd - sum(b for b, _ in tones), 0.0),
            "tx_rj_ui": float(t.get("tx_rj_ui", 0.0)) if t.tx_moves else 0.0}


def _combined(a, b, points) -> tuple:
    """The sum of two independent offsets' distributions ``(values, probabilities)``, binned onto ``points`` equal bins over its range,
    each at its mean (the variance kept to the bins' widths)."""
    x = (np.asarray(a[0], dtype=float)[:, None] + np.asarray(b[0], dtype=float)[None, :]).ravel()
    p = (np.asarray(a[1], dtype=float)[:, None] * np.asarray(b[1], dtype=float)[None, :]).ravel()
    edges = np.linspace(x.min(), x.max(), int(points) + 1)
    k = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, int(points) - 1)
    w = np.bincount(k, weights=p, minlength=int(points))
    m = np.bincount(k, weights=p * x, minlength=int(points))
    keep = w > 0
    return m[keep] / w[keep], w[keep] / w[keep].sum()


def moved_ber(result, moved: dict) -> float:
    """:func:`~linkelf.system.link_analysis.walk_ber` with the pulses moved (its notes): the top level's error ratio over the moved interference, the crosstalk, the
    slope's dual-Dirac and the Gaussian terms."""
    from linkelf.core.analysis.jitter_to_voltage import moved_pulse_eyes

    b, t = result.budget, result.budget.timing
    sbr = np.asarray(result.fom.sbr, dtype=float)
    bin_v = float(result.pdf.bin_v)
    kw = {k: v for k, v in moved.items() if k not in ("sampling_dd_ui", "tx_rj_ui")}
    # the random jitter through the slopes where the pulses are moved to, in place of the slope at the unmoved instant: the
    # transmitter's own on the other cursors with their offsets (its points), the rest of it and the decision's own in closed form
    rj = float(result.jitter_ui[0]) if result.jitter_ui is not None else 0.0
    rj_tx = min(float(moved["tx_rj_ui"]), rj)
    rj_rest = math.sqrt(max(rj ** 2 - rj_tx ** 2, 0.0))
    eyes = moved_pulse_eyes(sbr, int(result.cursor), int(t.samples_per_ui), 2, bin_v, cancelled_v=t.cancelled_v, interp=t.interp,
                            drop_small_cursors=t.drop_small_cursors, random_ui=rj_tx, **kw)
    dd = P.pdf_peak_distortion(moved["sampling_dd_ui"] * np.asarray(result.fom.h_J, dtype=float), 2, bin_v,
                               drop_small_cursors=t.drop_small_cursors)
    rest = dd if "cci_pdf" not in b else P.pdf_convolve(b.cci_pdf, dd)
    base = max(float(np.real(b.sigma_G)) ** 2 - float(np.real(b.get("sigma_rjit", 0.0))) ** 2, 0.0)
    a = float(result.A_s)
    ber = 0.0
    for e in eyes:
        q = P.pdf_convolve(e.others, rest)
        y = np.asarray(q.y, dtype=float)
        y = y / y.sum()
        for v, w, s in zip(e.own_v, e.own_p, e.own_slope_v_per_ui):
            sigma = math.sqrt(base + rj ** 2 * s ** 2 + rj_rest ** 2 * e.slope2_v2_per_ui2)
            tail = ndtr(-(a + v + q.x_v) / sigma) if sigma > 0 else (q.x_v < -(a + v)).astype(float)
            ber += e.weight * w * float(np.dot(y, tail))
    return float(ber)
