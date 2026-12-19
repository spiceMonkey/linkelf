"""Optical measurements on a power waveform: the levels, OMA, extinction ratio, average power, the optical eye and RIN referred to OMA.

What a transmitter's optical output is specified by: the
optical modulation amplitude (OMA, the outer levels' difference), the extinction ratio (ER, their ratio) and the average
power (:func:`linkelf.core.signal.optical.field.levels_to_oma_er`), the eye of the optical power, and the relative intensity noise
referred to the OMA, RIN_OMA = 10 log10(S_P / OMA^2) with S_P the one-sided density of the power's fluctuation in W^2/Hz:
the RIN of a laser referred to the swing that carries the data instead of to the average power. The definitions follow
the IEEE 802.3 optical PMD clauses for NRZ and PAM4 (outer levels; not checked against the clause text); their measurement procedures (the square-wave and SSPRQ patterns, the reference receiver, the averaging windows)
are in :mod:`linkelf.core.analysis.optical.tdecq` and :mod:`linkelf.core.analysis.optical.signal_checks`.

Inputs are the detected power of a record, :func:`~linkelf.core.signal.optical.field.total_power_w` of a field (the power of every polarization component,
which is what a photodetector sees), sampled on the engine's grid, and the transmitted symbols when the levels are wanted.
A time-domain run keeps the power of an optical block when a probe asks for the block's observable ``"power_w"``
(:mod:`linkelf.blocks.optical`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.signal.optical.field import levels_to_oma_er, total_power_w  # noqa: F401  (total_power_w: read here, kept there)
from linkelf.core.analysis.measure import EyeHistogram, eye_histogram_add, eye_histogram_new

__all__ = ["OpticalLevels", "symbol_alignment", "optical_levels", "optical_eye", "rin_oma_db_per_hz"]


class OpticalLevels(NamedTuple):
    """The levels of an intensity-modulated record, and the numbers a transmitter is specified by."""

    levels_w: np.ndarray            # mean power at the UI centres of each symbol, symbol 0 first
    spread_w: np.ndarray            # the standard deviation about each level (noise and ISI)
    counts: np.ndarray              # samples averaged per level
    oma_w: float                    # highest level minus lowest
    extinction_ratio_db: float      # 10 log10(highest / lowest)
    average_w: float                # mean power of the whole record


def symbol_alignment(power_w, symbols, samples_per_ui, *, max_delay_ui=64):
    """The sample at the centre of the first symbol's UI: the delay and phase where the power follows the symbols best.

    Parameters
    ----------
    power_w : array_like
        Power, one record on the engine's grid, sample 0 the first symbol's first sample.
    symbols : array_like
        Transmitted symbol indices, 0 to M - 1, lowest level first; for a curve whose power falls as the symbol rises (a
        Mach-Zehnder biased on its falling side), give M - 1 - s.
    samples_per_ui : int
    max_delay_ui : int, default 64
        Longest delay tried, UI.

    Returns
    -------
    int
        ``offset_samples`` for :func:`optical_levels` and :func:`optical_eye`: the delay times ``samples_per_ui`` plus the
        phase, the pair whose samples correlate best with the symbols (an increasing curve, so the highest level is the
        highest symbol); where several neighbours tie, as on a flat pulse, the middle of them.

    Examples
    --------
    >>> s = np.random.default_rng(1).integers(0, 4, 400)
    >>> p = np.roll(np.repeat(s * 1e-4 + 1e-4, 8), 21)                                  # 2 UI and 5 samples late
    >>> symbol_alignment(p, s, 8)                                                        # the middle of samples 21 to 28
    25
    """
    p = np.asarray(power_w, dtype=float)
    s = np.asarray(symbols, dtype=float)
    m, d_max = int(samples_per_ui), int(max_delay_ui)
    n = min(s.size, p.size // m - d_max - 1)
    if n < 2:
        raise ValueError("the record is too short for this max_delay_ui")
    sc = s[:n] - s[:n].mean()
    scores = np.empty((d_max + 1) * m)
    for d in range(d_max + 1):
        for ph in range(m):
            x = p[d * m + ph::m][:n]
            scores[d * m + ph] = float(np.dot(x - x.mean(), sc))
    best = int(np.argmax(scores))
    near = scores >= scores[best] - 1e-9 * abs(scores[best])
    lo, hi = best, best
    while lo > 0 and near[lo - 1]:
        lo -= 1
    while hi < near.size - 1 and near[hi + 1]:
        hi += 1
    return lo + (hi - lo + 1) // 2


def optical_levels(power_w, symbols, samples_per_ui, *, offset_samples=0, window_ui=0.2, n_levels=None) -> OpticalLevels:
    """The mean power of each symbol at the centre of its UI, and the OMA, extinction ratio and average power.

    Parameters
    ----------
    power_w : array_like
        Power in W, sample 0 at the first symbol's start; the symbol k is taken around sample ``offset_samples + k m``.
    symbols : array_like
        Transmitted symbol indices 0 to M - 1.
    samples_per_ui : int
        m.
    offset_samples : int, default 0
        Sample at the centre of the first symbol (:func:`symbol_alignment`).
    window_ui : float, default 0.2
        Width of the window averaged around each centre, in UI (0: the centre sample alone).
    n_levels : int, optional
        M; default the largest symbol plus one.

    Returns
    -------
    OpticalLevels
        OMA and ER from the outer levels (:func:`~linkelf.core.signal.optical.field.levels_to_oma_er`), the average from every sample.

    Examples
    --------
    >>> s = np.tile([0, 1, 2, 3], 50)
    >>> p = np.repeat(np.array([0.2, 0.6, 1.0, 1.4])[s] * 1e-3, 8)
    >>> lv = optical_levels(p, s, 8, offset_samples=4)
    >>> np.round(lv.levels_w * 1e3, 12).tolist(), round(lv.oma_w * 1e3, 12), round(lv.extinction_ratio_db, 4)
    ([0.2, 0.6, 1.0, 1.4], 1.2, 8.451)
    """
    p = np.asarray(power_w, dtype=float)
    s = np.asarray(symbols).astype(int)
    m, off = int(samples_per_ui), int(offset_samples)
    if p.ndim != 1:
        raise ValueError("power_w is one record, shape (n,)")
    half = int(np.floor(float(window_ui) * m / 2.0))
    n_lv = int(s.max()) + 1 if n_levels is None else int(n_levels)
    centres = off + m * np.arange(s.size)
    ok = (centres - half >= 0) & (centres + half < p.size)
    idx = centres[ok][:, None] + np.arange(-half, half + 1)[None, :]
    take = p[idx]
    sym = np.repeat(s[ok], idx.shape[1])
    values = take.ravel()
    counts = np.bincount(sym, minlength=n_lv)
    if np.any(counts == 0):
        raise ValueError(f"a level has no sample: counts {counts.tolist()}")
    means = np.bincount(sym, weights=values, minlength=n_lv) / counts
    spread = np.sqrt(np.bincount(sym, weights=(values - means[sym]) ** 2, minlength=n_lv) / counts)
    oe = levels_to_oma_er(np.maximum(means, 0.0))
    return OpticalLevels(means, spread, counts, float(oe.oma_w), float(oe.extinction_ratio_db), float(p.mean()))


def optical_eye(power_w, samples_per_ui, *, offset_samples=0, n_bins=200, power_range_w=None, start_sample=0) -> EyeHistogram:
    """The eye of the optical power: counts per (phase in the UI, power bin), as the electrical eye counts volts.

    Parameters
    ----------
    power_w : array_like
        Power in W.
    samples_per_ui : int
    offset_samples : int, default 0
        Sample of phase 0; give the centre of a UI less half a UI to centre the eye.
    n_bins : int, default 200
    power_range_w : (float, float), optional
        Range of the power axis; default 0 to 1.05 times the largest sample.
    start_sample : int, default 0
        Absolute index of ``power_w[0]``.

    Returns
    -------
    EyeHistogram
        Of :mod:`linkelf.core.analysis.measure`, its ``v_edges`` in W.

    Examples
    --------
    >>> e = optical_eye(np.tile([0.2e-3, 1.0e-3], 50), 1, n_bins=4, power_range_w=(0.0, 1.2e-3))
    >>> e.counts.tolist(), e.outside
    ([[50, 0, 0, 50]], 0)
    """
    p = np.asarray(power_w, dtype=float)
    lo, hi = (0.0, 1.05 * float(p.max(initial=0.0)) or 1.0) if power_range_w is None else map(float, power_range_w)
    eye = eye_histogram_new(int(samples_per_ui), lo, hi, int(n_bins), offset_samples=int(offset_samples))
    return eye_histogram_add(eye, p, int(start_sample))


def rin_oma_db_per_hz(power_w, fs_hz, oma_w, *, band_hz=None):
    """Relative intensity noise referred to the OMA: 10 log10 of the power fluctuation's mean one-sided density over OMA^2.

    Parameters
    ----------
    power_w : array_like
        Power in W of a record whose only change is the noise: a steady level, or a record minus its noiseless twin.
        Its mean is removed.
    fs_hz : float
        Sample rate.
    oma_w : float
        The OMA it is referred to, W.
    band_hz : (float, float), optional
        The band the density is averaged over; default 0 to fs / 2.

    Returns
    -------
    float
        RIN_OMA in dB/Hz.

    Notes
    -----
    The power fluctuation's variance in the band, divided by the band's width and OMA^2: a flat RIN of R dB/Hz on a
    level P gives R + 20 log10(P / OMA).

    Examples
    --------
    >>> x = 1e-3 * (1 + np.random.default_rng(2).standard_normal(1 << 16) * np.sqrt(10 ** -14 * 50e9))   # -140 dB/Hz at 100 GS/s
    >>> round(rin_oma_db_per_hz(x, 100e9, 1e-3), 1), round(rin_oma_db_per_hz(x, 100e9, 2e-3), 1)
    (-140.0, -146.0)
    """
    p = np.asarray(power_w, dtype=float)
    fs, oma = float(fs_hz), float(oma_w)
    if not oma > 0 or not fs > 0:
        raise ValueError("oma_w and fs_hz must be more than 0")
    x = p - p.mean()
    if band_hz is None:
        var, width = float(np.mean(x**2)), fs / 2.0
    else:
        f1, f2 = map(float, band_hz)
        if not 0.0 <= f1 < f2 <= fs / 2.0:
            raise ValueError("band_hz is (f1, f2) with 0 <= f1 < f2 <= fs / 2")
        spec = np.abs(np.fft.rfft(x)) ** 2 / x.size**2
        spec[1:(x.size + 1) // 2] *= 2.0                                     # one-sided, Nyquist bin counted once
        f = np.fft.rfftfreq(x.size, 1.0 / fs)
        var, width = float(spec[(f >= f1) & (f <= f2)].sum()), f2 - f1
    return float(10.0 * np.log10(var / width / oma**2))
