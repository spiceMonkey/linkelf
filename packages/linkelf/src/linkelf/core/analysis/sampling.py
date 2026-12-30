"""What the samples per UI cost a time-domain run: the error of a jittered transmitter's hold and of a sampler's
interpolation, estimated from the link's pulse on the run's own grid.

**The hold.** A transmitter with jitter moves each symbol by its own offset
(:func:`~linkelf.core.signal.sources.stimulus.jittered_hold_chunk`). An offset that falls between two samples is placed by a
linear blend of the two whole-sample shifts, a first-order interpolation. With u the offset's fraction of a sample, dt the sample
period and p the link's pulse at the point where it is read, the symbol's contribution is off by

    e = (1/2) u (1 - u) dt^2 p''(t),

while the jitter's own amplitude noise is, to first order, tau T p'(t). So what the grid costs is set by the pulse's curvature
against its slope at the sampling phase, rho_2 = sqrt(sum_k p''(t_s + k T)^2 / sum_k p'(t_s + k T)^2) in 1 / UI, and not by the
rise time alone: a pulse that is flat at the eye centre has little jitter noise and a large curvature, and its relative error is
large where its absolute error is small. Hence two figures: the error against the jitter noise, and against the cursor.

- Each sample: RMS error over RMS jitter noise = G(sigma M) rho_2 / (M^2 sigma), with G(s) the RMS of u (1 - u) / 2 for a
  Gaussian offset of s samples (:func:`blend_rms`): rho_2 / (2 M) while the jitter is well below a sample, falling as 1 / M, and
  0.0913 rho_2 / (M^2 sigma) once it is above half a sample, falling as 1 / M^2.
- The noise's RMS reads high by about (rho_2 / M)^2 / 8 of the first-order noise while the offsets are below a sample, and by less
  once they are above. The blend is linear in the offset's size on each side of a sample, so a sample reads p' tau, odd in the offset
  tau (in samples), and (1/2) p'' abs(tau), even in it, which add in power: the ratio of their powers is (rho_2 / M)^2 / 4. This is not
  half the square of each sample's error: the waveform's own second-order term, (1/2) p'' tau^2, is even too and goes with the
  error (their sum is the blend's), so the RMS rises by more than the error alone would raise it.

**The sampler.** A sampler reads between samples by its interpolator, whatever moves its instant (jitter, a clock recovery, a
phase between samples). Four-point Lagrange is off by u (1 - u) (1 + u) (2 - u) / 24 times the waveform's fourth difference,
linear by u (1 - u) / 2 times its second: :func:`interpolation_error`.

**Accuracy** (three links, a Gaussian edge of 0.15,
0.3 and 0.6 UI (20 to 80 %) through one pole, read at the eye's centre with 0.01 and 0.05 UI RMS of jitter in both modes at 8, 16, 32
and 64 samples per UI, against the exact waveform with the block's own offsets). The error over the cursor was 0.2 to 1.1 % at 8
samples per UI, 0.09 to 0.33 % at 16, 0.03 to 0.07 % at 32 and 0.009 to 0.016 % at 64. The estimate of it is within 0.86 to 1.01 of
the measured on the two slower links and 0.49 to 0.96 on the sharpest, low where the jitter is large against the edge (0.05 UI on a
0.15 UI edge: the noise at the eye's centre is second order there, which a first-order slope does not hold). Each sample's error
over the jitter noise is within 0.84 to 1.22 at 16 samples per UI and more, but for the sharpest link at 16 (0.71), and at 8 on that
link 0.41 to 0.63: the estimates use differences of the pulse on the run's own grid, which read a sharp pulse's curvature low at 8
samples per UI. The RMS excess is rough, within a factor of 4 either way. Read on a slope instead of the eye's centre (the Gaussian
edge of 0.3 UI alone) the first two are within 15 %. They are estimates of size, not
corrections.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["HoldJitterError", "blend_rms", "hold_jitter_error", "interpolation_error"]

#: the RMS of u (1 - u) / 2 for u uniform on a sample: sqrt(1 / 30) / 2, what :func:`blend_rms` tends to for a large jitter
BLEND_RMS_UNIFORM = float(np.sqrt(1.0 / 30.0) / 2.0)
#: the RMS of u (1 - u) (1 + u) (2 - u) / 24 for u uniform on a sample: four-point Lagrange's error per unit fourth difference
CUBIC_RMS_UNIFORM = 0.016848


class HoldJitterError(NamedTuple):
    """What the grid costs a jittered transmitter's noise at the sampler (:func:`hold_jitter_error`).

    ``samples_per_ui``: M. ``jitter_ui``: the offsets' RMS the estimate is for. ``rho2_per_ui``: the pulse's curvature over its
    slope at the sampling phase, in 1 / UI. ``noise_over_cursor``: the jitter's amplitude noise, first order, RMS over the cursor.
    ``per_sample``: each sample's error, RMS over the jitter noise's RMS. ``rms_excess``: how far the noise's RMS reads high,
    as a fraction. ``error_over_cursor``: each sample's error, RMS over the cursor, ``per_sample * noise_over_cursor``.
    ``error_over_eye``: the same over half the height of an inner eye, the cursor over L - 1."""

    samples_per_ui: int
    jitter_ui: float
    rho2_per_ui: float
    noise_over_cursor: float
    per_sample: float
    rms_excess: float
    error_over_cursor: float
    error_over_eye: float


def blend_rms(sigma_samples) -> float:
    """The RMS of u (1 - u) / 2, with u the fraction of a sample of a Gaussian offset of RMS ``sigma_samples`` samples.

    The factor of a linear blend's error (module notes): sigma / 2 while the offset is well below a sample (u (1 - u) / 2 is then
    abs(u) / 2), and sqrt(1 / 30) / 2 = 0.0913 once u is spread over the sample.

    Examples
    --------
    >>> round(blend_rms(0.01), 5), round(blend_rms(0.16), 4), round(blend_rms(2.0), 4)
    (0.00492, 0.0602, 0.0913)
    """
    s = float(sigma_samples)
    if s <= 0.0:
        return 0.0
    z = np.linspace(-8.0, 8.0, 32001)
    w = np.exp(-0.5 * z * z)
    u = np.abs(s * z) % 1.0
    return float(np.sqrt(np.sum(w * (u * (1.0 - u) / 2.0) ** 2) / np.sum(w)))


def _level_rms(n_levels: int) -> float:
    """The RMS of L equally likely, equally spaced levels between -1 and 1: sqrt((L + 1) / (3 (L - 1)))."""
    n = int(n_levels)
    return float(np.sqrt((n + 1) / (3.0 * (n - 1))))


def _at_phase(x: np.ndarray, m: int, cursor: int, reach: int) -> np.ndarray:
    """The UI-spaced sample indices at the cursor's phase that have ``reach`` samples either side."""
    first = cursor - ((cursor - reach) // m) * m
    return np.arange(first, x.size - reach, m)


#: a pulse whose slope and curvature at the UI-spaced samples are both under this share of its cursor is flat where it is read
_FLAT = 1e-12


def hold_jitter_error(pulse, samples_per_ui, jitter_ui, *, n_levels=2, mode="edge", cursor=None) -> HoldJitterError:
    """What a grid of M samples per UI costs the amplitude noise of a transmitter's jitter (module notes).

    Parameters
    ----------
    pulse : array_like
        The link's response to one symbol at the sampler, on the run's grid, for a level of 1 (the cursor is the outer level).
    samples_per_ui : int
        M.
    jitter_ui : float
        The RMS of the transmitter's offsets, in UI (a random jitter's sigma and a dual-Dirac's amplitude in quadrature). 0: the
        figures that do not need it, with ``per_sample`` at its small-jitter limit rho_2 / (2 M).
    n_levels : int, default 2
    mode : {"edge", "pulse"}, default "edge"
        The transmitter's ``jitter_mode`` (its default ``"edge"``). ``"edge"``: each transition moves, so the step
        response stands for the pulse and a transition's RMS for a level's. ``"pulse"``: each symbol's whole pulse moves, the
        standard's per-symbol model.
    cursor : int, optional
        The sample of ``pulse`` the sampler takes. Default: its largest.

    Returns
    -------
    HoldJitterError
        A pulse that is flat where it is read (slope and curvature both 0 at every UI-spaced sample: an unfiltered hold at its
        centre) has no jitter noise at this order and no error: ``rho2_per_ui``, ``per_sample`` and ``rms_excess`` are 0, not
        infinite. With a slope of 0 and a curvature above 0 the ratios are infinite: an error with no noise
        under it.

    Examples
    --------
    A Gaussian pulse of 0.4 UI RMS read at its peak, at 16 samples per UI and with 0.01 UI of jitter. The pulse is flat where it is
    read, so its jitter noise is small and its curvature large against its slope: each sample of the jitter noise is off by
    0.39 of that noise, which is 0.15 % of the cursor, and the noise's RMS reads 13 % high (12.8 % against the exact waveform's in a
    draw of 400,000; module notes, on why it is not half the square of 0.39).

    >>> m = 16
    >>> t = (np.arange(8 * m) - 4 * m) / m
    >>> e = hold_jitter_error(np.exp(-0.5 * (t / 0.4) ** 2), m, 0.01, mode="pulse")
    >>> round(e.rho2_per_ui, 1), round(e.per_sample, 2), round(e.rms_excess, 4), round(e.error_over_cursor, 5)
    (16.6, 0.39, 0.1349, 0.00154)
    >>> coarse = hold_jitter_error(np.exp(-0.5 * (t[::2] / 0.4) ** 2), 8, 0.01, mode="pulse")
    >>> round(coarse.rms_excess / e.rms_excess, 1)                 # half the samples per UI: about four times the excess
    3.6
    """
    p = np.asarray(pulse, dtype=float)
    m = int(samples_per_ui)
    if mode not in ("pulse", "edge"):
        raise ValueError(f'mode is "pulse" or "edge", not {mode!r}')
    if p.ndim != 1 or p.size < 2 * m + 3:
        raise ValueError("the pulse is one-dimensional and at least two UI long")
    at = int(np.argmax(np.abs(p))) if cursor is None else int(cursor)
    if not 0 <= at < p.size:
        raise ValueError(f"the cursor, sample {at}, is not in the pulse")
    main = float(abs(p[at]))
    if main == 0.0:
        raise ValueError("the pulse is 0 at its cursor")
    x, level = p, _level_rms(n_levels)
    if mode == "edge":                                              # a transition's step: the pulse summed over the UIs before
        x = p.copy()
        for j in range(m, p.size):
            x[j] += x[j - m]
        level *= np.sqrt(2.0)                                       # a_k - a_(k-1), two independent levels
    i = _at_phase(x, m, at, 1)
    d1 = (x[i + 1] - x[i - 1]) / 2.0                                # per sample
    d2 = x[i + 1] - 2.0 * x[i] + x[i - 1]
    slope, curve = float(np.sqrt(np.sum(d1 ** 2))), float(np.sqrt(np.sum(d2 ** 2)))
    sigma = float(jitter_ui)
    if max(slope, curve) <= _FLAT * main:                           # flat where it is read (an unfiltered hold at its centre):
        slope = curve = 0.0                                         # no jitter noise at this order, and no error of the grid
    rho2 = m * curve / slope if slope > 0.0 else (float("inf") if curve > 0.0 else 0.0)
    noise = sigma * m * level * slope / main
    if sigma > 0.0:
        error = blend_rms(sigma * m) * level * curve / main
        per_sample = error / noise if noise > 0.0 else (float("inf") if error > 0.0 else 0.0)
    else:
        error, per_sample = 0.0, rho2 / (2.0 * m)
    return HoldJitterError(m, sigma, float(rho2), float(noise), float(per_sample), float((rho2 / m) ** 2 / 8.0), float(error),
                           float(error * (int(n_levels) - 1)))


def interpolation_error(pulse, samples_per_ui, *, n_levels=2, interp="cubic", cursor=None) -> float:
    """What a sampler's interpolator costs where it reads between samples (module notes).

    Parameters
    ----------
    pulse : array_like
        The link's response to one symbol at the sampler, on the run's grid, for a level of 1.
    samples_per_ui : int
    n_levels : int, default 2
    interp : {"cubic", "linear"}, default "cubic"
        The sampler's ``interp``: four-point Lagrange, or linear.
    cursor : int, optional
        The sample the sampler takes. Default: the pulse's largest.

    Returns
    -------
    float
        The RMS of the sample's error over the cursor, for an instant anywhere between two samples: the waveform's fourth
        difference times 0.0168 (cubic), or its second times 0.0913 (linear). An instant on the grid has none.

    Examples
    --------
    >>> m = 16
    >>> t = (np.arange(8 * m) - 4 * m) / m
    >>> p = np.exp(-0.5 * (t / 0.4) ** 2)
    >>> round(interpolation_error(p, m), 7), round(interpolation_error(p, m, interp="linear"), 5)
    (2.96e-05, 0.00233)
    """
    p = np.asarray(pulse, dtype=float)
    m = int(samples_per_ui)
    if interp not in ("cubic", "linear"):
        raise ValueError(f'interp is "cubic" or "linear", not {interp!r}')
    at = int(np.argmax(np.abs(p))) if cursor is None else int(cursor)
    main = float(abs(p[at]))
    if main == 0.0:
        raise ValueError("the pulse is 0 at its cursor")
    i = _at_phase(p, m, at, 2)
    if interp == "linear":
        d, factor = p[i + 1] - 2.0 * p[i] + p[i - 1], BLEND_RMS_UNIFORM
    else:
        d, factor = p[i + 2] - 4.0 * p[i + 1] + 6.0 * p[i] - 4.0 * p[i - 1] + p[i - 2], CUBIC_RMS_UNIFORM
    return float(factor * _level_rms(n_levels) * np.sqrt(np.sum(d ** 2)) / main)
