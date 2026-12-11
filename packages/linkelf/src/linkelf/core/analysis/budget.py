"""Noise budget: RMS noise terms at the slicer and their root-sum-square total, as the statistical
engine's figure of merit adds them up (93A-30 to 93A-36), and the common-mode noise of a pulse.

Every term is an RMS voltage at the slicer, in V. Independent sources add in variance
(:func:`noise_rss_v`). One-sided densities are integrated over the channel's frequency grid with a
right-endpoint rule (:func:`one_sided_rms_v`); the UI-rate spectra of
:mod:`linkelf.core.analysis.slicer_noise` have their own RMS (:func:`linkelf.core.analysis.slicer_noise.psd_rms_v`).

Equation numbers refer to IEEE 802.3 annex 93A.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.transforms import phase_samples
from linkelf.core.operators.distributions import BinnedPdf, cdf_inverse_v, pdf_peak_distortion
from linkelf.core.operators.numeric import _vector

__all__ = ["one_sided_rms_v", "rx_noise_rms_v", "band_noise_rms_v", "common_mode_noise_rms_v", "tx_noise_rms_v",
           "isi_rms_v", "jitter_rms_v", "noise_rss_v", "CommonModePeak", "common_mode_peak_v"]


def one_sided_rms_v(f_hz, psd_v2_per_hz):
    """RMS of a one-sided density sampled on a frequency grid (right-endpoint rule).

    sigma^2 = sum_(k >= 1) S(f_k) (f_k - f_(k-1)): the density at each grid point stands for the
    interval below it, so the first point (usually DC) only opens the grid.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz, shape (n_freq,).
    psd_v2_per_hz : array_like
        One-sided density in V^2/Hz (or any unit^2/Hz); the last axis is frequency, leading axes
        are cases.

    Returns
    -------
    float or numpy.ndarray
        One RMS per case.

    Notes
    -----
    This is the discrete form of the integral for sigma_N (93A-35), used also for the AC common-mode noise. A
    trapezoid rule would differ by half the end-point terms, negligible on a 10 MHz grid.

    See Also
    --------
    linkelf.core.analysis.slicer_noise.psd_rms_v : RMS of a two-sided UI-rate density.

    Examples
    --------
    >>> float(one_sided_rms_v([0.0, 1.0, 2.0, 3.0], [9.0, 1.0, 1.0, 2.0]))
    2.0
    """
    f_hz = _vector(f_hz).astype(float)
    psd = np.asarray(psd_v2_per_hz)
    return np.sqrt(np.sum(psd[..., 1:] * np.diff(f_hz), axis=-1))


def rx_noise_rms_v(f_hz, eta0_v2_per_hz, H, *, psd_shape=1.0):
    """RMS receiver thermal noise at the slicer, sigma_N (93A-35).

    sigma_N^2 = integral of eta_0 * shape(f) * |H(f)|^2 over the frequency grid, with H the response
    from the receiver input to the slicer (noise filter, CTF and, with an Rx FFE, its response).

    Parameters
    ----------
    f_hz : array_like
        Frequency grid in Hz.
    eta0_v2_per_hz : float
        One-sided input noise density eta_0 in V^2/Hz (a sheet gives V^2/GHz: divide by 1e9).
    H : array_like
        Complex response on ``f_hz``; leading axes are cases (e.g. CTLE settings).
    psd_shape : float or array_like, default 1
        Relative shape of the input density (H_sy, all ones unless sheet parameter ``USE_ETA0_PSD`` is set).

    Returns
    -------
    float or numpy.ndarray

    Notes
    -----
    ``psd_shape`` weights the density, so it enters linearly.

    See Also
    --------
    one_sided_rms_v, linkelf.core.analysis.slicer_noise.rx_noise_psd

    Examples
    --------
    >>> round(float(rx_noise_rms_v([0.0, 1e9, 2e9], 1e-18, np.array([1.0, 1.0, 0.5]))), 12)
    3.5355339e-05
    """
    return one_sided_rms_v(f_hz, eta0_v2_per_hz * np.asarray(psd_shape) * np.abs(np.asarray(H)) ** 2)


def band_noise_rms_v(f_hz, sigma_v, H, f_baud_hz):
    """RMS at the slicer of broadband noise spread evenly over 0 to f_baud/2 (93A-48, 162-14).

    sigma = sigma_v * sqrt(mean |H(f_k)|^2) over the grid points from the first up to the first at or
    above f_baud/2: the receiver-calibration noise sigma_NE, with H the path from the noise source to
    the slicer.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequency grid in Hz, shape (n_freq,).
    sigma_v : float
        RMS of the noise source in V.
    H : array_like
        Complex response on ``f_hz``; leading axes are cases.
    f_baud_hz : float
        Signalling rate; the band ends at f_baud/2.

    Returns
    -------
    float or numpy.ndarray
        One RMS per case; NaN when the grid does not reach f_baud/2.

    Notes
    -----
    The high-pass part of the calibration noise is ``band_noise_rms_v(f_hz, sigma_bn, H_hp, f_baud_hz)``, that is
    sigma_bn sqrt(mean |H_hp|^2).

    See Also
    --------
    rx_noise_rms_v : noise given as a density.

    Examples
    --------
    >>> float(band_noise_rms_v([0.0, 1.0, 2.0, 3.0], 2.0, np.array([1.0, 1.0, 0.0, 9.0]), 4.0))
    1.632993161855452
    """
    f_hz = _vector(f_hz).astype(float)
    hit = np.flatnonzero(f_hz >= f_baud_hz / 2)
    if hit.size == 0:
        return np.full(np.shape(H)[:-1], np.nan)[()]
    power = np.abs(np.asarray(H)[..., : hit[0] + 1]) ** 2
    return sigma_v * np.sqrt(np.mean(power, axis=-1))


def common_mode_noise_rms_v(f_hz, source_rms_v, H_paths, f_max_hz, *, H=1.0, psd_shape=1.0):
    """RMS differential noise at the slicer from an AC common-mode source at the transmitters.

    The source is white with RMS ``source_rms_v`` over the band up to ``f_max_hz``; each path converts
    it to differential mode (H_paths, e.g. |SDC21| of the through and crosstalk channels) and the
    receiver shapes it (H). Paths are independent: their variances add.

    sigma_path^2 = 2 * source_rms_v^2 / f_last * sum_(k >= 1, f_k <= f_max) shape |H H_path|^2 delta_f,
    with f_last the last grid frequency at or below ``f_max_hz``.

    Parameters
    ----------
    f_hz : array_like
        Frequency grid in Hz, shape (n_freq,).
    source_rms_v : float
        RMS of the common-mode source in V.
    H_paths : array_like
        Shape (n_paths, n_freq) or (n_freq,): common-mode to differential transfer of each path.
    f_max_hz : float
        Upper end of the source band.
    H : array_like, default 1
        Receiver response on ``f_hz`` (noise filter times CTF).
    psd_shape : float or array_like, default 1
        Relative shape of the density, as in :func:`rx_noise_rms_v`.

    Returns
    -------
    float

    Notes
    -----
    The factor 2 takes sheet parameter ``AC_CM_RMS`` as the source before the Tx series source resistor; the
    standard text was not checked. ``psd_shape`` enters linearly.

    See Also
    --------
    rx_noise_rms_v, noise_rss_v

    Examples
    --------
    >>> f = np.array([0.0, 1.0, 2.0, 3.0])
    >>> float(common_mode_noise_rms_v(f, 1.0, np.ones((2, 4)), 2.5))
    2.0
    """
    f_hz = _vector(f_hz).astype(float)
    n = int(np.count_nonzero(f_hz <= f_max_hz))
    paths = np.atleast_2d(np.asarray(H_paths))[:, :n]
    weight = np.asarray(psd_shape) * np.abs(np.asarray(H)) ** 2
    weight = weight[..., :n] if np.ndim(weight) else weight
    density = 2 * source_rms_v**2 / f_hz[n - 1] * weight * np.abs(paths) ** 2
    return noise_rss_v(one_sided_rms_v(f_hz[:n], density))


def tx_noise_rms_v(cursor_v, snr_tx_db):
    """RMS transmitter noise at the slicer, sigma_TX = cursor * 10^(-SNR_TX / 20) (93A-30).

    Parameters
    ----------
    cursor_v : float
        Peak of the pulse response (main cursor) in V; (L - 1) A_s / R_LM in the terms of Annex 93A.
    snr_tx_db : float
        Transmitter signal-to-noise-and-distortion ratio in dB.

    Returns
    -------
    float

    Examples
    --------
    >>> round(float(tx_noise_rms_v(0.5, 20.0)), 12)
    0.05
    """
    return cursor_v * 10 ** (-snr_tx_db / 20)


def isi_rms_v(cursors_v, symbol_power):
    """RMS of residual interference, sigma_X * ||cursors|| (93A-31).

    Parameters
    ----------
    cursors_v : array_like
        Symbol-spaced residual cursors in V (precursors, cursors the DFE leaves, far cursors);
        the last axis is UI.
    symbol_power : float
        Symbol variance sigma_X^2 (:func:`linkelf.core.operators.distributions.pam_power`).

    Returns
    -------
    float or numpy.ndarray

    Examples
    --------
    >>> float(isi_rms_v([0.3, 0.4], 1.0))
    0.5
    """
    return np.sqrt(symbol_power) * np.linalg.norm(np.asarray(cursors_v, dtype=float), axis=-1)


def jitter_rms_v(h_j_v_per_ui, jitter_rms_ui, symbol_power):
    """RMS voltage noise of transition jitter through the pulse slope, sigma_J sigma_X ||h_J|| (93A-32).

    The RMS of :func:`linkelf.core.analysis.jitter_to_voltage.jitter_to_voltage_psd` (Parseval), without forming the
    spectrum.

    Parameters
    ----------
    h_j_v_per_ui : array_like
        Symbol-spaced slope h_J in V/UI (:func:`linkelf.core.analysis.jitter_to_voltage.jitter_response`); last axis UI.
    jitter_rms_ui : float
        RMS jitter in UI; the figure of merit of 93A.1.6 uses sqrt(A_DD^2 + sigma_RJ^2).
    symbol_power : float
        Symbol variance sigma_X^2.

    Returns
    -------
    float or numpy.ndarray

    See Also
    --------
    linkelf.core.analysis.jitter_to_voltage.jitter_to_voltage_psd

    Examples
    --------
    >>> float(jitter_rms_v([3.0, 4.0], 0.1, 1.0))
    0.5
    """
    return jitter_rms_ui * np.sqrt(symbol_power) * np.linalg.norm(np.asarray(h_j_v_per_ui, dtype=float), axis=-1)


def noise_rss_v(sigmas_v):
    """Root-sum-square of independent RMS terms (the 93A-36 denominator, and any noise ledger).

    Parameters
    ----------
    sigmas_v : array_like
        RMS terms in V; nested sequences are flattened.

    Returns
    -------
    float

    Examples
    --------
    >>> float(noise_rss_v([3.0, [4.0], 0.0]))
    5.0
    """
    parts = sigmas_v if isinstance(sigmas_v, (list, tuple)) else [sigmas_v]
    flat = np.concatenate([np.ravel(np.asarray(p, dtype=float)) for p in parts]) if parts else np.zeros(0)
    return float(np.linalg.norm(flat))


class CommonModePeak(NamedTuple):
    peak_v: float
    phase: int  # 0-based sample within the UI
    pdf: BinnedPdf  # the peak-distortion PDF at that phase


def common_mode_peak_v(pulse_v, samples_per_ui, n_levels, probability, bin_v, *, drop_small_cursors=False):
    """Worst sampling phase of a common-mode (or mode-converted) pulse: its peak at a probability.

    At each phase the symbol-spaced samples give a peak-distortion PDF (93A-39); the peak is the
    voltage below which the PDF holds ``probability``, negated. The phase with the largest peak wins,
    the first on a tie.

    Parameters
    ----------
    pulse_v : array_like
        Pulse response in V.
    samples_per_ui, n_levels : int
    probability : float
        Tail probability, e.g. 1e-7.
    bin_v : float
        PDF bin width in V.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`linkelf.core.operators.distributions.pdf_peak_distortion`. True removes cursors of at most one bin.

    Returns
    -------
    CommonModePeak

    Notes
    -----
    Every cursor is kept, and cursors between half a bin and one bin round up to a bin, so a bin that is coarse
    against a common-mode pulse raises the peak. Choose ``bin_v`` well below the smallest cursor that matters.

    See Also
    --------
    linkelf.core.operators.distributions.pdf_peak_distortion

    Examples
    --------
    >>> r = common_mode_peak_v([0.0, 0.5, 0.0, 0.25], 2, 2, 0.1, 0.25)
    >>> float(r.peak_v), r.phase
    (0.75, 1)
    """
    best = None
    for phase in range(int(samples_per_ui)):
        pdf = pdf_peak_distortion(phase_samples(pulse_v, phase, samples_per_ui), n_levels, bin_v,
                                  drop_small_cursors=drop_small_cursors)
        peak_v = -float(cdf_inverse_v(pdf.x_v, np.cumsum(pdf.y), probability))
        if best is None or peak_v > best.peak_v:
            best = CommonModePeak(peak_v, phase, pdf)
    return best
