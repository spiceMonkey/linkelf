"""Noise densities at the slicer: receiver, transmitter, calibration, crosstalk, quantization; folding.

Densities are two-sided, in V^2/Hz (voltage) or UI^2/Hz (timing), unless a name says otherwise.
Symbol-spaced spectra live on the UI-rate FFT grid f = k * f_baud / num_ui, k = 0 .. num_ui - 1 (the
upper half holds the negative frequencies). Equation numbers refer to IEEE 802.3 annexes 93A and 178A.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import BinnedPdf, pdf_convolve, pdf_rms_v, pdf_stretch, pdf_uniform
from linkelf.core.operators.numeric import _vector
from linkelf.core.analysis.clipping import _convolve_on_support
from linkelf.core.operators.transforms import fit_length, mirror_spectrum, power_spectrum, symbol_spaced

__all__ = ["rx_noise_psd", "injected_noise_psd", "fold_to_ui_rate", "psd_rms_v", "response_psd", "tx_noise_psd",
           "XtalkPsd", "xtalk_psd", "quantization_noise_pdf", "data_power_weight", "xtalk_power_weight",
           "integrated_xtalk_v", "xtalk_worst_phase_rms_v"]


def rx_noise_psd(eta0_v2_per_hz, H_ctf, H_rx):
    """Continuous Rx thermal noise density at the slicer, before folding (178A-19 of IEEE P802.3dj D3.3, a draft).

    S(f) = eta_0 / 2 * |H_ctf(f) H_r(f)|^2. A time-domain noise source starts here.

    Parameters
    ----------
    eta0_v2_per_hz : float
        One-sided input noise density eta_0 in V^2/Hz.
    H_ctf, H_rx : array_like
        Receiver CTF and noise filter on the same frequencies.

    Returns
    -------
    numpy.ndarray
        Two-sided density in V^2/Hz.

    Examples
    --------
    >>> rx_noise_psd(2e-18, np.array([1.0, 0.5]), 1.0).tolist()
    [1e-18, 2.5e-19]
    """
    return eta0_v2_per_hz / 2 * np.abs(np.asarray(H_ctf) * H_rx) ** 2


def injected_noise_psd(ns_v2_per_hz, H_path, H_ctf, H_rx):
    """Calibration noise at the slicer, continuous two-sided form (178A-27).

    Parameters
    ----------
    ns_v2_per_hz : array_like
        One-sided injected density (:func:`~linkelf.core.noise.devices.injected_noise_flat` or :func:`~linkelf.core.noise.devices.injected_noise_highpass`).
    H_path, H_ctf, H_rx : array_like
        Noise path, receiver CTF and noise filter.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> injected_noise_psd(np.array([2.0]), 0.5, 1.0, 1.0).tolist()
    [0.25]
    """
    return np.asarray(ns_v2_per_hz) / 2 * np.abs(np.asarray(H_path) * H_ctf * H_rx) ** 2


# ------------------------------------------------------------------ folding

def fold_to_ui_rate(psd_fine, num_ui, samples_per_ui):
    """Alias a density to the UI rate: S_ui(f) = sum_m S(f + m f_baud) (178A-19, 178A-26).

    This is what sampling a stationary noise once per UI does.

    Parameters
    ----------
    psd_fine : array_like
        Two-sided density on f = 0 .. M f_baud / 2 in steps of f_baud / num_ui
        (num_ui * M / 2 + 1 values).
    num_ui : int
        UI-rate FFT length.
    samples_per_ui : int
        Oversampling M of the fine grid.

    Returns
    -------
    numpy.ndarray
        num_ui values on the UI-rate FFT grid, exactly symmetric.

    Notes
    -----
    The last mirroring step makes the result exactly symmetric; without it the values agree to round-off.

    Examples
    --------
    >>> fold_to_ui_rate(np.ones(5), 4, 2).tolist()
    [2.0, 2.0, 2.0, 2.0]
    """
    aliases = mirror_spectrum(psd_fine).reshape(int(samples_per_ui), int(num_ui))
    return mirror_spectrum(aliases.sum(axis=0)[: int(num_ui) // 2 + 1])


def psd_rms_v(psd_v2_per_hz, delta_f_hz):
    """RMS of a two-sided density sampled every delta_f_hz (works for any unit, e.g. UI^2/Hz).

    Parameters
    ----------
    psd_v2_per_hz : array_like
        Density; the last axis is frequency.
    delta_f_hz : float

    Returns
    -------
    float or numpy.ndarray

    Examples
    --------
    >>> float(psd_rms_v(np.full(4, 0.25), 1.0))
    1.0
    """
    return np.sqrt(np.sum(psd_v2_per_hz, axis=-1) * delta_f_hz)


def response_psd(h_sym_v, symbol_power, f_baud_hz):
    """Density of a symbol-spaced response driven by independent symbols of variance symbol_power.

    S(f) = symbol_power * |FFT(h)|^2 / f_baud. Crosstalk, Tx noise, jitter and residual ISI all take
    this form (93A-28, 178A-20, -21, -24, -42).

    Parameters
    ----------
    h_sym_v : array_like
        Symbol-spaced response, last axis UI.
    symbol_power : float or array_like
        Variance of the driving symbols (broadcasts over leading axes).
    f_baud_hz : float

    Returns
    -------
    numpy.ndarray
        Two-sided density on the UI-rate FFT grid.

    Examples
    --------
    >>> response_psd([1.0, 0.0], 1.0, 2.0).tolist()
    [0.5, 0.5]
    """
    power = np.asarray(symbol_power)
    return (power[..., None] if power.ndim else power) * power_spectrum(h_sym_v) / f_baud_hz


def tx_noise_psd(pulse_v, phase, samples_per_ui, num_ui, snr_tx_db, f_baud_hz, *, symbol_power=1.0):
    """Transmitter noise through the channel at SNR_TX, sampled at the cursor phase (178A-21, 178A-22).

    Parameters
    ----------
    pulse_v : array_like
        Pulse response from the Tx output to the slicer, without Tx FFE.
    phase : int
        0-based sample within the UI.
    samples_per_ui, num_ui : int
    snr_tx_db : float
    f_baud_hz : float
    symbol_power : float, default 1
        sigma_X^2 if the noise scales with the signal power (sheet parameter ``S_tn_w_AM``).

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> tx_noise_psd([1.0, 1.0], 0, 2, 2, 10.0, 1.0).tolist()
    [0.1, 0.1]
    """
    h_sym_v = symbol_spaced(pulse_v, phase, samples_per_ui, num_ui)
    return response_psd(h_sym_v, symbol_power * 10 ** (-snr_tx_db / 10), f_baud_hz)


class XtalkPsd(NamedTuple):
    psd_v2_per_hz: np.ndarray
    h_sym_v: np.ndarray
    window_v: np.ndarray  # the pulse cut or padded to num_ui UI
    phase: int


def xtalk_psd(pulse_v, samples_per_ui, num_ui, symbol_power, f_baud_hz):
    """One crosstalk aggressor sampled at its own highest-energy phase, the first on a tie (178A-20).

    Parameters
    ----------
    pulse_v : array_like
        Aggressor pulse response at the victim slicer.
    samples_per_ui, num_ui : int
    symbol_power : float
    f_baud_hz : float

    Returns
    -------
    XtalkPsd

    Examples
    --------
    >>> r = xtalk_psd([0.0, 1.0, 0.0, 0.5], 2, 2, 1.0, 1.0)
    >>> r.phase, r.h_sym_v.tolist()
    (1, [1.0, 0.5])
    """
    M = int(samples_per_ui)
    window_v = fit_length(pulse_v, int(num_ui) * M)
    by_ui = window_v.reshape(int(num_ui), M)
    phase = int(np.argmax(np.linalg.norm(by_ui, axis=0)))
    h_sym_v = by_ui[:, phase]
    return XtalkPsd(response_psd(h_sym_v, symbol_power, f_baud_hz), h_sym_v.copy(), window_v, phase)


def quantization_noise_pdf(lsb_v, taps, bin_v, *, skip_tap=None, grid=None, overwrite_end_bins=False):
    """PDF of ADC quantization noise after an FFE.

    The ADC adds independent noise uniform on +-lsb_v/2 to every sample; the FFE output carries
    ``sum_i c_i q_i``, the convolution of the uniform PDFs of half width ``|c_i| lsb_v / 2`` over all
    taps, the cursor included.

    Reading of the text (P802.3dj D3.3 178A.1.9.3, Equation (178A-46), a draft): each tap's term is printed as
    1/w_lim(n) p_Delta(y / w_lim(n)), a negative density for a negative tap; it is read as 1/|w_lim(n)| p_Delta(y / w_lim(n)),
    the scaling the NOTE of 178A.1.10.2 states for a scaled random variable.

    Parameters
    ----------
    lsb_v : float
        ADC step in V (:func:`~linkelf.core.noise.devices.quantization_noise` gives it from the clip level and the bit count).
    taps : array_like
        FFE taps; zero taps add nothing. ``[1.0]`` gives the noise at the ADC output.
    bin_v : float
        Bin width in V.
    skip_tap : int, optional
        Verification switch (``noise-qn-cursor-skip``). Leaves out this tap, counted among the
        nonzero taps (0-based); ``skip_tap = n_pre`` (sheet parameter ``ffe_pre_tap_len``) leaves out the cursor
        tap. Default: every tap passes the ADC noise, the cursor included (ADC noise is outside Annex 93A, see
        Annex 178A).
    grid : BinnedPdf, optional
        Verification switch (``noise-qn-stretched-uniform``). Bins a uniform PDF of width ``lsb_v``
        on this PDF's whole grid, stretches it by ``|c_i|`` (:func:`linkelf.core.operators.distributions.pdf_stretch`) for each tap
        and convolves; ``bin_v`` is then the grid's. Default: each term binned exactly on its own support.
    overwrite_end_bins : bool, default False
        Verification switch (``noise-pdf-stretch-ends``), passed to
        :func:`linkelf.core.operators.distributions.pdf_stretch` with ``grid``. True overwrites each end bin with its neighbour.

    Returns
    -------
    BinnedPdf
        On the grid, centred on 0 V.

    Notes
    -----
    Every tap is kept, because the Rx FFE passes the ADC noise of the cursor sample too. Each term is binned
    exactly (:func:`linkelf.core.operators.distributions.pdf_uniform`), so the RMS follows ``lsb_v sqrt(sum c_i^2 / 12)`` to within
    the binning. A uniform PDF binned on a shared grid and stretched by ``|c_i|`` with linear interpolation
    would widen each term by up to a bin and leave the zero bins of the whole grid in the result.

    See Also
    --------
    linkelf.core.noise.devices.quantization_noise : the same noise as a UI-rate spectrum.
    linkelf.core.analysis.clipping.adc_clip_from_pdf

    Examples
    --------
    >>> q = quantization_noise_pdf(2.0, [1.0], 1.0)
    >>> q.min_bin, q.y.tolist()
    (-1, [0.25, 0.5, 0.25])
    >>> q = quantization_noise_pdf(2.0, [-0.5, 1.0], 0.05)  # RMS 2 sqrt(1.25 / 12) = 0.6455
    >>> q.min_bin, round(float(pdf_rms_v(q.x_v, q.y)), 4)
    (-30, 0.6461)
    """
    taps = _vector(taps)
    if skip_tap is not None:
        taps = np.delete(taps[taps != 0], int(skip_tap))
    if grid is not None:
        x = grid.x_v
        right, left = int(np.argmin(np.abs(x - lsb_v / 2))), int(np.argmin(np.abs(x + lsb_v / 2)))
        u = np.zeros(x.size)
        u[left: right + 1] = 1 / (right - left + 1)
        q = np.zeros(x.size)
        q[int(np.argmin(np.abs(x)))] = 1
        q_in, q = BinnedPdf(grid.min_bin, u, grid.bin_v), BinnedPdf(grid.min_bin, q, grid.bin_v)
        terms = [pdf_stretch(q_in, abs(c), overwrite_end_bins=overwrite_end_bins) for c in taps[taps != 0]]
        if all(np.isfinite(t.y).all() for t in terms):
            return _convolve_on_support(q, terms)
        for t in terms:  # a degenerate (non-finite) term: the plain full-grid convolutions
            q = pdf_convolve(q, t)
        return q
    out = BinnedPdf(0, np.ones(1), bin_v)
    for c in taps:
        if c != 0:
            out = pdf_convolve(out, pdf_uniform(abs(c) * lsb_v / 2, bin_v))
    return out


# ------------------------------------------------------------------ frequency-domain crosstalk

def data_power_weight(f_hz, ui_s):
    """sinc^2(f UI): the power weight of a one-UI data pulse.

    Examples
    --------
    >>> data_power_weight([0.0, 0.5e9], 1e-9).round(6).tolist()
    [1.0, 0.405285]
    """
    return np.sinc(np.asarray(f_hz) * ui_s) ** 2


def xtalk_power_weight(f_hz, ui_s, H_tx=1.0, H_rx=1.0, *, unsquared_equalizers=False):
    """Power weight of crosstalk noise: sinc^2(f UI) |H_tx(f)|^2 |H_rx(f)|^2.

    Parameters
    ----------
    f_hz : array_like
    ui_s : float
    H_tx : array_like, default 1
        Aggressor transmit equalizer response (FEXT: the victim's Tx FFE); 1 for NEXT.
    H_rx : array_like, default 1
        Victim receive equalizer response.
    unsquared_equalizers : bool, default False
        Verification switch (``noise-xtalk-weight``). True weights with |sinc^2 H_tx H_rx|, the
        equalizer responses not squared. Default: squared, as 93A-33 carries Hffe linearly into each crosstalk
        pulse whose samples are squared.

    Returns
    -------
    numpy.ndarray

    Notes
    -----
    The equalizer responses are squared, as for any power transfer.

    Examples
    --------
    >>> xtalk_power_weight([0.0], 1e-9, H_tx=np.array([0.5])).tolist()
    [0.25]
    """
    if unsquared_equalizers:
        return np.abs(data_power_weight(f_hz, ui_s) * H_tx * H_rx)
    return data_power_weight(f_hz, ui_s) * np.abs(H_tx) ** 2 * np.abs(H_rx) ** 2


def xtalk_worst_phase_rms_v(pulses_v, samples_per_ui, symbol_power):
    """Crosstalk RMS of IEEE 802.3 Eqs. (93A-33), (93A-34): each aggressor at its own worst phase.

    sigma_XT^2 = sum over aggressors k of max over the sampling phase m of sigma_X^2 sum_n h_k(m + n M)^2,
    the variance of Eq. (93A-33) at the phase where it is largest, added over the aggressors (93A-34).

    Parameters
    ----------
    pulses_v : sequence of array_like
        Each aggressor's pulse response at the slicer (equalized, amplitude included), M samples per UI.
    samples_per_ui : int
    symbol_power : float
        sigma_X^2, the symbol variance (levels normalized to a unit peak).

    Returns
    -------
    float

    Notes
    -----
    The figure of merit of 93A.1.6 (step g, step h with 802.3ck) uses this time-domain variance. A
    frequency-domain ICN integral (:func:`integrated_xtalk_v`) is a phase-averaged estimate of it; the
    statistical engine selects one by the profile's annex (``"worst_phase"`` for Annex 93A,
    ``"spectral"`` for 178A).

    Examples
    --------
    >>> p = np.zeros(8); p[1], p[4] = 0.02, -0.01
    >>> round(xtalk_worst_phase_rms_v([p, p], 2, 1.0), 6)       # sqrt(2 * (0.02^2)) at phase 1
    0.028284
    """
    M = int(samples_per_ui)
    total = 0.0
    for p in pulses_v:
        p = np.asarray(p, dtype=float).ravel()
        total += float(symbol_power) * max(float(np.sum(p[m::M] ** 2)) for m in range(M))
    return float(np.sqrt(total))


def integrated_xtalk_v(h_aggressors, amplitudes_v, weight, delta_f_hz, f_norm_hz, n_bins):
    """RMS integrated crosstalk noise (ICN) of a group of aggressors.

    sigma^2 = 2 delta_f / f_norm * sum_(f < f_n_bins) weight(f) * sum_k A_k^2 |H_k(f)|^2.

    Parameters
    ----------
    h_aggressors : array_like
        Aggressor transfer functions, shape (n_aggressors, n_freq).
    amplitudes_v : array_like
        Each aggressor's amplitude A_k in V.
    weight : array_like
        Power weight (:func:`xtalk_power_weight`).
    delta_f_hz : float
        Frequency step.
    f_norm_hz : float
        Normalization frequency: the symbol rate f_b. The phase average of the symbol-spaced variance of IEEE Std 802.3-2022
        Equations (93A-33) and (93A-34) is, by Parseval, sigma_X^2 (2 / f_b) times the integral over positive frequencies of
        |A_k T_b sinc(f T_b) H_k(f)|^2, which ``weight`` times |H_k|^2 holds with A_k given here.
    n_bins : int
        Number of frequency bins summed.

    Returns
    -------
    float

    Notes
    -----
    Each aggressor is weighted by its own amplitude (Equation (93A-33) carries each path's A_t).

    Examples
    --------
    >>> float(integrated_xtalk_v(np.ones((2, 4)), [1.0, 1.0], np.ones(4), 0.5, 1.0, 4))
    2.8284271247461903
    """
    h2 = np.abs(np.atleast_2d(h_aggressors)) ** 2
    power_sum = (np.square(_vector(amplitudes_v))[:, None] * h2).sum(axis=0)
    in_band = power_sum[:n_bins] * np.asarray(weight)[:n_bins]
    return np.sqrt(2 * delta_f_hz / f_norm_hz * in_band.sum())
