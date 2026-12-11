"""Channel figures of merit: ICN, ILD, RILN, CICP, channel bandwidth, TD-ILN.

The frequency-domain metrics IEEE 802.3 Annexes 93A and 92 define on the assembled channel
(:mod:`linkelf.core.signal.analog.channel`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators import distributions as _pdf
from linkelf.core.analysis.loss_fits import fit_loss_coeffs, loss_basis
from linkelf.core.signal.analog.sparams import lin_interp, unwrapped_phase_rad
from linkelf.core.signal.analog.channel import _db

__all__ = ["pulse_signal_power", "icn_power_weight", "power_sum", "weighted_signal_power", "icn_rms_v", "weighted_rms",
           "mean_weighted_rms", "power_ratio_db", "loss_db_at", "cicp_db", "CicpFit", "cicp_fit_sweep",
           "BandwidthEstimate", "moving_mean", "bandwidth_from_residual", "ChannelBandwidth",
           "apparent_channel_bandwidth", "fit_complex_loss", "TdIln", "td_iln_fom"]


def pulse_signal_power(pulse_v, samples_per_ui):
    """Signal power of a pulse response: the sum of squares of its samples at the peak's phase, over
    the whole UIs of the record.

    Parameters
    ----------
    pulse_v : array_like
        Pulse response in V.
    samples_per_ui : int
        M.

    Returns
    -------
    float
        Power in V^2.

    Examples
    --------
    >>> float(pulse_signal_power([0.0, 1.0, 0.0, 0.5, 0.0], 2))
    1.25
    """
    p = np.asarray(pulse_v, dtype=float).ravel()
    m = int(samples_per_ui)
    return float(np.sum(p[int(np.argmax(p)) % m:(p.size // m) * m:m] ** 2))


# ------------------------------------------------------------------ frequency-domain metrics

def icn_power_weight(f_hz, f_baud_hz, f_t_hz, f_r_hz):
    """Power weighting of IEEE 802.3 eq. 93A-57 (times f_b): data sinc^2, Tx edge and Rx filter.

    W(f) = sinc^2(f / f_b) / (1 + (f / f_t)^4) / (1 + (f / f_r)^8).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    f_baud_hz : float
        Symbol rate f_b.
    f_t_hz : float
        Transmitter edge corner f_t (802.3: 0.2365 / T_t).
    f_r_hz : float
        Receiver reference-filter corner f_r.

    Returns
    -------
    numpy.ndarray
        Dimensionless weight, 1 at DC.

    Examples
    --------
    >>> icn_power_weight([0.0, 1.0], 1.0, 1.0, 1.0).round(12).tolist()
    [1.0, 0.0]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    return np.sinc(f_hz / f_baud_hz) ** 2 / (1 + (f_hz / f_t_hz) ** 4) / (1 + (f_hz / f_r_hz) ** 8)


def power_sum(responses, amplitudes=1.0):
    """Power sum sqrt(sum_k |A_k H_k|^2) over the leading axis (crosstalk aggressors).

    Parameters
    ----------
    responses : array_like
        One response per row (aggressor), complex or magnitude.
    amplitudes : float or array_like, default 1
        Amplitude A_k of each row.

    Returns
    -------
    numpy.ndarray
        The power-summed magnitude.

    Examples
    --------
    >>> power_sum([[3.0], [4.0]]).tolist()
    [5.0]
    """
    r = np.abs(np.asarray(responses))
    a = np.asarray(amplitudes, dtype=float).reshape((-1,) + (1,) * (r.ndim - 1)) if np.ndim(amplitudes) else amplitudes
    return np.sqrt(np.sum((a * r) ** 2, axis=0))


def weighted_signal_power(h, weight, delta_f_hz, f_baud_hz):
    """Weighted power 2 delta_f / f_b sum W |H|^2 of a response (802.3 eqs. 93A-56 and 92-46 form).

    Parameters
    ----------
    h : array_like
        Response on a uniform grid of step ``delta_f_hz`` (the band to integrate).
    weight : array_like
        :func:`icn_power_weight` on the same grid.
    delta_f_hz, f_baud_hz : float

    Returns
    -------
    float
        Power for a unit-amplitude transmitter, in V^2.

    Examples
    --------
    >>> float(weighted_signal_power(np.ones(4), np.ones(4), 0.25, 1.0))
    2.0
    """
    return 2 * delta_f_hz / f_baud_hz * np.sum(np.asarray(weight) * np.abs(np.asarray(h)) ** 2)


def icn_rms_v(xt, weight, delta_f_hz, f_baud_hz):
    """Integrated crosstalk noise, IEEE 802.3 eqs. 92-46 and 92-47 (with the 93A-57 weight).

    Parameters
    ----------
    xt : array_like
        Power-summed crosstalk response (:func:`power_sum`) over the band.
    weight, delta_f_hz, f_baud_hz
        As :func:`weighted_signal_power`.

    Returns
    -------
    float
        RMS crosstalk voltage for a unit-amplitude aggressor.

    Examples
    --------
    >>> float(icn_rms_v(np.ones(4), np.ones(4), 0.125, 1.0))
    1.0
    """
    return np.sqrt(weighted_signal_power(xt, weight, delta_f_hz, f_baud_hz))


def weighted_rms(x, weight, delta_f_hz, f_norm_hz):
    """sqrt(delta_f / f_norm * sum W x^2): FOM_RILN, and a sum form of FOM_ILD.

    FOM_RILN (f_norm = f2 - f1) is a weighted RMS over the band. For FOM_ILD, Eq. (93A-56) takes the
    1/N average over the N fitted frequencies (:func:`mean_weighted_rms`); this form with f_norm = f_b
    agrees with it only when N delta_f = f_b.

    A verification switch (``chan-fom-ild-sum``): the
    statistical engine then uses this form for FOM_ILD.

    ``x`` and ``weight`` are on the same frequencies. The reflectionless-loss noise has no DC point, so for
    FOM_RILN the caller aligns the two (:func:`~linkelf.engines.statistical.channels.riln_band_values`).

    Parameters
    ----------
    x : array_like
        Deviation in dB (insertion-loss deviation, reflectionless insertion-loss noise).
    weight : array_like
        :func:`icn_power_weight` on the same grid.
    delta_f_hz : float
        Grid step.
    f_norm_hz : float
        Normalizing bandwidth.

    Returns
    -------
    float

    Examples
    --------
    >>> float(weighted_rms(np.full(4, 2.0), np.ones(4), 0.25, 1.0))
    2.0
    """
    return np.sqrt(delta_f_hz / f_norm_hz * np.sum(np.asarray(weight) * np.asarray(x) ** 2))


def mean_weighted_rms(x, weight):
    """sqrt(mean(W x^2)): FOM_ILD of IEEE 802.3 Eq. (93A-56), the 1/N average over the fitted frequencies.

    Eq. (93A-56) averages the weight W(f_n) of Eq. (93A-57) times ILD(f_n)^2 over the N frequencies of
    the insertion-loss fit (f_1 to f_2) and takes the square root.

    Parameters
    ----------
    x : array_like
        Insertion-loss deviation ILD(f_n) in dB on the fitted frequencies.
    weight : array_like
        :func:`icn_power_weight` on the same frequencies.

    Returns
    -------
    float

    Notes
    -----
    The sum form sqrt(delta_f / f_b sum W ILD^2) (:func:`weighted_rms`) equals this average only when
    N delta_f = f_b.

    Examples
    --------
    >>> float(mean_weighted_rms([1.0, 1.0], [3.0, 5.0]))  # sqrt((3 + 5) / 2)
    2.0
    """
    x = np.asarray(x, dtype=float)
    return float(np.sqrt(np.mean(np.asarray(weight) * x ** 2)))


def power_ratio_db(p_signal, h, weight, delta_f_hz, f_baud_hz, scale_v=1.0):
    """10 log10(P_signal / (weighted power of ``h`` * scale^2)): SCMR and crosstalk SNR figures.

    Parameters
    ----------
    p_signal : float
        Weighted signal power (:func:`weighted_signal_power`).
    h : array_like
        Disturbing response over the band (mode conversion, power-summed crosstalk).
    weight, delta_f_hz, f_baud_hz
        As :func:`weighted_signal_power`.
    scale_v : float, default 1
        Amplitude of the disturbance (e.g. sigma_X, times a Q factor for a peak value).

    Returns
    -------
    float

    Examples
    --------
    >>> round(float(power_ratio_db(2.0, np.full(4, 0.1), np.ones(4), 0.25, 1.0)), 6)
    20.0
    """
    with np.errstate(divide="ignore"):
        return 10 * np.log10(p_signal / (weighted_signal_power(h, weight, delta_f_hz, f_baud_hz) * scale_v**2))


def loss_db_at(f_hz, h, f_query_hz):
    """Insertion loss -20 log10 |H| at ``f_query_hz``, linear in dB between the grid points.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies.
    h : array_like
        Response on ``f_hz``.
    f_query_hz : float or array_like
        Where to read the loss (extrapolated along the end segments outside ``f_hz``).

    Returns
    -------
    numpy.ndarray
        Loss in dB.

    Examples
    --------
    >>> round(float(loss_db_at([0.0, 2.0], [1.0, 0.1], 1.0)), 6)
    10.0
    """
    return lin_interp(f_hz, -_db(np.asarray(h)), f_query_hz)


# ------------------------------------------------------------------ apparent channel bandwidth

def cicp_db(h):
    """Cumulative inverse-channel penalty in dB: the running integral of 1/|H|^2, normalized to its end.

    Parameters
    ----------
    h : array_like
        Channel response on a uniform grid.

    Returns
    -------
    numpy.ndarray
        CICP in dB, 0 at the last frequency.

    Notes
    -----
    On a uniform grid the integral's step cancels in the normalization, so the running sum stands for the
    integral.

    Examples
    --------
    >>> cicp_db(np.array([1.0, 1.0])).round(6).tolist()
    [-6.0206, 0.0]
    """
    c = np.cumsum(1 / np.abs(np.asarray(h)) ** 2)
    return _db(c / c[-1])


class CicpFit(NamedTuple):
    residual_db: np.ndarray  #: CICP minus the fit, on the whole grid
    fit_db: np.ndarray  #: the fitted curve, on the whole grid
    coeffs: np.ndarray  #: coefficients of :func:`~linkelf.core.analysis.loss_fits.loss_basis`
    fit_mask: np.ndarray  #: points used in the fit
    f_upper_ghz: float  #: upper end of the chosen fit range


def cicp_fit_sweep(cicp, f_ghz, f_fit_min_ghz, f_upper_ghz, f_test_min_ghz, f_test_max_ghz):
    """Fit the CICP with the insertion-loss basis over several ranges; keep the flattest residual.

    For each upper limit in ``f_upper_ghz`` the CICP is fitted over [f_fit_min, f_upper] with
    :func:`~linkelf.core.analysis.loss_fits.fit_loss_coeffs`; the residual's least-squares slope over the test
    range (from the first frequency at or above ``f_test_min_ghz`` to the first at or above
    ``f_test_max_ghz``) scores the fit, and the smallest |slope| wins (the first on a tie).

    Parameters
    ----------
    cicp : array_like
        CICP in dB (:func:`cicp_db`).
    f_ghz : array_like
        Frequencies in GHz.
    f_fit_min_ghz : float
        Lower end of every fit range.
    f_upper_ghz : array_like
        Candidate upper ends.
    f_test_min_ghz, f_test_max_ghz : float
        Test range.

    Returns
    -------
    CicpFit

    Notes
    -----
    Each fit is an orthogonal least-squares solve (:func:`~linkelf.core.analysis.loss_fits.fit_loss_coeffs`).

    See Also
    --------
    cicp_db, bandwidth_from_residual

    Examples
    --------
    >>> f = np.linspace(1.0, 50.0, 50)
    >>> r = cicp_fit_sweep(-0.5 * f, f, 5.0, [20.0, 40.0], 10.0, 30.0)
    >>> [round(float(c), 9) + 0.0 for c in r.coeffs], round(float(np.max(np.abs(r.residual_db))), 9)
    ([0.0, 0.0, -0.5, 0.0], 0.0)
    """
    y, f = (np.asarray(v, dtype=float).ravel() for v in (cicp, f_ghz))
    usable = np.isfinite(y) & np.isfinite(f) & (f >= 0)
    lo, hi = int(np.argmax(f >= f_test_min_ghz)), int(np.argmax(f >= f_test_max_ghz))
    best, best_score = None, np.inf
    for f_upper in np.atleast_1d(np.asarray(f_upper_ghz, dtype=float)):
        mask = usable & (f >= f_fit_min_ghz) & (f <= f_upper)
        coeffs = fit_loss_coeffs(y[mask], f[mask])
        fit = loss_basis(f) @ coeffs
        score = abs(np.polyfit(f[lo:hi + 1], (y - fit)[lo:hi + 1], 1)[0])
        if best is None or score < best_score:
            best, best_score = CicpFit(y - fit, fit, coeffs, mask, float(f_upper)), score
    return best


def moving_mean(x, n_window):
    """Centred moving mean over ``n_window`` points, ignoring NaN, shrinking at the ends.

    An even window has one more point before the centre than after it.

    Parameters
    ----------
    x : array_like
        Values.
    n_window : int
        Window length in points.

    Returns
    -------
    numpy.ndarray
        Same length as ``x``; NaN where the window holds no number.

    Examples
    --------
    >>> moving_mean(np.array([1.0, 2.0, np.nan, 4.0]), 3).tolist()
    [1.5, 1.5, 3.0, 4.0]
    """
    x = np.asarray(x, dtype=float)
    n_window = int(n_window)
    before, after = n_window // 2, (n_window - 1) // 2
    ok = ~np.isnan(x)
    total = np.r_[0.0, np.cumsum(np.where(ok, x, 0.0))]
    count = np.r_[0, np.cumsum(ok)]
    k = np.arange(x.size)
    lo, hi = np.maximum(k - before, 0), np.minimum(k + after + 1, x.size)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (total[hi] - total[lo]) / (count[hi] - count[lo])


class BandwidthEstimate(NamedTuple):
    bandwidth_ghz: float  #: first frequency where the smoothed residual rises at T_dev or faster
    index: int  #: its index (the last one when there is none)
    slope_db_per_ghz: np.ndarray  #: slope of the smoothed residual, 0 outside the mask


def bandwidth_from_residual(f_ghz, residual_db, mask, t_dev_db_per_ghz, smooth_window_ghz):
    """Channel bandwidth: where the smoothed CICP-fit residual first rises at ``t_dev`` or faster.

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.
    residual_db : array_like
        Residual of the CICP fit (:class:`CicpFit`).
    mask : array_like of bool
        Frequencies where a rise counts.
    t_dev_db_per_ghz : float
        Slope threshold.
    smooth_window_ghz : float
        Width of the moving mean (at least 3 points).

    Returns
    -------
    BandwidthEstimate

    Examples
    --------
    >>> f = np.arange(10.0)
    >>> bandwidth_from_residual(f, np.r_[np.zeros(6), 2.0 * np.arange(1, 5)], f > 0, 1.0, 1.0).bandwidth_ghz
    5.0
    """
    f, y = (np.asarray(v, dtype=float).ravel() for v in (f_ghz, residual_db))
    valid = np.isfinite(f) & np.isfinite(y)
    mask = np.asarray(mask, dtype=bool).ravel() & valid
    df = np.median(np.diff(f[valid]))
    smooth = moving_mean(y, max(3, int(np.floor(smooth_window_ghz / df + 0.5))))
    slope = np.empty_like(smooth)
    slope[0], slope[-1] = (smooth[1] - smooth[0]) / (f[1] - f[0]), (smooth[-1] - smooth[-2]) / (f[-1] - f[-2])
    slope[1:-1] = (smooth[2:] - smooth[:-2]) / (f[2:] - f[:-2])
    slope = slope * mask
    rising = np.flatnonzero(slope >= t_dev_db_per_ghz)
    index = int(rising[0]) if rising.size else f.size - 1
    return BandwidthEstimate(float(f[index]), index, slope)


class ChannelBandwidth(NamedTuple):
    bandwidth_ghz: float
    cicp_db: np.ndarray
    fit: CicpFit
    slope_db_per_ghz: np.ndarray


def apparent_channel_bandwidth(h, f_ghz, *, t_dev_db_per_ghz=1.0, f_fit_min_ghz=10.0, f_upper_ghz=None,
                               f_test_min_ghz=20.0, f_test_max_ghz=60.0, smooth_window_ghz=2.0):
    """Apparent channel bandwidth (ACBW) from the cumulative inverse-channel penalty.

    Parameters
    ----------
    h : array_like
        Channel response.
    f_ghz : array_like
        Frequencies in GHz.
    t_dev_db_per_ghz : float, default 1
        Slope threshold of :func:`bandwidth_from_residual`.
    f_fit_min_ghz : float, default 10
        Lower end of the fit; rises count only above it.
    f_upper_ghz : array_like, optional
        Candidate upper fit ends; default 20, 25, ..., 130 GHz.
    f_test_min_ghz, f_test_max_ghz : float, default 20 and 60
        Test range of :func:`cicp_fit_sweep`.
    smooth_window_ghz : float, default 2
        Smoothing of the residual.

    Returns
    -------
    ChannelBandwidth

    See Also
    --------
    cicp_db, cicp_fit_sweep, bandwidth_from_residual

    Examples
    --------
    A smooth loss without a roll-off reports the last frequency:

    >>> f = np.linspace(0.01, 67.0, 6700)
    >>> h = 10 ** (-(0.2 * np.sqrt(f) + 0.3 * f) / 20)
    >>> apparent_channel_bandwidth(h, f).bandwidth_ghz
    67.0
    """
    f = np.asarray(f_ghz, dtype=float).ravel()
    upper = np.arange(20.0, 130.0 + 1e-9, 5.0) if f_upper_ghz is None else f_upper_ghz
    c = cicp_db(h)
    fit = cicp_fit_sweep(c, f, f_fit_min_ghz, upper, f_test_min_ghz, f_test_max_ghz)
    bw = bandwidth_from_residual(f, fit.residual_db, f >= f_fit_min_ghz, t_dev_db_per_ghz, smooth_window_ghz)
    return ChannelBandwidth(bw.bandwidth_ghz, c, fit, bw.slope_db_per_ghz)


# ------------------------------------------------------------------ time-domain insertion-loss noise

def fit_complex_loss(h, f_axis):
    """Complex fit of ln H: ln H(f) ~ a0 + a1 sqrt(f) + a2 f + a3 f^2, weighted by |H|.

    Least squares of H ln H against H times :func:`~linkelf.core.analysis.loss_fits.loss_basis`, i.e. the log fit
    weighted by |H|^2 in power, with ln H = ln|H| + j (unwrapped phase).

    Parameters
    ----------
    h : array_like
        Complex response.
    f_axis : array_like
        Frequencies in the unit the coefficients are for; the statistical engine passes Hz.

    Returns
    -------
    numpy.ndarray
        Complex coefficients; the fitted response is exp(loss_basis(f) @ coeffs).

    Notes
    -----
    Solved on a basis scaled to the largest frequency. The problem is ill-conditioned (a large delay
    phase).

    Examples
    --------
    >>> f = np.linspace(1.0, 10.0, 20)
    >>> h = np.exp(loss_basis(f) @ np.array([-0.1, -0.2, -0.01 - 0.5j, 0.0]))
    >>> a = fit_complex_loss(h, f)
    >>> [round(float(v), 9) + 0.0 for v in np.r_[a.real, a.imag]]
    [-0.1, -0.2, -0.01, 0.0, 0.0, 0.0, -0.5, 0.0]
    """
    h = np.asarray(h).ravel()
    f = np.asarray(f_axis, dtype=float).ravel()
    log_h = np.log(np.abs(h)) + 1j * unwrapped_phase_rad(h)
    f_top = float(np.max(f))
    scaled = np.linalg.lstsq(loss_basis(f / f_top) * h[:, None], h * log_h, rcond=None)[0]
    return scaled * f_top ** np.array([0.0, -0.5, -1.0, -2.0])


class TdIln(NamedTuple):
    iln_v: np.ndarray  #: fitted minus measured pulse, from the measured pulse's peak
    start: int  #: index of that peak
    fom_v: float  #: largest RMS-sum (norm) of the symbol-spaced ILN over the sampling phases
    fom_pdf_v: float  #: peak ILN at the target probability, at the phase with the largest PDF RMS
    pdf: _pdf.BinnedPdf  #: the ILN distribution at that phase
    snr_db: float  #: fitted pulse peak over ``fom_v``
    snr_pdf_db: float  #: fitted pulse peak over ``fom_pdf_v``


def td_iln_fom(measured_pulse_v, fitted_pulse_v, samples_per_ui, n_levels, bin_v, probability, *,
               drop_small_cursors=False, sequential_sum=False):
    """Time-domain insertion-loss noise: the fitted-channel pulse minus the measured one, as an ISI.

    Parameters
    ----------
    measured_pulse_v, fitted_pulse_v : array_like
        Pulse responses of the measured channel and of its fit (:func:`fit_complex_loss`), same grid.
    samples_per_ui : int
        M.
    n_levels : int
        PAM levels.
    bin_v : float
        PDF bin width.
    probability : float
        Target probability of the peak (e.g. the detector error ratio).
    drop_small_cursors, sequential_sum : bool, default False
        Verification switches (``noise-small-cursor-drop``, ``noise-rms-pairwise``), passed to
        :func:`~linkelf.core.operators.distributions.pdf_peak_distortion` and :func:`~linkelf.core.operators.distributions.pdf_rms_v`. True removes
        cursors of at most one bin instead of rounding them to the grid, and sums the RMS left to right.

    Returns
    -------
    TdIln

    Notes
    -----
    By default the PDF keeps every ILN cursor (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`).

    Examples
    --------
    >>> r = td_iln_fom([0.0, 1.0, 0.5, 0.0], [0.0, 1.0, 0.4, 0.1], 1, 2, 0.01, 1e-3)
    >>> round(r.fom_v, 6), round(r.fom_pdf_v, 6)
    (0.141421, 0.2)
    """
    ref, fit = (np.asarray(v, dtype=float).ravel() for v in (measured_pulse_v, fitted_pulse_v))
    m = int(samples_per_ui)
    start = int(np.argmax(ref))
    iln = fit[start:min(ref.size, fit.size)] - ref[start:min(ref.size, fit.size)]
    fom = max(float(np.linalg.norm(iln[k::m])) for k in range(m))
    best_rms, best_pdf = -np.inf, None
    for k in range(m):
        p = _pdf.pdf_peak_distortion(iln[k::m], n_levels, bin_v, drop_small_cursors=drop_small_cursors)
        rms = float(_pdf.pdf_rms_v(p.x_v, p.y, sequential_sum=sequential_sum))
        if rms > best_rms:
            best_rms, best_pdf = rms, p
    peak = _pdf.peak_at_probability_v(best_pdf.x_v, best_pdf.y, probability)
    fom_pdf = float(peak[0]) if peak.size else np.nan
    with np.errstate(divide="ignore"):
        return TdIln(iln, start, fom, fom_pdf, best_pdf, float(_db(fit[start] / fom)), float(_db(fit[start] / fom_pdf)))
