"""Receiver interference tolerance: the noise of the test, its constraints and its calibration numbers (IEEE Std 802.3-2022
Annex 93C and 93A.2; IEEE Std 802.3ck-2022 162.9.5.3 and 163.9.3.5; P802.3dj D3.3 178.9.3.4 and 179.9.5.3, an unapproved draft).

A receiver's interference tolerance is tested with a channel whose COM is brought to a target by broadband noise: the receiver
under test has to meet its error ratio on that channel. The clauses differ in where the noise joins and how it is shaped; this
module holds the arithmetic they share, and :mod:`linkelf.system.rx_interference` runs a test.

**The noise's spectral constraints.** The noise spectral density NSD(f), one-sided in V^2/Hz, is normalized by its average over
a band and bounded there:

- Annex 93C (Equations (93C-1) and (93C-2), :func:`nsd_template`): NSD_average is the mean of NSD(f) from f_NSD1 to f_b / 2, and
  for f_NSD1 <= f <= f_b / 2 the normalized density 10 log10(NSD(f) / NSD_average) is less than 3 dB and greater than
  -3 (1 - 1.2 f / f_b) dB; f_NSD1 is the invoking clause's (1 GHz in 163.9.3.5 d) and 178.9.3.4.1);
- 162.9.5.3.4 (Equations (162-15) to (162-17)) and 179.9.5.3.4 (Equations (179-19) to (179-21)) (:func:`nsd_mask`): NSD_avg is the
  mean from f_1 to f_b / 2; the normalized density is at least -3 + 3.6 f / f_b from f_1 to f_b / 2, and at most
  -12 + 15 f / f_2 below f_2 and 3 dB from f_2 to f_b / 2 (f_1 = 8 GHz, f_2 = 5 GHz). The lower bound is 93C-1's written another
  way; the inequalities are not strict here, and strict in 93C-1.

:func:`nsd_average` is Equations (93C-2), (162-15) and (179-19); :func:`check_nsd` holds a density against a template.

**The noise's level.** A flat source of RMS sigma has the one-sided density 2 sigma^2 / f_b up to f_b / 2 (93A.2;
P802.3dj D3.3 178.9.3.4.2): :func:`~linkelf.core.noise.devices.injected_noise_flat`. Through a path H(f) its RMS is
sigma (2 / f_b integral from 0 to f_b / 2 of |H(f)|^2 df)^(1/2) (Equation (93A-48), with H the path of Equation (93A-47); and
Equation (162-12), with the high-pass of Equation (162-13) in H): :func:`filtered_noise_rms`, and its inverse
:func:`sigma_bn_from_sigma_ne`. The first-order high-pass at f_hp keeps the fraction beta = 1 - (2 f_hp / f_b) atan(f_b / (2 f_hp))
of a flat source's power (Equation (162-14), 0.6954 at 53.125 GBd and 6 GHz; beta of Equation (179-18)):
:func:`highpass_power_fraction`, :func:`highpass_noise_rms`.

The channel noise voltage of a measured density (93C.2 step 8, Equation (93C-3)) is :func:`channel_noise_rms`: sigma_bnm is the
square root of the integral of NSD(f) from 0 to f_b / 2, the density measured at the noise source's output (Figure 93C-6) through
the test system's frequency response the invoking clause gives (Annex 93C, below Equation (93C-3)). Nothing above f_b / 2 counts.

**Clause 162's calibration** (162.9.5.3.3 f) to h)): the transmitter noise sigma_TX that brings COM to the target at fixed
equalizer settings, then sigma_ne by Equation (162-11) (:func:`sigma_ne_from_sigma_tx`), sigma_bn by Equation (162-12) and sigma_hp
by Equation (162-14).

**The transmitter's jitter in COM** (162.9.5.3.3 d), 163.9.3.5 f), 178.9.3.4.2, 179.9.5.3.3 c)): A_DD and sigma_RJ from a measured
spread and RMS, Equations (162-9) and (162-10) with J3u, J_RMS and Q3d = 3.0902 (also (163-3), (163-4)), and Equations (178-3),
(178-4), (179-16) and (179-17) with JH4u, JH_RMS and Q4d = 3.719: :func:`dual_dirac_from_jitter`.

**The test channel** (Tables 162-16, 163-9, 178-12, 179-15): its insertion loss at the clause's frequency, :func:`insertion_loss_db`,
against the test's range, :func:`check_loss`; and RSS_DFE4 of Equation (93A-50), the root-sum-square of the equalized pulse's
samples n_1 to n_2 over A_s, :func:`rss_dfe` (Table 163-9 asks at least 0.05).

**A short run's verdict**: :func:`error_ratio_verdict` holds a count of errors against a limit with Clopper-Pearson
bounds, and says whether the run proves a pass, proves a fail or proves neither; :func:`fec_symbol_errors` counts the errored
10-bit symbols of a lane's bit errors (the RS-FEC symbol of the FEC symbol error ratio, 162.9.5.3.5, 163.9.3.5).
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from linkelf.core.analysis.measure import clustered_interval

__all__ = ["Q3D", "Q4D", "FEC_SYMBOL_BITS", "ON_BOUND_DB", "NsdTemplate", "NsdCheck", "LossCheck", "ErrorRatioVerdict", "nsd_template",
           "nsd_mask", "nsd_average", "check_nsd", "channel_noise_rms", "highpass_power_fraction", "highpass_noise_rms",
           "filtered_noise_rms", "sigma_bn_from_sigma_ne", "sigma_ne_from_sigma_tx", "dual_dirac_from_jitter", "insertion_loss_db",
           "check_loss", "rss_dfe", "fec_symbol_errors", "error_ratio_verdict"]

#: Q3d of Equations (162-9), (162-10), (163-3) and (163-4): Q(Q3d) = 1e-3, rounded as printed
Q3D = 3.0902
#: Q4d of Equations (178-3), (178-4), (179-16) and (179-17): Q(Q4d) = 1e-4, rounded as printed
Q4D = 3.719
#: bits of an RS-FEC symbol, the unit of the FEC symbol error ratio (the test symbol of P802.3dj D3.3 174A.9.2 has the same size)
FEC_SYMBOL_BITS = 10
#: how close to a bound, in dB, a normalized density is on it (a strict bound fails there, a closed one passes)
ON_BOUND_DB = 1e-9


def _vec(x, name) -> np.ndarray:
    a = np.asarray(x, dtype=float).ravel()
    if a.size == 0:
        raise ValueError(f"{name} is empty")
    return a


def _grid(f_hz, values, name="nsd"):
    f, v = _vec(f_hz, "f_hz"), np.asarray(values).ravel()
    if f.shape != v.shape:
        raise ValueError(f"f_hz and {name} have {f.size} and {v.size} values")
    if f.size < 2 or np.any(np.diff(f) <= 0):
        raise ValueError("f_hz increases, at least two frequencies")
    return f, v


def _band_integral(f, y, lo, hi) -> float:
    """The integral of y over [lo, hi] by the trapezoid rule on the grid, y interpolated linearly at the ends."""
    if not (f[0] <= lo < hi <= f[-1] * (1 + 1e-12)):
        raise ValueError(f"the grid {f[0]:g} to {f[-1]:g} Hz does not cover the band {lo:g} to {hi:g} Hz")
    hi = min(hi, f[-1])
    inside = (f > lo) & (f < hi)
    x = np.r_[lo, f[inside], hi]
    v = np.r_[np.interp(lo, f, y), y[inside], np.interp(hi, f, y)]
    return float(np.trapezoid(v, x))


# ------------------------------------------------------------------ the noise's spectral constraints

class NsdTemplate(NamedTuple):
    """The constraints on a normalized noise spectral density.

    ``f_avg_hz``: the start of the band the average is taken over (to f_b / 2), and of the lower bound; ``upper_from_hz``: where
    the upper bound starts (f_NSD1 for Annex 93C, 0 for the masks of Clauses 162 and 179); ``f_ramp_hz``: below it the upper bound
    rises as -12 + 15 f / f_ramp (None: flat at 3 dB); ``strict``: the inequalities are strict (Equation (93C-1)); ``source``.
    """

    f_baud_hz: float
    f_avg_hz: float
    upper_from_hz: float
    f_ramp_hz: float | None
    strict: bool
    source: str

    @property
    def f_top_hz(self) -> float:
        """f_b / 2, where every bound ends."""
        return self.f_baud_hz / 2

    def lower_db(self, f_hz) -> np.ndarray:
        """The lower bound in dB, NaN outside f_avg to f_b / 2."""
        f = np.asarray(f_hz, dtype=float)
        inside = (f >= self.f_avg_hz) & (f <= self.f_top_hz)
        return np.where(inside, -3.0 * (1.0 - 1.2 * f / self.f_baud_hz), np.nan)

    def upper_db(self, f_hz) -> np.ndarray:
        """The upper bound in dB, NaN outside its band."""
        f = np.asarray(f_hz, dtype=float)
        inside = (f >= self.upper_from_hz) & (f <= self.f_top_hz)
        if self.f_ramp_hz is None:
            return np.where(inside, 3.0, np.nan)
        return np.where(inside, np.where(f < self.f_ramp_hz, -12.0 + 15.0 * f / self.f_ramp_hz, 3.0), np.nan)


def nsd_template(f_baud_hz, f_nsd1_hz) -> NsdTemplate:
    """The constraint template of IEEE Std 802.3-2022 Annex 93C, Equations (93C-1) and (93C-2).

    For f_NSD1 <= f <= f_b / 2: 10 log10(NSD(f) / NSD_average) < 3 and > -3 (1 - 1.2 f / f_b), NSD_average the mean from f_NSD1 to
    f_b / 2.

    Parameters
    ----------
    f_baud_hz : float
        f_b, the signaling rate.
    f_nsd1_hz : float
        The lower frequency bound the invoking clause gives (1 GHz in 802.3ck-2022 163.9.3.5 d) and P802.3dj D3.3 178.9.3.4.1).

    Returns
    -------
    NsdTemplate

    Examples
    --------
    Figure 93C-1's example, f_NSD1 = 0.08 f_b: the lower bound from -2.712 dB to -1.2 dB:

    >>> t = nsd_template(1.0, 0.08)
    >>> [round(float(x), 4) for x in t.lower_db([0.08, 0.5])], float(t.upper_db(0.3)), bool(np.isnan(t.upper_db(0.05)))
    ([-2.712, -1.2], 3.0, True)
    """
    fb, f1 = float(f_baud_hz), float(f_nsd1_hz)
    if not 0.0 <= f1 < fb / 2:
        raise ValueError(f"f_NSD1 is in [0, f_b / 2): {f1:g} Hz with f_b = {fb:g} Hz")
    return NsdTemplate(fb, f1, f1, None, True, "IEEE Std 802.3-2022 Annex 93C, Equations (93C-1) and (93C-2)")


def nsd_mask(f_baud_hz, f1_hz, f2_hz, *, source="IEEE Std 802.3ck-2022 162.9.5.3.4, Equations (162-15) to (162-17)") -> NsdTemplate:
    """The normalized spectral density mask of 802.3ck-2022 162.9.5.3.4 (and P802.3dj D3.3 179.9.5.3.4, Equations (179-19) to
    (179-21), the same mask).

    NSD_avg is the mean from f_1 to f_b / 2; 10 log10(NSD(f) / NSD_avg) >= -3 + 3.6 f / f_b for f_1 <= f <= f_b / 2, and <= -12 + 15 f
    / f_2 for 0 <= f < f_2, <= 3 for f_2 <= f <= f_b / 2.

    Parameters
    ----------
    f_baud_hz, f1_hz, f2_hz : float
        f_b, f_1 (8 GHz) and f_2 (5 GHz).
    source : str

    Returns
    -------
    NsdTemplate

    Examples
    --------
    Figure 162-6: the upper bound from -12 dB at DC to 3 dB at f_2, the lower bound from f_1:

    >>> m = nsd_mask(53.125e9, 8e9, 5e9)
    >>> [float(x) for x in m.upper_db([0.0, 2.5e9, 5e9])], round(float(m.lower_db(8e9)), 4), bool(np.isnan(m.lower_db(7e9)))
    ([-12.0, -4.5, 3.0], -2.4579, True)
    """
    fb, f1, f2 = float(f_baud_hz), float(f1_hz), float(f2_hz)
    if not (0.0 <= f1 < fb / 2 and 0.0 < f2 <= fb / 2):
        raise ValueError(f"f_1 is in [0, f_b / 2) and f_2 in (0, f_b / 2]: {f1:g} and {f2:g} Hz with f_b = {fb:g} Hz")
    return NsdTemplate(fb, f1, 0.0, f2, False, source)


def nsd_average(f_hz, nsd, f_lo_hz, f_baud_hz) -> float:
    """The average noise spectral density from f_lo to f_b / 2 (Equations (93C-2), (162-15), (179-19)).

    The integral of NSD(f) over the band by the trapezoid rule on the given grid (linear between its points, interpolated at the
    band's ends), divided by f_b / 2 - f_lo.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz, covering f_lo to f_b / 2.
    nsd : array_like
        NSD(f), one-sided, in V^2/Hz.
    f_lo_hz : float
        f_NSD1, or f_1.
    f_baud_hz : float

    Returns
    -------
    float

    Examples
    --------
    >>> f = np.linspace(0.0, 30e9, 301)
    >>> round(nsd_average(f, np.full(f.size, 2e-20), 1e9, 53.125e9) / 1e-20, 12)
    2.0
    >>> round(nsd_average(f, f / 1e30, 1e9, 20e9) / 1e-21, 12)            # a ramp: its value at the band's middle, 5.5 GHz
    5.5
    """
    f, y = _grid(f_hz, nsd)
    lo, hi = float(f_lo_hz), float(f_baud_hz) / 2
    if not lo < hi:
        raise ValueError(f"the band {lo:g} to {hi:g} Hz is empty")
    return _band_integral(f, y.astype(float), lo, hi) / (hi - lo)


class NsdCheck(NamedTuple):
    """A density against a template (:func:`check_nsd`): ``passed``, ``margin_db`` (the least distance inside either bound over
    the points checked, negative outside), ``worst_hz`` (where), ``average`` (NSD_average), and per point ``f_hz``,
    ``normalized_db``, ``lower_db``, ``upper_db`` (NaN where a bound does not apply); ``template``."""

    passed: bool
    margin_db: float
    worst_hz: float
    average: float
    f_hz: np.ndarray
    normalized_db: np.ndarray
    lower_db: np.ndarray
    upper_db: np.ndarray
    template: NsdTemplate


def check_nsd(f_hz, nsd, template: NsdTemplate) -> NsdCheck:
    """A noise spectral density held against a template at the grid's points.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz, covering the template's band to f_b / 2.
    nsd : array_like
        NSD(f) in V^2/Hz, not negative: a zero (minus infinity in dB) meets an upper bound and fails a lower one.
    template : NsdTemplate
        :func:`nsd_template` or :func:`nsd_mask`.

    Returns
    -------
    NsdCheck
        Passed when every point is inside both bounds: strictly for Annex 93C (a point on a bound fails), or on the bound for the
        masks of Clauses 162 and 179. A point within :data:`ON_BOUND_DB` of a bound is on it.

    Examples
    --------
    White noise meets both templates with 3 dB to spare at the top:

    >>> f = np.linspace(0.0, 26.5625e9, 101)
    >>> c = check_nsd(f, np.full(f.size, 1e-18), nsd_template(53.125e9, 1e9))
    >>> c.passed, round(c.margin_db, 4), c.worst_hz == 26.5625e9
    (True, 1.2, True)
    """
    f, y = _grid(f_hz, nsd)
    y = y.astype(float)
    avg = nsd_average(f, y, template.f_avg_hz, template.f_baud_hz)
    keep = f <= template.f_top_hz * (1 + 1e-12)
    f, y = f[keep], y[keep]
    lower, upper = template.lower_db(f), template.upper_db(f)
    checked = ~np.isnan(lower) | ~np.isnan(upper)
    if np.any(y < 0):
        raise ValueError("NSD(f) is not negative")
    if not avg > 0:
        raise ValueError("NSD(f) is zero over the band it is averaged on")
    with np.errstate(divide="ignore", invalid="ignore"):
        norm = np.where(y > 0, 10.0 * np.log10(np.where(y > 0, y, 1.0) / avg), -np.inf)
    room = np.fmin(np.where(np.isnan(lower), np.inf, norm - lower), np.where(np.isnan(upper), np.inf, upper - norm))
    room = np.where(checked, room, np.inf)
    k = int(np.argmin(room))
    margin = float(room[k])
    passed = margin > ON_BOUND_DB if template.strict else margin >= -ON_BOUND_DB
    return NsdCheck(bool(passed), margin, float(f[k]), float(avg), f, norm, lower, upper, template)


def channel_noise_rms(f_hz, nsd, f_baud_hz) -> float:
    """The channel noise voltage of a measured noise spectral density, Equation (93C-3): sigma_bnm = (integral from 0 to f_b / 2 of
    NSD(f) df)^(1/2) (IEEE Std 802.3-2022 93C.2 step 8).

    The density is the one measured at the noise source's output (Figure 93C-6) through the test system's frequency response the
    invoking clause gives (Annex 93C, below Equation (93C-3); 802.3ck-2022 163.9.3.5 k), P802.3dj D3.3 178.9.3.4.1). The integral
    is the trapezoid rule on the grid, interpolated at f_b / 2; what lies above f_b / 2 does not count.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz, from 0 Hz to at least f_b / 2.
    nsd : array_like
        NSD(f), one-sided, in V^2/Hz.
    f_baud_hz : float
        f_b.

    Returns
    -------
    float
        sigma_bnm in V.

    Raises
    ------
    ValueError
        A negative density, or a grid that does not cover 0 to f_b / 2.

    Examples
    --------
    White noise of 2 sigma^2 / f_b up to f_b / 2 (93A.2) has the RMS sigma; the same density carried on to f_b adds nothing:

    >>> f = np.linspace(0.0, 53.125e9, 4001)
    >>> nsd = np.full(f.size, 2 * 0.01**2 / 53.125e9)
    >>> round(channel_noise_rms(f, nsd, 53.125e9), 12)
    0.01
    """
    f, y = _grid(f_hz, nsd)
    y = y.astype(float)
    if np.any(y < 0):
        raise ValueError("NSD(f) is not negative")
    fb = float(f_baud_hz)
    if not fb > 0:
        raise ValueError("f_baud_hz is positive")
    return math.sqrt(_band_integral(f, y, 0.0, fb / 2))


# ------------------------------------------------------------------ the noise's level through a path

def highpass_power_fraction(f_baud_hz, f_hp_hz) -> float:
    """beta = (2 / f_b) integral from 0 to f_b / 2 of |H_hp(f)|^2 df = 1 - (2 f_hp / f_b) atan(f_b / (2 f_hp)): the share of a flat
    source's power a first-order high-pass at f_hp keeps (Equations (162-13) and (162-14); beta of Equation (179-18)).

    Examples
    --------
    >>> round(highpass_power_fraction(53.125e9, 6e9), 4), round(highpass_power_fraction(106.25e9, 6e9), 4)
    (0.6954, 0.8353)
    """
    fb, fhp = float(f_baud_hz), float(f_hp_hz)
    if fb <= 0 or fhp <= 0:
        raise ValueError("f_baud_hz and f_hp_hz are positive")
    return 1.0 - (2.0 * fhp / fb) * math.atan(fb / (2.0 * fhp))


def highpass_noise_rms(sigma_bn_v, f_baud_hz, f_hp_hz) -> float:
    """sigma_hp = sigma_bn beta^(1/2): the RMS a flat source of sigma_bn keeps through the high-pass, the noise added at the Tx test
    reference (Equation (162-14)).

    Examples
    --------
    >>> round(highpass_noise_rms(1.0, 53.125e9, 6e9) ** 2, 4)
    0.6954
    """
    if sigma_bn_v < 0:
        raise ValueError("sigma_bn is not negative")
    return float(sigma_bn_v) * math.sqrt(highpass_power_fraction(f_baud_hz, f_hp_hz))


def _gain2(f_hz, transfer, f_baud_hz) -> float:
    """(2 / f_b) integral from 0 to f_b / 2 of |H(f)|^2 df."""
    f, h = _grid(f_hz, transfer, "transfer")
    fb = float(f_baud_hz)
    if f[0] > 0:
        raise ValueError("the transfer's grid starts at 0 Hz")
    return 2.0 / fb * _band_integral(f, np.abs(h) ** 2, 0.0, fb / 2)


def filtered_noise_rms(sigma_bn_v, f_hz, transfer, f_baud_hz) -> float:
    """The RMS through a path of a source flat to f_b / 2 with RMS sigma_bn: sigma_bn ((2 / f_b) integral from 0 to f_b / 2 of
    |H(f)|^2 df)^(1/2) (Equation (93A-48) with H = H^(ne) of Equation (93A-47); Equation (162-12) with
    H = H_hp H_21^(0) H_r H_ctf).

    Parameters
    ----------
    sigma_bn_v : float
    f_hz : array_like
        Increasing, from 0 Hz to at least f_b / 2.
    transfer : array_like
        H(f) on ``f_hz``, complex or its magnitude.
    f_baud_hz : float

    Returns
    -------
    float
        sigma_ne in V.

    Examples
    --------
    >>> f = np.linspace(0.0, 30e9, 3001)
    >>> filtered_noise_rms(0.01, f, np.ones(f.size), 53.125e9)
    0.01
    >>> round(filtered_noise_rms(1.0, f, 1j * f / 6e9 / (1 + 1j * f / 6e9), 53.125e9) ** 2, 4)    # Equation (162-14)
    0.6954
    """
    if sigma_bn_v < 0:
        raise ValueError("sigma_bn is not negative")
    return float(sigma_bn_v) * math.sqrt(_gain2(f_hz, transfer, f_baud_hz))


def sigma_bn_from_sigma_ne(sigma_ne_v, f_hz, transfer, f_baud_hz) -> float:
    """The source's sigma_bn that gives sigma_ne through the path: :func:`filtered_noise_rms` inverted (162.9.5.3.3 g),
    Equation (162-12)).

    Examples
    --------
    >>> f = np.linspace(0.0, 30e9, 3001)
    >>> h = 0.5 * np.ones(f.size)
    >>> sigma_bn_from_sigma_ne(filtered_noise_rms(0.02, f, h, 53.125e9), f, h, 53.125e9)
    0.02
    """
    if sigma_ne_v < 0:
        raise ValueError("sigma_ne is not negative")
    g = _gain2(f_hz, transfer, f_baud_hz)
    if not g > 0:
        raise ValueError("the path passes nothing below f_b / 2")
    return float(sigma_ne_v) / math.sqrt(g)


def sigma_ne_from_sigma_tx(sigma_tx_v, h0_v, snr_tx_db) -> float:
    """sigma_ne from Equation (162-11): sigma_TX^2 = h^(0)(t_s)^2 10^(-SNR_TX / 10) + sigma_ne^2.

    Parameters
    ----------
    sigma_tx_v : float
        The transmitter noise that brings COM to the target (162.9.5.3.3 f)).
    h0_v : float
        h^(0)(t_s), the cursor of the pulse response (93A.1.5).
    snr_tx_db : float
        The measured SNR_TX (162.9.5.3.3 e)).

    Returns
    -------
    float

    Raises
    ------
    ValueError
        sigma_TX below the transmitter's own noise: the test channel's COM is under the target with no noise added.

    Examples
    --------
    >>> round(sigma_ne_from_sigma_tx(0.005, 0.3, 40.0), 12)        # the transmitter's own 0.3 x 0.01 = 0.003; 5^2 - 3^2 = 4^2
    0.004
    """
    own2 = float(h0_v) ** 2 * 10.0 ** (-float(snr_tx_db) / 10.0)
    rest = float(sigma_tx_v) ** 2 - own2
    if rest < -1e-15 * max(own2, 1e-300):
        raise ValueError(f"sigma_TX = {sigma_tx_v:.6g} V is below the transmitter's own noise {math.sqrt(own2):.6g} V: the test "
                         "channel's COM is under the target with no noise added")
    return math.sqrt(max(rest, 0.0))


# ------------------------------------------------------------------ the transmitter's jitter in COM

def dual_dirac_from_jitter(span_ui, rms_ui, q) -> tuple[float, float]:
    """A_DD and sigma_RJ of COM from a measured jitter spread and RMS.

    A_DD = (J / 2 + q ((q^2 + 1) RMS^2 - (J / 2)^2)^(1/2)) / (q^2 + 1) and sigma_RJ = (J / 2 - A_DD) / q, with J the spread:

    - J3u and J_RMS with q = :data:`Q3D` (Equations (162-9) and (162-10); (163-3) and (163-4));
    - JH4u and JH_RMS with q = :data:`Q4D` (Equations (178-3) and (178-4); (179-16) and (179-17)).

    Parameters
    ----------
    span_ui, rms_ui : float
        The spread and the RMS, in UI.
    q : float

    Returns
    -------
    tuple of float
        (A_DD, sigma_RJ) in UI.

    Raises
    ------
    ValueError
        A negative discriminant, (q^2 + 1) RMS^2 < (J / 2)^2 (NOTE 2 of each clause: a different transmitter, or more bounded jitter,
        is needed).

    Examples
    --------
    The dual-Dirac model it inverts: J = 2 (A_DD + q sigma_RJ) and RMS^2 = A_DD^2 + sigma_RJ^2, the equations' root (the larger):

    >>> a, s = dual_dirac_from_jitter(2 * (0.05 + Q4D * 0.01), math.hypot(0.05, 0.01), Q4D)
    >>> round(a, 12), round(s, 12)
    (0.05, 0.01)
    """
    j, r, q = float(span_ui), float(rms_ui), float(q)
    if j < 0 or r < 0 or q <= 0:
        raise ValueError("the spread and the RMS are not negative, q is positive")
    disc = (q * q + 1.0) * r * r - (j / 2) ** 2
    if disc < 0:
        raise ValueError(f"the discriminant (q^2 + 1) RMS^2 - (J / 2)^2 = {disc:.4g} is negative: A_DD has no value (NOTE 2 of "
                         "Equations (162-9), (163-3), (178-3), (179-16): a different transmitter, or more bounded jitter, is needed)")
    a_dd = (j / 2 + q * math.sqrt(disc)) / (q * q + 1.0)
    return a_dd, (j / 2 - a_dd) / q


# ------------------------------------------------------------------ the test channel

def insertion_loss_db(f_hz, s21, f_eval_hz) -> float:
    """The insertion loss -20 log10 |S21| at a frequency, linear in dB between the grid's points.

    Examples
    --------
    >>> insertion_loss_db([0.0, 10e9, 20e9], [1.0, 0.1, 0.01], 15e9)
    30.0
    """
    f, s = _grid(f_hz, s21, "s21")
    fe = float(f_eval_hz)
    if not f[0] <= fe <= f[-1]:
        raise ValueError(f"{fe:g} Hz is outside the grid {f[0]:g} to {f[-1]:g} Hz")
    mag = np.abs(s.astype(complex))
    if np.any(mag <= 0):
        raise ValueError("|S21| is positive")
    return float(np.interp(fe, f, -20.0 * np.log10(mag)))


class LossCheck(NamedTuple):
    """A test channel's loss against a test's range: ``il_db``, ``low_db`` and ``high_db`` (None: no bound), ``passed``,
    ``margin_db`` (the least distance inside the range, negative outside)."""

    il_db: float
    low_db: float | None
    high_db: float | None
    passed: bool
    margin_db: float


def check_loss(il_db, low_db=None, high_db=None) -> LossCheck:
    """An insertion loss against a range, both ends included (Tables 162-16, 163-9, 178-12, 179-15).

    Examples
    --------
    >>> check_loss(28.0, 27.5, 28.5)
    LossCheck(il_db=28.0, low_db=27.5, high_db=28.5, passed=True, margin_db=0.5)
    >>> check_loss(18.2, None, 18.0).passed
    False
    """
    if low_db is None and high_db is None:
        raise ValueError("give at least one bound")
    x = float(il_db)
    room = min(x - low_db if low_db is not None else math.inf, high_db - x if high_db is not None else math.inf)
    return LossCheck(x, None if low_db is None else float(low_db), None if high_db is None else float(high_db), bool(room >= 0),
                     float(room))


def rss_dfe(pulse, cursor_index, samples_per_ui, a_s, n1=4, n2=None) -> float:
    """u_b(n_1, n_2) of Equation (93A-50): (1 / A_s) (sum over n = n_1 to n_2 of h^(0)(t_s + n T_b)^2)^(1/2); RSS_DFE4 is
    u_b(4, N_b).

    Parameters
    ----------
    pulse : array_like
        The equalized pulse response h^(0), ``samples_per_ui`` samples per UI.
    cursor_index : int
        The sample of t_s, 0-based.
    samples_per_ui : int
    a_s : float
        A_s (93A.1.6).
    n1, n2 : int
        The first and last UI after the cursor; n_2 is N_b (at most the pulse's end).

    Returns
    -------
    float

    Examples
    --------
    >>> p = np.zeros(80); p[8] = 1.0; p[8 + 4 * 8] = 0.03; p[8 + 5 * 8] = 0.04
    >>> rss_dfe(p, 8, 8, 0.5, 4, 12)
    0.1
    """
    h = _vec(pulse, "pulse")
    m, c = int(samples_per_ui), int(cursor_index)
    if n2 is None:
        raise ValueError("give n2 (N_b of the invoking clause)")
    if not (0 <= c < h.size and m > 0 and 1 <= int(n1) <= int(n2)):
        raise ValueError("a cursor inside the pulse, samples_per_ui positive, 1 <= n1 <= n2")
    if not a_s > 0:
        raise ValueError("A_s is positive")
    idx = c + m * np.arange(int(n1), int(n2) + 1)
    idx = idx[idx < h.size]
    return float(math.sqrt(float(np.sum(h[idx] ** 2))) / float(a_s))


# ------------------------------------------------------------------ a run's verdict

def fec_symbol_errors(bit_errors, bits_per_symbol=FEC_SYMBOL_BITS) -> np.ndarray:
    """Whether each whole group of ``bits_per_symbol`` consecutive bits holds an error: the errored FEC symbols of a lane's bit
    errors (the RS-FEC's 10-bit symbol), counted from the first bit given. A partial group at the end is left out.

    Examples
    --------
    >>> fec_symbol_errors([0] * 9 + [1] + [0] * 10 + [1, 1] + [0] * 3).tolist()
    [True, False]
    """
    b = np.asarray(bit_errors).ravel().astype(bool)
    k = int(bits_per_symbol)
    if k < 1:
        raise ValueError("bits_per_symbol is at least 1")
    n = b.size // k
    return b[: n * k].reshape(n, k).any(axis=1)


class ErrorRatioVerdict(NamedTuple):
    """A count of errors against a limit (:func:`error_ratio_verdict`): ``ratio`` (counted), ``bounds`` (one-sided Clopper-Pearson
    lower and upper at ``confidence``), ``limit``, ``verdict`` (``"pass"``, ``"fail"``, ``"not proven"``), ``errors``, ``n``, and
    ``n_needed``: the trials an error-free run would need to prove a pass. ``dispersion``: the count's dispersion the bounds
    were widened by, 1 for independent errors."""

    ratio: float
    bounds: tuple
    limit: float
    verdict: str
    errors: int
    n: int
    n_needed: int
    confidence: float
    dispersion: float = 1.0


def error_ratio_verdict(errors, n, limit, *, confidence=0.99, dispersion=1.0) -> ErrorRatioVerdict:
    """A counted error ratio against a requirement "less than ``limit``", with whether the run proves it.

    A pass is proven when the one-sided upper bound at ``confidence`` is under the limit, a fail when the lower bound is at or above
    it; otherwise the run is not proven either way. A short error-free run proves nothing: it needs ``n_needed`` trials, the
    least n with 1 - (1 - confidence)^(1/n) below the limit.

    The bounds take the errors as independent unless the count's dispersion is given: errors in bursts, a DFE's
    or a sequence detector's, hold less information than their number, and a bound that takes them as independent is too narrow
    (a nominal 95 % interval covered the true ratio in 76 % of runs at a dispersion of 2.9). With ``dispersion`` above 1 the
    bounds are :func:`~linkelf.core.analysis.measure.clustered_interval`'s, so a count near the limit is "not proven" sooner.

    A verdict from fewer than about 20 error events, or from none, is in effect binomial and not conservative where errors
    propagate: a measured dispersion needs events to measure, an error-free run has none, and ``n_needed`` is
    not scaled by any. With the true ratio at the limit and bursts of 2 errors on average an error-free run of ``n_needed``
    trials occurs with probability 0.10, with bursts of 3.3 with 0.25, against the nominal 1 - ``confidence`` of 0.01; with 5
    events expected a nominal 95 % interval covers in 91 to 92 % of runs. Read such a pass as "no error in n trials".

    Parameters
    ----------
    errors, n : int
        Errors counted in n trials.
    limit : float
        The requirement, in (0, 1).
    confidence : float, default 0.99
    dispersion : float, default 1
        The variance over the mean of the errors counted (:func:`~linkelf.core.analysis.measure.error_clustering`, a time-domain
        run's ``values["error_clustering"].dispersion``); 1 or less: independent errors.

    Returns
    -------
    ErrorRatioVerdict

    Examples
    --------
    >>> error_ratio_verdict(0, 1000, 1e-3).verdict, error_ratio_verdict(0, 10_000, 1e-3).verdict
    ('not proven', 'pass')
    >>> v = error_ratio_verdict(50, 10_000, 1e-3)
    >>> v.verdict, v.n_needed
    ('fail', 4603)
    >>> error_ratio_verdict(22, 10_000, 1e-3).verdict, error_ratio_verdict(22, 10_000, 1e-3, dispersion=3.0).verdict
    ('fail', 'not proven')
    """
    k, n = int(errors), int(n)
    if n < 1 or not 0 <= k <= n:
        raise ValueError("0 <= errors <= n, n at least 1")
    lim = float(limit)
    if not 0.0 < lim < 1.0:
        raise ValueError(f"the limit is a ratio in (0, 1), not {limit!r}")
    c = float(confidence)
    if not 0.5 < c < 1.0:
        raise ValueError("confidence is in (0.5, 1)")
    d = max(float(dispersion), 1.0)
    lo, hi = clustered_interval(k, n, d, 2 * c - 1)
    verdict = "pass" if hi < lim else ("fail" if lo >= lim else "not proven")
    need = int(math.floor(math.log(1.0 - c) / math.log1p(-lim))) + 1
    return ErrorRatioVerdict(k / n, (lo, hi), lim, verdict, k, n, need, c, d)
