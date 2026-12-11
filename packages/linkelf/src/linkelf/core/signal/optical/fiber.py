"""Single-mode fiber: chromatic dispersion, the transfer function on the field, and its detected response.

Chromatic dispersion is an all-pass filter on the complex envelope (convention: :mod:`linkelf.core.signal.optical.field`).
With beta(nu) the propagation constant expanded around the carrier, a length L multiplies the envelope's
spectrum by

    H(f) = 10^(-a L / 20) exp(-j (beta2 / 2) L w^2 - j (beta3 / 6) L w^3),   w = 2 pi f,

f the offset from the carrier, a the attenuation in dB per unit length; the carrier phase beta0 L and
the group delay beta1 L are taken out, so the record is in the frame that moves with the signal
(:func:`fiber_transfer`, :func:`apply_fiber`). The dispersion parameter D and its slope S give

    beta2 = -lambda^2 D / (2 pi c),   beta3 = (lambda / (2 pi c))^2 (lambda^2 S + 2 lambda D)

(:func:`dispersion_to_beta`; Agrawal, *Fiber-Optic Communication Systems*, 4th ed., Wiley 2010,
chapter 2, "Dispersion in single-mode fibers", group-velocity and higher-order dispersion). A standard
single-mode fiber's D near its zero-dispersion wavelength lambda_0 follows the usual fit

    D(lambda) = (S_0 / 4) (lambda - lambda_0^4 / lambda^3),

with S_0 the slope at lambda_0 (:func:`smf_dispersion_ps_per_nm_km`); ITU-T G.652 and the IEEE 802.3
single-mode PMD clauses state their dispersion limits in this form, with lambda_0 from about 1300 to
1324 nm and S_0 up to about 0.092 to 0.093 ps/nm^2/km (not checked against either text).

For a run that filters a stream in pieces, :func:`fiber_fir` gives the transfer as a finite impulse response of N taps,
centred, so delayed by N / 2 samples, in one of two designs. ``"periodic"`` is the inverse transform of H on the N-point
grid: over a periodic record of N samples its linear convolution is the circular filter of :func:`apply_fiber` on that
record, exactly, and between the grid's frequencies it ripples by about 1e-3. ``"window"`` is the same under a Tukey
window, which holds H closely between them too (about 1e-6 and better in band at four or more times
:func:`fiber_spread_s` and 256 taps).

A square-law detector turns dispersion into fading: the carrier's beats with the two sidebands of a
modulation tone turn in opposite directions and cancel where they reach antiphase. For a small intensity
modulation, a transmitter with chirp factor alpha and no adiabatic chirp, the detected response is

    H_IM(f) = cos(theta) - alpha sin(theta),   theta = pi lambda^2 D L f^2 / c

(J. Wang and K. Petermann, "Small signal analysis for dispersive optical fiber communication systems",
J. Lightwave Technol. 10(1), 1992; F. Devaux, Y. Sorel and J. F. Kerdiles, "Simple measurement of fiber
dispersion and of chirp parameter of intensity modulated light emitter", J. Lightwave Technol. 11(12),
1993), and beta3 multiplies it by a pure delay. Its notches are at theta + arctan(alpha) = pi / 2 + k pi:
with alpha > 0 and D > 0 (anomalous dispersion) the first notch moves down (:func:`dispersion_intensity_response`,
:func:`dispersion_notch_frequencies_hz`). These signs hold in this package's convention.

Units: wavelengths and lengths in m, D in ps/(nm km), S in ps/(nm^2 km), attenuation in dB/km, beta2
in s^2/m and beta3 in s^3/m (1 ps^2/km = 1e-27 s^2/m).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.signal.windows import tukey

from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S, apply_field_transfer, field_frequencies_hz

__all__ = ["PS_PER_NM_KM", "PS_PER_NM2_KM", "smf_dispersion_ps_per_nm_km", "smf_dispersion_slope_ps_per_nm2_km",
           "Beta", "dispersion_to_beta", "fiber_transfer", "apply_fiber", "FiberFir", "fiber_spread_s", "fiber_fir",
           "dispersion_intensity_response", "dispersion_notch_frequencies_hz"]

#: 1 ps/(nm km) in s/m^2
PS_PER_NM_KM = 1e-12 / (1e-9 * 1e3)
#: 1 ps/(nm^2 km) in s/m^3
PS_PER_NM2_KM = 1e-12 / (1e-18 * 1e3)


def smf_dispersion_ps_per_nm_km(wavelength_m, zero_dispersion_wavelength_m, slope_ps_per_nm2_km):
    """Dispersion parameter of a standard single-mode fiber, D = (S_0 / 4)(lambda - lambda_0^4 / lambda^3).

    Parameters
    ----------
    wavelength_m : array_like
        Wavelength in m.
    zero_dispersion_wavelength_m : float
        lambda_0 in m, where D = 0.
    slope_ps_per_nm2_km : float
        S_0, the dispersion slope at lambda_0, in ps/(nm^2 km).

    Returns
    -------
    numpy.ndarray or float
        D in ps/(nm km): negative below lambda_0 (normal dispersion), positive above (anomalous).

    Notes
    -----
    The fit of ITU-T G.652 and of the IEEE 802.3 single-mode PMD clauses, which bound lambda_0 and S_0
    (lambda_0 about 1300 to 1324 nm, S_0 up to about 0.092 to 0.093 ps/nm^2/km; unverified).
    The values in the examples, lambda_0 = 1312 nm and S_0 = 0.092 ps/nm^2/km, are LinkElf's own, not a standard's worst case.

    See Also
    --------
    smf_dispersion_slope_ps_per_nm2_km, dispersion_to_beta

    Examples
    --------
    >>> round(float(smf_dispersion_ps_per_nm_km(1271e-9, 1312e-9, 0.092)), 2)     # an O-band CWDM edge lane
    -3.96
    >>> round(float(smf_dispersion_ps_per_nm_km(1550e-9, 1312e-9, 0.092)), 2)
    17.35
    """
    lam = np.asarray(wavelength_m, dtype=float) * 1e9
    lam0 = float(zero_dispersion_wavelength_m) * 1e9
    return float(slope_ps_per_nm2_km) / 4.0 * (lam - lam0**4 / lam**3)


def smf_dispersion_slope_ps_per_nm2_km(wavelength_m, zero_dispersion_wavelength_m, slope_ps_per_nm2_km):
    """Dispersion slope dD/dlambda = (S_0 / 4)(1 + 3 lambda_0^4 / lambda^4) of the fit of
    :func:`smf_dispersion_ps_per_nm_km`.

    Parameters
    ----------
    wavelength_m : array_like
        Wavelength in m.
    zero_dispersion_wavelength_m : float
        lambda_0 in m.
    slope_ps_per_nm2_km : float
        S_0 in ps/(nm^2 km).

    Returns
    -------
    numpy.ndarray or float
        S(lambda) in ps/(nm^2 km); S_0 at lambda_0.

    Examples
    --------
    >>> round(float(smf_dispersion_slope_ps_per_nm2_km(1312e-9, 1312e-9, 0.092)), 12)
    0.092
    """
    lam = np.asarray(wavelength_m, dtype=float)
    return float(slope_ps_per_nm2_km) / 4.0 * (1.0 + 3.0 * (float(zero_dispersion_wavelength_m) / lam) ** 4)


class Beta(NamedTuple):
    """Second- and third-order dispersion of a fiber at its carrier."""

    beta2_s2_per_m: np.ndarray        # group-velocity dispersion d^2 beta / d w^2
    beta3_s3_per_m: np.ndarray        # its derivative d^3 beta / d w^3


def dispersion_to_beta(dispersion_ps_per_nm_km, wavelength_m, slope_ps_per_nm2_km=0.0):
    """beta2 and beta3 from the dispersion parameter D and its slope S at a wavelength.

    beta2 = -lambda^2 D / (2 pi c) and beta3 = (lambda / (2 pi c))^2 (lambda^2 S + 2 lambda D), the
    relations between the wavelength and angular-frequency derivatives of the group delay (Agrawal,
    *Fiber-Optic Communication Systems*, 4th ed., chapter 2, "Dispersion in single-mode fibers").

    Parameters
    ----------
    dispersion_ps_per_nm_km : array_like
        D in ps/(nm km).
    wavelength_m : array_like
        Carrier wavelength in m.
    slope_ps_per_nm2_km : array_like, default 0
        S = dD/dlambda in ps/(nm^2 km).

    Returns
    -------
    Beta
        ``beta2_s2_per_m`` and ``beta3_s3_per_m``.

    Examples
    --------
    >>> b = dispersion_to_beta(17.0, 1550e-9, 0.057)
    >>> round(float(b.beta2_s2_per_m) * 1e27, 2), round(float(b.beta3_s3_per_m) * 1e39, 4)   # ps^2/km, ps^3/km
    (-21.68, 0.1284)
    """
    lam = np.asarray(wavelength_m, dtype=float)
    d = np.asarray(dispersion_ps_per_nm_km, dtype=float) * PS_PER_NM_KM
    s = np.asarray(slope_ps_per_nm2_km, dtype=float) * PS_PER_NM2_KM
    k = lam / (2.0 * np.pi * SPEED_OF_LIGHT_M_S)
    return Beta(-lam * k * d, k**2 * (lam**2 * s + 2.0 * lam * d))


def fiber_transfer(f_hz, length_m, wavelength_m, *, dispersion_ps_per_nm_km, slope_ps_per_nm2_km=0.0,
                   attenuation_db_per_km=0.0):
    """Transfer function of a length of fiber on the complex envelope, at baseband offset frequencies.

    H(f) = 10^(-a L / 20) exp(-j (beta2 / 2) L w^2 - j (beta3 / 6) L w^3), w = 2 pi f, in the frame that
    moves with the signal (the group delay beta1 L taken out).

    Parameters
    ----------
    f_hz : array_like
        Offsets from the carrier in Hz, two-sided (negative below the carrier), any shape; for a record,
        :func:`linkelf.core.signal.optical.field.field_frequencies_hz`.
    length_m : float
        Fiber length in m. A negative length is the inverse: a perfect compensator of the dispersion and
        the loss of the same length.
    wavelength_m : float
        Carrier wavelength in m.
    dispersion_ps_per_nm_km : float
        D at the carrier in ps/(nm km); for a standard fiber, :func:`smf_dispersion_ps_per_nm_km`.
    slope_ps_per_nm2_km : float, default 0
        Dispersion slope S = dD/dlambda at the carrier in ps/(nm^2 km). S = 0 (a D flat in wavelength)
        still leaves beta3 = (lambda / (2 pi c))^2 2 lambda D (:func:`dispersion_to_beta`); beta3 = 0 is
        S = -2 D / lambda.
    attenuation_db_per_km : float, default 0
        Loss in dB/km (power).

    Returns
    -------
    numpy.ndarray
        Complex H, same shape as ``f_hz``; |H| = 10^(-a L / 20) at every frequency.

    See Also
    --------
    apply_fiber, dispersion_to_beta

    Examples
    --------
    >>> h = fiber_transfer([-50e9, 0.0, 50e9], 10e3, 1310e-9, dispersion_ps_per_nm_km=1.0,
    ...                    attenuation_db_per_km=0.35)
    >>> np.round(20 * np.log10(np.abs(h)), 12).tolist()
    [-3.5, -3.5, -3.5]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    b2, b3 = dispersion_to_beta(dispersion_ps_per_nm_km, wavelength_m, slope_ps_per_nm2_km)
    length = float(length_m)
    w = 2.0 * np.pi * f_hz
    gain = 10.0 ** (-float(attenuation_db_per_km) * length / 1e3 / 20.0)
    return gain * np.exp(-1j * (b2 / 2.0 * length * w**2 + b3 / 6.0 * length * w**3))


def apply_fiber(field, fs_hz, length_m, wavelength_m, *, dispersion_ps_per_nm_km, slope_ps_per_nm2_km=0.0,
                attenuation_db_per_km=0.0):
    """Propagate a field record through a length of fiber (dispersion and loss).

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W), last axis time: one period of a periodic record (the transfer is
        applied by FFT, so it is circular).
    fs_hz : float
        Sample rate in Hz.
    length_m, wavelength_m : float
        As :func:`fiber_transfer`.
    dispersion_ps_per_nm_km, slope_ps_per_nm2_km, attenuation_db_per_km : float
        As :func:`fiber_transfer`.

    Returns
    -------
    numpy.ndarray
        The field at the fiber's output, complex, same shape as ``field``, in the frame that moves with
        the signal.

    Notes
    -----
    A field of bandwidth B spreads over about |beta2| L 2 pi B = |D| L lambda^2 B / c; a record that is
    not periodic needs that much padding to stay free of wrap-around. Applying a length and then its
    negative returns the input.

    See Also
    --------
    fiber_transfer

    Examples
    --------
    >>> x = np.exp(1j * np.linspace(0, 6, 64)) * 1e-2
    >>> y = apply_fiber(x, 400e9, 2e3, 1271e-9, dispersion_ps_per_nm_km=-3.96, attenuation_db_per_km=0.5)
    >>> round(float(np.sum(np.abs(y)**2) / np.sum(np.abs(x)**2)), 12)           # 1 dB of loss
    0.794328234724
    """
    field = np.asarray(field, dtype=complex)
    h = fiber_transfer(field_frequencies_hz(field.shape[-1], fs_hz), length_m, wavelength_m,
                       dispersion_ps_per_nm_km=dispersion_ps_per_nm_km, slope_ps_per_nm2_km=slope_ps_per_nm2_km,
                       attenuation_db_per_km=attenuation_db_per_km)
    return apply_field_transfer(field, h)


class FiberFir(NamedTuple):
    """A fiber's transfer as a finite impulse response on a sample grid (:func:`fiber_fir`)."""

    taps: np.ndarray                  # complex, the response on the grid, centred
    delay_samples: int                # where time 0 of the response sits: the delay the taps add


def fiber_spread_s(fs_hz, length_m, wavelength_m, *, dispersion_ps_per_nm_km, slope_ps_per_nm2_km=0.0):
    """How far a fiber spreads in time what fills the band of a sample grid: the span of its group delay over -fs/2 to fs/2.

    The group delay relative to the carrier is tau(f) = beta2 L w + beta3 L w^2 / 2, w = 2 pi f (the derivative of the
    phase of :func:`fiber_transfer`); a response on the grid lasts about this long.

    Parameters
    ----------
    fs_hz : float
        Sample rate in Hz.
    length_m, wavelength_m : float
        As :func:`fiber_transfer`.
    dispersion_ps_per_nm_km, slope_ps_per_nm2_km : float
        As :func:`fiber_transfer`.

    Returns
    -------
    float
        max tau - min tau over the band, in s; 0 for no length or no dispersion.

    Examples
    --------
    >>> round(fiber_spread_s(850e9, 10e3, 1271e-9, dispersion_ps_per_nm_km=-3.96) * 1e12, 1)       # ps
    181.4
    """
    b2, b3 = dispersion_to_beta(dispersion_ps_per_nm_km, wavelength_m, slope_ps_per_nm2_km)
    w = 2.0 * np.pi * np.linspace(-0.5, 0.5, 1001) * float(fs_hz)
    tau = (float(b2) * w + float(b3) * w**2 / 2.0) * abs(float(length_m))
    return float(tau.max() - tau.min())


#: the fraction of the windowed design's Tukey window that tapers, the outer half
_TAPER = 0.5


def fiber_fir(fs_hz, n_taps, length_m, wavelength_m, *, dispersion_ps_per_nm_km, slope_ps_per_nm2_km=0.0,
              attenuation_db_per_km=0.0, design="window") -> FiberFir:
    """A fiber's transfer as an FIR of ``n_taps`` complex taps, centred: time 0 of the response at tap D = N // 2.

    ``"periodic"``: taps[k] = h_N[(k - D) mod N], h_N the inverse FFT of :func:`fiber_transfer` on
    :func:`linkelf.core.signal.optical.field.field_frequencies_hz` of N samples, so the response at the grid's frequencies k fs / N is
    H exp(-j 2 pi f D / fs). ``"window"``: the same taps under a Tukey window that tapers their outer half; the response
    that the band edge's step in phase spreads over every tap is cut smoothly, and H is held between the grid's frequencies
    too. (A grid 8 times longer, cut to N taps, holds it no closer: measured, within a factor 1.6 either way.)

    Parameters
    ----------
    fs_hz : float
        Sample rate in Hz.
    n_taps : int
        N, at least 1. One tap is H(0), the loss alone, which is the whole transfer of a fiber with no length or no
        dispersion. Otherwise give 4 or more times :func:`fiber_spread_s` times ``fs_hz`` and, with ``"window"``, at least 256.
    length_m, wavelength_m : float
        As :func:`fiber_transfer`.
    dispersion_ps_per_nm_km, slope_ps_per_nm2_km, attenuation_db_per_km : float
        As :func:`fiber_transfer`.
    design : {"window", "periodic"}, default "window"
        ``"window"`` for a stream; ``"periodic"`` to equal :func:`apply_fiber` on a periodic record of N samples.

    Returns
    -------
    FiberFir
        ``taps`` (complex, shape (N,)) and ``delay_samples`` D.

    Notes
    -----
    ``"periodic"``: over a periodic input of period N the linear convolution with these taps is, once the first N - 1
    samples are past, the circular convolution of one period with h_N, delayed by D, which is what :func:`apply_fiber` gives
    on that period. With a period P that divides N it is again :func:`apply_fiber` on the P-sample record, since h_N folded
    to P is h_P. Between the grid's frequencies its response ripples, by about 1e-3 at 4 times the spread, since the phase
    of beta3 steps at the band's edge and so its response falls off slowly.

    ``"window"``: in band (within the symbol rate of the carrier, at 4 to 8 samples a UI) the response is within about 1e-6
    of H at 4 times the spread and 256 taps, and closer with more; it does not equal
    :func:`apply_fiber` on a record, whose transfer is H at every bin up to fs / 2.

    See Also
    --------
    fiber_spread_s, apply_fiber

    Examples
    --------
    >>> fir = fiber_fir(400e9, 1, 0.0, 1310e-9, dispersion_ps_per_nm_km=1.0)            # no fiber: a through
    >>> fir.taps.tolist(), fir.delay_samples
    ([(1+0j)], 0)
    >>> x = np.exp(2j * np.pi * np.random.default_rng(1).random(64)) * 1e-2
    >>> fir = fiber_fir(400e9, 64, 2e3, 1271e-9, dispersion_ps_per_nm_km=-3.96, design="periodic")
    >>> y = np.convolve(np.tile(x, 2), fir.taps)[64:128]                                   # the second period
    >>> bool(np.allclose(np.roll(y, -fir.delay_samples), apply_fiber(x, 400e9, 2e3, 1271e-9, dispersion_ps_per_nm_km=-3.96)))
    True
    """
    n = int(n_taps)
    if n < 1:
        raise ValueError("n_taps must be at least 1")
    if design not in ("window", "periodic"):
        raise ValueError('design must be "window" or "periodic"')
    kw = {"dispersion_ps_per_nm_km": dispersion_ps_per_nm_km, "slope_ps_per_nm2_km": slope_ps_per_nm2_km,
          "attenuation_db_per_km": attenuation_db_per_km}
    if n == 1:
        return FiberFir(np.atleast_1d(fiber_transfer(0.0, length_m, wavelength_m, **kw)).astype(complex), 0)
    delay = n // 2
    if design == "periodic":
        return FiberFir(np.roll(np.fft.ifft(fiber_transfer(field_frequencies_hz(n, fs_hz), length_m, wavelength_m, **kw)), delay),
                        delay)
    periodic = np.roll(np.fft.ifft(fiber_transfer(field_frequencies_hz(n, fs_hz), length_m, wavelength_m, **kw)), delay)
    return FiberFir(periodic if design == "periodic" else periodic * tukey(n, _TAPER), delay)


def dispersion_intensity_response(f_hz, length_m, wavelength_m, *, dispersion_ps_per_nm_km, chirp_alpha=0.0,
                                  slope_ps_per_nm2_km=0.0):
    """Detected small-signal intensity response of a dispersed field: H_IM(f) = cos(theta) - alpha sin(theta).

    A small intensity modulation P(t) = P_0 (1 + m x(t)) with chirp phase (alpha / 2) ln P, through a
    fiber, then a square-law detector: the detected modulation is m P_0' times x filtered by H_IM, P_0'
    the detected average power (loss scales both and cancels).

    Parameters
    ----------
    f_hz : array_like
        Modulation frequency in Hz, any shape (negative values give the complex conjugate).
    length_m : float
        Fiber length in m.
    wavelength_m : float
        Carrier wavelength in m.
    dispersion_ps_per_nm_km : float
        D at the carrier in ps/(nm km).
    chirp_alpha : float, default 0
        The transmitter's chirp factor (transient chirp only), sign as in :mod:`linkelf.core.signal.optical.field`:
        alpha > 0 raises the frequency with the power.
    slope_ps_per_nm2_km : float, default 0
        Dispersion slope in ps/(nm^2 km). With D it sets beta3 (:func:`dispersion_to_beta`; not 0 when
        S is 0), which in the small-signal limit only delays the detected response, by the phase
        exp(-j beta3 L w^3 / 6).

    Returns
    -------
    numpy.ndarray
        Complex H_IM, same shape as ``f_hz``: (cos(theta) - alpha sin(theta)) exp(-j beta3 L w^3 / 6), so
        |H_IM| = |cos(theta) - alpha sin(theta)|. H_IM(0) = 1.

    Notes
    -----
    With theta = pi lambda^2 D L f^2 / c, H_IM = sqrt(1 + alpha^2) cos(theta + arctan(alpha)): Wang and
    Petermann (J. Lightwave Technol. 10(1), 1992) and Devaux, Sorel and Kerdiles (J. Lightwave Technol.
    11(12), 1993), without the adiabatic-chirp term. Derivation in this package's convention: the
    envelope sqrt(P_0)(1 + (m / 2)(1 + j alpha) cos(W t)) has both sidebands turned by exp(-j beta2 L W^2 / 2)
    = exp(j theta), and the detected tone is Re{(1 + j alpha) exp(j theta)} = cos(theta) - alpha sin(theta).

    See Also
    --------
    dispersion_notch_frequencies_hz, apply_fiber

    Examples
    --------
    >>> f1 = float(dispersion_notch_frequencies_hz(1, 10e3, 1271e-9, dispersion_ps_per_nm_km=-3.96)[0])
    >>> h = dispersion_intensity_response([0.0, f1], 10e3, 1271e-9, dispersion_ps_per_nm_km=-3.96)
    >>> (np.round(h.real, 12) + 0.0).tolist()
    [1.0, 0.0]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    lam = float(wavelength_m)
    d = float(dispersion_ps_per_nm_km) * PS_PER_NM_KM
    length = float(length_m)
    theta = np.pi * lam**2 * d * length * f_hz**2 / SPEED_OF_LIGHT_M_S
    b3 = dispersion_to_beta(dispersion_ps_per_nm_km, lam, slope_ps_per_nm2_km).beta3_s3_per_m
    w = 2.0 * np.pi * f_hz
    alpha = float(chirp_alpha)
    return (np.cos(theta) - alpha * np.sin(theta)) * np.exp(-1j * b3 / 6.0 * length * w**3)


def dispersion_notch_frequencies_hz(n_notches, length_m, wavelength_m, *, dispersion_ps_per_nm_km, chirp_alpha=0.0):
    """Frequencies of the first notches of :func:`dispersion_intensity_response`.

    f_k = sqrt((k + 1/2 - sign(D) arctan(alpha) / pi) c / (lambda^2 |D| L)), k = 0, 1, ...; without chirp,
    sqrt((k + 1/2) c / (lambda^2 |D| L)).

    Parameters
    ----------
    n_notches : int
        How many notches, lowest first.
    length_m : float
        Fiber length in m, more than 0.
    wavelength_m : float
        Carrier wavelength in m.
    dispersion_ps_per_nm_km : float
        D at the carrier in ps/(nm km); 0 gives no notch (``inf``).
    chirp_alpha : float, default 0
        Transient chirp factor (sign as in :mod:`linkelf.core.signal.optical.field`). With D > 0, alpha > 0 moves the
        notches down; with D < 0, up.

    Returns
    -------
    numpy.ndarray
        The notch frequencies in Hz, shape (n_notches,).

    Examples
    --------
    >>> f = dispersion_notch_frequencies_hz(2, 10e3, 1271e-9, dispersion_ps_per_nm_km=-3.96)
    >>> np.round(f / 1e9, 1).tolist()                                 # GHz
    [48.4, 83.8]
    >>> round(float(dispersion_notch_frequencies_hz(1, 10e3, 1550e-9, dispersion_ps_per_nm_km=17.0)[0]) / 1e9, 1)
    19.2
    """
    if not float(length_m) > 0:
        raise ValueError("length_m must be more than 0")
    d = float(dispersion_ps_per_nm_km)
    k = np.arange(int(n_notches), dtype=float)
    if d == 0.0:
        return np.full(k.shape, np.inf)
    scale = SPEED_OF_LIGHT_M_S / (float(wavelength_m) ** 2 * abs(d) * PS_PER_NM_KM * float(length_m))
    return np.sqrt((k + 0.5 - np.sign(d) * np.arctan(float(chirp_alpha)) / np.pi) * scale)
