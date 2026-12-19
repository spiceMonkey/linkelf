"""Polarization mode dispersion (PMD) of a single-mode fiber: its vectors, Jones matrix, statistics and FIR.

A fiber that is not perfectly round carries two polarizations at slightly different group velocities, about axes that wander along its
length. To first order in frequency the whole fiber acts as one delay between two orthogonal *principal states of polarization*: the
**differential group delay** (DGD), DeltaTau (C. D. Poole and R. E. Wagner, "Phenomenological approach to polarisation dispersion in long
single-mode fibres", Electron. Lett. 22(19), 1986). Delay and slow state together are the **PMD vector**, of length DeltaTau along the slow
state's Stokes vector s (J. P. Gordon and H. Kogelnik, "PMD fundamentals: polarization mode dispersion in optical fibers", Proc. Natl. Acad.
Sci. 97(9), 2000).

**The Jones matrix** of one vector (:func:`pmd_jones`), the mean delay taken out, at an offset f from the carrier, omega = 2 pi f:

    J(f) = exp(-j (omega DeltaTau / 2) s . sigma) = cos(omega DeltaTau / 2) I - j sin(omega DeltaTau / 2) s . sigma,

sigma the Pauli matrices in Stokes order, so that s = (1, 0, 0) is light polarized along x, (0, 1, 0) along 45 degrees and (0, 0, 1)
circular: the slow state is delayed by DeltaTau / 2 and the fast one advanced by as much. Several vectors are the fiber's sections, one
after the other: J = J_N ... J_1. At the carrier J is the identity: the static rotation of a fiber's birefringence is left out of these
matrices.

**What a detector sees.** The two states are orthogonal, so their powers add without interfering. Light of power P(t), a share g of it in
the slow state, is detected as

    P_out(t) = g P(t - DeltaTau / 2) + (1 - g) P(t + DeltaTau / 2),

whose response is |H(f)|^2 = 1 - 4 g (1 - g) sin^2(pi f DeltaTau) (:func:`dgd_intensity_response`): worst at g = 1/2, where
|H| = |cos(pi f DeltaTau)|, a null at f = 1 / (2 DeltaTau).

**Statistics.** Over time and over fibers a long fiber's vector is the sum of many small ones in random directions: three independent
Gaussian components, so its length is Maxwellian (:func:`dgd_density`, :func:`dgd_exceedance`), of mean
DeltaTau_mean = D_PMD sqrt(L) (:func:`mean_dgd_s`), D_PMD the PMD coefficient in ps per root km. The DGD is above 3 times its mean with
probability 4.2e-5. :func:`draw_pmd_vectors` draws a fiber: one vector, or sections whose vectors add up to the same law at the carrier and
whose principal states then change with frequency (higher-order PMD).
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import erfc

__all__ = ["mean_dgd_s", "dgd_density", "dgd_exceedance", "linear_pmd_vector", "draw_pmd_vectors", "pmd_jones", "dgd_from_jones",
           "dgd_intensity_response", "pmd_fir", "PmdFir"]

#: samples of each taper of :func:`pmd_fir`, and the flat samples kept past its longest delay
_TAPER, _MARGIN = 48, 16


class PmdFir(tuple):
    """What :func:`pmd_fir` gives: ``(taps, delay_samples)``, the taps of shape (2, 2, n): output component, input component, sample."""

    __slots__ = ()

    def __new__(cls, taps, delay_samples):
        return super().__new__(cls, (taps, int(delay_samples)))

    taps = property(lambda self: self[0])
    delay_samples = property(lambda self: self[1])


def mean_dgd_s(pmd_ps_per_sqrt_km, length_m) -> float:
    """The mean DGD, in s, of a length of fiber: D_PMD sqrt(L).

    Parameters
    ----------
    pmd_ps_per_sqrt_km : float
        The PMD coefficient D_PMD, ps per root km.
    length_m : float

    Examples
    --------
    >>> round(mean_dgd_s(0.2, 10e3) * 1e12, 4)                            # 10 km at 0.2 ps per root km
    0.6325
    """
    if not (pmd_ps_per_sqrt_km >= 0 and length_m >= 0):
        raise ValueError("a PMD coefficient and a length are 0 or more")
    return float(pmd_ps_per_sqrt_km) * 1e-12 * math.sqrt(float(length_m) / 1e3)


def dgd_density(dgd_s, mean_s):
    """The Maxwellian density of the DGD, per s: (32 / (pi^2 m)) (x / m)^2 exp(-4 x^2 / (pi m^2)), m the mean.

    Examples
    --------
    >>> x = np.linspace(0, 6e-12, 6001)
    >>> round(float(np.sum(dgd_density(x, 1e-12)) * 1e-15), 9), round(float(np.sum(x * dgd_density(x, 1e-12)) * 1e-15) * 1e12, 9)
    (1.0, 1.0)
    """
    x = np.asarray(dgd_s, dtype=float) / float(mean_s)
    return np.where(x >= 0, 32.0 / math.pi ** 2 * x ** 2 * np.exp(-4.0 * x ** 2 / math.pi), 0.0) / float(mean_s)


def dgd_exceedance(dgd_s, mean_s):
    """The probability that the DGD is above ``dgd_s``, its mean ``mean_s``: erfc(a) + (2 / sqrt(pi)) a exp(-a^2), a = 2 x / (sqrt(pi) m).

    Examples
    --------
    >>> [f"{dgd_exceedance(k, 1.0):.1e}" for k in (3.0, 3.4, 3.8)]
    ['4.2e-05', '1.8e-06', '5.1e-08']
    """
    a = 2.0 * np.maximum(np.asarray(dgd_s, dtype=float), 0.0) / (math.sqrt(math.pi) * float(mean_s))
    return erfc(a) + 2.0 / math.sqrt(math.pi) * a * np.exp(-a * a)


def linear_pmd_vector(dgd_s, slow_axis_rad) -> np.ndarray:
    """The PMD vector, shape (1, 3), of a DGD between linear principal states, the slow one at an angle to x: DGD (cos 2a, sin 2a, 0).

    Light polarized along x puts the share cos^2 a of its power in the slow state: a half at 45 degrees, the worst case.

    Examples
    --------
    >>> np.round(linear_pmd_vector(1.0, np.pi / 4), 12).tolist()
    [[0.0, 1.0, 0.0]]
    """
    if not dgd_s >= 0:
        raise ValueError("a DGD is 0 or more")
    two = 2.0 * float(slow_axis_rad)
    return float(dgd_s) * np.array([[math.cos(two), math.sin(two), 0.0]])


def draw_pmd_vectors(mean_s, rng, n_sections=1) -> np.ndarray:
    """A fiber's PMD vectors, drawn: ``n_sections`` of them, each of three independent Gaussian components.

    Each component's standard deviation is m sqrt(pi / (8 N)), m the mean DGD, so the DGD of the N sections together is Maxwellian of mean
    m at the carrier, whatever N. One section is first-order PMD; with more, the DGD and its states change over frequency.

    Parameters
    ----------
    mean_s : float
        The mean DGD.
    rng : numpy.random.Generator
    n_sections : int, default 1

    Returns
    -------
    numpy.ndarray
        Shape (n_sections, 3), s, the first section the light meets first.
    """
    n = int(n_sections)
    if n < 1 or not mean_s >= 0:
        raise ValueError("a fiber has one section or more, and a mean DGD of 0 or more")
    return rng.normal(size=(n, 3)) * float(mean_s) * math.sqrt(math.pi / (8.0 * n))


def pmd_jones(f_hz, vectors_s) -> np.ndarray:
    """The Jones matrix of PMD vectors, one section after the other (the module notes).

    Parameters
    ----------
    f_hz : array_like
        Offsets from the carrier, any shape.
    vectors_s : array_like
        Shape (N, 3) or (3,): each section's vector in Stokes space, s, pointing at its slow state: s_1 is x, s_2 (x + y) / sqrt(2), s_3 (x + j y) /
        sqrt(2).

    Returns
    -------
    numpy.ndarray
        Shape (..., 2, 2), complex, unitary: rows the output's (x, y), columns the input's.

    Examples
    --------
    >>> j = pmd_jones(0.25, [1.0, 0.0, 0.0])                              # a quarter turn between x and y, half on each
    >>> np.round(np.angle(np.diag(j), deg=True), 9).tolist()
    [-45.0, 45.0]
    """
    f = np.asarray(f_hz, dtype=float)
    out = np.broadcast_to(np.eye(2, dtype=complex), (*f.shape, 2, 2)).copy()
    for v in np.atleast_2d(np.asarray(vectors_s, dtype=float)):
        tau = float(np.linalg.norm(v))
        if tau == 0.0:
            continue
        s1, s2, s3 = v / tau
        c, s = np.cos(np.pi * f * tau), np.sin(np.pi * f * tau)
        j = np.empty((*f.shape, 2, 2), dtype=complex)
        j[..., 0, 0], j[..., 0, 1] = c - 1j * s * s1, -1j * s * (s2 - 1j * s3)
        j[..., 1, 0], j[..., 1, 1] = -1j * s * (s2 + 1j * s3), c + 1j * s * s1
        out = j @ out
    return out


def dgd_from_jones(jones_low, jones_high, step_hz):
    """The DGD from the Jones matrices at two frequencies ``step_hz`` apart, by their eigenanalysis: |arg(r1 / r2)| / (2 pi step), r1 and r2
    the eigenvalues of J(f + step) J(f)^-1 (B. L. Heffner, "Automated measurement of polarization mode dispersion using Jones matrix
    eigenanalysis", IEEE Photon. Technol. Lett. 4(9), 1992). The step must keep the turn below half a cycle.

    Examples
    --------
    >>> v = [[1e-12, 0, 0], [0, 1e-12, 0]]                                # two sections at right angles
    >>> round(float(dgd_from_jones(pmd_jones(0.0, v), pmd_jones(1e9, v), 1e9)) * 1e12, 4)
    1.4142
    """
    r = np.linalg.eigvals(np.asarray(jones_high) @ np.linalg.inv(np.asarray(jones_low)))
    return np.abs(np.angle(r[..., 0] / r[..., 1])) / (2.0 * np.pi * float(step_hz))


def dgd_intensity_response(f_hz, dgd_s, slow_share=0.5):
    """The response of the detected power to first-order PMD, the mean delay taken out: g exp(-j pi f DGD) + (1 - g) exp(j pi f DGD).

    Examples
    --------
    >>> round(float(abs(dgd_intensity_response(26.5625e9, 2.24e-12))), 4)          # 2.24 ps at the Nyquist of 53.125 GBd
    0.9826
    """
    g = float(slow_share)
    if not 0.0 <= g <= 1.0:
        raise ValueError("slow_share is in [0, 1]")
    turn = np.exp(-1j * np.pi * np.asarray(f_hz, dtype=float) * float(dgd_s))
    return g * turn + (1.0 - g) * np.conj(turn)


def pmd_fir(fs_hz, vectors_s, reach_s) -> PmdFir:
    """The four FIRs of a fiber's PMD on a sample grid.

    The impulse response of :func:`pmd_jones`, from its inverse transform on a grid eight times the FIR's length, kept whole out to
    ``reach_s`` and 16 samples either side of the centre and brought to 0 over 48 more by a raised cosine; the centre taps then take what
    the taps' sums are short of J(0), the identity. The delays lie within the flat part, so the FIR holds J within about 1.5e-5 to
    a quarter of the sample rate and 3e-4 to 0.4 of it.

    Parameters
    ----------
    fs_hz : float
    vectors_s : array_like
        Shape (N, 3).
    reach_s : float
        The longest delay either side of the mean to keep whole: half the DGD for one section.

    Returns
    -------
    PmdFir
        ``taps`` of shape (2, 2, n) and ``delay_samples``, the centre, (n - 1) / 2.
    """
    if not reach_s >= 0:
        raise ValueError("reach_s is 0 or more")
    flat = int(math.ceil(float(reach_s) * float(fs_hz))) + _MARGIN
    half = flat + _TAPER
    n = 1 << int(math.ceil(math.log2(8 * (2 * half + 1))))
    h = np.fft.ifft(np.moveaxis(pmd_jones(np.fft.fftfreq(n, 1.0 / float(fs_hz)), vectors_s), 0, -1), axis=-1)
    k = np.arange(-half, half + 1)
    over = np.clip((np.abs(k) - flat) / (_TAPER + 1.0), 0.0, 1.0)
    taps = h[..., k % n] * 0.5 * (1.0 + np.cos(np.pi * over))
    taps[..., half] += np.eye(2) - taps.sum(axis=-1)
    return PmdFir(taps, half)
