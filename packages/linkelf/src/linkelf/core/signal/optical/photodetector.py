"""Photodetection: the square law with responsivity and dark current.

A PIN photodiode turns the optical power |E|^2 into the current i = R |E|^2 + I_d, R the responsivity in
A/W and I_d the dark current (:func:`photocurrent_a`). The responsivity of a diode of quantum efficiency
eta is R = eta q lambda / (h c) (:func:`quantum_responsivity_a_per_w`). Both carry shot noise, the
granularity of the charge: a white current noise of one-sided density 2 q i, i the total current through
the junction, photocurrent and dark current together (:func:`~linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz`; Agrawal,
*Fiber-Optic Communication Systems*, 4th ed., chapter 4, "Receiver noise").

Shot noise follows the signal, so a modulated current has a different noise on each level. In the time
domain it is realized sample by sample from the instantaneous noiseless current (:func:`~linkelf.core.noise.optical.shot.shot_noise_a`):
a Gaussian of variance 2 q i (fs / 2) = q i fs, the density integrated over the band of the samples. The
Gaussian form holds when a sample holds many electrons, i / (q fs) >> 1 (about 1.6e4 electrons at 1 mA and
400 GS/s).

The photodiode's bandwidth (RC and transit-time poles) is an ordinary filter on the current
(:mod:`linkelf.core.operators.filters`); the TIA's noise is declared on the TIA.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C, SPEED_OF_LIGHT_M_S, field_power_w

__all__ = ["quantum_responsivity_a_per_w", "photocurrent_a", "PLANCK_J_S"]


def quantum_responsivity_a_per_w(quantum_efficiency, wavelength_m):
    """Responsivity of a photodiode from its quantum efficiency: R = eta q lambda / (h c).

    Parameters
    ----------
    quantum_efficiency : array_like
        eta, electrons per photon, in [0, 1].
    wavelength_m : array_like
        Wavelength in m.

    Returns
    -------
    numpy.ndarray or float
        R in A/W.

    Examples
    --------
    >>> round(float(quantum_responsivity_a_per_w(1.0, 1310e-9)), 4)
    1.0566
    """
    eta = np.asarray(quantum_efficiency, dtype=float)
    if np.any((eta < 0) | (eta > 1)):
        raise ValueError("quantum_efficiency lies in [0, 1]")
    return eta * ELEMENTARY_CHARGE_C * np.asarray(wavelength_m, dtype=float) / (PLANCK_J_S * SPEED_OF_LIGHT_M_S)


def photocurrent_a(field, responsivity_a_per_w, *, dark_current_a=0.0):
    """Square-law detection: the mean current i = R |E|^2 + I_d.

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W), any shape.
    responsivity_a_per_w : float
        R in A/W.
    dark_current_a : float, default 0
        I_d in A.

    Returns
    -------
    numpy.ndarray
        The noiseless current in A, same shape as ``field``: the total that carries shot noise.

    See Also
    --------
    linkelf.core.noise.optical.shot.shot_noise_density_a2_per_hz, linkelf.core.noise.optical.shot.shot_noise_a

    Examples
    --------
    >>> round(float(photocurrent_a(np.sqrt(1e-3) * np.exp(0.3j), 0.8, dark_current_a=1e-8)), 12)
    0.00080001
    """
    return float(responsivity_a_per_w) * field_power_w(field) + float(dark_current_a)


#: Planck constant, J s (exact in the SI since 2019)
PLANCK_J_S = 6.626_070_15e-34
