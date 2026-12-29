"""The excess intensity noise of spontaneous light: thermal light of very many modes.

One mode of thermal light, one polarization in one coherence area, beats with itself: its intensity's autocovariance over its mean squared is |g(tau)|^2, g the degree of
coherence, the Fourier transform of the normalized spectrum s(nu) (J. W. Goodman, *Statistical Optics*, Wiley 1985, chapter 6). So its relative intensity noise, one-sided, is flat over
any detector's band at 2 Int s(nu)^2 d nu, which is (2 / dnu) sqrt(2 ln 2 / pi) for a Gaussian spectrum of full width dnu; and M modes that beat only with themselves divide it by M
(:func:`thermal_light_rin`). A wide source in a wide cone has M = 2 pi A NA^2 / lambda^2 of them, both polarizations counted (:func:`light_modes`). For a light-emitting diode that is far below
its shot noise, which is the photodiode's to add (:mod:`linkelf.core.noise.optical.shot`).
"""

from __future__ import annotations

import math

from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["light_modes", "thermal_light_rin"]


def light_modes(area_m2: float, numerical_aperture: float, wavelength_m: float) -> float:
    """The modes a source of an area fills in a cone, both polarizations, at least 1.

    Examples
    --------
    >>> import math
    >>> round(light_modes(math.pi * 5e-6 ** 2, 0.5, 425e-9))                # a 10 um disc, 30 degrees of half angle
    683
    """
    if not (area_m2 > 0 and 0 < numerical_aperture and wavelength_m > 0):
        raise ValueError("an area, a numerical aperture and a wavelength are above 0")
    return max(2 * math.pi * area_m2 * (numerical_aperture / wavelength_m) ** 2, 1.0)


def thermal_light_rin(width_m: float, wavelength_m: float, modes: float = 1.0) -> float:
    """The one-sided relative intensity noise of thermal light with a Gaussian spectrum of full width ``width_m`` in wavelength, 1/Hz.

    Examples
    --------
    >>> import math
    >>> [round(10 * math.log10(thermal_light_rin(20e-9, 425e-9, m)), 1) for m in (1, 683)]          # dB/Hz
    [-134.0, -162.3]
    """
    if not (width_m > 0 and wavelength_m > 0 and modes >= 1):
        raise ValueError("a spectrum's width and a wavelength are above 0, and the modes 1 or more")
    dnu = SPEED_OF_LIGHT_M_S * width_m / wavelength_m ** 2
    return 2 / dnu * math.sqrt(2 * math.log(2) / math.pi) / modes
