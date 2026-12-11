"""Reflections and multipath interference (MPI): a delayed copy of the field.

Two reflections along a link, with power reflectances R_1 and R_2 (connectors, splices, the
transmitter's and receiver's facets), send part of the light back and then forward again: the receiver
gets the field plus a copy delayed by the round trip tau between them and attenuated to sqrt(R_1 R_2)
in field,

    E_out(t) = E(t) + sqrt(R_1 R_2) E(t - tau) exp(j theta)

(:func:`reflection_pair`; convention: :mod:`linkelf.core.signal.optical.field`). The delayed copy carries the laser
phase of tau earlier, so the beat 2 sqrt(R_1 R_2) Re{E(t) E*(t - tau) exp(-j theta)} in the detected power
converts phase noise into intensity noise. The loss of the main path through the two reflections,
(1 - R_1)(1 - R_2), is left out (0.01 dB at -26 dB each).

In the incoherent regime, tau much longer than the laser's coherence time
(:func:`linkelf.core.noise.optical.laser.coherence_time_s`), the phase difference is uniform over the circle, the beat
has zero mean and its variance is

    sigma^2 = 2 R_1 R_2 P_s P_d,

P_s the power of the signal and P_d that of the delayed light (both P for a CW laser), aligned
polarizations, the worst case. Its spectrum is a Lorentzian of full width 2 Delta_nu, so a receiver of
bandwidth B sees the fraction (2 / pi) arctan(B / Delta_nu) of it (:func:`~linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2`;
J. L. Gimlett and N. K. Cheung, J. Lightwave Technol. 7(6), 1989, on phase-to-intensity noise conversion
by multiple reflections in DFB laser systems; Agrawal, *Fiber-Optic Communication Systems*, 4th ed., the
power-penalty section on reflection feedback and noise).

For any delay the beat of a CW laser is 2 sqrt(R_1 R_2 P_s P_d) cos(theta + d), d the laser's phase change over tau,
Gaussian with variance s^2 = 2 pi Delta_nu tau, and its variance is (:func:`~linkelf.core.noise.optical.mpi.mpi_beat_variance_w2`)

    4 R_1 R_2 P_s P_d [(1 + cos(2 theta) exp(-2 s^2)) / 2 - cos^2(theta) exp(-s^2)],

which is the incoherent value at s^2 >> 1 and falls to nothing in the coherent regime, where the beat is the offset
2 sqrt(R_1 R_2 P_s P_d) cos(theta) exp(-s^2 / 2) on average.

Records are circular (:func:`linkelf.core.signal.optical.field.delay_field`): a delayed copy wraps around from the end
of the record, so a record should be one period of a periodic signal, or much longer than tau.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S, delay_field

__all__ = ["round_trip_delay_s", "reflection_pair"]


def round_trip_delay_s(length_m, group_index):
    """Round-trip delay between two reflections a fiber length apart: tau = 2 n_g L / c.

    Parameters
    ----------
    length_m : array_like
        Fiber length between the reflections in m.
    group_index : float
        Group index n_g of the fiber (about 1.47 for a standard single-mode fiber; take it from the
        fiber's data sheet).

    Returns
    -------
    numpy.ndarray or float
        tau in s.

    Examples
    --------
    >>> round(float(round_trip_delay_s(1.0, 1.4677)) * 1e9, 4)            # ns per metre
    9.7914
    """
    return 2.0 * float(group_index) * np.asarray(length_m, dtype=float) / SPEED_OF_LIGHT_M_S


def reflection_pair(field, fs_hz, *, reflectance1_db, reflectance2_db, delay_s, phase_rad=0.0):
    """Add the doubly reflected copy of a field: E(t) + sqrt(R_1 R_2) E(t - tau) exp(j theta).

    Parameters
    ----------
    field : array_like
        Complex envelope in sqrt(W), last axis time (circular: see the module notes).
    fs_hz : float
        Sample rate in Hz.
    reflectance1_db, reflectance2_db : float
        Power reflectances R_1 and R_2 in dB (negative, e.g. -26 for a connector), 10 log10(R).
    delay_s : float
        Round-trip delay tau in s, any value, a fraction of a sample included
        (:func:`round_trip_delay_s`).
    phase_rad : float, default 0
        Phase theta of the round trip, from the reflections and the carrier's propagation.

    Returns
    -------
    numpy.ndarray
        The field with the reflected copy, complex, same shape as ``field``.

    See Also
    --------
    linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2, linkelf.core.signal.optical.field.delay_field

    Examples
    --------
    >>> e = reflection_pair(np.full(8, np.sqrt(1e-3), dtype=complex), 1e9, reflectance1_db=-20.0,
    ...                     reflectance2_db=-20.0, delay_s=2e-9)
    >>> round(float(np.abs(e[0]) ** 2) * 1e3, 8)                    # (1 + 0.01)^2 mW, in phase
    1.0201
    """
    r = 10.0 ** ((float(reflectance1_db) + float(reflectance2_db)) / 20.0)
    field = np.asarray(field, dtype=complex)
    return field + r * np.exp(1j * float(phase_rad)) * delay_field(field, fs_hz, delay_s)
