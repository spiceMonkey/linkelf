"""Polarization: Jones matrices of a rotation and of a length of polarization-maintaining (PM) fiber.

A field with two polarization components is a Jones vector (E_x, E_y) of complex envelopes in sqrt(W) (convention:
:mod:`linkelf.core.signal.optical.field`); a lossless part acts on it by a unitary 2x2 Jones matrix, and the power is
|E_x|^2 + |E_y|^2 (R. C. Jones, "A new calculus for the treatment of optical systems", J. Opt. Soc. Am. 31(7), 1941).

**PM fiber** (:func:`pm_fiber_jones`). A PM fiber guides two linear modes along its slow and fast axes, with different
phase and group velocities. Light launched linearly polarized at an angle theta to the slow axis splits into cos(theta)
and sin(theta) of the field on the two axes; along the fiber the axes' phases part by the birefringent phase delta
(beta_slow - beta_fast) L, many radians and drifting with temperature, and their envelopes by the differential group
delay; stresses and splices couple a little power between the axes, which the fiber's polarization extinction ratio
(PER) states: the light launched on one axis leaves with P_other / P_own = 10^(-PER / 10). Lumped at the output, that
coupling is a rotation by the angle whose squared sine is the fraction f = 1 / (1 + 10^(PER / 10)) of the power. With
the h-parameter h of a fiber, the power ratio after a length L is tanh(h L) (:func:`pm_crosstalk_fraction`; the
coupled-power theory of polarization-maintaining fibers, I. P. Kaminow, "Polarization in optical fibers", IEEE J.
Quantum Electron. 17(1), 1981).

So the Jones matrix from the launch frame (x the polarization the light arrives in) to the fiber's axes at its output
(first component the slow axis, which the next polarization-selective part is aligned to) is

    J(f) = 10^(-loss / 20) C(f_x) diag(exp(-j (delta + 2 pi f tau_d)), 1) R(-theta),

R a rotation, C the coupling rotation, tau_d the slow axis's delay behind the fast one. Before a part that takes the
first component only (a TE modulator), the power it receives, from light that arrives in x, is
|sqrt(1 - f) cos(theta) exp(-j delta) + sqrt(f) sin(theta)|^2: over delta it wanders between
(sqrt(1 - f) cos theta -+ sqrt(f) sin theta)^2 (:func:`pm_fiber_power_bounds`), where a plain loss of the PER says
1 - f. At 20 dB and 10 degrees this is -0.02 to -0.33 dB against -0.04 dB (the PmFiber row).
"""

from __future__ import annotations

import numpy as np

__all__ = ["rotation_jones", "pm_crosstalk_fraction", "pm_fiber_jones", "pm_fiber_power_bounds"]


def rotation_jones(angle_rad):
    """The Jones matrix that rotates a polarization by ``angle_rad``: [[cos, -sin], [sin, cos]].

    Parameters
    ----------
    angle_rad : array_like
        Angle in rad, any shape.

    Returns
    -------
    numpy.ndarray
        Shape (..., 2, 2), real.

    Examples
    --------
    >>> np.round(rotation_jones(np.pi / 2) @ [1.0, 0.0], 12).tolist()             # x into y
    [0.0, 1.0]
    """
    a = np.asarray(angle_rad, dtype=float)
    c, s = np.cos(a), np.sin(a)
    return np.stack([np.stack([c, -s], axis=-1), np.stack([s, c], axis=-1)], axis=-2)


def pm_crosstalk_fraction(*, extinction_ratio_db=None, coupling_per_m=None, length_m=None):
    """The fraction f of the power a PM fiber moves to the other axis, from its PER or its h-parameter.

    Parameters
    ----------
    extinction_ratio_db : float, optional
        Polarization extinction ratio, P_own / P_other in dB, more than 0 (``inf``: none).
    coupling_per_m : float, optional
        The h-parameter in 1/m, with ``length_m``: P_other / P_own = tanh(h L).
    length_m : float, optional

    Returns
    -------
    float
        f = ratio / (1 + ratio), ratio = P_other / P_own.

    Examples
    --------
    >>> round(pm_crosstalk_fraction(extinction_ratio_db=20.0), 9), round(pm_crosstalk_fraction(coupling_per_m=1e-5, length_m=100.0), 9)
    (0.00990099, 0.000999001)
    """
    if (extinction_ratio_db is None) == (coupling_per_m is None):
        raise ValueError("give extinction_ratio_db or coupling_per_m (with length_m), one of them")
    if extinction_ratio_db is not None:
        er = float(extinction_ratio_db)
        if not er > 0:
            raise ValueError("extinction_ratio_db must be more than 0")
        ratio = 0.0 if np.isinf(er) else 10.0 ** (-er / 10.0)
    else:
        if length_m is None or coupling_per_m < 0 or length_m < 0:
            raise ValueError("coupling_per_m and length_m are 0 or more, and given together")
        ratio = float(np.tanh(float(coupling_per_m) * float(length_m)))
    return float(ratio / (1.0 + ratio))


def pm_fiber_jones(f_hz=0.0, *, launch_angle_rad=0.0, crosstalk_fraction=0.0, birefringent_phase_rad=0.0,
                   differential_delay_s=0.0, loss_db=0.0):
    """Jones matrix of a PM fiber, from the launch frame to the fiber's axes at its output.

    Parameters
    ----------
    f_hz : array_like, default 0
        Offsets from the carrier in Hz, any shape; the differential group delay makes the matrix depend on them.
    launch_angle_rad : float, default 0
        theta, the angle of the launch frame's x to the slow axis.
    crosstalk_fraction : float, default 0
        f, in [0, 1] (:func:`pm_crosstalk_fraction`).
    birefringent_phase_rad : float, default 0
        delta, the slow axis's phase behind the fast axis's at the carrier.
    differential_delay_s : float, default 0
        tau_d, the slow axis's group delay behind the fast axis's.
    loss_db : float, default 0
        The same power loss on both axes.

    Returns
    -------
    numpy.ndarray
        Shape (..., 2, 2), complex: rows are (slow, fast) at the output, columns (x, y) of the launch.

    Examples
    --------
    >>> j = pm_fiber_jones(launch_angle_rad=np.deg2rad(10.0), crosstalk_fraction=0.01, birefringent_phase_rad=np.pi)
    >>> round(float(abs(j[0, 0]) ** 2), 6), bool(np.allclose(j.conj().T @ j, np.eye(2)))      # lossless: unitary
    (0.926419, True)
    """
    f = float(crosstalk_fraction)
    if not 0.0 <= f <= 1.0:
        raise ValueError("crosstalk_fraction is in [0, 1]")
    nu = np.asarray(f_hz, dtype=float)
    phase = np.exp(-1j * (float(birefringent_phase_rad) + 2.0 * np.pi * nu * float(differential_delay_s)))
    axes = np.zeros((*nu.shape, 2, 2), dtype=complex)
    axes[..., 0, 0] = phase
    axes[..., 1, 1] = 1.0
    couple = rotation_jones(np.arcsin(np.sqrt(f)))
    return 10.0 ** (-float(loss_db) / 20.0) * (couple @ axes @ rotation_jones(-float(launch_angle_rad)))


def pm_fiber_power_bounds(launch_angle_rad, crosstalk_fraction):
    """The least and the most power a PM fiber's slow axis delivers, over the birefringent phase, as fractions of the input.

    Light that arrives polarized in x at ``launch_angle_rad`` to the slow axis, a lossless fiber that moves the fraction
    ``crosstalk_fraction`` of the power between axes: the slow axis's power at the output is
    |sqrt(1 - f) cos(theta) exp(-j delta) + sqrt(f) sin(theta)|^2, between (sqrt(1 - f) |cos theta| -+ sqrt(f) |sin theta|)^2.

    Parameters
    ----------
    launch_angle_rad : array_like
    crosstalk_fraction : float

    Returns
    -------
    tuple of numpy.ndarray
        (least, most).

    Examples
    --------
    >>> lo, hi = pm_fiber_power_bounds(np.deg2rad(10.0), 1 / 101)                         # 20 dB, 10 degrees
    >>> round(float(10 * np.log10(hi)), 4), round(float(10 * np.log10(lo)), 4)
    (-0.0244, -0.3307)
    """
    f = float(crosstalk_fraction)
    if not 0.0 <= f <= 1.0:
        raise ValueError("crosstalk_fraction is in [0, 1]")
    a = np.sqrt(1.0 - f) * np.abs(np.cos(launch_angle_rad))
    b = np.sqrt(f) * np.abs(np.sin(launch_angle_rad))
    return (a - b) ** 2, (a + b) ** 2
