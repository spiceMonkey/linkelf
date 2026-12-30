"""A VCSEL's own intensity noise: the Langevin forces on its carriers and photons, and the RIN they give in closed form.

Every process that moves a carrier or a photon does it one at a time and at random, so each is a Poisson process whose noise is white with a
two-sided density equal to its mean rate (L. A. Coldren, S. W. Corzine, M. L. Masanovic, *Diode Lasers and Photonic Integrated Circuits*,
2nd ed., Wiley 2012, chapter 5 and appendix 13; per process for a VCSEL's circuit: A. Grabowski, J. Gustavsson, A. Larsson, "Large-signal equivalent
circuit for datacom VCSELs - including intensity noise", J. Lightwave Technol. 2022, DOI 10.1109/JLT.2022.3200905). A process that takes a carrier
and gives a photon drives both at once with opposite signs, so the two forces are correlated (:func:`langevin_covariance`):

    D_NN = recombination + emission + absorption,   D_SS = emission + absorption + photon loss,   D_NS = -(emission + absorption),

the stimulated emission and absorption n_sp G S and (n_sp - 1) G S, whose difference is the net gain, and the spontaneous light that lands in the
mode counted with the emission. The drive's own current is quiet: what noise it has is the driver's.

About a bias the laser is linear, dy/dt = J y + F, and its light P = c y has the two-sided density c (j w - J)^-1 D (j w - J)^-H c^T, so
RIN(f) = 2 S_P(f) / P^2, one-sided, as :mod:`linkelf.core.noise.optical.laser` takes a RIN (:func:`rin_from_linear`). That is the noise of the light in the
cavity.

**The light that leaves** is not a copy of it. Photons leave at the rate Phi = k S + f, k the mirror's share of 1 / tau_p and f the random part of the leaving, white with the
two-sided density k S; and each photon that leaves is one lost from the cavity, so -f is among the forces on S. With X(f) = [(j w - J)^-1]_SS, the photons' response to a force on them,

    S_Phi = k^2 S_SS + k S - 2 k^2 S Re X,        RIN_out = RIN_cavity + 2 / (k S) - 4 Re X / S.

2 / (k S) = 2 h nu / P is shot noise (:func:`shot_rin`), which a detector's own accounting adds and a measurement takes off, so a quoted RIN is RIN_cavity - 4 Re X / S (:func:`leaving_light`), whatever
the mirror's share. It is below the cavity's, by several dB where the laser is bright, and can be below 0 where the light is quieter than shot noise (Y. Yamamoto, S. Machida, O. Nilsson, "Amplitude squeezing in a pump-noise-suppressed
laser oscillator", Phys. Rev. A 34(5), 1986). The shot noise of detecting the light is the photodiode's (:mod:`linkelf.core.noise.optical.shot`).
"""

from __future__ import annotations

import numpy as np

from linkelf.core import constants

__all__ = ["langevin_covariance", "rin_from_linear", "leaving_light", "shot_rin", "resistor_current_density"]


def langevin_covariance(recombination_per_s, stimulated_per_s, stimulated_sum_per_s, loss_per_s, spontaneous_per_s=0.0) -> np.ndarray:
    """The two-sided densities of the forces on the carriers and the photons, a 2 x 2 matrix in 1/s.

    Parameters
    ----------
    recombination_per_s : float
        Every carrier lost without a photon of the mode or with a spontaneous one, 1/s.
    stimulated_per_s : float
        The net stimulated rate, emission less absorption, G S.
    stimulated_sum_per_s : float
        Emission plus absorption, (2 n_sp - 1) G S; at least the size of the net rate.
    loss_per_s : float
        Photons lost from the cavity, S / tau_p.
    spontaneous_per_s : float, default 0
        Spontaneous photons into the mode, 1/s.

    Returns
    -------
    numpy.ndarray
        [[D_NN, D_NS], [D_NS, D_SS]].

    Raises
    ------
    ValueError
        A negative rate, or a sum below the net rate's size.

    Examples
    --------
    >>> langevin_covariance(1.0, 4.0, 6.0, 4.5, 0.5).tolist()
    [[7.5, -6.5], [-6.5, 11.0]]
    """
    if min(recombination_per_s, loss_per_s, spontaneous_per_s) < 0 or stimulated_sum_per_s < abs(stimulated_per_s) * (1 - 1e-9):
        raise ValueError("a Langevin force's rates are 0 or more, and emission plus absorption at least their difference")
    both = float(stimulated_sum_per_s) + float(spontaneous_per_s)
    return np.array([[float(recombination_per_s) + both, -both], [-both, both + float(loss_per_s)]])


def rin_from_linear(f_hz, jacobian, output, covariance, mean_power_w) -> np.ndarray:
    """RIN(f), one-sided in 1/Hz, of a linear system dy/dt = J y + F with P = c y (module notes).

    Parameters
    ----------
    f_hz : array_like
    jacobian : array_like
        J, (n, n), 1/s.
    output : array_like
        c, (n,): the light per unit of each state, W.
    covariance : array_like
        The forces' two-sided densities, (n, n).
    mean_power_w : float

    Returns
    -------
    numpy.ndarray
        Of ``f_hz``'s shape.

    Examples
    --------
    One state that decays at 1/s under a unit force: S(f) = 1 / (1 + w^2).

    >>> float(rin_from_linear(0.0, [[-1.0]], [1.0], [[1.0]], 1.0))
    2.0
    """
    f = np.asarray(f_hz, dtype=float)
    j = np.asarray(jacobian, dtype=float)
    s = 2j * np.pi * f.reshape(-1, 1, 1) * np.eye(j.shape[0]) - j
    row = np.linalg.solve(np.swapaxes(s, -1, -2), np.broadcast_to(np.asarray(output, dtype=float), (f.size, j.shape[0]))[..., None])[..., 0]
    density = np.einsum("fi,ij,fj->f", row, np.asarray(covariance, dtype=float), row.conj()).real
    return (2.0 * density / float(mean_power_w) ** 2).reshape(f.shape)


def leaving_light(f_hz, cavity_rin, jacobian, photon_state: int, photons) -> np.ndarray:
    """The RIN of the light that leaves a laser, less its shot noise, from its cavity's: RIN - 4 Re X(f) / S (module notes).

    Parameters
    ----------
    f_hz : array_like
    cavity_rin : array_like
        One-sided, 1/Hz, at ``f_hz`` (:func:`rin_from_linear`).
    jacobian : array_like
        J, (n, n), 1/s.
    photon_state : int
        Which state is the photon number.
    photons : float
        Its mean, S.

    Returns
    -------
    numpy.ndarray
        Of ``f_hz``'s shape; below 0 where the light is quieter than shot noise.

    Examples
    --------
    A quietly pumped photon number that empties at 1/s, S = 10, its only noise the photons' own leaving (D = 10): the light in the cavity has RIN(0) = 0.2 and what leaves no noise at all at low
    frequency, since every photon put in comes out: its RIN is minus the shot noise 2 / S.

    >>> cavity = rin_from_linear(0.0, [[-1.0]], [1.0], [[10.0]], 10.0)
    >>> round(float(cavity), 12), round(float(leaving_light(0.0, cavity, [[-1.0]], 0, 10.0)), 12)
    (0.2, -0.2)
    """
    f = np.asarray(f_hz, dtype=float)
    j = np.asarray(jacobian, dtype=float)
    unit = np.zeros(j.shape[0])
    unit[photon_state] = 1.0
    s = 2j * np.pi * f.reshape(-1, 1, 1) * np.eye(j.shape[0]) - j
    x = np.linalg.solve(s, np.broadcast_to(unit, (f.size, unit.size))[..., None])[:, photon_state, 0]
    return np.asarray(cavity_rin) - (4.0 * x.real / float(photons)).reshape(f.shape)


def shot_rin(power_w, wavelength_m) -> float:
    """The shot noise of a light power as a RIN, 2 h nu / P, one-sided, 1/Hz: what an ideal detector adds; one of quantum efficiency q adds 1 / q times it.

    Examples
    --------
    >>> round(10 * float(np.log10(shot_rin(1e-3, 1060e-9))), 1)
    -154.3
    """
    return 2.0 * constants.PLANCK_J_S * constants.SPEED_OF_LIGHT_M_S / float(wavelength_m) / float(power_w)


def resistor_current_density(resistance_ohm, temperature_k) -> float:
    """The two-sided density of a resistance's thermal noise current, 2 k T / R, A^2/Hz.

    Examples
    --------
    >>> round(resistor_current_density(50.0, 300.0) * 1e24, 1)
    165.7
    """
    return 2.0 * constants.BOLTZMANN_J_PER_K * float(temperature_k) / float(resistance_ohm)
