"""A modulator's electrical port: the load it puts on the driver's network, and what its electrode passes to the curve.

The driver reaches a modulator through a network section (a bond wire, a flip-chip bump, a package) that ends in
the modulator's electrical port. The port does two things. Its impedance closes the section, so the driver sees the
modulator and the reflections and the termination are modelled; and the voltage at the port, through the electrode's own
response, is the voltage that drives the modulator's curve. This module holds both, for the two kinds of electrode.

**Lumped** (an electro-absorption modulator, a micro-ring, a short Mach-Zehnder). A termination R_T in parallel with the
junction: a series resistance R_s and the junction's capacitance C_j. The port's impedance is
Z = R_T || (R_s + 1 / (j w C_j)) (:func:`junction_impedance`), and the junction's voltage is the port's through the divider

    V_j / V_port = 1 / (1 + j w R_s C_j),

one pole at 1 / (2 pi R_s C_j) (:func:`junction_response`), whatever drives the port: R_T loads the network, and the divider
does not see it.

**Travelling-wave** (a Mach-Zehnder whose electrode is a transmission line beside the optical waveguides). A line of
characteristic impedance Z_0 and length L, ended in a termination Z_T, with the propagation constant

    gamma(f) = (1 + j) alpha(f) + j 2 pi f n_m / c,    alpha(f) = alpha_0 sqrt(f / 1 GHz)

(:func:`microwave_propagation_per_m`): n_m the microwave index, alpha_0 the loss at 1 GHz, growing as the square root of
frequency. That loss is the conductors' skin loss, which comes with an equal phase (their internal inductance), so gamma holds
it as (1 + j) alpha: a loss alone would make the line's response non-causal. Z_0 is held real, which leaves out its own small
change with the skin loss (a relative (1 - j) alpha / beta). The voltage along the line, for a voltage V(0) at the port and the
termination's reflection Gamma_T = (Z_T - Z_0) / (Z_T + Z_0), is the sum of the forward and the reflected wave

    V(z) / V(0) = [exp(-gamma z) + Gamma_T exp(-gamma (2 L - z))] / [1 + Gamma_T exp(-2 gamma L)]

(:func:`line_voltage`), and the port's impedance is the line's input impedance,
Z_in = Z_0 (1 + Gamma_T exp(-2 gamma L)) / (1 - Gamma_T exp(-2 gamma L)) (:func:`line_input_impedance`; D. M. Pozar,
*Microwave Engineering*, 4th ed., Wiley 2012, section 2.3). Its reflection, and so the standing wave, repeats in frequency every
c / (2 n_m L), the inverse of the line's round trip.

**The electro-optic response** (:func:`travelling_wave_eo_response`). The light enters the electrode at z = 0 at time t_0 and
moves at its group velocity c / n_o, so it is at z at t_0 + n_o z / c, and the phase it gathers is the voltage it meets there,
summed along the electrode. With v(z, t) = Re{V(z) exp(j w t)}, the voltage it sees on average is
Re{H V(0) exp(j w t_0)} with

    H = (1 / L) int_0^L V(z) / V(0) exp(j w n_o z / c) dz.

The forward wave gives (1 / L) int_0^L exp(-(gamma - j beta_o) z) dz = F(u_minus), and the reflected one
Gamma_T exp(-2 gamma L) (1 / L) int_0^L exp((gamma + j beta_o) z) dz = Gamma_T exp(-u_minus) F(u_plus), with beta_o = w n_o / c,

    u_minus = (gamma - j beta_o) L,    u_plus = (gamma + j beta_o) L,    F(u) = (1 - exp(-u)) / u,

so that

    H = [F(u_minus) + Gamma_T exp(-u_minus) F(u_plus)] / [1 + Gamma_T exp(-2 gamma L)].

Matched (Gamma_T = 0) and lossless, H = F(j w (n_m - n_o) L / c) and |H| = |sin x / x| with x = pi f (n_m - n_o) L / c: the
sinc-type response of a velocity mismatch, whose 3 dB point is 1.3916 c / (pi |n_m - n_o| L) (:func:`walk_off_bandwidth_hz`;
R. C. Alferness, "Waveguide electrooptic modulators", IEEE Trans. Microwave Theory Tech. 30(8), 1982). The reflected wave
travels against the light, so its walk-off is n_m + n_o and it averages out much faster; a mismatched termination still leaves a
ripple at c / (2 n_m L). The microwave loss and the reflected wave as here follow G. K. Gopalakrishnan et al., "Performance and
modeling of broadband LiNbO3 traveling wave optical intensity modulators", J. Lightwave Technol. 12(10), 1994. At f = 0 every
term is 1, so H(0) = 1: V_pi is the voltage held along the whole electrode. H is timed from the light's entry, later by
(n_o - n_m) L / c when the microwave is the faster (:func:`travelling_wave_delay_s`), so that it is causal with the least delay.

**A measured EO response** (:func:`eo_response_per_port_voltage`). A lightwave component analyser drives the port from a
matched source and reads the optical response per incident wave a, while the port's voltage is a (1 + Gamma) in its reference.
The electrode's response per port voltage is then the measured EO S21 divided by 1 + Gamma, each relative to its first, lowest
frequency.

**An FIR on the sample grid** (:func:`response_fir`). The time-domain engine runs such a response, which is not rational, as an
FIR. A response that does not vanish at the grid's Nyquist frequency (a box from the walk-off has sharp edges) rings on both
sides of each edge, and what rings before t = 0 lands at the end of an inverse transform. So the response is tapered to zero
over the top quarter of the band, and the FIR starts as many samples early as its leading ringing needs, which delays the run by
those samples.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import tukey_response
from linkelf.core.signal.analog.channel import termination_reflection
from linkelf.core.signal.analog.sparams import S2p
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["SINC_3DB_ARGUMENT", "junction_impedance", "junction_response", "microwave_propagation_per_m", "line_input_impedance",
           "line_s2p", "line_voltage", "travelling_wave_delay_s", "travelling_wave_eo_response", "walk_off_bandwidth_hz",
           "eo_response_per_port_voltage", "ResponseFir", "response_fir"]

#: x where sin(x) / x = 1 / sqrt(2): the 3 dB point of the velocity-mismatch response
SINC_3DB_ARGUMENT = 1.3915573782515098
#: neper per dB of amplitude
_NP_PER_DB = np.log(10.0) / 20.0


def junction_impedance(f_hz, r_series_ohm=0.0, c_junction_f=0.0, r_termination_ohm=np.inf):
    """The impedance of a lumped electrode: a termination in parallel with the junction's series R and C.

    Z = R_T || (R_s + 1 / (j w C_j)).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    r_series_ohm : float, default 0
        R_s, the junction's series resistance (contacts and the undepleted semiconductor).
    c_junction_f : float, default 0
        C_j, the junction's capacitance; 0: no junction branch, an open.
    r_termination_ohm : float, default inf
        R_T, a resistor across the port; inf: none.

    Returns
    -------
    numpy.ndarray
        Complex impedance in ohm, ``inf`` where nothing conducts (at DC with no termination).

    Examples
    --------
    >>> junction_impedance([0.0], 10.0, 1e-13, 50.0).real.tolist()           # the junction is open at DC
    [50.0]
    >>> z = junction_impedance([1e12], 10.0, 1e-9)                              # far above its corner: R_s alone
    >>> round(float(z.real[0]), 6)
    10.0
    """
    w = 2 * np.pi * np.asarray(f_hz, dtype=float)
    y = np.zeros(w.shape, dtype=complex) + (0.0 if np.isinf(r_termination_ohm) else 1.0 / r_termination_ohm)
    if c_junction_f > 0:
        y = y + 1j * w * c_junction_f / (1 + 1j * w * r_series_ohm * c_junction_f)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(y == 0, complex(np.inf), 1 / np.where(y == 0, 1.0, y))


def junction_response(f_hz, r_series_ohm=0.0, c_junction_f=0.0):
    """The junction's voltage per port voltage: 1 / (1 + j w R_s C_j), one pole at 1 / (2 pi R_s C_j).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    r_series_ohm, c_junction_f : float, default 0
        R_s and C_j, see :func:`junction_impedance`.

    Returns
    -------
    numpy.ndarray
        Complex, 1 at DC.

    Examples
    --------
    >>> f = 1 / (2 * np.pi * 10.0 * 1e-13)
    >>> round(float(abs(junction_response([f], 10.0, 1e-13)[0]) ** 2), 12)    # half the power at the corner
    0.5
    """
    return 1 / (1 + 2j * np.pi * np.asarray(f_hz, dtype=float) * r_series_ohm * c_junction_f)


def microwave_propagation_per_m(f_hz, microwave_index, loss_db_per_cm_sqrt_ghz=0.0):
    """The propagation constant of a travelling-wave electrode: gamma = (1 + j) alpha(f) + j 2 pi f n_m / c.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz; a negative frequency gives the conjugate.
    microwave_index : float
        n_m, the microwave's effective index (phase velocity c / n_m).
    loss_db_per_cm_sqrt_ghz : float, default 0
        alpha_0, the line's loss at 1 GHz in dB/cm (of voltage), growing as sqrt(f / 1 GHz). A skin loss, so it comes with an
        equal phase (module notes).

    Returns
    -------
    numpy.ndarray
        Complex gamma in 1/m: alpha in Np/m, beta in rad/m.

    Examples
    --------
    >>> g = microwave_propagation_per_m([1e9], 2.2, 0.5)
    >>> round(float(g.real[0]), 4), round(float(g.imag[0] - g.real[0]), 4)      # Np/m; then 2 pi f n_m / c
    (5.7565, 46.1086)
    """
    f = np.asarray(f_hz, dtype=float)
    alpha = loss_db_per_cm_sqrt_ghz * 100.0 * _NP_PER_DB * np.sqrt(np.abs(f) / 1e9)
    return alpha * (1 + 1j * np.sign(f)) + 2j * np.pi * f * microwave_index / SPEED_OF_LIGHT_M_S


def line_input_impedance(gamma_per_m, length_m, z_line_ohm, z_termination_ohm):
    """The input impedance of a terminated line: Z_0 (1 + Gamma_T exp(-2 gamma L)) / (1 - Gamma_T exp(-2 gamma L)).

    Parameters
    ----------
    gamma_per_m : array_like
        The propagation constant, 1/m (:func:`microwave_propagation_per_m`).
    length_m : float
        L.
    z_line_ohm : float
        Z_0, real.
    z_termination_ohm : float or array_like
        Z_T; ``inf`` is an open.

    Returns
    -------
    numpy.ndarray
        Complex impedance in ohm.

    Examples
    --------
    >>> line_input_impedance(np.array([0.0, 1j * np.pi / 2]), 1.0, 50.0, 25.0).round(9).tolist()   # DC, then a quarter wave
    [(25+0j), (100+0j)]
    """
    gamma_t = _reflection(z_termination_ohm, z_line_ohm)
    g = gamma_t * np.exp(-2 * np.asarray(gamma_per_m) * length_m)
    with np.errstate(divide="ignore", invalid="ignore"):
        return z_line_ohm * (1 + g) / (1 - g)


def _reflection(z_ohm, z_ref_ohm):
    """(Z - Z_ref) / (Z + Z_ref), 1 for an open."""
    z = np.asarray(z_ohm, dtype=complex)
    with np.errstate(invalid="ignore"):
        return np.where(np.isinf(z), 1.0 + 0j, termination_reflection(np.where(np.isinf(z), 0.0, z), z_ref_ohm))


def line_s2p(gamma_per_m, length_m, z_line_ohm, z_ref_ohm) -> S2p:
    """A uniform line as a two-port in a reference ``z_ref_ohm``.

    S11 = S22 = rho (1 - e^2) / (1 - rho^2 e^2), S12 = S21 = (1 - rho^2) e / (1 - rho^2 e^2), with rho = (Z_0 - Z_ref) / (Z_0 + Z_ref)
    and e = exp(-gamma L) (Pozar, section 4.3). The form of :func:`~linkelf.core.signal.analog.sparams.tline_s2p`, with any gamma.

    Parameters
    ----------
    gamma_per_m : array_like
        The propagation constant, 1/m.
    length_m : float
    z_line_ohm, z_ref_ohm : float
        The line's impedance and the reference, in the same sense (both per leg, or both differential).

    Returns
    -------
    S2p
        Reciprocal and symmetric.

    Examples
    --------
    >>> s = line_s2p(np.array([1j * np.pi / 2]), 1.0, 50.0, 50.0)                # matched: a pure delay of a quarter turn
    >>> round(complex(s.s21[0]).imag, 12), float(abs(s.s11[0]))
    (-1.0, 0.0)
    """
    rho = (z_line_ohm - z_ref_ohm) / (z_line_ohm + z_ref_ohm)
    e = np.exp(-np.asarray(gamma_per_m) * length_m)
    den = 1 - (rho * e) ** 2
    s11, s21 = rho * (1 - e ** 2) / den, (1 - rho ** 2) * e / den
    return S2p(s11, s21, s21.copy(), s11.copy())


def line_voltage(z_m, gamma_per_m, length_m, reflection_termination):
    """The voltage along a terminated line per the voltage at its input: [exp(-gamma z) + Gamma_T exp(-gamma (2 L - z))] /
    [1 + Gamma_T exp(-2 gamma L)].

    Parameters
    ----------
    z_m : array_like
        Positions from the input, 0 to L.
    gamma_per_m : array_like
        The propagation constant; broadcast with ``z_m`` (for a grid, ``gamma[:, None]`` and ``z[None, :]``).
    length_m : float
        L.
    reflection_termination : float or array_like
        Gamma_T against the line's impedance; broadcast with ``gamma_per_m``.

    Returns
    -------
    numpy.ndarray
        Complex, 1 at z = 0.

    Examples
    --------
    >>> line_voltage([0.0, 1.0], np.array([1j * np.pi / 2]), 1.0, 0.0).round(12).tolist()   # matched: the wave's phase
    [(1+0j), -1j]
    """
    z = np.asarray(z_m, dtype=float)
    g = np.asarray(gamma_per_m)
    gamma_t = np.asarray(reflection_termination)
    return (np.exp(-g * z) + gamma_t * np.exp(-g * (2 * length_m - z))) / (1 + gamma_t * np.exp(-2 * g * length_m))


def travelling_wave_delay_s(length_m, microwave_index, optical_group_index) -> float:
    """How much later than the light's entry :func:`travelling_wave_eo_response` is timed: (n_o - n_m) L / c when the microwave
    is the faster, otherwise 0.

    Examples
    --------
    >>> round(travelling_wave_delay_s(3e-3, 3.8, 4.0) * 1e12, 4), travelling_wave_delay_s(3e-3, 4.0, 3.8)          # ps; s
    (2.0014, 0.0)
    """
    return max(0.0, (optical_group_index - microwave_index) * length_m / SPEED_OF_LIGHT_M_S)


def _mean_exp(u):
    """F(u) = (1 - exp(-u)) / u, the mean of exp(-u x) over x in [0, 1]; 1 at u = 0."""
    u = np.asarray(u, dtype=complex)
    small = np.abs(u) < 1e-8
    safe = np.where(small, 1.0, u)
    return np.where(small, 1 - u / 2, -np.expm1(-safe) / safe)


def travelling_wave_eo_response(f_hz, length_m, microwave_index, optical_group_index, *, loss_db_per_cm_sqrt_ghz=0.0,
                                reflection_termination=0.0):
    """The voltage the light sees along a travelling-wave electrode, averaged, per the voltage at its input (module notes).

    H = [F(u_minus) + Gamma_T exp(-u_minus) F(u_plus)] / [1 + Gamma_T exp(-2 gamma L)] exp(-j w tau), with
    u_minus, u_plus = (gamma -+ j w n_o / c) L, F(u) = (1 - exp(-u)) / u, and tau = :func:`travelling_wave_delay_s`.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    length_m : float
        L, the electrode's length.
    microwave_index : float
        n_m.
    optical_group_index : float
        n_o, the group index of the light in the waveguide under the electrode.
    loss_db_per_cm_sqrt_ghz : float, default 0
        alpha_0 (:func:`microwave_propagation_per_m`).
    reflection_termination : float or array_like, default 0
        Gamma_T, the termination's reflection against the line's impedance; per frequency for a termination with a
        capacitance. Its magnitude must stay below 1 where the line has no loss (the module notes).

    Returns
    -------
    numpy.ndarray
        Complex, 1 at DC.

    Examples
    --------
    >>> f3 = walk_off_bandwidth_hz(0.02, 2.2, 2.15)                         # matched, lossless: the sinc's 3 dB point
    >>> round(float(abs(travelling_wave_eo_response([f3], 0.02, 2.2, 2.15)[0]) ** 2), 9)
    0.5
    >>> np.abs(travelling_wave_eo_response([1e9, 50e9], 0.01, 2.2, 2.2)).round(12).tolist()   # matched velocities: flat
    [1.0, 1.0]
    """
    f = np.asarray(f_hz, dtype=float)
    gamma = microwave_propagation_per_m(f, microwave_index, loss_db_per_cm_sqrt_ghz)
    beta_o = 2 * np.pi * f * optical_group_index / SPEED_OF_LIGHT_M_S
    u_minus, u_plus = (gamma - 1j * beta_o) * length_m, (gamma + 1j * beta_o) * length_m
    gamma_t = np.asarray(reflection_termination)
    h = (_mean_exp(u_minus) + gamma_t * np.exp(-u_minus) * _mean_exp(u_plus)) / (1 + gamma_t * np.exp(-2 * gamma * length_m))
    tau = travelling_wave_delay_s(length_m, microwave_index, optical_group_index)
    return h * np.exp(-2j * np.pi * f * tau) if tau else h


def walk_off_bandwidth_hz(length_m, microwave_index, optical_group_index) -> float:
    """The 3 dB electro-optic bandwidth of a matched, lossless travelling-wave electrode: 1.3916 c / (pi |n_m - n_o| L).

    Returns
    -------
    float
        Hz; ``inf`` when the velocities match.

    Examples
    --------
    >>> round(walk_off_bandwidth_hz(0.02, 2.2, 2.15) / 1e9, 3)
    132.792
    """
    mismatch = abs(microwave_index - optical_group_index) * length_m
    return np.inf if mismatch == 0 else float(SINC_3DB_ARGUMENT * SPEED_OF_LIGHT_M_S / (np.pi * mismatch))


def eo_response_per_port_voltage(eo_s21, port_reflection):
    """An electrode's response per port voltage from a measured EO S21: (S / S[0]) (1 + Gamma[0]) / (1 + Gamma).

    The measurement drives the port from a matched source in the reference of ``port_reflection`` and reads the optical response
    per incident wave a; the port's voltage is a (1 + Gamma). Both are taken relative to the first, lowest, frequency, where the
    response per port voltage is taken as 1.

    Parameters
    ----------
    eo_s21 : array_like
        The measured EO S21, complex (its magnitude and phase), on a grid.
    port_reflection : array_like
        Gamma of the port on the same grid, in the measurement's reference.

    Returns
    -------
    numpy.ndarray
        Complex, 1 at the first frequency.

    Raises
    ------
    ValueError
        A first value of 0, or a port that reflects everything back inverted (1 + Gamma = 0).

    Examples
    --------
    >>> eo_response_per_port_voltage([2.0, 1.0], [0.0, -0.5]).tolist()      # half the response, but half the port's voltage too
    [(1+0j), (1+0j)]
    """
    s = np.asarray(eo_s21, dtype=complex)
    g = np.asarray(port_reflection, dtype=complex)
    if s[0] == 0 or np.any(1 + g == 0):
        raise ValueError("an EO S21 needs a value at its first frequency, and a port whose voltage 1 + Gamma is not 0")
    return (s / s[0]) * (1 + g[0]) / (1 + g)


class ResponseFir(NamedTuple):
    """What :func:`response_fir` gives."""

    taps: np.ndarray                #: the FIR, on the grid of the response's inverse transform
    delay_samples: int              #: how many samples early it starts: the run is delayed by these
    dropped_db: float               #: the dropped tail against what is kept, dB; ``-inf`` when nothing is dropped


def response_fir(h_half, *, threshold=1e-5, taper_from=0.75) -> ResponseFir:
    """An FIR of a response that is not rational, with the ringing before its first edge kept.

    The response is tapered to zero from ``taper_from`` of the Nyquist frequency up to it (a raised cosine), transformed, and
    rolled so that what rings before t = 0 (at the end of the inverse transform) comes first; the tail after the last sample
    above ``threshold`` of the peak is dropped.

    Parameters
    ----------
    h_half : array_like
        Complex response on the bins from DC to fs / 2 (``numpy.fft.rfft`` layout), from a grid fine enough that its impulse
        response fits in half the transform: what is above ``threshold`` in the second half is read as ringing before t = 0.
    threshold : float, default 1e-5
        Fraction of the peak below which the leading ringing and the tail are dropped.
    taper_from : float, default 0.75
        Where the taper starts, as a fraction of fs / 2; 1 for none.

    Returns
    -------
    ResponseFir

    Raises
    ------
    ValueError
        A response that is not finite.

    Examples
    --------
    >>> r = response_fir(np.ones(9, dtype=complex), taper_from=1.0)            # a flat response: one tap
    >>> r.taps.round(12).tolist(), r.delay_samples
    ([1.0], 0)
    """
    h = np.asarray(h_half, dtype=complex)
    if not np.all(np.isfinite(h)):
        raise ValueError("the response is not finite")
    if taper_from < 1:
        k = np.arange(h.size)
        h = h * tukey_response(k, taper_from * (h.size - 1), h.size - 1)
    ir = np.fft.irfft(h)
    n = ir.size
    floor = threshold * np.max(np.abs(ir))
    above = np.flatnonzero(np.abs(ir) > floor)
    late = above[above >= n // 2]
    delay = int(n - late[0]) if late.size else 0
    ir = np.roll(ir, delay)
    above = np.flatnonzero(np.abs(ir) > floor)
    keep = int(above[-1]) + 1 if above.size else 1
    taps, tail = ir[:keep], ir[keep:]
    with np.errstate(divide="ignore"):
        dropped = float(10 * np.log10(tail @ tail / (taps @ taps))) if tail.size else -np.inf
    return ResponseFir(taps, delay, dropped)
