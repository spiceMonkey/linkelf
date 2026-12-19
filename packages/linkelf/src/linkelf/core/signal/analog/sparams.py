"""S-parameters: 2-port networks (cascade, lumped elements, lines, packages), mixed-mode 4-ports, interpolation.

A 2-port is an :class:`S2p` of four arrays over frequency (last axis); all network functions work
element-wise, so leading axes broadcast. An :class:`S2p` of a differential block has one differential port
on each side, which is physically four pins. :class:`MixedS4p` holds the same four pins with both of their
modes, so mode conversion is in the data, and :func:`cascade_mixed` is the matrix form of the cascade.
Interpolation brings a measured response onto the engine's frequency grid, magnitude and phase separately,
with explicit rules below the first and above the last measured frequency.

The package and line models keep the units of IEEE 802.3 Table 93A-1 (mm, ns/mm, GHz-based loss
coefficients), and the names say so.
"""

from __future__ import annotations

from functools import reduce
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.filters import tukey_response

__all__ = ["S2p", "cascade_s2p", "through_s2p", "series_element_s2p", "shunt_element_s2p", "series_impedance_s2p",
           "shunt_admittance_s2p", "line_propagation_per_mm", "tline_s2p", "rlgc_line_s2p", "package_s2p", "resistive_termination_s2p", "MixedS4p",
           "mixed_s4p", "decoupled_mixed", "through_mixed", "cascade_mixed", "mode_matrix", "lin_interp",
           "unwrapped_phase_rad", "group_delay_s", "interp_magnitude", "interp_phase", "taper_and_pad", "LF_REPAIR_POINTS"]


class S2p(NamedTuple):
    """Two ports. For a differential block each is one differential port, which is physically a pair of pins."""

    s11: np.ndarray
    s12: np.ndarray
    s21: np.ndarray
    s22: np.ndarray


# ------------------------------------------------------------------ 2-ports

def cascade_s2p(first, second):
    """Cascade of two 2-ports (Redheffer star product), element-wise over frequency.

    Parameters
    ----------
    first, second : S2p
        The 2-ports, ``first`` on the left; same reference impedance, broadcastable shapes.

    Returns
    -------
    S2p
        The cascade.

    See Also
    --------
    series_element_s2p, shunt_element_s2p, tline_s2p

    Examples
    --------
    >>> pad = series_element_s2p(np.array([1.0]))
    >>> s = cascade_s2p(through_s2p(1), pad)
    >>> [float(s.s11[0]), float(s.s21[0])] == [float(pad.s11[0]), float(pad.s21[0])]
    True
    """
    loop = 1 - first.s22 * second.s11
    return S2p(first.s11 + first.s12 * first.s21 * second.s11 / loop, first.s12 * second.s12 / loop,
               first.s21 * second.s21 / loop, second.s22 + second.s12 * second.s21 * first.s22 / loop)


def _reciprocal(reflect, through):
    return S2p(reflect, through, through.copy(), reflect.copy())


def through_s2p(n_freq):
    """Ideal through (S11 = S22 = 0, S12 = S21 = 1) on ``n_freq`` frequencies.

    Parameters
    ----------
    n_freq : int
        Number of frequencies.

    Returns
    -------
    S2p

    Examples
    --------
    >>> through_s2p(2).s21.tolist()
    [1.0, 1.0]
    """
    return _reciprocal(np.zeros(n_freq), np.ones(n_freq))


def series_element_s2p(z_normalized):
    """Series impedance between two ports.

    Parameters
    ----------
    z_normalized : array_like
        Impedance divided by the reference impedance, z = Z / Z0, per frequency.

    Returns
    -------
    S2p
        S11 = S22 = z / (z + 2), S12 = S21 = 2 / (z + 2).

    Examples
    --------
    >>> s = series_element_s2p(np.array([2.0]))
    >>> [float(s.s11[0]), float(s.s21[0])]
    [0.5, 0.5]
    """
    z = np.asarray(z_normalized)
    return _reciprocal(z / (z + 2.0), 2.0 / (z + 2.0))


def shunt_element_s2p(y_normalized):
    """Shunt admittance across the line.

    Parameters
    ----------
    y_normalized : array_like
        Admittance times the reference impedance, y = Y * Z0, per frequency.

    Returns
    -------
    S2p
        S11 = S22 = -y / (y + 2), S12 = S21 = 2 / (y + 2).

    Examples
    --------
    >>> s = shunt_element_s2p(np.array([2.0]))
    >>> [float(s.s11[0]), float(s.s21[0])]
    [-0.5, 0.5]
    """
    y = np.asarray(y_normalized)
    return _reciprocal(-y / (y + 2.0), 2.0 / (y + 2.0))


def series_impedance_s2p(z_ohm, z_ref_ohm):
    """A series impedance in ohm between two ports, an open where it is infinite.

    Parameters
    ----------
    z_ohm : array_like
        Impedance per frequency. ``inf`` is an open, as a series capacitor is at DC.
    z_ref_ohm : float
        Reference impedance of the S-parameters.

    Returns
    -------
    S2p
        :func:`series_element_s2p` of Z / ``z_ref_ohm``: S11 = S22 = Z / (Z + 2 Z_ref), S12 = S21 = 2 Z_ref / (Z + 2 Z_ref),
        and S11 = S22 = 1, S12 = S21 = 0 at an open. The series inductance of IEEE 802.3 Eq. (93A-9a) is this form.

    See Also
    --------
    shunt_admittance_s2p, linkelf.core.signal.analog.network.series_rlc_impedance

    Examples
    --------
    >>> s = series_impedance_s2p(np.array([100.0, np.inf]), 100.0)
    >>> s.s21.real.round(12).tolist(), s.s11.real.round(12).tolist()
    ([0.666666666667, 0.0], [0.333333333333, 1.0])
    """
    z = np.asarray(z_ohm, dtype=complex)
    opened = np.isinf(z)
    s = series_element_s2p(np.where(opened, 0.0, z) / z_ref_ohm)
    return S2p(*(np.where(opened, value, x) for value, x in zip((1.0, 0.0, 0.0, 1.0), s)))


def shunt_admittance_s2p(y_s, z_ref_ohm):
    """A shunt admittance in siemens across the line, a short where it is infinite.

    Parameters
    ----------
    y_s : array_like
        Admittance per frequency. ``inf`` is a short, as a shunt inductor is at DC.
    z_ref_ohm : float
        Reference impedance of the S-parameters.

    Returns
    -------
    S2p
        :func:`shunt_element_s2p` of Y ``z_ref_ohm``: S11 = S22 = -Y Z_ref / (Y Z_ref + 2), S12 = S21 = 2 / (Y Z_ref + 2),
        and S11 = S22 = -1, S12 = S21 = 0 at a short. The shunt capacitance of IEEE 802.3 Eq. (93A-8) is this form.

    See Also
    --------
    series_impedance_s2p, linkelf.core.signal.analog.network.parallel_rlc_admittance

    Examples
    --------
    >>> s = shunt_admittance_s2p(np.array([0.01, np.inf]), 100.0)
    >>> s.s21.real.round(12).tolist(), s.s11.real.round(12).tolist()
    ([0.666666666667, 0.0], [-0.333333333333, -1.0])
    """
    y = np.asarray(y_s, dtype=complex)
    shorted = np.isinf(y)
    s = shunt_element_s2p(np.where(shorted, 0.0, y) * z_ref_ohm)
    return S2p(*(np.where(shorted, value, x) for value, x in zip((-1.0, 0.0, 0.0, -1.0), s)))


def line_propagation_per_mm(f_hz, gamma_coeffs_per_mm, tau_ns_per_mm):
    """Complex propagation constant of a package or board trace, IEEE 802.3 eqs. 93A-9 to 93A-11.

    gamma(f) = gamma_0 + a_1 (1 + j) sqrt(f) + f (a_2 (1 - j 2/pi ln f) + j 2 pi tau), f in GHz.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    gamma_coeffs_per_mm : array_like
        ``[gamma_0, a_1, a_2]`` as in 802.3 Table 93A-1: 1/mm, sqrt(ns)/mm and ns/mm.
    tau_ns_per_mm : float
        Propagation delay in ns/mm.

    Returns
    -------
    numpy.ndarray
        Complex gamma in 1/mm, same shape as ``f_hz``; the value at f = 0 is gamma_0.

    Examples
    --------
    >>> g = line_propagation_per_mm([0.0, 1e9], [0.0, 0.0, 0.0], 0.25)
    >>> [float(g[0].real), round(float(g[1].imag), 6)]
    [0.0, 1.570796]
    """
    g0, a1, a2 = np.asarray(gamma_coeffs_per_mm).ravel()[:3]
    f_ghz = np.asarray(f_hz, dtype=float).astype(complex) / 1e9
    with np.errstate(all="ignore"):
        gamma = g0 + a1 * (1 + 1j) * np.sqrt(f_ghz) + f_ghz * (a2 * (1 - 2j / np.pi * np.log(f_ghz))
                                                               + 2j * np.pi * tau_ns_per_mm)
    return np.where(f_ghz == 0, complex(g0), gamma)


def tline_s2p(f_hz, z_c_ohm, z_0_ohm, gamma_coeffs_per_mm, tau_ns_per_mm, length_mm):
    """Uniform transmission line, IEEE 802.3 eqs. 93A-12 to 93A-14.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    z_c_ohm : float
        Differential characteristic impedance of the line.
    z_0_ohm : float
        Single-ended reference impedance; the differential reference is 2 * ``z_0_ohm``.
    gamma_coeffs_per_mm, tau_ns_per_mm
        See :func:`line_propagation_per_mm`.
    length_mm : float
        Line length in mm.

    Returns
    -------
    S2p
        S11 = S22 = rho (1 - e^2) / (1 - rho^2 e^2), S12 = S21 = (1 - rho^2) e / (1 - rho^2 e^2), with
        rho = (z_c - 2 z_0) / (z_c + 2 z_0) and e = exp(-gamma * length).

    Notes
    -----
    No special case for unused segments: a zero-length line is a through for any finite nonzero
    ``z_c_ohm``, but ``z_c_ohm = 0`` gives rho = -1 and 0/0. :func:`package_s2p` leaves unused segments
    out instead.

    See Also
    --------
    line_propagation_per_mm, package_s2p

    Examples
    --------
    >>> s = tline_s2p([0.0], 100.0, 50.0, [0.0, 0.0, 0.0], 0.006, 10.0)
    >>> [float(abs(s.s11[0])), float(abs(s.s21[0]))]
    [0.0, 1.0]
    """
    rho = (z_c_ohm - 2 * z_0_ohm) / (z_c_ohm + 2 * z_0_ohm)
    with np.errstate(all="ignore"):
        e = np.exp(-length_mm * line_propagation_per_mm(f_hz, gamma_coeffs_per_mm, tau_ns_per_mm))
        ring = 1 - (rho * e) ** 2
        return _reciprocal(rho * (1 - e**2) / ring, (1 - rho**2) * e / ring)


def _sinh_over(x):
    """sinh(x) / x, 1 at 0, on complex x: even in x, so the square root's branch does not matter."""
    x = np.asarray(x, dtype=complex)
    small = np.abs(x) < 1e-4
    with np.errstate(all="ignore"):
        out = np.sinh(x) / np.where(small, 1.0, x)
    return np.where(small, 1.0 + x * x / 6.0, out)


def rlgc_line_s2p(f_hz, length_mm, r_dc_ohm_per_mm, l_h_per_mm, c_f_per_mm, z_ref_ohm, *, skin_corner_hz=None,
                  tan_delta=0.0):
    """A uniform line from its per-length series impedance and shunt admittance, exact at every frequency (its ABCD matrix).

    The causal law: Z'(f) = R_dc sqrt(1 + j f / f_d) + j 2 pi f L and Y'(f) = 2 pi f C (tan_delta + j), per mm, with f_d the
    corner where the skin effect starts (None: R_dc at every frequency). The ABCD matrix of a length l is A = D = cosh(gamma l),
    B = Z' l sinh(gamma l) / (gamma l), C = Y' l sinh(gamma l) / (gamma l), gamma = sqrt(Z' Y'); each an even function of gamma
    l, so the square root's branch does not matter and DC is the line's resistance in series (gamma l = 0). No closed-form
    characteristic impedance is taken: a thin line's rises towards DC (its RC regime), which the matrix keeps.

    Parameters
    ----------
    f_hz : array_like
    length_mm : float
        0 is a through.
    r_dc_ohm_per_mm, l_h_per_mm, c_f_per_mm : float
        The series resistance at DC, the inductance at high frequency (L infinity), and the capacitance, per mm.
    z_ref_ohm : float
        The reference impedance the S-parameters are in.
    skin_corner_hz : float, optional, keyword only
        f_d of the law; None: no skin effect.
    tan_delta : float, default 0, keyword only
        The dielectric's loss tangent.

    Returns
    -------
    S2p
        S11 = (A + B / Z - C Z - D) / den, S22 = (-A + B / Z - C Z + D) / den, S21 = S12 = 2 / den, den = A + B / Z + C Z + D,
        Z the reference.

    Raises
    ------
    ValueError
        A length or a per-length value below 0, a reference or a skin corner not above 0.

    Examples
    --------
    A lossless line matched to its reference is a delay of l sqrt(L C):

    >>> l, c = 0.3e-9, 0.12e-12                        # per mm: Z0 = 50 ohm, 6 ps/mm
    >>> s = rlgc_line_s2p([10e9], 2.0, 0.0, l, c, 50.0)
    >>> round(float(abs(s.s11[0])), 12), round(float(abs(s.s21[0])), 12), round(float(-np.angle(s.s21[0]) / (2 * np.pi * 10e9) * 1e12), 6)
    (0.0, 1.0, 12.0)
    >>> s = rlgc_line_s2p([0.0], 0.5, 5.15, 0.324e-9, 137e-15, 50.0, skin_corner_hz=4.91e9)
    >>> round(float(s.s21[0].real), 6)                 # its DC resistance in series: 100 / (100 + 2.575)
    0.974896
    """
    f = np.asarray(f_hz, dtype=float)
    for name, v in (("length_mm", length_mm), ("r_dc_ohm_per_mm", r_dc_ohm_per_mm), ("l_h_per_mm", l_h_per_mm),
                    ("c_f_per_mm", c_f_per_mm), ("tan_delta", tan_delta)):
        if not (np.isfinite(v) and v >= 0):
            raise ValueError(f"{name} must be finite and 0 or more, not {v!r}")
    if not z_ref_ohm > 0:
        raise ValueError(f"the reference must be above 0, not {z_ref_ohm!r}")
    if skin_corner_hz is not None and not skin_corner_hz > 0:
        raise ValueError(f"the skin corner must be above 0 (None for none), not {skin_corner_hz!r}")
    w = 2 * np.pi * f
    r = r_dc_ohm_per_mm * (np.ones_like(f, dtype=complex) if skin_corner_hz is None else np.sqrt(1 + 1j * f / skin_corner_hz))
    z = (r + 1j * w * l_h_per_mm) * length_mm
    y = (w * c_f_per_mm * (tan_delta + 1j)) * length_mm
    gl = np.sqrt(z * y)
    a = np.cosh(gl)
    k = _sinh_over(gl)
    b, c = z * k, y * k
    zr = float(z_ref_ohm)
    den = a + b / zr + c * zr + a
    return S2p((b / zr - c * zr) / den, 2 / den, 2 / den, (b / zr - c * zr) / den)


def package_s2p(f_hz, length_mm, c_pad_f, c_ball_f, z_pkg_ohm, z_ref_ohm, gamma_coeffs_per_mm, tau_ns_per_mm,
                l_comp_h=0.0, c_bump_f=0.0):
    """Package model of IEEE 802.3 eq. 93A-15: pad C, optional series L and bump C, trace, ball C.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    length_mm : float
        Trace length in mm; 0 means no trace segment, which is then left out.
    c_pad_f, c_ball_f : float
        Pad and ball shunt capacitances in F.
    z_pkg_ohm : float
        Differential trace impedance.
    z_ref_ohm : float
        Single-ended reference impedance (the shunt and series elements use it directly).
    gamma_coeffs_per_mm, tau_ns_per_mm
        Trace loss and delay, see :func:`line_propagation_per_mm`.
    l_comp_h : float, default 0
        Series compensation inductance in H; 0 leaves it out.
    c_bump_f : float, default 0
        Bump shunt capacitance in F; 0 leaves it out.

    Returns
    -------
    S2p

    Notes
    -----
    An unused segment is left out, and the frequencies are used as given.

    See Also
    --------
    tline_s2p, cascade_s2p

    Examples
    --------
    >>> s = package_s2p([0.0, 10e9], 0.0, 0.0, 0.0, 0.0, 50.0, [0.0, 0.0, 0.0], 0.006)
    >>> np.abs(s.s21).tolist()
    [1.0, 1.0]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    w = 2j * np.pi * f_hz
    parts = [shunt_element_s2p(w * c_pad_f * z_ref_ohm)]
    parts += [series_element_s2p(w * l_comp_h / z_ref_ohm)] if np.real(l_comp_h) > 0 else []
    parts += [shunt_element_s2p(w * c_bump_f * z_ref_ohm)] if np.real(c_bump_f) > 0 else []
    if length_mm != 0:
        parts.append(tline_s2p(f_hz, z_pkg_ohm, z_ref_ohm, gamma_coeffs_per_mm, tau_ns_per_mm, length_mm))
    return reduce(cascade_s2p, [*parts, shunt_element_s2p(w * c_ball_f * z_ref_ohm)])


def resistive_termination_s2p(s, r_ohm, z_ref_ohm):
    """Make the left port of ``s`` look terminated in ``r_ohm``.

    A series pad of ``r_ohm - z_ref_ohm`` above the reference, a shunt pad below it, cascaded on the
    left of ``s``.

    Parameters
    ----------
    s : S2p
        The 2-port.
    r_ohm : float
        Termination resistance; 0 or ``z_ref_ohm`` returns ``s`` unchanged.
    z_ref_ohm : float
        Reference impedance of ``s``.

    Returns
    -------
    S2p

    Examples
    --------
    >>> s = resistive_termination_s2p(through_s2p(1), 150.0, 50.0)
    >>> float(s.s11[0])
    0.5
    """
    if r_ohm == 0 or r_ohm == z_ref_ohm:
        return s
    n, ratio = np.shape(s.s11), r_ohm / z_ref_ohm
    pad = series_element_s2p(np.full(n, ratio - 1.0)) if ratio > 1 else shunt_element_s2p(np.full(n, 1.0 / ratio - 1.0))
    return cascade_s2p(pad, s)


# ------------------------------------------------------------------ mixed-mode 4-ports

def mode_matrix(dd, dc, cd, cc):
    """Four terms over frequency as one 2 x 2 matrix per frequency.

    Parameters
    ----------
    dd, dc, cd, cc : array_like
        The terms, broadcast to one shape. The first letter is the mode of the response and the second the mode
        of the stimulus.

    Returns
    -------
    numpy.ndarray
        Shape (..., 2, 2), rows the response and columns the stimulus, differential first.

    Examples
    --------
    >>> mode_matrix(np.array([0.5, 0.25]), 0.0, 0.0, 1.0)[1].tolist()
    [[0.25, 0.0], [0.0, 1.0]]
    """
    dd, dc, cd, cc = np.broadcast_arrays(dd, dc, cd, cc)
    return np.stack([np.stack([dd, dc], -1), np.stack([cd, cc], -1)], -2)


class MixedS4p(NamedTuple):
    """A 4-port in mixed modes: one pair of pins on each side, with both modes of each pair.

    The 16 terms of SDD, SDC, SCD and SCC as one 2 x 2 block per pair of sides, so that a cascade is the
    star product in matrix form. Each field has shape (..., 2, 2) with frequency before the two mode axes.
    Rows are the mode of the response and columns the mode of the stimulus, differential first::

        s21[..., 0, 0]  SDD21    s21[..., 0, 1]  SDC21
        s21[..., 1, 0]  SCD21    s21[..., 1, 1]  SCC21

    Modes and reference are those of :func:`~linkelf.io.touchstone.mixed_mode`: for pins in a single-ended
    reference Z0, V_d = V+ - V- in a reference of 2 Z0 and V_c = (V+ + V-) / 2 in a reference of Z0 / 2, as
    power waves, so the matrix is unitary for a lossless network.
    """

    s11: np.ndarray
    s12: np.ndarray
    s21: np.ndarray
    s22: np.ndarray

    def _mode(self, row, col) -> S2p:
        return S2p(*(b[..., row, col] for b in self))

    @property
    def sdd(self) -> S2p:
        """Differential response to a differential stimulus."""
        return self._mode(0, 0)

    @property
    def sdc(self) -> S2p:
        """Differential response to a common-mode stimulus."""
        return self._mode(0, 1)

    @property
    def scd(self) -> S2p:
        """Common-mode response to a differential stimulus."""
        return self._mode(1, 0)

    @property
    def scc(self) -> S2p:
        """Common-mode response to a common-mode stimulus."""
        return self._mode(1, 1)

    @property
    def matrix(self) -> np.ndarray:
        """All 16 terms as one matrix, shape (..., 4, 4), rows and columns (d1, c1, d2, c2)."""
        return np.concatenate([np.concatenate(self[:2], -1), np.concatenate(self[2:], -1)], -2)

    @property
    def converts(self) -> bool:
        """Whether any term between the two modes is not exactly zero."""
        off = ~np.eye(self.s11.shape[-1], dtype=bool)
        return any(np.any(b[..., off] != 0) for b in self)


def mixed_s4p(modes):
    """A :class:`MixedS4p` from the mode arrays of a 4-port.

    Parameters
    ----------
    modes : linkelf.io.touchstone.MixedMode
        ``sdd``, ``sdc``, ``scd`` and ``scc``, each of shape (n_freq, 2, 2) with pair 0 on side 1 and pair 1 on
        side 2, as :func:`~linkelf.io.touchstone.mixed_mode` gives them for ports (in+, in-, out+, out-).

    Returns
    -------
    MixedS4p

    Examples
    --------
    >>> from linkelf.io.touchstone import mixed_mode
    >>> skewed = np.zeros((1, 4, 4), dtype=complex)         # in+ to out+ is 1, in- to out- is j
    >>> skewed[0, 2, 0], skewed[0, 0, 2], skewed[0, 3, 1], skewed[0, 1, 3] = 1, 1, 1j, 1j
    >>> s = mixed_s4p(mixed_mode(skewed))
    >>> complex(s.sdd.s21[0]), complex(s.scd.s21[0])
    ((0.5+0.5j), (0.5-0.5j))
    """
    def side(i, j):
        return mode_matrix(*(m[..., i, j] for m in (modes.sdd, modes.sdc, modes.scd, modes.scc)))

    return MixedS4p(side(0, 0), side(0, 1), side(1, 0), side(1, 1))


def decoupled_mixed(sdd, scc):
    """A :class:`MixedS4p` with no mode conversion: its two modes are two separate networks.

    Parameters
    ----------
    sdd, scc : S2p
        The differential and the common-mode network, the first in a reference of 2 Z0, the second of Z0 / 2.

    Returns
    -------
    MixedS4p

    Examples
    --------
    >>> s = decoupled_mixed(through_s2p(1), S2p(*(np.array([v]) for v in (0.0, 0.5, 0.5, 0.0))))
    >>> s.matrix.shape, float(s.s21[0, 0, 0]), float(s.s21[0, 1, 1]), s.converts
    ((1, 4, 4), 1.0, 0.5, False)
    """
    return MixedS4p(*(mode_matrix(d, 0.0, 0.0, c) for d, c in zip(sdd, scc)))


def through_mixed(n_freq):
    """Ideal through in both modes on ``n_freq`` frequencies.

    Parameters
    ----------
    n_freq : int
        Number of frequencies.

    Returns
    -------
    MixedS4p

    Examples
    --------
    >>> through_mixed(2).s21.shape, through_mixed(1).s21.tolist()
    ((2, 2, 2), [[[1.0, 0.0], [0.0, 1.0]]])
    """
    return decoupled_mixed(through_s2p(n_freq), through_s2p(n_freq))


def _star_matrix(a, b):
    """Redheffer star product of two networks in side blocks; the size of the blocks does not matter."""
    eye = np.eye(a.s22.shape[-1])
    back = np.linalg.inv(eye - b.s11 @ a.s22)
    forth = np.linalg.inv(eye - a.s22 @ b.s11)
    return MixedS4p(a.s11 + a.s12 @ back @ b.s11 @ a.s21, a.s12 @ back @ b.s12,
                    b.s21 @ forth @ a.s21, b.s22 + b.s21 @ forth @ a.s22 @ b.s12)


def cascade_mixed(first, second):
    """Cascade of two mixed-mode 4-ports: the star product in matrix form, element-wise over frequency.

    Mode conversion in one block reaches the next and comes back: a wave that one block turns into common
    mode passes through the next block in that mode, or reflects off it, and can be turned back into a
    differential wave. A cascade of SDD alone has none of that.

    Parameters
    ----------
    first, second : MixedS4p
        The 4-ports, ``first`` on the left; same reference impedance, broadcastable shapes.

    Returns
    -------
    MixedS4p
        With I the identity and blocks A = ``first``, B = ``second``:

        - S11 = A11 + A12 (I - B11 A22)^-1 B11 A21
        - S12 = A12 (I - B11 A22)^-1 B12
        - S21 = B21 (I - A22 B11)^-1 A21
        - S22 = B22 + B21 (I - A22 B11)^-1 A22 B12

    Notes
    -----
    When neither block converts, each mode is its own network and this is :func:`cascade_s2p` per mode, bit
    for bit. It is computed that way, because a matrix solve reaches the same numbers only to round-off.

    See Also
    --------
    cascade_s2p, MixedS4p

    Examples
    --------
    A leg skew of 90 degrees in one block, undone in the next. SDD alone says the signal halves; the two
    conversions add it back:

    >>> def skew(plus, minus):                                    # a through per leg, no reflections
    ...     thru = np.array([[[plus + minus, plus - minus], [plus - minus, plus + minus]]]) / 2
    ...     return MixedS4p(0 * thru, thru, thru, 0 * thru)
    >>> a, b = skew(1.0, 1j), skew(1j, 1.0)
    >>> float(abs(cascade_s2p(a.sdd, b.sdd).s21[0])), float(abs(cascade_mixed(a, b).sdd.s21[0]))
    (0.5, 1.0)
    """
    if first.converts or second.converts:
        return _star_matrix(first, second)
    return decoupled_mixed(cascade_s2p(first.sdd, second.sdd), cascade_s2p(first.scc, second.scc))


# ------------------------------------------------------------------ S-parameter interpolation

def lin_interp(x, y, x_query):
    """Piecewise-linear interpolation that extrapolates along the end segments.

    Parameters
    ----------
    x : array_like
        Increasing sample positions (at least two).
    y : array_like
        Values at ``x``.
    x_query : array_like
        Query positions, inside or outside ``x``.

    Returns
    -------
    numpy.ndarray
        Interpolated values, same shape as ``x_query``.

    Examples
    --------
    >>> lin_interp([0.0, 1.0, 2.0], [0.0, 1.0, 4.0], [-1.0, 0.5, 3.0]).tolist()
    [-1.0, 0.5, 7.0]
    """
    x, y, x_query = (np.asarray(v, dtype=float) for v in (x, y, x_query))
    seg = np.clip(np.searchsorted(x, x_query, side="right") - 1, 0, len(x) - 2)
    t = (x_query - x[seg]) / (x[seg + 1] - x[seg])
    return y[seg] * (1 - t) + y[seg + 1] * t


def unwrapped_phase_rad(s):
    """Continuous phase of a complex response along its last axis.

    Parameters
    ----------
    s : array_like
        Complex response over frequency.

    Returns
    -------
    numpy.ndarray
        Phase in rad. The unwrap correction is rounded to whole turns, so no round-off drift builds up
        along a long delay, and the phase of a (signed) zero is 0.

    Examples
    --------
    >>> unwrapped_phase_rad(np.exp(-1j * np.array([0.0, 3.0, 6.0]))).round(12).tolist()
    [0.0, -3.0, -6.0]
    """
    s = np.asarray(s)
    raw = np.where(s == 0, 0.0, np.angle(s))
    turns = np.unwrap(raw) - raw
    return raw + 2 * np.pi * np.round(turns / (2 * np.pi))


def group_delay_s(f_hz, s):
    """Group delay of a complex response, -d(phase) / d(omega), by central differences on its grid.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz, two or more.
    s : array_like
        Complex response on ``f_hz``.

    Returns
    -------
    numpy.ndarray
        Group delay in s. A point where ``s`` is 0 has no phase, so it and its neighbours are NaN.

    Examples
    --------
    >>> f = np.array([0.0, 1e9, 2e9, 3e9])
    >>> (group_delay_s(f, np.exp(-2j * np.pi * f * 25e-12)) * 1e12).round(9).tolist()
    [25.0, 25.0, 25.0, 25.0]
    """
    s = np.asarray(s)
    delay = -np.gradient(unwrapped_phase_rad(s), np.asarray(f_hz, dtype=float)) / (2 * np.pi)
    zero = s == 0
    return np.where(zero | np.r_[zero[1:], False] | np.r_[False, zero[:-1]], np.nan, delay)


def _line_value(f_hz, y, f_eval_hz):
    return np.polyval(np.polyfit(f_hz, y, 1), f_eval_hz)


def interp_magnitude(f_in_hz, mag, f_out_hz, log_domain=False, dc_rule="extrapolate", hf_rule="extrapolate",
                     n_lf_fit=10):
    """Magnitude on a new frequency grid, interpolated in the linear or log10 domain.

    Parameters
    ----------
    f_in_hz : array_like
        Measured frequencies in Hz, increasing.
    mag : array_like
        Measured magnitude |S| at ``f_in_hz``.
    f_out_hz : array_like
        Output frequencies in Hz, increasing.
    log_domain : bool, default False
        Interpolate log10(mag) rather than mag.
    dc_rule : {"extrapolate", "trend", "ac_coupled"}
        Below ``f_in_hz[0]`` (only when it is above 0): extend the first segment; "trend" anchors DC on
        a straight line through the lowest ``n_lf_fit`` points; "ac_coupled" anchors DC at -100 (in the
        interpolation domain) when the first point is below -20 dB.
    hf_rule : {"extrapolate", "hold", "trend", "trend_log_tail"}
        Above ``f_in_hz[-1]``: extend the last segment; "hold" the last value; "trend" anchors
        ``f_out_hz[-1]`` on a straight line through the upper half of the data, capped at the last
        value (and floored at machine epsilon in the linear domain); "trend_log_tail" is "trend" with
        geometric interpolation in the tail.
    n_lf_fit : int, default 10
        Points in the low-frequency trend.

    Returns
    -------
    numpy.ndarray
        Magnitude on ``f_out_hz``.

    Notes
    -----
    |S| is taken as given, and the trend lines are fitted with :func:`numpy.polyfit`.

    See Also
    --------
    interp_phase, lin_interp

    Examples
    --------
    >>> interp_magnitude(np.array([1.0, 2.0]), np.array([1.0, 0.5]), np.array([2.0, 3.0]),
    ...                  hf_rule="hold").tolist()
    [0.5, 0.5]
    """
    f_in_hz, mag, f_out_hz = (np.asarray(v, dtype=float) for v in (f_in_hz, mag, f_out_hz))
    with np.errstate(divide="ignore"):
        y = np.log10(mag) if log_domain else mag
    x_ext, y_ext = f_in_hz, y
    if f_in_hz[0] > 0 and dc_rule == "trend":
        dc_value = _line_value(f_in_hz[:n_lf_fit], y[:n_lf_fit], 0.0)
        x_ext, y_ext = np.r_[0.0, x_ext], np.r_[dc_value, y_ext]
    elif f_in_hz[0] > 0 and dc_rule == "ac_coupled" and 20 * np.log10(mag[0]) < -20:
        x_ext, y_ext = np.r_[0.0, x_ext], np.r_[-100.0, y_ext]
    tail_anchor = None
    if f_in_hz[-1] < f_out_hz[-1] and hf_rule.startswith("trend"):
        upper = int(np.floor(len(f_in_hz) / 2 + 0.5)) - 1
        hf_value = _line_value(f_in_hz[upper:], y[upper:], f_out_hz[-1])
        eps = float(np.finfo(float).eps)
        if (10**hf_value if log_domain else hf_value) > mag[-1]:
            hf_value, tail_anchor = y[-1], mag[-1]
        elif not log_domain and hf_value < eps:
            hf_value, tail_anchor = eps, np.finfo(float).tiny
        x_ext, y_ext = np.r_[x_ext, f_out_hz[-1]], np.r_[y_ext, hf_value]
    out = lin_interp(x_ext, y_ext, f_out_hz)
    out = 10.0**out if log_domain else out
    beyond = f_out_hz > f_in_hz[-1]
    if hf_rule == "hold":
        return np.where(beyond, mag[-1], out)
    if hf_rule == "trend_log_tail":
        if tail_anchor is None:
            raise ValueError("no capped high-frequency trend to anchor the log tail")
        return np.where(beyond, np.exp(lin_interp(x_ext, np.log(np.r_[y_ext[:-1], tail_anchor]), f_out_hz)), out)
    return out


def _gd_trend(group_delay):
    """Mean group delay of the samples within one standard deviation of the median; the median when no
    sample is (all equal, e.g. over a run of exact zeros)."""
    median = np.median(group_delay)
    near = np.abs(group_delay - median) < np.std(group_delay, ddof=1)
    return np.mean(group_delay[near]) if near.any() else median


#: the measured points the phase's low-frequency group-delay repair rebuilds by default (:func:`interp_phase`'s ``n_lf_repair``)
LF_REPAIR_POINTS = 10


def interp_phase(f_in_hz, phase_rad, f_out_hz, dc_rule="extrapolate", hf_rule="extrapolate", lf_gd_repair=False,
                 n_lf_repair=LF_REPAIR_POINTS, n_lf_gd=50, n_hf_gd=51):
    """Phase on a new frequency grid, linear between the measured points.

    Parameters
    ----------
    f_in_hz : array_like
        Measured frequencies in Hz, increasing.
    phase_rad : array_like
        Unwrapped phase at ``f_in_hz`` (see :func:`unwrapped_phase_rad`).
    f_out_hz : array_like
        Output frequencies in Hz, increasing.
    dc_rule : str
        "extrapolate" extends the first segment; "offset_first" subtracts the first output value;
        "zero_first" sets the first output to 0; "anchor_zero" adds a (0, 0) point; "anchor_shift_secant"
        and "anchor_shift_trend" add it after shifting the phase so that the first secant or the
        low-frequency group-delay trend passes through it. The anchors apply only when
        ``f_in_hz[0] != 0``.
    hf_rule : str
        Above ``f_in_hz[-1]``: "extrapolate" extends the last segment; "gd_ramp" continues at the
        high-frequency group-delay trend (mean of the last ``n_hf_gd`` group delays within one standard
        deviation of their median); "median_gd" anchors ``f_out_hz[-1]`` at the median group delay.
    lf_gd_repair : bool, default False
        Rebuild the lowest ``n_lf_repair`` points from the low-frequency group-delay trend (first
        ``n_lf_gd`` group delays), a repair for poor low-frequency measurements. The repaired points are
        drawn back from the first point above them, so the data needs at least ``n_lf_repair + 1``
        points: a shorter grid has no measured point to hold the repair to, and is refused.
    n_lf_repair, n_lf_gd, n_hf_gd : int
        Point counts of the repair and the trends.

    Returns
    -------
    numpy.ndarray
        Phase in rad on ``f_out_hz``.

    Raises
    ------
    ValueError
        ``lf_gd_repair`` on a grid of ``n_lf_repair`` points or fewer, with the least number of points it needs.

    Notes
    -----
    The low-frequency repair and the group-delay extrapolation are data-repair choices. When all the
    trend's group delays are equal (data ending in exact zeros), the trend is that common group delay.

    See Also
    --------
    interp_magnitude, unwrapped_phase_rad

    Examples
    --------
    >>> f = np.array([1.0, 2.0, 3.0])
    >>> interp_phase(f, -f, np.array([0.0, 1.5, 4.0]), dc_rule="anchor_zero").tolist()
    [0.0, -1.5, -4.0]
    >>> interp_phase(f, -f, f, lf_gd_repair=True)
    Traceback (most recent call last):
    ValueError: the phase's low-frequency group-delay repair rebuilds the lowest 10 points from the first point above them, so it needs at least 11 points; this grid has 3: give the data more points, or extension rules without the repair
    """
    f_in_hz, f_out_hz = np.asarray(f_in_hz, dtype=float), np.asarray(f_out_hz, dtype=float)
    if lf_gd_repair and f_in_hz.size <= n_lf_repair:                 # no measured point above the repaired ones
        raise ValueError(f"the phase's low-frequency group-delay repair rebuilds the lowest {n_lf_repair} points from the first point "
                         f"above them, so it needs at least {n_lf_repair + 1} points; this grid has {f_in_hz.size}: give the data more "
                         "points, or extension rules without the repair")
    group_delay = -np.diff(phase_rad) / np.diff(f_in_hz)
    x, y = f_in_hz, np.array(phase_rad, dtype=float)
    if lf_gd_repair:
        y[:n_lf_repair] = y[n_lf_repair] + _gd_trend(group_delay[:n_lf_gd]) * (x[n_lf_repair] - x[:n_lf_repair])
    if x[0] != 0 and dc_rule.startswith("anchor"):
        shift = 0.0
        if dc_rule == "anchor_shift_secant":
            shift = y[0] - (y[1] - y[0]) / (x[1] - x[0]) * x[0]
        elif dc_rule == "anchor_shift_trend":
            shift = y[0] + _gd_trend(group_delay[:n_lf_gd]) * x[0]
        x, y = np.r_[0.0, x], np.r_[0.0, y - shift]
    if hf_rule == "median_gd" and f_out_hz[-1] > x[-1]:
        hf_value = y[-1] - np.median(-np.diff(y) / np.diff(x)) * (np.max(f_out_hz) - np.max(x))
        x, y = np.r_[x, f_out_hz[-1]], np.r_[y, hf_value]
    out = lin_interp(x, y, f_out_hz)
    beyond = np.flatnonzero(f_out_hz > f_in_hz[-1])
    if hf_rule == "gd_ramp" and beyond.size:
        knee = beyond[0] - 1
        out[beyond] = out[knee] - (f_out_hz[beyond] - f_out_hz[knee]) * _gd_trend(group_delay[-n_hf_gd:])
    if dc_rule == "offset_first":
        return out - out[0]
    if dc_rule == "zero_first":
        out[0] = 0.0
    return out


def taper_and_pad(h, f_hz, f_edge_hz, taper_span_hz):
    """Taper a response with a raised cosine on one side of an edge frequency, zero beyond the taper.

    Parameters
    ----------
    h : array_like
        Response on ``f_hz``.
    f_hz : array_like
        Frequencies in Hz.
    f_edge_hz : float
        Edge frequency (typically the last measured frequency).
    taper_span_hz : float
        Taper width; positive places the taper above ``f_edge_hz``, negative below it, 0 means none.

    Returns
    -------
    numpy.ndarray
        Tapered response, 0 above the taper.

    See Also
    --------
    linkelf.core.operators.filters.tukey_response

    Examples
    --------
    >>> taper_and_pad(np.ones(4), np.array([0.0, 1.0, 1.5, 3.0]), 1.0, 1.0).tolist()
    [1.0, 1.0, 0.5, 0.0]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    start, stop = sorted((f_edge_hz, f_edge_hz + taper_span_hz))
    tapered = h * tukey_response(f_hz, start, stop) if taper_span_hz != 0 else h
    return np.where(f_hz > stop, 0.0, tapered)
