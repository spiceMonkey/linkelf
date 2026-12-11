"""Difference parameters through a test fixture: the TP0v and TP5v methods of IEEE Std 802.3ck-2022 Annex 163A.

A KR transmitter is measured at TP0v, the far end of a test fixture, and a KR receiver at TP5v, the near end of one; the fixture
is the measuring laboratory's and differs from one to the next. Annex 163A takes it out of the verdict: it computes what a
reference transmitter (or receiver) and a reference package would give through the same fixture, and judges the device by the
difference. 802.3ck-2022 Clause 163 and P802.3dj D3.3 Clause 178 (a draft) invoke it with their numbers (Table 163-11;
Tables 178-14 and 178-15 with the exceptions of 178.9.2.5); :mod:`linkelf.profiles.tx_characterization` holds them, and
:func:`linkelf.system.tx_characterization.run_tx_characterization` runs a transmitter through them.

**The reference side** (163A.3.1), from the measured fixture S^(fixt):

- the reference package S^(tp), a device package model of 93A.1.2 as 802.3ck-2022 amends it (Equations (93A-15a) and
  (93A-16b): device capacitance, series inductance, bump capacitance, one or more transmission lines, board capacitance;
  :class:`DevicePackage`, :func:`device_package_s2p`);
- the reference channel S^(0) = cascade(S^(tp), S^(fixt)) (Equation (163A-1), :func:`tx_reference_channel`), its port 1 the die,
  its port 2 TP0v;
- the full path H^(0)(f) = H_t(f) H_21(f) H_BT(f) (Equation (163A-2), :func:`reference_transfer`): H_21 of Equation (93A-18)
  with Gamma_1 of Equation (93A-17) (R_0 = 50 ohm, R_d from the clause) and Gamma_2 = 0, H_t of Equation (93A-46) with the
  clause's T_r, and the fourth-order Bessel-Thomson response of Equation (52-2) with its 3 dB frequency at the clause's f_r;
- the pulse h(t) of 93A.1.5 with the clause's A_v and f_b (:func:`reference_pulse`); v_peak^(ref), its maximum, and v_f^(ref)
  by Equation (163A-3): the mean of M N_v samples one UI / M apart, starting D_p + 1/2 UI before the peak
  (:func:`reference_steady_state`);
- the transition time T_r^(ref) (163A.3.1.3): the step response u(t) = sum over i >= 0 of h(t - i T_b) (Equation (163A-4),
  :func:`step_response`), then T_80 - T_20, the times it reaches 80 % and 20 % of v_f^(ref) (Equation (163A-5),
  :func:`transition_time`);
- ERL^(ref) (163A.3.1.2): the reflection at TP0v with the die terminated in R_d, Equation (93A-7) with s_22^(x) = Gamma_1
  (:func:`terminated_reflection`), then 93A.5 with the clause's numbers
  (:func:`~linkelf.core.analysis.tdr.reflection_erl`).

Where the clause lists more than one package (Test 1 and Test 2, or a draft's class), v_f, v_peak and T_r come from the longest
trace and ERL^(ref) is the least over every package (:func:`tx_reference`).

**The differences** (163A.3.2, :func:`tx_differences`): v_f^(meas) and v_peak^(meas) of the linear fit pulse p(k) at preset 1
(Equation (163A-7) is :func:`~linkelf.core.analysis.tx_characterization.steady_state`'s v_f), then dv_f = v_f^(meas) - v_f^(ref)
(Equation (163A-6)), dR_peak = v_peak^(meas) / v_f^(meas) - v_peak^(ref) / v_f^(ref) (Equations (163A-8) to (163A-10)) and
dERL = ERL^(meas) - ERL^(ref) (Equation (163A-11)), ERL^(meas) by 93A.5 from the device's measured reflection at TP0v. The
measured pulse's transition time read by 163A.3.1.3's method, its step response against v_f^(meas) (:func:`fit_transition_time`), is the measured side of the package model's T_r in 802.3ck-2022 163.9.3.5 e) as LinkElf reads it.

**The receiver** (163A.4, :func:`rx_reference`): the reference channel the other way round, S^(0) = cascade(S^(fixt), S^(rp))
(Equation (163A-12), :func:`rx_reference_channel`, S^(rp) the package with its board side first, Equation (93A-16b)), its port 1
TP5v; ERL^(ref) at TP5v with the die terminated in R_d and T_fx = 0 (163A.4.1.1), the least over the packages; dERL as for
the transmitter.

Every Annex 93A equation is the function the statistical engine uses for it: :func:`~linkelf.core.signal.analog.sparams.cascade_s2p`
(Equations (93A-4) to (93A-7)), :func:`~linkelf.core.signal.analog.channel.package_chain_s2p` (93A.1.2),
:func:`~linkelf.core.signal.analog.channel.termination_reflection` and :func:`~linkelf.core.signal.analog.channel.voltage_transfer`
(Equations (93A-17), (93A-18)), :func:`~linkelf.core.signal.analog.filters.gaussian_response` (Equation (93A-46)),
:func:`~linkelf.core.signal.analog.network.impulse_of_response` and :func:`~linkelf.core.operators.transforms.drive_response`
(93A.1.5), :func:`~linkelf.core.analysis.tdr.reflection_erl` (93A.5).

Units: S-parameters in a single-ended reference ``z0_ohm`` (the fixture's: 50 ohm, a differential 100 ohm); times in s,
frequencies in Hz, voltages in V.
"""

from __future__ import annotations

from typing import Mapping, NamedTuple

import numpy as np

from linkelf.core.analysis.tdr import ErlSettings, ReflectionErl, reflection_erl
from linkelf.core.analysis.tx_characterization import steady_state
from linkelf.core.operators.filters import bessel_thomson_zpk, butterworth_zpk, zpk_response
from linkelf.core.operators.transforms import drive_response
from linkelf.core.signal.analog.channel import package_chain_s2p, reverse_s2p, termination_reflection, voltage_transfer
from linkelf.core.signal.analog.filters import gaussian_response
from linkelf.core.signal.analog.network import ResponseRules, impulse_of_response
from linkelf.core.signal.analog.sparams import S2p, cascade_s2p

__all__ = ["DevicePackage", "PackageSegments", "ReferenceTransmitter", "ReferenceSteadyState", "TransitionTime", "TxReference", "RxReference",
           "TxDifferences", "REFERENCE_PULSE_RULES", "package_segments", "device_package_s2p", "longest_package", "tx_reference_channel",
           "rx_reference_channel", "terminated_reflection", "reference_transfer", "reference_pulse", "reference_steady_state",
           "step_response", "transition_time", "FitTransitionTime", "fit_transition_time", "fixture_delay_s", "tx_reference",
           "rx_reference", "difference_steady_state",
           "difference_peak_ratio", "difference_erl", "tx_differences"]

#: 3 dB frequency of the fourth-order Bessel-Thomson prototype 105 / theta_4(s), rad/s: Equation (52-2)'s 2.114, unrounded
_BT4_3DB = 2.1139176749042154

#: How the reference path's H^(0)(f) leaves its grid for the pulse: the whole record kept (93A.1.5 NOTE 2 asks for every
#: significant part of the pulse, and v_f sums N_v UI of it), the rest
#: :class:`~linkelf.core.signal.analog.network.ResponseRules`' defaults.
REFERENCE_PULSE_RULES = ResponseRules(truncation_threshold=0.0)


# ------------------------------------------------------------------ the reference package (93A.1.2)

class DevicePackage(NamedTuple):
    """A device package model of IEEE 802.3 93A.1.2 as amended by IEEE Std 802.3ck-2022, die side first.

    Attributes
    ----------
    c_d_f : tuple of float
        The device capacitance C_d per stage, die side first, in F: one stage in 802.3ck-2022 (Equation (93A-15a)); the three
        stages of P802.3dj D3.3's device termination model (Table 178-14).
    l_s_h : tuple of float
        The series inductance L_s after each C_d, in H (0: none).
    c_b_f : float
        The bump capacitance C_b, after the last stage, in F (0: none).
    lines : tuple of (float, float)
        Each transmission line's length z_p in mm and differential characteristic impedance Z_c in ohm, die side first
        (z_p, Z_c), then (z_p2, Z_c2), ... (Equation (93A-16b)).
    c_p_f : float
        The package capacitance at the package-to-board interface C_p, in F.
    gamma_coeffs_per_mm : tuple of float
        (gamma_0, a_1, a_2) of Equations (93A-9) to (93A-11): 1/mm, sqrt(ns)/mm, ns/mm.
    tau_ns_per_mm : float
        tau, the lines' delay in ns/mm.
    name : str, default ""
        The package's name in its clause ("Test 1", "Test 2", "class A, Test 1", ...).
    """

    c_d_f: tuple
    l_s_h: tuple
    c_b_f: float
    lines: tuple
    c_p_f: float
    gamma_coeffs_per_mm: tuple
    tau_ns_per_mm: float
    name: str = ""

    @property
    def trace_mm(self) -> float:
        """The package's trace length: its lines' lengths summed, in mm."""
        return float(sum(float(z) for z, _ in self.lines))


def device_package_s2p(f_hz, package: DevicePackage, z0_ohm=50.0) -> S2p:
    """A device package's S-parameters, die side at port 1: Equations (93A-15a) and (93A-16b) of IEEE Std 802.3ck-2022.

    The elements in their order from the die: C_d of the first stage, its L_s, the next stages' C_d and L_s, C_b, the lines,
    C_p (each shunt capacitance by Equation (93A-8), each inductance by Equation (93A-9a), each line by Equations (93A-12) to
    (93A-14)), cascaded by :func:`~linkelf.core.signal.analog.channel.package_chain_s2p`. The receiver's package S^(rp) is the
    same network seen from its board side (:func:`~linkelf.core.signal.analog.channel.reverse_s2p`).

    The stages of P802.3dj D3.3's device termination model (Table 178-14) are chained the same way, as the draft's transmitter
    model of 178A.1.4 assembles them: the device termination of 178A.1.4.1 (each stage C_d then L_s, stage 1 at the die, then
    C_b: Equations (178A-9) and (178A-10)), then the device package of 178A.1.4.2 (the lines from the die, then C_p: Equation
    (178A-11)), cascaded by Equation (178A-7). The optional partial host channel of 178A.1.4.3 (Equation (178A-8)) is not part
    of the reference package: the fixture is measured from TP0 (163A.3.1).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    package : DevicePackage
    z0_ohm : float, default 50
        The single-ended reference resistance R_0 of the S-parameters.

    Returns
    -------
    S2p

    Raises
    ------
    ValueError
        No stage, no line, or a different number of C_d and L_s.

    Examples
    --------
    With nothing in it the package is a line: matched at 2 R_0, a pure delay of z_p tau:

    >>> p = DevicePackage((0.0,), (0.0,), 0.0, ((10.0, 100.0),), 0.0, (0.0, 0.0, 0.0), 0.006)
    >>> s = device_package_s2p([1e9], p)
    >>> round(abs(complex(s.s11[0])), 12), round(float(np.angle(s.s21[0])), 6), round(-2 * np.pi * 1e9 * 10 * 0.006e-9, 6)
    (0.0, -0.376991, -0.376991)
    """
    s = package_segments(package)
    return package_chain_s2p(np.asarray(f_hz, dtype=float), s.length_mm, s.c_pad_f, s.c_ball_f, s.z_pkg_ohm, float(z0_ohm),
                             tuple(package.gamma_coeffs_per_mm), float(package.tau_ns_per_mm), s.l_comp_h, s.c_bump_f)


class PackageSegments(NamedTuple):
    """A device package as the segments of :func:`~linkelf.core.signal.analog.channel.package_chain_s2p` (and of the
    :class:`~linkelf.blocks.network.PackageNetwork` block), die side first: per segment the trace length, pad, ball and bump
    capacitances, trace impedance and series inductance."""

    length_mm: tuple
    c_pad_f: tuple
    c_ball_f: tuple
    z_pkg_ohm: tuple
    l_comp_h: tuple
    c_bump_f: tuple


def package_segments(package: DevicePackage) -> PackageSegments:
    """A device package's elements as segments, die side first: each stage but the last (C_d, L_s), the last stage with C_b and
    the first line, each further line, and C_p alone; a segment's unused parts are 0 and left out.

    Raises
    ------
    ValueError
        No stage, no line, or a different number of C_d and L_s.

    Examples
    --------
    >>> p = DevicePackage((1e-13,), (1e-10,), 3e-14, ((12.0, 87.5), (1.8, 92.5)), 8e-14, (0, 0, 0), 0.006)
    >>> s = package_segments(p)
    >>> s.length_mm, s.c_pad_f, s.c_ball_f, s.c_bump_f
    ((12.0, 1.8, 0.0), (1e-13, 0.0, 0.0), (0.0, 0.0, 8e-14), (3e-14, 0.0, 0.0))
    """
    c_d, l_s = tuple(float(x) for x in package.c_d_f), tuple(float(x) for x in package.l_s_h)
    lines = tuple((float(z), float(zc)) for z, zc in package.lines)
    if not c_d or len(l_s) != len(c_d) or not lines:
        raise ValueError(f"a package has at least one stage, an L_s per C_d and at least one line; not {len(c_d)} C_d, "
                         f"{len(l_s)} L_s, {len(lines)} lines")
    k, n, z_any = len(c_d), len(lines), lines[0][1]
    return PackageSegments(tuple([0.0] * (k - 1) + [lines[0][0]] + [z for z, _ in lines[1:]] + [0.0]),
                           tuple(list(c_d) + [0.0] * n),
                           tuple([0.0] * (k + n - 1) + [float(package.c_p_f)]),
                           tuple([z_any] * (k - 1) + [zc for _, zc in lines] + [z_any]),
                           tuple(list(l_s) + [0.0] * n),
                           tuple([0.0] * (k - 1) + [float(package.c_b_f)] + [0.0] * n))


def longest_package(packages) -> DevicePackage:
    """The package with the longest trace (:attr:`DevicePackage.trace_mm`; the first of equals): where a clause lists more than one
    set of reference package parameters, v_f^(ref), v_peak^(ref) and T_r^(ref) take it (163A.3.1.1, 163A.3.1.3).

    Examples
    --------
    >>> a = DevicePackage((0.0,), (0.0,), 0.0, ((12.0, 87.5), (1.8, 92.5)), 0.0, (0, 0, 0), 0.006, "Test 1")
    >>> longest_package([a, a._replace(lines=((31.0, 87.5), (1.8, 92.5)), name="Test 2")]).name
    'Test 2'
    """
    packages = list(packages.values() if isinstance(packages, Mapping) else packages)
    if not packages:
        raise ValueError("give at least one package")
    return max(packages, key=lambda p: p.trace_mm)


# ------------------------------------------------------------------ the reference channels (163A-1, 163A-12)

def tx_reference_channel(package: S2p, fixture: S2p) -> S2p:
    """The transmitter's reference channel S^(0) = cascade(S^(tp), S^(fixt)) (Equation (163A-1)): port 1 the die, port 2 TP0v.

    Parameters
    ----------
    package : S2p
        The reference package, die side at port 1 (:func:`device_package_s2p`).
    fixture : S2p
        The fixture from TP0 (port 1) to TP0v (port 2), in the same reference and on the same frequencies.

    Examples
    --------
    >>> one, zero = np.ones(1), np.zeros(1)
    >>> s = tx_reference_channel(S2p(zero, one, one, 0.2 * one), S2p(0.1 * one, 0.5 * one, 0.5 * one, zero))
    >>> round(float(s.s21[0].real), 6), round(float(s.s22[0].real), 6)
    (0.510204, 0.05102)
    """
    return cascade_s2p(package, fixture)


def rx_reference_channel(fixture: S2p, package: S2p) -> S2p:
    """The receiver's reference channel S^(0) = cascade(S^(fixt), S^(rp)) (Equation (163A-12)): port 1 TP5v, port 2 the die.

    Parameters
    ----------
    fixture : S2p
        The fixture from TP5v (port 1) to TP5 (port 2).
    package : S2p
        The reference package, die side at port 1 as :func:`device_package_s2p` gives it; S^(rp) is it seen from the board side
        (Equation (93A-16b)).

    Examples
    --------
    The die end of a package that reflects only at its die is the far end of the receiver's reference channel:

    >>> one, zero = np.ones(1), np.zeros(1)
    >>> s = rx_reference_channel(S2p(zero, one, one, zero), S2p(0.2 * one, one, one, zero))
    >>> round(float(s.s11[0].real), 6), round(float(s.s22[0].real), 6)
    (0.0, 0.2)
    """
    return cascade_s2p(fixture, reverse_s2p(package))


def terminated_reflection(s: S2p, r_d_ohm, z0_ohm=50.0):
    """The reflection at port 2 of a 2-port whose port 1 is terminated in R_d: Equation (93A-7) with s_22^(x) = Gamma_1 of
    Equation (93A-17), s_ij^(y) the 2-port's (163A.3.1.2).

    For the transmitter, ``s`` is S^(0) of Equation (163A-1) and the result is the reflection at TP0v. For the receiver, the
    reflection at TP5v is that of S^(0) of Equation (163A-12) seen from TP5v, so ``s`` is that channel reversed (TP5v at port 2,
    the die at port 1); 163A.4.1.1 points to the same Equation (93A-7), and its figure (Figure 163A-4) puts R_d at the die.

    Parameters
    ----------
    s : S2p
        Port 1 the die, port 2 the port measured.
    r_d_ohm : float
        The die's single-ended termination resistance R_d.
    z0_ohm : float, default 50
        The single-ended reference resistance R_0 of ``s`` (163A.3.1.2 sets it to 50 ohm).

    Returns
    -------
    numpy.ndarray
        s_22 + s_12 s_21 Gamma_1 / (1 - s_11 Gamma_1).

    Examples
    --------
    A through ending in 75 ohm reflects (75 - 50) / (75 + 50) at its other port:

    >>> one, zero = np.ones(1), np.zeros(1)
    >>> round(float(terminated_reflection(S2p(zero, one, one, zero), 75.0)[0].real), 12)
    0.2
    """
    s11 = np.asarray(s.s11)
    gamma = termination_reflection(float(r_d_ohm), float(z0_ohm))
    zero = np.zeros(np.shape(s11))
    return cascade_s2p(S2p(zero, zero, zero, zero + gamma), s).s22


# ------------------------------------------------------------------ the reference pulse and its numbers (163A.3.1.1, 163A.3.1.3)

class ReferenceTransmitter(NamedTuple):
    """The reference transmitter of 163A.3.1, as the invoking clause gives it.

    Attributes
    ----------
    baud_hz : float
        f_b.
    samples_per_ui : int
        M.
    r_d_ohm : float
        R_d, the die's single-ended termination resistance.
    t_r_s : float
        T_r of H_t (Equation (93A-46)), in s.
    f_r_hz : float or None
        The 3 dB frequency of H_BT (Equation (52-2)), in Hz; None leaves H_BT out (for checks of the method).
    a_v_v : float
        A_v, the pulse's amplitude (93A.1.5), in V.
    n_v : int
        N_v, the UI that v_f sums.
    d_p : int
        D_p, the linear fit pulse delay, in UI.
    r0_ohm : float, default 50
        R_0 of Equation (93A-17); 163A.3.1.1 sets it to 50 ohm.
    """

    baud_hz: float
    samples_per_ui: int
    r_d_ohm: float
    t_r_s: float
    f_r_hz: float | None
    a_v_v: float
    n_v: int
    d_p: int
    r0_ohm: float = 50.0


def reference_transfer(s0: S2p, f_hz, r_d_ohm, t_r_s, f_r_hz, *, r0_ohm=50.0):
    """The full signal path H^(0)(f) = H_t(f) H_21(f) H_BT(f) of Equation (163A-2).

    H_21 is Equation (93A-18) on S^(0) with Gamma_1 of Equation (93A-17) (R_d against R_0) and Gamma_2 = 0
    (:func:`~linkelf.core.signal.analog.channel.voltage_transfer`); H_t is Equation (93A-46) with T_r
    (:func:`~linkelf.core.signal.analog.filters.gaussian_response`); H_BT is the fourth-order Bessel-Thomson response of Equation
    (52-2) with its 3 dB frequency at f_r (:func:`~linkelf.core.operators.filters.bessel_thomson_zpk`).

    Parameters
    ----------
    s0 : S2p
        The reference channel, die at port 1 (:func:`tx_reference_channel`).
    f_hz : array_like
    r_d_ohm, t_r_s : float
    f_r_hz : float or None
        None leaves H_BT out.
    r0_ohm : float, default 50

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    A matched through: H^(0) is 1 at DC; at f_r, H_BT's 3 dB and H_t's exp(-2 (pi f_r T_r / 1.6832)^2), 5.45 dB:

    >>> one, zero = np.ones(2), np.zeros(2)
    >>> h = reference_transfer(S2p(zero, one, one, zero), [0.0, 40e9], 50.0, 7.5e-12, 40e9)
    >>> round(abs(complex(h[0])), 12), round(float(20 * np.log10(abs(h[1]))), 2)
    (1.0, -8.46)
    """
    f = np.asarray(f_hz, dtype=float)
    h21 = voltage_transfer(s0, termination_reflection(float(r_d_ohm), float(r0_ohm)), 0.0)
    h = gaussian_response(f / 1e9, float(t_r_s) * 1e9) * h21
    if f_r_hz is not None:
        h = h * zpk_response(f, bessel_thomson_zpk(float(f_r_hz) / _BT4_3DB, 4))
    return h


def reference_pulse(h0, f_hz, baud_hz, samples_per_ui, a_v_v, *, rules=REFERENCE_PULSE_RULES) -> np.ndarray:
    """The pulse response h(t) of 93A.1.5 from a transfer function: the response to a rectangular pulse of one UI and height A_v,
    M samples per UI from t = 0.

    The transfer function's impulse response at T_b / M (:func:`~linkelf.core.signal.analog.network.impulse_of_response`, under
    ``rules``) driven by M ones (:func:`~linkelf.core.operators.transforms.drive_response`), times A_v: the discrete form of
    Equations (93A-23) and (93A-24), as the statistical engine forms its pulses. The impulse response is given M - 1 zeros
    first, so the pulse holds the whole drive however short the response.

    Parameters
    ----------
    h0 : array_like
        H^(0)(f) on ``f_hz`` (:func:`reference_transfer`).
    f_hz : array_like
        Uniform frequencies in Hz, at least three; their step sets the record's length, 1 / step.
    baud_hz : float
    samples_per_ui : int
    a_v_v : float
    rules : ResponseRules, default REFERENCE_PULSE_RULES

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    An all-pass gives the rectangle itself:

    >>> f = np.linspace(0.0, 8e9, 9)
    >>> reference_pulse(np.ones(9, dtype=complex), f, 4e9, 4, 0.5).round(12).tolist()
    [0.5, 0.5, 0.5, 0.5]
    """
    m = int(samples_per_ui)
    ir = impulse_of_response(np.asarray(h0), f_hz, 1.0 / (float(baud_hz) * m), rules).ir
    return float(a_v_v) * drive_response(np.r_[ir, np.zeros(m - 1)], np.ones(m))


class ReferenceSteadyState(NamedTuple):
    """v_f^(ref) (Equation (163A-3)), v_peak^(ref) and their ratio R_peak^(ref) (Equation (163A-10)) of a reference pulse;
    ``peak_index``, the sample of t_max; ``window``, the M N_v samples that Equation (163A-3) averages."""

    vf: float
    vpeak: float
    rpeak: float
    peak_index: int
    window: np.ndarray


def reference_steady_state(pulse, samples_per_ui, n_v, d_p) -> ReferenceSteadyState:
    """v_f^(ref) and v_peak^(ref) of a reference pulse h(t) (163A.3.1.1).

    v_peak^(ref) is the maximum of h(t), at t_max; v_f^(ref) = (1 / M) sum over i = 1 to M N_v of h(t_max + (i / M - D_p - 1/2)
    T_b) (Equation (163A-3)): the N_v UI starting D_p + 1/2 UI before the peak, where the linear fit pulse of the measured side
    has its own (its UI D_p holds the symbol's response, 85.8.3.3.5). With h sampled M per UI and M even, every instant is a
    sample; with M odd they fall half a sample off and are read by linear interpolation.

    Parameters
    ----------
    pulse : array_like
        h(t), M samples per UI.
    samples_per_ui : int
        M.
    n_v, d_p : int
        N_v and D_p.

    Returns
    -------
    ReferenceSteadyState

    Raises
    ------
    ValueError
        The window reaching before the record's first sample or after its last; N_v below 1 or D_p below 0.

    Examples
    --------
    >>> p = np.r_[np.zeros(8), 0.25, 0.75, 1.0, 0.75, 0.5, 0.5, np.zeros(6)]       # M = 2
    >>> r = reference_steady_state(p, 2, 4, 1)
    >>> r.vf, r.vpeak, r.peak_index, r.window.tolist()
    (1.875, 1.0, 10, [0.25, 0.75, 1.0, 0.75, 0.5, 0.5, 0.0, 0.0])
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m, n_v, d_p = int(samples_per_ui), int(n_v), int(d_p)
    if m < 1 or n_v < 1 or d_p < 0:
        raise ValueError(f"M and N_v are at least 1 and D_p at least 0; not M = {m}, N_v = {n_v}, D_p = {d_p}")
    i_max = int(np.argmax(p))
    x = i_max + np.arange(1, m * n_v + 1) - m * (d_p + 0.5)
    if x[0] < 0 or x[-1] > p.size - 1:
        raise ValueError(f"Equation (163A-3)'s window, {d_p + 0.5} UI before the peak to {n_v - d_p - 0.5} UI after it, leaves the "
                         f"pulse's record (its peak at sample {i_max} of {p.size}): give the reference channel more delay or the "
                         "record more length (a finer frequency step)")
    window = p[x.astype(int)] if np.all(x == np.round(x)) else np.interp(x, np.arange(p.size), p)
    vf = float(window.sum() / m)
    vpeak = float(p[i_max])
    return ReferenceSteadyState(vf, vpeak, vpeak / vf if vf != 0 else float("nan"), i_max, window)


def step_response(pulse, samples_per_ui) -> np.ndarray:
    """The step response u(t) = sum over i >= 0 of h(t - i T_b) of a pulse response sampled M per UI (Equation (163A-4)): at each
    sample, the sum of the pulse there and every whole UI before.

    Examples
    --------
    >>> step_response([0.0, 0.5, 1.0, 0.5, 0.0, 0.0], 2).tolist()
    [0.0, 0.5, 1.0, 1.0, 1.0, 1.0]
    """
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    pad = (-p.size) % m
    return np.cumsum(np.r_[p, np.zeros(pad)].reshape(-1, m), axis=0).ravel()[: p.size]


class TransitionTime(NamedTuple):
    """T_r^(ref) = T_80 - T_20 (Equation (163A-5)) and the two times, in s from the record's start."""

    t_r_s: float
    t20_s: float
    t80_s: float


def _first_crossing(u, level, dt):
    above = np.flatnonzero(u >= level)
    if above.size == 0:
        raise ValueError(f"the step response never reaches {level:g}")
    k = int(above[0])
    if k == 0:
        return 0.0
    return (k - 1 + (level - u[k - 1]) / (u[k] - u[k - 1])) * dt


def transition_time(step, samples_per_ui, baud_hz, vf, *, low=0.2, high=0.8) -> TransitionTime:
    """The transition time of a step response: T_80 - T_20, the first times it reaches 80 % and 20 % of v_f (Equation (163A-5),
    163A.3.1.3 c) and d)), each read between samples by linear interpolation.

    Parameters
    ----------
    step : array_like
        u(t), M samples per UI from t = 0 (:func:`step_response`).
    samples_per_ui : int
    baud_hz : float
    vf : float
        v_f^(ref), positive (:func:`reference_steady_state`).
    low, high : float, default 0.2 and 0.8

    Raises
    ------
    ValueError
        v_f not positive, 0 <= low < high not held, or a level the step never reaches.

    Examples
    --------
    A linear ramp from 0 to 1 over 10 samples (M = 10, 1 GBd: 1 ns): 20 % to 80 % in 0.6 ns:

    >>> t = transition_time(np.r_[np.linspace(0.0, 1.0, 11), np.ones(9)], 10, 1e9, 1.0)
    >>> round(float(t.t_r_s) * 1e9, 12), round(float(t.t20_s) * 1e9, 12)
    (0.6, 0.2)
    """
    u = np.asarray(step, dtype=float).ravel()
    if not vf > 0 or not 0 <= low < high:
        raise ValueError(f"v_f is positive and 0 <= low < high; not v_f = {vf}, {low}, {high}")
    dt = 1.0 / (float(baud_hz) * int(samples_per_ui))
    t20, t80 = _first_crossing(u, low * vf, dt), _first_crossing(u, high * vf, dt)
    return TransitionTime(float(t80 - t20), float(t20), float(t80))


class FitTransitionTime(NamedTuple):
    """A measured linear fit pulse's transition time read as 163A.3.1.3 reads the reference pulse (:func:`fit_transition_time`):
    ``transition`` (T_80 - T_20 and the two times, in s from the pulse's start), ``vf_v`` (v_f^(meas) of Equation (163A-7), the
    levels' 100 %) and ``step`` (u, Equation (163A-4), on the pulse's samples)."""

    transition: TransitionTime
    vf_v: float
    step: np.ndarray


def fit_transition_time(pulse, samples_per_ui, baud_hz, n_v) -> FitTransitionTime:
    """The transition time of a measured linear fit pulse p(k) by 163A.3.1.3's own method: its step response
    (Equation (163A-4), :func:`step_response`) between 20 % and 80 % of v_f^(meas) (Equation (163A-7), the sum of p(1) to p(M N_v)
    over M, :func:`~linkelf.core.analysis.tx_characterization.steady_state`), as Equation (163A-5) (:func:`transition_time`).

    163A.3.1.3 reads the reference pulse so; 163A.3.2.1 takes v_f^(meas) from the pulse measured at TP0v at preset 1. Reading the
    measured pulse alike is LinkElf's reading of 802.3ck-2022 163.9.3.5 e) (the package model's T_r makes the two
    agree), the one :func:`linkelf.system.rx_interference.measure_transition_time` takes by default. Because the levels are read
    against v_f over N_v UI, the pulse's slow tail moves T_80: a fit that loses 1 % of its level to a cut tail reads the edge faster.

    Parameters
    ----------
    pulse : array_like
        p(k), M samples per UI from the fit's first sample
        (:func:`~linkelf.core.analysis.tx_characterization.periodic_linear_fit`).
    samples_per_ui : int
        M of the fit.
    baud_hz : float
    n_v : int
        N_v of the clause (200 for 802.3ck-2022 Clause 163, by 163.9.2.4).

    Returns
    -------
    FitTransitionTime

    Raises
    ------
    ValueError
        As :func:`~linkelf.core.analysis.tx_characterization.steady_state` and :func:`transition_time` (v_f^(meas) not positive).

    Examples
    --------
    A pulse of half a UI at M = 2 and 1 GBd steps to 0.5 V in one sample (0.5 ns); 20 % to 80 % of it is 0.6 of that sample:

    >>> f = fit_transition_time(np.r_[0.0, 0.5, 0.5, 0.0, np.zeros(4)], 2, 1e9, 4)
    >>> f.vf_v, round(f.transition.t_r_s * 1e9, 12), f.step.tolist()
    (0.5, 0.3, [0.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5])
    """
    p = np.asarray(pulse, dtype=float).ravel()
    vf = steady_state(p, samples_per_ui, n_v).vf
    u = step_response(p, samples_per_ui)
    return FitTransitionTime(transition_time(u, samples_per_ui, baud_hz, vf), float(vf), u)


def fixture_delay_s(fixture: S2p, f_hz, baud_hz, samples_per_ui, *, rules=ResponseRules()) -> float:
    """A fixture's propagation delay: the time of the peak of its impulse response s_21 seen through a fourth-order Butterworth
    response at 0.75 f_b (Equation (93A-20)'s), less the time of that response's own peak, at T_b / M.

    The clauses set T_fx to twice the delay from TP0 to TP0v (163.9.2.2, 178.9.2.3) or from TP5v to TP5 (163.9.3.3, 178.9.3.7),
    obtained by measurement or inspection (93A.5.2); this reading of it is LinkElf's choice. The filter only keeps the peak of
    a measured response clear of its band edge; its own delay, about 8 ps at 53.125 GBd, is taken back out.

    Examples
    --------
    A lossless matched line of 100 ps:

    >>> f = np.linspace(0.0, 100e9, 10001)
    >>> d = np.exp(-2j * np.pi * f * 100e-12)
    >>> z = np.zeros(f.size)
    >>> round(fixture_delay_s(S2p(z, d, d, z), f, 53.125e9, 32) * 1e12, 1)
    100.0
    """
    f = np.asarray(f_hz, dtype=float)
    m = int(samples_per_ui)
    dt = 1.0 / (float(baud_hz) * m)
    hr = zpk_response(f, butterworth_zpk(0.75 * float(baud_hz), 4))
    ir = impulse_of_response(np.asarray(fixture.s21) * hr, f, dt, rules).ir
    own = impulse_of_response(hr, f, dt, rules).ir
    return float(int(np.argmax(ir)) - int(np.argmax(own))) * dt


# ------------------------------------------------------------------ the reference values (163A.3.1, 163A.4.1)

class TxReference(NamedTuple):
    """The transmitter's reference values of 163A.3.1 (:func:`tx_reference`).

    Attributes
    ----------
    vf_v, vpeak_v, rpeak : float
        v_f^(ref), v_peak^(ref), R_peak^(ref), from the longest package.
    t_r_s : float
        T_r^(ref), from the longest package.
    erl_db : float
        ERL^(ref), the least over the packages.
    package : str
        The longest package's name.
    worst_erl_package : str
        The package of the least ERL.
    erl : mapping of str to ReflectionErl
        Each package's ERL.
    pulse : numpy.ndarray
        h(t) of the longest package, M samples per UI from t = 0.
    step : numpy.ndarray
        u(t) of it.
    steady : ReferenceSteadyState
    transition : TransitionTime
    samples_per_ui : int
    """

    vf_v: float
    vpeak_v: float
    rpeak: float
    t_r_s: float
    erl_db: float
    package: str
    worst_erl_package: str
    erl: Mapping[str, ReflectionErl]
    pulse: np.ndarray
    step: np.ndarray
    steady: ReferenceSteadyState
    transition: TransitionTime
    samples_per_ui: int


class RxReference(NamedTuple):
    """The receiver's reference ERL of 163A.4.1.1 (:func:`rx_reference`): ``erl_db``, the least over the packages;
    ``worst_erl_package``; ``erl``, each package's."""

    erl_db: float
    worst_erl_package: str
    erl: Mapping[str, ReflectionErl]


def _named(packages) -> dict:
    items = list(packages.items()) if isinstance(packages, Mapping) else [(p.name, p) for p in packages]
    if not items:
        raise ValueError("give at least one reference package")
    out = {}
    for i, (k, p) in enumerate(items):
        key = str(k) if k else f"package {i + 1}"
        if key in out:
            raise ValueError(f"two reference packages named {key!r}")
        out[key] = p if p.name == key else p._replace(name=key)
    return out


def _least_erl(erl: dict) -> tuple[float, str]:
    name = min(erl, key=lambda k: erl[k].erl_db)
    return float(erl[name].erl_db), name


def tx_reference(f_hz, fixture: S2p, packages, transmitter: ReferenceTransmitter, erl: ErlSettings, *, z0_ohm=50.0,
                 rules=REFERENCE_PULSE_RULES) -> TxReference:
    """The transmitter's reference values through a measured fixture (163A.3.1).

    For each package, S^(0) (Equation (163A-1)) and its reflection at TP0v with the die in R_d (Equation (93A-7)), and ERL by
    93A.5 with ``erl`` (its T_fx, twice the fixture's delay, as the clause sets it); ERL^(ref) is the least. For the longest
    package, H^(0) (Equation (163A-2)), h(t) (93A.1.5), v_peak^(ref) and v_f^(ref) (Equation (163A-3)), u(t) (Equation (163A-4))
    and T_r^(ref) (Equation (163A-5)).

    Parameters
    ----------
    f_hz : array_like
        The fixture's uniform frequencies, at least three; the step sets the pulse's record (1 / step).
    fixture : S2p
        TP0 at port 1, TP0v at port 2, in the reference ``z0_ohm``.
    packages : sequence of DevicePackage, or mapping of name to DevicePackage
        The clause's reference packages (Test 1 and Test 2, or a class's).
    transmitter : ReferenceTransmitter
    erl : ErlSettings
        The ERL's numbers (Table 163-7 with Table 163-11; Table 178-8 with Tables 178-14 and 178-15).
    z0_ohm : float, default 50
        The single-ended reference of ``fixture`` and of the packages' S-parameters; R_0 of Equation (93A-17) is
        ``transmitter.r0_ohm``.
    rules : ResponseRules, default REFERENCE_PULSE_RULES
        How H^(0) leaves its grid for the pulse.

    Returns
    -------
    TxReference

    Raises
    ------
    ValueError
        As :func:`reference_steady_state` and :func:`transition_time`; the fixture's S-parameters not on ``f_hz``.
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    if np.shape(fixture.s21) != f.shape:
        raise ValueError(f"the fixture's S-parameters are on {np.shape(fixture.s21)} frequencies, not the {f.size} given")
    named = _named(packages)
    t = transmitter
    if not np.isclose(z0_ohm, t.r0_ohm):
        raise ValueError(f"the fixture's reference ({z0_ohm} ohm) is R_0 of Equation (93A-17) ({t.r0_ohm} ohm): renormalize it first")
    erls, chans = {}, {}
    for name, pkg in named.items():
        s0 = tx_reference_channel(device_package_s2p(f, pkg, z0_ohm), fixture)
        chans[name] = s0
        erls[name] = reflection_erl(terminated_reflection(s0, t.r_d_ohm, t.r0_ohm), f, erl, z_ref_ohm=z0_ohm)
    longest = longest_package(named).name
    h0 = reference_transfer(chans[longest], f, t.r_d_ohm, t.t_r_s, t.f_r_hz, r0_ohm=t.r0_ohm)
    pulse = reference_pulse(h0, f, t.baud_hz, t.samples_per_ui, t.a_v_v, rules=rules)
    ss = reference_steady_state(pulse, t.samples_per_ui, t.n_v, t.d_p)
    u = step_response(pulse, t.samples_per_ui)
    tt = transition_time(u, t.samples_per_ui, t.baud_hz, ss.vf)
    erl_db, worst = _least_erl(erls)
    return TxReference(ss.vf, ss.vpeak, ss.rpeak, tt.t_r_s, erl_db, longest, worst, erls, pulse, u, ss, tt, int(t.samples_per_ui))


def rx_reference(f_hz, fixture: S2p, packages, r_d_ohm, erl: ErlSettings, *, z0_ohm=50.0, r0_ohm=50.0) -> RxReference:
    """The receiver's reference ERL through a measured fixture (163A.4.1.1): for each package, S^(0) = cascade(S^(fixt), S^(rp))
    (Equation (163A-12)), its reflection at TP5v with the die in R_d (Equation (93A-7)) and ERL by 93A.5 with ``erl`` and
    T_fx = 0; ERL^(ref) is the least.

    Parameters
    ----------
    f_hz : array_like
    fixture : S2p
        TP5v at port 1, TP5 at port 2, in the reference ``z0_ohm``.
    packages : sequence or mapping of DevicePackage
        The receiver's reference packages, die side first as :func:`device_package_s2p` builds them.
    r_d_ohm : float
        R_d of the receiver's die.
    erl : ErlSettings
        Its ``t_fx_s`` is set to 0 here, as 163A.4.1.1 asks.
    z0_ohm, r0_ohm : float, default 50

    Returns
    -------
    RxReference
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    if np.shape(fixture.s21) != f.shape:
        raise ValueError(f"the fixture's S-parameters are on {np.shape(fixture.s21)} frequencies, not the {f.size} given")
    if not np.isclose(z0_ohm, r0_ohm):
        raise ValueError(f"the fixture's reference ({z0_ohm} ohm) is R_0 of Equation (93A-17) ({r0_ohm} ohm): renormalize it first")
    settings = erl._replace(t_fx_s=0.0)
    erls = {}
    for name, pkg in _named(packages).items():
        s0 = rx_reference_channel(fixture, device_package_s2p(f, pkg, z0_ohm))
        erls[name] = reflection_erl(terminated_reflection(reverse_s2p(s0), r_d_ohm, r0_ohm), f, settings, z_ref_ohm=z0_ohm)
    erl_db, worst = _least_erl(erls)
    return RxReference(erl_db, worst, erls)


# ------------------------------------------------------------------ the differences (163A.3.2, 163A.4.1.2)

def difference_steady_state(vf_meas, vf_ref) -> float:
    """dv_f = v_f^(meas) - v_f^(ref) (Equation (163A-6)).

    Examples
    --------
    >>> round(difference_steady_state(0.42, 0.40), 12)
    0.02
    """
    return float(vf_meas) - float(vf_ref)


def difference_peak_ratio(vpeak_meas, vf_meas, vpeak_ref, vf_ref) -> float:
    """dR_peak = R_peak^(meas) - R_peak^(ref), each the pulse peak over the steady-state voltage (Equations (163A-8) to (163A-10)):
    a difference of ratios, not of peaks.

    Examples
    --------
    >>> round(difference_peak_ratio(0.3, 0.4, 0.28, 0.4), 12)
    0.05
    """
    return float(vpeak_meas) / float(vf_meas) - float(vpeak_ref) / float(vf_ref)


def difference_erl(erl_meas_db, erl_ref_db) -> float:
    """dERL = ERL^(meas) - ERL^(ref) (Equation (163A-11)): negative when the device reflects more than the reference.

    Examples
    --------
    >>> difference_erl(14.0, 16.5)
    -2.5
    """
    return float(erl_meas_db) - float(erl_ref_db)


class TxDifferences(NamedTuple):
    """The transmitter's differences of 163A.3.2 (:func:`tx_differences`): ``dvf_v``, ``drpeak``, ``derl_db`` (None without a
    measured ERL); the measured ``vf_meas_v``, ``vpeak_meas_v``, ``rpeak_meas``, ``erl_meas_db`` and the reference's
    ``vf_ref_v``, ``vpeak_ref_v``, ``rpeak_ref``, ``erl_ref_db``."""

    dvf_v: float
    drpeak: float
    derl_db: float | None
    vf_meas_v: float
    vpeak_meas_v: float
    rpeak_meas: float
    vf_ref_v: float
    vpeak_ref_v: float
    rpeak_ref: float
    erl_meas_db: float | None
    erl_ref_db: float


def tx_differences(pulse, samples_per_ui, n_v, reference: TxReference, *, erl_meas_db=None) -> TxDifferences:
    """The differences of 163A.3.2 between a measured linear fit pulse at preset 1 and the reference.

    v_f^(meas) = (1 / M) sum of p(1) to p(M N_v) (Equation (163A-7), :func:`~linkelf.core.analysis.tx_characterization.steady_state`);
    v_peak^(meas), the peak of p(k); then dv_f (Equation (163A-6)), dR_peak (Equations (163A-8) to (163A-10)) and, with a
    measured ERL, dERL (Equation (163A-11)).

    Parameters
    ----------
    pulse : array_like
        p(k), the linear fit pulse at preset 1 (:func:`~linkelf.core.analysis.tx_characterization.periodic_linear_fit`).
    samples_per_ui : int
        M of the fit.
    n_v : int
        N_v of the clause.
    reference : TxReference
    erl_meas_db : float, optional
        ERL^(meas) by 93A.5 (:func:`~linkelf.core.analysis.tdr.reflection_erl` of the device's reflection at TP0v).

    Returns
    -------
    TxDifferences

    Examples
    --------
    The reference's own window as the measured pulse gives no difference:

    >>> p = np.r_[np.zeros(8), 0.25, 0.75, 1.0, 0.75, 0.5, 0.5, np.zeros(6)]
    >>> ss = reference_steady_state(p, 2, 4, 1)
    >>> ref = TxReference(ss.vf, ss.vpeak, ss.rpeak, 0.0, 12.0, "", "", {}, p, step_response(p, 2), ss, None, 2)
    >>> d = tx_differences(ss.window, 2, 4, ref, erl_meas_db=12.0)
    >>> d.dvf_v, d.drpeak, d.derl_db
    (0.0, 0.0, 0.0)
    """
    p = np.asarray(pulse, dtype=float).ravel()
    ss = steady_state(p, samples_per_ui, n_v)
    vpeak = float(p.max())
    rpeak = vpeak / ss.vf if ss.vf != 0 else float("nan")
    derl = None if erl_meas_db is None else difference_erl(erl_meas_db, reference.erl_db)
    return TxDifferences(difference_steady_state(ss.vf, reference.vf_v),
                         difference_peak_ratio(vpeak, ss.vf, reference.vpeak_v, reference.vf_v), derl, ss.vf, vpeak, rpeak,
                         reference.vf_v, reference.vpeak_v, reference.rpeak, None if erl_meas_db is None else float(erl_meas_db),
                         reference.erl_db)
