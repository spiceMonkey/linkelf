"""Network sections: cascade the S-parameters first, convert to a transfer function once.

Reflections belong to a network, not to a block, so a chain of S-parameter blocks has no transfer function
per block. The blocks cascade into one :class:`~linkelf.core.signal.analog.sparams.S2p` (:func:`cascade_network`, the
Redheffer star product :func:`~linkelf.core.signal.analog.sparams.cascade_s2p` as a fold), and the only conversion is
:func:`~linkelf.core.signal.analog.channel.voltage_transfer` with the section's terminations (IEEE 802.3 eqs. 93A-17 and
93A-18). A section of mixed-mode 4-ports does the same with :func:`cascade_mixed_network`. This module holds what
is around that step:

- :func:`section_grid`: the frequency grid of a section whose blocks come from different measurements;
- :func:`interp_measured`: a measured S-parameter on the section's grid;
- :func:`rc_impedance`, :func:`impedance_of_reflection`, :func:`impedance_of_mixed_reflection`: terminations as
  impedances;
- :func:`series_rlc_impedance`, :func:`parallel_rlc_admittance`: the values of lumped parts;
- :func:`move_response`, :func:`impulse_of_response`: the cascaded H(f) to another grid and to an impulse
  response, under :class:`ResponseRules`; :func:`response_too_short` says when a grid is too short for them.

The last two are the statistical engine's steps with their settings as arguments:
:func:`~linkelf.engines.statistical.chain.interp_response` and
:func:`~linkelf.engines.statistical.chain.impulse_response` read the same kernels' settings from the
``param`` and ``OP`` records of a COM config sheet, and the blocks sit below the engines, so they cannot
call them. A test holds the two equal bit for bit.
"""

from __future__ import annotations

from functools import reduce
from typing import NamedTuple

import numpy as np

from linkelf.core.operators.transforms import impulse_from_response
from linkelf.core.signal.analog.sparams import (LF_REPAIR_POINTS, S2p, cascade_mixed, cascade_s2p, interp_magnitude, interp_phase,
                                                mode_matrix, taper_and_pad, through_mixed, through_s2p,
                                                unwrapped_phase_rad)

__all__ = ["MAG_RULES", "PHASE_RULES", "ResponseRules", "cascade_network", "cascade_mixed_network", "section_grid", "interp_measured", "rc_impedance",
           "series_rlc_impedance", "parallel_rlc_admittance", "impedance_of_reflection", "impedance_of_mixed_reflection", "move_response", "impulse_of_response",
           "response_too_short", "s2p_to_abcd", "cascade_abcd", "Norton", "norton_at_port"]


#: A named magnitude policy as rules: (log_domain, dc_rule, hf_rule).
MAG_RULES = {
    "linear_trend_to_DC": (False, "trend", "trend"),
    "linear_trend_to_DC_log_trend_to_inf": (False, "trend", "trend_log_tail"),
    "trend_to_DC": (True, "trend", "trend"),
    "extrap_to_DC_or_zero": (True, "ac_coupled", "hold"),
    "extrap_to_DC": (True, "extrapolate", "hold"),
    "old": (False, "extrapolate", "extrapolate"),
}
#: A named phase policy as rules: (dc_rule, hf_rule, lf_gd_repair). The last two apply only when the data has no DC point.
PHASE_RULES = {
    "old": ("offset_first", "extrapolate", False),
    "zero_DC": ("zero_first", "extrapolate", False),
    "interp_to_DC": ("anchor_zero", "extrapolate", False),
    "interp_and_shift_to_DC": ("anchor_shift_secant", "extrapolate", False),
    "extrap_cubic_to_dc_linear_to_inf": ("extrapolate", "gd_ramp", True),
    "trend_and_shift_to_DC": ("anchor_shift_trend", "median_gd", True),
}


class ResponseRules(NamedTuple):
    """How a section's H(f) leaves its grid: extension rules, truncation and causality.

    The defaults are the defaults of a COM config sheet (``linear_trend_to_DC``,
    ``extrap_cubic_to_dc_linear_to_inf``, truncation at 1e-3 of the peak, no length limit, causality
    measured but not enforced, no zero padding). A profile sets the truncation by its kind
    (:func:`linkelf.profiles.design.section_rules`).

    Attributes
    ----------
    log_domain, dc_mag, hf_mag
        Magnitude: the arguments of :func:`~linkelf.core.signal.analog.sparams.interp_magnitude`.
    dc_phase, hf_phase, lf_gd_repair
        Phase: the arguments of :func:`~linkelf.core.signal.analog.sparams.interp_phase`. ``lf_gd_repair`` applies only to
        data with no DC point.
    hf_phase_with_dc
        ``hf_rule`` of the phase for data that has a DC point.
    zero_pad_span_hz
        None: no zero padding. Otherwise the span of :func:`~linkelf.core.signal.analog.sparams.taper_and_pad`.
    truncation_threshold
        Fraction of the peak below which the tail is dropped.
    enforce_causality, pulse_tol, rel_tol, diff_tol, shifted_gate
        The arguments of :func:`~linkelf.core.operators.transforms.impulse_from_response`.
    truncation_length_ui
        A length limit in UI, counted from the response's first sample; None: no limit. The length used is the
        shorter of the threshold's length and this, so a slow tail cannot make a run as long as the threshold
        asks, and what it drops is reported (:class:`~linkelf.blocks.network.SectionTruncation`).
    """

    log_domain: bool = False
    dc_mag: str = "trend"
    hf_mag: str = "trend"
    dc_phase: str = "extrapolate"
    hf_phase: str = "gd_ramp"
    hf_phase_with_dc: str = "extrapolate"
    lf_gd_repair: bool = True
    zero_pad_span_hz: float | None = None
    truncation_threshold: float = 1e-3
    enforce_causality: bool = False
    pulse_tol: float | None = 0.01
    rel_tol: float = 0.01
    diff_tol: float = 1e-3
    shifted_gate: bool = False
    truncation_length_ui: float | None = None


def cascade_network(two_ports, n_freq=None):
    """Adjacent two-ports cascaded into one, source side first.

    Parameters
    ----------
    two_ports : sequence of S2p
        In signal order, on one frequency grid and one reference impedance.
    n_freq : int, optional
        Frequencies of the result when ``two_ports`` is empty (a through).

    Returns
    -------
    S2p
        The left fold of :func:`~linkelf.core.signal.analog.sparams.cascade_s2p`, which is the one cascade in LinkElf.

    Notes
    -----
    The star product is associative as mathematics, not bit for bit: another grouping of the same blocks
    differs by round-off. The statistical engine cascades the boards onto the channel first and the packages onto
    that, so the same blocks on the fold agree with it to round-off, and with the same grouping exactly.

    See Also
    --------
    linkelf.core.signal.analog.sparams.cascade_s2p, linkelf.core.signal.analog.channel.voltage_transfer

    Examples
    --------
    >>> half = S2p(*(np.array([v]) for v in (0.0, 0.5, 0.5, 0.0)))
    >>> float(cascade_network([half, half, half]).s21[0])
    0.125
    >>> float(cascade_network([], n_freq=1).s21[0])
    1.0
    """
    parts = list(two_ports)
    if parts:
        return reduce(cascade_s2p, parts)
    if n_freq is None:
        raise ValueError("an empty cascade needs n_freq")
    return through_s2p(n_freq)


def cascade_mixed_network(four_ports, n_freq=None):
    """Adjacent mixed-mode 4-ports cascaded into one, source side first.

    Parameters
    ----------
    four_ports : sequence of MixedS4p
        In signal order, on one frequency grid and one reference impedance.
    n_freq : int, optional
        Frequencies of the result when ``four_ports`` is empty (a through in both modes).

    Returns
    -------
    MixedS4p
        The left fold of :func:`~linkelf.core.signal.analog.sparams.cascade_mixed`, the same grouping as
        :func:`cascade_network`.

    See Also
    --------
    cascade_network, linkelf.core.signal.analog.sparams.cascade_mixed

    Examples
    --------
    >>> from linkelf.core.signal.analog.sparams import decoupled_mixed
    >>> half = S2p(*(np.array([v]) for v in (0.0, 0.5, 0.5, 0.0)))
    >>> s = cascade_mixed_network([decoupled_mixed(half, half)] * 2)
    >>> float(s.sdd.s21[0]), float(s.scc.s21[0])
    (0.25, 0.25)
    >>> float(cascade_mixed_network([], n_freq=1).scc.s21[0])
    1.0
    """
    parts = list(four_ports)
    if parts:
        return reduce(cascade_mixed, parts)
    if n_freq is None:
        raise ValueError("an empty cascade needs n_freq")
    return through_mixed(n_freq)


def interp_measured(s, f_in_hz, f_out_hz):
    """A measured complex S-parameter on another grid, inside the measured range.

    Magnitude and unwrapped phase are interpolated separately and linearly
    (:func:`~linkelf.core.signal.analog.sparams.interp_magnitude`, :func:`~linkelf.core.signal.analog.sparams.interp_phase`), which keeps
    the delay of a long line. Nothing is extrapolated: what lies outside the measurement is decided once, on
    the section's H(f) (:func:`move_response`).

    Parameters
    ----------
    s : array_like
        Complex values on ``f_in_hz``.
    f_in_hz, f_out_hz : array_like
        Increasing frequencies in Hz.

    Returns
    -------
    numpy.ndarray
        Complex values on ``f_out_hz``.

    Raises
    ------
    ValueError
        ``f_out_hz`` leaves the measured range.

    Examples
    --------
    >>> f = np.array([0.0, 1e9, 2e9])
    >>> h = 0.5 * np.exp(-2j * np.pi * f * 1e-10)
    >>> out = interp_measured(h, f, np.array([5e8]))
    >>> round(float(abs(out[0])), 12), round(float(np.angle(out[0])), 12)
    (0.5, -0.314159265359)
    """
    s = np.asarray(s)
    f_in_hz, f_out_hz = np.asarray(f_in_hz, dtype=float), np.asarray(f_out_hz, dtype=float)
    if f_out_hz[0] < f_in_hz[0] or f_out_hz[-1] > f_in_hz[-1]:
        raise ValueError(f"{f_out_hz[0]:g} to {f_out_hz[-1]:g} Hz leaves the measured range "
                         f"{f_in_hz[0]:g} to {f_in_hz[-1]:g} Hz")
    return interp_magnitude(f_in_hz, np.abs(s), f_out_hz) * np.exp(
        1j * interp_phase(f_in_hz, unwrapped_phase_rad(s), f_out_hz))


def section_grid(measured_grids, f_max_hz=None, f_step_hz=10e6):
    """The frequency grid of a network section.

    Parameters
    ----------
    measured_grids : sequence of array_like
        The grids of the section's measured blocks. Computed blocks have none: they take any grid.
    f_max_hz : float, optional
        Top of the grid when no block is measured: the Nyquist frequency of the engine's grid.
    f_step_hz : float, default 10 MHz
        Largest step when no block is measured. It sets how long a reflection tail the section can hold:
        1 / ``f_step_hz`` before it wraps around.

    Returns
    -------
    numpy.ndarray
        The rule:

        - no measured block: uniform from 0 to ``f_max_hz``, with a step of at most ``f_step_hz``;
        - all measured grids equal: that grid, unchanged, so no block is interpolated;
        - different grids: the overlap of their ranges, at the smallest step of any of them. Each measured
          block is interpolated onto it (:func:`interp_measured`) and never extrapolated.

    Raises
    ------
    ValueError
        Measured grids with no overlap, or nothing to build a grid from.

    Examples
    --------
    >>> section_grid([], f_max_hz=2e9, f_step_hz=0.6e9).tolist()
    [0.0, 500000000.0, 1000000000.0, 1500000000.0, 2000000000.0]
    >>> section_grid([[1e9, 2e9, 3e9], [0.0, 2e9, 4e9]]).tolist()
    [1000000000.0, 2000000000.0, 3000000000.0]
    """
    grids = [np.asarray(g, dtype=float) for g in measured_grids]
    if not grids:
        if f_max_hz is None:
            raise ValueError("a section with no measured block needs a grid, or f_max_hz")
        return np.linspace(0.0, f_max_hz, int(np.ceil(f_max_hz / f_step_hz)) + 1)
    if all(np.array_equal(g, grids[0]) for g in grids[1:]):
        return grids[0]
    low, high = max(g[0] for g in grids), min(g[-1] for g in grids)
    if not high > low:
        raise ValueError(f"the measured grids have no common range ({low:g} to {high:g} Hz)")
    step = min(np.diff(g).min() for g in grids)
    n = int(np.floor((high - low) / step + 1e-9))
    return np.minimum(low + step * np.arange(n + 1), high)


def rc_impedance(f_hz, r_ohm, c_f):
    """R in parallel with C: Z(f) = R / (1 + j w R C).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    r_ohm, c_f : float
        Resistance and capacitance.

    Returns
    -------
    numpy.ndarray
        Complex impedance in ohm.

    Examples
    --------
    >>> [abs(complex(z)) for z in rc_impedance([0.0], 50.0, 1e-12)]
    [50.0]
    """
    return r_ohm / (1 + 2j * np.pi * np.asarray(f_hz, dtype=float) * r_ohm * c_f)


def series_rlc_impedance(f_hz, r_ohm=0.0, l_h=0.0, c_f=np.inf):
    """R, L and C in series: Z(f) = R + j w L + 1 / (j w C).

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    r_ohm, l_h : float, default 0
        Resistance and inductance; 0 leaves them out.
    c_f : float, default inf
        Capacitance; ``inf`` leaves it out, as a short.

    Returns
    -------
    numpy.ndarray
        Complex impedance in ohm, ``inf`` at DC with a capacitor.

    Examples
    --------
    >>> series_rlc_impedance([0.0, 1.0], 2.0, 0.0, 1 / (2 * np.pi)).tolist()
    [(inf+0j), (2-1j)]
    """
    w = 2 * np.pi * np.asarray(f_hz, dtype=float)
    z = r_ohm + 1j * w * l_h
    if np.isinf(c_f):
        return z
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(w == 0, complex(np.inf), z + 1 / (1j * w * c_f))


def parallel_rlc_admittance(f_hz, r_ohm=np.inf, l_h=np.inf, c_f=0.0):
    """R, L and C in parallel: Y(f) = 1 / R + j w C + 1 / (j w L), the dual of :func:`series_rlc_impedance`.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    r_ohm, l_h : float, default inf
        Resistance and inductance, above 0; ``inf`` leaves them out, as an open.
    c_f : float, default 0
        Capacitance; 0 leaves it out.

    Returns
    -------
    numpy.ndarray
        Complex admittance in siemens, ``inf`` at DC with an inductor.

    Examples
    --------
    >>> parallel_rlc_admittance([0.0, 1.0], 0.5, 1 / (2 * np.pi), 0.0).tolist()
    [(inf+0j), (2-1j)]
    """
    w = 2 * np.pi * np.asarray(f_hz, dtype=float)
    y = 1 / r_ohm + 1j * w * c_f
    if np.isinf(l_h):
        return y
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(w == 0, complex(np.inf), y + 1 / (1j * w * l_h))


def impedance_of_reflection(gamma, z_ref_ohm):
    """The impedance behind a reflection coefficient: Z = Z_ref (1 + Gamma) / (1 - Gamma).

    The inverse of :func:`~linkelf.core.signal.analog.channel.termination_reflection`.

    Parameters
    ----------
    gamma : array_like
        Reflection coefficient.
    z_ref_ohm : float
        Reference impedance.

    Returns
    -------
    numpy.ndarray
        Impedance in ohm; infinite at Gamma = 1.

    Examples
    --------
    >>> float(impedance_of_reflection(0.5, 50.0))
    150.0
    """
    gamma = np.asarray(gamma)
    with np.errstate(divide="ignore"):
        return z_ref_ohm * (1 + gamma) / (1 - gamma)


def impedance_of_mixed_reflection(gamma, z0_ohm):
    """The impedance matrix behind a reflection matrix in both modes.

    Parameters
    ----------
    gamma : array_like
        Reflections, shape (..., 2, 2), rows the reflected mode and columns the incident one, differential first.
    z0_ohm : float
        Single-ended reference: the modes' references are 2 ``z0_ohm`` and ``z0_ohm`` / 2.

    Returns
    -------
    numpy.ndarray
        Z, shape (..., 2, 2), in ohm, between (V_d, V_c) and (I_d, I_c), with V_d = V+ - V-, V_c = (V+ + V-) / 2,
        I_d = (I+ - I-) / 2 and I_c = I+ + I-. With no conversion, its diagonal is :func:`impedance_of_reflection`
        of each mode.

    Examples
    --------
    >>> z = impedance_of_mixed_reflection(np.diag([0.5, 0.0])[None], 50.0)
    >>> z[0].real.tolist()
    [[300.0, 0.0], [0.0, 25.0]]
    """
    gamma = np.asarray(gamma)
    if not (np.any(gamma[..., 0, 1] != 0) or np.any(gamma[..., 1, 0] != 0)):
        return mode_matrix(impedance_of_reflection(gamma[..., 0, 0], 2 * z0_ohm), 0.0, 0.0,
                           impedance_of_reflection(gamma[..., 1, 1], z0_ohm / 2))
    eye = np.eye(2)
    return (eye + gamma) @ np.linalg.inv(eye - gamma) * (z0_ohm * np.array([[2.0, 1.0], [1.0, 0.5]]))


def move_response(h, f_in_hz, f_out_hz, rules=ResponseRules()):
    """A cascaded response on another grid, extended below and above its data by ``rules``.

    Parameters
    ----------
    h : array_like
        Complex response on ``f_in_hz``.
    f_in_hz, f_out_hz : array_like
        Increasing frequencies in Hz.
    rules : ResponseRules

    Returns
    -------
    numpy.ndarray
        Complex response on ``f_out_hz``.

    Examples
    --------
    >>> f = np.linspace(0.0, 1e9, 3)
    >>> move_response(np.ones(3, dtype=complex), f, f).real.tolist()
    [1.0, 1.0, 1.0]
    """
    h = np.asarray(h).ravel()
    f_in_hz, f_out_hz = (np.asarray(v, dtype=float).ravel() for v in (f_in_hz, f_out_hz))
    no_dc = f_in_hz[0] != 0
    out = interp_magnitude(f_in_hz, np.abs(h), f_out_hz, rules.log_domain, rules.dc_mag, rules.hf_mag) * np.exp(
        1j * interp_phase(f_in_hz, unwrapped_phase_rad(h), f_out_hz, rules.dc_phase,
                          rules.hf_phase if no_dc else rules.hf_phase_with_dc, rules.lf_gd_repair and no_dc))
    if rules.zero_pad_span_hz is not None:
        out = taper_and_pad(out, f_out_hz, f_in_hz[-1], rules.zero_pad_span_hz)
    return out


def response_too_short(f_hz, rules=ResponseRules()) -> str:
    """Why a response on ``f_hz`` is too short for :func:`impulse_of_response` under ``rules``, or ``""`` when it is not.

    A response needs at least three points, since a run's grid step is read from its second and third. With no point at DC and the
    phase's low-frequency group-delay repair on (``rules.lf_gd_repair``), it needs one more than the points the repair rebuilds,
    :data:`~linkelf.core.signal.analog.sparams.LF_REPAIR_POINTS` + 1 = 11, since the repaired points are drawn back from the first
    point above them (:func:`~linkelf.core.signal.analog.sparams.interp_phase`). A measured file has hundreds of points; a grid this
    short has no measurement to repair, so it is refused rather than repaired into a straight phase.

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies in Hz.
    rules : ResponseRules

    Returns
    -------
    str

    Examples
    --------
    >>> response_too_short(np.linspace(0.0, 4e10, 9)), response_too_short(np.linspace(1e9, 4e10, 11))
    ('', '')
    >>> response_too_short(np.linspace(1e9, 4e10, 10))[:80]
    'a response of 10 points with no point at DC is too short for the low-frequency g'
    >>> response_too_short(np.linspace(1e9, 4e10, 10), ResponseRules(lf_gd_repair=False)), response_too_short([0.0, 1e9])[:52]
    ('', 'a response of 2 points is too short: a run reads its')
    """
    f_hz = np.asarray(f_hz, dtype=float).ravel()
    if f_hz.size < 3:
        return (f"a response of {f_hz.size} points is too short: a run reads its grid step from its second and third points, so it needs "
                "at least 3")
    if rules.lf_gd_repair and f_hz[0] != 0 and f_hz.size <= LF_REPAIR_POINTS:
        return (f"a response of {f_hz.size} points with no point at DC is too short for the low-frequency group-delay repair of its "
                f"phase, which rebuilds the lowest {LF_REPAIR_POINTS} points from the first point above them: it needs at least "
                f"{LF_REPAIR_POINTS + 1}; give the data more points, or rules without the repair (lf_gd_repair=False)")
    return ""


def impulse_of_response(h, f_hz, dt_s, rules=ResponseRules(), *, samples_per_ui=None, wrapped_precursor="keep"):
    """Impulse response of a cascaded response, sampled at ``dt_s``.

    H(f) is moved to the FFT grid up to 1 / (2 ``dt_s``), transformed, optionally made causal, and truncated.
    Convolving the samples with a waveform on the same grid applies H.

    Parameters
    ----------
    h : array_like
        Complex response on ``f_hz``.
    f_hz : array_like
        Increasing frequencies in Hz; the third minus the second sets the FFT grid's step.
    dt_s : float
        Sample spacing.
    rules : ResponseRules
    samples_per_ui : int, optional
        What turns ``rules.truncation_length_ui`` into samples; it needs this, and nothing else does.
    wrapped_precursor : {"keep", "fold"}, default "keep"
        As :func:`~linkelf.core.operators.transforms.impulse_from_response` takes it: ``"fold"`` makes a response whose precursor
        ringing wraps to the record's end one-sided before the cut, what a network section asks for.

    Raises
    ------
    ValueError
        A grid too short for ``rules`` (:func:`response_too_short`), and a length limit that is not positive or has no samples per UI.

    Returns
    -------
    linkelf.core.operators.transforms.ImpulseResponse
        ``ir``, ``causality_correction_db``, ``truncation_db``, ``threshold_samples``, ``dropped_energy``, ``wrapped_samples``,
        ``wrapped_abs_sum``, ``dropped_tail``, ``unfolded_samples`` (with ``"fold"``: the samples at the record's end above the
        threshold that could not be taken as a precursor).

    Examples
    --------
    >>> f = np.linspace(0.0, 8e9, 9)
    >>> ir = impulse_of_response(np.ones(9, dtype=complex), f, 1 / 16e9).ir
    >>> ir.round(12).tolist()
    [1.0]
    """
    limit = rules.truncation_length_ui
    if limit is not None:
        if not limit > 0:
            raise ValueError("truncation_length_ui must be positive")
        if samples_per_ui is None:
            raise ValueError("a length limit in UI needs samples_per_ui")
        limit = int(np.ceil(limit * samples_per_ui))
    f_hz = np.asarray(f_hz, dtype=float).ravel()
    short = response_too_short(f_hz, rules)
    if short:
        raise ValueError(short)
    f_nyquist = 1 / dt_s / 2
    n = int(np.floor(f_nyquist / (f_hz[2] - f_hz[1]) + 0.5))
    hh = move_response(h, f_hz, np.linspace(0.0, f_nyquist, n + 1), rules)
    return impulse_from_response(hh, rules.truncation_threshold, rules.enforce_causality, rules.pulse_tol,
                                 rules.rel_tol, rules.diff_tol, shifted_gate=rules.shifted_gate, max_samples=limit,
                                 wrapped_precursor=wrapped_precursor)


# ---------------------------------------------------------------------------------------------------------------------- Norton reduction


def s2p_to_abcd(s: S2p, z_ref_ohm: float) -> tuple:
    """A two-port's S-parameters in one real reference to its ABCD (chain) parameters, ``(A, B, C, D)`` (D. M. Pozar, Microwave
    Engineering, Table 4.2): A = ((1 + S11)(1 - S22) + S12 S21) / (2 S21), B = Z ((1 + S11)(1 + S22) - S12 S21) / (2 S21),
    C = ((1 - S11)(1 - S22) - S12 S21) / (2 S21 Z), D = ((1 - S11)(1 + S22) + S12 S21) / (2 S21). A two-port with S21 = 0 (an open in
    series, a short across) has none: its rows are ``inf`` or ``nan``.

    Examples
    --------
    A shunt admittance Y: A = D = 1, B = 0, C = Y.

    >>> from linkelf.core.signal.analog.sparams import shunt_admittance_s2p
    >>> m = s2p_to_abcd(shunt_admittance_s2p(np.array([0.02 + 0.01j]), 50.0), 50.0)
    >>> bool(np.allclose([x[0] for x in m], [1.0, 0.0, 0.02 + 0.01j, 1.0], rtol=0, atol=1e-13))
    True
    """
    z = float(z_ref_ohm)
    s11, s12, s21, s22 = (np.asarray(x, dtype=complex) for x in s)
    with np.errstate(divide="ignore", invalid="ignore"):
        den = 2.0 * s21
        return (((1 + s11) * (1 - s22) + s12 * s21) / den, z * ((1 + s11) * (1 + s22) - s12 * s21) / den,
                ((1 - s11) * (1 - s22) - s12 * s21) / (den * z), ((1 - s11) * (1 + s22) + s12 * s21) / den)


def cascade_abcd(matrices) -> tuple:
    """The chain product of two-ports' ABCD matrices, each ``(A, B, C, D)``, in signal order (port 2 of each to port 1 of the next).

    Examples
    --------
    >>> one = (np.ones(1), np.array([5.0]), np.zeros(1), np.ones(1))
    >>> [complex(x[0]) for x in cascade_abcd([one, one])]
    [(1+0j), (10+0j), 0j, (1+0j)]
    """
    out = None
    for m in matrices:
        if out is None:
            out = tuple(np.asarray(x, dtype=complex) for x in m)
            continue
        a1, b1, c1, d1 = out
        a2, b2, c2, d2 = m
        out = (a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2)
    if out is None:
        raise ValueError("a cascade needs one two-port or more")
    return out


class Norton(NamedTuple):
    """A source and a network reduced to their Norton equivalent at the network's far port (:func:`norton_at_port`), per frequency.

    Attributes
    ----------
    y_s : numpy.ndarray
        Y_s(f), the admittance seen looking back into the far port with the source's current off, S.
    h : numpy.ndarray
        H(f), the short-circuit current at the far port per unit of the source's current, A/A.
    """

    y_s: np.ndarray
    h: np.ndarray


def norton_at_port(abcd, y_source) -> Norton:
    """A current source with its own admittance, through a two-port, as a Norton equivalent at the two-port's far port:
    exact at each frequency, from the two-port's chain matrix, not from a sum of its capacitances.

    With the source's current I and admittance Y at port 1 and the chain matrix [[A, B], [C, D]] (V1 = A V2 + B I2, I1 = C V2 + D I2,
    I2 leaving port 2): with port 2 shorted, I = (Y B + D) I2, so H = 1 / (Y B + D); with the current off, the current into port 2 per
    volt there is Y_s = (Y A + C) / (Y B + D).

    Parameters
    ----------
    abcd : tuple of array_like
        ``(A, B, C, D)`` of the network, port 1 at the source.
    y_source : array_like
        The source's own admittance on the same grid, S (0: an ideal current source).

    Returns
    -------
    Norton

    Examples
    --------
    A photodiode's 15 fF through a 50 pH coil to the pin: Y_s = j w C / (1 - w^2 L C), H = 1 / (1 - w^2 L C).

    >>> f = np.array([20e9])
    >>> s = 2j * np.pi * f
    >>> n = norton_at_port((np.ones(1), s * 50e-12, np.zeros(1), np.ones(1)), s * 15e-15)
    >>> bool(np.allclose(n.y_s, s * 15e-15 / (1 + s * s * 50e-12 * 15e-15))), bool(np.allclose(n.h, 1 / (1 + s * s * 50e-12 * 15e-15)))
    (True, True)
    """
    a, b, c, d = (np.asarray(x, dtype=complex) for x in abcd)
    y = np.asarray(y_source, dtype=complex)
    den = y * b + d
    return Norton((y * a + c) / den, 1.0 / den)
