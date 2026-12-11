"""Channel assembly: package and board cascades, terminations and the voltage transfer.

A channel is assembled from 2-ports (:class:`~linkelf.core.signal.analog.sparams.S2p`): the Tx package, the
measured channel (optionally with host boards, :func:`board_s2p`) and the Rx package, then closed by
the die terminations into a voltage transfer function (IEEE 802.3 eqs. 93A-4 to 93A-18);
:func:`voltage_transfer_mixed` is the same step in both modes of a pair. The frequency-domain
metrics are the ones IEEE 802.3 Annexes 93A and 92 define on the assembled channel: the integrated
crosstalk noise (ICN), the insertion-loss deviation figure of merit
(FOM_ILD), the weighted signal power and the ratios built on it. :func:`~linkelf.core.analysis.channel_fom.apparent_channel_bandwidth`
estimates the bandwidth of a channel from its cumulative inverse-channel penalty (CICP), and
:func:`~linkelf.core.analysis.channel_fom.fit_complex_loss` and :func:`~linkelf.core.analysis.channel_fom.td_iln_fom` give the time-domain insertion-loss noise.
"""

from __future__ import annotations

from functools import reduce

import numpy as np
from scipy.interpolate import PchipInterpolator

from linkelf.core.signal.analog.sparams import (MixedS4p, S2p, cascade_s2p, mode_matrix, package_s2p,
                                                resistive_termination_s2p, shunt_element_s2p, tline_s2p,
                                                unwrapped_phase_rad)

__all__ = ["reverse_s2p", "reverse_mixed", "package_chain_s2p", "board_s2p", "packaged_channel_s2p",
           "termination_reflection", "voltage_transfer", "voltage_transfer_mixed", "tx_package_view_s2p",
           "interp_response_pchip", "spectrum_frequencies", "response_from_pulse", "ui_step_from_pulse", "band_slice"]


def _db(x):
    with np.errstate(divide="ignore"):
        return 20 * np.log10(np.abs(x))


# ------------------------------------------------------------------ package, board, terminations

def reverse_s2p(s):
    """The same 2-port seen from the other side (ports swapped).

    Parameters
    ----------
    s : S2p

    Returns
    -------
    S2p
        ``S2p(s22, s21, s12, s11)``.

    Examples
    --------
    >>> s = reverse_s2p(S2p(np.array([0.1]), np.array([0.2]), np.array([0.3]), np.array([0.4])))
    >>> [float(v[0]) for v in s]
    [0.4, 0.3, 0.2, 0.1]
    """
    return S2p(s.s22, s.s21, s.s12, s.s11)


def reverse_mixed(s):
    """The same mixed-mode 4-port seen from the other side (sides swapped).

    Parameters
    ----------
    s : MixedS4p

    Returns
    -------
    MixedS4p
        ``MixedS4p(s22, s21, s12, s11)``, as :func:`reverse_s2p` in each mode.

    Examples
    --------
    >>> from linkelf.core.signal.analog.sparams import through_mixed
    >>> s = reverse_mixed(through_mixed(1)._replace(s11=np.full((1, 2, 2), 0.5)))
    >>> float(s.s22[0, 1, 0]), float(s.s11[0, 1, 0])
    (0.5, 0.0)
    """
    return MixedS4p(s.s22, s.s21, s.s12, s.s11)


def package_chain_s2p(f_hz, length_mm, c_pad_f, c_ball_f, z_pkg_ohm, z_ref_ohm, gamma_coeffs_per_mm,
                      tau_ns_per_mm, l_comp_h=0.0, c_bump_f=0.0, *, common_mode=False):
    """A package of several segments, each a :func:`~linkelf.core.signal.analog.sparams.package_s2p` block, cascaded.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    length_mm, c_pad_f, c_ball_f, z_pkg_ohm, l_comp_h, c_bump_f : array_like
        Per-segment values, die side first (broadcast to a common length): trace length (0 leaves the
        trace out), pad and ball shunt capacitance, differential trace impedance, series compensation
        inductance and bump capacitance (0 leaves them out). IEEE 802.3 Table 93A-1 describes the
        usual package as four segments: pad capacitance on the first, the via capacitance C_v on the
        third and the ball capacitance C_p on the fourth.
    z_ref_ohm : float
        Single-ended reference impedance.
    gamma_coeffs_per_mm, tau_ns_per_mm
        Trace loss and delay, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
    common_mode : bool, default False
        Model the common mode instead of the differential mode: the two legs in parallel, so the
        reference impedance halves, capacitances double, the inductance halves and the trace
        impedance doubles.

    Returns
    -------
    S2p
        Die side is port 1.

    Notes
    -----
    The frequencies are used as given, and an unused (zero-length) trace is left out.

    See Also
    --------
    linkelf.core.signal.analog.sparams.package_s2p, board_s2p

    Examples
    --------
    >>> s = package_chain_s2p([0.0], [0.0, 0.0], 0.0, 0.0, 90.0, 50.0, [0.0, 0.0, 0.0], 0.006)
    >>> float(abs(s.s21[0]))
    1.0
    """
    seg = np.broadcast_arrays(*(np.atleast_1d(np.asarray(v, dtype=float)) for v in
                                (length_mm, c_pad_f, c_ball_f, z_pkg_ohm, l_comp_h, c_bump_f)))
    if common_mode:
        z_ref_ohm = z_ref_ohm / 2
        seg = [seg[0], seg[1] * 2, seg[2] * 2, seg[3] * 2, seg[4] / 2, seg[5] * 2]
    blocks = [package_s2p(f_hz, *(v[k] for v in seg[:4]), z_ref_ohm, gamma_coeffs_per_mm, tau_ns_per_mm,
                          seg[4][k], seg[5][k]) for k in range(seg[0].size)]
    return reduce(cascade_s2p, blocks)


def board_s2p(f_hz, length_mm, c_near_f, c_far_f, z_c_ohm, z_ref_ohm, gamma_coeffs_per_mm, tau_ns_per_mm, *,
              common_mode=False):
    """Host board trace: a shunt capacitance, a transmission line and another shunt capacitance.

    Parameters
    ----------
    f_hz : array_like
        Frequencies in Hz.
    length_mm : float
        Trace length in mm; 0 leaves the line out.
    c_near_f, c_far_f : float
        Shunt capacitances at port 1 and port 2 in F (802.3 C_0 at the device, C_1 at the connector).
    z_c_ohm : float
        Differential trace impedance.
    z_ref_ohm : float
        Single-ended reference impedance.
    gamma_coeffs_per_mm, tau_ns_per_mm
        Trace loss and delay, see :func:`~linkelf.core.signal.analog.sparams.line_propagation_per_mm`.
    common_mode : bool, default False
        Model the common mode instead of the differential mode: the rule of :func:`package_chain_s2p` applied
        to the same elements.

    Returns
    -------
    S2p

    See Also
    --------
    packaged_channel_s2p

    Examples
    --------
    >>> s = board_s2p([0.0], 10.0, 0.0, 0.0, 100.0, 50.0, [0.0, 0.0, 0.0], 0.006)
    >>> [float(abs(s.s11[0])), float(abs(s.s21[0]))]
    [0.0, 1.0]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    w = 2j * np.pi * f_hz
    if common_mode:
        z_ref_ohm, c_near_f, c_far_f, z_c_ohm = z_ref_ohm / 2, c_near_f * 2, c_far_f * 2, z_c_ohm * 2
    parts = [shunt_element_s2p(w * c_near_f * z_ref_ohm)]
    if length_mm != 0:
        parts.append(tline_s2p(f_hz, z_c_ohm, z_ref_ohm, gamma_coeffs_per_mm, tau_ns_per_mm, length_mm))
    return reduce(cascade_s2p, [*parts, shunt_element_s2p(w * c_far_f * z_ref_ohm)])


def packaged_channel_s2p(channel, tx_side=None, rx_side=None, kappa1=1.0, kappa2=1.0):
    """The channel between its Tx-side and Rx-side 2-ports (packages or boards).

    Parameters
    ----------
    channel : S2p
        The channel, Tx at port 1.
    tx_side : S2p, optional
        The 2-port in front of the channel, its port 2 facing the channel (a Tx package from
        :func:`package_chain_s2p` has the die at port 1). ``None``: nothing in front.
    rx_side : S2p, optional
        The 2-port behind the channel, given die side first like ``tx_side`` (it is reversed here).
        ``None``: nothing behind.
    kappa1, kappa2 : float, default 1
        Scale factors of the channel's port-1 and port-2 reflections (802.3 kappa_1, kappa_2).

    Returns
    -------
    S2p

    See Also
    --------
    voltage_transfer, package_chain_s2p

    Examples
    --------
    >>> one = np.ones(1)
    >>> s = packaged_channel_s2p(S2p(0.1 * one, 0.5 * one, 0.5 * one, 0.1 * one), kappa1=0.0)
    >>> [float(s.s11[0]), float(s.s22[0])]
    [0.0, 0.1]
    """
    s = S2p(channel.s11 * kappa1, channel.s12, channel.s21, channel.s22 * kappa2)
    if tx_side is not None:
        s = cascade_s2p(tx_side, s)
    if rx_side is not None:
        s = cascade_s2p(s, reverse_s2p(rx_side))
    return s


def termination_reflection(r_ohm, z_ref_ohm):
    """Reflection coefficient of a resistive termination, IEEE 802.3 eq. 93A-17.

    Parameters
    ----------
    r_ohm : float or array_like
        Termination resistance, or a complex impedance per frequency (a frequency-dependent termination).
    z_ref_ohm : float
        Reference impedance.

    Returns
    -------
    float or numpy.ndarray
        (R - Z) / (R + Z).

    Examples
    --------
    >>> termination_reflection(50.0, 50.0), round(termination_reflection(55.0, 50.0), 6)
    (0.0, 0.047619)
    """
    return (r_ohm - z_ref_ohm) / (r_ohm + z_ref_ohm)


def voltage_transfer(s, gamma_tx, gamma_rx, h_tx=1.0):
    """Voltage transfer function of a 2-port between two terminations, IEEE 802.3 eq. 93A-18.

    H = h_tx S21 (1 - G_t)(1 + G_r) / (1 - S11 G_t - S22 G_r - S21 S12 G_t G_r + S11 S22 G_t G_r).

    Parameters
    ----------
    s : S2p
        The assembled channel.
    gamma_tx, gamma_rx : float or array_like
        Reflection coefficients of the Tx and Rx terminations (:func:`termination_reflection`): a number, or
        complex per frequency for a termination that depends on frequency.
    h_tx : array_like, default 1
        Transmitter filter applied on top (e.g. a Gaussian edge,
        :func:`~linkelf.core.signal.analog.filters.gaussian_response`).

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> thru = S2p(np.zeros(1), np.ones(1), np.ones(1), np.zeros(1))
    >>> float(voltage_transfer(thru, 0.0, 0.0)[0].real)
    1.0
    """
    s11, s12, s21, s22 = s
    den = 1 - s11 * gamma_tx - s22 * gamma_rx - s21 * s12 * gamma_tx * gamma_rx + s11 * s22 * gamma_tx * gamma_rx
    return h_tx * s21 * (1 - gamma_tx) * (1 + gamma_rx) / den


def _in_modes(x):
    """A reflection or a filter as a matrix per frequency; a number or one array is the same in both modes."""
    x = np.asarray(x)
    return x[..., None, None] * np.eye(2) if x.ndim < 2 else x


def _diagonal(x) -> bool:
    return not (np.any(x[..., 0, 1] != 0) or np.any(x[..., 1, 0] != 0))


#: V_d = V+ - V- and V_c = (V+ + V-) / 2 in references of 2 Z0 and Z0 / 2: volts per volt from the power waves
_VOLTS_PER_WAVE = np.array([[1.0, 2.0], [0.5, 1.0]])


def voltage_transfer_mixed(s, gamma_tx, gamma_rx, h_tx=1.0):
    """Voltage transfers of a mixed-mode 4-port between two terminations: Eq. (93A-18) in matrix form.

    A wave closed by reflection matrices G_t and G_r gives, in power waves and with I the identity,

        W = (I + G_r) (I - S22 G_r)^-1 S21 (I - G_t S_in)^-1 (I - G_t), S_in = S11 + S12 G_r (I - S22 G_r)^-1 S21

    which is the scalar form of 802.3 term by term when nothing converts, and the transfer is W h_tx in volts.

    Parameters
    ----------
    s : MixedS4p
        The assembled network.
    gamma_tx, gamma_rx : float or array_like
        Reflections of the Tx and Rx terminations: matrices (..., 2, 2) with rows the reflected mode and columns
        the incident mode, differential first, or a number or an array over frequency for the same reflection in
        both modes with no conversion. A common-mode termination of R/2 in a reference of Z0/2 gives the same
        reflection as R in Z0.
    h_tx : float or array_like, default 1
        What takes the input to half the open-circuit voltage of each mode at the Tx port, as in
        :func:`voltage_transfer`: a matrix (..., 2, 2) with columns the input's mode, or a number or an array
        over frequency.

    Returns
    -------
    numpy.ndarray
        H, shape (..., 2, 2): voltage at the Rx port per input, rows the output's mode and columns the input's,
        differential first. Voltages are V_d = V+ - V- and V_c = (V+ + V-) / 2, so H[..., 1, 0], the common-mode
        output per differential input, is half the wave ratio, and H[..., 0, 1] is twice it. For matched ends
        H[..., 0, 0] = SDD21, H[..., 1, 1] = SCC21, H[..., 1, 0] = SCD21 / 2 and H[..., 0, 1] = 2 SDC21.

    Notes
    -----
    When no term converts, in ``s`` or at the ends, each mode is its own 2-port and this is
    :func:`voltage_transfer` per mode, bit for bit. It is computed that way, because the matrix form reaches the
    same numbers only to round-off.

    Annex 93A works on differential parameters only and has no matrix form. This is the derivation of its Eq.
    (93A-18) carried out on 2 x 2 blocks.

    See Also
    --------
    voltage_transfer, linkelf.core.signal.analog.sparams.cascade_mixed

    Examples
    --------
    >>> from linkelf.core.signal.analog.sparams import through_mixed
    >>> h = voltage_transfer_mixed(through_mixed(1), 0.0, 0.0)
    >>> h[0].real.tolist()
    [[1.0, 0.0], [0.0, 1.0]]
    >>> h = voltage_transfer_mixed(through_mixed(1), 0.0, 0.5)    # a load of three times the reference
    >>> h[0, 0, 0].real.item(), h[0, 1, 1].real.item()
    (1.5, 1.5)
    """
    gamma_tx, gamma_rx, h_tx = _in_modes(gamma_tx), _in_modes(gamma_rx), _in_modes(h_tx)
    if not s.converts and _diagonal(gamma_tx) and _diagonal(gamma_rx) and _diagonal(h_tx):
        dd = voltage_transfer(s.sdd, gamma_tx[..., 0, 0], gamma_rx[..., 0, 0], h_tx[..., 0, 0])
        cc = voltage_transfer(s.scc, gamma_tx[..., 1, 1], gamma_rx[..., 1, 1], h_tx[..., 1, 1])
        return mode_matrix(dd, 0.0, 0.0, cc)
    eye = np.eye(2)
    forward = np.linalg.solve(eye - s.s22 @ gamma_rx, s.s21)
    s_in = s.s11 + s.s12 @ gamma_rx @ forward
    wave = (eye + gamma_rx) @ forward @ np.linalg.solve(eye - gamma_tx @ s_in, eye - gamma_tx)
    return (wave * _VOLTS_PER_WAVE) @ h_tx


def tx_package_view_s2p(channel, tx_package, r_die_ohm, z_ref_ohm):
    """The channel with the Tx package and the Tx die termination in front, for a TDR from port 2.

    Parameters
    ----------
    channel : S2p
        The channel, Tx at port 1, in a reference of ``z_ref_ohm``.
    tx_package : S2p
        The Tx package, die at port 1 (:func:`package_chain_s2p`).
    r_die_ohm : float
        Die termination in the same mode as ``z_ref_ohm`` (differential: twice the single-ended).
    z_ref_ohm : float
        Reference impedance of ``channel`` and ``tx_package``.

    Returns
    -------
    S2p
        Port 2 sees the channel, the package and the termination; port 1 keeps the bare channel's
        reflection (a TDR from port 1 looks into the channel, not into the package).

    See Also
    --------
    linkelf.core.signal.analog.sparams.resistive_termination_s2p

    Examples
    --------
    >>> thru = S2p(np.zeros(1), np.ones(1), np.ones(1), np.zeros(1))
    >>> s = tx_package_view_s2p(thru, thru, 150.0, 50.0)
    >>> float(s.s22[0].real)
    0.5
    """
    s = resistive_termination_s2p(cascade_s2p(tx_package, channel), r_die_ohm, z_ref_ohm)
    return S2p(np.asarray(channel.s11), s.s12, s.s21, s.s22)


# ------------------------------------------------------------------ interpolation, time-domain input

def interp_response_pchip(f_in_hz, h, f_out_hz, f_max_hz=np.inf):
    """A complex response on a new grid: shape-preserving cubic (pchip) in dB magnitude and in phase.

    Parameters
    ----------
    f_in_hz : array_like
        Frequencies of ``h``, increasing.
    h : array_like
        Complex response.
    f_out_hz : array_like
        Output frequencies (extrapolated beyond ``f_in_hz`` by the end polynomials).
    f_max_hz : float, default inf
        Zero the output above this frequency, for example half the symbol rate.

    Returns
    -------
    numpy.ndarray
        Complex response on ``f_out_hz``; infinite values (overflowing extrapolation) are set to 0.

    Notes
    -----
    The phase is unwrapped with :func:`~linkelf.core.signal.analog.sparams.unwrapped_phase_rad` (correction rounded
    to whole turns).

    See Also
    --------
    linkelf.core.signal.analog.sparams.interp_magnitude, linkelf.core.signal.analog.sparams.interp_phase

    Examples
    --------
    >>> f = np.array([1.0, 2.0, 3.0])
    >>> h = interp_response_pchip(f, np.exp(-1j * f), np.array([1.5, 2.5]), 2.0)
    >>> [round(float(np.angle(h[0])), 6), complex(h[1])]
    [-1.5, 0j]
    """
    f_in_hz, f_out_hz = (np.asarray(v, dtype=float).ravel() for v in (f_in_hz, f_out_hz))
    h = np.asarray(h).ravel()
    phase = PchipInterpolator(f_in_hz, unwrapped_phase_rad(h))(f_out_hz)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        mag = 10.0 ** (PchipInterpolator(f_in_hz, _db(h))(f_out_hz) / 20)
        out = mag * np.cos(phase) + 1j * (mag * np.sin(phase))
    out[np.isinf(out)] = 0
    out[f_out_hz > f_max_hz] = 0
    return out


def spectrum_frequencies(n_samples, dt_s, *, n_minus_one=False):
    """Frequencies of the DFT bins of a record of ``n_samples`` at ``dt_s``: k / (n dt).

    Parameters
    ----------
    n_samples : int
        Record length.
    dt_s : float
        Sample interval in s.
    n_minus_one : bool, default False
        Verification switch (``chan-td-fd-axis``). True labels the bins k / ((n - 1) dt).
        Default: the DFT's own frequencies k / (n dt).

    Returns
    -------
    numpy.ndarray
        ``n_samples`` frequencies in Hz, from 0.

    Examples
    --------
    >>> spectrum_frequencies(4, 0.25).tolist()
    [0.0, 1.0, 2.0, 3.0]
    """
    if n_minus_one:
        return np.arange(int(n_samples)) / ((int(n_samples) - 1) * dt_s)
    return np.arange(int(n_samples)) / (int(n_samples) * dt_s)


def response_from_pulse(pulse_v, dt_s, samples_per_ui, f_stop_hz, h_rx=1.0, *, n_ui_settle=200, level_ratio=2.0,
                        n_minus_one=False):
    """Channel frequency response estimated from a sampled pulse response (time-domain channel input).

    H(f) = DFT(pulse) / (M sinc(f T) v_step level_ratio h_rx), with T = M dt the unit interval and
    v_step the step response after ``n_ui_settle`` UI (sum of the pulse at one sample phase).

    Parameters
    ----------
    pulse_v : array_like
        Pulse response, ``samples_per_ui`` samples per UI.
    dt_s : float
        Sample interval in s.
    samples_per_ui : int
        M.
    f_stop_hz : float
        Keep the bins up to and including the first at or above this frequency (and at most half the
        record).
    h_rx : array_like, default 1
        Receiver filter on the bins (:func:`spectrum_frequencies`) to divide out.
    n_minus_one : bool, default False
        Verification switch (``chan-td-fd-axis``), passed to :func:`spectrum_frequencies`. True
        labels the bins k / ((n - 1) dt).
    n_ui_settle : int, default 200
        UIs of step response summed for the DC normalization.
    level_ratio : float, default 2
        Further divisor of the normalized response.

    Returns
    -------
    numpy.ndarray
        Complex response on the first bins of :func:`spectrum_frequencies`.

    Notes
    -----
    The bins are the DFT's own frequencies. The default ``level_ratio`` of 2 puts the normalized response
    at -6 dB at DC.

    Examples
    --------
    >>> m = 4
    >>> pulse = np.r_[np.ones(m), np.zeros(12 * m)]
    >>> h = response_from_pulse(pulse, 0.25, m, 0.0, n_ui_settle=10, level_ratio=1.0)
    >>> [round(float(abs(v)), 12) for v in h]
    [1.0]
    """
    pulse_v = np.asarray(pulse_v, dtype=float).ravel()
    m = int(samples_per_ui)
    n = pulse_v.size
    f_hz = spectrum_frequencies(n, dt_s, n_minus_one=n_minus_one)
    at = np.flatnonzero(f_hz >= f_stop_hz)
    keep = min(int(at[0]) + 1 if at.size else 0, n // 2)
    v_step = np.sum(pulse_v[m - 1: n_ui_settle * m: m])
    spectrum = np.fft.fft(pulse_v)[:keep]
    h_rx = np.broadcast_to(np.asarray(h_rx), (n,))[:keep] if np.ndim(h_rx) else h_rx
    return spectrum / v_step / m / level_ratio / np.sinc(f_hz[:keep] * m * dt_s) / h_rx


def ui_step_from_pulse(pulse, samples_per_ui):
    """Step response at UI spacing (from the first sample): the running sum of every M-th pulse sample.

    The pulse itself is :func:`~linkelf.core.operators.transforms.drive_response` with a one-UI drive.

    Parameters
    ----------
    pulse : array_like
        Pulse response, ``samples_per_ui`` samples per UI.
    samples_per_ui : int
        M.

    Returns
    -------
    numpy.ndarray
        One value per UI.

    Examples
    --------
    >>> ui_step_from_pulse([1.0, 9.0, 0.5, 9.0, 0.25], 2).tolist()
    [1.0, 1.5, 1.75]
    """
    return np.cumsum(np.asarray(pulse, dtype=float)[::int(samples_per_ui)])


def band_slice(f_hz, f_lo_hz, f_hi_hz):
    """Smallest index range of a grid covering [f_lo, f_hi]: from the last frequency at or below
    ``f_lo_hz`` to the first at or above ``f_hi_hz`` (the grid ends when there is none).

    Parameters
    ----------
    f_hz : array_like
        Increasing frequencies.
    f_lo_hz, f_hi_hz : float
        Band edges.

    Returns
    -------
    slice
        Half-open index range.

    Examples
    --------
    >>> band_slice(np.arange(6.0), 1.5, 3.0)
    slice(1, 4, None)
    """
    f_hz = np.asarray(f_hz, dtype=float).ravel()
    below, above = np.flatnonzero(f_hz <= f_lo_hz), np.flatnonzero(f_hz >= f_hi_hz)
    return slice(int(below[-1]) if below.size else 0, int(above[0]) + 1 if above.size else f_hz.size)
