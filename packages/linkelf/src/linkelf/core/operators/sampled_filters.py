"""Time-domain filters: analog rational filters on the sample grid, and their errors.

The time-domain engine filters the waveform on its grid (``fs = samples_per_ui / ui_s``). A
rational analog filter (a :class:`~linkelf.core.operators.filters.Zpk`: CTLE, Butterworth, Bessel-Thomson) is
turned into discrete second-order sections by :func:`discretize_zpk`, filtered chunk by chunk with
:func:`linkelf.core.operators.filters.sos_chunk` (state carried across chunks), and its error against the
analog response is measured by :func:`discretization_error`. Long FIRs (a channel's impulse
response) use :func:`linkelf.core.operators.convolution.overlap_save_chunk`; short ones
:func:`linkelf.core.signal.dsp.taps.fir_stream`.

Discretization methods (:data:`DISCRETIZATIONS`):

- ``"bilinear"`` (default): s = 2 fs (z - 1)/(z + 1). Stable, keeps the order, no aliasing, works for
  every proper filter including the CTLE (as many zeros as poles when f_p2 is absent). It is what the
  statistical engine applies to sampled responses (:func:`linkelf.core.operators.filters.zpk_to_sos`),
  so a time-domain run and the statistical engine use the very same operator and agree to rounding.
  Its error is frequency warping, f_analog = (fs / pi) tan(pi f / fs): at 32 samples per UI,
  0.1 % in frequency at f_baud / 2.
- ``"prewarp"``: bilinear with fs scaled so the response is exact at ``f_match_hz``.
- ``"impulse"``: impulse invariance, h[n] = T h(nT), with the half-sample correction at n = 0 and
  the direct term of a biproper filter kept. Best for steep all-pole low-passes (Butterworth,
  Bessel-Thomson: 1e-5 dB at M = 32); worse for a CTLE, whose response does not roll off, so it
  aliases.
- ``"zoh"``: step invariance (zero-order hold). Exact at the sample instants for an input that is
  constant between samples (the step test); it delays by half a sample and droops as sinc(f/fs).
- ``"matched"``: every pole and zero placed at its own decay over one sample, z = exp(s T), and the gain at DC kept (the
  matched-z form). A white noise through one pole keeps the analog pole's power (0.2 % below it at 0.75 f_baud and 32 samples per
  UI, where the bilinear transform is 6.9 % below, the band above fs / 2 squeezed under it); a one-pole step is the analog one's
  a sample ahead, and its delay half a sample less. For a noise that meets no filter after this one; before any filter the rules agree.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import linalg, signal

from linkelf.core.operators.filters import zpk_response, zpk_to_sos

__all__ = ["DISCRETIZATIONS", "discretize_zpk", "sos_response", "sos_df2_chunk", "sos_df2_switch", "DiscretizationError",
           "discretization_error", "analog_step_response"]

DISCRETIZATIONS = ("bilinear", "prewarp", "impulse", "zoh", "matched")
"""Discretization methods of :func:`discretize_zpk`."""


def _normalized_ss(zpk, dt_s):
    """State space of the filter with time in units of ``dt_s`` (well scaled whatever fs is), built
    as a cascade of first- and second-order sections: a single companion form of a high-order
    filter loses digits (1e-7 at order 8)."""
    zeros, poles, gain = zpk
    zeros, poles = np.asarray(zeros, dtype=complex) * dt_s, np.asarray(poles, dtype=complex) * dt_s
    if zeros.size > poles.size:
        raise ValueError("an improper filter (more zeros than poles) has no state-space form")
    sections = signal.zpk2sos(zeros, poles, gain * dt_s ** (poles.size - zeros.size), analog=True)
    a, b, c, d = np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((1, 0)), np.ones((1, 1))
    for sec in sections:
        a2, b2, c2, d2 = signal.tf2ss(np.trim_zeros(sec[:3], "f") if sec[:3].any() else [0.0],
                                      np.trim_zeros(sec[3:], "f"))
        n1, n2 = a.shape[0], a2.shape[0]
        a = np.block([[a, np.zeros((n1, n2))], [b2 @ c, a2]])
        b = np.vstack([b, b2 @ d])
        c = np.hstack([d2 @ c, c2])
        d = d2 @ d
    return a, b, c, d


def _ss_to_sos(ad, bd, c, d):
    """Discrete SISO state space to second-order sections, with any pure delay as delay sections.

    Zeros are the finite generalized eigenvalues of the system pencil, polished by Newton steps on
    H(z) evaluated in state space (the sampling zeros of a high-order filter are sensitive: without
    polishing an 8th-order step-invariant filter is off by 3e-8). The gain matches H at z = 1."""
    n = ad.shape[0]
    pencil = np.block([[ad, bd], [c, d]])
    ident = np.zeros_like(pencil)
    ident[:n, :n] = np.eye(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = linalg.eigvals(pencil, ident)
    zeros = w[np.isfinite(w) & (np.abs(w) < 1e12)]
    poles = linalg.eigvals(ad)

    def h_and_slope(z):
        r = np.linalg.solve(z * np.eye(n) - ad, bd)
        return (c @ r + d).item(), -(c @ np.linalg.solve(z * np.eye(n) - ad, r)).item()

    for i, z in enumerate(zeros):
        for _ in range(3):
            h, slope = h_and_slope(z)
            if slope == 0 or not np.isfinite(h / slope):
                break
            z = z - h / slope
        zeros[i] = z
    zeros = np.where(np.abs(zeros.imag) < 1e-12 * np.maximum(1.0, np.abs(zeros)), zeros.real, zeros)
    z0 = 1.0 if np.min(np.abs(np.r_[poles, zeros] - 1.0), initial=np.inf) > 1e-6 else np.exp(0.37j)
    h0 = h_and_slope(z0)[0]
    gain = float(np.real(h0 * np.prod(z0 - poles) / np.prod(z0 - zeros)))
    delay = poles.size - zeros.size
    # zpk2sos pads missing zeros at z = 0 (an advance); the delay sections put the delay back
    sos = signal.zpk2sos(np.r_[zeros, np.zeros(delay)], poles, gain)
    if delay:
        sos = np.vstack([sos] + [[0.0, 1.0, 0.0, 1.0, 0.0, 0.0]] * delay)
    return sos


def _matched_sos(zpk, fs_hz):
    """The matched-z sections: poles and zeros at exp(s / fs), the DC gain kept."""
    zeros, poles, gain = zpk
    zeros, poles = np.asarray(zeros, dtype=complex), np.asarray(poles, dtype=complex)
    if zeros.size > poles.size:
        raise ValueError("an improper filter (more zeros than poles) has no matched form")
    if np.any(zeros == 0) or np.any(poles == 0):
        raise ValueError("the matched form keeps the gain at DC, and this filter has a zero or a pole there")
    z_d, p_d = np.exp(zeros / fs_hz), np.exp(poles / fs_hz)
    dc = float(np.real(gain * np.prod(-zeros) / np.prod(-poles)))
    k = dc * float(np.real(np.prod(1 - p_d) / np.prod(1 - z_d)))
    return signal.zpk2sos(np.r_[z_d, np.zeros(poles.size - zeros.size)], p_d, k)


def discretize_zpk(zpk, fs_hz, method="bilinear", *, f_match_hz=None):
    """Second-order sections that filter samples at ``fs_hz`` like the analog filter ``zpk``.

    Parameters
    ----------
    zpk : Zpk
        Analog filter, zeros and poles in rad/s (:func:`linkelf.core.signal.analog.filters.ctle_zpk`,
        :func:`~linkelf.core.operators.filters.butterworth_zpk`, :func:`~linkelf.core.operators.filters.bessel_thomson_zpk`).
    fs_hz : float
        Sample rate in Hz (``samples_per_ui * f_baud``).
    method : {"bilinear", "prewarp", "impulse", "zoh", "matched"}, default "bilinear"
        See the module description and Notes.
    f_match_hz : float, optional
        ``"prewarp"`` only: the frequency at which the response is exact (below fs / 2).

    Returns
    -------
    numpy.ndarray
        Sections, shape (n_sections, 6), for :func:`linkelf.core.operators.filters.sos_chunk` and
        :func:`sos_response`. A pure delay of d samples (impulse and step invariance of a filter
        with more poles than zeros) is included as d delay sections ``[0, 1, 0, 1, 0, 0]``.

    Notes
    -----
    ``"bilinear"`` returns exactly :func:`linkelf.core.operators.filters.zpk_to_sos`, the sections the
    statistical engine filters sampled responses with. ``"prewarp"`` is the bilinear
    transform at fs' = pi f_m / tan(pi f_m / fs). ``"impulse"`` and ``"zoh"`` are computed in state
    space with time in samples (A T, B T), so the matrices stay well scaled at any fs: impulse
    invariance is x[n+1] = e^(AT) x[n] + e^(AT) B T u[n], y[n] = C x[n] + (D + C B T / 2) u[n];
    step invariance is :func:`scipy.signal.cont2discrete` with ``"zoh"``. Zeros come from the
    generalized eigenvalues of the system pencil (polished by Newton steps), the gain from the
    response at z = 1. ``"matched"`` places poles and zeros at z = exp(s T), a zero at infinity at z = 0 (no delay), and takes the
    gain from the analog response at DC; a filter that passes nothing at DC is refused.

    The bilinear transform is trapezoidal integration: it reads the input as linear between
    samples. Its response to a sampled step therefore equals the analog response to a one-sample
    ramp (to 9e-3 of the step for a CTLE, 1.2e-3 for a Butterworth, at 32 samples per UI), not the
    response to an ideal step, from which it differs by up to 0.2 in the first samples for a CTLE
    (its high-frequency gain at the jump) and 0.02 to 0.04 after ten samples. Waveforms smooth on
    the grid (after a Tx edge filter or a channel) see only the frequency-domain errors.

    See Also
    --------
    discretization_error, linkelf.core.operators.filters.sos_chunk

    Examples
    --------
    >>> from linkelf.core.operators.filters import butterworth_zpk, sos_chunk
    >>> sos = discretize_zpk(butterworth_zpk(40e9), 32 * 53.125e9)
    >>> y = sos_chunk(sos, np.ones(2000)).y
    >>> round(float(y[-1]), 9)
    1.0
    """
    fs_hz = float(fs_hz)
    if method == "bilinear":
        return zpk_to_sos(zpk, fs_hz)
    if method == "prewarp":
        if f_match_hz is None or not 0 < f_match_hz < fs_hz / 2:
            raise ValueError("prewarp needs 0 < f_match_hz < fs_hz / 2")
        x = np.pi * f_match_hz / fs_hz
        return zpk_to_sos(zpk, fs_hz * x / np.tan(x))
    if method == "matched":
        return _matched_sos(zpk, fs_hz)
    a, b, c, d = _normalized_ss(zpk, 1.0 / fs_hz)
    if method == "impulse":
        ad = linalg.expm(a)
        return _ss_to_sos(ad, ad @ b, c, d + c @ b / 2)
    if method == "zoh":
        ad, bd, cd, dd, _ = signal.cont2discrete((a, b, c, d), 1.0, method="zoh")
        return _ss_to_sos(ad, bd, cd, dd)
    raise ValueError(f"method must be one of {DISCRETIZATIONS}")


def sos_response(sos, f_hz, fs_hz):
    """Frequency response of second-order sections at analog frequencies.

    Parameters
    ----------
    sos : array_like
        Sections, shape (n_sections, 6).
    f_hz : array_like
        Frequencies in Hz, any shape.
    fs_hz : float
        Sample rate in Hz.

    Returns
    -------
    numpy.ndarray
        Complex H(exp(j 2 pi f / fs)), same shape as ``f_hz``.

    Examples
    --------
    >>> sos_response([[0.0, 1.0, 0.0, 1.0, 0.0, 0.0]], [0.0, 0.25], 1.0).round(12).tolist()
    [(1+0j), -1j]
    """
    f_hz = np.asarray(f_hz, dtype=float)
    return signal.sosfreqz(np.asarray(sos, dtype=float), worN=2 * np.pi * f_hz.ravel() / fs_hz)[1].reshape(f_hz.shape)


def sos_df2_chunk(sos, x, state=None):
    """Filter one chunk through sections whose state is the poles' alone, so a setting can change between chunks.

    :func:`~linkelf.core.operators.filters.sos_chunk` runs direct form II transposed, whose state holds products with the
    numerator: new numerator coefficients on that state ring. Here each section is direct form II,

        w[n] = x[n] - a1 w[n-1] - a2 w[n-2],    y[n] = b0 w[n] + b1 w[n-1] + b2 w[n-2],

    and w depends on the input and the poles only: the discrete counterpart of a stage whose capacitors keep
    their charge while a register changes its gain or zero.

    Parameters
    ----------
    sos : array_like
        Sections, shape (n_sections, 6), with a0 = 1.
    x : array_like
        Input samples of this chunk.
    state : array_like, optional
        Per section, shape (n_sections, 4): ``w[n-1]``, ``w[n-2]`` and the recursion's own two state values, as
        returned for the previous chunk. None starts from rest.

    Returns
    -------
    tuple
        ``(y, state)``. Cut anywhere, the same result to the last bit. With the same sections throughout, the
        same output as :func:`~linkelf.core.operators.filters.sos_chunk` to rounding.

    Examples
    --------
    >>> sos = np.array([[0.5, 0.5, 0.0, 1.0, -0.5, 0.0]])
    >>> y, st = sos_df2_chunk(sos, [1.0, 0.0, 0.0])
    >>> y.tolist(), st[:, :2].tolist()
    ([0.5, 0.75, 0.375], [[0.25, 0.5]])
    """
    s = np.atleast_2d(np.asarray(sos, dtype=float))
    y = np.asarray(x, dtype=float).ravel()
    st = np.zeros((s.shape[0], 4)) if state is None else np.array(state, dtype=float)
    for i, (b0, b1, b2, _, a1, a2) in enumerate(s):
        w1, w2 = st[i, :2]
        v, z = signal.lfilter([1.0], [1.0, a1, a2], y, zi=st[i, 2:])
        full = np.r_[w2, w1, v]
        y = b0 * full[2:] + b1 * full[1:-1] + b2 * full[:-2]
        st[i] = full[-1], full[-2], z[0], z[1]
    return y, st


def sos_df2_switch(sos_from, sos_to, state):
    """The :func:`sos_df2_chunk` state that continues a run on other sections.

    With the same poles nothing changes: the output jumps at once onto what the new setting gives on the same
    input, the physical step of a gain or a zero that moves, and nothing rings. With other poles w is scaled so
    each section's all-pole output, taken at unit DC gain, is continuous, as a pole's capacitor voltage is; the
    output then settles at the new poles.

    Parameters
    ----------
    sos_from, sos_to : array_like
        Sections before and after, with as many sections.
    state : array_like
        From :func:`sos_df2_chunk`.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> a = np.array([[1.0, 0.0, 0.0, 1.0, -0.5, 0.0]])
    >>> b = np.array([[1.0, 0.0, 0.0, 1.0, -0.75, 0.0]])
    >>> st = np.array([[0.8, 0.4, 0.4, 0.0]])
    >>> sos_df2_switch(a, a, st).tolist(), sos_df2_switch(a, b, st).tolist()
    ([[0.8, 0.4, 0.4, 0.0]], [[1.6, 0.8, 1.2000000000000002, -0.0]])
    """
    old, new = np.atleast_2d(np.asarray(sos_from, dtype=float)), np.atleast_2d(np.asarray(sos_to, dtype=float))
    if old.shape != new.shape:
        raise ValueError("a setting that changes the number of sections has no continuous state")
    st = np.array(state, dtype=float)
    moved = (old[:, 4] != new[:, 4]) | (old[:, 5] != new[:, 5])
    for i in np.flatnonzero(moved):
        _, a1, a2 = new[i, 3:]
        w1, w2 = st[i, :2] * (1.0 + old[i, 4] + old[i, 5]) / (1.0 + a1 + a2)
        st[i] = w1, w2, -a1 * w1 - a2 * w2, -a2 * w1
    return st


class DiscretizationError(NamedTuple):
    """Discrete against analog response on ``f_hz``: worst magnitude error in dB and phase error in
    degrees, and both responses."""

    max_mag_db: float
    max_phase_deg: float
    f_hz: np.ndarray
    h_analog: np.ndarray
    h_discrete: np.ndarray


def discretization_error(zpk, fs_hz, f_hz, method="bilinear", *, f_match_hz=None, remove_delay_samples=0.0):
    """How far a discretized filter is from the analog one, on given frequencies.

    Parameters
    ----------
    zpk : Zpk
        Analog filter.
    fs_hz : float
        Sample rate in Hz.
    f_hz : array_like
        Frequencies in Hz (below fs / 2), for example 0 to f_baud.
    method : str, default "bilinear"
        See :func:`discretize_zpk`.
    f_match_hz : float, optional
        For ``"prewarp"``.
    remove_delay_samples : float, default 0
        A delay (in samples) to take out of the discrete response before comparing, e.g. 0.5 for
        the hold delay of ``"zoh"``.

    Returns
    -------
    DiscretizationError
        ``max_mag_db`` = max |20 log10 |H_d / H_a||, ``max_phase_deg`` = max |angle(H_d / H_a)|,
        and the responses.

    Examples
    --------
    >>> from linkelf.core.signal.analog.filters import ctle_zpk
    >>> e = discretization_error(ctle_zpk(10.625e9, 26.5625e9, 53.125e9, -6.0), 32 * 53.125e9,
    ...                          np.linspace(0, 53.125e9, 101))
    >>> bool(e.max_mag_db < 0.01), bool(e.max_phase_deg < 0.2)
    (True, True)
    """
    f_hz = np.asarray(f_hz, dtype=float)
    ha = zpk_response(f_hz, zpk)
    hd = sos_response(discretize_zpk(zpk, fs_hz, method, f_match_hz=f_match_hz), f_hz, fs_hz)
    hd = hd * np.exp(2j * np.pi * f_hz * remove_delay_samples / fs_hz)
    ratio = hd / ha
    return DiscretizationError(float(np.max(np.abs(20 * np.log10(np.abs(ratio))))),
                               float(np.max(np.abs(np.angle(ratio, deg=True)))), f_hz, ha, hd)


def analog_step_response(zpk, t_s):
    """Exact step response of the analog filter at given times (the reference for step tests).

    Parameters
    ----------
    zpk : Zpk
        Analog filter.
    t_s : array_like
        Times in s, >= 0, any shape.

    Returns
    -------
    numpy.ndarray
        y(t) = D + C A^-1 (e^(At) - I) B for a unit step at t = 0, same shape as ``t_s``.

    Notes
    -----
    Computed in state space with time in units of the largest time asked for, through the matrix
    exponential of the augmented system [[A, B], [0, 0]], so no matrix needs to be invertible.

    Examples
    --------
    >>> from linkelf.core.operators.filters import Zpk
    >>> tau = 1e-11                                            # first-order low-pass 1 / (1 + s tau)
    >>> y = analog_step_response(Zpk(np.zeros(0), np.array([-1 / tau]), 1 / tau), [0.0, tau])
    >>> [round(float(v), 12) for v in y], round(float(1 - np.exp(-1)), 12)
    ([0.0, 0.632120558829], 0.632120558829)
    """
    t_s = np.asarray(t_s, dtype=float)
    scale = float(np.max(t_s)) if t_s.size and np.max(t_s) > 0 else 1.0
    a, b, c, d = _normalized_ss(zpk, scale)
    n = a.shape[0]
    aug = np.zeros((n + 1, n + 1))
    aug[:n, :n], aug[:n, n:] = a.real, b.real
    out = np.empty(t_s.size)
    for i, t in enumerate(t_s.ravel() / scale):
        x = linalg.expm(aug * t)[:n, n]
        out[i] = (c.real @ x).item() + d.real.item()
    return out.reshape(t_s.shape)
