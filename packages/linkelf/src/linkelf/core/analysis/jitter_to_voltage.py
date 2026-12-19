"""Jitter to voltage through the pulse slope, the pulses moved by their offsets, and the jitter left after clock recovery.

Timing becomes voltage only here. Equation
numbers refer to IEEE 802.3 annexes 93A and 178A.

Two models of a timing offset at the decision. The annexes' (:func:`jitter_response`, :func:`jitter_to_voltage_psd`): each
symbol's pulse moved by its own offset, to first order, through the slope h_J of the pulse at the sampling instant; the
dual-Dirac's PDF the peak distortion of A_DD h_J and the random jitter a Gaussian of sigma_X^2 sigma_RJ^2 sum h_J^2.
The moved pulses' (:func:`moved_pulse_eyes`, :func:`moved_pulse_pdf`): each symbol's pulse read where its offset moves
it, so no expansion is taken, for bounded offsets: a dual-Dirac, a bounded uncorrelated jitter, a duty-cycle distortion (whose
two UIs make two eyes), and a shift of the sampling instant itself (a sampler's offset, common to every cursor).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators.distributions import BinnedPdf, pam_levels, pdf_convolve, pdf_delta, pdf_from_masses, pdf_peak_distortion
from linkelf.core.operators.numeric import _vector, round_half_away
from linkelf.core.operators.transforms import fit_length
from linkelf.core.analysis.slicer_noise import response_psd

__all__ = ["jitter_response", "jitter_to_voltage_psd", "JitterPsds", "jitter_psds", "jitter_transfer_highpass", "MovedEye",
           "moved_pulse_eyes", "moved_pulse_pdf", "pdf_mixture", "BOUNDED_POINTS", "clock_offsets", "timing_correlation",
           "kernel_variance", "chain_pdf"]


def jitter_response(pulse_v, cursor, samples_per_ui, num_ui, *, dfe_span_ui=None, trim_edge_uis=False):
    """Symbol-spaced pulse slope h_J in V/UI at the cursor phase, by central difference (93A-28).

    h_J[n] = (p[c_n + 1] - p[c_n - 1]) * M / 2 at the samples c_n of the cursor phase.

    Reading of the text (P802.3dj D3.3 178A.1.7.4, Equation (178A-23), a draft): Delta t is not defined in
    Annex 178A; it is taken as T_b / M, the step of IEEE Std 802.3-2022 Equation (93A-28), a central difference over one
    sample on each side.

    Parameters
    ----------
    pulse_v : array_like
        Equalized pulse response.
    cursor : int
        0-based sample of the main cursor.
    samples_per_ui, num_ui : int
    dfe_span_ui : int, optional
        Restrict h_J to UI -1 .. dfe_span_ui around the cursor (sheet parameter
        ``LIMIT_JITTER_CONTRIB_TO_DFE_SPAN``); by default every UI of the pulse counts, starting at the
        first one where the early sample exists.
    trim_edge_uis : bool, default False
        Verification switch (``noise-jitter-wrap-row``). True takes UIs 1 to n - 2 of the pulse's
        n UIs (first and last skipped) and, at the two phases next to a UI boundary, one UI fewer with a zero
        appended; ``num_ui`` and ``dfe_span_ui`` are then ignored. Default: every UI (93A-28 takes the slope at
        every n).

    Returns
    -------
    numpy.ndarray
        num_ui values in V/UI.

    Notes
    -----
    When the cursor phase is the first sample of a UI, the first UI has no early sample and is skipped.

    See Also
    --------
    jitter_to_voltage_psd

    Examples
    --------
    >>> jitter_response([0.0, 1.0, 2.0, 1.0, 0.0, 0.0], 2, 2, 3).tolist()
    [0.0, -1.0, 0.0]
    """
    pulse_v = _vector(pulse_v)
    M = int(samples_per_ui)
    if trim_edge_uis:
        n, q = int(round_half_away(pulse_v.size / M)), cursor % M
        rows = np.arange(2 if q == 0 else 1, n - 2 if q == M - 1 else n - 1)
        h = (pulse_v[q + M * rows + 1] - pulse_v[q + M * rows - 1]) / 2 * M
        return np.r_[h, 0.0] if q in (0, M - 1) else h
    if dfe_span_ui is not None:
        centres = cursor + M * np.arange(-1, dfe_span_ui + 1)
        if centres[0] < 1 or centres[-1] + 1 >= pulse_v.size:
            raise IndexError("the DFE span reaches beyond the pulse")
    else:
        start = cursor % M or M
        centres = np.arange(start, pulse_v.size - 1, M)
    return fit_length((pulse_v[centres + 1] - pulse_v[centres - 1]) * (M / 2), int(num_ui))


def jitter_to_voltage_psd(h_j_v_per_ui, jitter_rms_ui, symbol_power, f_baud_hz):
    """Voltage noise density of transition jitter, through the pulse-response slope (178A-23, 178A-24 of IEEE P802.3dj D3.3, a draft).

    S_jn(f) = sigma_X^2 * sigma_J^2 * |FFT(h_J)|^2 / f_baud, the one explicit step where timing becomes
    voltage in the statistical engine. With sigma_J^2 = A_DD^2 + sigma_RJ^2 this is the S_jn of that equation.

    Parameters
    ----------
    h_j_v_per_ui : array_like
        Symbol-spaced slope h_J in V/UI (:func:`jitter_response`); last axis UI.
    jitter_rms_ui : float or array_like
        RMS timing jitter sigma_J in UI. An array broadcasts over leading axes, for example
        ``[a_dd_ui, sigma_rj_ui]`` gives one line per source. Independent components add in variance:
        a dual-Dirac +-A_DD contributes A_DD^2.
    symbol_power : float
        Symbol variance sigma_X^2 (:func:`linkelf.core.operators.distributions.pam_power`).
    f_baud_hz : float

    Returns
    -------
    numpy.ndarray
        Two-sided density in V^2/Hz on the UI-rate FFT grid.

    Notes
    -----
    The model displaces each symbol's pulse by its own timing error tau_n, so the voltage error is
    sum_k h_J[k] a_(n-k) tau_(n-k). With white data independent of the jitter, a_n tau_n is white
    with variance sigma_X^2 E[tau^2] whatever the spectrum of tau, so only the jitter variance
    enters. A jitter spectrum S_tau (UI^2/Hz, for example after
    :func:`jitter_transfer_highpass`) enters through its RMS, ``psd_rms_v(S_tau, delta_f_hz)``.

    See Also
    --------
    jitter_response, jitter_transfer_highpass, jitter_psds

    Examples
    --------
    >>> s = jitter_to_voltage_psd([0.5, -0.5], 0.1, 1.0, 1e9)
    >>> [round(v * 1e9, 6) for v in s.tolist()]
    [0.0, 0.01]
    >>> jitter_to_voltage_psd([1.0, 0.0], [0.1, 0.2], 1.0, 1.0).round(6).tolist()
    [[0.01, 0.01], [0.04, 0.04]]
    """
    variance = np.square(np.asarray(jitter_rms_ui, dtype=float))
    return response_psd(h_j_v_per_ui, symbol_power * variance, f_baud_hz)


class JitterPsds(NamedTuple):
    deterministic_v2_per_hz: np.ndarray
    random_v2_per_hz: np.ndarray


def jitter_psds(h_j_v_per_ui, symbol_power, a_dd_ui, sigma_rj_ui, f_baud_hz):
    """Dual-Dirac and random jitter noise as separate ledger lines; their sum is S_jn (178A-24, -45).

    Parameters
    ----------
    h_j_v_per_ui : array_like
    symbol_power : float
    a_dd_ui, sigma_rj_ui : float
        Dual-Dirac amplitude and random jitter RMS in UI.
    f_baud_hz : float

    Returns
    -------
    JitterPsds

    See Also
    --------
    jitter_to_voltage_psd

    Examples
    --------
    >>> j = jitter_psds([1.0], 1.0, 0.1, 0.2, 1.0)
    >>> round(float(j.deterministic_v2_per_hz[0]), 6), round(float(j.random_v2_per_hz[0]), 6)
    (0.01, 0.04)
    """
    return JitterPsds(jitter_to_voltage_psd(h_j_v_per_ui, a_dd_ui, symbol_power, f_baud_hz),
                      jitter_to_voltage_psd(h_j_v_per_ui, sigma_rj_ui, symbol_power, f_baud_hz))


def jitter_transfer_highpass(f_hz, timing_psd_ui2_per_hz, f_corner_hz, order=1):
    """Timing spectrum left after clock recovery: a CDR jitter-transfer high-pass.

    A CDR tracks jitter below its corner frequency; the timing error between data and sampling clock
    is the input jitter times |1 - H_jtf(f)|^2. For a first-order loop that is
    (f/f_c)^2 / (1 + (f/f_c)^2); ``order`` n uses (f/f_c)^(2n) / (1 + (f/f_c)^(2n)).

    Parameters
    ----------
    f_hz : array_like
        Frequency of each density value in Hz; negative frequencies (the upper half of an FFT grid,
        e.g. ``numpy.fft.fftfreq(n, 1 / f_baud_hz)``) count by magnitude.
    timing_psd_ui2_per_hz : array_like
        Timing jitter density in UI^2/Hz; broadcasts with ``f_hz``.
    f_corner_hz : float
        Jitter-transfer corner (3 dB) frequency in Hz.
    order : int, default 1
        High-pass order.

    Returns
    -------
    numpy.ndarray
        Untracked timing density in UI^2/Hz.

    Notes
    -----
    Apply before :func:`jitter_to_voltage_psd`, which takes the RMS of the result. Annex 93A applies no jitter
    transfer: its A_DD and sigma_RJ already describe the untracked jitter.

    See Also
    --------
    jitter_to_voltage_psd

    Examples
    --------
    >>> jitter_transfer_highpass([0.0, 1e6, 1e9], 1.0, 1e6).round(6).tolist()
    [0.0, 0.5, 0.999999]
    >>> float(jitter_transfer_highpass(1e6, 1.0, 1e6, order=2))
    0.5
    """
    ratio = (np.abs(np.asarray(f_hz, dtype=float)) / f_corner_hz) ** (2 * int(order))
    return np.asarray(timing_psd_ui2_per_hz) * ratio / (1 + ratio)


# ------------------------------------------------------------------ the moved pulses

#: the points a bounded uncorrelated jitter's distribution per UI is taken at by the moved pulses (odd, so 0 is one of them)
BOUNDED_POINTS = 33


def clock_offsets(dd_ui=0.0, bounded=None, *, phases_ui=()):
    """A clock's offset per UI as the moved pulses take it, ``(values_ui, probabilities)``: a clock path's per-phase offsets
    (``phases_ui``, each UI on one of them, as many UIs on each), a dual-Dirac of +-``dd_ui``
    and a bounded uncorrelated jitter's distribution per UI (:func:`~linkelf.core.noise.jitter.timing_distribution` at
    :data:`BOUNDED_POINTS`; one shaped by a filter is taken by its marginal), independent and added; None with none.

    Examples
    --------
    >>> clock_offsets(0.05)
    (array([-0.05,  0.05]), array([0.5, 0.5]))
    >>> from linkelf.core.noise.jitter import BoundedJitter
    >>> x, p = clock_offsets(0.05, BoundedJitter(0.02))
    >>> x.size, round(float(np.sum(p * x ** 2)), 6)                   # 0.05^2 + 0.02^2 / 3, to the grid
    (66, 0.002634)
    >>> clock_offsets() is None
    True
    >>> clock_offsets(phases_ui=(0.03, -0.01, -0.01, -0.01))
    (array([ 0.03, -0.01, -0.01, -0.01]), array([0.25, 0.25, 0.25, 0.25]))
    """
    from linkelf.core.noise.jitter import timing_distribution

    parts = []
    if len(phases_ui):
        c = np.asarray(phases_ui, dtype=float).ravel()
        parts.append((c, np.full(c.size, 1.0 / c.size)))
    if dd_ui:
        parts.append((np.array([-float(dd_ui), float(dd_ui)]), np.array([0.5, 0.5])))
    if bounded is not None and float(bounded.amplitude):
        parts.append(timing_distribution(bounded, n_bins=BOUNDED_POINTS))
    if not parts:
        return None
    x, p = parts[0]
    for y, q in parts[1:]:
        x, p = (x[:, None] + y[None, :]).ravel(), (p[:, None] * q[None, :]).ravel()
    return np.asarray(x, dtype=float), np.asarray(p, dtype=float)


class MovedEye(NamedTuple):
    """One eye of the moved pulses (:func:`moved_pulse_eyes`).

    Attributes
    ----------
    weight : float
        Its share of the decisions.
    pdf : BinnedPdf
        The interference at the decision in this eye, as the top level sees it: every other cursor's residual, each symbol's pulse
        read where its offsets move it, and the cursor's own deviation from its unmoved value (the top level's signal less its
        unmoved value: negative where the moved pulse reads lower, toward the threshold below the level).
    shift_ui : float
        The sampling instant's offset in this eye, UI (positive: later).
    own_ui : float
        The deterministic offset of the decision's own symbol in this eye (a duty-cycle distortion's +pp/2 or -pp/2), UI.
    others : BinnedPdf
        ``pdf`` without the cursor's own deviation: every other cursor's residual alone.
    own_v, own_p : numpy.ndarray
        The cursor's own deviation for each of its offsets, as the top level sees it, and their probabilities (``pdf`` is ``others``
        convolved with these masses).
    own_slope_v_per_ui : numpy.ndarray
        The slope of the decision's own moved pulse at the instant for each of those offsets, V per UI (the top level's), a central
        difference over a sample either side as h_J (Equation (93A-28)): a random jitter's first order there.
    slope2_v2_per_ui2 : float
        The sum over the other cursors of the mean square slope of each one's moved pulse at the instant, over its offsets (V/UI
        squared, for a symbol of level 1): a random jitter of sigma UI adds sigma^2 sigma_X^2 times this, with
        sigma^2 (own slope)^2, where the annexes add sigma^2 sigma_X^2 sum h_J^2 at the unmoved instant.
    """

    weight: float
    pdf: BinnedPdf
    shift_ui: float
    own_ui: float
    others: BinnedPdf = None
    own_v: np.ndarray = None
    own_p: np.ndarray = None
    own_slope_v_per_ui: np.ndarray = None
    slope2_v2_per_ui2: float = 0.0


def _distribution(x) -> tuple:
    """An offset's distribution ``(values_ui, probabilities)`` as arrays, the probabilities summing to 1; None is no offset."""
    if x is None:
        return np.zeros(1), np.ones(1)
    v, p = (np.atleast_1d(np.asarray(a, dtype=float)).ravel() for a in x)
    if v.size != p.size or v.size == 0 or not np.all(p >= 0) or not p.sum() > 0:
        raise ValueError("an offset's distribution is (values_ui, probabilities) of one size, the probabilities not negative")
    return v, p / p.sum()


def _read(p, t, interp) -> np.ndarray:
    """``p`` read at sample positions ``t`` (any shape, between samples too) as a sampler reads a waveform: 4-point Lagrange
    interpolation (``"cubic"``) or linear between the two samples about it (``"linear"``), the record 0 beyond its ends."""
    t = np.asarray(t, dtype=float)
    i = np.floor(t).astype(np.int64)
    f = t - i
    q = np.r_[np.zeros(4), p, np.zeros(4)]
    ok = (i >= -3) & (i <= p.size + 1)
    j = np.where(ok, i, 0) + 4
    if interp == "linear":
        return np.where(ok, (1 - f) * q[j] + f * q[j + 1], 0.0)
    w = (-f * (f - 1) * (f - 2) / 6, (f + 1) * (f - 1) * (f - 2) / 2, -(f + 1) * f * (f - 2) / 2, (f + 1) * f * (f - 1) / 6)
    return np.where(ok, w[0] * q[j - 1] + w[1] * q[j] + w[2] * q[j + 1] + w[3] * q[j + 2], 0.0)


def _read_moved(p, t, tau_samples, interp) -> np.ndarray:
    """The pulse ``p`` with its symbol moved later by ``tau_samples`` (a held symbol moved by a fraction u of a sample splits its area
    between two samples, 1 - u and u, as a time-domain transmitter's jittered hold does, so the moved pulse is linear between the
    unmoved one's samples), read at ``t`` by the sampler's interpolation ``interp``."""
    i = np.floor(tau_samples)
    u = tau_samples - i
    return (1 - u) * _read(p, t - i, interp) + u * _read(p, t - i - 1, interp)


def _interference(r, weights, levels, bin_v, drop_small_cursors) -> BinnedPdf:
    """The PDF of sum_n a_n r[j_n, n] over independent equiprobable levels a_n and independent offsets j_n of ``weights``: the cursors
    whose values over the offsets all fall on one bin at every level by the peak distortion of their likeliest value (as an unmoved
    pulse's), the others each from its masses, convolved in."""
    first = int(np.argmax(weights))
    if r.shape[1] == 0:
        return pdf_delta(bin_v)
    scaled = levels[:, None, None] * r[None, :, :]                                     # (L, J, N)
    bins = round_half_away(scaled / bin_v)
    still = np.all(bins == bins[:, :1, :], axis=(0, 1))
    out = pdf_peak_distortion(r[first, still], levels.size, bin_v, drop_small_cursors=drop_small_cursors)
    w = np.repeat(weights[None, :], levels.size, axis=0).ravel() / levels.size
    for k in np.flatnonzero(~still):
        at, mass = np.unique(bins[:, :, k].ravel().astype(np.int64), return_inverse=True)
        mass = np.bincount(mass, weights=w)
        if at.size * 8 < at[-1] - at[0] + 1:                  # a few masses far apart: added as shifted copies
            y = np.zeros(out.y.size + int(at[-1] - at[0]))
            for b0, m0 in zip(at - at[0], mass):
                y[b0: b0 + out.y.size] += m0 * out.y
            out = BinnedPdf(out.min_bin + int(at[0]), y, bin_v)
        else:
            out = pdf_convolve(out, pdf_from_masses(scaled[:, :, k].ravel(), w, bin_v))
    return out


#: the Gauss-Hermite points a symbol's own random jitter is taken at on the other cursors by the moved pulses
RANDOM_POINTS = 7


def moved_pulse_eyes(pulse_v, cursor, samples_per_ui, n_levels, bin_v, *, offsets_ui=None, alternating_ui=0.0, shifts_ui=None,
                     alternating_shift_ui=0.0, random_ui=0.0, cancelled_v=(), interp="cubic", drop_small_cursors=False) -> tuple:
    """The interference at a decision with each symbol's pulse moved by its offsets, eye by eye.

    The decision at the sample ``cursor`` of a pulse ``pulse_v`` reads sum_n a_n p(t_s - n T - tau_n + delta), each symbol a_n
    moved later by its own offset tau_n and the sampling instant by delta. Where the annexes take tau_n to first order through
    the slope h_J (:func:`jitter_response`), each pulse is read here where its offset puts it. Its offsets are:

    - ``offsets_ui``: each symbol's own, independent from symbol to symbol, of one distribution (a transmitter's dual-Dirac, its
      bounded uncorrelated jitter, their convolution);
    - ``alternating_ui``: half a duty-cycle distortion's peak to peak, a: +a at even symbols and -a at odd ones, so the decision
      at an even symbol sees +a on its own and on every even cursor from it, -a on the odd ones, and at an odd symbol the other way:
      two eyes, each half the decisions;
    - ``shifts_ui``: the sampling instant's own offset, common to every cursor of a decision (a sampler's bounded jitter as a
      distribution): one eye per value, of its probability;
    - ``alternating_shift_ui``: half a sampler's duty-cycle distortion's peak to peak: the sampling instant +a at the decision of an
      even symbol and -a at an odd one (a sampler's UI k reads symbol k, its phase counting every delay from the start of the run),
      on the two eyes of ``alternating_ui``'s alternation.

    A transmitter moves a held symbol: a fraction of a sample splits its area between two samples, so a symbol's moved pulse is
    linear between the unmoved one's samples (exactly what a time-domain transmitter's jittered hold gives ahead of linear
    blocks). The sampler reads the waveform at its instant by ``interp``, as a time-domain sampler does.

    Parameters
    ----------
    pulse_v : array_like
        The pulse at the decision, for a symbol of level 1 (through the Rx FFE: an FFE acts on the waveform, so moving a symbol
        moves its equalized pulse alike).
    cursor : int
        Its sample at the sampling instant.
    samples_per_ui, n_levels : int
        The levels equally spaced and equally likely (:func:`~linkelf.core.operators.distributions.pam_levels`).
    bin_v : float
    offsets_ui, shifts_ui : (array_like, array_like), optional
        ``(values_ui, probabilities)``, positive later. None: no offset.
    alternating_ui, alternating_shift_ui : float, default 0
    random_ui : float, default 0
        Each symbol's own random jitter, RMS UI, Gaussian, on the other cursors only: taken with ``offsets_ui`` at the
        :data:`RANDOM_POINTS` points of a Gauss-Hermite rule, so that each cursor's random jitter acts through the slope where its
        offset moves it. The decision's own random jitter is left to the caller in closed form (``own_slope_v_per_ui``), so that
        a Gaussian's tail is kept where it matters most.
    cancelled_v : array_like, default ()
        What a DFE subtracts for each post-cursor 1, 2, ... (for a symbol of level 1): the residual of a moved post-cursor is its
        moved value less this.
    interp : {"cubic", "linear"}, default "cubic"
        The sampler's interpolation between samples.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`~linkelf.core.operators.distributions.pdf_peak_distortion` for the cursors no offset moves by a bin. True removes
        cursors of at most one bin.

    Returns
    -------
    tuple of MovedEye
        One per eye: two with either alternation (the even symbol's first), each times one per value of ``shifts_ui``.

    Raises
    ------
    ValueError
        A cursor outside the pulse, an interpolation that is neither, or a distribution that is not one.

    Notes
    -----
    Each eye's PDF is the convolution over the cursors of each one's PDF, independent from cursor to cursor since each symbol's
    offset and level are (a bounded jitter shaped by a filter has its marginal taken, the filter's correlation from UI to UI left
    out). A cursor whose values over the offsets fall on one bin at every level is taken by its likeliest value, by the peak
    distortion of an unmoved pulse; so with no offset at all the PDF is the peak distortion of the residual at the cursor's phase,
    and with offsets far below a sample the slope's first order.

    The cursor's own deviation is the top level's: its signal less its unmoved value. With symmetric levels the bottom level errs as
    the top does, mirrored, so the PDF's lower tail below -A gives the error ratio of either outer level at A from its threshold;
    an inner level of PAM4 sees its deviation scaled by its level, which this does not hold.

    Examples
    --------
    A triangle pulse 2 UI wide at 8 samples per UI, sampled at its peak, a dual-Dirac of 1/8 UI: the decision's own pulse is read a
    sample early or late, 7/8 of its peak either way (a deviation of -1/8), and its neighbours at 1/8 of it with the symbol's sign
    and the offset's.

    >>> tri = np.r_[np.arange(0, 9), np.arange(7, -1, -1)] / 8
    >>> e = moved_pulse_eyes(tri, 8, 8, 2, 1 / 64, offsets_ui=([-0.125, 0.125], [0.5, 0.5]))
    >>> len(e), round(float(np.sum(e[0].pdf.x_v * e[0].pdf.y)), 6), float(e[0].pdf.x_v.min())
    (1, -0.125, -0.375)
    """
    p = _vector(pulse_v).astype(float)
    M, c, L = int(samples_per_ui), int(cursor), int(n_levels)
    if not 0 <= c < p.size:
        raise ValueError(f"the cursor, sample {c}, is outside the pulse of {p.size}")
    if interp not in ("cubic", "linear"):
        raise ValueError('interp is "cubic" or "linear"')
    xo, po = _distribution(offsets_ui)
    xs, ps = _distribution(shifts_ui)
    a, a_s = float(alternating_ui), float(alternating_shift_ui)
    levels = pam_levels(L)
    # every cursor some offset can move onto the pulse: a symbol a UI before the record's start, moved earlier, reads its first samples
    reach = int(np.ceil((np.max(np.abs(xo)) + 5 * abs(float(random_ui)) + abs(a) + np.max(np.abs(xs)) + abs(a_s)) * M)) + 2
    n = np.arange(-((c + reach) // M) if reach > 2 else -(c // M), (p.size - 1 - c + (reach if reach > 2 else 0)) // M + 1)
    cancelled = np.atleast_1d(np.asarray(cancelled_v, dtype=float)).ravel()
    b = np.zeros(n.size)
    post = np.flatnonzero((n >= 1) & (n <= cancelled.size))
    b[post] = cancelled[n[post] - 1]
    main = int(np.flatnonzero(n == 0)[0])
    others = n != 0
    parity = np.where(n % 2 == 0, 1.0, -1.0)
    eyes = []
    xr, pr = xo, po                                                            # the other cursors' offsets, with the random jitter
    if random_ui:
        g, gw = np.polynomial.hermite_e.hermegauss(RANDOM_POINTS)
        xr = (xo[:, None] + float(random_ui) * g[None, :]).ravel()
        pr = (po[:, None] * (gw / gw.sum())[None, :]).ravel()
    for s, ws in (((1.0, 0.5), (-1.0, 0.5)) if a or a_s else ((0.0, 1.0),)):
        det = s * a * parity                                                  # each cursor's symbol's deterministic offset
        tau = (det[None, :] + xo[:, None]) * M                                # (J, N), samples later
        tau_r = (det[None, others] + xr[:, None]) * M
        for d, wd in zip(xs + s * a_s, ps):
            t = (c + n * M + d * M)[None, :]
            v = _read_moved(p, t[:, [main]], tau[:, [main]], interp)[:, 0]
            v_o = _read_moved(p, t[:, others], tau_r, interp)
            slope = (_read_moved(p, t[:, [main]] + 1, tau[:, [main]], interp) - _read_moved(p, t[:, [main]] - 1, tau[:, [main]], interp))[:, 0]
            slope_o = (_read_moved(p, t[:, others] + 1, tau_r, interp) - _read_moved(p, t[:, others] - 1, tau_r, interp)) * (M / 2)
            isi = _interference(v_o - b[None, others], pr, levels, bin_v, drop_small_cursors)
            own = levels[-1] * (v - p[c])
            deviation = pdf_from_masses(own, po, bin_v)
            eyes.append(MovedEye(float(ws * wd), pdf_convolve(isi, deviation), float(d), float(s * a), isi, own, po.copy(),
                                 levels[-1] * slope * (M / 2), float(np.sum(pr[:, None] * slope_o ** 2))))
    return tuple(eyes)


def pdf_mixture(eyes) -> BinnedPdf:
    """The PDF of the decisions over several eyes, each of its weight: ``sum_e w_e pdf_e`` on one grid, the weights normalized.

    Parameters
    ----------
    eyes : sequence of MovedEye or (weight, BinnedPdf)
        PDFs of one bin, on the grid (integer ``min_bin``).

    Returns
    -------
    BinnedPdf

    Raises
    ------
    ValueError
        No eye or no weight, or bins that differ.

    Examples
    --------
    >>> pdf_mixture([(1.0, BinnedPdf(-1, np.array([1.0]), 1.0)), (1.0, BinnedPdf(1, np.array([1.0]), 1.0))]).y.tolist()
    [0.5, 0.0, 0.5]
    """
    pairs = [(float(e[0]), e[1]) for e in eyes]
    total = sum(w for w, _ in pairs)
    if not pairs or not total > 0:
        raise ValueError("a mixture needs eyes of positive weight")
    bin_v = pairs[0][1].bin_v
    if any(q.bin_v != bin_v for _, q in pairs):
        raise ValueError("bin size must be equal")
    first = min(int(q.min_bin) for _, q in pairs)
    y = np.zeros(max(int(q.min_bin) + q.y.size for _, q in pairs) - first)
    for w, q in pairs:
        y[int(q.min_bin) - first: int(q.min_bin) - first + q.y.size] += w / total * q.y
    return BinnedPdf(first, y, bin_v)


def moved_pulse_pdf(pulse_v, cursor, samples_per_ui, n_levels, bin_v, **moves) -> BinnedPdf:
    """The interference at a decision with each symbol's pulse moved by its offsets, over every eye (:func:`moved_pulse_eyes`, whose
    keywords it takes, mixed by :func:`pdf_mixture`): what a count of errors over all the decisions sees.

    Examples
    --------
    A duty-cycle distortion of 1/4 UI peak to peak on the triangle pulse: each eye reads its own symbol a sample late or early, 7/8
    of the peak, and one neighbour, moved the other way, at 1/8 of it (the other at 0): -1/8 and -1/8 plus or minus 1/8, in both eyes.

    >>> tri = np.r_[np.arange(0, 9), np.arange(7, -1, -1)] / 8
    >>> q = moved_pulse_pdf(tri, 8, 8, 2, 1 / 64, alternating_ui=0.125)
    >>> sorted(set(np.round(q.x_v[q.y > 0], 6).tolist())), q.y[q.y > 0].round(6).tolist()
    ([-0.25, 0.0], [0.5, 0.5])
    """
    return pdf_mixture(moved_pulse_eyes(pulse_v, cursor, samples_per_ui, n_levels, bin_v, **moves))


# ------------------------------------------------------------------ each offset through its own kernel

def timing_correlation(f_hz, psd_ui2_per_hz, f_baud_hz, n_lags, weight=None) -> np.ndarray:
    """The autocorrelation of a per-UI timing offset drawn from a spectrum: R(d) = E[tau_k tau_(k+d)], UI^2, d = 0 .. n_lags - 1.

    A clock draws one offset per UI, so the offsets' spectrum lies within 0 to f_b / 2, where a one-sided table S (UI^2/Hz) gives
    R(d) = int_0^(f_b / 2) S(f) W(f) cos(2 pi f d / f_b) df, with W an optional power transfer (a clock recovery's |1 - H|^2). The
    table is read as :func:`~linkelf.core.noise.phase_noise.spectrum_variance` reads one, so R(0) is the variance a walk takes of
    it; a table past f_b / 2 is folded into the band by the caller first (the band rule,
    :func:`~linkelf.core.noise.jitter.fold_to_band`). White jitter of sigma per UI is the flat table 2 sigma^2 / f_b: sigma^2 at
    lag 0 and nothing at the others.

    Parameters
    ----------
    f_hz, psd_ui2_per_hz : array_like
        The table.
    f_baud_hz : float
    n_lags : int
        At least 1.
    weight : callable, optional
        ``weight(f) -> array``, a power transfer.

    Returns
    -------
    numpy.ndarray
        R(0) .. R(n_lags - 1).

    Examples
    --------
    >>> r = timing_correlation([0.0, 5e9], [2 * 0.01 ** 2 / 1e10] * 2, 1e10, 3)        # white: 1e-4 UI^2 at lag 0 only
    >>> round(float(r[0]) / 1e-4, 9), bool(np.all(np.abs(r[1:]) < 1e-9))
    (1.0, True)
    """
    from linkelf.core.noise.phase_noise import spectrum_variance

    if int(n_lags) < 1:
        raise ValueError("n_lags is at least 1")
    nyq = float(f_baud_hz) / 2
    out = np.zeros(int(n_lags))
    out[0] = spectrum_variance(f_hz, psd_ui2_per_hz, 0.0, nyq, weight)
    for d in range(1, int(n_lags)):
        def w(f, d=d):
            g = np.cos(2 * np.pi * np.asarray(f, dtype=float) * d / float(f_baud_hz))
            return g if weight is None else g * np.asarray(weight(f), dtype=float).real
        out[d] = spectrum_variance(f_hz, psd_ui2_per_hz, 0.0, nyq, w)
    return out


def _autocorrelation(x, d) -> float:
    return float(np.dot(x[: x.size - d], x[d:])) if d < x.size else 0.0


def kernel_variance(slope_v_per_ui, weights, correlation_ui2, symbol_power) -> float:
    """The variance of a timing offset's voltage error at a decision, offset by offset through a kernel, to first order.

    The error is e = sum_k tau_k u_k z_k, with z_k = sum_m b_m a_(k+m) a moving sum of the symbols (variance ``symbol_power`` each,
    independent): a transmitter that moves each symbol's pulse (b = 1, u the pulse's slope h_J at the instant, Equation (93A-28)),
    one that moves its transitions (b = 1, -1 and u the step response's slope: the steps a_k - a_(k-1)), one whose jitter moves the
    UIs of its Tx FFE's output (b the FFE's taps, or their steps), or a sampler ahead of a symbol-spaced Rx FFE (u the taps, b the
    pulse's slope ahead of the FFE: each tap's sample moved by its own offset). With the offsets' autocorrelation R (independent of
    the symbols), Var e = sigma_X^2 sum_d R(d) R_u(d) R_b(d) over the lags d both kernels span, R_x the autocorrelation of x. With b
    of one tap it is sigma_X^2 R(0) sum u^2, the annexes' term, whatever the jitter's spectrum; with b = 1, -1 and white jitter it is
    2 sigma_X^2 sigma^2 sum u^2, and in general 2 sigma_X^2 sum u^2 (R(0) - R(1) rho_u), rho_u the slope's own correlation at one
    UI.

    Parameters
    ----------
    slope_v_per_ui, weights : array_like
        u and b.
    correlation_ui2 : array_like
        R(0), R(1), ..., at least as many lags as the shorter of the two kernels has taps.
    symbol_power : float

    Returns
    -------
    float

    Raises
    ------
    ValueError
        Too few lags.

    Examples
    --------
    >>> kernel_variance([0.5, 0.25], [1.0], [1e-4], 1.0)              # the annexes' term: sigma^2 sum h_J^2
    3.125e-05
    >>> round(kernel_variance([0.5, 0.25], [1.0, -1.0], [1e-4, 0.0], 1.0) / 3.125e-05, 9)   # transitions, white: twice
    2.0
    >>> round(kernel_variance([0.5, 0.25], [1.0, -1.0], [1e-4, 1e-4], 1.0) / 3.125e-05, 9)  # slow: the pulse's slope's, 0.375
    1.2
    """
    u, b = _vector(slope_v_per_ui).astype(float), _vector(weights).astype(float)
    r = _vector(correlation_ui2).astype(float)
    span = min(u.size, b.size)
    if r.size < span:
        raise ValueError(f"the offsets' correlation is needed at {span} lags, and {r.size} are given")
    total = r[0] * _autocorrelation(u, 0) * _autocorrelation(b, 0)
    for d in range(1, span):
        total += 2 * r[d] * _autocorrelation(u, d) * _autocorrelation(b, d)
    return float(symbol_power) * float(total)


def _shift_add(dst, src, k, w) -> None:
    """dst += w * src shifted by k bins (positive: up), on one grid."""
    if k >= 0:
        dst[k:] += w * src[: src.size - k] if k else w * src
    else:
        dst[: dst.size + k] += w * src[-k:]


def chain_pdf(base_v, moved_v, weights, probabilities, levels, bin_v, *, drop_small_cursors=False, fixed=None) -> BinnedPdf:
    """The PDF of sum_i a_i (base_i + sum_m b_m D[t_(i-m), i - m]): symbols a_i, independent and equally likely over ``levels``,
    each weighted by its unmoved value and by the moves of the offsets t_k that reach it, the offsets independent from index to
    index, each of ``probabilities`` over the rows of ``moved_v``.

    A transmitter that moves its transitions shares each offset between the two symbols either side of its edge (b = 1, -1): the
    distribution is a chain over the shared offsets, not a product of independent terms per symbol. It is built exactly: a state
    holds the last len(b) - 1 offsets, and each index convolves each state's PDF with its symbol's levels at the coefficient its
    offsets give, so the support is the true bound. With b of one tap it is the moved pulses' independent form; with no move it is
    :func:`~linkelf.core.operators.distributions.pdf_peak_distortion` of ``base_v``. ``D`` holds the exact moved values (a pulse or
    step response read where the offset puts it, less its unmoved value), so no expansion is taken.

    Indices whose coefficient rounds to the same bins for every level over every state's range (among them every index of a
    deterministic offset, one row of ``D``) are taken by that one coefficient, by the peak distortion; the chain runs over the
    stretch between the first and the last that move.

    Parameters
    ----------
    base_v : array_like
        The unmoved coefficient of each index, V for a symbol of level 1.
    moved_v : array_like
        ``D``, (P, N): the move of index k's response for each of the P offsets.
    weights : array_like
        b, the symbols' filter (B taps).
    probabilities : array_like
        Each offset's probability (P).
    levels : array_like
        The symbols' levels.
    bin_v : float
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`~linkelf.core.operators.distributions.pdf_peak_distortion` for the indices that no offset moves and no pattern holds.
        True removes cursors of at most one bin.
    fixed : dict, optional
        ``{index: level}``: symbols held at a level, the law conditional on them (an error ratio's patterns); the
        other symbols over ``levels`` as before.

    Returns
    -------
    BinnedPdf

    Examples
    --------
    One transition's offset of +-1 shared by two symbols of +-1, the step's move 0.5 either way: the two coefficients are 0.5 t and
    -0.5 t, so the sum is 0 or +-1, never +-0.5, which two independent offsets would give.

    >>> q = chain_pdf([0.0, 0.0], [[-0.5, 0.0], [0.5, 0.0]], [1.0, -1.0], [0.5, 0.5], [-1.0, 1.0], 0.5)
    >>> q.x_v[q.y > 0].tolist(), q.y[q.y > 0].tolist()
    ([-1.0, 0.0, 1.0], [0.25, 0.5, 0.25])

    The same with the first symbol held at +1: the second is +1 (no step, 0) or -1 (a step of 2, moved +-0.5 each way, +-1).

    >>> q = chain_pdf([0.0, 0.0], [[-0.5, 0.0], [0.5, 0.0]], [1.0, -1.0], [0.5, 0.5], [-1.0, 1.0], 0.5, fixed={0: 1.0})
    >>> q.x_v[q.y > 0].tolist(), q.y[q.y > 0].tolist()
    ([-1.0, 0.0, 1.0], [0.25, 0.5, 0.25])
    """
    base = _vector(base_v).astype(float)
    D = np.atleast_2d(np.asarray(moved_v, dtype=float))
    b = _vector(weights).astype(float)
    p = _vector(probabilities).astype(float)
    lv = _vector(levels).astype(float)
    P, N = D.shape
    if p.size != P or base.size != N:
        raise ValueError("the moves' table is (offsets, indices), as many offsets as probabilities and indices as base values")
    p = p / p.sum()
    B = b.size
    n = N + B - 1                                                         # the last offsets reach B - 1 indices past the table
    base = np.r_[base, np.zeros(B - 1)]
    Dp = np.r_["1", D, np.zeros((P, B - 1))]
    held = {} if fixed is None else {int(k): float(v) for k, v in dict(fixed).items() if 0 <= int(k) < n}
    # each index's coefficient over every offset window lies in [lo, hi]; it moves if any level rounds otherwise there
    lo, hi = base.copy(), base.copy()
    for m_ in range(B):
        part = b[m_] * Dp[:, : n - m_]
        lo[m_:] += part.min(axis=0)
        hi[m_:] += part.max(axis=0)
    level_at = [np.array([held[i]]) if i in held else lv for i in range(n)]
    a_max = float(np.max(np.abs(lv)))
    moves = np.array([np.any(round_half_away(level_at[i] * lo[i] / bin_v) != round_half_away(level_at[i] * hi[i] / bin_v))
                      for i in range(n)], dtype=bool)
    one = (lo + hi) / 2                                                   # an index that does not move: its one coefficient
    # a held index that does not move adds its own level's value, rounded as the peak distortion rounds each cursor
    shift = sum(int(round_half_away(held[i] * one[i] / bin_v)) for i in held if not moves[i])
    free = np.array([i not in held for i in range(n)], dtype=bool)
    if not np.any(moves):
        q = pdf_peak_distortion(one[free], lv.size, bin_v, drop_small_cursors=drop_small_cursors, levels=lv) if np.any(free) \
            else pdf_delta(bin_v)
        return BinnedPdf(int(q.min_bin) + shift, q.y, bin_v)
    on = np.flatnonzero(moves)
    i0, i1 = int(on[0]), int(on[-1])
    outside = free.copy()
    outside[i0:i1 + 1] = False
    rest = one[outside]
    still = pdf_peak_distortion(rest, lv.size, bin_v, drop_small_cursors=drop_small_cursors, levels=lv) if rest.size else pdf_delta(bin_v)
    still = BinnedPdf(int(still.min_bin) + shift - sum(int(round_half_away(held[i] * one[i] / bin_v)) for i in held
                                                       if not moves[i] and i0 <= i <= i1), still.y, bin_v)
    # the chain over i0 .. i1: a state is the window of the last B - 1 offsets (index i - B + 1 .. i - 1), drawn independently
    states = [()] if B == 1 else [tuple(s) for s in np.ndindex(*([P] * (B - 1)))]
    index = {s: j for j, s in enumerate(states)}
    reach = int(np.sum(np.ceil(a_max * np.maximum(np.abs(lo[i0:i1 + 1]), np.abs(hi[i0:i1 + 1])) / bin_v + 0.5))) + 1
    width = 2 * reach + 1
    pdf = np.zeros((len(states), width))
    for s in states:
        pdf[index[s], reach] = float(np.prod([p[x] for x in s])) if s else 1.0
    for i in range(i0, i1 + 1):
        new = np.zeros_like(pdf)
        at = level_at[i]
        for s in states:
            src = pdf[index[s]]
            if not src.any():
                continue
            for q_ in range(P):
                window = (*s, q_)                                         # offsets of index i - B + 1 .. i
                g = base[i] + sum(b[m_] * Dp[window[B - 1 - m_], i - m_] for m_ in range(B) if i - m_ >= 0)
                dst = new[index[window[1:]]]
                for k in round_half_away(at * g / bin_v).astype(np.int64):
                    _shift_add(dst, src, int(k), p[q_] / at.size)
        pdf = new
    y = pdf.sum(axis=0)
    return pdf_convolve(BinnedPdf(-reach, y, bin_v), still)
