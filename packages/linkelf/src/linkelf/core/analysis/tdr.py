"""Time-domain reflectometry: TDR impedance, effective return loss (ERL) and modal return-loss masks.

A TDR drives one port of a channel with a filtered edge and reads the reflection. The steps are:
renormalize the reflection to the TDR's port impedance (:func:`renormalized_reflection`), filter it
with the edge (:func:`~linkelf.core.signal.analog.filters.gaussian_response`) and take its impulse response
(:mod:`linkelf.core.operators.transforms`); :func:`tdr_traces` then gives the impedance profile and the reflected
one-UI pulse, :func:`average_port_impedance` the port impedance, and :func:`erl_weight` with
:func:`effective_return_loss` the ERL of IEEE 802.3 Annex 93A.5. The worst-phase peak at a target
probability (:func:`worst_phase_peak_v`) also gives the common-mode noise of a mode-conversion pulse.
:func:`reflection_erl` is the whole of 93A.5 from a port's reflection coefficient, with a clause's numbers
(:class:`ErlSettings`), for the measurements that judge one port (the difference ERL of Annex 163A,
:mod:`linkelf.core.analysis.fixture_differences`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.operators import distributions as _pdf
from linkelf.core.operators.filters import butterworth_zpk, tukey_response, zpk_response
from linkelf.core.operators.transforms import drive_response
from linkelf.core.signal.analog.filters import gaussian_response
from linkelf.core.signal.analog.network import ResponseRules, impulse_of_response

__all__ = ["renormalized_reflection", "one_port_renormalized", "TdrTraces", "time_axis", "tdr_traces",
           "average_port_impedance", "erl_weight", "peak_at_probability_v", "worst_phase_peak_v", "Erl",
           "effective_return_loss", "ErlSettings", "ReflectionErl", "ERL_RESPONSE_RULES", "ERL_EDGE_DELAY_S",
           "reflection_erl", "rlcc_mask_db", "rlcc_flat_mask_db", "rldc_mask_db", "tdr_edge_drive",
           "impedance_from_step"]


def _db(x):
    with np.errstate(divide="ignore"):
        return 20 * np.log10(np.abs(x))


# ------------------------------------------------------------------ reflection seen by the TDR

def renormalized_reflection(s, z_from_ohm, z_to_ohm):
    """Port-1 reflection of a 2-port after renormalizing both ports from ``z_from_ohm`` to ``z_to_ohm``.

    S' = (S - r I)(I - r S)^-1 with r = (z_to - z_from) / (z_to + z_from); the result is S'_11. For
    the reflection at port 2, pass the reversed 2-port (:func:`~linkelf.core.signal.analog.channel.reverse_s2p`).

    Parameters
    ----------
    s : S2p
        The 2-port.
    z_from_ohm, z_to_ohm : float
        Reference impedance of ``s`` and the TDR's port impedance, in the same mode.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    A through stays matched at any reference; an all-zero 2-port at 100 ohm (each port a 100-ohm
    load) seen from 50 ohm reflects (100 - 50) / (100 + 50) = 1/3:

    >>> one = np.ones(1)
    >>> round(float(renormalized_reflection((0 * one, one, one, 0 * one), 50.0, 100.0)[0].real), 12)
    0.0
    >>> round(float(renormalized_reflection((0 * one, 0 * one, 0 * one, 0 * one), 100.0, 50.0)[0].real), 6)
    0.333333
    """
    s11, s12, s21, s22 = (np.asarray(x) for x in s)
    r = (z_to_ohm - z_from_ohm) / (z_to_ohm + z_from_ohm)
    a11, a12, a21, a22 = s11 - r, s12, s21, s22 - r
    b11, b12, b21, b22 = 1 - r * s11, -r * s12, -r * s21, 1 - r * s22
    return (a11 * b22 - a12 * b21) / (b11 * b22 - b12 * b21)


def one_port_renormalized(s11, z_from_ohm, z_to_ohm):
    """A one-port reflection renormalized from ``z_from_ohm`` to ``z_to_ohm``: (S - r) / (1 - r S).

    Parameters
    ----------
    s11 : array_like
        Reflection in a reference of ``z_from_ohm``.
    z_from_ohm, z_to_ohm : float
        Old and new reference impedance; r = (z_to - z_from) / (z_to + z_from).

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> round(float(one_port_renormalized(np.zeros(1), 100.0, 50.0)[0]), 6)
    0.333333
    """
    s11 = np.asarray(s11)
    r = (z_to_ohm - z_from_ohm) / (z_to_ohm + z_from_ohm)
    return (s11 - r) / (1 - r * s11)


# ------------------------------------------------------------------ TDR traces and port impedance

class TdrTraces(NamedTuple):
    t_s: np.ndarray  #: time of each sample (the TDR's edge delay removed)
    impedance_ohm: np.ndarray  #: impedance profile (step response)
    reflected_pulse: np.ndarray  #: reflection of a one-UI pulse (for ERL)


def time_axis(n_samples, dt_s, f_step_hz=None):
    """Sample times of an impulse response from an inverse DFT: ``k dt``, or ``k / (L df)``.

    Parameters
    ----------
    n_samples : int
    dt_s : float
        Sample interval.
    f_step_hz : float, optional
        Verification switch (``chan-time-base``). The frequency step of the spectrum the
        response came from. Given, the axis is k / (L df) with L = 2 floor(1 / (2 dt df) + 1/2); it differs
        from ``k dt`` by about an ulp.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> time_axis(3, 0.5).tolist(), time_axis(3, 0.5, 0.25).tolist()
    ([0.0, 0.5, 1.0], [0.0, 0.5, 1.0])
    """
    if f_step_hz is None:
        return np.arange(int(n_samples)) * dt_s
    length = 2 * int(np.floor(1 / dt_s / 2 / f_step_hz + 0.5))
    return np.arange(int(n_samples)) / (f_step_hz * length)


def tdr_traces(ir, dt_s, samples_per_ui, z_port_ohm, t_start_s, t_stop_s, t0_s=0.0, *, f_step_hz=None):
    """Impedance profile and reflected pulse from the impulse response of a filtered reflection.

    Parameters
    ----------
    ir : array_like
        Impulse response of the reflection (edge filter applied), samples at ``dt_s`` from ``t0_s``.
    dt_s : float
        Sample interval.
    samples_per_ui : int
        Samples per UI (the pulse is one UI long).
    z_port_ohm : float
        Single-ended TDR port impedance (:func:`~linkelf.core.analysis.tdr.impedance_from_step`).
    t_start_s, t_stop_s : float
        Window kept, from the first sample at or after ``t_start_s`` to the first at or after
        ``t_stop_s`` (both included; the record's end if none).
    t0_s : float, default 0
        Time of the first impulse-response sample (minus the edge delay).
    f_step_hz : float, optional
        Verification switch (``chan-time-base``). The frequency step of the spectrum ``ir``
        came from: the time axis is then ``k / (L df)`` (:func:`time_axis`). Default: ``k dt_s`` (93A.1.5
        leaves the discrete axis open).

    Returns
    -------
    TdrTraces

    See Also
    --------
    average_port_impedance, erl_weight

    Examples
    --------
    >>> r = tdr_traces([0.0, 0.2, 0.0, 0.0], 1.0, 2, 50.0, 1.0, 2.0)
    >>> r.t_s.tolist(), r.impedance_ohm.round(6).tolist(), r.reflected_pulse.tolist()
    ([1.0, 2.0], [150.0, 150.0], [0.2, 0.2])
    """
    ir = np.asarray(ir, dtype=float).ravel()
    t_s = time_axis(ir.size, dt_s, f_step_hz) + t0_s
    stop = min(int(np.searchsorted(t_s, t_stop_s)) + 1, ir.size)
    start = int(np.searchsorted(t_s[:stop], t_start_s))
    if start >= stop:
        start, stop = 0, ir.size
    window = ir[start:stop]
    return TdrTraces(t_s[start:stop], impedance_from_step(np.cumsum(window), z_port_ohm),
                     drive_response(window, np.ones(int(samples_per_ui))))


def average_port_impedance(t_s, impedance_ohm, t_from_s, t_k_s, *, record_start_s=None, f_step_hz=None):
    """Port impedance: the TDR impedance averaged from ``t_from_s`` on with weight exp(-(t - t_from)/T_k).

    Parameters
    ----------
    t_s, impedance_ohm : array_like
        TDR trace (:class:`TdrTraces`).
    t_from_s : float
        Start of the average (the first sample at or after it).
    t_k_s : float
        Decay time of the weight.
    record_start_s : float, optional
        Verification switch (``tdr-avg-start-offset``). Given (the engine passes the negative
        of the edge delay, -500 ps), the start sample is found on a record that begins at ``record_start_s``
        (with the trace's sample interval) and indexes the cut trace, so the average starts late by the
        window's start plus the edge delay (about 505 ps instead of at 3 T_r). Default: the first sample of
        the trace at or after ``t_from_s`` (the average starts at 3 T_r as intended; the port-impedance
        average is not part of 93A.5).
    f_step_hz : float, optional
        Verification switch (``chan-time-base``). With ``record_start_s``: the record's time
        axis is ``k / (L df)`` (:func:`time_axis`).

    Returns
    -------
    float

    Examples
    --------
    >>> float(average_port_impedance([0.0, 1.0, 2.0], [80.0, 100.0, 100.0], 1.0, 1.0))
    100.0
    """
    t_s, z = (np.asarray(v, dtype=float).ravel() for v in (t_s, impedance_ohm))
    if record_start_s is not None:
        dt = t_s[1] - t_s[0]
        full = record_start_s + time_axis(int(np.ceil((t_from_s - record_start_s) / dt)) + 10, dt, f_step_hz)
        start = int(np.flatnonzero(full >= t_from_s)[0])
        x, y = t_s[start:], z[start:]
    else:
        keep = t_s >= t_from_s
        x, y = t_s[keep], z[keep]
    w = np.exp(-(x - x[0]) / t_k_s)
    return float(np.mean(y * w) / np.mean(w))


def erl_weight(t_s, t_fx_s, ui_s, n_bx, rho_x, beta_x=0.0, *, include_sample_after_window=False, loss_only_with_dfe_span=False):
    """Reflection weighting G_rr of the ERL (IEEE 802.3 Annex 93A.5, 802.3cd form).

    0 before the fixture delay ``t_fx_s``; from there up to, but not including, t_k = t_fx + (N_bx + 1) UI
    it is rho_x (1 + rho_x) exp(-(x - N_bx - 1)^2 / (1 + N_bx)^2), x = (t - t_fx) / UI, times the near-end
    loss gain 10^(beta_x (t - t_k) / 20) when N_bx > 0; 1 from t_k on (Eqs. (93A-61), (93A-62)).

    Parameters
    ----------
    t_s : array_like
        Sample times of the reflected pulse.
    t_fx_s : float
        Start of the weighting (fixture delay plus the edge's delay).
    ui_s : float
        Unit interval.
    n_bx : int
        DFE span N_bx in UI.
    rho_x : float
        Reflection factor rho_x.
    beta_x : float, default 0
        Near-end loss slope beta_x in dB per s.
    include_sample_after_window : bool, default False
        Verification switch (``tdr-erl-window-end``). True closes the window at t_k
        inclusively (a sample exactly on t_k keeps the window formula) and also weights the first sample
        after t_k with the window formula (without the loss gain). Default: the window is open at t_k,
        weight 1 from t_k on (802.3 Eqs. (93A-61), (93A-62)).
    loss_only_with_dfe_span : bool, default False
        Verification switch (``tdr-erl-loss-needs-nbx``). True applies G_loss only when N_bx > 0. Default:
        G_loss of Equation (93A-62) for every N_bx, inside the window from T_fx to T_fx + (N_bx + 1) / f_b.

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> erl_weight([0.0, 1.0, 2.0, 3.0], 1.0, 1.0, 0, 0.5).round(6).tolist()
    [0.0, 0.27591, 1.0, 1.0]
    >>> erl_weight([0.0, 1.0, 2.0, 3.0], 1.0, 1.0, 0, 0.5, include_sample_after_window=True).round(6).tolist()
    [0.0, 0.27591, 0.75, 0.27591]
    """
    t_s = np.asarray(t_s, dtype=float)
    t_k = t_fx_s + (n_bx + 1) * ui_s
    x = (t_s - t_fx_s) / ui_s
    g = (1 + rho_x) * rho_x * np.exp(-((x - n_bx - 1) ** 2) / (1 + n_bx) ** 2)
    if beta_x != 0 and (n_bx > 0 or not loss_only_with_dfe_span):     # G_loss, Eq. (93A-62)
        g = g * 10.0 ** (beta_x * (t_s - t_k) / 20)
    inside = (t_s <= t_k) if include_sample_after_window else (t_s < t_k)
    w = np.where(t_s >= t_fx_s, np.where(inside, g, 1.0), 0.0)
    if include_sample_after_window:
        after = np.flatnonzero(t_s > t_k)
        if after.size and np.any(t_s >= t_fx_s):
            xa = (t_s[after[0]] - t_fx_s) / ui_s
            w[after[0]] = (1 + rho_x) * rho_x * np.exp(-((xa - n_bx - 1) ** 2) / (1 + n_bx) ** 2)
    return w


# ------------------------------------------------------------------ ERL and worst-phase peaks

def peak_at_probability_v(samples_v, n_levels, bin_v, probability, *, drop_small_cursors=False):
    """Peak of the PAM ISI distribution of symbol-spaced samples at a tail probability.

    The PDF is :func:`~linkelf.core.operators.distributions.pdf_peak_distortion`; the result is |x| at its first bin where
    the cumulative probability reaches ``probability`` (NaN if none).

    Parameters
    ----------
    samples_v : array_like
        Symbol-spaced samples (cursors) in V.
    n_levels : int
        PAM levels.
    bin_v : float
        PDF bin width.
    probability : float
        Tail probability.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), passed to
        :func:`~linkelf.core.operators.distributions.pdf_peak_distortion`. True removes cursors of at most one bin instead of
        rounding them to the grid.

    Returns
    -------
    float

    Notes
    -----
    By default every cursor is kept.

    Examples
    --------
    >>> float(peak_at_probability_v([0.1], 2, 0.01, 0.4))
    0.1
    """
    p = _pdf.pdf_peak_distortion(samples_v, int(n_levels), bin_v, drop_small_cursors=drop_small_cursors)
    peak = _pdf.peak_at_probability_v(p.x_v, p.y, probability)
    return float(peak[0]) if peak.size else np.nan


def worst_phase_peak_v(pulse_v, samples_per_ui, n_levels, bin_v, probability, *, drop_small_cursors=False):
    """Largest :func:`peak_at_probability_v` over the sampling phases of a pulse response.

    This is the common-mode noise CMn of a mode-conversion pulse.

    Parameters
    ----------
    pulse_v : array_like
        Pulse response in V.
    samples_per_ui : int
        M.
    n_levels, bin_v, probability
        As :func:`peak_at_probability_v`.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), see :func:`peak_at_probability_v`.

    Returns
    -------
    float

    Examples
    --------
    >>> float(worst_phase_peak_v([0.1, 0.3, 0.0, 0.0], 2, 2, 0.01, 0.4))
    0.3
    """
    pulse_v = np.asarray(pulse_v, dtype=float).ravel()
    m = int(samples_per_ui)
    return max(peak_at_probability_v(pulse_v[k::m], n_levels, bin_v, probability,
                                     drop_small_cursors=drop_small_cursors) for k in range(m))


class Erl(NamedTuple):
    erl_db: float  #: effective return loss
    erl_rms_db: float  #: RMS return loss of the weighted pulse, -20 log10 rms
    phase: int  #: sampling phase used (0-based)
    peak_v: float  #: peak reflection at the target probability


def effective_return_loss(weighted_pulse, samples_per_ui, n_levels, bin_v, probability, phase_rule="norm", *,
                          drop_small_cursors=False):
    """Effective return loss of a weighted reflected pulse (IEEE 802.3 Annex 93A.5).

    Parameters
    ----------
    weighted_pulse : array_like
        Reflected one-UI pulse times :func:`erl_weight`.
    samples_per_ui : int
        M.
    n_levels : int
        PAM levels.
    bin_v : float
        PDF bin width.
    probability : float
        Target detector error ratio.
    phase_rule : {"norm", "peak"}
        Sampling phase: the one with the largest RMS-sum of samples ("norm") or the one with the largest
        peak at the target probability.
    drop_small_cursors : bool, default False
        Verification switch (``noise-small-cursor-drop``), see :func:`peak_at_probability_v`.

    Returns
    -------
    Erl
        ERL = -20 log10(peak).

    Notes
    -----
    By default the PDF keeps every cursor (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`).

    Examples
    --------
    >>> r = effective_return_loss([0.1, 0.0, 0.01, 0.0], 2, 2, 1e-3, 1e-3)
    >>> round(r.erl_db, 3), r.phase
    (19.172, 0)
    """
    pulse = np.asarray(weighted_pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    rms_db = -float(_db(np.linalg.norm(pulse) / np.sqrt(pulse.size)))
    if phase_rule == "norm":
        phase = int(np.argmax([np.linalg.norm(pulse[k::m]) for k in range(m)]))
        peak = peak_at_probability_v(pulse[phase::m], n_levels, bin_v, probability,
                                     drop_small_cursors=drop_small_cursors)
    else:
        peaks = [peak_at_probability_v(pulse[k::m], n_levels, bin_v, probability,
                                       drop_small_cursors=drop_small_cursors) for k in range(m)]
        phase = int(np.nanargmax(peaks))
        peak = peaks[phase]
    return Erl(-float(_db(peak)), rms_db, phase, peak)


# ------------------------------------------------------------------ the ERL of a port from its reflection (93A.5 whole)

class ErlSettings(NamedTuple):
    """What a clause gives an ERL computation: the parameters of IEEE 802.3 Table 93A-4 (as amended by 802.3ck-2022) and the
    reference impedance of the reflection.

    Attributes
    ----------
    baud_hz : float
        f_b.
    samples_per_ui : int
        M.
    t_r_s : float
        T_r of the transition-time filter H_t (Equation (93A-46)) in the filtered return loss (Equation (93A-58)), in s.
    f_r_hz : float
        f_r, the receiver's 3 dB bandwidth: the filter H_r of Equation (93A-20) and where the Tukey window starts, in Hz.
    n_ui : int
        N, the length of the reflection signal in UI.
    n_bx : int
        N_bx, the equalizer length associated with the reflection, in UI.
    rho_x : float
        rho_x, the permitted reflection from a line outside the device under test.
    beta_x_ghz : float, default 0
        beta_x in GHz: the loss slope of Equation (93A-62), in dB per ns of its time in ns.
    t_fx_s : float, default 0
        T_fx, twice the fixture's propagation delay, in s.
    tukey : bool, default False
        The Tukey window flag tw = 1: H_tw of Equation (93A-58a) from f_r to f_b; otherwise H_tw = 1.
    n_levels : int, default 4
        L.
    der0 : float, default 1e-4
        DER_0, the target detector error ratio.
    z_t_ohm : float, default 50
        The single-ended reference impedance the reflection is judged in (50 ohm for a differential 100 ohm, 46.25 ohm for
        the differential 92.5 ohm of P802.3dj D3.3 Clause 178).
    bin_v : float, default 1e-4
        The bin of the reflection's distribution (93A.1.7.1 leaves it open).
    """

    baud_hz: float
    samples_per_ui: int
    t_r_s: float
    f_r_hz: float
    n_ui: int
    n_bx: int
    rho_x: float
    beta_x_ghz: float = 0.0
    t_fx_s: float = 0.0
    tukey: bool = False
    n_levels: int = 4
    der0: float = 1e-4
    z_t_ohm: float = 50.0
    bin_v: float = 1e-4


class ReflectionErl(NamedTuple):
    """The ERL of a port (:func:`reflection_erl`): ``erl_db``, ``erl_rms_db``, ``phase`` and ``peak_v`` as :class:`Erl`; ``t_s``,
    the time of each sample of the window (the edge's 500 ps lead removed, the edge itself centred at 3 T_r); ``ptdr``, the
    reflected one-UI pulse PTDR(t) of Equation (93A-59) on ``t_s``; ``weighted``, R_eff(t) of Equation (93A-60)."""

    erl_db: float
    erl_rms_db: float
    phase: int
    peak_v: float
    t_s: np.ndarray
    ptdr: np.ndarray
    weighted: np.ndarray


#: How the TDR's filtered reflection leaves its grid for the time domain: the tail kept down to 1e-5 of its peak, the rest
#: :class:`~linkelf.core.signal.analog.network.ResponseRules`' defaults (the statistical engine's ERL settings).
ERL_RESPONSE_RULES = ResponseRules(truncation_threshold=1e-5)
#: The lead given the TDR's edge so that the record starts before it; the time axis has it removed.
ERL_EDGE_DELAY_S = 500e-12


def reflection_erl(reflection, f_hz, settings: ErlSettings, *, z_ref_ohm=None, rules=ERL_RESPONSE_RULES) -> ReflectionErl:
    """The effective return loss of a port from its reflection coefficient: IEEE 802.3 Annex 93A.5 as a whole (as amended by
    IEEE Std 802.3ck-2022).

    Each step is the function that holds its equation:

    1. the reflection in the TDR's reference ``settings.z_t_ohm`` (:func:`one_port_renormalized`, from ``z_ref_ohm``);
    2. the filtered return loss H_ii(f) = H_t(f) s_ii(f) H_r(f) H_tw(f) of Equation (93A-58): H_t of Equation (93A-46) with the
       ERL's T_r (:func:`~linkelf.core.signal.analog.filters.gaussian_response`, given a lead of :data:`ERL_EDGE_DELAY_S` and
       3 T_r so that the record holds the whole edge), H_r of Equation (93A-20) at f_r
       (:func:`~linkelf.core.operators.filters.butterworth_zpk`) and, with tw = 1, the Tukey window of Equation (93A-58a) from
       f_r to f_b (:func:`~linkelf.core.operators.filters.tukey_response`);
    3. its impulse response at T_b / M (:func:`~linkelf.core.signal.analog.network.impulse_of_response` under ``rules``), and
       PTDR(t), its response to a one-UI pulse of unit height (Equation (93A-59) with A_t = 1), over N UI after T_fx
       (:func:`tdr_traces`);
    4. R_eff(t) = PTDR(t) G_rr(t) G_loss(t) (Equations (93A-60) to (93A-62); :func:`erl_weight`, from T_fx after the edge's
       centre), and the ERL at DER_0 from the phase of the largest sigma_m (Equations (93A-63), (93A-64), 93A.5.4 and 93A.5.5;
       :func:`effective_return_loss`).

    These are the steps, settings and time axis of the statistical engine's own ERL of a channel's port: on the same reflection
    and numbers the two give the same ERL.

    Parameters
    ----------
    reflection : array_like
        The port's reflection coefficient s_ii(f), complex, on ``f_hz``.
    f_hz : array_like
        Uniform frequencies in Hz, at least three (the third minus the second sets the transform's step).
    settings : ErlSettings
    z_ref_ohm : float, optional
        The single-ended reference impedance of ``reflection``; None: already ``settings.z_t_ohm``.
    rules : ResponseRules, default ERL_RESPONSE_RULES

    Returns
    -------
    ReflectionErl
        ERL is +inf for a port with no reflection (a mean |s_ii| below 1e-6).

    Raises
    ------
    ValueError
        A reflection not on ``f_hz``; fewer than three frequencies; M, N or L below 1, 1 or 2.

    Examples
    --------
    A 60-ohm load seen from 50 ohm reflects 1/11 at every frequency; its ERL is about 20 log10(11), less what the filters take:

    >>> f = np.linspace(0.0, 60e9, 6001)
    >>> s = ErlSettings(53.125e9, 32, 0.01e-9, 0.75 * 53.125e9, 200, 0, 0.618, tukey=True)
    >>> r = reflection_erl(np.full(f.size, 1 / 11 + 0j), f, s)
    >>> bool(20 * np.log10(11) - 1 < r.erl_db < 20 * np.log10(11) + 3)
    True
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    rl = np.asarray(reflection).ravel()
    m, n_ui, n_levels = int(settings.samples_per_ui), int(settings.n_ui), int(settings.n_levels)
    if f.size < 3 or rl.size != f.size:
        raise ValueError(f"a reflection on the frequencies given, at least three: {rl.size} values on {f.size} frequencies")
    if m < 1 or n_ui < 1 or n_levels < 2:
        raise ValueError(f"M and N are at least 1 and L at least 2; not M = {m}, N = {n_ui}, L = {n_levels}")
    if z_ref_ohm is not None and z_ref_ohm != settings.z_t_ohm:
        rl = one_port_renormalized(rl, 2 * z_ref_ohm, 2 * settings.z_t_ohm)
    ui = 1.0 / settings.baud_hz
    dt = ui / m
    tr_ns = settings.t_r_s * 1e9
    if np.mean(np.abs(rl)) < 1e-6:          # no reflection: nothing to weigh
        t = dt * np.arange(n_ui * m)
        return ReflectionErl(np.inf, -300.0, 0, 0.0, t, np.zeros(t.size), np.zeros(t.size))
    h_t = gaussian_response(f / 1e9, tr_ns, passes=2, delays_ns=(ERL_EDGE_DELAY_S * 1e9, 3 * tr_ns))
    h_r = zpk_response(f, butterworth_zpk(settings.f_r_hz, 4))
    if settings.tukey:
        h_r = h_r * tukey_response(f, settings.f_r_hz, settings.baud_hz)
    ir = impulse_of_response(rl * h_t * h_r, f, dt, rules).ir
    tr = tdr_traces(ir, dt, m, settings.z_t_ohm, settings.t_r_s, n_ui * ui + settings.t_fx_s, -ERL_EDGE_DELAY_S)
    w = erl_weight(tr.t_s, settings.t_fx_s + 3 * settings.t_r_s, ui, int(settings.n_bx), settings.rho_x,
                   settings.beta_x_ghz * 1e9)
    weighted = tr.reflected_pulse * w
    erl = effective_return_loss(weighted, m, n_levels, settings.bin_v, settings.der0, "norm")
    return ReflectionErl(erl.erl_db, erl.erl_rms_db, erl.phase, erl.peak_v, tr.t_s, tr.reflected_pulse, weighted)


# ------------------------------------------------------------------ modal return-loss masks

def rlcc_mask_db(f_ghz):
    """Common-mode return-loss limit in dB (the ``Rlcc_179mm`` mask, 802.3 Clause 179): -2 dB to 4 GHz,
    falling to -4 at 44 GHz, back to -2 at 60 GHz, -2 above.

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.

    Returns
    -------
    numpy.ndarray
        Limit in dB; the margin is the limit minus 20 log10 |S|.

    Examples
    --------
    >>> rlcc_mask_db([1.0, 44.0, 70.0]).tolist()
    [-2.0, -4.0, -2.0]
    """
    f = np.asarray(f_ghz, dtype=float)
    return (-2.0 * (f < 4) - (2 + 2 / 40 * (f - 4)) * ((f >= 4) & (f < 44))
            - (4 + 2 / 16 * (44 - f)) * ((f >= 44) & (f < 60)) - 2.0 * (f >= 60))


def rlcc_flat_mask_db(f_ghz):
    """Flat common-mode return-loss limit of -3.25 dB (the ``Rlcc_178mm`` mask).

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.

    Returns
    -------
    numpy.ndarray
        Limit in dB; the margin is the limit minus 20 log10 |S|.

    Examples
    --------
    >>> rlcc_flat_mask_db([1.0]).tolist()
    [-3.25]
    """
    return np.full(np.shape(np.atleast_1d(f_ghz)), -3.25)


def rldc_mask_db(f_ghz):
    """Mode-conversion return-loss limit in dB (the ``Rldc_179mm`` and ``Rlcd_179mm`` masks): -23 + 22 f / 106.25 from
    0.05 GHz to 53.125 GHz, -12 above, 0 below 0.05 GHz.

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.

    Returns
    -------
    numpy.ndarray
        Limit in dB; the margin is the limit minus 20 log10 |S|.

    Examples
    --------
    >>> (rldc_mask_db([0.0, 53.125, 60.0]) + 0.0).tolist()
    [0.0, -12.0, -12.0]
    """
    f = np.asarray(f_ghz, dtype=float)
    return (-23 + 22 * f / 106.25) * ((f >= 0.05) & (f < 53.125)) - 12.0 * (f >= 53.125)


_EPS = float(np.finfo(float).eps)


# ------------------------------------------------------------------ pulse, step, impedance

def tdr_edge_drive(dt_s, edge_time_s, samples_per_ui, amplitude=1.0):
    """TDR drive waveform: a sine-shaped rise, then one UI at full level.

    Parameters
    ----------
    dt_s : float
        Sample interval in s.
    edge_time_s : float
        Edge time in s; the rise is ``amplitude * sin(pi t / (4 edge_time_s))`` up to t = 2 edge_time_s.
    samples_per_ui : int
        Samples of the flat part.
    amplitude : float, default 1
        Rise amplitude.

    Returns
    -------
    numpy.ndarray
        Drive samples.

    Examples
    --------
    >>> tdr_edge_drive(1.0, 1.0, 2).round(12).tolist()
    [0.0, 0.707106781187, 1.0, 1.0, 1.0]
    """
    t_s = dt_s * np.arange(int(np.floor(2 * edge_time_s / dt_s * (1 + 4 * _EPS))) + 1)
    return np.r_[amplitude * np.sin(np.pi * t_s / (4 * edge_time_s)), np.ones(int(samples_per_ui))]


def impedance_from_step(reflected_v, z_port_ohm):
    """Differential impedance seen by a TDR from the reflected voltage (unit incident step).

    Parameters
    ----------
    reflected_v : array_like
        Reflected voltage per unit incident step.
    z_port_ohm : float
        Single-ended port impedance; the differential reference is 2 * ``z_port_ohm``.

    Returns
    -------
    numpy.ndarray
        2 z_port (1 + v) / (1 - v) in ohm.

    Examples
    --------
    >>> impedance_from_step(np.array([0.0, 0.2]), 50.0).round(9).tolist()
    [100.0, 150.0]
    """
    reflected_v = np.asarray(reflected_v)
    return 2 * z_port_ohm * (1 + reflected_v) / (1 - reflected_v)
