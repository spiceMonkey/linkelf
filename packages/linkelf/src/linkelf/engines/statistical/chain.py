"""Reference-receiver filters and frequency-to-time conversion, read from the run's parameters.

The statistical engine applies the reference link's filters (Butterworth and Bessel-Thomson
receiver filters, raised-cosine band limit, CTLE) and converts transfer functions to impulse
responses in many places. These helpers read the settings from :class:`~linkelf.core.parameters.Parameters` and
call :mod:`linkelf.core.operators.filters`, :mod:`linkelf.core.signal.analog.sparams` and :mod:`linkelf.core.operators.transforms`.
Core functions are looked up on their modules at call time.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.operators import filters as F
from linkelf.core.signal.analog import filters as AF
from linkelf.core.operators import transforms as R
from linkelf.core.signal.analog import sparams as S
from linkelf.core.analysis import tdr as T
from linkelf.core.signal.analog.network import MAG_RULES, PHASE_RULES, ResponseRules, response_too_short
from linkelf.engines.statistical._records import quirks, truth, vec

__all__ = ["butterworth", "bessel_thomson", "raised_cosine", "rx_filters", "ctle_response", "ctle_filter",
           "ctle_settings", "interp_response", "impulse_response", "raw_impulse_response", "NO_POLE"]

#: the "no second pole" frequency: infinity (a record may hold it as 1e99 or 1e102 Hz, which reads the same)
NO_POLE = np.inf


def _pole(f_hz):
    return np.inf if f_hz >= 1e90 else f_hz


def butterworth(par, f_hz, use=True):
    """4th-order Butterworth receiver filter at ``fb_BW_cutoff * fb`` (ones when not used), with the
    coefficients of Eq. (93A-20) (:func:`linkelf.core.operators.filters.butterworth_zpk`)."""
    f_hz = np.asarray(f_hz, dtype=float)
    if not truth(use):
        return np.ones(f_hz.size)
    return F.zpk_response(f_hz, F.butterworth_zpk(par.rx.bw_cutoff * par.signal.f_baud_hz, 4))


def bessel_thomson(par, f_hz, use=True):
    """Bessel-Thomson receiver filter of order ``BTorder`` at ``fb_BT_cutoff * fb`` (ones when not used)."""
    f_hz = np.asarray(f_hz, dtype=float)
    if not truth(use):
        return np.ones(f_hz.size)
    return F.zpk_response(f_hz, F.bessel_thomson_zpk(par.rx.bt_cutoff * par.signal.f_baud_hz, int(par.rx.bt_order)))


def raised_cosine(par, f_hz, use=True):
    """Raised-cosine (Tukey) band limit from ``RC_Start`` to ``RC_end`` (ones when not used)."""
    f_hz = np.asarray(f_hz, dtype=float)
    if not truth(use):
        return np.ones(f_hz.size)
    return F.tukey_response(f_hz, par.rx.rc_start_hz, par.rx.rc_end_hz)


def rx_filters(par, f_hz):
    """H_r: the receiver's Butterworth, Bessel-Thomson and raised-cosine filters, as ``par.rx`` selects."""
    return (butterworth(par, f_hz, par.rx.butterworth)
            * bessel_thomson(par, f_hz, par.rx.bessel_thomson)
            * raised_cosine(par, f_hz, par.rx.raised_cosine))


def ctle_response(f_hz, f_z, f_p1, f_p2, g_dc_db):
    """Frequency response of a CTLE stage (one zero, two poles, DC gain in dB)."""
    return F.zpk_response(np.asarray(f_hz, dtype=float), AF.ctle_zpk(f_z, f_p1, _pole(f_p2), g_dc_db))


def ctle_filter(x, f_baud_hz, samples_per_ui, f_z, f_p1, f_p2, g_dc_db):
    """A CTLE stage applied to a sampled response (bilinear transform at the sample rate)."""
    zpk = AF.ctle_zpk(f_z, f_p1, _pole(f_p2), g_dc_db)
    return F.sos_chunk(F.zpk_to_sos(zpk, f_baud_hz * samples_per_ui), np.asarray(x, dtype=float)).y


def ctle_settings(par, ctle_index, lf_index=None):
    """The CTLE's main stage and low-frequency shelf of one setting (1-based indices).

    Returns ``(main, shelf)``: ``main`` is ``(f_z, f_p1, f_p2, g_dc_db)``; ``shelf`` the same for
    the low-frequency stage of CTLE type ``CL120d`` (indexed by ``lf_index``) or ``CL120e``, or
    None for ``CL93``.
    """
    k = int(ctle_index) - 1
    main = (vec(par.ctle.f_z_hz)[k], vec(par.ctle.f_p1_hz)[k], vec(par.ctle.f_p2_hz)[k], vec(par.ctle.g_dc_db)[k])
    kind = par.ctle.kind
    if kind == "CL93":
        return main, None
    if kind == "CL120d":
        f_hp = vec(par.ctle.f_hp_hz)[int(lf_index) - 1]
        return main, (f_hp, f_hp, NO_POLE, vec(par.ctle.g_dc2_db)[int(lf_index) - 1])
    if kind == "CL120e":
        return main, (vec(par.ctle.f_hp_z_hz)[k], vec(par.ctle.f_hp_p_hz)[k], NO_POLE, 0.0)
    raise ValueError(f"unknown CTLE type {kind}")


# ------------------------------------------------------------------ frequency to time



def interp_response(h, f_in_hz, f_out_hz, mag_rule, phase_rule, par):
    """A transfer function moved to another frequency grid with the named extension rules ``mag_rule``,
    ``phase_rule``."""
    h = vec(h)
    fin, fout = vec(f_in_hz).astype(float), vec(f_out_hz).astype(float)
    log_domain, dc_mag, hf_mag = MAG_RULES[mag_rule]
    dc_ph, hf_ph, repair = PHASE_RULES[phase_rule]
    no_dc = fin[0] != 0
    if phase_rule == "extrap_cubic_to_dc_linear_to_inf" and not no_dc:
        hf_ph = "extrapolate"
    out = S.interp_magnitude(fin, np.abs(h), fout, log_domain, dc_mag, hf_mag) * np.exp(
        1j * S.interp_phase(fin, S.unwrapped_phase_rad(h), fout, dc_ph, hf_ph, repair and no_dc))
    if truth(par.response.zero_pad):
        out = S.taper_and_pad(out, fout, fin[-1], par.response.zero_pad_window_fb * par.signal.f_baud_hz)
    return out


def impulse_response(h, f_hz, dt_s, par):
    """Impulse response of a transfer function sampled at ``dt_s``.

    The response is moved to the FFT grid up to 1/(2 dt) with ``par.response.interp_mag`` /
    ``par.response.interp_phase``, transformed, optionally made causal, and truncated.

    Returns
    -------
    ir, t_s, causality_correction_db, truncation_db

    Raises
    ------
    ValueError
        A grid too short for the phase policy (:func:`~linkelf.core.signal.analog.network.response_too_short`): fewer than three points,
        or, under a policy that repairs the low-frequency phase of data with no point at DC, ten or fewer.
    """
    f = vec(f_hz).astype(float)
    short = response_too_short(f, ResponseRules(lf_gd_repair=PHASE_RULES[par.response.interp_phase][2]))
    if short:
        raise ValueError(short)
    f_nyquist = 1 / dt_s / 2
    n = int(np.floor(f_nyquist / (f[2] - f[1]) + 0.5))
    hh = interp_response(h, f, np.linspace(0.0, f_nyquist, n + 1), par.response.interp_mag, par.response.interp_phase,
                         par)
    r = R.impulse_from_response(hh, par.response.truncation_threshold, bool(par.response.enforce_causality),
                                par.response.ec_pulse_tol, par.response.ec_rel_tol, par.response.ec_diff_tol,
                                shifted_gate=quirks(par).causality_gate)
    return r.ir, np.arange(len(r.ir)) * dt_s, r.causality_correction_db, r.truncation_db


def raw_impulse_response(h, f_hz, par):
    """Impulse response through a 4th-order Butterworth filter at 0.75 fb.

    A verification switch (``chan-time-base``): the time axis is
    built from the frequency step (:func:`linkelf.core.analysis.tdr.time_axis`)."""
    q = quirks(par)
    f = vec(f_hz).astype(float)
    hr = F.zpk_response(f, F.butterworth_zpk(0.75 * par.signal.f_baud_hz, 4))
    ir, t, _, _ = impulse_response(vec(h) * hr, f, par.signal.sample_dt_s, par)
    if q.time_base:
        t = T.time_axis(np.size(ir), par.signal.sample_dt_s, f[2] - f[1])
    return ir, t
