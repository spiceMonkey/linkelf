"""After the search: the chosen setting applied, the interference and noise PDF, the slicer margin and the report.

- :func:`apply_setting`: the chosen CTLE, Tx FFE and Rx FFE on every channel;
- :func:`final_noise_spectra`: the MMSE noise spectra through the chosen Rx FFE;
- :func:`margin_figures`: the slicer margin (Annex 93A's figure), VEC, VEO, eye width and the DER at the pass threshold from the final PDF;
- :func:`mlse_gain`: the sequence detector's gain on the margin (802.3 178A, ``par.rx.mlse``);
- :func:`fill_report`: the per-package-case report fields.

Hook functions (leading underscore, documented as hooks) hold one modelling choice each.
"""

from __future__ import annotations

import numpy as np

from linkelf.core.signal.dsp import taps as E
from linkelf.core.analysis import margin as MG
from linkelf.core.analysis import mlse as K
from linkelf.core.operators import transforms as N
from linkelf.core.operators import distributions as P
from linkelf.core.analysis import eye as EYE
from linkelf._reference import ComQuirks
from linkelf.core.signal.sources import symbols as PT
from linkelf.core.analysis import measure as MS
from linkelf.engines.statistical import candidate as CD
from linkelf.engines.statistical import chain
from linkelf.engines.statistical import eye
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical._records import annex178a, empty, fvec, quirks, truth, vec
from linkelf.engines.statistical.records import Rec

__all__ = ["apply_setting", "solved_dfe_taps", "final_noise_spectra", "final_figures", "margin_figures", "mlse_gain", "added_gaussian_noise",
           "linear_ffe", "reference_samples", "fill_report"]

EPS = float(np.finfo(float).eps)


# ------------------------------------------------------------------ the chosen setting

def apply_setting(chans, fom, par):
    """Apply the chosen CTLE, Tx FFE and Rx FFE to the first ``number_of_s4p_files`` channels (in place).

    Sets ``eq_imp_response``, ``pulse_response_w_CFT_TXFFE_noRxFFE`` / ``ctle_pulse`` (CTLE and Tx
    FFE), the samples at the cursor phase and ``eq_pulse_response`` (with the Rx FFE). The THRU's
    unequalized responses are padded to the length of the search's pulse. A candidate whose instant lies between grid samples
    (``fom.ts_fraction``, :func:`~linkelf.engines.statistical.candidate.instant_fraction`) has the THRU's equalized responses
    read that much later, so that the instant is on the grid at ``fom.t_s``: its pulse after the Tx FFE, where the
    search reads it (the pulse the Rx FFE is solved on), and its impulse response after the CTLE.
    """
    M, fb = int(par.signal.samples_per_ui), par.signal.f_baud_hz
    main, shelf = chain.ctle_settings(par, fom.ctle, fom.get("best_G_high_pass", 1))
    n_sbr = np.size(fom.sbr)
    ch = chans[0]
    short = n_sbr - np.size(ch.uneq_imp_response)
    if short > 0:
        ch.uneq_imp_response = np.r_[vec(ch.uneq_imp_response), np.zeros(short)]
        ch.uneq_pulse_response = np.r_[vec(ch.uneq_pulse_response),
                                       np.zeros(n_sbr - np.size(ch.uneq_pulse_response))]
        t = vec(ch.t)
        ch.t = np.r_[t, t[-1] + np.arange(1, short + 1) / fb / M]
    phase = (int(fom.t_s) - 1) % M
    circ = quirks(par).circular_ffe
    fraction = float(fom.get("ts_fraction", 0.0))
    for i in range(int(par.run.n_files)):
        ch = chans[i]
        ir = fvec(ch.uneq_imp_response)
        eq_ir = CD.ctle_on_response(ir, par, main, shelf) if par.ctle.include == 1 else ir
        pulse = N.boxcar_pulse(eq_ir, M)
        if ch.type in ("FEXT", "THRU"):
            pulse = CD.ffe_on_pulse(fom.txffe, fom.cur - 1, M, pulse, circular=circ)
        if i == 0 and fraction != 0:                    # the search's instant: its pulse read that much later
            eq_ir = CD.fractional_advance(eq_ir, fraction)
            pulse = CD.fractional_advance(pulse, fraction)
        ch.eq_imp_response = eq_ir
        ch.pulse_response_w_CFT_TXFFE_noRxFFE = pulse
        ch.ctle_pulse = pulse
        ch.pulse_sampled_w_tx_ffe_ctle = vec(pulse)[phase::M]
        ch.t_sampled_w_tx_ffe_ctle = vec(ch.t)[phase::M]
        if truth(par.ffe.use):
            if str(par.ffe.opt_method).upper() == "MMSE":
                ch.ctle_imp_response = CD.ffe_on_pulse(fom.RxFFE, fom.cur - 1, M, eq_ir, circular=circ)
            pulse = CD.ffe_on_pulse(fom.RxFFE, par.ffe.cmx, M, pulse, circular=circ)
        ch.eq_pulse_response = pulse
    for c in chans:
        for k in ("eq_imp_response", "pulse_response_w_CFT_TXFFE_noRxFFE", "ctle_pulse", "pulse_sampled_w_tx_ffe_ctle",
                  "t_sampled_w_tx_ffe_ctle", "eq_pulse_response"):
            c.setdefault(k, empty())


def solved_dfe_taps(fom, par):
    """The feedback coefficients of the chosen candidate's minimum-MSE solve (``b_lim`` of IEEE P802.3dj D3.3 178A.1.8.1, a draft)
    when the run's switch ``isi_with_solved_dfe`` (:class:`~linkelf.core.methods.TextSwitches`; on by default in a run whose annex is
    178A) is on and the Rx FFE is solved by MMSE; None otherwise, for the residual ISI of each post-cursor clipped to
    its limit."""
    mmse = str(par.ffe.opt_method).upper() == "MMSE" and truth(par.ffe.use)
    if not (mmse and annex178a(par).isi_with_solved_dfe):
        return None
    return fvec(fom.MMSE_results.blim)


def final_noise_spectra(fom, chans, par):
    """The best candidate's noise spectra through its Rx FFE, with the residual ISI (MMSE Rx FFE)."""
    ps = fom.PSD_results
    r = SN.psd_through_rxffe(Rec(w=fom.RxFFE, S_rn=ps.S_rn, S_in=ps.S_in), None, None, fom.RxFFE, par, chans,
                             receiver_only=True)
    r.update(S_xn=ps.S_xn, S_tn=ps.S_tn, S_jn=ps.S_jn, S_rj_jn=ps.S_rj_jn)
    return SN.psd_through_rxffe(r, chans[0].eq_pulse_response, fom.t_s, fom.RxFFE, par, chans, dfe_taps=solved_dfe_taps(fom, par))


def final_figures(chans, fom, par, sigma_bn) -> Rec:
    """A chosen candidate through the final interference-and-noise PDF to COM (93A.1.7): the setting applied to every channel, the
    noise spectra through the Rx FFE, each channel's PDF, the combined PDF and the figures.

    Parameters
    ----------
    chans : list of Rec
        Written in place: the setting's responses and each channel's PDF.
    fom : Rec
        The search's record of the candidate.
    par : Parameters
        The run's records, written in place: the candidate's DFE limits, Rx FFE gain and PDF bin
        (:func:`~linkelf.engines.statistical.candidate.pdf_bin`, from A_s and the peak of the candidate's pulse).
    sigma_bn : float
        Calibration noise (Rx calibration).

    Returns
    -------
    Rec
        ``A_s``, ``psd`` (empty without an MMSE Rx FFE), ``noise_rms`` (the spectra's RMS values in mV, or None), ``phases`` (each
        crosstalk path's), ``pdf``, ``cdf``, ``ns`` (the noise terms) and ``figs`` (COM and the figures beside it; when the PDFs'
        bin took its floor, ``figs.pdf_bin_floor``: the bin, A_s and the peak, which the report keeps and the run warns of once).
    """
    par.run.compute_margin = True
    A_s = abs(fom.A_s)
    par.run.bmax = np.atleast_1d(np.asarray(fom.best_bmax))
    par.run.bmin = np.atleast_1d(np.asarray(fom.best_bmin))
    par.run.ffe_gain = fom.best_current_ffegain
    peak = float(np.max(np.abs(fvec(fom.sbr))))
    guard = CD.pdf_bin(A_s, peak, par.noise.bin_v, forced=truth(par.noise.force_bin))     # with its floor
    par.run.delta_y_v = guard.bin_v
    if truth(par.calibration.rx):
        par.run.n_files = 1
    if truth(par.calibration.psd):
        par.run.n_files = par.run.n_files - 1
    apply_setting(chans, fom, par)
    psd = empty()
    noise_rms = None
    mmse = par.ffe.opt_method == "MMSE" and truth(par.ffe.use)
    if mmse:
        psd = final_noise_spectra(fom, chans, par)
        noise_rms = Rec(rn=psd.S_rn_rms * 1000, tn=psd.S_tn_rms * 1000, xn=psd.S_xn_rms * 1000, jn=psd.S_jn_rms * 1000)
        noise_rms["in"] = psd.S_in_rms * 1000
    phases = []
    solved = solved_dfe_taps(fom, par)
    for i in range(int(par.run.n_files)):
        iph = vec(fom.PSD_results.iphase)[i] if mmse else None
        cancelled = None
        if i == 0 and solved is not None:
            cancelled = SN.solved_dfe_cancelled(chans[0].eq_pulse_response, int(fom.t_s) - 1, par.signal.samples_per_ui, solved)
        chans[i].pdfr, phase = SN.interference_pdf(chans[i], par.run.delta_y_v, fom.t_s, par, iph,
                                                   with_phase=True, cancelled=cancelled)
        if i > 0:
            phases.append(phase)
    pdf, cdf, ns = SN.noise_and_interference(A_s, par, fom, chans, sigma_bn, psd)
    ns.psd = psd
    figs = margin_figures(A_s, pdf, cdf, ns, chans, fom, par)
    if guard.floored:                               # the report says so (fill_report), and the run warns once
        figs.pdf_bin_floor = Rec(bin_v=guard.bin_v, A_s_v=float(A_s), peak_v=peak)
    return Rec(A_s=A_s, psd=psd, noise_rms=noise_rms, phases=phases, pdf=pdf, cdf=cdf, ns=ns, figs=figs)


# ------------------------------------------------------------------ COM

def _first_above(a, level):
    i = np.flatnonzero(np.asarray(a) > level)
    return int(i[0]) if i.size else None


def margin_figures(A_s, pdf, cdf, ns, chans, fom, par):
    """The slicer margin and its companion figures from the final PDF (802.3 93A-1, 93A.1.7, 124E-4 for C2M).

    Returns a record with ``A_ni``, ``COM`` (the margin, dB, Equation (93A-1)'s figure), ``VEC_dB``, ``VEO_mV``, ``threshold_DER`` (the
    error probability at the pass threshold), ``EW_UI`` and ``eye_contour``; with ``par.rx.mlse`` also
    ``COM_orig``, ``delta_COM``, ``DER_DFE``, ``DER_MLSE`` and the record ``mlse``.
    """
    y0 = EYE.amplitude_at_probability_v(pdf.x_v, cdf, par.signal.der_target, bin_centre=quirks(par).ani_bin_centre)
    A_ni = abs(y0) if np.isfinite(y0) else empty()                   # 93A.1.7, 178A.1.9.2: P(-A_ni) = DER_0
    x = pdf.x_v
    j = _first_above(x, -A_s / (10 ** (par.report.pass_threshold_db / 20)))
    threshold_der = cdf[j] if j is not None else empty()
    vt = vb = None
    out = Rec()
    if par.calibration.rx == 0 and par.report.ew == 1 and par.rx.mlse == 0:
        e = eye.eye_width(chans[0], par.run.delta_y_v, fom.t_s, par, ns)
        out.EW_UI = np.floor(e.left + e.right) / par.report.samples_for_c2m
        out.eye_contour = e.contour
        vt, vb = e.top_v, e.bottom_v
    else:
        out.EW_UI, out.eye_contour = 0, empty()

    def need_eye():
        if vt is None:
            raise RuntimeError("the timing window T_O needs the eye scan (OP.EW = 1)")

    with np.errstate(all="ignore"):
        if par.rx.mlse == 0:
            if par.report.t_o_mui != 0:
                need_eye()
                opening = vt - vb
                A_ni = 2 * A_s - opening
                out.VEC_dB = 20 * np.log10(max(np.float64(2 * A_s) / opening, EPS))
                out.COM = 20 * np.log10(np.float64(2 * A_s) / A_ni)
                out.VEO_mV = opening * 1000
            else:
                out.VEO_mV = 1000 * (A_s - A_ni) * 2
                out.VEC_dB = -20 * np.log10(max(np.float64(A_s - A_ni) / np.float64(A_s), EPS))
                out.COM = 20 * np.log10(np.float64(A_s) / A_ni)
            out.COM_orig = out.VEC_dB_orig = empty()
        else:
            m = mlse_gain(par, fom.MMSE_results.blim, A_s, A_ni, pdf, cdf, ns.psd, quirks=quirks(par), ns=ns)
            out.mlse = m
            dcom = m.delta_com
            if par.report.t_o_mui != 0:
                need_eye()
                opening = vt - vb
                A_ni = 2 * A_s - opening
                vec_orig = 20 * np.log10(max(np.float64(2 * A_s) / opening, EPS))
                out.COM_orig = 20 * np.log10(np.float64(2 * A_s) / A_ni)
                out.VEO_mV = opening * 1000
            else:
                out.VEO_mV = 1000 * (A_s - A_ni) * 2
                vec_orig = -20 * np.log10(max(np.float64(A_s - A_ni) / np.float64(A_s), EPS))
                out.COM_orig = 20 * np.log10(np.float64(A_s) / A_ni)
            delta_vec = dcom - 20 * np.log10((10 ** (dcom / 20) - 1) * 10 ** (vec_orig / 20) + 1)
            out.VEC_dB = delta_vec + vec_orig
            out.VEC_dB_orig = vec_orig
            out.delta_VEC = delta_vec
            out.COM = m.COM
            out.delta_COM, out.DER_DFE, out.DER_MLSE = dcom, m.DER_DFE, m.DER_MLSE
    out.A_s, out.A_ni, out.threshold_DER = A_s, A_ni, threshold_der
    out.combined_interference_and_noise_pdf, out.combined_interference_and_noise_cdf = pdf, cdf
    return out


# ------------------------------------------------------------------ MLSE

def _scaled(pdf, delta_db, q):
    """The PDF with its voltage axis scaled by a gain of ``-delta_db`` dB, and its CDF."""
    out = P.pdf_stretch(pdf, 1 / 10 ** (-delta_db / 20), overwrite_end_bins=q.stretch_overwrite_ends)
    return out, np.cumsum(out.y)


def _cdf_at(value_v, pdf, cdf, q):
    v = EYE.cdf_at_margin(pdf.x_v, cdf, np.real(value_v), next_bin=q.cdf_next_bin)
    return v


def _power(pdf):
    return float(np.sum(pdf.y * pdf.x_v ** 2))


def _ani(pdf, der, bin_centre=False):
    """The noise and interference amplitude of a PDF at the error ratio ``der``, read as :func:`margin_figures` reads A_ni
    (:func:`linkelf.core.analysis.eye.amplitude_at_probability_v`; ``bin_centre``: its switch)."""
    return abs(EYE.amplitude_at_probability_v(pdf.x_v, np.cumsum(pdf.y), der, bin_centre=bin_centre))


def added_gaussian_noise(ns, par, A_ni, sigma_rn, *, rel_tol=1e-9, max_steps=200) -> Rec:
    """The added receiver noise of IEEE P802.3dj D3.3 178A.1.10.1 (a draft): the scale g_an of S_an = g_an S_rn |H_rxffe|^2,
    Equation (178A-52), that raises the noise and interference amplitude at DER_0 by Delta COM_an (``par.noise.add_rx_noise``),
    with sigma_an of Equation (178A-53) in place of sigma_G (:func:`~linkelf.engines.statistical.noise.pdf_with_gaussian`).

    The amplitude is read between the PDF's bins (:func:`linkelf.core.analysis.eye.amplitude_at_probability_v`), so it rises
    with g_an without steps, and g_an is where the ratio reaches Delta COM_an, found by doubling and then bisection to ``rel_tol``.
    With the run's verification switch ``ani_bin_centre`` it is read on the bins and rises in steps: the value is then the
    smallest at which the ratio reaches Delta COM_an.

    Parameters
    ----------
    ns : Rec
        The budget of COM_DFE (:func:`~linkelf.engines.statistical.noise.pdf_of_budget`).
    par : Parameters
    A_ni : float
        COM_DFE's noise and interference amplitude at DER_0, in V.
    sigma_rn : float
        RMS of the receiver noise through the Rx FFE, the square root of the integral of S_rn |H_rxffe|^2, in V.

    Returns
    -------
    Rec
        ``g_an``, ``sigma_an``, ``pdf`` (p_an) and ``A_ni`` (its amplitude at DER_0).

    Raises
    ------
    ValueError
        A Delta COM_an above 0 and no receiver noise to scale, or no g_an that reaches Delta COM_an within ``max_steps`` doublings.
        With no penalty (``par.noise.add_rx_noise`` at most 0) g_an is 0, whatever the receiver noise.
    """
    from linkelf.engines.statistical import noise as SN

    der = par.signal.der_target
    target = A_ni * 10 ** (par.noise.add_rx_noise / 20)

    def at(g):
        sigma = float(np.sqrt(ns.sigma_G ** 2 + g * sigma_rn ** 2))
        p = SN.pdf_with_gaussian(ns, par, sigma)
        return Rec(g_an=g, sigma_an=sigma, pdf=p, A_ni=_ani(p, der, quirks(par).ani_bin_centre))

    if not target > A_ni:                                       # no penalty: no added noise, whatever the receiver's
        return at(0.0)
    if not sigma_rn > 0:
        raise ValueError("the added noise of 178A.1.10.1 scales the receiver noise, and there is none")
    lo, hi = 0.0, max(float((10 ** (par.noise.add_rx_noise / 10) - 1) * (ns.sigma_G ** 2 + 1e-30) / sigma_rn ** 2), 1e-12)
    top = at(hi)
    steps = 0
    while not top.A_ni >= target:
        lo, hi = hi, 2 * hi
        top = at(hi)
        steps += 1
        if steps > max_steps:
            raise ValueError("no added noise reaches Delta COM_an")
    while hi - lo > rel_tol * hi:
        mid = 0.5 * (lo + hi)
        r = at(mid)
        if r.A_ni >= target:
            hi, top = mid, r
        else:
            lo = mid
    return top


def mlse_gain(par, b, A_s, A_ni, pdf, cdf, psd, *, quirks=None, ns=None, switches=None) -> Rec:
    """COM gain of a one-tap MLSE over the DFE (IEEE P802.3dj D3.3 178A.1.10, a draft): error events up to half the noise
    window, their noise-whitened distances and the detector error ratio of the sequence.

    COM is Equation (178A-49) with DER_MLSD the sum of Equation (178A-50) over the error events, summed until an event adds less
    than 1e-4 of the sum or reaches half the noise window (``par.ffe.noise_ui``), and ``DER_MLSE`` reports that sum.
    -P_an^-1(DER_MLSD) is read between the bins as A_ni is
    (:func:`linkelf.core.analysis.eye.amplitude_at_probability_v`).

    ``quirks`` (default all off): verification switches (``noise-pdf-stretch-ends``,
    ``noise-der-dfe-bin-edge``, ``noise-conv-grid-snap``, ``noise-ani-bin-centre``, ``a178-mlse-truncated-der``) for the PDF
    stretch, the CDF lookup, the convolution grid snap, the inverse CDF on the bins, and COM from the detector error ratio
    truncated at the sheet's N_tc (``par.report.trunc``: the events from N_tc on taken as L times the one of length N_tc), with
    ``DER_MLSE`` the DFE's cumulative distribution at the amplitude that gives the untruncated sum's COM.

    ``switches`` (:class:`~linkelf.core.methods.TextSwitches`; None takes the run's, ``par.run.text_switches``, where a run whose annex is
    178A has both switches below on by default, and an unset field has every switch off): with
    ``mlse_added_gaussian_noise`` the noise with the added receiver noise is that of 178A.1.10.1, a Gaussian added to sigma_G
    (:func:`added_gaussian_noise`, which needs ``ns``, the budget of COM_DFE), not the PDF scaled by Delta COM_an; with
    ``mlse_whatever_der`` the gain is computed whatever the DFE's detector error ratio at A_s, not only where it is at most
    DER_CDR (``par.signal.der_cdr``).

    The modification of Equation (178A-49) is floored at 0: COM is never below COM_DFE. Where the detector error ratio of the
    sequence is so large that -P_an^-1(DER_MLSD) is not positive (a noise far above A_s, as a receiver calibration's passes meet
    with ``mlse_whatever_der``), the logarithm has no value and COM is COM_DFE (``delta_com`` 0; ``delta_com_calc`` keeps the NaN).

    With no tap in ``b`` (a DFE as built, before a search sets it) there is nothing for the sequence to undo and it decides as the slicer
    does: COM is COM_DFE.

    Returns a record with ``COM`` (with the gain), ``COM_DFE`` (without it: COM_DFE of (178A-49)), ``delta_com``,
    ``DER_DFE``, ``DER_MLSE``, ``DER_MLSE_trunc``, ``g_an`` and the scaled ``PDF`` / ``CDF``.
    """
    q = ComQuirks() if quirks is None else quirks
    a178 = annex178a(par) if switches is None else switches
    snap, ends = q.conv_grid_snap, q.stretch_overwrite_ends
    L = par.signal.n_levels
    taps = np.atleast_1d(b)
    if not taps.size:
        com = 20 * np.log10(A_s / A_ni)
        der_dfe = _cdf_at(A_s, pdf, cdf, q)
        return Rec(CDF=cdf, PDF=pdf, DER_MLSE_trunc=der_dfe, Q_budget_adj=0, COM_DFE=com, DER_MLSE=np.nan, DER_DFE=der_dfe, COM=com, delta_com=0,
                   delta_com_calc=0, g_an=0.0)
    b1 = float(taps[0])
    if a178.mlse_added_gaussian_noise:
        if ns is None:
            raise ValueError("mlse_added_gaussian_noise needs the budget of COM_DFE (ns)")
        added = added_gaussian_noise(ns, par, A_ni, float(psd.S_rn_rms))
        p_an, P_an, g_an = added.pdf, np.cumsum(added.pdf.y), added.g_an
    else:
        p_an, P_an = _scaled(pdf, par.noise.add_rx_noise, q)
        g_an = (_power(p_an) - _power(pdf)) / psd.S_rn_rms ** 2
    com = 20 * np.log10(A_s / A_ni)
    der_dfe = _cdf_at(A_s, pdf, cdf, q)
    S_ni = np.asarray(psd.S_isi) + np.asarray(psd.S_n) + g_an * np.asarray(psd.S_rn)
    R_ni = np.atleast_1d(E.psd_to_autocorr(S_ni, par.signal.f_baud_hz))
    rho = R_ni / R_ni[0]
    trunc = int(par.report.trunc)
    if trunc < 2:
        raise ValueError("the truncated DER is undefined for trunc < 2")

    def to_delta(der, adj):
        y = (P.cdf_inverse_v(p_an.x_v, P_an, der) if q.ani_bin_centre
             else EYE.amplitude_at_probability_v(p_an.x_v, P_an, der))
        with np.errstate(invalid="ignore", divide="ignore"):         # no value where -P_an^-1(der) is not positive: see the notes
            return 20 * np.log10(1 / A_s * -y) - adj

    if not (der_dfe <= par.signal.der_cdr or a178.mlse_whatever_der):
        der_mlse, der_trunc, new_com, delta, delta_calc, adj = np.nan, np.nan, com, 0, 0, 0
    else:
        p_j = SN.convolve(p_an, P.pdf_stretch(p_an, b1, overwrite_end_bins=ends), snap_to_grid=snap)
        step = P.pdf_stretch(p_an, 1 - b1, overwrite_end_bins=ends)
        p_trunc = p_an
        der_mlse, der_j, der_trunc = 0.0, np.inf, 0.0
        j = 1
        while j <= np.floor(par.ffe.noise_ui / 2) and der_j > der_mlse * 1e-4:
            u = K.mlse_error_event(j, b1)
            weight = K.mlse_event_weight(j, L)
            der_j = weight * _cdf_at(A_s * K.mlse_event_gain(u, rho), p_j, np.cumsum(p_j.y), q)
            der_mlse += der_j
            p_j = SN.convolve(p_j, step, snap_to_grid=snap)
            if j == trunc:
                der_trunc += L * weight * _cdf_at(A_s * K.mlse_event_gain(u[:j], rho), p_trunc, np.cumsum(p_trunc.y), q)
            elif j < trunc:
                der_trunc = der_mlse
                p_trunc = SN.convolve(p_trunc, step, snap_to_grid=snap)
            j += 1
        qba = np.atleast_1d(par.noise.q_budget_adj)
        adj = 0 if np.all(qba == 0) else qba[0] - qba[1] * com
        delta_trunc, delta_sum = to_delta(der_trunc, adj), to_delta(der_mlse, adj)
        if q.mlse_truncated_der:                                    # the reference form: COM from the truncated ratio
            delta_notrunc = 0 if np.isnan(delta_sum) else max(delta_sum, 0)    # (178A-49): COM_DFE where it has no value
            der_mlse = _cdf_at(A_s * 10 ** (delta_notrunc / 20), pdf, cdf, q)
            delta = delta_trunc
        else:                                                       # (178A-49) with the sum of (178A-50); DER_MLSE that sum
            delta = delta_sum
        delta_calc = delta
        delta = 0 if np.isnan(delta) else max(delta, 0)
        trunc_shown = delta if q.mlse_truncated_der else (0 if np.isnan(delta_trunc) else max(delta_trunc, 0))
        der_trunc = _cdf_at(A_s * 10 ** (trunc_shown / 20), pdf, cdf, q)
        new_com = com + delta
    pdf1, cdf1 = _scaled(pdf, -delta, q)
    return Rec(CDF=cdf1, PDF=pdf1, DER_MLSE_trunc=der_trunc, Q_budget_adj=adj, COM_DFE=com, DER_MLSE=der_mlse,
               DER_DFE=der_dfe, COM=new_com, delta_com=delta, delta_com_calc=delta_calc, g_an=g_an)


# ------------------------------------------------------------------ other reported figures

def _burst_probabilities(figs, dfe_taps, par):
    """DFE error-burst and error-propagation probabilities at the pass threshold less the EP margin."""
    a_s = figs.A_s
    threshold = a_s / 10 ** ((par.report.pass_threshold_db - par.report.error_propagation_margin) / 20)
    q = quirks(par)
    r = MG.burst_probability(figs.combined_interference_and_noise_pdf, threshold, a_s, dfe_taps, int(par.signal.n_levels),
                             max(1, min(int(par.dfe.n_taps), int(par.report.nburst))), simple_model=truth(par.report.simple_ep_model),
                             snap_to_grid=q.conv_grid_snap, drop_small_cursors=q.drop_small_cursors)
    return r.burst, r.propagation


DEFAULT_PRESETS = ([0, 0, 0, 1, 0], [0, 0, 0, 0.5, 0], [0, 0, -0.075, 0.75, 0], [0, 0.05, -0.20, 0.75, 0],
                   [-0.025, 0.075, -0.25, 0.65, 0], [0, 0, 0, 0.75, 0])
PRESET_PRECURSORS = 3


def linear_ffe(taps, n_precursors, M, pulse, *, circular=False):
    """Symbol-spaced FFE on a pulse, tail kept.

    ``circular``: verification switch (``eq-circular-ffe``). True sums rolled copies, so the tail
    wraps."""
    if circular:
        y = 0.0
        for i, c in enumerate(taps):
            if c != 0:
                y = np.roll(pulse, (i - n_precursors) * M) * c + y
        return y
    up = np.zeros((len(taps) - 1) * M + 1)
    up[::M] = taps
    return np.convolve(up, pulse)


def reference_samples(pr, phase, M, *, whole_ui_only=False, skip_edge_uis=False):
    """The unequalized symbol-spaced pulse, every UI (:func:`linkelf.core.operators.transforms.phase_samples`).

    ``skip_edge_uis``: verification switch (``noise-phase-window``), passed to
    :func:`linkelf.core.operators.transforms.phase_samples`. True skips the first and the last UI.

    ``whole_ui_only``: verification switch (``noise-sndr-ref-whole-ui``). True stops at the last
    whole UI."""
    if whole_ui_only:
        return pr[phase: (pr.size // M) * M: M]
    return N.phase_samples(pr, phase, M, skip_edge_uis=skip_edge_uis)


def _sndr_ref(pulse, par, *, quirks=None):
    """Tx SNDR at the reference receiver for each Tx preset (``par.report.sndr_ref``).

    ``quirks`` (default all off): verification switches (``eq-circular-ffe``,
    ``noise-sndr-ref-whole-ui``, ``noise-phase-window``) for the circular FFE, the whole-UI reference and the
    phase window."""
    q = ComQuirks() if quirks is None else quirks
    presets = par.tx.presets
    taps = ([vec(p["txffe"]) for p in (presets if isinstance(presets, list) else [presets])] if presets is not None
            else [np.array(t, dtype=float) for t in DEFAULT_PRESETS])
    M = int(par.signal.samples_per_ui)
    pr = fvec(pulse)
    h_ref = reference_samples(pr, int(np.argmax(pr)) % M, M, whole_ui_only=q.sndr_ref_whole_ui,
                              skip_edge_uis=q.phase_skip_edge_uis)
    sndr, sigma_il = [], None
    for t in taps:
        y = linear_ffe(t, PRESET_PRECURSORS, M, pr, circular=q.circular_ffe)
        peak = int(np.argmax(y))
        h = y[max(peak - int(par.report.d_p) * M, 0): peak + int(par.report.n_p) * M + 1: M]
        sndr.append(MG.reference_sndr_db(h, h_ref, vec(par.tx.snr_tx_db)[0]))
        sigma_il = np.linalg.norm(h) if sigma_il is None else sigma_il
    out = Rec(SNDR_ref=np.array(sndr))
    for i, v in enumerate(sndr, 1):
        out[f"SNDR_ref_p{i}"] = v
    out.sigma_iL = sigma_il
    return out


_PRBS13Q_SEED = np.array([0, 0, 0, 0, 0, 1, 0, 1, 0, 1, 0, 1, 1])
_PRBS13Q_SYMBOLS = 4095


def _vma(pulse, samples_per_ui, *, offset_bottom_window=False):
    """Vertical modulation amplitude of a pulse driven by PRBS13Q (top minus bottom settled level).

    ``offset_bottom_window``: verification switch (``chan-vma-offset``), passed to
    :func:`linkelf.core.analysis.measure.pam4_eye_levels`. True centres the bottom window on the fourth 0's peak minus one
    sample, not on the middle of the run."""
    block = PT.prbs_stream_chunk(PT.prbs_stream_init(_PRBS13Q_SEED), PT.PRBS13_TAPS, _PRBS13Q_SYMBOLS)
    r = MS.pam4_eye_levels(fvec(pulse), PT.PAM4_LEVELS[block.symbols], block.symbols, samples_per_ui,
                           offset_bottom_window=offset_bottom_window)
    return r.top - r.bottom


def _std(pdf):
    return P.pdf_std_v(pdf.x_v, pdf.y)


def _hcat(*xs):
    return np.concatenate([np.atleast_1d(np.asarray(x, dtype=float)).ravel() for x in xs])


def fill_report(out, sigma_bn, ns, figs, par, chans, fom):
    """The package case's report fields, written into ``out``."""
    from scipy.special import erfcinv

    tdecq = par.report.tdecq.lower() if isinstance(par.report.tdecq, str) else par.report.tdecq
    if isinstance(tdecq, str) and tdecq == "vma":
        out.VMA = _vma(fom.sbr, par.signal.samples_per_ui, offset_bottom_window=quirks(par).vma_offset)
    elif tdecq is None or (not isinstance(tdecq, str) and not truth(tdecq)) or (isinstance(tdecq, str) and tdecq in ("", "none")):
        out.VMA = empty()
    else:
        raise ValueError(f"OP.TDECQ {par.report.tdecq!r} is not supported")
    out.file_names = '"%s"' % ",".join(str(c.base).rstrip(" \t\n\v\f\r") for c in chans)
    pkg, run = par.package, par.run
    for name, value in (("R_diepad", pkg.r_die_ohm), ("C_diepad", pkg.c_die_f), ("L_comp", pkg.l_comp_h), ("C_bump", pkg.c_bump_f),
                        ("levels", par.signal.n_levels), ("Pkg_len_TX", run.lengths_tx_mm), ("Pkg_len_NEXT", run.lengths_next_mm),
                        ("Pkg_len_FEXT", run.lengths_fext_mm), ("Pkg_len_RX", run.lengths_rx_mm), ("pkg_Z_c", pkg.z_c_ohm),
                        ("C_v", pkg.c_via_f)):
        out[name] = value
    out.baud_rate_GHz = par.signal.f_baud_hz / 1e9
    out.f_Nyquist_GHz = par.signal.f_baud_hz / 2e9
    out.BER = par.signal.der_target
    out.FOM = fom.FOM
    out.sigma_N = ns.sigma_N
    dfe = vec(fom.DFE_taps)
    out.DFE4_RSS = np.linalg.norm(dfe[3:])
    out.DFE2_RSS = np.linalg.norm(dfe[1:])
    out.tail_RSS = fom.tail_RSS
    out.signal_to_peak_interference_db = figs.COM       # the reference report's channel_operating_margin_dB
    if figs.get("pdf_bin_floor") is not None:           # the final PDFs' bin held at its floor (candidate.pdf_bin)
        out.pdf_bin_floor = figs.pdf_bin_floor
    out.available_signal_after_eq_mV = 1000 * figs.A_s
    out.peak_uneq_pulse_mV = 1000 * float(np.max(np.abs(fvec(chans[0].uneq_pulse_response))))
    t, u = vec(chans[0].t), vec(chans[0].uneq_imp_response)
    sel = t[: u.size][u[: t.size] == np.max(u)] if u.size and t.size else np.zeros(0)
    out.uneq_FIR_peak_time = sel[0] if sel.size == 1 else (sel if sel.size else empty())
    out.steady_state_voltage_mV = 1000 * fom.A_f
    eq = fvec(chans[0].eq_pulse_response)
    its = np.flatnonzero(eq >= np.max(eq)) if eq.size else np.zeros(0, int)
    if its.size == 0:
        s_eq = 0.0
    else:
        end = min(its[0] + 1 + par.dfe.n_v * par.signal.samples_per_ui, eq.size)
        s_eq = np.sum(eq[: int(end)])
    out.steady_state_voltage_weq_mV = 1000 * s_eq / par.signal.samples_per_ui
    out.sigma_bn = sigma_bn if (par.calibration.rx == 1 or par.calibration.psd == 1) else empty()
    out.Peak_ISI_XTK_and_Noise_interference_at_BER_mV = 1000 * figs.A_ni
    out.peak_ISI_XTK_interference_at_BER_mV = 1000 * ns.peak_interference_at_BER
    out.peak_ISI_interference_at_BER_mV = 1000 * ns.thru_peak_interference_at_BER
    out.equivalent_ICI_sigma_assuming_PDF_is_Gaussian_mV = ns.sci_sigma * 1000
    if par.calibration.rx == 0:
        out.peak_MDXTK_interference_at_BER_mV = 1000 * ns.crosstalk_peak_interference_at_BER
        out.peak_MDNEXT_interference_at_BER_mV = 1000 * ns.MDNEXT_peak_interference
        out.peak_MDFEXT_interference_at_BER_mV = 1000 * ns.MDFEXT_peak_interference
    else:
        out.peak_MDXTK_interference_at_BER_mV = empty()
        out.peak_MDNEXT_interference_at_BER_mV = empty()
        out.peak_MDFEXT_interference_at_BER_mV = empty()
    if par.file.n_next + par.file.n_fext > 0 and par.calibration.rx == 0 and par.file.td_input == 0:
        out.equivalent_ICN_assuming_Gaussian_PDF_mV = ns.cci_sigma * 1000
    else:
        out.MDNEXT_ICN_92_46_mV = 0.0
        out.MDFEXT_ICN_92_47_mV = 0.0
        out.equivalent_ICN_assuming_PDF_is_Gaussian_mV = 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.float64(figs.A_s) / (np.float64(np.squeeze(ns.peak_interference_at_BER)) / np.sqrt(2)
                                        / erfcinv(2 * par.signal.der_target))
        out.SNR_ISI_XTK_normalized_1_sigma = 20 * np.emath.log10(ratio)
    out.SNR_ISI_est = fom.SNR_ISI
    out.Pmax_by_Vf_est = fom.Pmax_by_Vf
    out.Tr_measured_from_step_ps = fom.Tr_measured_from_step / 1e-12
    k = int(fom.ctle) - 1
    tab = lambda x: vec(x)[k]  # noqa: E731
    if par.ctle.kind == "CL93":
        out.CTLE_zero_poles = _hcat(tab(par.ctle.f_z_hz), tab(par.ctle.f_p2_hz), tab(par.ctle.f_p1_hz))
        out.CTLE_DC_gain_dB = tab(par.ctle.g_dc_db)
        out.g_DC_HP = out.HP_poles_zero = empty()
    elif par.ctle.kind == "CL120d":
        g = int(fom.best_G_high_pass) - 1
        out.CTLE_zero_poles = _hcat(tab(par.ctle.f_z_hz), tab(par.ctle.f_p2_hz), tab(par.ctle.f_p1_hz))
        out.CTLE_DC_gain_dB = tab(par.ctle.g_dc_db)
        out.g_DC_HP = vec(par.ctle.g_dc2_db)[g]
        out.HP_poles_zero = vec(par.ctle.f_hp_hz)[g]
    elif par.ctle.kind == "CL120e":
        out.CTLE_zero_poles = _hcat(tab(par.ctle.f_z_hz), tab(par.ctle.f_hp_z_hz), tab(par.ctle.f_p2_hz), tab(par.ctle.f_p1_hz), tab(par.ctle.f_hp_p_hz))
        out.CTLE_DC_gain_dB = tab(par.ctle.g_dc_db)
        out.g_DC_HP = out.HP_poles_zero = empty()
    out.TXLE_taps = fom.txffe
    taps = vec(out.TXLE_taps)
    with np.errstate(divide="ignore", invalid="ignore"):
        out.Pre2Pmax = -taps[-3] / taps[-2] if taps.size >= 3 else empty()
    out.DFE_taps = fom.DFE_taps
    out.floating_tap_locations = (fom.floating_tap_locations if truth(par.dfe.floating) or truth(par.ffe.floating)
                                  else empty())
    if truth(par.ffe.use):
        out.RxFFE, out.RxFFEgain = fom.RxFFE, par.run.ffe_gain
    else:
        out.RxFFE = out.RxFFEgain = empty()
    out.itick = fom.itick
    if par.report.nburst > 0:
        burst, propagation = _burst_probabilities(figs, fom.DFE_taps, par)
        out.error_propagation_probability, out.burst_probabilities = propagation, burst
    else:
        out.error_propagation_probability = out.burst_probabilities = empty()
    out.sgm_Ani__isi_xt_noise = _std(figs.combined_interference_and_noise_pdf)
    out.sgm_isi_xt = _std(ns.isi_and_xtalk_pdf)
    out.sgm_noise__gaussian_noise_p_DD = _std(ns.noise_pdf)
    out.sgm_p_DD = _std(ns.p_DD)
    out.sgm_gaussian_noise = _std(ns.gaussian_noise_pdf)
    out.sgm_G = ns.sigma_G
    out.sgm_rjit = ns.sigma_rjit
    out.sgm_N = ns.sigma_N
    out.sgm_TX = ns.sigma_TX
    out.sgm_isi = _std(ns.sci_pdf)
    out.sgm_xt = _std(ns.cci_pdf) if par.calibration.rx == 0 else empty()
    if par.rx.n_qb != 0:
        out.sgm_Q = ns.sigma_Q
        out.sigma_before_clip = ns.sigma_before_clip
        out.peak_clip = ns.peak_clip
        out.P2ptopsigma_clip = ns.p2ptosigma_clip
        if "adc_clip_probability" in ns:  # an ADC chain; without one the report is COM's
            out.adc_clip_probability = ns.adc_clip_probability
            out.adc_range_source = ns.adc_range_source
            out.adc_full_scale_v = ns.adc_full_scale_v if ns.adc_full_scale_v is not None else ns.peak_clip
            out.vga_gain_db = ns.vga_gain_db if ns.vga_gain_db is not None else 0.0
            out.vga_gain_limited = ns.vga_gain_limited
            out.sgm_clip_at_adc = ns.sigma_clip_at_adc
            out.sgm_clip = ns.sigma_clip
    out.VEC_dB = figs.VEC_dB
    out.VEO_mV = figs.VEO_mV
    if par.calibration.rx == 0 and par.report.ew == 1:
        out.EW_UI_est, out.eye_contour, out.VEO_window_mUI = figs.EW_UI, figs.eye_contour, par.report.t_o_mui
    else:
        out.EW_UI_est = out.eye_contour = out.VEO_window_mUI = empty()
    if np.sum(par.noise.ac_cm_rms_v) != 0:
        out.sigma_ACCM_at_tp0_mV = chans[0].sigma_ACCM_at_tp0 * 1000
        out.sigma_AC_CCM_at_rxpkg_output_mV = chans[0].CD_CM_RMS * 1000
    else:
        out.sigma_ACCM_at_tp0_mV = out.sigma_AC_CCM_at_rxpkg_output_mV = empty()
    if truth(par.rx.mlse):
        out.margin_dfe_db, out.delta_margin_db, out.DER_DFE, out.DER_MLSE = figs.COM_orig, figs.delta_COM, figs.DER_DFE, figs.DER_MLSE
        if str(par.report.phy).lower() == "c2m":
            out.VEC_dB_orig, out.delta_VEC = figs.VEC_dB_orig, figs.delta_VEC
            out.VEC_dB = figs.VEC_dB
    out.margin_db = figs.COM
    out.DER_thresh = figs.threshold_DER
    return out

