"""Eye scan across the UI: BER contours, eye width and the vertical eye opening in a timing window.

Used for the reported eye width and, with a nonzero timing window ``T_O`` (C2M), for the vertical eye
opening (VEO) that replaces the noise amplitude; in the C2M search it is also the figure of merit of
a candidate whose Gaussian estimate of the eye is open. Composed from :mod:`linkelf.core.analysis.margin`.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.analysis import margin as MG
from linkelf.core.analysis import eye as EYE
from linkelf.core.operators import distributions as P
from linkelf.engines.statistical import noise as SN
from linkelf.engines.statistical._records import quirks, truth

__all__ = ["EyeResult", "eye_width"]

_GAUSSIAN_NAMES = ("gaussian", "norm", "normal", "guassian")


class EyeResult(NamedTuple):
    """The eyes of the through channel's equalized pulse at the target BER, from :func:`eye_width`.

    Attributes
    ----------
    left : numpy.ndarray
        Per eye (L - 1 of them, bottom first), the samples from the centre to the left edge of its BER contour.
    right : numpy.ndarray
        Per eye, the samples from the centre to the right edge.
    contour : numpy.ndarray
        Shape (samples_for_C2M, 2 (L - 1)): per eye, its bottom and its top BER contour, in V, a column each; zero outside the
        scanned columns of a partial scan.
    top_v, bottom_v : float or numpy.ndarray
        The worst eye's top and bottom over the timing window ``T_O``, in V; empty arrays when the sheet sets no window.
    """

    left: np.ndarray
    right: np.ndarray
    contour: np.ndarray
    top_v: float | np.ndarray
    bottom_v: float | np.ndarray


def eye_width(thru, delta_y, t_s, par, noise, partial=False) -> EyeResult:
    """Eye contours of the THRU's equalized pulse (``thru.eq_pulse_response``) at the target BER.

    Parameters
    ----------
    thru : Rec
        THRU channel with ``eq_pulse_response`` and ``type``.
    delta_y : float
        PDF bin width in V.
    t_s : int
        1-based sampling instant (the DFE's decision point).
    par : Parameters
    noise : Rec
        ``sigma_N``, ``sigma_TX``, ``gaussian_half_span`` (:func:`~linkelf.engines.statistical.noise.gaussian_half_span`),
        ``ne_noise_pdf`` and ``cci_pdf`` (BinnedPdf); in
        receiver calibration with the injected-noise PSD (``par.calibration.psd``) also ``psd`` with
        ``S_in_rms``, the injected noise at the slicer.
    partial : bool
        Scan only the timing window ``T_O`` around the centre (enough for the VEO).

    Notes
    -----
    With ``par.calibration.psd`` the contours include the injected calibration noise (a Gaussian of
    ``psd.S_in_rms``, the term the final PDF's sigma_G carries; 93A.2 Eq. (93A-48) puts the broadband
    noise in the calibrated channel), so the eye agrees with the PDF COM is read from.
    A verification switch (``noise-psdrxcal-eye-no-injected``):
    it leaves that noise out of the eye.
    """
    if thru.type != "THRU":
        raise RuntimeError("the eye scan is defined for the THRU channel only")
    S, L, ber = int(par.report.samples_for_c2m), int(par.signal.n_levels), par.signal.der_target
    center = EYE.eye_center_sample(S)
    t_o = int(np.floor((par.report.t_o_mui / 1000) * S))
    cols = np.arange(center - t_o, center + t_o + 1) if partial else np.arange(S)
    q = quirks(par)
    r = MG.resample_pulse(thru.eq_pulse_response, int(t_s) - 1, int(par.signal.samples_per_ui), S)
    cancelled = SN.cancelled_cursors(r.pulse_v, r.cursor, S, par)[1:]
    scan = MG.eye_scan(r.pulse_v, r.cursor, S, cancelled, np.asarray(cols) - S // 2, L, delta_y,
                       skip_edge_uis=q.phase_skip_edge_uis, jitter_trim_edge_uis=q.jitter_wrap_rows,
                       drop_small_cursors=q.drop_small_cursors)
    power = par.signal.sigma_x ** 2
    extra = noise.ne_noise_pdf
    psd = noise.get("psd") if hasattr(noise, "get") else None
    s_in = float(np.real(psd.get("S_in_rms", 0.0))) if hasattr(psd, "get") else 0.0
    if truth(0 if par.calibration.psd is None else par.calibration.psd) and s_in > 0 and not q.eye_without_cal_noise:
        extra = P.pdf_convolve(extra, SN._gaussian(s_in, noise.gaussian_half_span, delta_y, q.gaussian_eps_floor))
    noise_pdfs = [MG.eye_noise_pdf(h, [noise.sigma_N, noise.sigma_TX], par.noise.sigma_rj_ui, par.noise.a_dd_ui, power,
                                   noise.gaussian_half_span, L, delta_y, extra=[extra], eps_floor=q.gaussian_eps_floor,
                                   snap_to_grid=q.conv_grid_snap, drop_small_cursors=q.drop_small_cursors)
                  for h in scan.h_j_v_per_ui]
    levels = [MG.level_pdfs(scan, par.signal.rlm * a, noise.cci_pdf, noise_pdfs, snap_to_grid=q.conv_grid_snap)
              for a in P.pam_levels(L)]
    bottom, top = np.zeros((L, S)), np.zeros((L, S))
    for n, pdfs in enumerate(levels):
        e = MG.ber_edges(pdfs, ber)
        if np.isnan(e.bottom_v).any():
            raise ValueError("empty BER contour")
        bottom[n, cols], top[n, cols] = e.bottom_v, e.top_v
    left, right, contour = np.zeros(L - 1), np.zeros(L - 1), np.zeros((S, 2 * (L - 1)))
    for n in range(L - 1):
        o = MG.eye_opening(bottom[n + 1], top[n], center, S)
        left[n], right[n] = o.left_samples, o.right_samples
        contour[:, 2 * n], contour[:, 2 * n + 1] = bottom[n + 1], top[n]
    out_vt = out_vb = np.zeros(0)
    if par.report.t_o_mui != 0:
        kind = str(par.report.histogram_window).lower()
        weights = MG.timing_window_weights("gaussian" if kind in _GAUSSIAN_NAMES else kind, t_o, par.report.ql)
        window = np.searchsorted(cols, np.arange(center - t_o, center + t_o + 1))
        mixed = [MG.pdf_mix([pdfs[i] for i in window], weights) for pdfs in levels]
        e = MG.ber_edges(mixed, ber)
        w = MG.worst_eye(e.bottom_v, e.top_v)
        out_vt, out_vb = w.top_v, w.bottom_v
    return EyeResult(left, right, contour, out_vt, out_vb)

