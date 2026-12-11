"""MLSE error events for a one-tap maximum-likelihood sequence detector (IEEE 802.3dj Annex 178A).

A one-tap MLSE with coefficient ``b1`` mistakes a symbol sequence for another one; the dominant
error events of length ``n`` UI have a fixed shape (Equation (178A-51) of IEEE P802.3dj D3.3, a draft). Each event's probability depends on
its distance after noise whitening, through the factor :func:`mlse_event_gain` applied to the
signal amplitude (178A-50), with the normalized noise autocorrelation ``rho`` of the noise at the
detector input (178A-56, 178A.1.10.3; :func:`linkelf.core.signal.dsp.taps.psd_to_autocorr`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["mlse_error_event", "mlse_event_gain", "mlse_event_weight", "MlseDer", "mlse_detector_error_ratio"]


def mlse_error_event(n_ui, b1):
    """Normalized error-event vector of an ``n_ui``-UI event for a one-tap MLSE (178A-51).

    Parameters
    ----------
    n_ui : int
        Event length in UI (1 or more).
    b1 : float
        MLSE tap coefficient (first DFE tap).

    Returns
    -------
    numpy.ndarray
        ``u`` of length ``n_ui + 1``: ``[1, -(1-b1), (1-b1), ..., (-1)^(n_ui+1) b1]``, the inner
        entries alternating in sign.

    Examples
    --------
    >>> mlse_error_event(1, 0.5).tolist()
    [1.0, 0.5]
    >>> mlse_error_event(3, 0.5).tolist()
    [1.0, -0.5, 0.5, 0.5]
    """
    u = np.full(n_ui + 1, 1.0 - b1)
    u[0] = 1.0
    u[n_ui] = (-1.0) ** (n_ui + 1) * b1
    u[1:n_ui:2] *= -1
    return u


def mlse_event_gain(u, rho):
    """Noise-whitened distance factor ``(u'u)^(3/2) / sqrt(u'Vu)`` of an error event (178A-50).

    Parameters
    ----------
    u : array_like
        Error event (:func:`mlse_error_event`), shape (m,).
    rho : array_like
        Normalized noise autocorrelation at UI lags 0, 1, ... (``rho[0] == 1``), at least m values;
        V is its m x m Toeplitz matrix.

    Returns
    -------
    float
        Factor applied to the signal amplitude; NaN if ``u'Vu`` is negative (it is not for a valid
        autocorrelation).

    Examples
    --------
    >>> float(mlse_event_gain(np.array([1.0, 0.5]), np.array([1.0, 0.0])))
    1.25
    """
    u = np.asarray(u, dtype=float)
    rho = np.asarray(rho)
    i = np.arange(u.size)
    V = np.real(rho[np.abs(i[:, None] - i[None, :])])
    with np.errstate(invalid="ignore"):
        return (u @ u) ** 1.5 / np.sqrt(u @ (V @ u))


def mlse_event_weight(n_ui, n_levels):
    """Fraction ``((L-1)/L)^(n_ui-1)`` of symbol sequences that allow an ``n_ui``-UI error event.

    Examples
    --------
    >>> mlse_event_weight(3, 4)
    0.5625
    """
    return ((n_levels - 1) / n_levels) ** (n_ui - 1)


class MlseDer(NamedTuple):
    der: float               # sum of the event terms
    terms: np.ndarray        # per event length j = 1, 2, ...


def mlse_detector_error_ratio(pdf, rho, b1, amplitude_v, n_levels, *, max_ui, rel_tol=1e-4):
    """Detector error ratio of the one-tap MLSE from a noise-and-interference PDF, without the truncation term.

    IEEE P802.3dj D3.3 178A.1.10 (a draft), Equations (178A-50) to (178A-55).

    DER_MLSE = sum_j ((L-1)/L)^(j-1) P(n_j > A u_j'u_j^(3/2) / sqrt(u_j' V_j u_j)), with u_j the alternating
    event (:func:`mlse_error_event`), V_j the Toeplitz matrix of ``rho`` and n_j the sum of independent
    copies of the noise scaled by |u_j| (the PDF ``pdf`` convolved with itself stretched by b1 and then by
    1 - b1 per extra UI). The sum stops when a term falls below ``rel_tol`` of the total or at ``max_ui``.

    Parameters
    ----------
    pdf : BinnedPdf
        Noise and interference at the detector input (the PDF scaled by the added noise, p_an, in
        :func:`linkelf.engines.statistical.report.mlse_gain`).
    rho : array_like
        Normalized autocorrelation of that noise at UI lags 0, 1, ... (V_j of 178A.1.10.3).
    b1 : float
        MLSE tap (the first DFE tap, relative to the cursor).
    amplitude_v : float
        Half the distance between adjacent levels at the detector (A_s in the terms of Annex 93A).
    n_levels : int
    max_ui : int
        Longest event (the statistical engine uses floor(num_ui / 2)).
    rel_tol : float, default 1e-4

    Returns
    -------
    MlseDer

    Notes
    -----
    The normalization is one-sided: the error probability is the CDF at -A, the same as for DER_DFE
    = P(y < -A_s). A PAM-L slicer's symbol error rate is 2 (L-1)/L times that, and the rate of error events
    of the MLSE likewise 2 (L-1)/L times DER_MLSE when the event weights ((L-1)/L)^(j-1) are right.

    Examples
    --------
    >>> from linkelf.core.operators.distributions import pdf_gaussian
    >>> from scipy.stats import norm
    >>> g = pdf_gaussian(0.1, 16.0, 1e-4)
    >>> r = mlse_detector_error_ratio(g, [1.0, 0.0, 0.0], 0.0, 0.25, 2, max_ui=1)   # b1 = 0: a plain slicer
    >>> round(float(r.der / norm.sf(2.5)), 2)
    1.0
    """
    from linkelf.core.analysis.eye import cdf_at_margin
    from linkelf.core.operators.distributions import pdf_convolve, pdf_stretch

    rho = np.asarray(rho)
    p_j = pdf_convolve(pdf, pdf_stretch(pdf, abs(b1))) if b1 != 0 else pdf
    step = pdf_stretch(pdf, abs(1 - b1)) if b1 != 1 else None
    terms, total = [], 0.0
    for j in range(1, int(max_ui) + 1):
        u = mlse_error_event(j, b1)
        t = mlse_event_weight(j, n_levels) * cdf_at_margin(p_j.x_v, np.cumsum(p_j.y),
                                                           amplitude_v * mlse_event_gain(u, rho))
        terms.append(t)
        total += t
        if t <= total * rel_tol:
            break
        if step is not None:
            p_j = pdf_convolve(p_j, step)
    return MlseDer(float(total), np.asarray(terms))
