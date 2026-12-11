"""Insertion-loss fits, insertion-loss limit curves and reflectionless insertion loss.

The fitted insertion loss of IEEE 802.3 (Annex 69B) is a weighted least-squares fit of
``a0 + a1 sqrt(f) + a2 f + a3 f^2`` (:func:`loss_basis`, :func:`fit_loss_coeffs`); the deviation
from it is the insertion-loss noise. :func:`fitted_insertion_loss` is the procedure of IEEE 802.3 Annex 93A.3 on a measured
insertion loss, over the band and frequency step a clause names. :func:`loss_limit_db` evaluates a clause's insertion-loss limit,
a curve in pieces over frequency, each piece in the same four terms (Equation (162-19) of IEEE Std 802.3ck-2022, for example).
:func:`reflectionless_loss` gives the insertion loss of a 2-port under a simultaneous conjugate match at both ports.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["ReflectionlessLoss", "FittedLoss", "LossSegment", "loss_basis", "fit_loss_coeffs", "fitted_insertion_loss",
           "loss_limit_db", "reflectionless_loss"]


class ReflectionlessLoss(NamedTuple):
    ril: np.ndarray
    rho_port1: np.ndarray
    rho_port2: np.ndarray
    z_port1_ohm: np.ndarray
    z_port2_ohm: np.ndarray


def loss_basis(f_axis):
    """Basis columns 1, sqrt(f), f, f^2 of the fitted insertion loss, Eq. (93A-51).

    Parameters
    ----------
    f_axis : array_like
        Frequencies in the caller's unit; the coefficients follow that unit. The statistical engine's insertion
        loss fits pass Hz, and its CICP fit passes GHz.

    Returns
    -------
    numpy.ndarray
        Shape ``f_axis.shape + (4,)``.

    Examples
    --------
    >>> loss_basis([4.0]).tolist()
    [[1.0, 2.0, 4.0, 16.0]]
    """
    f_axis = np.asarray(f_axis, dtype=float)
    return np.stack([np.ones_like(f_axis), np.sqrt(f_axis), f_axis, f_axis**2], axis=-1)


def fit_loss_coeffs(y_db, f_axis, weight=None):
    """Weighted least-squares coefficients of :func:`loss_basis` fitted to ``y_db``.

    Parameters
    ----------
    y_db : array_like
        Values to fit, typically insertion loss in dB.
    f_axis : array_like
        Frequencies, same length; the coefficients are per the unit of ``f_axis``.
    weight : array_like, optional
        Per-point weights (802.3 uses |S21|); ``None`` weighs all points equally.

    Returns
    -------
    numpy.ndarray
        Coefficients ``[a0, a1, a2, a3]``.

    Notes
    -----
    Solved on a basis scaled to the largest frequency (an orthogonal least-squares solve, not the normal
    equations). The accuracy is the conditioning of the problem, and the CICP fit is ill-conditioned.

    See Also
    --------
    loss_basis

    Examples
    --------
    >>> f = np.linspace(1.0, 20.0, 50)
    >>> a = fit_loss_coeffs(loss_basis(f) @ [0.5, -1.0, -0.2, 0.01], f)
    >>> a.round(9).tolist()
    [0.5, -1.0, -0.2, 0.01]
    """
    y_db = np.asarray(y_db, dtype=float)
    w = np.ones(len(y_db)) if weight is None else np.asarray(weight, dtype=float)
    f_axis = np.asarray(f_axis, dtype=float)
    f_top = float(np.max(f_axis))
    scaled = np.linalg.lstsq(loss_basis(f_axis / f_top) * w[:, None], w * y_db, rcond=None)[0]
    return scaled * f_top ** np.array([0.0, -0.5, -1.0, -2.0])


class FittedLoss(NamedTuple):
    """The fitted insertion loss of IEEE 802.3 Annex 93A.3 (:func:`fitted_insertion_loss`).

    Attributes
    ----------
    coeffs_ghz : numpy.ndarray
        (a0, a1, a2, a4) of Equation (93A-51), with f in GHz: IL_fitted(f) = a0 + a1 sqrt(f) + a2 f + a4 f^2 in dB.
    f_hz : numpy.ndarray
        The frequencies fitted, from f_min to f_max.
    il_db : numpy.ndarray
        The measured insertion loss on them.
    fitted_db : numpy.ndarray
        IL_fitted on them.
    """

    coeffs_ghz: np.ndarray
    f_hz: np.ndarray
    il_db: np.ndarray
    fitted_db: np.ndarray

    def at(self, f_hz):
        """IL_fitted(f) at ``f_hz`` (Equation (93A-51)), in dB."""
        return loss_basis(np.asarray(f_hz, dtype=float) / 1e9) @ self.coeffs_ghz


def fitted_insertion_loss(f_hz, il_db, f_min_hz, f_max_hz, max_step_hz) -> FittedLoss:
    """The fitted insertion loss of a measured insertion loss: IEEE 802.3 Annex 93A.3.

    The insertion loss IL(f_n), in dB (positive for a loss), at the measured frequencies from ``f_min_hz`` to ``f_max_hz``, fitted
    by Equation (93A-51) in the least-squares sense with each frequency weighted by 10^(-IL(f_n)/20), the transmission's
    magnitude (Equations (93A-52) to (93A-54), :func:`fit_loss_coeffs`). The clause that invokes the method names f_min, f_max and
    the largest step (for example P802.3dj D3.3 179.11.2: 0.01 GHz, 67 GHz and 0.01 GHz).

    The measurement covers the band: its frequencies are uniform, start at or below f_min and end at or above f_max, with a step
    no larger than ``max_step_hz``. The points from f_min to f_max are fitted (a point within a thousandth of the step of either
    end counts as on it).

    Parameters
    ----------
    f_hz : array_like
        Measured frequencies in Hz, increasing and uniform.
    il_db : array_like
        Insertion loss in dB on ``f_hz`` (-20 log10 |s21|).
    f_min_hz, f_max_hz : float
        The band fitted.
    max_step_hz : float
        Delta f, the largest frequency step allowed.

    Returns
    -------
    FittedLoss

    Raises
    ------
    ValueError
        A loss not on the frequencies, or not finite; frequencies not increasing and uniform; a step larger than
        ``max_step_hz``; a grid that starts above f_min or ends below f_max; f_min not below f_max; fewer than four points in the
        band.

    Examples
    --------
    A loss of exactly 1 + 2 sqrt(f) + 0.5 f + 0.002 f^2 (f in GHz) is its own fit:

    >>> f = np.arange(0, 6701) * 10e6
    >>> il = loss_basis(f / 1e9) @ [1.0, 2.0, 0.5, 0.002]
    >>> fit = fitted_insertion_loss(f, il, 0.01e9, 67e9, 0.01e9)
    >>> np.round(fit.coeffs_ghz, 9).tolist(), round(float(fit.at(53.125e9)), 6), float(fit.f_hz[0]), float(fit.f_hz[-1])
    ([1.0, 2.0, 0.5, 0.002], 47.784411, 10000000.0, 67000000000.0)
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    il = np.asarray(il_db, dtype=float).ravel()
    lo, hi, dmax = float(f_min_hz), float(f_max_hz), float(max_step_hz)
    if f.size != il.size or f.size < 2 or not np.all(np.isfinite(il)) or not np.all(np.isfinite(f)):
        raise ValueError(f"a finite insertion loss on the frequencies given: {il.size} values on {f.size} frequencies")
    if not 0 <= lo < hi or not dmax > 0:
        raise ValueError(f"the band is 0 <= f_min < f_max and the step is positive; not {lo:g}, {hi:g}, {dmax:g} Hz")
    step = np.diff(f)
    if not np.all(step > 0) or np.max(np.abs(step - step[0])) > 1e-6 * step[0] + 1.0:
        raise ValueError("Annex 93A.3 fits a measurement at uniformly spaced frequencies: these are not increasing and uniform")
    tol = 1e-3 * step[0]
    if step[0] > dmax + tol:
        raise ValueError(f"the frequency step {step[0] / 1e9:g} GHz is larger than the {dmax / 1e9:g} GHz allowed")
    if f[0] > lo + tol or f[-1] < hi - tol:
        raise ValueError(f"the fit needs the loss from {lo / 1e9:g} GHz to {hi / 1e9:g} GHz; the measurement covers "
                         f"{f[0] / 1e9:g} GHz to {f[-1] / 1e9:g} GHz")
    keep = (f >= lo - tol) & (f <= hi + tol)
    if np.count_nonzero(keep) < 4:
        raise ValueError("the fit of Equation (93A-51) needs at least four frequencies in the band")
    fk, ik = f[keep], il[keep]
    coeffs = fit_loss_coeffs(ik, fk / 1e9, 10.0 ** (-ik / 20))
    return FittedLoss(coeffs, fk, ik, loss_basis(fk / 1e9) @ coeffs)


class LossSegment(NamedTuple):
    """One piece of an insertion-loss limit: from ``f_lo_ghz`` to ``f_hi_ghz`` (each end included where ``lo_closed`` /
    ``hi_closed``), the limit a0 + a1 sqrt(f) + a2 f + a4 f^2 dB with f in GHz, ``coeffs`` = (a0, a1, a2, a4)."""

    f_lo_ghz: float
    f_hi_ghz: float
    coeffs: tuple
    lo_closed: bool = True
    hi_closed: bool = True


def loss_limit_db(f_ghz, segments) -> np.ndarray:
    """An insertion-loss limit curve in pieces, evaluated at ``f_ghz``: each piece is the four terms of Equation (93A-51) over its
    own range, as the clauses write their limits (IEEE Std 802.3ck-2022 Equation (162-19), Equation (163-5)).

    Parameters
    ----------
    f_ghz : array_like
        Frequencies in GHz.
    segments : sequence of LossSegment
        The pieces; where two meet, each end's closure says which holds there (the first that holds wins).

    Returns
    -------
    numpy.ndarray
        The limit in dB; NaN where no piece holds.

    Examples
    --------
    Equation (162-19)'s minimum cable assembly loss at 10 GHz and at 30 GHz:

    >>> eq = (LossSegment(0.05, 26.56, (0, 0.418, 0.177, 0.0059), True, False), LossSegment(26.56, 40, (0, 1.222, 0.138, 0.0015)))
    >>> np.round(loss_limit_db([0.01, 10.0, 30.0], eq), 6).tolist()
    [nan, 3.681832, 12.18317]
    """
    f = np.asarray(f_ghz, dtype=float)
    out = np.full(f.shape, np.nan)
    for s in segments:
        lo, hi = float(s.f_lo_ghz), float(s.f_hi_ghz)
        if not lo <= hi or len(s.coeffs) != 4:
            raise ValueError(f"a piece runs from low to high with four coefficients (a0, a1, a2, a4), not {s}")
        inside = ((f >= lo) if s.lo_closed else (f > lo)) & ((f <= hi) if s.hi_closed else (f < hi)) & np.isnan(out)
        out = np.where(inside, loss_basis(np.where(inside, f, 0.0)) @ np.asarray(s.coeffs, dtype=float), out)
    return out


def reflectionless_loss(s, z_ref_ohm=100.0):
    """Reflectionless insertion loss of a 2-port by simultaneous conjugate match, per frequency.

    The load match solves C rho^2 - B rho + conj(C) = 0 with delta = s11 s22 - s12 s21,
    B = 1 + |s22|^2 - |s11|^2 - |delta|^2 and C = s22 - delta conj(s11); the passive root has
    |rho| < 1.

    Parameters
    ----------
    s : S2p
        The 2-port (``linkelf.core.signal.analog.sparams.S2p`` or any 4-tuple s11, s12, s21, s22).
    z_ref_ohm : float, default 100
        Reference impedance of ``s``.

    Returns
    -------
    ReflectionlessLoss
        ``ril`` (complex), the matched reflection coefficients ``rho_port1``, ``rho_port2`` and the
        matching port impedances ``z_port1_ohm``, ``z_port2_ohm``.

    Raises
    ------
    ValueError
        When the 2-port is not passive at some frequency (no unique root inside the unit circle).

    Examples
    --------
    A through with a mismatched port: the match removes the reflection loss.

    >>> refl, thru = np.full(1, 0.1 + 0j), np.full(1, 0.8 + 0j)
    >>> r = reflectionless_loss((refl, thru, thru, refl))
    >>> round(float(abs(r.ril[0])), 4), round(float(r.z_port1_ohm[0].real), 2)
    (0.8242, 183.11)
    """
    s11, s12, s21, s22 = (np.asarray(x) for x in s)
    with np.errstate(all="ignore"):
        delta = s11 * s22 - s12 * s21
        b = 1 + np.abs(s22) ** 2 - np.abs(s11) ** 2 - np.abs(delta) ** 2
        c = s22 - delta * np.conj(s11)
        root = np.sqrt(b**2 - 4 * c * np.conj(c))
        plus, minus = (b + root) / (2 * c), (b - root) / (2 * c)
        plus_in, minus_in = np.abs(plus) < 1, np.abs(minus) < 1
        if not np.all(plus_in ^ minus_in):
            raise ValueError("2-port is not passive: no unique matched load reflection inside the unit circle")
        rho2 = np.where(plus_in, plus, minus)
        rho1 = np.conj(s11 + rho2 * s12 * s21 / (1 - rho2 * s22))

        def wave(r):
            return (1 - np.conj(r)) * np.sqrt(np.abs(1 - np.abs(r) ** 2)) / np.abs(1 - r)

        ring = (1 - rho1 * s11) * (1 - rho2 * s22) - rho1 * rho2 * s12 * s21
        ril = np.conj(wave(rho1)) / wave(rho2) * s21 * (1 - np.abs(rho2) ** 2) / ring
    return ReflectionlessLoss(ril, rho1, rho2, z_ref_ohm * (1 + rho1) / (1 - rho1), z_ref_ohm * (1 + rho2) / (1 - rho2))
