"""What each tap of an equalizer does at the decision: the basis a solve works on.

**One set of algorithms, several implementations**. The equalizer's algorithms stay what they are: the MMSE FFE and
DFE (:func:`~linkelf.core.signal.dsp.adapt.solve_taps`, on :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`) and zero forcing
(:func:`~linkelf.core.signal.dsp.taps.zf_ffe`). An implementation of an FFE or a DFE (a DSP FIR after the ADC, a delay line in the
continuous-time path, a summer fed back from latches, a segmented driver) differs in what each of its taps does to the link's pulse
at the decision. That is its **basis**, and the solve takes it so that it solves for the hardware it drives, as a hardware loop
converges on what the hardware does (the fixed solve of an analog FFE or DFE is on its own response; the ideal pulse
stays an option):

- :class:`FfeBasis`: each FFE tap's response at the slicer, per unit tap weight, UI-spaced, and the path the noise at the FFE's input
  takes through each tap. The ideal UI-spaced FIR's is the pulse shifted one UI per tap and its noise likewise.
- :class:`DfeBasis`: each DFE tap's feedback at the post-cursors, per unit tap (a share of the slicer's outer level, as a DFE tap
  is): the feedback's own pulse response read at the slicer's instants. The ideal feedback cancels its own post-cursor and nothing
  else, one impulse: the identity.

**The ideal basis is None.** A block whose hardware applies its taps as the ideal FIR or the ideal feedback gives ``None``
(:meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`), and a solve on ``None`` is the solve as it has always been, to the bit:
it never reaches this module. :func:`ideal_ffe_basis` and :func:`ideal_dfe_basis` write the ideal bases out, for checks: a solve on
them agrees with the solve on ``None`` to rounding. A :class:`DfeBasis` that is the identity, square and with no ``share_cov``, is
taken as ``None`` (:func:`is_ideal_dfe`).

**A block's own terms** (each jitter or noise counted once, each block adding only its own). A basis carries what
the block itself adds: ``FfeBasis.own_cov_v2``, a noise at the tap outputs (a tap cell's own noise, the noise a per-tap timing
error makes), and ``DfeBasis.share_cov``, the random part of the shares (a feedback's settled share moved by the clock's period
jitter). The solve weighs both, so the taps it finds are the MMSE taps of the hardware with its own noise. What the link already
holds (the transmitter's jitter, the recovered clock's) stays where it is and is not repeated here.

**The solve on a basis** (:func:`ffe_system`, :func:`dfe_factor`). With the slicer input y = w . u - (A b) . a_past, u the FFE's
tap outputs and A the DFE's shares, and independent symbols, the error power per symbol power is

    w'Rw + 1 + b'(A'A + C)b - 2 w'h0 - 2 w'Hx'A b

with R = G G' + (noise covariance at the tap outputs) / s2, h0 and Hx the rows of G at the decision and at the post-cursors, and C
the shares' ``share_cov``. With L L' = A'A + C (Cholesky) and b~ = L' b it is :func:`~linkelf.core.signal.dsp.taps.mmse_ffe_dfe`'s
cost w'Rw + 1 + b~'b~ - 2 w'h0 - 2 w'Hb~'b~ for Hb~ = L^-1 A' Hx, so the same algorithm solves it and b = L'^-1 b~ (the least squares
of the feedback on the post-cursors the FFE leaves, (A'A + C)^-1 A' Hx w). For the ideal feedback A = I and C = 0, L = I.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from linkelf.core.signal.dsp.taps import MmseSystem

__all__ = ["SolvePulse", "FfeBasis", "DfeBasis", "ideal_ffe_basis", "ideal_dfe_basis", "is_ideal_dfe", "ffe_system", "dfe_factor",
           "DfeFactor"]


class SolvePulse(NamedTuple):
    """The pulse a solve works from, as a block reads it to give its basis
    (:meth:`~linkelf.blocks.equalizer.TapEqualizer.tap_basis`).

    Attributes
    ----------
    pulse_v : numpy.ndarray
        The response at the sampler's input to one symbol of normalized level 1, on the waveform grid, sample 0 the start of that
        symbol at the transmitter, with the blocks the solve drives taken out (bypassed): an FFE after the sampler sees exactly this;
        a block in the continuous-time path before the sampler puts its own paths on it (its taps are what is solved, so its present
        taps are not in it).
    samples_per_ui : int
        M.
    phase_samples : float
        The sampler's ``phase_samples``.
    n_p, d_p : int
        The length in UI of the UI-spaced pulse the solve reads and the index of its cursor
        (:func:`~linkelf.core.signal.dsp.adapt.pulse_at_phase`).
    interp : {"cubic", "linear"}, default "cubic"
        The sampler's interpolation.
    """

    pulse_v: np.ndarray
    samples_per_ui: int
    phase_samples: float
    n_p: int
    d_p: int
    interp: str = "cubic"


class FfeBasis(NamedTuple):
    """What each FFE tap does at the slicer, per unit tap weight, UI-spaced.

    Attributes
    ----------
    responses : numpy.ndarray
        Shape (n_ffe, n_g): row i is the slicer input's response through tap i alone, index j being the symbol
        ``a[k + d_p - j]`` at slicer UI k (the index of :func:`~linkelf.core.signal.dsp.adapt.pulse_at_phase`, extended by the taps'
        delays). The ideal FIR's row i is the UI-spaced pulse delayed by i UI. Beyond ``n_g``, zero.
    decision : int
        The index in each row of the symbol the slicer decides: ``d_p + cursor`` for the ideal FIR.
    noise_paths : numpy.ndarray
        Shape (n_ffe, n_u): row i is tap i's response to the noise at the FFE's input, UI-spaced (the ideal FIR's: a unit impulse at
        i). The noise at the tap outputs is then ``noise_paths T noise_paths'``, T the Toeplitz matrix of the input noise's
        autocorrelation at UI lags.
    own_cov_v2 : numpy.ndarray, optional
        Shape (n_ffe, n_ffe), V^2 in the units of the FFE's input: noise the block adds at its tap outputs, its own (a tap cell's, a
        per-tap timing error's). None: none.
    """

    responses: np.ndarray
    decision: int
    noise_paths: np.ndarray
    own_cov_v2: np.ndarray | None = None


class DfeBasis(NamedTuple):
    """What each DFE tap feeds back at the post-cursors, per unit tap.

    Attributes
    ----------
    shares : numpy.ndarray
        Shape (n_post, n_dfe): column j is tap j's feedback at post-cursors 1 .. n_post of the decided symbol, as a share of the
        slicer's outer level per unit tap: the feedback's own pulse response read at the slicer's instants. The ideal feedback's is
        the identity (tap j cancels post-cursor j + 1 and nothing else); a feedback that settles in part puts less than 1 on its own
        post-cursor and the rest (its residue) on later ones, so ``n_post`` may exceed ``n_dfe``.
    share_cov : numpy.ndarray, optional
        Shape (n_dfe, n_dfe): the second moment of the shares' random part summed over the post-cursors, E[D'D] for shares A + D with
        D of zero mean and independent of the symbols (a settled share moved by the clock's period jitter). The error
        power gains ``b' share_cov b``. None: none.
    """

    shares: np.ndarray
    share_cov: np.ndarray | None = None


class DfeFactor(NamedTuple):
    """The DFE's part of a solve on a basis (:func:`dfe_factor`): ``shares`` A (the mask's columns) and ``lower`` L, with
    L L' = A'A + C."""

    shares: np.ndarray
    lower: np.ndarray

    def transform(self, hx: np.ndarray) -> np.ndarray:
        """``Hb~ = L^-1 A' Hx``: the rows the MMSE takes for the DFE (``hx`` of shape (n_post, n))."""
        rhs = self.shares.T @ hx
        return rhs if not rhs.shape[0] else solve_triangular(self.lower, rhs, lower=True)

    def taps(self, b_t: np.ndarray) -> np.ndarray:
        """The DFE's taps from the solve's ``b~``: ``b = L'^-1 b~``."""
        b_t = np.asarray(b_t, dtype=float)
        return b_t if not b_t.shape[0] else solve_triangular(self.lower.T, b_t, lower=False)


def ideal_ffe_basis(pulse, d_p, n_ffe, cursor) -> FfeBasis:
    """The ideal UI-spaced FIR's basis written out: row i the pulse delayed by i UI, the noise a unit impulse at i.

    A solve on it agrees with the solve on ``None`` (the ideal basis) to rounding; on ``None`` the solve is today's to the bit. For
    checks.

    Parameters
    ----------
    pulse : array_like
        The UI-spaced pulse at the FFE's input (:func:`~linkelf.core.signal.dsp.adapt.pulse_at_phase`), p[d_p] its cursor.
    d_p, n_ffe, cursor : int

    Returns
    -------
    FfeBasis

    Examples
    --------
    >>> b = ideal_ffe_basis([0.2, 1.0, 0.5], 1, 2, 0)
    >>> b.responses.tolist(), b.decision, b.noise_paths.tolist()
    ([[0.2, 1.0, 0.5, 0.0], [0.0, 0.2, 1.0, 0.5]], 1, [[1.0, 0.0], [0.0, 1.0]])
    """
    p = np.asarray(pulse, dtype=float).ravel()
    n = int(n_ffe)
    g = np.zeros((n, p.size + n - 1))
    for i in range(n):
        g[i, i: i + p.size] = p
    return FfeBasis(g, int(d_p) + int(cursor), np.eye(n))


def ideal_dfe_basis(n_dfe) -> DfeBasis:
    """The ideal feedback's basis written out: the identity, each tap on its own post-cursor.

    Examples
    --------
    >>> ideal_dfe_basis(2).shares.tolist()
    [[1.0, 0.0], [0.0, 1.0]]
    """
    return DfeBasis(np.eye(int(n_dfe)))


def is_ideal_dfe(basis, n_dfe) -> bool:
    """Whether a DFE basis is the ideal one: None, or the identity of ``n_dfe`` with no ``share_cov``, which a solve takes as None.

    Examples
    --------
    >>> is_ideal_dfe(None, 3), is_ideal_dfe(ideal_dfe_basis(3), 3), is_ideal_dfe(DfeBasis(np.eye(4)[:, :3]), 3)
    (True, True, False)
    """
    if basis is None:
        return True
    a = np.asarray(basis.shares)
    return basis.share_cov is None and a.shape == (int(n_dfe), int(n_dfe)) and bool(np.array_equal(a, np.eye(int(n_dfe))))


def _row_at(g: np.ndarray, at: np.ndarray) -> np.ndarray:
    """Columns ``at`` of ``g`` (rows of taps), zero outside it: shape (n_taps, at.size)."""
    out = np.zeros((g.shape[0], at.size))
    ok = (at >= 0) & (at < g.shape[1])
    out[:, ok] = g[:, at[ok]]
    return out


def ffe_system(basis: FfeBasis, noise_autocorr_v2, n_post: int, symbol_power: float, taps=None) -> MmseSystem:
    """The normal equations of an FFE on a basis: ``R``, ``h0``, and ``Hb`` at post-cursors 1 .. ``n_post``.

    ``R = G G' + (U T U' + own) / s2``, ``h0`` the rows at the decision, ``Hb[m, i]`` row i at post-cursor m + 1: the notation of
    :func:`~linkelf.core.signal.dsp.taps.mmse_system`, for any basis.

    Parameters
    ----------
    basis : FfeBasis
    noise_autocorr_v2 : array_like
        The noise at the FFE's input, V^2 at UI lags 0, 1, ...: at least ``noise_paths``' length; a white noise's ``[var, 0, ...]``
        may be short, its missing lags zero.
    n_post : int
        The post-cursors the DFE reaches (its shares' rows).
    symbol_power : float
        :func:`~linkelf.core.signal.dsp.taps.pam_symbol_power`.
    taps : array_like of int, optional
        The taps solved, indices into the basis's rows (a floating bank's mask). None: every row.

    Returns
    -------
    MmseSystem

    Raises
    ------
    ValueError
        A coloured noise with fewer lags than the noise paths are long.

    Examples
    --------
    >>> s = ffe_system(ideal_ffe_basis([0.1, 1.0, 0.3], 1, 2, 1), [0.0, 0.0], 1, 1.0)
    >>> s.h0.tolist(), s.Hb.tolist()
    ([0.3, 1.0], [[0.0, 0.3]])
    """
    rows = np.arange(np.shape(basis.responses)[0]) if taps is None else np.asarray(taps, dtype=int)
    g = np.asarray(basis.responses, dtype=float)[rows]
    u = np.asarray(basis.noise_paths, dtype=float)[rows]
    d = int(basis.decision)
    h0 = _row_at(g, np.array([d]))[:, 0]
    hb = _row_at(g, d + 1 + np.arange(int(n_post))).T
    rn = np.asarray(noise_autocorr_v2, dtype=float).ravel()
    n_u = u.shape[1]
    if rn.size < n_u:
        if np.any(rn[1:] != 0.0):
            raise ValueError(f"the noise's autocorrelation has {rn.size} lags, the noise paths {n_u} UI: give at least {n_u}")
        rn = np.r_[rn, np.zeros(n_u - rn.size)]
    lag = np.abs(np.arange(n_u)[:, None] - np.arange(n_u)[None, :])
    cov = u @ rn[lag] @ u.T
    if basis.own_cov_v2 is not None:
        cov = cov + np.asarray(basis.own_cov_v2, dtype=float)[np.ix_(rows, rows)]
    r = g @ g.T + 0.5 * (cov + cov.T) / float(symbol_power)
    return MmseSystem(r, h0, hb)


def dfe_factor(basis: DfeBasis, columns=None) -> DfeFactor:
    """The DFE's part of a solve on a basis: its shares and the Cholesky factor L of ``A'A + share_cov``.

    Parameters
    ----------
    basis : DfeBasis
    columns : array_like of int, optional
        The taps solved (a floating bank's mask). None: every column.

    Returns
    -------
    DfeFactor

    Raises
    ------
    ValueError
        Shares whose solved columns are not independent (``A'A + share_cov`` not positive definite): two taps the solve cannot tell
        apart.

    Examples
    --------
    >>> f = dfe_factor(DfeBasis(np.array([[0.8], [0.2]])))
    >>> round(float(f.lower[0, 0] ** 2), 12)
    0.68
    """
    a = np.asarray(basis.shares, dtype=float)
    cols = np.arange(a.shape[1]) if columns is None else np.asarray(columns, dtype=int)
    a = a[:, cols]
    gram = a.T @ a
    if basis.share_cov is not None:
        c = np.asarray(basis.share_cov, dtype=float)[np.ix_(cols, cols)]
        gram = gram + 0.5 * (c + c.T)
    try:
        lower = cholesky(gram, lower=True) if gram.size else np.zeros((0, 0))
    except np.linalg.LinAlgError:
        raise ValueError("the DFE's shares do not tell its taps apart (A'A + share_cov is not positive definite)") from None
    return DfeFactor(a, lower)
