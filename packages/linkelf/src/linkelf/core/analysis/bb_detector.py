"""A bang-bang phase detector's S-curve from the pulse response: its mean output against the sampling offset, its lock point and gain.

A bang-bang (Alexander) detector (:func:`~linkelf.core.signal.dsp.cdr.bb_phase_detector`) takes an edge sample half a UI before each
data sample and reports, on each transition it uses, whether the edge sample still shows the old symbol (+1, the clock is early) or
already the new one (-1). Its mean output against the sampling offset is its S-curve. The detector is a sign, so the curve is set by
the spread of the data crossings around the edge sample: the intersymbol interference at the edge, the voltage noise there and the
timing jitter (Lee, Kundert and Razavi, "Analysis and modeling of bang-bang clock and data recovery circuits", IEEE J. Solid-State
Circuits 39(9), 2004: the detector's characteristic is the jitter's distribution convolved with a sign). The gain of a loop around
it, so its bandwidth, depends on that spread: with Gaussian crossing jitter of RMS sigma and every used transition crossing at
one point it is p_t sqrt(2 / pi) / sigma (a sign's slope sqrt(2 / pi) / sigma times the density of used transitions). On
straight edges, with no interference, :func:`~linkelf.core.signal.dsp.cdr.bb_pd_gain` gives the closed form for either rule: PAM4's
zero-crossing rule takes transitions that cross a quarter UI off the symmetric point, which add little to the slope while sigma is
small.

**The curve from the pulse.** For a transition from level a' to level a (normalized, ``pam_levels``) the edge sample at offset tau is

    y_e = a' h(c + M/2 + tau M) + a h(c - M/2 + tau M) + sum_(j != 0, 1) a_(k - j) h(c - M/2 + tau M + j M) + n,

with h the pulse at the node the edge sampler sees, c its data sampling sample and M the samples per UI; the detector reports
d sign(y_e), d = sign(a' - a). The sum is the edge's interference, whose distribution over independent equiprobable symbols is the
statistical engine's own (:func:`~linkelf.core.operators.distributions.pdf_peak_distortion`, with each aggressor's in the same way);
n is Gaussian noise of RMS ``noise_v``. With X the interference and the noise, E[z | tau] = p_pair (1 - 2 P(X < -d (a' h_1 + a h_0)))
summed over the transitions the detector uses (each pair of levels of probability 1 / L^2, :func:`bb_transition_density`'s
convention), with each bin's mass spread uniformly over the bin. :func:`bb_edge_curve` computes this jitter-free curve at knots in
the offset, refined where it changes quickly, and holds it as a piecewise-linear curve.

**The jitter.** A sampling-time jitter J moves the offset: E[z](tau) = E_J[S_0(tau + J)], the jitter-free curve convolved with the
jitter's distribution. For Gaussian random jitter of RMS sigma and a dual-Dirac bound +-A this has a closed form on a
piecewise-linear S_0: writing S_0(t) = s_0 + sum_i c_i (t - t_i)_+ (c_i the changes of slope at the knots, the curve held beyond the
first and last), E[(x - J)_+] = x Phi(x / sigma) + sigma phi(x / sigma), averaged over +-A. So the slope, and with it the gain, is
exact for the curve however small the jitter (:func:`bb_curve_at`). A sinusoidal tone enters by its arcsine law, by quadrature:
for the gain a tone is not its peak, since it spends time near zero and dithers the detector there.

**The decisions**. The detector pairs each edge with the decisions either side of it, and a loop runs on its own
decisions. With no ``slicer`` they are taken as the symbols sent, the "known" curve of the time-domain measurement. With a
:class:`BbSlicer` each edge's two decisions take the error ratio they have at that offset: the decision of symbol k is the level whose
thresholds hold the slicer's input there, the slicer's pulse (after an Rx FFE) at the data sample, the same offset as the edge sample
half a UI before it (one clock), less a DFE's feedback, plus the other symbols' interference, the crosstalk and the noise with no
jitter (the jitter moves the data samples with the edges and is convolved into the curve with them, below). The two decisions and the
edge share the symbols a_(k-2), a_(k-1), a_k and a_(k+1) through their largest taps, so the curve is taken over that window of four:
for each, the edge's mean sign (its interference beyond the window, the noise) times the detector's decided sign over the two
decisions' levels (:func:`bb_decided_sign`), sign(b' - b) on a transition it uses and 0 otherwise; their interference beyond the
window is taken independent of each other's and of the edge's. A DFE fed its own decisions (``propagates``) carries a wrong decision
into the next through its first tap: the decision of symbol k takes the level decided for k - 1, and that of k - 1 the level decided
for k - 2, drawn from the DFE's stationary state (the pairs of level sent and level decided as a Markov chain). With the decisions
right the curve is the known one. The decided signs are computed on the curve's first grid (a quarter sample) and taken linear
between its points (on the noisy link the gain within 0.1 % and the lock within 2e-5 UI of computing them at every knot, at a
quarter of the cost), and the curve then costs about as much as the known one. Against the time domain's curve measured with the loop open on the loop's own decisions
(straight-line fits within 0.03 and 0.06 UI of the lock), the slope
is within 4 % where the known curve is 5 to 11 % high. On the noisy CDR validation link (PAM4 at a symbol error ratio near 1e-2, its
DFE fed its decisions, noise flat to f_b) it is 3 to 4 % high, and with that DFE data-aided 0.4 to 1.2 % low: the decisions' own
errors barely move the curve there, the DFE's propagation of them does, and the chain takes it in part (a wrong decision carried one
decision on, from the DFE's stationary state, not a burst's context). On the links of a test (their
DFE data-aided, their noise band-limited to 0.6 f_b, so correlated between the edge and the data samples, which the curve leaves out)
it is 1.5 to 2 % high.

The decisions in a window are taken independent of each other's and of the edge's interference from beyond the window, which holds
while they err rarely. On a link erring at 2.5e-3 (an Rx
FFE and a DFE data-aided, a slow channel, no voltage noise) closed-loop runs hold the loop at 0.068 UI with 0.069 UI RMS of wander,
the walk at 0.069 with 0.070 (on the symbols sent 0.067 with 0.068), and the curve meets the measured one within 0.6 %. Where the eye
is closed it does not: on a link with no DFE tap and a slow channel, its symbols erring near 0.4, the curve crosses at -0.10 UI where
closed-loop runs hold the loop near +0.04 UI (on the symbols sent +0.08). On the loop's own decisions the curve also turns back past
the lock (a rising zero, 0.36 to 0.43 UI late on these links), beyond which the decisions' errors push the loop on: on the first link
with its FFE taken out the loop's wander crosses it and the loop runs to the sampler's limit in every run, which a walk read at the
lock does not show. The walk warns of both: an error ratio at the lock above 2e-2,
and a rising zero within six RMS of the loop's jitter plus its dual-Dirac term from the lock
(:mod:`~linkelf.engines.statistical.walk`, the module notes).

**The transmitter's jitter at the edges**. A sampling jitter moves the edge sample and the data samples
together, which the convolution above takes. A transmitter's jitter moves each symbol's pulse by the symbol's own offset (a
time-domain transmitter's jittered hold), so the crossing between two symbols moves by about the mean of their two offsets, and the
pulses' curvature over the offsets moves it further. :func:`bb_edge_curve` takes it there (``tx_offsets_ui``, ``tx_alternating_ui``):
each symbol's pulse read at the edge sample where its offset puts it, as the moved pulses read the decision
(:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`): the cursors beyond the window by each one's whole distribution,
the two symbols either side of the edge on at most :data:`WINDOW_POINTS` points each, every pair of their offsets, and a duty-cycle
distortion over the edges of both parities; the window's outer two symbols and the decisions' slicer input at the duty-cycle offset
alone. The transmitter's jitter then does not smooth the curve again; the sampler's does. On the NRZ reference link (a transmitter's
dual-Dirac of 0.05 UI) the lock was 0.001 to 0.004 UI from closed-loop runs with the dual-Dirac as a sampling jitter, and is within
0.0003 UI with it moved, as with none.

**The readout** (:func:`bb_readout`): the lock point is the falling zero crossing nearest offset 0, the gain minus the slope there (the
loop's gain for small errors, in "per UI", what a :class:`~linkelf.blocks.clock.base.ClockRecovery`'s ``pd_gain`` scales), and the pull
range the outermost offsets of the output grid out to which the curve pulls towards the lock: the fields of the time-domain
measurement (:func:`linkelf.engines.timedomain.s_curve.measure_s_curve`), here computed, its ``decisions`` the curve's.

Offsets are the clock recovery's phase axis: in UI from the data sampling sample, positive later; a positive output means the clock
is early, so a loop settles at a falling zero. The edge sample is interpolated from the pulse as the sampler interpolates the waveform
(``interp``, cubic by default), so a fractional offset reads the curve the time domain sees.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import optimize
from scipy.special import ndtr

from linkelf.core.operators import distributions as P
from linkelf.core.signal.dsp.cdr import bb_transition_density
from linkelf.core.signal.dsp.detection import _interpolate

__all__ = ["BbEdgeCurve", "BbSCurve", "BbSlicer", "bb_edge_curve", "bb_curve_at", "bb_readout", "bb_s_curve", "gaussian_edge_curve",
           "bb_decided_sign", "decided_signs", "level_probabilities", "gaussian_level_probabilities"]

_TRANSITIONS = ("symmetric", "zero-crossing")
_INTERP = ("cubic", "linear")
_SQRT_2PI = np.sqrt(2 * np.pi)


class BbEdgeCurve(NamedTuple):
    """A bang-bang detector's jitter-free S-curve (:func:`bb_edge_curve`): a piecewise-linear curve through its knots.

    Attributes
    ----------
    offsets_ui : numpy.ndarray
        The knots, increasing, on the clock recovery's phase axis (UI). The curve is held at its end values beyond them.
    mean : numpy.ndarray
        The mean detector output at each knot, with the interference and the noise at the edge sample and no jitter (a sign:
        zeros on the UIs it does not use included, as a loop averages).
    transition_density : float
        p_t, the fraction of UIs with a transition the detector uses; ``abs(mean) <= p_t``.
    n_levels : int
    transitions : str
    decisions : str, default "known"
        ``"known"``: each edge's two decisions taken as the symbols sent; ``"decision-directed"``: with the error ratio the
        decisions have at each offset (a :class:`BbSlicer`), as a loop runs on its own decisions.
    direction : numpy.ndarray or None, default None
        On two levels with an edge comparator's offset (``edge_offset_v``), mu at each knot: half the difference of a rising and a
        falling transition's mean output, per transition. NRZ's transitions alternate in direction, so this part of the output
        alternates and a loop's low-pass does not see it: the detector's own noise is p_t (1 - mu^2) about it, not p_t.
        None otherwise.
    """

    offsets_ui: np.ndarray
    mean: np.ndarray
    transition_density: float
    n_levels: int
    transitions: str
    decisions: str = "known"
    direction: np.ndarray | None = None


class BbSlicer(NamedTuple):
    """The slicer a bang-bang detector's decisions come from, for :func:`bb_edge_curve`'s ``slicer``: what sets their error ratio at
    each sampling offset.

    The decision of symbol k is made on the slicer's input y_k = sum_j a_(k - j) r_j + n, read at the data sample, the same offset
    as the edge sample half a UI before it (one clock): r_j the slicer's pulse ``pulse`` at ``cursor`` + offset + j UI, less what a
    DFE takes from post-cursor j (``feedback_v``, fed the symbols sent, as the walk takes a DFE), and n Gaussian of RMS
    ``noise_v``; each decision is the level whose interval between ``thresholds_v`` holds y_k.

    Attributes
    ----------
    pulse : numpy.ndarray
        The response at the slicer's input (after an Rx FFE) to one symbol of the peak level, on the engine grid, in V.
    cursor : float
        Its data sample at offset 0, in samples (the edge curve's ``cursor`` on the slicer's pulse).
    thresholds_v : numpy.ndarray
        The slicer's thresholds, increasing, V: n_levels - 1 of them.
    feedback_v : numpy.ndarray, default ()
        What a DFE takes from post-cursors 1, 2, ... for a symbol of the peak level, V (its taps times its top level).
    noise_v : float, default 0
        RMS of the Gaussian voltage noise at the slicer, with no jitter (the jitter moves the data samples with the edges and is
        convolved into the curve with them).
    aggressors : sequence of (pulse, n_levels, cursor), default ()
        Crosstalk at the slicer: each aggressor's response there, its levels, and its sample that lines up with the victim's data
        sample.
    propagates : bool, default False
        The DFE is fed its own decisions (a DFE's ``feedback="decisions"``): the decision before the edge reaches the one after it
        through the first tap, so a wrong one makes the next more likely wrong. False: the DFE fed the symbols sent (data-aided).
    """

    pulse: np.ndarray
    cursor: float
    thresholds_v: np.ndarray
    feedback_v: np.ndarray = ()
    noise_v: float = 0.0
    aggressors: tuple = ()
    propagates: bool = False


def _sign_matrix(n_levels, transitions) -> np.ndarray:
    """W[b', b]: what the detector reports on decided levels b' then b for an edge sample that shows the old one, sign(b' - b) on
    a transition it uses, else 0."""
    lv = P.pam_levels(int(n_levels))
    if transitions == "symmetric":
        used = np.isclose(lv[:, None], -lv[None, :]) & (lv[:, None] != 0)
    else:
        used = lv[:, None] * lv[None, :] < 0
    return np.where(used, np.sign(lv[:, None] - lv[None, :]), 0.0)


def bb_decided_sign(p_prev, p_now, n_levels, transitions="symmetric"):
    """The mean of what a bang-bang detector multiplies an edge's sign by, over its two decisions: sum over the decided levels b', b
    of P(b') P(b) sign(b' - b), on a transition it uses.

    With the decisions right (each a one-hot) it is sign(a' - a) on a used transition and 0 otherwise; each decision's errors
    shrink it and can make a transition of one that is not. The two decisions are taken as independent given the levels sent.

    Parameters
    ----------
    p_prev, p_now : array_like
        The probabilities of deciding each level (``pam_levels`` order, last axis) for the decision before the edge and the one
        after it; broadcast together.
    n_levels : int
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"

    Returns
    -------
    numpy.ndarray or float

    Examples
    --------
    NRZ, the decisions of a transition from +1 to -1 each wrong with probability e: (1 - e)^2 - e^2 = 1 - 2 e.

    >>> e = 0.01
    >>> round(float(bb_decided_sign([e, 1 - e], [1 - e, e], 2)), 12)
    0.98
    """
    w = _sign_matrix(n_levels, transitions)
    a = np.asarray(p_prev, dtype=float)
    b = np.asarray(p_now, dtype=float)
    out = np.einsum("...i,ij,...j->...", a, w, b)
    return float(out) if np.ndim(out) == 0 else out


def level_probabilities(edges_v, cdf, mean_v, thresholds_v) -> np.ndarray:
    """The probabilities of deciding each level for samples of mean ``mean_v`` plus a variable of CDF ``cdf`` at ``edges_v``, between
    the thresholds: P(t_(i - 1) <= m + X < t_i), t_(-1) = -inf and t_(L - 1) = +inf.

    Parameters
    ----------
    edges_v, cdf : array_like
        The variable's CDF, linear between the points (a binned PDF's mass spread over each bin), 0 below and 1 above them.
    mean_v : array_like
        The samples' means, any shape.
    thresholds_v : array_like
        Increasing, L - 1 of them.

    Returns
    -------
    numpy.ndarray
        ``mean_v.shape + (L,)``, each row summing to 1.

    Examples
    --------
    >>> level_probabilities([-1.0, 1.0], [0.0, 1.0], [0.0, 0.5], [0.0]).tolist()        # X uniform on -1 to 1, one threshold at 0
    [[0.5, 0.5], [0.25, 0.75]]
    """
    m = np.asarray(mean_v, dtype=float)
    t = np.asarray(thresholds_v, dtype=float)
    below = np.interp(t[None, :] - m.reshape(-1, 1), np.asarray(edges_v, dtype=float), np.asarray(cdf, dtype=float), left=0.0, right=1.0)
    c = np.c_[np.zeros(below.shape[0]), below, np.ones(below.shape[0])]
    return np.diff(c, axis=1).reshape(m.shape + (t.size + 1,))


def decided_signs(y_v, sent, sigma_v, thresholds_v, n_levels, transitions="symmetric", *, feedback_v=0.0, propagates=False) -> np.ndarray:
    """The decided sign of each window of known slicer inputs (:func:`bb_decided_sign`): its two decisions about the edge, of symbols
    k - 1 and k, each with Gaussian noise, between the slicer's thresholds; with ``propagates`` the DFE fed its own decisions, so the
    decision of symbol k - 2 reaches that of k - 1, and that of k - 1 the one of k, through its first tap.

    Parameters
    ----------
    y_v : array_like
        ``(..., 3)``: each window's slicer inputs of symbols k - 2, k - 1 and k with the DFE fed the symbols sent, noiseless, on an
        axis where the levels rise.
    sent : array_like of int
        ``(..., 3)``: the symbols sent there, indices of ``pam_levels``.
    sigma_v : array_like
        ``(..., 3)`` or broadcastable: the Gaussian noise of each.
    thresholds_v : array_like
        Increasing, on the same axis.
    n_levels : int
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"
    feedback_v : float, default 0
        The DFE's first tap for a symbol of the peak level, on the same axis (its tap times its top level).
    propagates : bool, default False

    Returns
    -------
    numpy.ndarray
        ``(...)``: each window's decided sign.

    Examples
    --------
    NRZ, a transition from +1 to -1 at 0.1 of the noise from the threshold on both sides: the decided sign is (1 - 2 e) with e the
    error ratio there; a DFE fed its own decisions with a tap of the same size moves it.

    >>> from scipy.special import ndtr
    >>> y, a = [[1.0, 0.1, -0.1]], [[1, 1, 0]]
    >>> e = float(ndtr(-0.1))
    >>> round(float(decided_signs(y, a, 1.0, [0.0], 2)[0]), 12) == round((1 - e) ** 2 - e ** 2, 12)
    True
    """
    lv = P.pam_levels(int(n_levels))
    y = np.asarray(y_v, dtype=float)
    a = lv[np.asarray(sent, dtype=np.int64)]
    sg = np.broadcast_to(np.asarray(sigma_v, dtype=float), y.shape)
    t = np.asarray(thresholds_v, dtype=float)
    w = _sign_matrix(n_levels, transitions)
    if not propagates or not feedback_v:
        return np.einsum("...i,ij,...j->...", gaussian_level_probabilities(y[..., 1], sg[..., 1], t), w,
                         gaussian_level_probabilities(y[..., 2], sg[..., 2], t))
    f1 = float(feedback_v)
    p0 = gaussian_level_probabilities(y[..., 0], sg[..., 0], t)                                         # (..., b0)
    p1 = gaussian_level_probabilities(y[..., 1, None] + (a[..., 0, None] - lv) * f1, sg[..., 1, None], t)    # (..., b0, b')
    p2 = gaussian_level_probabilities(y[..., 2, None] + (a[..., 1, None] - lv) * f1, sg[..., 2, None], t)    # (..., b', b)
    return np.einsum("...k,...ki,ij,...ij->...", p0, p1, w, p2)


def gaussian_level_probabilities(mean_v, sigma_v, thresholds_v) -> np.ndarray:
    """The probabilities of deciding each level for samples of mean ``mean_v`` and Gaussian noise of RMS ``sigma_v`` (each its own; 0:
    the level its mean falls in), between the thresholds: :func:`level_probabilities` for a Gaussian.

    Examples
    --------
    >>> gaussian_level_probabilities([0.0, 1.0], [1.0, 0.0], [0.0]).tolist()
    [[0.5, 0.5], [0.0, 1.0]]
    """
    m = np.asarray(mean_v, dtype=float)
    s = np.broadcast_to(np.asarray(sigma_v, dtype=float), m.shape)
    t = np.asarray(thresholds_v, dtype=float)
    z = (t[None, :] - m.reshape(-1, 1))
    sr = s.reshape(-1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        below = np.where(sr > 0, ndtr(z / np.where(sr > 0, sr, 1.0)), (z > 0).astype(float))
    c = np.c_[np.zeros(below.shape[0]), below, np.ones(below.shape[0])]
    return np.diff(c, axis=1).reshape(m.shape + (t.size + 1,))


class BbSCurve(NamedTuple):
    """A bang-bang detector's S-curve computed from the pulse, in the fields of the time-domain measurement
    (:class:`linkelf.engines.timedomain.s_curve.SCurve`).

    Attributes
    ----------
    offsets_ui : numpy.ndarray
        The output grid, increasing.
    mean : numpy.ndarray
        The mean detector output at each, with the jitter.
    lock_ui : float
        The falling zero crossing nearest offset 0; NaN when there is none.
    gain : float
        Minus the slope there, per UI, positive; NaN with no lock point.
    pull_range_ui : tuple
        ``(low, high)``: the outermost offsets of the grid on either side of the lock out to which every point has the sign that
        moves the phase towards it.
    detector : str
        ``"bb"``.
    decisions : str
        ``"known"``: the symbols are taken as decided correctly; ``"decision-directed"``: the decisions with their error ratio at
        each offset (the curve's own, :attr:`BbEdgeCurve.decisions`).
    """

    offsets_ui: np.ndarray
    mean: np.ndarray
    lock_ui: float
    gain: float
    pull_range_ui: tuple
    detector: str
    decisions: str


def _pairs(n_levels, transitions):
    lv = P.pam_levels(int(n_levels))
    if transitions == "symmetric":
        return [(x, y) for x in lv for y in lv if np.isclose(x, -y) and x != 0]
    return [(x, y) for x in lv for y in lv if x * y < 0]


def _cdf(x, bin_v):
    """A binned PDF's CDF at its bins' edges, each bin's mass spread over it: ``(edges_v, cdf)``."""
    edges = (x.min_bin + np.arange(x.y.size + 1) - 0.5) * bin_v
    cdf = np.r_[0.0, np.cumsum(x.y)]
    return edges, cdf / cdf[-1]


def _dfe_errors(lv, r0, h1, f1, x, thresholds) -> np.ndarray:
    """A DFE fed its own decisions, one tap: the stationary probability of each decided level given the level sent, (L, L).

    The slicer's input of a symbol a is a r0 + a' h1 - b' f1 + the rest (CDF ``x``), a' the level sent before it and b' the level
    decided for it, which its tap f1 takes; the pairs (sent, decided) of successive symbols are a Markov chain (the symbols
    independent and equally likely, the rest independent from symbol to symbol), whose stationary distribution is returned as
    P(decided | sent)."""
    L = lv.size
    # the next decision's levels given (a', b') and the next symbol a: (a', b', a, b)
    mean = lv[None, None, :] * r0 + lv[:, None, None] * h1 - lv[None, :, None] * f1
    nxt = level_probabilities(*x, mean, thresholds)                    # (a', b', a, b)
    T = (nxt / L).reshape(L * L, L * L)                                 # from (a', b') to (a, b)
    pi = np.full(L * L, 1.0 / (L * L))
    for _ in range(200):                                                # the chain mixes in a few steps unless errors are certain
        new = pi @ T
        if np.max(np.abs(new - pi)) < 1e-15:
            pi = new
            break
        pi = new
    pi = pi.reshape(L, L)
    return pi / np.maximum(pi.sum(axis=1, keepdims=True), 1e-300)


#: the most points a symbol's own offset is taken at for the two symbols either side of the edge (the window's other two, and every
#: cursor beyond the window, take its whole distribution or none, see :class:`_Edge`)
WINDOW_POINTS = 12


def _reduced(x, p, k):
    """A discrete distribution ``(x, p)`` on at most ``k`` points: sorted and grouped into ``k`` runs of about equal probability, each
    at its conditional mean (the mean kept)."""
    if x.size <= k:
        return x, p
    o = np.argsort(x)
    x, p = x[o], p[o]
    edges = np.searchsorted(np.cumsum(p), np.linspace(0, 1, k + 1)[1:-1] * p.sum())
    groups = np.split(np.arange(x.size), edges)
    w = np.array([p[g].sum() for g in groups if g.size])
    v = np.array([np.dot(p[g], x[g]) / p[g].sum() for g in groups if g.size])
    return v, w


class _Edge:
    """The interference at the edge sample and the mean detector output at one offset."""

    def __init__(self, pulse, m, n_levels, cursor, noise_v, transitions, aggressors, interp, bin_v, slicer=None, step=None,
                 tx_offsets=None, tx_alternating=0.0, offset_v=0.0):
        self.m, self.L, self.interp = int(m), int(n_levels), interp
        self.v = float(offset_v)                                 # the edge comparator's threshold, V
        self.only = 0.0                                          # one direction's transitions alone: +1 rising, -1 falling, 0 both
        self.tx = None                                           # the transmitter's per-symbol offsets, the moved pulses
        if tx_offsets is not None or tx_alternating:
            x, p = (np.zeros(1), np.ones(1)) if tx_offsets is None else (np.asarray(tx_offsets[0], dtype=float).ravel(),
                                                                         np.asarray(tx_offsets[1], dtype=float).ravel())
            if x.size != p.size or x.size == 0 or np.any(p < 0) or not p.sum() > 0:
                raise ValueError("tx_offsets is (values_ui, probabilities) of one size, the probabilities not negative")
            p = p / p.sum()
            self.tx = (x, p, *_reduced(x, p, WINDOW_POINTS), float(tx_alternating))
        self.step = 1.0 / (4 * self.m) if step is None else float(step)
        self._grid = {}
        self.pad = 4 * self.m
        self.p = self._padded(pulse)
        self.c = float(cursor)
        self.pairs, self.transitions = _pairs(n_levels, transitions), transitions
        self.weight = 1.0 / self.L ** 2
        self.noise = None if not noise_v else P.pdf_gaussian(float(noise_v), 8.0, bin_v)
        self.aggressors = [(self._padded(a), int(la), float(ca)) for a, la, ca in aggressors]
        self.bin_v = bin_v
        self.slicer = None
        if slicer is not None:
            s = slicer
            t = np.asarray(s.thresholds_v, dtype=float).ravel()
            if t.size != self.L - 1 or np.any(np.diff(t) <= 0):
                raise ValueError(f"a slicer of {self.L} levels has {self.L - 1} increasing thresholds, not {t.tolist()}")
            sp = np.asarray(s.pulse, dtype=float).ravel()
            if sp.size == 0 or not np.any(sp):
                raise ValueError("the slicer's pulse has no signal")
            s_bin = float(np.max(np.abs(sp))) / 4096
            self.slicer = (self._padded(sp), float(s.cursor), t, np.asarray(s.feedback_v, dtype=float).ravel(),
                           None if not s.noise_v else P.pdf_gaussian(float(s.noise_v), 8.0, s_bin),
                           [(self._padded(a), int(la), float(ca)) for a, la, ca in s.aggressors], s_bin)
            self.propagates = bool(getattr(s, "propagates", False)) and self.slicer[3].size > 0
            lv = P.pam_levels(self.L)
            self.lv = lv
            self.w = _sign_matrix(self.L, transitions)
            # the window a_(k-2), a_(k-1), a_k, a_(k+1) on four axes, and the sign the edge's mean is read with: sign(a_(k-1) - a_k),
            # 1 when they are equal
            self.window = (lv[:, None, None, None], lv[None, :, None, None], lv[None, None, :, None], lv[None, None, None, :])
            s_old = np.sign(self.window[1] - self.window[2])
            self.s_pair = np.broadcast_to(np.where(s_old == 0, 1.0, s_old), (self.L,) * 4)

    def _padded(self, a):
        return np.r_[np.zeros(self.pad), np.asarray(a, dtype=float).ravel(), np.zeros(self.pad)]

    def _samples(self, p, centre):
        """The symbol-spaced samples of a padded pulse through ``centre`` (in samples of the unpadded pulse): (j, values)."""
        lo, hi = 1.0, p.size - 3.0                                  # the cubic interpolator reads one sample before, two after
        first = int(np.ceil((lo - (centre + self.pad)) / self.m))
        last = int(np.floor((hi - (centre + self.pad)) / self.m))
        j = np.arange(first, last + 1)
        pos = centre + self.pad + j * self.m
        return j, _interpolate(p, pos, 0, self.interp)

    def _decisions(self, tau):
        """The two decisions about the edge at offset ``tau``, given the window of symbols they and the edge share most, a_(k-2),
        a_(k-1), a_k, a_(k+1): the probabilities of each level for the decision of symbol k - 1, (L, L, L, L, L) over the window and
        the decided level, and for that of symbol k, the same, or with the slicer's ``propagates`` (L, L, L, L, L, L) over the window,
        the level decided before it and its own.

        The slicer's input of symbol k - 1 is a_(k-1) r_0 + a_(k-2) r_1 + a_k r_(-1) + a_(k+1) r_(-2) + the rest, that of symbol k is
        a_k r_0 + a_(k-1) r_1 + a_(k-2) r_2 + a_(k+1) r_(-1) + the rest, r_j the slicer's pulse at the data sample less the DFE's
        feedback (fed the symbols sent; fed its own decisions, the first tap takes the level decided for symbol k - 1 in place of
        a_(k-1)); the rest, the other symbols' interference, the crosstalk and the noise, is taken independent between the two and of
        the edge's (the symbols they share beyond the window are its weaker taps), and the decision of symbol k - 2 as right."""
        sp, sc, t, fb, noise, aggressors, s_bin = self.slicer
        j, r = self._samples(sp, sc + tau * self.m)
        r = r.copy()
        post = (j >= 1) & (j <= fb.size)
        r[post] -= fb[j[post] - 1]

        def at(k):
            return float(r[j == k][0]) if np.any(j == k) else 0.0

        def rest(drop):
            x = P.pdf_peak_distortion(r[~np.isin(j, drop)], self.L, s_bin)
            for p, la, ca in aggressors:
                x = P.pdf_convolve(x, P.pdf_peak_distortion(self._samples(p, ca + tau * self.m)[1], la, s_bin))
            return x if noise is None else P.pdf_convolve(x, noise)

        a0, a1, a2, a3 = self.window
        m_prev = a1 * at(0) + a0 * at(1) + a2 * at(-1) + a3 * at(-2)
        m_now = a2 * at(0) + a1 * at(1) + a0 * at(2) + a3 * at(-1)
        x_prev = _cdf(rest((-2, -1, 0, 1)), s_bin)
        if not self.propagates:
            return level_probabilities(*x_prev, m_prev, t), level_probabilities(*_cdf(rest((-1, 0, 1, 2)), s_bin), m_now, t)
        # the DFE fed its own decisions: the first tap takes the level decided before, for symbol k that of symbol k - 1, for symbol
        # k - 1 that of symbol k - 2, drawn from the DFE's stationary state given the symbol sent (:func:`_dfe_errors`)
        lv, f1 = self.lv, fb[0]
        held = _dfe_errors(lv, at(0), at(1) + f1, f1, _cdf(rest((0, 1)), s_bin), t)       # P(decided b0 | sent a0)
        p_prev = level_probabilities(*x_prev, m_prev[..., None] + (a0[..., None] - lv) * f1, t)     # (..., b0, b')
        p_prev = np.einsum("...ki,...k->...i", p_prev, np.broadcast_to(held[:, None, None, None, :], p_prev.shape[:-1]))
        m_now = m_now[..., None] + (a1[..., None] - lv) * f1
        return p_prev, level_probabilities(*_cdf(rest((-1, 0, 1, 2)), s_bin), m_now, t)

    def _moved_mean(self, tau):
        """:meth:`mean` with each symbol's pulse moved by its transmitter's offset, as the decision's moved pulses
        (:func:`~linkelf.core.analysis.jitter_to_voltage.moved_pulse_eyes`): the cursors beyond the window by the whole distribution
        per cursor, the two symbols either side of the edge on at most :data:`WINDOW_POINTS` points each, every pair of their
        offsets; a duty-cycle distortion's alternation over the edges of both parities. The window's outer two symbols (with a
        slicer) and the decisions' slicer input are read at the duty-cycle offset alone (their random offsets left out)."""
        from linkelf.core.analysis.jitter_to_voltage import _interference, _read_moved

        x_all, p_all, x_w, p_w, a = self.tx
        centre = self.c + tau * self.m - self.m / 2
        j, _ = self._samples(self.p, centre)
        pos = centre + self.pad + j * self.m
        window = (-1, 0, 1, 2) if self.slicer is not None else (0, 1)
        rest = ~np.isin(j, window)
        lv = P.pam_levels(self.L)
        out = 0.0
        for s, ws in (((1.0, 0.5), (-1.0, 0.5)) if a else ((0.0, 1.0),)):
            det = s * a * np.where(j % 2 == 0, 1.0, -1.0)                    # symbol k - j's own duty-cycle offset; symbol k's is s a
            tau_rest = (det[None, rest] + x_all[:, None]) * self.m
            v_rest = _read_moved(self.p, pos[None, rest], tau_rest, self.interp)
            x = _interference(v_rest, p_all, lv, self.bin_v, False)
            for p, la, ca in self.aggressors:
                x = P.pdf_convolve(x, P.pdf_peak_distortion(self._samples(p, ca + tau * self.m - self.m / 2)[1], la, self.bin_v))
            if self.noise is not None:
                x = P.pdf_convolve(x, self.noise)
            edges, cdf = _cdf(x, self.bin_v)

            def moved(k):                                         # the window symbol k UIs before symbol k, on its window points
                if not np.any(j == k):
                    return np.zeros(x_w.size)
                d = float(det[j == k][0])
                return _read_moved(self.p, np.full(x_w.size, pos[j == k][0]), (d + x_w) * self.m, self.interp)

            h0, h1 = moved(0), moved(1)                                     # symbol k (the new) and k - 1 (the old)
            w2 = p_w[:, None] * p_w[None, :]                                # (offset of k - 1, offset of k)
            if self.slicer is None:
                part = 0.0
                for a_old, a_new in self.pairs:
                    if self.only and np.sign(a_new - a_old) != self.only:
                        continue
                    main = np.sign(a_old - a_new) * (a_old * h1[:, None] + a_new * h0[None, :] - self.v)
                    part += self.weight * float(np.sum(w2 * (1.0 - 2.0 * np.interp(-main, edges, cdf, left=0.0, right=1.0))))
                out += ws * part
                continue

            def still(k):
                if not np.any(j == k):
                    return 0.0
                return float(_read_moved(self.p, pos[j == k], np.array([float(det[j == k][0]) * self.m]), self.interp)[0])

            a0, a1, a2, a3 = self.window
            sgn = self.s_pair
            outer = a0 * still(2) + a3 * still(-1)                          # (L, L, L, L)
            main = sgn[..., None, None] * (a2[..., None, None] * h0[None, :] + a1[..., None, None] * h1[:, None] + outer[..., None, None]
                                           - self.v)
            sign_mean = sgn[..., None, None] * (1.0 - 2.0 * np.interp(-main, edges, cdf, left=0.0, right=1.0))
            if self.only:
                sign_mean = sign_mean * (np.sign(a2 - a1) == self.only)[..., None, None]
            out += ws * float(np.mean(self.decided(tau) * np.sum(sign_mean * w2, axis=(-2, -1))))
        return out

    def mean(self, tau):
        if self.tx is not None:
            return self._moved_mean(tau)
        centre = self.c + tau * self.m - self.m / 2
        j, v = self._samples(self.p, centre)
        h0 = float(v[j == 0][0]) if np.any(j == 0) else 0.0
        h1 = float(v[j == 1][0]) if np.any(j == 1) else 0.0
        window = self.slicer is not None                         # the edge's own interference beyond the window the decisions share
        x = P.pdf_peak_distortion(v[~np.isin(j, (-1, 0, 1, 2) if window else (0, 1))], self.L, self.bin_v)
        for p, la, ca in self.aggressors:
            x = P.pdf_convolve(x, P.pdf_peak_distortion(self._samples(p, ca + tau * self.m - self.m / 2)[1], la, self.bin_v))
        if self.noise is not None:
            x = P.pdf_convolve(x, self.noise)
        edges, cdf = _cdf(x, self.bin_v)
        if self.slicer is None:                                  # the decisions taken as right: the pairs the detector uses
            out = 0.0
            for a_old, a_new in self.pairs:
                if self.only and np.sign(a_new - a_old) != self.only:
                    continue
                main = np.sign(a_old - a_new) * (a_old * h1 + a_new * h0 - self.v)
                out += self.weight * (1.0 - 2.0 * float(np.interp(-main, edges, cdf, left=0.0, right=1.0)))
            return out
        # every window of four symbols, each weighted by the detector's decided sign over its two decisions' errors: the mean over the
        # windows of D E[sign(y_e)]
        a0, a1, a2, a3 = self.window
        s = self.s_pair

        def at(k):
            return float(v[j == k][0]) if np.any(j == k) else 0.0

        main = s * (a2 * h0 + a1 * h1 + a0 * at(2) + a3 * at(-1) - self.v)
        sign_mean = s * (1.0 - 2.0 * np.interp(-main, edges, cdf, left=0.0, right=1.0))      # E[sign(y_e - v)] of each window
        if self.only:
            sign_mean = sign_mean * (np.sign(a2 - a1) == self.only)
        return float(np.mean(self.decided(tau) * sign_mean))

    def direction(self, tau):
        """mu at ``tau``: half the difference of a rising and a falling transition's mean output, per transition."""
        try:
            self.only = 1.0
            rising = self.mean(tau)
            self.only = -1.0
            falling = self.mean(tau)
        finally:
            self.only = 0.0
        return (rising - falling) / bb_transition_density(self.L, self.transitions)

    def _decided_at(self, k):
        """D over the window at the grid offset k ``self.step``, computed once."""
        if k not in self._grid:
            p_prev, p_now = self._decisions(k * self.step)
            how = "...i,ij,...ij->..." if p_now.ndim > p_prev.ndim else "...i,ij,...j->..."
            self._grid[k] = np.einsum(how, p_prev, self.w, p_now)
        return self._grid[k]

    def decided(self, tau):
        """Each window's decided sign D (:func:`bb_decided_sign` over its two decisions' levels) at offset ``tau``: computed on the
        curve's first grid and linear between its points, since the decisions' errors change slowly against the edge's sign."""
        u = float(tau) / self.step
        k = int(np.floor(u + 1e-9))
        f = u - k
        if f <= 1e-9:
            return self._decided_at(k)
        return (1.0 - f) * self._decided_at(k) + f * self._decided_at(k + 1)


def bb_edge_curve(pulse, samples_per_ui, n_levels, *, cursor=None, noise_v=0.0, transitions="symmetric", aggressors=(),
                  interp="cubic", span_ui=1.0, step_ui=None, tolerance=None, min_step_ui=1e-5, bin_v=None, slicer=None,
                  tx_offsets_ui=None, tx_alternating_ui=0.0, edge_offset_v=0.0) -> BbEdgeCurve:
    """A bang-bang detector's mean output against the sampling offset, with no jitter: the curve the jitter is convolved into.

    Parameters
    ----------
    pulse : array_like
        The response at the node the edge sampler sees (the sampler's input) to one symbol of the peak level, on the engine grid,
        in V.
    samples_per_ui : int
    n_levels : int
        Levels of the decisions (normalized with ``pam_levels``).
    cursor : float, optional
        The data sampling sample of the pulse, offset 0. Default: the pulse's largest magnitude.
    noise_v : float, default 0
        RMS of the Gaussian voltage noise at the edge sample.
    transitions : {"symmetric", "zero-crossing"}, default "symmetric"
        As :func:`~linkelf.core.signal.dsp.cdr.bb_phase_detector`.
    aggressors : sequence of (pulse, n_levels, cursor), default ()
        Crosstalk at the edge: each aggressor's pulse at the victim's sampler, its levels, and the sample of it that lines up with
        the victim's data sample; its symbols are independent of the victim's.
    interp : {"cubic", "linear"}, default "cubic"
        How a fractional offset reads the pulse, as the sampler reads the waveform.
    span_ui : float, default 1
        The knots cover -span_ui to span_ui.
    step_ui : float, optional
        The first grid's step. Default: a quarter of a sample, 1 / (4 samples_per_ui).
    tolerance : float, optional
        An interval whose two ends differ by more than this is halved, down to ``min_step_ui``. Default: p_t / 200.
    min_step_ui : float, default 1e-5
    bin_v : float, optional
        The bin of the interference's distribution. Default: the pulse's largest magnitude over 4096.
    slicer : BbSlicer, optional
        The slicer the decisions come from: each edge's two decisions then take the error ratio they have at that offset (the
        module notes, "The decisions"), as a loop runs on its own decisions. Default: the decisions taken as right.
    tx_offsets_ui : (array_like, array_like), optional
        The transmitter's own offset of each symbol, ``(values_ui, probabilities)``, independent from symbol to symbol (its
        dual-Dirac, its bounded jitter, its random jitter on quadrature points): each symbol's pulse moved by it at the edge sample,
        as the moved pulses move it at the decision (module notes, "The transmitter's jitter at the edges"). None: none.
        Its jitter is then not to be given again at :func:`bb_curve_at`, which smooths the curve by the sampling instant's.
    tx_alternating_ui : float, default 0
        Half a transmitter's duty-cycle distortion's peak to peak: +this at even symbols, -this at odd ones.
    edge_offset_v : float, default 0
        The edge comparator's threshold, V, on the pulse's axis: the detector reads
        sign(edge - ``edge_offset_v``), so each transition's edge reads late or early by the offset over its own slope at the
        crossing, rising and falling ones opposite. Each transition's own slope is taken (PAM4's transitions of different heights
        each by theirs, a mixture), and a pattern with as many of each keeps its lock while its gain falls.

    Returns
    -------
    BbEdgeCurve

    Raises
    ------
    ValueError
        An unknown transition rule or interpolation, a pulse with no signal, fewer than two levels, a span or step that is not
        positive, a slicer with no signal or not ``n_levels - 1`` increasing thresholds, or offsets that are not a distribution.

    Examples
    --------
    A triangle pulse one UI each side of its peak has no interference at the edge: the jitter-free curve is a step at offset 0,
    of height p_t = 1/2 (NRZ).

    >>> m = 8
    >>> tri = np.r_[np.arange(1, m + 1), np.arange(m - 1, 0, -1)] / m
    >>> c = bb_edge_curve(tri, m, 2)
    >>> c.transition_density, float(np.interp(-0.1, c.offsets_ui, c.mean)), float(np.interp(0.1, c.offsets_ui, c.mean))
    (0.5, 0.5, -0.5)
    """
    if transitions not in _TRANSITIONS:
        raise ValueError(f"transitions must be one of {_TRANSITIONS}")
    if interp not in _INTERP:
        raise ValueError(f"interp must be one of {_INTERP}")
    p = np.asarray(pulse, dtype=float).ravel()
    if p.size == 0 or not np.any(p):
        raise ValueError("the pulse has no signal")
    if int(n_levels) < 2:
        raise ValueError("at least two levels")
    m = int(samples_per_ui)
    step = 1.0 / (4 * m) if step_ui is None else float(step_ui)
    if not (span_ui > 0 and step > 0 and min_step_ui > 0):
        raise ValueError("span_ui, step_ui and min_step_ui are positive")
    pt = bb_transition_density(n_levels, transitions)
    tol = pt / 200 if tolerance is None else float(tolerance)
    c = float(np.argmax(np.abs(p))) if cursor is None else float(cursor)
    edge = _Edge(p, m, n_levels, c, noise_v, transitions, aggressors, interp,
                 float(np.max(np.abs(p))) / 4096 if bin_v is None else float(bin_v), slicer, step, tx_offsets_ui, tx_alternating_ui,
                 edge_offset_v)
    n = int(np.ceil(span_ui / step))
    knots = list(np.linspace(-n * step, n * step, 2 * n + 1))
    values = {t: edge.mean(t) for t in knots}
    while True:
        t = np.array(sorted(values))
        s = np.array([values[x] for x in t])
        split = np.flatnonzero((np.abs(np.diff(s)) > tol) & (np.diff(t) > 2 * min_step_ui))
        if split.size == 0:
            break
        for i in split:
            mid = 0.5 * (t[i] + t[i + 1])
            values[mid] = edge.mean(mid)
    t = np.array(sorted(values))
    direction = None
    if edge_offset_v and int(n_levels) == 2:          # the part of the output that alternates with NRZ's edges
        direction = np.array([edge.direction(x) for x in t])
    return BbEdgeCurve(t, np.array([values[x] for x in t]), float(pt), int(n_levels), transitions,
                       "known" if slicer is None else "decision-directed", direction)


def gaussian_edge_curve(gain, lock_ui, n_levels, transitions="symmetric", *, span_ui=1.0, n=801) -> BbEdgeCurve:
    """The curve of a detector known only by its gain and lock point: Gaussian crossings of the RMS that gives that gain.

    E[z](tau) = p_t (1 - 2 Phi((tau - lock) / sigma)) with sigma = p_t sqrt(2 / pi) / gain, tabulated as an edge curve with
    no jitter, for a gain and lock point measured on a link (:func:`linkelf.engines.timedomain.s_curve.measure_s_curve`) when the
    pulse's own curve is not wanted.

    Parameters
    ----------
    gain : float
        Per UI, positive.
    lock_ui : float
    n_levels : int
    transitions : str, default "symmetric"
    span_ui : float, default 1
    n : int, default 801
        Knots, uniform on the span, with more near the lock.

    Returns
    -------
    BbEdgeCurve

    Raises
    ------
    ValueError
        A gain that is not positive and finite.

    Examples
    --------
    >>> c = gaussian_edge_curve(19.9471, 0.0, 2)
    >>> r = bb_readout(c)
    >>> round(r.gain, 3), round(r.lock_ui, 9)
    (19.947, 0.0)
    """
    if not (np.isfinite(gain) and gain > 0):
        raise ValueError("a gain is positive and finite")
    pt = bb_transition_density(n_levels, transitions)
    sigma = pt * np.sqrt(2 / np.pi) / float(gain)
    t = np.unique(np.r_[np.linspace(-span_ui, span_ui, int(n)), float(lock_ui) + sigma * np.linspace(-6, 6, 1201)])
    t = t[(t >= -span_ui) & (t <= span_ui)]
    return BbEdgeCurve(t, pt * (1 - 2 * ndtr((t - float(lock_ui)) / sigma)), float(pt), int(n_levels), transitions)


def _tone_nodes(tones_ui) -> tuple:
    """Offsets and weights of the tones' summed distribution: Gauss-Chebyshev nodes of each tone's arcsine law (exact for a
    polynomial up to degree 2N - 1), 12 for one tone, 6 each for two; a third and further tones, the smallest, at their peaks
    (dual-Dirac)."""
    a = sorted((abs(float(x)) for x in tones_ui if x), reverse=True)
    if not a:
        return np.zeros(1), np.ones(1)
    big, small = a[:2], a[2:]
    n = 12 if len(big) == 1 else 6
    cheb = np.cos((2 * np.arange(1, n + 1) - 1) * np.pi / (2 * n))
    x = np.zeros(1)
    for amp in big:
        x = (x[:, None] + amp * cheb[None, :]).ravel()
    for amp in small:
        x = np.r_[x - amp, x + amp]
    return x, np.full(x.size, 1.0 / x.size)


def bb_curve_at(curve, offsets_ui, *, rj_ui=0.0, dd_ui=0.0, tones_ui=()):
    """The S-curve with jitter at given offsets, and its slope: the edge curve convolved with Gaussian RJ, a dual-Dirac bound and
    sinusoidal tones.

    Parameters
    ----------
    curve : BbEdgeCurve
    offsets_ui : array_like
    rj_ui : float, default 0
        RMS of the Gaussian jitter at the edges.
    dd_ui : float, default 0
        The dual-Dirac amplitude (half the peak to peak) of the bounded jitter there.
    tones_ui : sequence of float, default ()
        Peak amplitudes of sinusoidal jitter at the edges, each with its arcsine law (by quadrature: the two largest by Gauss-Chebyshev
        nodes, any others at their peaks). A tone dithers the detector as a dual-Dirac at its peak would not: its time near zero
        counts.

    Returns
    -------
    tuple of numpy.ndarray
        ``(mean, slope)``: E[z] and dE[z]/d tau (per UI) at each offset, exact for the piecewise-linear curve with the RJ and the
        dual-Dirac bound.

    Raises
    ------
    ValueError
        Jitter that is negative.

    Examples
    --------
    A step of +-1/2 at 0 (the triangle's NRZ curve) through Gaussian jitter of 0.02 UI: the slope at 0 is p_t sqrt(2 / pi) / sigma.

    >>> c = BbEdgeCurve(np.array([-1.0, -1e-6, 1e-6, 1.0]), np.array([0.5, 0.5, -0.5, -0.5]), 0.5, 2, "symmetric")
    >>> mean, slope = bb_curve_at(c, [0.0], rj_ui=0.02)
    >>> round(float(mean[0]), 9), round(float(-slope[0]), 4)
    (0.0, 19.9471)
    """
    if rj_ui < 0 or dd_ui < 0 or any(float(x) < 0 for x in tones_ui):
        raise ValueError("jitter is not negative")
    t = np.asarray(curve.offsets_ui, dtype=float)
    s = np.asarray(curve.mean, dtype=float)
    tau = np.atleast_1d(np.asarray(offsets_ui, dtype=float))
    slope = np.r_[np.diff(s) / np.diff(t), 0.0]
    c = np.diff(np.r_[0.0, slope])                                    # change of slope at each knot
    keep = c != 0
    t, c = t[keep], c[keep]
    nodes, weights = _tone_nodes(tones_ui)
    shifts = np.r_[nodes - float(dd_ui), nodes + float(dd_ui)] if dd_ui else nodes
    w = np.r_[weights, weights] / 2 if dd_ui else weights
    mean = np.full(tau.size, float(s[0]))
    der = np.zeros(tau.size)
    sigma = float(rj_ui)
    for sh, wt in zip(shifts, w):
        for lo in range(0, tau.size, 512):                           # in blocks, to bound the memory
            x = tau[lo: lo + 512, None] - sh - t[None, :]
            if sigma > 0:
                z = x / sigma
                cdf = ndtr(z)
                ramp = x * cdf + sigma * np.exp(-0.5 * z * z) / _SQRT_2PI
            else:
                cdf = (x > 0).astype(float)
                ramp = np.maximum(x, 0.0)
            mean[lo: lo + 512] += wt * (ramp @ c)
            der[lo: lo + 512] += wt * (cdf @ c)
    return mean, der


def _lock(curve, rj_ui, dd_ui, tones_ui=()):
    """The falling zero crossing nearest 0 and minus the slope there; NaN, NaN with none."""
    t = np.asarray(curve.offsets_ui)
    # a grid that brackets the crossings (Brent's method finds the root itself): 401 points, within 2.4e-13 UI of the lock and 1.3e-12
    # of the gain a grid of 1001 points and every knot gives, five times faster on a curve of a thousand knots
    grid = np.linspace(t[0], t[-1], 401)
    mean, _ = bb_curve_at(curve, grid, rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)
    falling = np.flatnonzero((mean[:-1] > 0) & (mean[1:] <= 0))
    if falling.size == 0:
        return float("nan"), float("nan")
    i = int(falling[np.argmin(np.abs(0.5 * (grid[falling] + grid[falling + 1])))])

    def f(x):
        return float(bb_curve_at(curve, [x], rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)[0][0])

    a, b = float(grid[i]), float(grid[i + 1])
    fa, fb = f(a), f(b)                                   # one evaluation for both ends and the root (a vector one rounds otherwise)
    if fb >= 0:
        lock = b
    elif fa <= 0:
        lock = a
    else:
        lock = float(optimize.brentq(f, a, b, xtol=1e-12))
    _, der = bb_curve_at(curve, [lock - 1e-9, lock, lock + 1e-9], rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)
    slope = der[1] if rj_ui > 0 else 0.5 * (der[0] + der[2])             # a knot's two sides when there is no smoothing
    return lock, float(-slope)


def bb_readout(curve, *, rj_ui=0.0, dd_ui=0.0, tones_ui=(), offsets_ui=None) -> BbSCurve:
    """The S-curve with jitter, read as the time-domain measurement reads its curve: the lock point, the gain, the pull range.

    Parameters
    ----------
    curve : BbEdgeCurve
    rj_ui, dd_ui, tones_ui : default 0, 0, ()
        As :func:`bb_curve_at`.
    offsets_ui : array_like, optional
        The output grid; default -0.5 to 0.5 UI in 41 steps, as the measurement's. Sorted.

    Returns
    -------
    BbSCurve
        The lock point and the gain from the curve itself (a root and its slope), the pull range on the output grid.

    Examples
    --------
    >>> c = BbEdgeCurve(np.array([-1.0, 0.05 - 1e-6, 0.05 + 1e-6, 1.0]), np.array([0.5, 0.5, -0.5, -0.5]), 0.5, 2, "symmetric")
    >>> r = bb_readout(c, rj_ui=0.02)
    >>> round(r.lock_ui, 9), round(r.gain, 4), r.pull_range_ui, r.detector
    (0.05, 19.9471, (-0.5, 0.5), 'bb')
    """
    offsets = np.sort(np.asarray(np.linspace(-0.5, 0.5, 41) if offsets_ui is None else offsets_ui, dtype=float).ravel())
    mean, _ = bb_curve_at(curve, offsets, rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui)
    lock, gain = _lock(curve, rj_ui, dd_ui, tones_ui)
    pull = (float("nan"), float("nan"))
    if np.isfinite(lock) and offsets.size >= 2:
        low = int(np.clip(np.searchsorted(offsets, lock, side="right") - 1, 0, offsets.size - 2))
        high = low + 1
        while low > 0 and mean[low - 1] > 0:
            low -= 1
        while high < offsets.size - 1 and mean[high + 1] < 0:
            high += 1
        pull = (float(offsets[low]), float(offsets[high]))
    return BbSCurve(offsets, mean, lock, gain, pull, "bb", getattr(curve, "decisions", "known"))


def bb_s_curve(pulse, samples_per_ui, n_levels, *, cursor=None, noise_v=0.0, rj_ui=0.0, dd_ui=0.0, tones_ui=(), transitions="symmetric",
               aggressors=(), interp="cubic", offsets_ui=None, slicer=None, edge_offset_v=0.0) -> BbSCurve:
    """A bang-bang detector's S-curve from the pulse, the noise and the jitter: :func:`bb_edge_curve` read by :func:`bb_readout`.

    The characterization tool of the detector: what :func:`linkelf.engines.timedomain.s_curve.measure_s_curve` measures with the loop
    open, computed: on known decisions, or with a ``slicer`` on the loop's own (its ``decisions="decision-directed"``, the curve the
    loop runs on). Its ``gain`` and ``lock_ui`` are what a loop around the detector sees for small errors, for
    ``pd_gain`` and ``phase0_ui`` of a :class:`~linkelf.blocks.clock.base.ClockRecovery`, or for the statistical engine's clock
    recovery.

    Parameters
    ----------
    pulse, samples_per_ui, n_levels, cursor, noise_v, transitions, aggressors, interp, slicer, edge_offset_v
        As :func:`bb_edge_curve`.
    rj_ui, dd_ui, tones_ui : default 0, 0, ()
        The jitter at the edges, as :func:`bb_curve_at`.
    offsets_ui : array_like, optional
        As :func:`bb_readout`.

    Returns
    -------
    BbSCurve

    Examples
    --------
    With no interference at the edge and Gaussian jitter the gain is :func:`~linkelf.core.signal.dsp.cdr.bb_pd_gain`'s:

    >>> from linkelf.core.signal.dsp.cdr import bb_pd_gain
    >>> m = 8
    >>> tri = np.r_[np.arange(1, m + 1), np.arange(m - 1, 0, -1)] / m
    >>> r = bb_s_curve(tri, m, 2, rj_ui=0.02)
    >>> round(r.gain / bb_pd_gain(0.02, 2), 4), round(r.lock_ui, 9)          # within 2e-6: each bin's mass is spread over it
    (1.0, 0.0)
    """
    curve = bb_edge_curve(pulse, samples_per_ui, n_levels, cursor=cursor, noise_v=noise_v, transitions=transitions,
                          aggressors=aggressors, interp=interp, slicer=slicer, edge_offset_v=edge_offset_v)
    return bb_readout(curve, rj_ui=rj_ui, dd_ui=dd_ui, tones_ui=tones_ui, offsets_ui=offsets_ui)
