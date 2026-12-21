"""TDEC: the transmitter and dispersion eye closure of an NRZ optical transmitter, from a captured waveform.

TDEC asks how much Gaussian noise a receiver could add to a transmitter's NRZ signal, seen through a reference receiver, and
still reach a target bit error ratio; the less it can add, the more the transmitter (and the channel the reference receiver
stands for) closed the eye. It is the NRZ measurement that TDECQ (:mod:`linkelf.core.analysis.optical.tdecq`) grew from, and
it has no equalizer.

The method is IEEE 802.3-2022 95.8.5.2's, in paraphrase:

- the average power ``Pave`` and the crossing times are read on the same capture; the time origin (0 UI) is the mean of the
  eye's crossing times at ``Pave``;
- four vertical histograms, each 0.04 UI wide, are taken at 0.4 UI and at 0.6 UI after the crossing, one above ``Pave`` and
  one below it at each time (the eye diagram's samples, split by ``Pave``: no symbol is read);
- at each time, the standard deviation ``sigma`` is found at which the mean, over the upper histogram, of
  ``Q((y - Pave) / sigma)`` and the mean, over the lower histogram, of ``Q((Pave - y) / sigma)``, averaged with equal
  weights, equal the target (Equation (95-2)): ``sigma_L`` at 0.4 UI, ``sigma_R`` at 0.6 UI;
- ``N`` is the lesser of the two, and the noise a receiver could add is ``R = (1 - M1) sqrt(N^2 + S^2 - M2^2)`` (Equation
  (95-3)), with ``S`` the O/E and oscilloscope's own noise and ``M1``, ``M2`` the multimode terms of Equations (95-4) and
  (95-5) (``M1`` 0.04, ``M2`` 0.0175 ``Pave``; both 0 on single-mode fiber);
- TDEC = 10 log10(OMA / (2 Qt R)) dB, with ``Qt`` the Q of the target, ``sqrt(2) erfcinv(2 BER)``: 3.8906 at 95.8.5's
  5e-5, 3.4917 at 2.4e-4.

The OMA is a measurement of its own (95.8.4: the square wave of 52.9.5, the mean of the centre 20 % of its high and low
intervals). :func:`tdec` takes it given, or reads it on the capture by :func:`oma_runs`, 52.9.5's windows applied to every run of
at least eight equal bits (on the square wave of eight ones and eight zeros, 52.9.5's own reading).

A clean eye whose only noise is the instrument's own, ``S``, measures 0 dB: its histograms are Gaussians of width ``S`` about
the two levels, so ``N^2 = (OMA / (2 Qt))^2 - S^2`` and ``R = OMA / (2 Qt)``.

The numbers of a measurement come from the document it is made to (a :class:`TdecMethod`, built by the caller): 95.8.5's
5e-5, 12.6 GHz receiver and 10 MHz clock recovery for Clause 95; the OCI line interface's 2.4e-4 and 26.5625 GHz
fourth-order Bessel-Thomson receiver with no equalizer. The capture is whole periods of the pattern at the reference
receiver's output, any unit, with its bits (:func:`~linkelf.core.analysis.optical.tdecq.capture`, which takes symbols 0 and 1),
read on the recovered clock where the setup has one (:func:`~linkelf.core.analysis.optical.tdecq.recover_clock`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from scipy import optimize
from scipy.special import erfc, erfcinv

from linkelf.core.analysis.optical.tdecq import CapturedWaveform, _crossing_ui, _grid, _runs, _window_columns, _wrap

__all__ = ["TdecMethod", "TdecResult", "qt_from_ber", "oma_runs", "tdec_side_ber", "tdec", "eye_jitter_ui"]

#: the run length, in UI, of the square wave whose high and low intervals 52.9.5 reads the OMA on
_SQUARE_RUN = 8


@dataclass(frozen=True)
class TdecMethod:
    """The numbers of one TDEC measurement, taken from the document it is made to.

    Attributes
    ----------
    target_ber : float
        The bit error ratio of Equation (95-2): 5e-5 in IEEE 802.3-2022 95.8.5, 2.4e-4 in the OCI line interface.
    qt : float, optional
        Qt; default ``sqrt(2) erfcinv(2 target_ber)`` (:func:`qt_from_ber`).
    window_ui : float, default 0.04
        Width of each histogram.
    window_centres_ui : tuple of float, default (0.4, 0.6)
        Where the two pairs of histograms are centred, UI after the mean crossing.
    scope_noise : float, default 0
        S: the RMS noise of the O/E and oscilloscope with no input, in the capture's unit. 0 in a simulation with no
        instrument noise.
    m1 : float, default 0
        M1 of Equation (95-4): 0.04 on multimode fiber, 0 on single-mode.
    m2_of_pave : float, default 0
        M2 of Equation (95-5) as a fraction of ``Pave``: 0.0175 on multimode fiber, 0 on single-mode.
    oma_run_ui : int, default 8
        :func:`oma_runs`'s run length, when the OMA is read on the capture.
    """

    target_ber: float
    qt: float | None = None
    window_ui: float = 0.04
    window_centres_ui: tuple = (0.4, 0.6)
    scope_noise: float = 0.0
    m1: float = 0.0
    m2_of_pave: float = 0.0
    oma_run_ui: int = _SQUARE_RUN

    def __post_init__(self):
        if not 0.0 < float(self.target_ber) < 0.5:
            raise ValueError(f"target_ber is a bit error ratio between 0 and 0.5, not {self.target_ber!r}")
        if not float(self.window_ui) > 0.0:
            raise ValueError("window_ui must be above 0")
        if len(tuple(self.window_centres_ui)) != 2:
            raise ValueError("window_centres_ui is the two times of the histograms, UI after the crossing")
        if float(self.scope_noise) < 0.0 or not 0.0 <= float(self.m1) < 1.0 or float(self.m2_of_pave) < 0.0:
            raise ValueError("scope_noise and m2_of_pave are 0 or more, and m1 is from 0 to below 1")
        if int(self.oma_run_ui) < 2:
            raise ValueError("oma_run_ui must be at least 2")

    @property
    def q_t(self) -> float:
        """Qt, given or from the target BER."""
        return float(self.qt) if self.qt is not None else qt_from_ber(self.target_ber)


class TdecResult(NamedTuple):
    """One TDEC measurement."""

    tdec_db: float              # inf when no noise reaches the target or R is 0 (the eye is closed)
    n: float                    # N: the lesser of sigma_L and sigma_R
    r: float                    # R of Equation (95-3)
    sigma_left: float           # sigma_L, at the first histograms (0.4 UI)
    sigma_right: float          # sigma_R, at the second (0.6 UI)
    oma: float                  # the OMA of TDEC's equation
    p_ave: float                # the average of the capture, the histograms' boundary
    q_t: float
    crossing_ui: float          # the mean crossing at Pave, UI from the symbol centre
    windows_ui: tuple           # the histograms' centres, UI from the symbol centre
    counts: tuple               # samples in the four histograms: (upper left, lower left, upper right, lower right)
    ber_left: float             # Equation (95-2)'s left side at N
    ber_right: float            # and its right side at N


def qt_from_ber(ber) -> float:
    """Qt of a target bit error ratio for NRZ: ``sqrt(2) erfcinv(2 BER)``, the x at which Q(x) is the BER.

    Examples
    --------
    >>> round(qt_from_ber(5e-5), 4), round(qt_from_ber(2.4e-4), 4)
    (3.8906, 3.4917)
    """
    return float(np.sqrt(2.0) * erfcinv(2.0 * float(ber)))


def _q(x):
    return 0.5 * erfc(np.asarray(x, dtype=float) / np.sqrt(2.0))


def _check_nrz(c: CapturedWaveform) -> None:
    if not np.all((c.symbols == 0) | (c.symbols == 1)):
        raise ValueError("TDEC is an NRZ measurement: the capture's symbols are bits, 0 and 1")


def oma_runs(c: CapturedWaveform, run_ui=_SQUARE_RUN) -> float:
    """The OMA read on a capture as IEEE 802.3-2022 52.9.5 reads it on the square wave: the mean over the centre 20 % of each
    high and each low interval, the highs' less the lows'.

    Every run of at least ``run_ui`` equal bits of the capture's pattern counts as one interval of ``run_ui`` UI, from its first
    bit: the samples from 0.4 to 0.6 of the way through those ``run_ui`` UI. On the square wave of eight ones and eight zeros
    (``run_ui`` 8) that is 52.9.5's reading; on another pattern it is LinkElf's reading of the same windows on its long runs.

    Parameters
    ----------
    c : CapturedWaveform
        Two-level: symbols 0 and 1.
    run_ui : int, default 8

    Returns
    -------
    float
        In the capture's unit.

    Raises
    ------
    ValueError
        A capture that is not NRZ, or a pattern with no run of ``run_ui`` ones or of ``run_ui`` zeros.

    Examples
    --------
    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> s = np.r_[[1] * 8, [0] * 8]
    >>> c = capture(np.repeat(0.2 + 0.6 * s, 16), 16, s, offset=8)
    >>> round(oma_runs(c), 12)
    0.6
    """
    _check_nrz(c)
    m, n_ui = c.samples_per_ui, c.waveform.size // c.samples_per_ui
    run = int(run_ui)
    sym = np.resize(c.symbols, n_ui)
    flat = np.roll(c.waveform, -(c.offset - m // 2))             # sample j at j / m UI from the start of UI 0
    j = np.arange(int(np.ceil(0.4 * run * m - 1e-9)), int(np.floor(0.6 * run * m + 1e-9)) + 1)
    means = []
    for value in (1, 0):
        starts = _runs(sym, value, run)
        if starts.size == 0:
            raise ValueError(f"the pattern holds no run of {run} {'ones' if value else 'zeros'}: give the OMA")
        means.append(float(flat[((starts[:, None] * m) + j[None, :]).ravel() % flat.size].mean()))
    return means[0] - means[1]


def tdec_side_ber(upper, lower, p_ave, sigma) -> float:
    """Equation (95-2)'s left-hand side: the mean of ``Q((y - Pave) / sigma)`` over the upper histogram and of
    ``Q((Pave - y) / sigma)`` over the lower one, averaged with equal weights.

    Parameters
    ----------
    upper, lower : array_like
        The samples of the histograms above and below ``Pave`` at one time.
    p_ave : float
    sigma : float

    Examples
    --------
    Two levels at Pave +- a, with no spread, at the sigma of the target:

    >>> round(tdec_side_ber([0.5], [-0.5], 0.0, 0.5 / qt_from_ber(2.4e-4)) / 2.4e-4, 9)
    1.0
    """
    u = np.asarray(upper, dtype=float).ravel()
    lo = np.asarray(lower, dtype=float).ravel()
    s = float(sigma)
    return float(0.5 * _q((u - p_ave) / s).mean() + 0.5 * _q((p_ave - lo) / s).mean())


def _solve_sigma(upper, lower, p_ave, target) -> float:
    """The sigma at which Equation (95-2) is met: increasing in sigma, so one root; 0 when even a vanishing sigma does not
    reach the target (a sample on Pave, which already errs half the time)."""
    du = np.asarray(upper, dtype=float) - p_ave
    dl = p_ave - np.asarray(lower, dtype=float)
    reach = float(max(du.max(), dl.max()))

    def g(log_s):
        s = np.exp(log_s)
        return np.log(max(0.5 * _q(du / s).mean() + 0.5 * _q(dl / s).mean(), 1e-300)) - np.log(target)

    lo, hi = np.log(reach) - 40.0, np.log(reach) + 5.0
    if g(lo) >= 0.0:
        return 0.0
    return float(np.exp(optimize.brentq(g, lo, hi, xtol=1e-12, rtol=1e-13)))


def tdec(c: CapturedWaveform, method: TdecMethod, *, oma=None) -> TdecResult:
    """TDEC of an NRZ capture (IEEE 802.3-2022 95.8.5.2; the module docstring gives the method).

    Parameters
    ----------
    c : CapturedWaveform
        The reference receiver's output, whole periods of the pattern, with its bits.
    method : TdecMethod
    oma : float, optional
        The transmitter's OMA, in the capture's unit (95.8.4, measured on its own pattern); default :func:`oma_runs` on the
        capture.

    Returns
    -------
    TdecResult

    Raises
    ------
    ValueError
        A capture that is not NRZ, an OMA that is not positive, or a histogram with no sample (no sample phase in a window, or
        no sample on one side of ``Pave``).

    Examples
    --------
    A clean eye with no noise: N is OMA / (2 Qt), so TDEC is 0 dB.

    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> from linkelf.core.signal.sources.symbols import sspr
    >>> s = sspr()
    >>> c = capture(np.repeat(0.1 + 0.8 * s, 32), 32, s, offset=16)
    >>> r = tdec(c, TdecMethod(2.4e-4))
    >>> round(r.oma, 12), abs(r.tdec_db) < 1e-9
    (0.8, True)
    """
    _check_nrz(c)
    m = c.samples_per_ui
    r2, _ = _grid(c)
    flat = r2.ravel()
    p_ave = float(flat.mean())
    o = oma_runs(c, method.oma_run_ui) if oma is None else float(oma)
    if not o > 0.0:
        raise ValueError(f"the OMA must be above 0, not {o:.6g}: inverted levels, or no eye")
    crossing = _crossing_ui(r2, p_ave)
    windows, sides, counts = [], [], []
    rows = np.arange(r2.shape[0])[:, None] * m + m // 2
    for after in method.window_centres_ui:
        centre = _wrap(crossing + float(after))
        cols = _window_columns(m, centre, float(method.window_ui))
        if cols.size == 0:
            raise ValueError(f"no sample phase falls in a {method.window_ui} UI window at {m} samples per UI")
        y = flat[((rows + cols[None, :]) % flat.size).ravel()]
        upper, lower = y[y >= p_ave], y[y < p_ave]
        if upper.size == 0 or lower.size == 0:
            raise ValueError(f"the histograms at {after} UI hold no sample on one side of the average power: no eye")
        windows.append(centre)
        sides.append((upper, lower))
        counts += [upper.size, lower.size]
    q_t = method.q_t
    sig = [_solve_sigma(u, lo, p_ave, method.target_ber) for u, lo in sides]
    n = min(sig)
    m2 = float(method.m2_of_pave) * p_ave
    inside = n * n + float(method.scope_noise) ** 2 - m2 * m2
    r = (1.0 - float(method.m1)) * float(np.sqrt(inside)) if inside > 0.0 else 0.0
    tdec_db = float(10.0 * np.log10(o / (2.0 * q_t * r))) if r > 0.0 else np.inf
    at_n = [tdec_side_ber(u, lo, p_ave, n) if n > 0.0 else np.nan for u, lo in sides]
    return TdecResult(tdec_db, float(n), float(r), float(sig[0]), float(sig[1]), float(o), p_ave, float(q_t), float(crossing),
                      tuple(float(w) for w in windows), tuple(int(k) for k in counts), float(at_n[0]), float(at_n[1]))


def eye_jitter_ui(captures, outside: float = 1e-2) -> float:
    """The jitter of an eye at its average power, all but the share ``outside`` of its distribution: J2 at 1e-2, J4 at 1e-4 (IEEE Std
    802.3-2022 95.8.8.3).

    The times at which each capture crosses its own average power, every crossing the pattern makes, pooled over the captures about
    each one's mean; the interval from the share ``outside / 2`` of them to ``1 - outside / 2``. The standard takes them on a
    recovered clock (:func:`~linkelf.core.analysis.optical.tdecq.recover_clock`).

    Parameters
    ----------
    captures : CapturedWaveform or sequence of CapturedWaveform
        Two-level captures. A J4 of fewer than 1e6 crossings is loose: the standard asks for that many.
    outside : float, default 1e-2

    Returns
    -------
    float
        UI, peak to peak.

    Raises
    ------
    ValueError
        ``outside`` not in (0, 1), or a pattern with no crossing.

    Examples
    --------
    Crossings moved by +-0.1 UI in turn hold 0.2 UI:

    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> m, s = 20, np.array([0, 1] * 32)
    >>> edges = np.arange(64) + np.tile([0.1, 0.1, -0.1, -0.1], 16)
    >>> y = np.interp(np.arange(64 * m) / m, np.sort(np.r_[edges - 0.2, edges + 0.2]), np.tile([1.0, 0.0, 0.0, 1.0], 32), period=64)
    >>> round(eye_jitter_ui(capture(y, m, s, offset=m // 2)), 6)
    0.2
    """
    from linkelf.core.analysis.optical.tdecq import CapturedWaveform, _crossing_times

    if not 0.0 < float(outside) < 1.0:
        raise ValueError(f"outside is a share in (0, 1), not {outside!r}")
    every = []
    for c in [captures] if isinstance(captures, CapturedWaveform) else captures:
        _, at = _crossing_times(c)
        every.append(at - at.mean())
    lo, hi = np.quantile(np.concatenate(every), (0.5 * float(outside), 1.0 - 0.5 * float(outside)))
    return float(hi - lo)
