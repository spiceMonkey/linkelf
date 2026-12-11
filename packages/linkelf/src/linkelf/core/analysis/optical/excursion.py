"""The power excursions of an optical PAM4 transmitter's eye, read beside TDECQ on the same captures: Pmax and Pmin at a hit ratio,
overshoot and undershoot, and the transmitter power excursion.

The definitions are those of IEEE 802.3-2022 140.7.7 and 140.7.8, which Clause 151 (151.8.7, 151.8.8) uses as they are and
P802.3dj D3.3 (180.9.9, 180.9.10, and Clauses 181 to 183 by reference) uses with two changes: P3, P0 and OMA_outer measured by
180.9.5 (every qualifying run of the pattern), and a hit ratio of 1e-4 in place of 1e-2. The capture is the reference
receiver's output with no reference equalizer (both clauses say so), in any unit (W of optical power for a TDECQ run):

- Pmax is the smallest level that has no more than ``hit_ratio N`` of the capture's ``N`` samples above it, and Pmin the
  largest that has no more than that many below it, every sample of the one-UI eye counted (140.7.7). With the samples sorted
  and ``k = floor(hit_ratio N)``, Pmax is the ``(N - k)``-th smallest and Pmin the ``(k + 1)``-th (:func:`hit_ratio_levels`);
- overshoot is ``(Pmax - P3) / OMA_outer`` and undershoot ``(P0 - Pmin) / OMA_outer``, in percent, with P3, P0 and OMA_outer of
  the same capture (:func:`~linkelf.core.analysis.optical.tdecq.outer_levels`: the central 2 UI of the first 7 UI of every run
  of 7 threes, the first 6 UI of every run of 6 zeros);
- the transmitter power excursion is ``max(Pmax - P_average, P_average - Pmin)`` (140.7.8), with P_average the capture's mean,
  the average optical power of 140.7.3 on a whole number of pattern periods. The clauses state its limit in dBm: the
  excursion is a power, in the capture's unit here.

Which captures each is read on is the clause's (140.7.7: the TDECQ captures and the TECQ capture; 140.7.8: the TECQ capture);
the caller chooses (:class:`~linkelf.engines.timedomain.objective.Tdecq`).
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.analysis.optical.tdecq import CapturedWaveform, outer_levels

__all__ = ["EyeExcursions", "hit_ratio_levels", "excursions"]


class EyeExcursions(NamedTuple):
    """What :func:`excursions` reads of one capture (levels in the capture's unit)."""

    p_max: float
    p_min: float
    p3: float
    p0: float
    oma: float                  # P3 - P0, OMA_outer
    p_average: float
    overshoot_pct: float        # (Pmax - P3) / OMA_outer x 100
    undershoot_pct: float       # (P0 - Pmin) / OMA_outer x 100
    power_excursion: float      # max(Pmax - P_average, P_average - Pmin)
    hit_ratio: float
    n_samples: int
    n_beyond: int               # floor(hit_ratio N): the samples each of Pmax and Pmin may leave beyond it


def hit_ratio_levels(samples, hit_ratio) -> tuple[float, float]:
    """Pmax and Pmin of a set of samples at a hit ratio (IEEE 802.3-2022 140.7.7; P802.3dj D3.3 180.9.9 at 1e-4).

    Pmax is the smallest level with no more than ``hit_ratio N`` samples above it, Pmin the largest with no more than that
    many below it: with ``k = floor(hit_ratio N)`` the ``(N - k)``-th and ``(k + 1)``-th smallest samples.

    Parameters
    ----------
    samples : array_like
        Every sample of the one-UI eye: the whole capture.
    hit_ratio : float
        In (0, 0.5).

    Returns
    -------
    (float, float)
        Pmax and Pmin.

    Raises
    ------
    ValueError
        No samples, a sample that is not finite, or a hit ratio outside (0, 0.5).

    Examples
    --------
    >>> x = np.arange(1000.0)                       # 0 to 999
    >>> hit_ratio_levels(x, 1e-2)                   # 10 samples beyond each
    (989.0, 10.0)
    >>> hit_ratio_levels(x, 1e-4)                   # less than one sample: the extremes
    (999.0, 0.0)
    """
    y = np.asarray(samples, dtype=float).ravel()
    h = float(hit_ratio)
    if not 0.0 < h < 0.5:
        raise ValueError(f"the hit ratio is in (0, 0.5), not {hit_ratio!r}")
    if y.size == 0 or not np.all(np.isfinite(y)):
        raise ValueError("the samples are not empty and all finite")
    k = int(np.floor(h * y.size * (1 + 1e-12)))     # not exceeding hit_ratio N, N hit_ratio a whole number counted as such
    s = np.sort(y)
    return float(s[y.size - 1 - k]), float(s[k])


def excursions(c: CapturedWaveform, hit_ratio: float) -> EyeExcursions:
    """Overshoot, undershoot and the power excursion of a capture, with no equalizer (IEEE 802.3-2022 140.7.7, 140.7.8; P802.3dj
    D3.3 180.9.9, 180.9.10).

    Parameters
    ----------
    c : CapturedWaveform
        Whole periods of the pattern at the reference receiver's output (:func:`~linkelf.core.analysis.optical.tdecq.capture`):
        its P3, P0 and OMA_outer are read on its runs of threes and zeros, its average on every sample.
    hit_ratio : float
        1e-2 (140.7.7) or 1e-4 (180.9.9, 180.9.10).

    Returns
    -------
    EyeExcursions

    Raises
    ------
    ValueError
        A hit ratio outside (0, 0.5), a pattern without the runs, or an OMA_outer that is not positive.

    Examples
    --------
    A clean eye with 10 % of the OMA above its top level on one sample in a hundred:

    >>> from linkelf.core.analysis.optical.tdecq import capture
    >>> s = np.r_[[3] * 7, [0] * 6, [1, 2, 1, 2] * 18]
    >>> x = np.repeat(0.2 + s / 3.0, 4)                 # P0 0.2, P3 1.2, OMA 1
    >>> x[[5, 6]] += 0.1                                # two samples of 340 above P3 by 0.1
    >>> e = excursions(capture(x, 4, s, offset=2), 1e-2)
    >>> round(e.overshoot_pct, 9), round(e.undershoot_pct, 9), e.n_beyond
    (0.0, 0.0, 3)
    >>> round(excursions(capture(x, 4, s, offset=2), 1e-3).overshoot_pct, 9)      # none may be beyond: the highest
    10.0
    """
    p_max, p_min = hit_ratio_levels(c.waveform, hit_ratio)
    p3, p0 = outer_levels(c)
    oma = p3 - p0
    if not oma > 0:
        raise ValueError(f"the capture's OMA_outer ({oma:.4g}) is not positive: no eye to read the excursions of")
    p_ave = float(np.mean(c.waveform))
    n = int(c.waveform.size)
    return EyeExcursions(p_max, p_min, p3, p0, oma, p_ave, 100.0 * (p_max - p3) / oma, 100.0 * (p0 - p_min) / oma,
                      max(p_max - p_ave, p_ave - p_min), float(hit_ratio), n, int(np.floor(float(hit_ratio) * n * (1 + 1e-12))))
