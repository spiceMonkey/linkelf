"""A transmitter's residual intersymbol interference, SNR_ISI: IEEE Std 802.3-2022 120D.3.1.7 on the linear fit pulse, with the
receiver's continuous-time filter of 93A.1.4.3.

SNR_ISI asks how much of a transmitter's pulse a reference receiver would leave uncorrected. The linear fit pulse p(k) (85.8.3.3.5,
:func:`~linkelf.core.analysis.tx_characterization.periodic_linear_fit`; M samples per UI over N_p UI, D_p UI before the symbol's
own) goes through the continuous-time filter H_ctf (:func:`ctf_response`), its two gains set for the largest SNR_ISI; p_max is
the filtered pulse's largest sample, at t_p; a decision feedback equalizer of N_b taps takes the next N_b UI; the residual is
what is left one UI apart after them (Equation (120D-8)):

    ISI_cursors = p(t_p + M (N_b + 1)), p(t_p + M (N_b + 2)), ..., p(t_p + M (N_p - D_p - 1))

and SNR_ISI = 20 log10(p_max / sqrt(sum ISI_cursors^2)) (Equation (120D-9)). Only the post-cursors past the DFE count: the
pre-cursors and the cursors the DFE takes do not enter.

The clauses that use it, each with its own numbers (the profiles of :mod:`linkelf.profiles.tx_characterization` hold them):

- **Annex 120D** (200GAUI-4 and 400GAUI-8 chip-to-chip, 120D.3.1.7): Table 120D-8's filter (g_DC from -15 to 0 dB and g_DC2
  from -4 to 0 dB in steps of 1 dB; f_z = f_p1 = f_b / 2.5, f_p2 = 2 f_b, f_LF = f_b / 40) and N_b = 10, at the peak with no
  time offset; the limit holds at every transmit equalization setting.
- **802.3ck-2022 162.9.4.3** (Clause 162, and Clause 163 by Table 163-5): Table 162-20's filter (g_DC from -20 to 0 dB, g_DC2
  from -6 to 0 dB; f_z = f_p1 = f_b / 2.5, f_p2 = f_b, f_LF = f_b / 80) and N_b = 6; a time offset swept from -0.5 to 0.5 UI is
  added to t_p for the cursors (not for p_max), and SNR_ISI is the lowest value of the sweep; the transmit equalizer's setting,
  within the coefficient ranges of 162.9.4.1.5, is the one with the highest SNR_ISI.
- **P802.3dj D3.3 179.9.4.4** (Clause 179, and Clause 178 by Table 178-6; an unapproved draft): Table 179-24's filter, given in
  the two-zero, three-pole form of Equation (178A-16) (g_1 from -20 to 0 dB, g_2 from -6 to 0 dB; f_z1 = f_p1 = f_b / 2.5,
  f_p2 = f_b, f_z2 = f_p3 = f_b / 80): with f_z2 = f_p3 it is Equation (93A-22) with f_LF = f_b / 80; N_b = 20; the sweep and
  the setting as 162.9.4.3.

The order of the two searches, LinkElf's reading: for each filter setting, the lowest value over the time offsets; then the filter
setting with the highest of those (the filter is set for the largest SNR_ISI, and 162.9.4.3 d) defines SNR_ISI as the sweep's
lowest). The sweep moves the cursors in whole samples, 1 / M UI, both ends included.

How the filter is applied: the pulse is zero-padded (to at least twice its length and forty of the filter's slowest time
constants), multiplied in frequency by H_ctf on the grid of M f_b samples per second, and cut back to its M N_p samples: the
linear filtering of the pulse as sampled, the frequency-domain form of 93A.1.5. A cursor that the offset moves past the pulse's
last sample is zero (the fit gives no pulse beyond N_p UI).

**The statistical engine's SNR_ISI** (``SNR_ISI`` in the engine's result) is another quantity with the same name: the
equalized pulse of a whole link (channel, packages, transmit FFE, the filter and a receiver FFE chosen for the figure of merit,
not for SNR_ISI), its peak over the root-sum-square of the samples one UI apart from N_b + 1 UI after the engine's sampling
instant (not the peak) to the pulse's end, with N_b the sheet's DFE length (with floating DFE taps, from past the DFE's whole
span), the cursors weighted by the symbols' RMS sigma_X (Equation (93A-31)), and no time offset sweep. The two agree only where
those choices coincide; the validation record takes one case through both and
accounts for the difference, one choice at a time.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from scipy import fft as sfft

from linkelf.core.signal.analog.filters import rx_ctf

__all__ = ["ContinuousTimeFilter", "SnrIsi", "gain_settings", "ctf_from_baud", "ctf_response", "ctf_pulses", "isi_cursors",
           "snr_isi"]

#: the filter's slowest time constants the zero padding covers
_PAD_TIME_CONSTANTS = 40


class ContinuousTimeFilter(NamedTuple):
    """The receiver's continuous-time filter of 93A.1.4.3 with the gain settings a search may take.

    Equation (93A-22) in the two-zero, three-pole form of P802.3dj D3.3 Equation (178A-16) (:func:`ctf_response`):
    ``f_z1_hz``, the zero for g_DC = 0 (f_z of (93A-22), f_z1 of (178A-16)); ``f_z2_hz``, the low-frequency zero for g_DC2 = 0
    (f_LF; f_z2); ``f_p1_hz``, ``f_p2_hz``, the poles; ``f_p3_hz``, the low-frequency pole (f_LF; f_p3); ``g_dc_db`` and
    ``g_dc2_db``, the settings of g_DC (g_1) and g_DC2 (g_2) in dB, in the order a search takes them. A pole at ``inf`` is
    absent. Equation (93A-22) is the case ``f_z2_hz == f_p3_hz``.
    """

    f_z1_hz: float
    f_z2_hz: float
    f_p1_hz: float
    f_p2_hz: float
    f_p3_hz: float
    g_dc_db: tuple
    g_dc2_db: tuple

    @property
    def settings(self) -> tuple:
        """Every (g_DC, g_DC2) pair, g_DC2 varying fastest."""
        return tuple((float(a), float(b)) for a in self.g_dc_db for b in self.g_dc2_db)


class SnrIsi(NamedTuple):
    """SNR_ISI of a pulse (:func:`snr_isi`).

    ``snr_isi_db``: the value, at the best filter setting and the worst time offset (``inf`` when no cursor is left);
    ``p_max``, ``t_p`` (the 1-based sample of the filtered pulse's peak) and ``isi_rms`` (sqrt(sum ISI_cursors^2)) there;
    ``offset``: the worst time offset in samples (1 / M UI); ``g_dc_db``, ``g_dc2_db``: the best setting (None without a
    filter); ``by_setting``: each setting's value, the lowest over the sweep, in the order of
    :attr:`ContinuousTimeFilter.settings`; ``by_offset``: the best setting's value at each of ``offsets``; ``pulse``: the
    filtered pulse at the best setting; ``n_b``, ``samples_per_ui``.
    """

    snr_isi_db: float
    p_max: float
    t_p: int
    isi_rms: float
    offset: int
    g_dc_db: float | None
    g_dc2_db: float | None
    by_setting: np.ndarray
    by_offset: np.ndarray
    offsets: np.ndarray
    pulse: np.ndarray
    n_b: int
    samples_per_ui: int


def gain_settings(minimum_db, maximum_db, step_db) -> tuple:
    """The settings of a gain from its minimum to its maximum in steps, both ends included, as the clauses' tables give them.

    Raises
    ------
    ValueError
        A step not above 0, a maximum below the minimum, or a range that is not whole steps.

    Examples
    --------
    >>> gain_settings(-6, 0, 1)
    (-6.0, -5.0, -4.0, -3.0, -2.0, -1.0, 0.0)
    >>> gain_settings(0, 0, 1)
    (0.0,)
    """
    lo, hi, st = float(minimum_db), float(maximum_db), float(step_db)
    if not st > 0 or hi < lo:
        raise ValueError(f"a gain's settings go from its minimum up to its maximum in a positive step; not {lo}, {hi}, {st}")
    n = (hi - lo) / st
    if abs(n - round(n)) > 1e-9:
        raise ValueError(f"{lo} to {hi} dB is not a whole number of {st} dB steps")
    return tuple(round(lo + k * st, 12) + 0.0 for k in range(int(round(n)) + 1))


def ctf_from_baud(baud_hz, *, f_z1, f_z2, f_p1, f_p2, f_p3, g_dc_db, g_dc2_db) -> ContinuousTimeFilter:
    """A filter whose frequencies are given as multiples of the signaling rate, as the clauses' tables give them.

    Parameters
    ----------
    baud_hz : float
        f_b.
    f_z1, f_z2, f_p1, f_p2, f_p3 : float
        Each frequency over f_b (``inf`` for an absent pole).
    g_dc_db, g_dc2_db : (float, float, float)
        Each gain's (minimum, maximum, step) in dB (:func:`gain_settings`).

    Examples
    --------
    >>> c = ctf_from_baud(53.125e9, f_z1=1 / 2.5, f_z2=1 / 80, f_p1=1 / 2.5, f_p2=1.0, f_p3=1 / 80, g_dc_db=(-20, 0, 1),
    ...                   g_dc2_db=(-6, 0, 1))                                   # 802.3ck-2022 Table 162-20
    >>> c.f_z1_hz, c.f_p2_hz, c.f_p3_hz, len(c.settings)
    (21250000000.0, 53125000000.0, 664062500.0, 147)
    """
    fb = float(baud_hz)
    if not fb > 0:
        raise ValueError("the signaling rate is positive")
    freq = [float(x) * fb for x in (f_z1, f_z2, f_p1, f_p2, f_p3)]
    if not all(f > 0 for f in freq):
        raise ValueError("the filter's zero and pole frequencies are positive (inf for an absent pole)")
    if not (math.isfinite(freq[0]) and math.isfinite(freq[1])):
        raise ValueError("the filter's zeros are at finite frequencies")
    return ContinuousTimeFilter(*freq, gain_settings(*g_dc_db), gain_settings(*g_dc2_db))


def ctf_response(f_hz, ctf: ContinuousTimeFilter, g_dc_db, g_dc2_db) -> np.ndarray:
    """H_ctf(f) of 93A.1.4.3 at one setting of its gains: Equation (93A-22), in the form of P802.3dj D3.3 Equation (178A-16).

    H_ctf(f) = (10^(g_DC / 20) + j f / f_z1) (10^(g_DC2 / 20) + j f / f_z2) / ((1 + j f / f_p1) (1 + j f / f_p2) (1 + j f / f_p3));
    with f_z2 = f_p3 = f_LF it is Equation (93A-22) (:func:`~linkelf.core.signal.analog.filters.rx_ctf`, which this calls).

    Parameters
    ----------
    f_hz : array_like
    ctf : ContinuousTimeFilter
    g_dc_db, g_dc2_db : float
        g_DC (g_1) and g_DC2 (g_2).

    Returns
    -------
    numpy.ndarray
        Complex, the shape of ``f_hz``.

    Examples
    --------
    >>> c = ContinuousTimeFilter(21.25e9, 0.664e9, 21.25e9, 53.125e9, 0.664e9, (0.0,), (0.0,))
    >>> round(abs(complex(ctf_response(0.0, c, -6.0, -3.0))), 6), round(10 ** (-9 / 20), 6)
    (0.354813, 0.354813)
    """
    f = np.asarray(f_hz, dtype=float)
    h = rx_ctf(f, float(g_dc_db), float(g_dc2_db), ctf.f_z1_hz, ctf.f_p1_hz, ctf.f_p2_hz, ctf.f_z2_hz)
    if ctf.f_p3_hz != ctf.f_z2_hz:                       # Equation (178A-16): the low-frequency pole apart from its zero
        s = 1j * f
        h = h * (1 + s / ctf.f_z2_hz) / (1 + s / ctf.f_p3_hz)
    return h


def _check_pulse(pulse, samples_per_ui):
    p = np.asarray(pulse, dtype=float).ravel()
    m = int(samples_per_ui)
    if m != samples_per_ui or m < 1:
        raise ValueError(f"samples_per_ui is a positive integer, not {samples_per_ui!r}")
    if p.size == 0 or p.size % m:
        raise ValueError(f"the pulse is M N_p samples, a whole number of UI of {m} samples; not {p.size}")
    if not np.all(np.isfinite(p)):
        raise ValueError("the pulse has NaN or infinite samples")
    return p, m


def ctf_pulses(pulse, samples_per_ui, baud_hz, ctf: ContinuousTimeFilter, settings=None) -> np.ndarray:
    """The pulse through the filter at each setting: linear filtering of the sampled pulse, in frequency.

    The pulse is zero-padded to at least twice its length and to forty time constants of the filter's slowest pole, its
    spectrum on the grid of ``samples_per_ui * baud_hz`` samples per second multiplied by :func:`ctf_response`, and the result
    cut back to the pulse's length.

    Parameters
    ----------
    pulse : array_like
        p(k), k = 1 to M N_p.
    samples_per_ui : int
    baud_hz : float
    ctf : ContinuousTimeFilter
    settings : sequence of (float, float), optional
        (g_DC, g_DC2) pairs; None: :attr:`ContinuousTimeFilter.settings`.

    Returns
    -------
    numpy.ndarray
        Shape (settings, M N_p).

    Examples
    --------
    With g_DC = 0 and f_z1 = f_p1 the main stage is one pole at f_p2; with no f_p2 and g_DC2 = 0, the filter is a through:

    >>> c = ContinuousTimeFilter(1e10, 1e9, 1e10, np.inf, 1e9, (0.0,), (0.0,))
    >>> p = np.exp(-0.5 * ((np.arange(64) - 20) / 3.0) ** 2)
    >>> bool(np.allclose(ctf_pulses(p, 4, 25e9, c)[0], p, atol=1e-12))
    True
    """
    p, m = _check_pulse(pulse, samples_per_ui)
    fb = float(baud_hz)
    if not fb > 0:
        raise ValueError("the signaling rate is positive")
    pairs = ctf.settings if settings is None else tuple((float(a), float(b)) for a, b in settings)
    if not pairs:
        raise ValueError("no filter setting to apply")
    fs = m * fb
    slowest = min(f for f in (ctf.f_p1_hz, ctf.f_p2_hz, ctf.f_p3_hz))
    pad = int(math.ceil(_PAD_TIME_CONSTANTS * fs / (2 * math.pi * slowest)))
    n = sfft.next_fast_len(max(2 * p.size, p.size + pad), real=True)
    spec = sfft.rfft(p, n)
    f = sfft.rfftfreq(n, 1.0 / fs)
    # one setting at a time: a setting's pulse does not depend on the others asked with it, to the last bit
    return np.stack([sfft.irfft(spec * ctf_response(f, ctf, a, b), n)[: p.size] for a, b in pairs])


def _offsets(m, offset_ui):
    half = float(offset_ui)
    if not 0 <= half <= 0.5:
        raise ValueError(f"the time offset's half range is 0 to 0.5 UI, not {offset_ui}")
    k = int(math.floor(half * m + 1e-9))
    return np.arange(-k, k + 1)


def _cursor_index(n_b, n_p, d_p):
    n_b, n_p, d_p = int(n_b), int(n_p), int(d_p)
    if n_b < 0 or n_p < 1 or not 0 <= d_p < n_p:
        raise ValueError(f"N_b is at least 0, N_p at least 1 and 0 <= D_p < N_p; not N_b = {n_b}, N_p = {n_p}, D_p = {d_p}")
    j = np.arange(n_b + 1, n_p - d_p)
    if j.size == 0:
        raise ValueError(f"Equation (120D-8) has no cursor: N_b + 1 = {n_b + 1} is beyond N_p - D_p - 1 = {n_p - d_p - 1}")
    return j


def isi_cursors(pulse, samples_per_ui, n_b, n_p, d_p, *, offset=0, t_p=None) -> np.ndarray:
    """ISI_cursors of Equation (120D-8): the pulse one UI apart from N_b + 1 to N_p - D_p - 1 UI after its peak.

    p(t_p + offset + M j) for j = N_b + 1 to N_p - D_p - 1, t_p the 1-based sample of the pulse's largest value (the first on a
    tie) unless given, ``offset`` in samples (802.3ck-2022 162.9.4.3 d), P802.3dj D3.3 179.9.4.4). A sample past the pulse's end
    is 0.

    Raises
    ------
    ValueError
        As :func:`snr_isi`.

    Examples
    --------
    >>> p = np.zeros(20 * 2); p[4] = 1.0; p[4 + 2 * 7] = 0.05; p[4 + 2 * 8 + 1] = 0.02    # M = 2, N_p = 20, peak at UI 2
    >>> isi_cursors(p, 2, 6, 20, 2).tolist()                                     # j = 7 to 17
    [0.05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    >>> isi_cursors(p, 2, 6, 20, 2, offset=1)[:2].tolist()
    [0.0, 0.02]
    """
    p, m = _check_pulse(pulse, samples_per_ui)
    if p.size != m * int(n_p):
        raise ValueError(f"the pulse is M N_p = {m * int(n_p)} samples, not {p.size}")
    j = _cursor_index(n_b, n_p, d_p)
    k_p = int(np.argmax(p)) if t_p is None else int(t_p) - 1
    idx = k_p + int(offset) + m * j
    if np.any(idx < 0):
        raise ValueError("the offset moves a cursor before the pulse's first sample")
    out = np.zeros(j.size)
    inside = idx < p.size
    out[inside] = p[idx[inside]]
    return out


def snr_isi(pulse, samples_per_ui, n_p, d_p, n_b, *, baud_hz=None, ctf: ContinuousTimeFilter | None = None,
            offset_ui=0.0) -> SnrIsi:
    """SNR_ISI of a linear fit pulse: 120D.3.1.7, Equations (120D-8) and (120D-9), with a clause's filter, N_b and time offset.

    For each setting of the filter (:func:`ctf_pulses`; none without ``ctf``): p_max, the filtered pulse's largest sample, at
    t_p; for each time offset o from -``offset_ui`` to ``offset_ui`` UI in whole samples, ISI_cursors at t_p + o
    (:func:`isi_cursors`) and 20 log10(p_max / sqrt(sum ISI_cursors^2)); the setting's value is the lowest over the offsets.
    SNR_ISI is the highest value over the settings (the first such setting in their order, and the first worst offset). With
    no cursor left (every ISI cursor 0), the value is ``inf``.

    Parameters
    ----------
    pulse : array_like
        p(k), k = 1 to M N_p: the linear fit pulse of 85.8.3.3.5 at the transmit equalizer setting measured.
    samples_per_ui : int
        M.
    n_p, d_p : int
        The fit's N_p and D_p (162.9.4.1.1: 200 and 4; 179.9.4.2.1: 700 and 4; 120D.3.1.3: 200 and 2).
    n_b : int
        N_b (162.9.4.3: 6; 179.9.4.4: 20; Table 120D-8: 10).
    baud_hz : float, optional
        f_b; needed with ``ctf``.
    ctf : ContinuousTimeFilter, optional
        The filter and its settings (Table 162-20, Table 179-24, Table 120D-8); None: the pulse as it is.
    offset_ui : float, default 0
        The time offset's half range: 0.5 for 162.9.4.3 and 179.9.4.4, 0 for 120D.3.1.7.

    Returns
    -------
    SnrIsi

    Raises
    ------
    ValueError
        A pulse that is not M N_p finite samples; N_b, N_p or D_p out of range, or N_b + 1 beyond N_p - D_p - 1 (no cursor);
        an offset outside 0 to 0.5 UI; a filter without the rate; a filtered pulse whose largest sample is not positive.

    Examples
    --------
    One post-cursor of 5 % past a DFE of 6 taps, with no filter: SNR_ISI = -20 log10(0.05):

    >>> p = np.zeros(4 * 20); p[4 * 2] = 1.0; p[4 * 10] = 0.05                # M = 4, N_p = 20, D_p = 2
    >>> r = snr_isi(p, 4, 20, 2, 6, offset_ui=0.5)
    >>> round(r.snr_isi_db, 6), round(float(-20 * np.log10(0.05)), 6), r.offset
    (26.0206, 26.0206, 0)
    """
    p, m = _check_pulse(pulse, samples_per_ui)
    if p.size != m * int(n_p):
        raise ValueError(f"the pulse is M N_p = {m * int(n_p)} samples, not {p.size}")
    j = _cursor_index(n_b, n_p, d_p)
    offs = _offsets(m, offset_ui)
    if ctf is None:
        pulses, pairs = p[None, :], ((None, None),)
    else:
        if baud_hz is None:
            raise ValueError("the filter needs the signaling rate (baud_hz)")
        pairs = ctf.settings
        pulses = ctf_pulses(p, m, baud_hz, ctf, pairs)
    values = np.empty(len(pairs))
    best = None
    for a, y in enumerate(pulses):
        k_p = int(np.argmax(y))
        p_max = float(y[k_p])
        if not p_max > 0:
            raise ValueError("the filtered pulse's largest sample is not positive: no p_max for SNR_ISI")
        idx = k_p + offs[:, None] + m * j[None, :]
        cur = np.where(idx < y.size, y[np.minimum(idx, y.size - 1)], 0.0)
        rms = np.sqrt(np.sum(cur * cur, axis=1))
        with np.errstate(divide="ignore"):
            per = 20.0 * np.log10(p_max / rms)
        w = int(np.argmin(per))
        values[a] = per[w]
        if best is None or per[w] > values[best[0]]:
            best = (a, w, per, k_p, p_max, float(rms[w]))
    a, w, per, k_p, p_max, rms = best
    g1, g2 = pairs[a]
    return SnrIsi(float(values[a]), p_max, k_p + 1, rms, int(offs[w]), g1, g2, values, per, offs, pulses[a].copy(), int(n_b), m)
