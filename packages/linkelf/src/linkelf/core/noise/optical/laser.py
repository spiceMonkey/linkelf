"""Laser noise: relative intensity noise (RIN) and phase noise, and the line's coherence time.

The laser's field stream (:mod:`linkelf.core.signal.optical.laser`) draws both. Each is a number or a profile:

- **RIN**: a flat level in dB/Hz; a pair ``(f_hz, dB/Hz)``, read as a :class:`RinProfile` of the same points (rule
  3), its first segment straight against frequency where it starts at 0 Hz, and held beyond its ends; a callable ``f_hz -> dB/Hz``; or a :class:`RinProfile`, the RIN spectrum type: one-sided, in dB/Hz (the same
  number as dBc/Hz), straight lines in dB against log frequency between its points, so that a relaxation-oscillation peak given by
  a few points keeps its shape, held flat beyond its ends, with its integrated RIN over a band in closed form. A table that ends
  inside a run's band (0 to f_s / 2) is held flat beyond its end there, and the run says how much of the RIN's variance comes from
  that held part when it is more than a tenth of it, above its last point or below its first (:func:`rin_table_note`,
  :class:`RinTableRangeWarning`). The time domain's shaper samples the density at k f_s / n_fft, so it resolves nothing below
  f_s / n_fft (24 MHz at 100 GHz with n_fft = 4096): the density there is its value at 0 Hz, over the first half bin.
- **Phase noise**: a linewidth Delta_nu (white frequency noise of Delta_nu / pi Hz^2/Hz, a Wiener phase), or a
  :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier, the PLL's class, built from a linewidth or
  from a frequency-noise spectrum and extended beyond its points as white frequency noise (``beyond="white_fm"``). The phase's
  change over a delay, which an echo or a self-heterodyne reads, is :func:`phase_noise_variance_rad2` for either. The time
  domain draws a profile's frequency noise from f_min (f_s / 2^24 by default) to f_s / 2 and leaves out what lies below f_min,
  and a run says so when that part holds more than a tenth of the phase's change over the line's coherence delay, the delay over
  which that change reaches 1 rad^2 (:func:`frequency_noise_band_note`, :class:`FrequencyNoiseBandWarning`); a profile's table
  that ends inside the band, held as white frequency noise above its last point, or that starts above f_min, held white below its
  first, is reported as a RIN table is (:func:`frequency_noise_table_note`, :class:`FrequencyNoiseTableRangeWarning`).

The RIN and the phase noise are drawn independently: a semiconductor laser's two are correlated through its
linewidth enhancement factor, which is not modelled.

**A RIN from a RIN_xOMA figure**. A standard's RIN_xOMA is measured with a stated optical return loss (IEEE Std
802.3-2022 52.9.6 and its counterparts), so it already holds the intensity noise that reflected light makes. Taken as a laser's own
RIN on a link that also reflects light (a :class:`~linkelf.blocks.optical.Reflections` block: multipath interference or an echo),
that noise is counted twice. A profile marks a RIN as taken from a RIN_xOMA figure in its parameter's source, which names the figure
(``RIN_xOMA``, or the figure's own spelling such as ``RIN15OMA`` or ``RIN17.1OMA``; :func:`rin_from_xoma`), and
:func:`~linkelf.system.config.configure` warns where such a RIN meets a reflection (:class:`RinDoubleCountWarning`). Both are
applied: the warning says only that, if the reflection is the one the figure was measured with, it is counted twice.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from scipy import integrate

from linkelf.core.noise.phase_noise import SHARE_REPORTED, PhaseNoiseProfile, _float_tuple, _power_integral, _read_table
from linkelf.core.noise.streams import _MR_LOWEST, _MR_RUN_UI
from linkelf.warn import LinkElfWarning, TableRangeWarning

__all__ = ["coherence_time_s", "phase_noise_variance_rad2", "rin_variance", "rin_density_per_hz", "rin_from_xoma",
           "RinDoubleCountWarning", "RinProfile", "rin_table_note", "RinTableRangeWarning", "frequency_noise_table_note",
           "frequency_noise_band_note", "FrequencyNoiseTableRangeWarning", "FrequencyNoiseBandWarning"]

#: points per decade of a laser's frequency-noise table for the time domain's stream (between them the stream is linear)
_FM_POINTS_PER_DECADE = 100
#: the delay's multiples above which the phase-change integral takes sin^2 as its mean, 1/2
_PHASE_TAIL_PERIODS = 2000.0


class RinTableRangeWarning(TableRangeWarning):
    """A laser's RIN table (a pair or a :class:`RinProfile`) is held flat beyond its ends inside the run's band, 0 to f_s / 2, and that
    held part, above its last point or below its first, holds more than a tenth of the RIN's variance over the band: the warning says
    how much."""


class FrequencyNoiseTableRangeWarning(TableRangeWarning):
    """A laser's phase-noise profile, drawn as its frequency noise, is held as white frequency noise beyond its points
    inside the band the run draws, and that held part holds more than a tenth: above its last point, of the frequency noise's
    variance over the band; below its first, where that lies above the lowest frequency drawn, of the phase's change over the line's
    coherence delay (:func:`frequency_noise_table_note`)."""


class FrequencyNoiseBandWarning(LinkElfWarning):
    """A laser's phase-noise profile whose frequency noise below the lowest frequency the run draws, f_min, holds more than a tenth of
    the phase's change over the line's coherence delay: the run leaves that part out (:func:`frequency_noise_band_note`)."""

#: a source that names a RIN_xOMA figure: RIN_xOMA, RINxOMA or a figure's own spelling (RIN15OMA, RIN17.1OMA, RIN21.4OMA)
_XOMA = re.compile(r"\bRIN_?(x|\d+(\.\d+)?)OMA\b", re.IGNORECASE)


class RinDoubleCountWarning(LinkElfWarning):
    """A laser's RIN taken from a RIN_xOMA figure, beside a reflection of the light: the reflection's noise may be counted twice.

    A RIN_xOMA figure is measured with a stated optical return loss, so it holds reflection-induced intensity noise; a link that
    also reflects the light (a :class:`~linkelf.blocks.optical.Reflections` block) adds that noise again. Raised by
    :func:`~linkelf.system.config.configure`, naming the parameter and the reflection blocks. A warning only: both are applied.
    """


def rin_from_xoma(source: str) -> bool:
    """Whether a profile parameter's source marks its RIN as taken from a RIN_xOMA figure.

    Parameters
    ----------
    source : str
        The parameter's source (:attr:`linkelf.profiles.base.Parameter.source`).

    Returns
    -------
    bool
        True when the source names a RIN_xOMA figure: ``RIN_xOMA``, ``RINxOMA``, or a figure's spelling with its return loss,
        ``RIN15OMA``, ``RIN17.1OMA`` (any case).

    Examples
    --------
    >>> rin_from_xoma("Table 180-7's RIN17.1OMA, taken as the laser's RIN"), rin_from_xoma("RIN_xOMA of the clause")
    (True, True)
    >>> rin_from_xoma("a DFB laser's RIN"), rin_from_xoma("")
    (False, False)
    """
    return bool(_XOMA.search(str(source or "")))


def coherence_time_s(linewidth_hz):
    """Coherence time of a Lorentzian line, tau_c = 1 / (pi Delta_nu).

    Parameters
    ----------
    linewidth_hz : array_like
        Full width at half maximum Delta_nu in Hz, more than 0.

    Returns
    -------
    numpy.ndarray or float
        tau_c in s.

    Notes
    -----
    Definitions differ by factors of 2 and pi between texts; this one is the time at which the phase
    variance 2 pi Delta_nu tau reaches 2, and the field's autocorrelation exp(-pi Delta_nu |tau|) falls to 1/e.

    Examples
    --------
    >>> round(float(coherence_time_s(1e6)) * 1e9, 2)                  # ns
    318.31
    """
    lw = np.asarray(linewidth_hz, dtype=float)
    if np.any(lw <= 0):
        raise ValueError("linewidth_hz must be more than 0")
    return 1.0 / (np.pi * lw)


def phase_noise_variance_rad2(linewidth_hz, tau_s, *, f_lo_hz=0.0, f_hi_hz=math.inf):
    """Variance of the laser phase's change over a time tau: 2 pi Delta_nu |tau| for a linewidth (Wiener phase), or the
    integral of a profile's S_phi(f) 4 sin^2(pi f tau) over a band.

    Parameters
    ----------
    linewidth_hz : array_like or PhaseNoiseProfile
        A Lorentzian full width at half maximum in Hz; or a laser's phase-noise profile
        (:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`).
    tau_s : array_like
        Time difference in s.
    f_lo_hz, f_hi_hz : float, default 0 and inf, keyword only
        A profile's band. The change over tau passes each offset f with |1 - exp(-j 2 pi f tau)|^2 = 4 sin^2(pi f tau), so white
        frequency noise from 0 Hz gives 2 pi Delta_nu |tau| (S_phi = Delta_nu / (pi f^2)); a 1/f frequency noise (flicker) gives a
        variance that grows as the band reaches down, as log(1 / (f_lo tau)), for as far down as the flicker goes. A laser's
        profile (``beyond="white_fm"``) holds its frequency noise white below its first point, so its variance from 0 Hz is
        finite, and it depends on where that point sits; a profile whose frequency noise is not finite at 0 Hz
        (``beyond="flicker_fm"``) is refused from 0 Hz. A run draws its frequency noise over its own band, from f_min
        (:func:`~linkelf.core.signal.optical.laser.cw_laser_new`), so its figure is the one over that band. A linewidth ignores
        the band: its variance is the whole of it.

    Returns
    -------
    numpy.ndarray or float
        Variance in rad^2.

    Raises
    ------
    ValueError
        A profile's band that is not 0 <= f_lo < f_hi, or one from 0 Hz over a profile whose frequency noise is not finite there.

    Notes
    -----
    For a profile the integral is taken by Simpson's rule, in log frequency (400 points per decade) below 1 / tau and on 64 points
    per period of sin^2 above it up to 2,000 / tau, each segment of the profile apart, and with sin^2 at its mean, 1/2, beyond
    (that tail in closed form, :meth:`PhaseNoiseProfile.rms <linkelf.core.noise.phase_noise.PhaseNoiseProfile.rms>`); a white
    profile from 0 Hz gives 2 pi Delta_nu tau within 1e-8.

    Examples
    --------
    >>> round(float(phase_noise_variance_rad2(1e6, 1e-9)), 9)
    0.006283185
    >>> p = PhaseNoiseProfile.from_linewidth(1e6, 228.85e12)
    >>> round(float(phase_noise_variance_rad2(p, 1e-9)) / (2 * np.pi * 1e6 * 1e-9), 6)
    1.0
    """
    if isinstance(linewidth_hz, PhaseNoiseProfile):
        taus = np.abs(np.asarray(tau_s, dtype=float))
        out = np.array([_phase_change_variance(linewidth_hz, float(t), float(f_lo_hz), float(f_hi_hz)) for t in taus.ravel()])
        return out.reshape(taus.shape) if taus.ndim else float(out[0])
    return 2.0 * np.pi * np.asarray(linewidth_hz, dtype=float) * np.abs(np.asarray(tau_s, dtype=float))


def _phase_change_variance(p: PhaseNoiseProfile, tau: float, lo: float, hi: float) -> float:
    """The integral of S_phi(f) 4 sin^2(pi f tau) over [lo, hi] (:func:`phase_noise_variance_rad2`)."""
    if not (0.0 <= lo < hi) or math.isnan(hi):
        raise ValueError(f"a band is 0 <= f_lo < f_hi, not {lo!r} to {hi!r}")
    if tau == 0.0:
        return 0.0
    top = _PHASE_TAIL_PERIODS / tau
    total = 0.0
    if lo == 0.0:
        s0 = float(p.frequency_noise(0.0))
        if not math.isfinite(s0):
            raise ValueError("the profile's frequency noise is not finite at 0 Hz (it rises as 1/f or faster below its first "
                             "point), so the phase's change over a delay has no finite variance from 0 Hz: give f_lo above 0")
        eps = min(1e-9 / tau, hi)
        total += 4.0 * math.pi**2 * tau**2 * s0 * eps         # sin^2(pi f tau) = (pi f tau)^2 there, S_phi f^2 = S_nu
        lo = eps
    knee = min(1.0 / tau, hi)
    edges = [lo, *[x for x in p.offsets_hz if lo < x < knee], knee]                 # the profile's corners on segment ends
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:                                                                    # Simpson's rule in log f, 400 per decade
            u = np.linspace(math.log(a), math.log(b), 2 * max(1, int(math.ceil(200 * math.log10(b / a)))) + 1)
            f = np.exp(u)
            total += float(integrate.simpson(p.s_phi(f) * 4.0 * np.sin(np.pi * f * tau) ** 2 * f, x=u))
    mid = min(top, hi)
    a = max(lo, knee)
    if a < mid:                                                                      # Simpson's rule, 64 points a period
        edges = [a, *[x for x in p.offsets_hz if a < x < mid], mid]
        for a, b in zip(edges[:-1], edges[1:]):
            f = np.linspace(a, b, 2 * max(1, int(math.ceil(32 * (b - a) * tau))) + 1)
            total += float(integrate.simpson(p.s_phi(f) * 4.0 * np.sin(np.pi * f * tau) ** 2, x=f))
    if hi > top:
        total += 2.0 * p.rms(max(lo, top), hi, "rad") ** 2
    return total


# ------------------------------------------------------------------ RIN: a number, a pair, a callable or a profile

@dataclass(frozen=True)
class RinProfile:
    """A laser's relative intensity noise against frequency: one-sided, in dB/Hz.

    The RIN is the one-sided density of n = delta P / P_0, in 1/Hz, quoted as 10 log10 of it (dB/Hz, the same number as dBc/Hz);
    its integral over a band is the integrated RIN, the variance of n there (RP Photonics Encyclopedia, "Relative intensity noise").
    Between the points the level runs in straight lines in dB against log frequency, as a phase-noise profile's does
    (:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`), so each segment is a power law whose integral has a closed form and
    a relaxation-oscillation peak given by a few points keeps its shape. Beyond its first and last points the level is held flat. A
    laser takes it as its ``rin_db_per_hz`` (:class:`~linkelf.blocks.optical.CwLaser`, :class:`~linkelf.blocks.optical.Eml`,
    :func:`~linkelf.core.signal.optical.laser.cw_laser_new`), beside a flat number, a pair ``(f_hz, dB/Hz)`` and a callable; a pair
    keeps its own linear interpolation, so a result given by one does not move. The time domain's shaper samples it at k f_s / n_fft
    and resolves nothing below f_s / n_fft (module notes).

    Parameters
    ----------
    f_hz : sequence of float
        The points' frequencies, positive and increasing. Below the first the first level holds.
    rin_db_per_hz : sequence of float
        The RIN at each point, dB/Hz, one-sided.
    source : str, default ""
        Where the profile came from, free text.

    Raises
    ------
    ValueError
        No point, frequencies that are not positive, finite and strictly increasing, levels that are not finite, or a different
        number of levels and frequencies.

    Examples
    --------
    A relaxation-oscillation peak of 15 dB at 15 GHz on a -155 dB/Hz floor:

    >>> r = RinProfile.from_points([(1e9, -155.0), (15e9, -140.0), (50e9, -160.0)])
    >>> r.rin_db([1e6, 15e9, 1e12]).tolist()                       # held flat below and above
    [-155.0, -140.0, -160.0]
    >>> round(float(r.rin_db(np.sqrt(1e9 * 15e9))), 9)            # half-way in log frequency, half-way in dB
    -147.5
    """

    f_hz: tuple
    rin_db_per_hz: tuple
    source: str = ""
    _f: np.ndarray = field(init=False, repr=False, compare=False)
    _s: np.ndarray = field(init=False, repr=False, compare=False)
    _alpha: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        f, lv = _float_tuple(self.f_hz), _float_tuple(self.rin_db_per_hz)
        if not f:
            raise ValueError("a RIN profile needs at least one point")
        if len(f) != len(lv):
            raise ValueError(f"{len(f)} frequencies and {len(lv)} levels: give one level per frequency")
        if not all(math.isfinite(v) and v > 0 for v in f):
            raise ValueError("a RIN profile's frequencies are positive and finite (below the first the first level holds), not "
                             f"{[v for v in f if not (math.isfinite(v) and v > 0)]}")
        if any(b <= a for a, b in zip(f, f[1:])):
            raise ValueError("frequencies must increase strictly: sort the points and give each frequency once")
        if not all(math.isfinite(v) for v in lv):
            raise ValueError("levels are finite, in dB/Hz")
        object.__setattr__(self, "f_hz", f)
        object.__setattr__(self, "rin_db_per_hz", lv)
        object.__setattr__(self, "source", str(self.source))
        fa, la = np.asarray(f), np.asarray(lv)
        object.__setattr__(self, "_f", fa)
        object.__setattr__(self, "_s", 10.0 ** (la / 10.0))
        object.__setattr__(self, "_alpha", np.diff(la) / (10.0 * np.diff(np.log10(fa))) if fa.size > 1 else np.zeros(0))

    @classmethod
    def from_points(cls, points, *, source="anchor points") -> "RinProfile":
        """A RIN profile from points ``(f_hz, dB/Hz)``, in any order.

        Raises
        ------
        ValueError
            A point that is not a pair, two points at one frequency, or anything :class:`RinProfile` refuses.

        Examples
        --------
        >>> RinProfile.from_points([(20e9, -150.0), (1e9, -155.0)]).f_hz
        (1000000000.0, 20000000000.0)
        """
        rows = [tuple(p) for p in points]
        if any(len(r) != 2 for r in rows):
            raise ValueError("a RIN point is (f_hz, dB/Hz)")
        rows = sorted((float(a), float(b)) for a, b in rows)
        if any(b[0] == a[0] for a, b in zip(rows, rows[1:])):
            raise ValueError("two RIN points at one frequency")
        return cls(tuple(r[0] for r in rows), tuple(r[1] for r in rows), source=source)

    @classmethod
    def from_file(cls, path, *, source=None) -> "RinProfile":
        """A RIN profile from a two-column table: frequency in Hz, then RIN in dB/Hz.

        A text file (columns separated by commas, semicolons, tabs or spaces; comments and a header skipped, as
        :meth:`PhaseNoiseProfile.from_file <linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_file>` reads one) or a ``.json``
        file (a list of pairs, or an object with one under ``"points"``). Rows are sorted by frequency.

        Parameters
        ----------
        path : str or path-like
        source : str, optional
            Default: the file's name.

        Returns
        -------
        RinProfile

        Raises
        ------
        ValueError
            No rows, a row that is not two numbers, a value that is not finite, a frequency that is not positive, or two rows at
            one frequency.

        Examples
        --------
        >>> import tempfile, os, json
        >>> d = tempfile.mkdtemp()
        >>> with open(os.path.join(d, "rin.csv"), "w") as fh:
        ...     _ = fh.write("f (Hz), RIN (dB/Hz)\\n1e9, -155\\n15e9, -140\\n")
        >>> with open(os.path.join(d, "rin.json"), "w") as fh:
        ...     json.dump({"points": [[15e9, -140], [1e9, -155]]}, fh)
        >>> a, b = RinProfile.from_file(os.path.join(d, "rin.csv")), RinProfile.from_file(os.path.join(d, "rin.json"))
        >>> (a.f_hz, a.rin_db_per_hz) == (b.f_hz, b.rin_db_per_hz), a.source
        (True, 'file rin.csv')
        """
        rows = _read_table(path, first="frequency", rule="frequencies are positive (below the first the first level holds)")
        from pathlib import Path

        return cls(tuple(r[0] for r in rows), tuple(r[1] for r in rows),
                   source=f"file {Path(path).name}" if source is None else source)

    @property
    def covers_hz(self) -> tuple:
        """``(first, last)``: the frequencies the points cover; beyond them the level is held flat."""
        return (self.f_hz[0], self.f_hz[-1])

    def rin_db(self, f_hz) -> np.ndarray:
        """The RIN in dB/Hz: straight lines in dB against log frequency between the points, held flat beyond them.

        Parameters
        ----------
        f_hz : array_like
            Frequencies, 0 or above (0 takes the first level).

        Raises
        ------
        ValueError
            A negative frequency.
        """
        f = np.asarray(f_hz, dtype=float)
        if np.any(f < 0) or np.any(np.isnan(f)):
            raise ValueError("frequencies are 0 or positive")
        with np.errstate(divide="ignore"):
            return np.interp(np.log10(f), np.log10(self._f), np.asarray(self.rin_db_per_hz))

    def density(self, f_hz) -> np.ndarray:
        """The one-sided RIN density in 1/Hz, 10^(RIN / 10).

        Examples
        --------
        >>> RinProfile.from_points([(1e9, -140.0)]).density([0.0, 1e12]).tolist()
        [1e-14, 1e-14]
        """
        return 10.0 ** (self.rin_db(f_hz) / 10.0)

    def _pieces(self) -> list:
        f, s = self._f, self._s
        out = [(0.0, float(f[0]), float(f[0]), float(s[0]), 0.0)]
        out += [(float(f[i]), float(f[i + 1]), float(f[i]), float(s[i]), float(self._alpha[i])) for i in range(f.size - 1)]
        out.append((float(f[-1]), math.inf, float(f[-1]), float(s[-1]), 0.0))
        return out

    def _integral(self, f_lo, f_hi, *, beyond_only=False) -> float:
        lo, hi = float(f_lo), float(f_hi)
        if not (0 <= lo < hi) or math.isnan(hi):
            raise ValueError(f"a band is 0 <= f_lo < f_hi, not {f_lo!r} to {f_hi!r}")
        if math.isinf(hi):
            raise ValueError("the RIN is held flat above its last point, with no end: give a finite f_hi")
        pieces = self._pieces()
        if beyond_only:
            pieces = [pieces[0], pieces[-1]]
        return float(sum(_power_integral(s, fr, a, max(lo, a_), min(hi, b_)) for a_, b_, fr, s, a in pieces))

    def variance(self, f_lo, f_hi) -> float:
        """The integrated RIN over a band: the integral of the one-sided density from ``f_lo`` to ``f_hi``, in closed form, the
        variance of n = delta P / P_0 there.

        Each segment is a power law s_i (f / f_i)^a_i, a_i = (L_(i+1) - L_i) / (10 log10(f_(i+1) / f_i)), whose integral is
        s_i f_i ((f_b / f_i)^(a + 1) - (f_a / f_i)^(a + 1)) / (a + 1) (s_i f_i ln(f_b / f_a) at a = -1), and the flat ends their
        level times their share of the band.

        Raises
        ------
        ValueError
            A band that is not 0 <= f_lo < f_hi, or an infinite f_hi.

        Examples
        --------
        >>> round(RinProfile.from_points([(1e9, -140.0)]).variance(0.0, 50e9), 12)     # 1e-14 / Hz * 50 GHz
        0.0005
        """
        return self._integral(f_lo, f_hi)

    def integrated_db(self, f_lo, f_hi) -> float:
        """The integrated RIN over a band in dB, 10 log10 of :meth:`variance`, as a data sheet quotes it.

        Examples
        --------
        >>> round(RinProfile.from_points([(1e9, -140.0)]).integrated_db(0.0, 10e9), 6)
        -40.0
        """
        return 10.0 * math.log10(self.variance(f_lo, f_hi))

    def share_beyond(self, f_lo, f_hi) -> float:
        """The share of the integrated RIN over a band that comes from beyond the first and last points, where the level is held.

        Examples
        --------
        >>> round(RinProfile.from_points([(1e9, -140.0), (10e9, -140.0)]).share_beyond(0.0, 20e9), 12)
        0.55
        """
        total = self._integral(f_lo, f_hi)
        return self._integral(f_lo, f_hi, beyond_only=True) / total if total > 0 else 0.0


def _db_on_log_f(f_hz, f_tab, db_tab) -> np.ndarray:
    """A table in dB straight against log frequency, held beyond its ends (rule 3), as a :class:`RinProfile` reads its
    points. A first point at 0 Hz has no logarithm, so up to the second point the table is straight against frequency."""
    f_tab, db_tab = np.atleast_1d(f_tab), np.atleast_1d(db_tab)
    if f_tab[0] > 0:
        return np.interp(np.log10(np.maximum(f_hz, f_tab[0])), np.log10(f_tab), db_tab)
    if f_tab.size < 3:
        return np.interp(f_hz, f_tab, db_tab)
    rest = np.interp(np.log10(np.maximum(f_hz, f_tab[1])), np.log10(f_tab[1:]), db_tab[1:])
    return np.where(f_hz < f_tab[1], np.interp(f_hz, f_tab[:2], db_tab[:2]), rest)


def _rin_psd(rin_db_per_hz, f_hz):
    """One-sided RIN density in 1/Hz on ``f_hz`` from a dB/Hz spec: a pair (f, dB/Hz), a callable or a :class:`RinProfile`."""
    if isinstance(rin_db_per_hz, RinProfile):
        return rin_db_per_hz.density(np.asarray(f_hz, dtype=float))
    if callable(rin_db_per_hz):
        db = np.asarray(rin_db_per_hz(f_hz), dtype=float)
    else:
        f_tab, db_tab = (np.asarray(a, dtype=float) for a in rin_db_per_hz)
        db = _db_on_log_f(np.asarray(f_hz, dtype=float), f_tab, db_tab)
    return 10.0 ** (np.broadcast_to(db, np.shape(f_hz)) / 10.0)


def rin_variance(rin_db_per_hz, fs_hz, *, n_fft=4096):
    """Variance of the relative intensity noise n(t) at a sample rate: the RIN integrated from 0 to fs / 2.

    Parameters
    ----------
    rin_db_per_hz : float, (array_like, array_like), callable or RinProfile
        A flat RIN in dB/Hz (one-sided); or a pair ``(f_hz, rin_db_per_hz)``, straight in dB against
        log frequency and held beyond its ends; or a callable ``f_hz -> dB/Hz``; or a :class:`RinProfile` (log-frequency interpolation).
    fs_hz : float
        Sample rate in Hz.
    n_fft : int, default 4096
        Frequency grid of a shaped RIN (k fs / n_fft), as in :func:`~linkelf.core.signal.optical.laser.cw_laser_field`.

    Returns
    -------
    float
        Variance of n (dimensionless), so that the power's variance is P_0^2 times it. A shaped RIN's is the trapezoid on the
        grid, the variance the time domain's stream realizes; a :class:`RinProfile`'s closed form is
        :meth:`RinProfile.variance` from 0 to fs / 2.

    Examples
    --------
    >>> round(rin_variance(-140.0, 100e9), 12)                        # 1e-14 / Hz * 50 GHz
    0.0005
    """
    if np.isscalar(rin_db_per_hz):
        return 10.0 ** (float(rin_db_per_hz) / 10.0) * float(fs_hz) / 2.0
    f = np.arange(int(n_fft) // 2 + 1) * float(fs_hz) / int(n_fft)
    return float(np.trapezoid(_rin_psd(rin_db_per_hz, f), f))


def rin_density_per_hz(rin_db_per_hz, f_hz) -> np.ndarray:
    """The one-sided RIN density in 1/Hz on ``f_hz``: a flat level, a table, a callable or a :class:`RinProfile`, as the laser
    takes it.

    A photocurrent R P (1 + n) carries the noise current density R^2 P^2 times this, at the power P of the moment: what the
    statistical engine gives each symbol pattern.

    Parameters
    ----------
    rin_db_per_hz : float, (array_like, array_like), callable or RinProfile
        As :func:`rin_variance`.
    f_hz : array_like

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> rin_density_per_hz(-140.0, [0.0, 1e9]).tolist()
    [1e-14, 1e-14]
    """
    f = np.asarray(f_hz, dtype=float)
    if np.isscalar(rin_db_per_hz):
        return np.full(f.shape, 10.0 ** (float(rin_db_per_hz) / 10.0))
    return _rin_psd(rin_db_per_hz, f)


def _table_ends(rin_db_per_hz):
    """A RIN table's first and last frequencies and its levels there, ``(f0, l0, f1, l1)``: None for a number or a callable."""
    if rin_db_per_hz is None or np.isscalar(rin_db_per_hz) or (callable(rin_db_per_hz) and not isinstance(rin_db_per_hz, RinProfile)):
        return None
    if isinstance(rin_db_per_hz, RinProfile):
        f, lv = rin_db_per_hz.f_hz, rin_db_per_hz.rin_db_per_hz
    else:
        f, lv = (np.atleast_1d(np.asarray(a, dtype=float)) for a in rin_db_per_hz)
    return float(f[0]), float(lv[0]), float(f[-1]), float(lv[-1])


def _check_rin(rin_db_per_hz, who: str = "the laser") -> None:
    """A laser's RIN as it is taken: None, a level, a pair ``(f_hz, dB/Hz)`` of two arrays of one length whose frequencies increase,
    a callable or a :class:`RinProfile`. A string is refused, a numeric one too: a profile's named RIN spectrum is read
    by :func:`linkelf.profiles.laser_noise.rin_setting`."""
    if isinstance(rin_db_per_hz, (str, bytes, bool)):
        raise ValueError(f"{who}: rin_db_per_hz is a level in dB/Hz, a pair (f_hz, dB/Hz), a callable or a RinProfile, not "
                         f"{rin_db_per_hz!r} (a string, even one that reads as a number, is refused; a profile's named RIN spectrum "
                         "is read by linkelf.profiles.laser_noise.rin_setting)")
    if rin_db_per_hz is None or np.isscalar(rin_db_per_hz) or callable(rin_db_per_hz) or isinstance(rin_db_per_hz, RinProfile):
        return
    try:
        f, db = (np.asarray(a, dtype=float) for a in rin_db_per_hz)
    except (TypeError, ValueError):
        raise ValueError(f"{who}: rin_db_per_hz is a level in dB/Hz, a pair (f_hz, dB/Hz), a callable or a RinProfile, not "
                         f"{type(rin_db_per_hz).__name__}") from None
    if f.ndim != 1 or f.shape != db.shape or f.size < 1:
        raise ValueError(f"{who}: a RIN pair is (f_hz, dB/Hz), two arrays of one length")
    if np.any(np.diff(f) <= 0) or np.any(f < 0) or not np.all(np.isfinite(f)):
        raise ValueError(f"{who}: a RIN pair's frequencies are 0 or above, finite, and increase strictly, as its interpolation takes "
                         f"them, not {f.tolist()}")


def rin_table_note(rin_db_per_hz, fs_hz, *, n_fft=4096) -> str | None:
    """The warning for a RIN table held flat beyond its ends inside a run's band (0 to fs / 2) where that held part holds more than
    :data:`~linkelf.core.noise.phase_noise.SHARE_REPORTED` (a tenth) of the RIN's variance over the band, as a clock's spectrum is
    reported; None otherwise, and for a number or a callable.

    The held parts are the one above the last point, where the table ends inside the band, and the one below the first point, from
    0 Hz. The note says where the table ends or starts, the level it holds, and the share of the RIN's variance each held part gives
    (one under 0.1 % is not named). The variance is the one the time domain's stream realizes (:func:`rin_variance` on its grid).

    Parameters
    ----------
    rin_db_per_hz : float, pair, callable or RinProfile
    fs_hz : float
    n_fft : int, default 4096

    Returns
    -------
    str or None

    Examples
    --------
    >>> note = rin_table_note(RinProfile.from_points([(1e9, -150.0), (20e9, -150.0)]), 100e9)
    >>> print(note.split(": ")[0])
    its RIN table ends at 20 GHz, inside the run's band (0 to 50 GHz), and is held flat at -150 dB/Hz above it
    >>> print(note.split(": ")[1].split(";")[0])
    60.0% of the RIN's variance over the band comes from that held part (and 2.0% from below its first point at 1 GHz, held at -150 dB/Hz)
    >>> print(rin_table_note(RinProfile.from_points([(10e9, -140.0), (60e9, -160.0)]), 100e9).split(";")[0])
    its RIN table starts at 10 GHz, inside the run's band (0 to 50 GHz), and is held flat at -140 dB/Hz below it: 63.1% of the RIN's variance over the band comes from that held part
    >>> rin_table_note(-150.0, 100e9) is None, rin_table_note(RinProfile.from_points([(1e9, -150.0), (48e9, -150.0)]), 100e9) is None
    (True, True)
    """
    ends = _table_ends(rin_db_per_hz)
    if ends is None:
        return None
    f0, l0, f1, l1 = ends
    nyq = float(fs_hz) / 2.0
    total = rin_variance(rin_db_per_hz, fs_hz, n_fft=n_fft)
    if not total > 0:
        return None
    above = 10.0 ** (l1 / 10.0) * max(nyq - f1, 0.0) / total
    below = 10.0 ** (l0 / 10.0) * min(f0, nyq) / total
    if max(above, below) <= SHARE_REPORTED:
        return None
    band = f"inside the run's band (0 to {nyq / 1e9:.4g} GHz)"
    if f1 < nyq and above >= 1e-3:
        text = (f"its RIN table ends at {f1 / 1e9:.4g} GHz, {band}, and is held flat at {l1:.4g} dB/Hz above it: {above:.1%} of the "
                "RIN's variance over the band comes from that held part")
        if below >= 1e-3:
            text += f" (and {below:.1%} from below its first point at {f0 / 1e9:.4g} GHz, held at {l0:.4g} dB/Hz)"
    else:
        text = (f"its RIN table starts at {f0 / 1e9:.4g} GHz, {band}, and is held flat at {l0:.4g} dB/Hz below it: {below:.1%} of the "
                "RIN's variance over the band comes from that held part")
    return text + "; give the table over 0 to f_s / 2, or a RIN profile whose end points say what lies beyond"


# ------------------------------------------------------------------ a laser's phase-noise profile in the time domain

def _check_laser_profile(profile, who: str = "the laser") -> PhaseNoiseProfile:
    """A laser's phase-noise profile, checked: a :class:`PhaseNoiseProfile` extended as white frequency noise, with no spurs."""
    if not isinstance(profile, PhaseNoiseProfile):
        raise ValueError(f"{who}: phase_noise is a PhaseNoiseProfile (from_linewidth, from_frequency_noise), not "
                         f"{type(profile).__name__}")
    if profile.beyond != "white_fm":
        raise ValueError(f"{who}: a laser's phase-noise profile extends beyond its points as white frequency noise "
                         f"(beyond='white_fm', L falling 20 dB per decade), not {profile.beyond!r}: a flat L below its first point "
                         "would drop the low-frequency frequency noise that a ring or an echo turns into intensity noise. Build it "
                         "with PhaseNoiseProfile.from_linewidth or from_frequency_noise, or give beyond='white_fm'")
    if profile.spurs:
        raise ValueError(f"{who}: a laser's phase-noise profile carries no spurs (a laser's field takes its noise only); give "
                         "the profile without them")
    return profile


def _f_min(fs_hz: float, f_min_hz) -> float:
    """The lowest frequency the time domain draws a profile's frequency noise from: ``f_min_hz``, or f_s / 2^24 by default (the
    multirate stream's, :func:`~linkelf.core.noise.streams.multirate_noise_new`)."""
    return float(fs_hz) / _MR_RUN_UI if f_min_hz is None else float(f_min_hz)


def _frequency_noise_variance(p: PhaseNoiseProfile, f_lo: float, f_hi: float) -> float:
    """The integral of S_nu = f^2 S_phi from ``f_lo`` to ``f_hi`` in Hz^2, in closed form: each piece of S_phi a power law
    s (f / f_r)^a, so S_nu's is s f_r^2 (f / f_r)^(a + 2)."""
    return float(sum(_power_integral(s * fr * fr, fr, al + 2.0, max(f_lo, lo), min(f_hi, hi)) for lo, hi, fr, s, al in p._pieces()))


@lru_cache(maxsize=64)
def _coherence_delay_s(p: PhaseNoiseProfile) -> float:
    """The delay over which a laser profile's phase change, from 0 Hz, reaches 1 rad^2 (:func:`phase_noise_variance_rad2`): 1 /
    (2 pi Delta_nu) for a linewidth. Found by bisection in log delay to 1 %, between 1 fs and 1,000 s; kept for the profile, which
    is frozen."""
    lo, hi = 1e-15, 1e3

    def var(t):
        return _phase_change_variance(p, t, 0.0, math.inf)

    if var(hi) < 1.0:
        return hi
    if var(lo) >= 1.0:
        return lo
    while hi / lo > 1.01:
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if var(mid) < 1.0 else (lo, mid)
    return math.sqrt(lo * hi)


def _delay_words(tau: float, given: bool) -> str:
    return f"{tau * 1e9:.4g} ns" + ("" if given else ", the line's coherence delay (where that change reaches 1 rad^2)")


def frequency_noise_band_note(profile: PhaseNoiseProfile, fs_hz, *, f_min_hz=None, delay_s=None) -> str | None:
    """The warning for a laser profile whose frequency noise below the lowest frequency the time domain draws, f_min, holds more than
    :data:`~linkelf.core.noise.phase_noise.SHARE_REPORTED` (a tenth) of the phase's change over a delay; None otherwise, and for a
    profile that is white frequency noise at every offset, which a run draws exactly as a Wiener phase.

    The share is the integral of S_phi 4 sin^2(pi f tau) from 0 to f_min over that from 0 to f_s / 2
    (:func:`phase_noise_variance_rad2`); the stream's one-octave taper below f_min (:func:`~linkelf.core.noise.streams.multirate_noise_new`)
    draws a little of it. The delay is ``delay_s``, an echo's, where the caller knows it; by default the line's coherence delay, over
    which the phase's change reaches 1 rad^2: an echo much shorter sees less of the slow part, and one much longer beats incoherently
    whatever its phase. Below f_min the frequency noise is a slow wander of the carrier that a run of f_s / f_min samples cannot tell
    from a fixed offset, so over a delay tau it is a fixed phase, (2 pi tau)^2 times its variance, which the run leaves out.

    Parameters
    ----------
    profile : PhaseNoiseProfile
        A laser's (``beyond="white_fm"``).
    fs_hz : float
    f_min_hz : float, optional
        Default f_s / 2^24.
    delay_s : float, optional
        Default the line's coherence delay.

    Returns
    -------
    str or None

    Examples
    --------
    Flicker frequency noise below 1 MHz on a 2 MHz line, at 1.7 THz (f_min 101 kHz) and with f_min at 100 Hz:

    >>> f = np.geomspace(1e3, 1e9, 13)
    >>> p = PhaseNoiseProfile.from_frequency_noise(list(zip(f, 2e6 / np.pi * (1 + 1e6 / f))), 228.85e12)
    >>> print(frequency_noise_band_note(p, 1.7e12).split(", and")[0])
    its phase-noise profile's frequency noise below 1.013e+05 Hz, the lowest frequency the run draws (f_min), holds 26% of the phase's change over 42.23 ns, the line's coherence delay (where that change reaches 1 rad^2)
    >>> frequency_noise_band_note(p, 1.7e12, f_min_hz=100.0) is None
    True
    """
    if profile.white_fm_linewidth_hz is not None:
        return None
    fs, nyq = float(fs_hz), float(fs_hz) / 2.0
    fmin = _f_min(fs, f_min_hz)
    tau = _coherence_delay_s(profile) if delay_s is None else float(delay_s)
    missed = _phase_change_variance(profile, tau, 0.0, fmin)
    drawn = _phase_change_variance(profile, tau, fmin, nyq)
    share = missed / (missed + drawn) if missed + drawn > 0 else 0.0
    if share <= SHARE_REPORTED:
        return None
    return (f"its phase-noise profile's frequency noise below {fmin:.4g} Hz, the lowest frequency the run draws (f_min), holds "
            f"{share:.0%} of the phase's change over {_delay_words(tau, delay_s is not None)}, and the run leaves it out: a delay that "
            f"long sees that part only as a fixed phase. Give a lower f_min (a laser block's phase_noise_f_min_hz; at least f_s / 2^48 "
            f"= {fs * _MR_LOWEST:.3g} Hz) to draw it")


def frequency_noise_table_note(profile: PhaseNoiseProfile, fs_hz, *, f_min_hz=None, delay_s=None) -> str | None:
    """The warning for a laser profile's table held as white frequency noise beyond its points inside the band the time domain
    draws (f_min to f_s / 2), where that held part holds more than :data:`~linkelf.core.noise.phase_noise.SHARE_REPORTED` (a tenth);
    None otherwise, and for a profile that is white frequency noise at every offset (drawn as a Wiener phase), as
    :func:`rin_table_note` is for a RIN table.

    Above its last point, where that lies below f_s / 2, the held part is S_nu at the last point times what is left of the band:
    its share of the frequency noise's variance from f_min to f_s / 2 (in Hz^2, in closed form). Below its first point, where that
    lies above f_min, the held part is S_nu at the first point down to f_min: its share of the phase's change over a delay
    (``delay_s``, by default the line's coherence delay, as :func:`frequency_noise_band_note` takes it), the measure of what slow
    frequency noise does; a flicker that goes on below the table is understated there. A part under 0.1 % is not named.

    Parameters
    ----------
    profile : PhaseNoiseProfile
    fs_hz : float
    f_min_hz : float, optional
        Default f_s / 2^24.
    delay_s : float, optional
        Default the line's coherence delay.

    Returns
    -------
    str or None

    Examples
    --------
    >>> p = PhaseNoiseProfile.from_frequency_noise([(1e4, 1e6), (1e6, 1e6), (1e9, 3e6)], 228.85e12)
    >>> print(frequency_noise_table_note(p, 100e9).split(": ")[1].split(";")[0])
    98.3% of the frequency noise's variance over the band the run draws (5960 Hz to f_s / 2) comes from that held part
    >>> frequency_noise_table_note(PhaseNoiseProfile.from_frequency_noise([(1e4, 1e6), (1e11, 3e6)], 228.85e12), 100e9) is None
    True
    """
    if profile.white_fm_linewidth_hz is not None:
        return None
    fs, nyq = float(fs_hz), float(fs_hz) / 2.0
    fmin = _f_min(fs, f_min_hz)
    f0, f1 = float(profile.offsets_hz[0]), float(profile.offsets_hz[-1])
    s0, s1 = (float(v) for v in profile.frequency_noise([f0, f1]))
    above = below = 0.0
    if f1 < nyq:
        total = _frequency_noise_variance(profile, fmin, nyq)
        above = s1 * (nyq - max(f1, fmin)) / total if total > 0 else 0.0
    tau = None
    if f0 > fmin:
        tau = _coherence_delay_s(profile) if delay_s is None else float(delay_s)
        drawn = _phase_change_variance(profile, tau, fmin, nyq)
        below = _phase_change_variance(profile, tau, fmin, f0) / drawn if drawn > 0 else 0.0
    if max(above, below) <= SHARE_REPORTED:
        return None
    parts = []
    if above >= 1e-3:
        parts.append(f"its frequency-noise table ends at {f1 / 1e9:.4g} GHz, inside the run's band (0 to {nyq / 1e9:.4g} GHz), and is "
                     f"held as white frequency noise at {s1:.3g} Hz^2/Hz above it: {above:.1%} of the frequency noise's variance over "
                     f"the band the run draws ({fmin:.4g} Hz to f_s / 2) comes from that held part")
    if below >= 1e-3:
        parts.append(f"its frequency-noise table starts at {f0:.4g} Hz, above the lowest frequency the run draws ({fmin:.4g} Hz), and "
                     f"is held as white frequency noise at {s0:.3g} Hz^2/Hz below it: that held part gives {below:.1%} of the phase's "
                     f"change over {_delay_words(tau, delay_s is not None)}, and a flicker that goes on below the table is "
                     "understated there")
    return "; ".join(parts) + "; give the table over f_min to f_s / 2, or end points that say what lies beyond"


def _frequency_noise_table(profile: PhaseNoiseProfile, fs_hz: float) -> tuple[np.ndarray, np.ndarray]:
    """A laser profile's frequency noise S_nu (Hz^2/Hz) tabulated from 0 to fs / 2 for the time domain's stream: the profile's
    points and :data:`_FM_POINTS_PER_DECADE` log-spaced points from its first point (or fs / 2, the lower), S_nu held below."""
    nyq = float(fs_hz) / 2.0
    lo = min(float(profile.offsets_hz[0]), nyq / 2.0)
    n = max(2, int(math.ceil(_FM_POINTS_PER_DECADE * math.log10(nyq / lo))) + 1)
    knots = np.asarray([x for x in profile.offsets_hz if lo < x < nyq])
    f = np.unique(np.r_[0.0, np.geomspace(lo, nyq, n), knots])
    f[-1] = nyq
    return f, profile.frequency_noise(f)
