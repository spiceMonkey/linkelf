"""A supply's noise, the regulator between a supply and a domain, and the timing jitter a supply pushes into clocks.

One supply can move several clocks at once: it pushes a PLL's oscillator (a frequency sensitivity K_vdd in Hz/V, through the PLL's
loop, :mod:`linkelf.core.noise.pll`), it moves each clock buffer's delay (a delay sensitivity K_d in s/V,
:mod:`linkelf.core.noise.clock_distribution`), and later a transmitter's driver. Where one supply drives two parts their jitter is one
source seen twice, correlated, and adds coherently: tones by their phases and spectra as the squared magnitude of the sum of the
two transfers, |T_1 + T_2|^2 S_v, not as two independent terms (|T_1|^2 + |T_2|^2) S_v. So a supply is referenced, not copied:
every part that sits on it holds the same :class:`SupplyNoise` object, and :func:`supply_jitter` groups the parts by that object
(the same object is one supply; two objects with equal values are two independent supplies).

- :class:`SupplyNoise`: a supply's voltage noise, a one-sided spectrum S_v(f) in V^2/Hz and tones (amplitude in V, frequency,
  phase), one object.
- :class:`Regulator`: a regulator's power-supply rejection PSRR(f) in dB, between a supply and the domain it feeds: the domain
  sees the supply's spectrum times 10^(-PSRR / 10) and its tones times 10^(-PSRR / 20).
- :class:`Rail`: what a part sits on, a supply through any regulators in turn.
- :class:`SupplyCoupling`: a part's timing sensitivity to its rail, a transfer T(f) in seconds of timing error per volt (a later
  edge positive), complex, so that two parts on one supply can cancel as well as add.
- :func:`supply_jitter`: the coherent sum, a timing spectrum in UI^2/Hz and tones in UI, with a breakdown per supply.

**Conventions.** Spectra are one-sided, as everywhere in the package. Between a spectrum's points, and between a PSRR's points,
straight lines in dB against log frequency, as a phase-noise profile is read (:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`), and beyond them the first and last values held. A tone is
A cos(2 pi f t + theta); through a complex transfer T it becomes |T| A cos(2 pi f t + theta + arg T). A regulator's PSRR is a
magnitude: it scales a tone and keeps its phase. Timing is in seconds until :func:`supply_jitter` turns it into UI at a symbol
rate, t f_baud, whatever the frequency of the clock that carries it (a delay is a delay at any division of the clock).

**Timing only.** Nothing here becomes a voltage at the slicer: the statistical engine converts timing to voltage once, at the
slicer, through the pulse response's slope, and the time domain never converts, it moves the sampling instant. No engine imports
this module; its results are values the blocks already take (a timing :class:`~linkelf.core.types.NoiseSource` in UI^2/Hz and a
:class:`~linkelf.core.noise.jitter.PeriodicJitter` in UI).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, NamedTuple

import numpy as np

from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.noise.phase_noise import _power_integral, spectrum_variance
from linkelf.core.types import NoiseSource, Spectrum

__all__ = ["SupplyNoise", "Regulator", "Rail", "SupplyCoupling", "SupplyJitter", "supply_jitter"]


def _floats(values) -> tuple:
    return tuple(float(v) for v in np.atleast_1d(np.asarray(values, dtype=float)).ravel())


def _log_interp(f_points: np.ndarray, values_db: np.ndarray, f_hz) -> np.ndarray:
    """Values in dB at ``f_hz``: straight lines against log frequency between the points, the end values held beyond them."""
    f = np.asarray(f_hz, dtype=float)
    if np.any(f < 0) or np.any(np.isnan(f)):
        raise ValueError("frequencies are 0 or positive")
    with np.errstate(divide="ignore"):
        logf = np.log10(f)
    return np.interp(logf, np.log10(f_points), values_db)


def _tones(tones, what: str) -> tuple:
    out = []
    for t in tones:
        t = tuple(float(v) for v in t)
        if len(t) not in (2, 3):
            raise ValueError(f"{what}: a tone is (amplitude, f_hz) or (amplitude, f_hz, phase_rad)")
        a, f, ph = t[0], t[1], (t[2] if len(t) == 3 else 0.0)
        if not (math.isfinite(a) and a >= 0 and math.isfinite(f) and f > 0 and math.isfinite(ph)):
            raise ValueError(f"{what}: a tone's amplitude is 0 or above, its frequency positive and both finite, not {t!r}")
        out.append((a, f, ph))
    return tuple(out)


@dataclass(frozen=True)
class SupplyNoise:
    """A supply's voltage noise: a one-sided spectrum and tones, one object that every part on the supply references.

    Parameters
    ----------
    f_hz : sequence of float, default ()
        The spectrum's points, positive and increasing; none for a supply of tones only.
    psd_v2_hz : sequence of float, default ()
        S_v at each point, one-sided, V^2/Hz, positive. Read as straight lines in dB against log frequency between the points
        and held beyond them.
    tones : sequence of (amplitude_v, f_hz) or (amplitude_v, f_hz, phase_rad), default ()
        Lines: a switching regulator's ripple, a load's periodic current; amplitude in V peak.
    name : str, default "supply"
    source : str, default ""
        Where the numbers came from, free text.

    Raises
    ------
    ValueError
        Points and densities of two lengths, points that are not positive, finite and increasing, a density that is not
        positive and finite, or a bad tone.

    Notes
    -----
    The same object is one supply: :func:`supply_jitter` adds the jitter of every part on it coherently. Two objects with equal
    values are two independent supplies.

    Examples
    --------
    >>> s = SupplyNoise([1e3, 1e6], [1e-14, 1e-16], tones=[(0.005, 2e6)])
    >>> round(float(s.psd(10**4.5)[()]) / 1e-15, 9)        # -20 dB over three decades: -10 dB halfway (in log f)
    1.0
    >>> s.tones
    ((0.005, 2000000.0, 0.0),)
    """

    f_hz: tuple = ()
    psd_v2_hz: tuple = ()
    tones: tuple = ()
    name: str = "supply"
    source: str = ""

    def __post_init__(self):
        f, s = _floats(self.f_hz) if len(self.f_hz) else (), _floats(self.psd_v2_hz) if len(self.psd_v2_hz) else ()
        if len(f) != len(s):
            raise ValueError(f"{self.name}: {len(f)} frequencies and {len(s)} densities: give one density per frequency")
        if not all(math.isfinite(v) and v > 0 for v in f) or any(b <= a for a, b in zip(f, f[1:])):
            raise ValueError(f"{self.name}: a spectrum's frequencies are positive, finite and increasing")
        if not all(math.isfinite(v) and v > 0 for v in s):
            raise ValueError(f"{self.name}: a density is positive and finite, in V^2/Hz (give no points for a supply of tones "
                             "only)")
        object.__setattr__(self, "f_hz", f)
        object.__setattr__(self, "psd_v2_hz", s)
        object.__setattr__(self, "tones", _tones(self.tones, self.name))
        object.__setattr__(self, "name", str(self.name))
        object.__setattr__(self, "source", str(self.source))

    def psd(self, f_hz) -> np.ndarray:
        """S_v(f), one-sided, V^2/Hz: log-log between the points, held beyond them; 0 for a supply of tones only."""
        f = np.asarray(f_hz, dtype=float)
        if not self.f_hz:
            if np.any(f < 0):
                raise ValueError("frequencies are 0 or positive")
            return np.zeros(f.shape)
        return 10.0 ** (_log_interp(np.asarray(self.f_hz), 10.0 * np.log10(np.asarray(self.psd_v2_hz)), f) / 10.0)

    def rms(self, f_lo: float, f_hi: float, *, tones: bool = False) -> float:
        """The supply's RMS voltage over a band, in closed form (each segment is a power law), V.

        Parameters
        ----------
        f_lo, f_hi : float
            The band, 0 <= f_lo < f_hi < inf.
        tones : bool, default False
            Add the tones inside the band, each A^2 / 2.

        Examples
        --------
        >>> round(SupplyNoise([1.0, 2.0], [1e-12, 1e-12]).rms(0.0, 1e6) ** 2 / 1e-6, 12)     # flat: the level times the band
        1.0
        """
        lo, hi = float(f_lo), float(f_hi)
        if not (0 <= lo < hi < math.inf):
            raise ValueError(f"a band is 0 <= f_lo < f_hi < inf, not {f_lo!r} to {f_hi!r}")
        var = 0.0
        if self.f_hz:
            f, s = np.asarray(self.f_hz), np.asarray(self.psd_v2_hz)
            a = np.diff(10.0 * np.log10(s)) / (10.0 * np.diff(np.log10(f))) if f.size > 1 else np.zeros(0)
            pieces = [(0.0, f[0], f[0], s[0], 0.0)]
            pieces += [(f[i], f[i + 1], f[i], s[i], a[i]) for i in range(f.size - 1)]
            pieces.append((f[-1], math.inf, f[-1], s[-1], 0.0))
            var = sum(_power_integral(float(sr), float(fr), float(al), max(lo, float(p0)), min(hi, float(p1)))
                      for p0, p1, fr, sr, al in pieces)
        if tones:
            var += sum(a * a / 2.0 for a, f, _ in self.tones if lo <= f <= hi)
        return math.sqrt(var)


@dataclass(frozen=True)
class Regulator:
    """A regulator between a supply and a domain: its power-supply rejection PSRR(f), in dB.

    Parameters
    ----------
    psrr_db : sequence of (f_hz, dB)
        PSRR at points, in any order: positive for rejection. Straight lines in dB against log frequency between the points
        and the end values held beyond them. A negative value is a regulator that amplifies its input's noise there.
    name : str, default "regulator"
    source : str, default ""

    Raises
    ------
    ValueError
        No point, a point that is not a pair, a frequency that is not positive and finite, two points at one frequency, or a
        value that is not finite.

    Examples
    --------
    >>> r = Regulator([(1e3, 60.0), (1e6, 30.0)])
    >>> r.psrr_at([1e2, 3.162e4, 1e8]).round(2).tolist()
    [60.0, 45.0, 30.0]
    >>> round(float(r.amplitude_ratio(1e6)), 12)              # 30 dB: a tone at 1 MHz is 1/31.6 of the supply's
    0.031622776602
    """

    psrr_db: tuple
    name: str = "regulator"
    source: str = ""

    def __post_init__(self):
        rows = [tuple(p) for p in self.psrr_db]
        if not rows:
            raise ValueError(f"{self.name}: a PSRR needs at least one point (f_hz, dB)")
        if any(len(r) != 2 for r in rows):
            raise ValueError(f"{self.name}: a PSRR point is (f_hz, dB)")
        rows = sorted((float(a), float(b)) for a, b in rows)
        if not all(math.isfinite(f) and f > 0 and math.isfinite(v) for f, v in rows):
            raise ValueError(f"{self.name}: a PSRR point's frequency is positive and finite and its value finite")
        if any(b[0] == a[0] for a, b in zip(rows, rows[1:])):
            raise ValueError(f"{self.name}: two PSRR points at one frequency")
        object.__setattr__(self, "psrr_db", tuple(rows))

    def psrr_at(self, f_hz) -> np.ndarray:
        """PSRR(f) in dB, positive for rejection."""
        f = np.array([p[0] for p in self.psrr_db])
        v = np.array([p[1] for p in self.psrr_db])
        return _log_interp(f, v, f_hz)

    def amplitude_ratio(self, f_hz) -> np.ndarray:
        """What passes, as a ratio of amplitudes: 10^(-PSRR(f) / 20), below 1 where the regulator rejects."""
        return 10.0 ** (-self.psrr_at(f_hz) / 20.0)


@dataclass(frozen=True)
class Rail:
    """What a part sits on: a supply, through the regulators between it and the part, in turn (their PSRRs add in dB).

    Parameters
    ----------
    supply : SupplyNoise
    regulators : Regulator or sequence of Regulator, default ()
    name : str, optional
        Default: the supply's name and the regulators'.

    Examples
    --------
    >>> s = SupplyNoise([1e3], [1e-12], tones=[(0.01, 1e6)])
    >>> rail = Rail(s, Regulator([(1e6, 20.0)]))
    >>> rail.tones()                                          # 20 dB of rejection: a tenth of the amplitude
    ((0.001, 1000000.0, 0.0),)
    >>> round(float(rail.psd(1e6)[()]) / 1e-14, 12)
    1.0
    """

    supply: SupplyNoise
    regulators: tuple = ()
    name: str = ""

    def __post_init__(self):
        if not isinstance(self.supply, SupplyNoise):
            raise ValueError(f"a rail's supply is a SupplyNoise, not {type(self.supply).__name__}")
        regs = (self.regulators,) if isinstance(self.regulators, Regulator) else tuple(self.regulators)
        if not all(isinstance(r, Regulator) for r in regs):
            raise ValueError("a rail's regulators are Regulator objects")
        object.__setattr__(self, "regulators", regs)
        if not self.name:
            object.__setattr__(self, "name", " / ".join([self.supply.name, *(r.name for r in regs)]))

    def amplitude_ratio(self, f_hz) -> np.ndarray:
        """What reaches the part from the supply, as a ratio of amplitudes: the product of the regulators' ratios."""
        out = np.ones(np.shape(np.asarray(f_hz, dtype=float)))
        for r in self.regulators:
            out = out * r.amplitude_ratio(f_hz)
        return out

    def psd(self, f_hz) -> np.ndarray:
        """The rail's one-sided voltage spectrum, V^2/Hz: the supply's times the squared ratio."""
        return self.supply.psd(f_hz) * self.amplitude_ratio(f_hz) ** 2

    def tones(self) -> tuple:
        """The rail's tones ``(amplitude_v, f_hz, phase_rad)``: the supply's, each scaled by the ratio at its frequency (a PSRR is
        a magnitude: the phase is kept)."""
        return tuple((a * float(self.amplitude_ratio(f)), f, ph) for a, f, ph in self.supply.tones)


@dataclass(frozen=True)
class SupplyCoupling:
    """A part's timing sensitivity to the rail it sits on.

    Parameters
    ----------
    rail : Rail or SupplyNoise
        A bare supply is a rail with no regulator.
    transfer : callable or float
        T(f), seconds of timing error per volt on the rail (a later edge positive), complex: ``transfer(f_hz) -> array``; a
        number is a flat, real T, such as a buffer's delay sensitivity K_d in s/V.
    name : str, default "coupling"
    origin : str, default ""
        The part this coupling is, where another source may hold it too: a PLL's oscillator gives its own
        (:meth:`~linkelf.core.noise.pll.PllNoise.supply_couplings`), and the timing source :func:`supply_jitter` makes carries it, so a
        clock that holds the PLL's output profile with that supply beside this one refuses it. Empty: a
        part no other source holds.

    Examples
    --------
    >>> c = SupplyCoupling(SupplyNoise(tones=[(0.01, 1e6)]), 1e-12, name="buffer")
    >>> complex(c.timing_per_supply_volt(1e6)[()])            # 1 ps/V, no regulator
    (1e-12+0j)
    """

    rail: Rail
    transfer: Callable | float
    name: str = "coupling"
    origin: str = ""

    def __post_init__(self):
        if isinstance(self.rail, SupplyNoise):
            object.__setattr__(self, "rail", Rail(self.rail))
        if not isinstance(self.rail, Rail):
            raise ValueError(f"{self.name}: a coupling's rail is a Rail or a SupplyNoise, not {type(self.rail).__name__}")
        if not callable(self.transfer):
            t = float(self.transfer)
            if not math.isfinite(t):
                raise ValueError(f"{self.name}: a flat transfer is finite, in s/V")
            object.__setattr__(self, "transfer", t)

    @property
    def supply(self) -> SupplyNoise:
        """The supply at the root of the rail: the parts on one supply are summed coherently."""
        return self.rail.supply

    def timing_per_supply_volt(self, f_hz) -> np.ndarray:
        """The transfer from the supply itself, through the rail's regulators and the part: T(f) times the rail's ratio,
        complex, s/V."""
        f = np.asarray(f_hz, dtype=float)
        t = np.asarray(self.transfer(f), dtype=complex) if callable(self.transfer) else np.full(f.shape, self.transfer, complex)
        return t * self.rail.amplitude_ratio(f)


@dataclass(frozen=True)
class SupplyTimingSource(NoiseSource):
    """The timing :class:`~linkelf.core.types.NoiseSource` of :func:`supply_jitter` where a coupling names its ``origin``:
    ``supply_parts`` the origins it holds, read by :func:`~linkelf.core.noise.jitter.supply_counted_twice`."""

    supply_parts: tuple = ()


class SupplyJitter(NamedTuple):
    """The timing jitter a set of supply couplings makes (:func:`supply_jitter`).

    ``source`` is the timing spectrum in UI^2/Hz, a :class:`~linkelf.core.types.NoiseSource` (None where no supply has a spectrum),
    ``tones`` the tones in UI with their phases (a :class:`~linkelf.core.noise.jitter.PeriodicJitter`, tones above f_baud / 2 left
    out as :meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.spur_jitter` leaves them), ``per_supply`` a breakdown
    ``{supply name: (rms_ui of its spectrum over the table, its tones in UI, the coupling names on it)}``, ``f_baud_hz`` the rate.
    """

    source: NoiseSource | None
    tones: PeriodicJitter
    per_supply: dict
    f_baud_hz: float

    def rms_ui(self, f_lo: float = 0.0, f_hi: float | None = None, *, tones: bool = False) -> float:
        """The RMS of the spectrum over a band (default the table's, to f_baud / 2), read as both engines read a table; with
        ``tones``, each tone in the band adds A^2 / 2."""
        hi = self.f_baud_hz / 2 if f_hi is None else float(f_hi)
        var = 0.0 if self.source is None else spectrum_variance(self.source.spectrum.f_hz, self.source.spectrum.psd, f_lo, hi)
        if tones:
            var += sum(t[0] ** 2 / 2.0 for t in self.tones.tones if f_lo <= t[1] <= hi)
        return math.sqrt(var)


def supply_jitter(couplings, f_baud_hz: float, *, name: str = "supply", f_min_hz: float | None = None,
                  points_per_decade: int = 200) -> SupplyJitter:
    """The timing jitter of parts on supplies, summed coherently over the parts on one supply and in power over the supplies.

    For each supply s, with the parts on it i = 1..n and their transfers from the supply T_i(f) (each part's own transfer times
    its rail's regulators):

    - spectrum: S_t(f) = |sum_i T_i(f)|^2 S_v,s(f), s^2/Hz, so (f_baud)^2 times that in UI^2/Hz;
    - tones: each tone of the supply, A cos(2 pi f t + theta), becomes A |sum_i T_i(f)| cos(2 pi f t + theta + arg sum_i T_i(f)),
      in UI times f_baud.

    Different supplies are independent: their spectra add, and their tones stay separate tones.

    Parameters
    ----------
    couplings : sequence of SupplyCoupling
    f_baud_hz : float
        The symbol rate the UI is taken at.
    name : str, default "supply"
        The spectrum's source id.
    f_min_hz : float, optional
        The table's first frequency. Default: the lowest point of the supplies' spectra, or f_baud / 2^24 if none has points.
    points_per_decade : int, default 200
        The table's density, log-spaced from ``f_min_hz`` to f_baud / 2, with every spectrum point inside.

    Returns
    -------
    SupplyJitter

    Raises
    ------
    ValueError
        No symbol rate, fewer than one point per decade, or something that is not a :class:`SupplyCoupling`.

    Examples
    --------
    Two buffers of 1 ps/V on one supply move together: twice one buffer's jitter, not sqrt(2) times.

    >>> s = SupplyNoise([1e3, 1e9], [1e-12, 1e-12], tones=[(0.01, 5e6)])
    >>> one = supply_jitter([SupplyCoupling(s, 1e-12)], 53.125e9)
    >>> two = supply_jitter([SupplyCoupling(s, 1e-12), SupplyCoupling(s, 1e-12)], 53.125e9)
    >>> round(two.rms_ui() / one.rms_ui(), 9), round(two.tones.tones[0][0] / one.tones.tones[0][0], 9)
    (2.0, 2.0)
    """
    fb = float(f_baud_hz)
    if not (math.isfinite(fb) and fb > 0):
        raise ValueError("supply_jitter needs a positive symbol rate f_baud_hz")
    if not points_per_decade >= 1:
        raise ValueError("at least one point per decade")
    couplings = tuple(couplings)
    if not all(isinstance(c, SupplyCoupling) for c in couplings):
        raise ValueError("supply_jitter takes SupplyCoupling objects")
    groups: dict[int, list] = {}
    for c in couplings:
        groups.setdefault(id(c.supply), []).append(c)
    nyq = fb / 2
    points = np.array([f for cs in groups.values() for f in cs[0].supply.f_hz], dtype=float)
    lo = (float(points.min()) if points.size else fb / 2**24) if f_min_hz is None else float(f_min_hz)
    if not lo > 0:
        raise ValueError("f_min_hz is positive")
    lo = min(lo, nyq / 2)
    n = max(2, int(math.ceil(points_per_decade * math.log10(nyq / lo))) + 1)
    knots = points[(points > lo) & (points < nyq)]
    grid = np.unique(np.r_[np.geomspace(lo, nyq, n), knots])
    grid[0], grid[-1] = lo, nyq
    total = np.zeros(grid.size)
    tones, per_supply = [], {}
    for cs in groups.values():
        s = cs[0].supply
        names = tuple(c.name for c in cs)
        t_sum = sum(c.timing_per_supply_volt(grid) for c in cs)
        psd_ui = np.abs(t_sum) ** 2 * s.psd(grid) * fb**2
        total += psd_ui
        mine = []
        for a, f, ph in s.tones:
            if f > nyq:
                continue
            ts = complex(sum(c.timing_per_supply_volt(np.array([f])).ravel()[0] for c in cs))
            amp = a * abs(ts) * fb
            if amp > 0:
                mine.append((amp, f, ph + math.atan2(ts.imag, ts.real)))
        tones += mine
        rms = math.sqrt(spectrum_variance(grid, psd_ui, 0.0, nyq)) if s.f_hz else 0.0
        key = s.name if s.name not in per_supply else f"{s.name} ({len(per_supply)})"
        per_supply[key] = (rms, tuple(mine), names)
    any_spectrum = any(cs[0].supply.f_hz for cs in groups.values())
    parts = tuple(sorted({c.origin for c in couplings if c.origin}))
    kind = (lambda *a: SupplyTimingSource(*a, supply_parts=parts)) if parts else NoiseSource
    source = kind(str(name), "timing", Spectrum(grid, total, "UI^2/Hz"), None) if any_spectrum else None
    return SupplyJitter(source, PeriodicJitter(tuple(tones)), per_supply, fb)
