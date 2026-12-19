"""A clock's phase noise: one profile, read by both engines.

A phase-noise profile is the single-sideband phase noise L(f) of a clock, in dBc/Hz against the offset f from its carrier
f_0, the curve of a datasheet, a phase-noise analyzer or a simulator, at one point of the clock's path (``point``): the PLL's output,
given or from LinkElf's PLL model (:func:`~linkelf.core.noise.pll.pll_noise`), or a reference's or an
oscillator's, which that model takes.

**Conventions.**

- L(f) = S_phi(f) / 2, the definition of IEEE Std 1139 (Rubiola, *Phase Noise and Frequency Stability in Oscillators*, 2008,
  section 1.3): S_phi is the one-sided density of the phase in rad^2/Hz, so a phase variance over a band is the integral of
  S_phi = 2 * 10^(L / 10) over it.
- A phase phi of a clock at f_0 is a time error phi / (2 pi f_0), and at a symbol rate f_baud that is phi f_baud / (2 pi f_0) UI.
  So S_UI = S_phi (f_baud / (2 pi f_0))^2 in UI^2/Hz and S_s = S_phi / (2 pi f_0)^2 in s^2/Hz: a full-rate clock (f_0 = f_baud)
  has sigma_UI = sigma_phi / (2 pi), a half-rate one (f_0 = f_baud / 2) sigma_phi / pi.
- Between the points: straight lines in dB against log frequency. Each segment is then a power law,
  S_phi = S_i (f / f_i)^a_i with a_i = (L_(i+1) - L_i) / (10 log10(f_(i+1) / f_i)), whose integral has a closed form.
- Beyond the points, ``beyond``: ``"flat"`` (the default) holds the first level below the first point and the last
  above the last, a noise floor; ``"flicker_fm"`` holds the last level
  above the last point and extends the first below it at -30 dB per decade (1/f^3, flicker frequency noise), a common rule for a
  phase-noise mask, for like-for-like checks; ``"white_fm"``,
  a laser's rule, extends both ends as white frequency noise, L falling 20 dB per decade
  below the first point and above the last, so the frequency noise S_nu = f^2 S_phi is held at its end values.
- **A laser's phase noise** is entered the same way, on its optical carrier c / lambda: from a linewidth
  (:meth:`PhaseNoiseProfile.from_linewidth`: white frequency noise of Delta_nu / pi Hz^2/Hz, so L(f) = (Delta_nu / pi) / (2 f^2),
  -68.0 dBc/Hz at 1 MHz for 1 MHz), or from a frequency-noise spectrum S_nu(f) in Hz^2/Hz
  (:meth:`PhaseNoiseProfile.from_frequency_noise`, S_phi = S_nu / f^2; a file's ``unit="Hz2/Hz"``). The frequency noise is
  delta_nu = phi' / (2 pi), so S_phi(f) = S_nu(f) / f^2 (:meth:`PhaseNoiseProfile.frequency_noise` gives it back). The
  laser's profile extends as white frequency noise (``"white_fm"``, those constructors' default): a flat L below the first
  point would drop the low-frequency frequency noise that a ring or an echo turns into intensity noise. The laser takes S_phi
  as its optical phase (:class:`~linkelf.blocks.optical.CwLaser`'s ``phase_noise``): not a timing jitter, so nothing is turned
  into UI.
- Spurs are lines, not noise: ``(offset_hz, dBc)``, each one sideband of a sinusoidal phase modulation. A peak
  phase deviation beta puts J_1(beta) / J_0(beta) of the carrier's amplitude in each of its two sidebands, about beta / 2
  (Bessel's expansion of cos(w_0 t + beta sin(w_m t))), so a spur of P dBc is beta = 2 * 10^(P / 20) rad, within 0.5 % for a
  spur below -20 dBc. They reach the engines as tones (:class:`~linkelf.core.noise.jitter.PeriodicJitter`).

**One interface, four suppliers**: anchor points (:meth:`PhaseNoiseProfile.from_points`), a measured or
simulated trace (:meth:`PhaseNoiseProfile.from_file`), the power-law form of an oscillator, 1/f^3, 1/f^2 and a floor
(:meth:`PhaseNoiseProfile.from_power_law`), and a white Gaussian RMS, which stays a block's ``jitter_rj_ui``: an RMS sigma in UI,
white from 0 to f_baud / 2, is the flat profile at :func:`white_level_dbc_hz` dBc/Hz. LinkElf's own PLL model is a fifth way
to the same profile (:func:`~linkelf.core.noise.pll.pll_noise`, its output's profile). Each profile records the offsets its points cover (:attr:`PhaseNoiseProfile.covers_hz`), so a run can
say how much of its jitter comes from beyond them, and which point of the clock path it describes (``point``): the
engines take the clock's output; a reference or oscillator curve becomes the output only through the PLL model
(:func:`~linkelf.core.noise.pll.pll_noise`), and :meth:`~PhaseNoiseProfile.timing_source` and :meth:`~PhaseNoiseProfile.spur_jitter`
refuse it. A clock recovery takes an output's profile, or the PLL model's result, as its reference clock
(:class:`~linkelf.blocks.clock.base.ReferenceClock`).

**Into the engines.** :meth:`~PhaseNoiseProfile.timing_source` tabulates the profile as a timing
:class:`~linkelf.core.types.NoiseSource` in UI^2/Hz (a :class:`PhaseNoiseSource`) for a sampler's or a transmitter's
``jitter_sources``, and :meth:`~PhaseNoiseProfile.spur_jitter` gives the spurs for their ``jitter_extra``. The statistical engine
integrates each spectrum from 0 to f_baud / 2 through the clock recovery's error transfer and adds it to the random jitter, and
takes each tone through the same transfer into the dual-Dirac bound (:func:`linkelf.engines.statistical.walk.clock_jitter`). The
time-domain engine draws the spectrum through :func:`~linkelf.core.noise.streams.jitter_new`: a spectrum with structure below the
single-rate shaper's first bin (f_baud / n_fft) through the multirate stream, which follows it down to its lowest frequency, and
a run warns when a significant part lies below that or, for other spectra, below the first bin (:func:`shaper_note`).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from linkelf.core.noise.jitter import PeriodicJitter
from linkelf.core.types import NoiseSource, Spectrum

__all__ = ["POINTS", "BEYOND", "FILE_UNITS", "SHARE_REPORTED", "PhaseNoiseProfile", "PhaseNoiseSource", "spectrum_variance",
           "white_level_dbc_hz", "shaper_note"]

#: which point of a clock path a profile describes; the engines take ``"output"`` only
POINTS = ("output", "reference", "oscillator")
#: the rules beyond a profile's first and last points (``"white_fm"`` a laser's)
BEYOND = ("flat", "flicker_fm", "white_fm")
#: the units of a file's second column: L(f), S_phi one-sided, or a laser's frequency noise S_nu one-sided
FILE_UNITS = ("dBc/Hz", "rad2/Hz", "Hz2/Hz")
#: a share of a clock's variance (from beyond its points, or left out by the time-domain generator) above this is reported
SHARE_REPORTED = 0.10

_BELOW_FLICKER_FM = -3.0                         # S_phi ~ f^-3 below the first point: -30 dB per decade
_WHITE_FM = -2.0                                # S_phi ~ f^-2 beyond the points: white frequency noise, -20 dB per decade
_WHITE_FM_TOL = 1e-9                            # a segment within this of -2 in its exponent is white frequency noise
_COMMENTS = ("#", "%", "!", "//")
_SEPARATORS = re.compile(r"[,;\t ]+")


def _is_number(text) -> bool:
    try:
        float(text)
    except ValueError:
        return False
    return True


def _float_tuple(values) -> tuple:
    return tuple(float(v) for v in np.atleast_1d(np.asarray(values, dtype=float)).ravel())


def _read_table(path, *, first="offset", rule="offsets from the carrier are positive", positive_unit=None) -> list:
    """The rows ``(x, y)`` of a two-column table file, sorted by x: text (comma, semicolon, tab or space separated; the module
    notes of :meth:`PhaseNoiseProfile.from_file`) or JSON (``.json``: a list of pairs, or an object holding one under
    ``"points"``). ``first`` names the first column in the messages and ``rule`` says why it is positive; ``positive_unit``, when
    given, refuses a second column that is not positive, naming that unit. Shared by :meth:`PhaseNoiseProfile.from_file` and
    :meth:`~linkelf.core.noise.optical.laser.RinProfile.from_file`."""
    path = Path(path)
    article = "an" if first[:1] in "aeiou" else "a"
    rows = []

    def take(where, k, values, text):
        if len(values) != 2:
            raise ValueError(f"{path.name}, {where} {k}: a row is two numbers, {article} {first} in Hz and a level, not {len(values)}")
        if not all(math.isfinite(v) for v in values):
            raise ValueError(f"{path.name}, {where} {k}: {text!r} holds a value that is not finite")
        if values[0] <= 0:
            raise ValueError(f"{path.name}, {where} {k}: {first} {values[0]:g} Hz; {rule}")
        if positive_unit is not None and values[1] <= 0:
            raise ValueError(f"{path.name}, {where} {k}: density {values[1]:g} {positive_unit}; a density in {positive_unit} is positive")
        rows.append((values[0], values[1]))

    if path.suffix.lower() == ".json":
        import json

        data = json.loads(path.read_text(encoding="utf-8-sig"))
        if isinstance(data, dict):
            if "points" not in data:
                raise ValueError(f"{path.name}: a JSON table is a list of pairs, or an object with one under \"points\"")
            data = data["points"]
        for k, row in enumerate(data if isinstance(data, list) else [data], 1):
            if not isinstance(row, (list, tuple)) or not all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in row):
                raise ValueError(f"{path.name}, row {k}: {row!r} is not a row of two numbers")
            take("row", k, [float(v) for v in row], repr(row))
    else:
        started = False
        for k, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
            text = raw.strip()
            if not text or text.startswith(_COMMENTS):
                continue
            parts = [p for p in _SEPARATORS.split(text.split("#", 1)[0].strip()) if p]
            if not parts:
                continue
            try:
                values = [float(p) for p in parts]
            except ValueError:
                if not started and not _is_number(parts[0]):
                    continue                                     # a header line
                raise ValueError(f"{path.name}, line {k}: {text!r} is not a row of two numbers") from None
            take("line", k, values, text)
            started = True
    if not rows:
        raise ValueError(f"{path.name}: no rows of numbers")
    rows.sort()
    if any(b[0] == a[0] for a, b in zip(rows, rows[1:])):
        raise ValueError(f"{path.name}: two rows at one {first}")
    return rows


def _power_integral(s_ref, f_ref, alpha, a, b) -> float:
    """The integral of s_ref (f / f_ref)^alpha from a to b (0 <= a <= b <= inf), in closed form; inf where it diverges."""
    if not b > a:
        return 0.0
    if alpha == 0.0:
        return math.inf if math.isinf(b) else s_ref * (b - a)
    p = alpha + 1.0
    if a == 0.0:
        return math.inf if p <= 0 else s_ref * f_ref * (b / f_ref) ** p / p
    if math.isinf(b):
        return math.inf if p >= 0 else s_ref * f_ref * (a / f_ref) ** p / -p
    log_r = math.log(b / a)
    t = p * log_r
    shape = log_r if t == 0.0 else math.expm1(t) / p           # (r^p - 1) / p, exact as p -> 0
    return s_ref * f_ref * (a / f_ref) ** p * shape


def white_level_dbc_hz(rms_ui: float, f_baud_hz: float, carrier_hz: float) -> float:
    """The level of the flat profile whose jitter from 0 to f_baud / 2 is a white RMS, such as a block's ``jitter_rj_ui``.

    Parameters
    ----------
    rms_ui : float
        RMS jitter in UI, white from 0 to f_baud / 2 (density 2 rms^2 / f_baud UI^2/Hz).
    f_baud_hz : float
    carrier_hz : float
        The clock's frequency f_0.

    Returns
    -------
    float
        L = 10 log10(rms^2 (2 pi f_0)^2 / f_baud^3) dBc/Hz: S_phi = 2 rms^2 (2 pi f_0)^2 / f_baud^3 rad^2/Hz is the white
        density in UI turned to phase, and L is half of it.

    Examples
    --------
    >>> lv = white_level_dbc_hz(0.01, 53.125e9, 26.5625e9)
    >>> p = PhaseNoiseProfile.from_points([(1e6, lv)], 26.5625e9)
    >>> round(p.rms(0.0, 53.125e9 / 2, "UI", 53.125e9), 12)
    0.01
    """
    if not (rms_ui >= 0 and f_baud_hz > 0 and carrier_hz > 0):
        raise ValueError("a white level needs rms_ui >= 0 and positive f_baud_hz and carrier_hz")
    if rms_ui == 0:
        return -math.inf
    return 10.0 * math.log10(float(rms_ui) ** 2 * (2 * math.pi * float(carrier_hz)) ** 2 / float(f_baud_hz) ** 3)


@dataclass(frozen=True)
class PhaseNoiseSource(NoiseSource):
    """A timing :class:`~linkelf.core.types.NoiseSource` tabulated from a :class:`PhaseNoiseProfile`
    (:meth:`PhaseNoiseProfile.timing_source`): its one-sided spectrum in UI^2/Hz from the table's first frequency to f_baud / 2,
    held below its first frequency, as every tabulated density is read. ``covers_hz`` is the range the profile's points cover,
    ``beyond`` the profile's rule outside it, ``profile_source`` where the profile came from: a run reports how much of its
    jitter comes from beyond those points."""

    covers_hz: tuple = ()
    beyond: str = ""
    profile_source: str = ""
    supply_parts: tuple = ()


@dataclass(frozen=True)
class PhaseNoiseProfile:
    """A clock's single-sideband phase noise L(f) in dBc/Hz against offset, on the clock of carrier ``carrier_hz``.

    Parameters
    ----------
    offsets_hz : sequence of float
        The points' offsets from the carrier, positive and increasing.
    levels_dbc_hz : sequence of float
        L at each point, dBc/Hz.
    carrier_hz : float
        f_0, the frequency of the clock the profile was measured on. Needed: it turns phase into time.
    point : {"output", "reference", "oscillator"}, default "output"
        Which point of the clock path the profile describes. The engines take the clock's output only.
    beyond : {"flat", "flicker_fm", "white_fm"}, default "flat"
        The rule beyond the first and last points (see the module notes); ``"white_fm"`` is a laser's.
    spurs : sequence of (offset_hz, dBc), default ()
        Lines, each one sideband of a sinusoidal phase modulation, kept as tones rather than noise.
    source : str, default ""
        Where the profile came from, free text.
    supply_parts : tuple of str, default ()
        The supply parts the profile holds that another source may hold too (a PLL's oscillator supply): its
        timing source carries them, and a clock that holds two sources with one part refuses them
        (:func:`~linkelf.core.noise.jitter.supply_counted_twice`).

    Raises
    ------
    ValueError
        No point, offsets that are not positive, finite and strictly increasing, levels that are not finite, no carrier or one
        that is not positive, an unknown point or rule, or a bad spur.

    Examples
    --------
    >>> p = PhaseNoiseProfile.from_points([(1e3, -90.0), (1e5, -110.0), (1e7, -130.0)], 156.25e6)
    >>> p.l_dbc_hz([1e2, 1e4, 1e8]).tolist()                # flat below and above, -10 dB per decade between
    [-90.0, -100.0, -130.0]
    """

    offsets_hz: tuple
    levels_dbc_hz: tuple
    carrier_hz: float | None
    point: str = "output"
    beyond: str = "flat"
    spurs: tuple = ()
    source: str = ""
    supply_parts: tuple = ()
    _f: np.ndarray = field(init=False, repr=False, compare=False)
    _s: np.ndarray = field(init=False, repr=False, compare=False)
    _alpha: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        f, lv = _float_tuple(self.offsets_hz), _float_tuple(self.levels_dbc_hz)
        if not f:
            raise ValueError("a phase-noise profile needs at least one point")
        if len(f) != len(lv):
            raise ValueError(f"{len(f)} offsets and {len(lv)} levels: give one level per offset")
        if not all(math.isfinite(v) and v > 0 for v in f):
            raise ValueError(f"offsets are positive and finite (Hz from the carrier), not {[v for v in f if not (math.isfinite(v) and v > 0)]}")
        if any(b <= a for a, b in zip(f, f[1:])):
            raise ValueError("offsets must increase strictly: sort the points and give each offset once")
        if not all(math.isfinite(v) for v in lv):
            raise ValueError("levels are finite, in dBc/Hz")
        if self.carrier_hz is None:
            raise ValueError("a phase-noise profile needs carrier_hz, the frequency of the clock it describes: it turns phase "
                             "into time")
        f0 = float(self.carrier_hz)
        if not (math.isfinite(f0) and f0 > 0):
            raise ValueError(f"carrier_hz is positive and finite, not {self.carrier_hz!r}")
        if self.point not in POINTS:
            raise ValueError(f"point is one of {POINTS}, not {self.point!r}")
        if self.beyond not in BEYOND:
            raise ValueError(f"beyond is one of {BEYOND}, not {self.beyond!r}")
        spurs = []
        for s in self.spurs:
            if len(s) != 2:
                raise ValueError("a spur is (offset_hz, dBc)")
            fs, ps = float(s[0]), float(s[1])
            if not (math.isfinite(fs) and fs > 0 and math.isfinite(ps)):
                raise ValueError(f"a spur's offset is positive and finite and its level finite, not {s!r}")
            spurs.append((fs, ps))
        spurs.sort()
        if any(b[0] == a[0] for a, b in zip(spurs, spurs[1:])):
            raise ValueError("two spurs at one offset: give their sum as one")
        object.__setattr__(self, "offsets_hz", f)
        object.__setattr__(self, "levels_dbc_hz", lv)
        object.__setattr__(self, "carrier_hz", f0)
        object.__setattr__(self, "spurs", tuple(spurs))
        object.__setattr__(self, "source", str(self.source))
        fa = np.asarray(f)
        la = np.asarray(lv)
        object.__setattr__(self, "_f", fa)
        object.__setattr__(self, "_s", 2.0 * 10.0 ** (la / 10.0))
        object.__setattr__(self, "_alpha", np.diff(la) / (10.0 * np.diff(np.log10(fa))) if fa.size > 1 else np.zeros(0))

    # ------------------------------------------------------------------ the four ways in

    @classmethod
    def from_points(cls, points, carrier_hz, *, point="output", beyond="flat", spurs=(), source="anchor points"):
        """A profile from anchor points ``(offset_hz, dBc/Hz)``, in any order.

        Parameters
        ----------
        points : sequence of (float, float)
        carrier_hz : float
        point, beyond, spurs, source
            As :class:`PhaseNoiseProfile`.

        Returns
        -------
        PhaseNoiseProfile

        Raises
        ------
        ValueError
            A point that is not a pair, two points at one offset, or anything :class:`PhaseNoiseProfile` refuses.

        Examples
        --------
        >>> PhaseNoiseProfile.from_points([(1e6, -120.0), (1e4, -100.0)], 1e9).offsets_hz
        (10000.0, 1000000.0)
        """
        rows = [tuple(p) for p in points]
        if any(len(r) != 2 for r in rows):
            raise ValueError("an anchor point is (offset_hz, dBc/Hz)")
        rows = sorted((float(a), float(b)) for a, b in rows)
        if any(b[0] == a[0] for a, b in zip(rows, rows[1:])):
            raise ValueError("two anchor points at one offset")
        return cls(tuple(r[0] for r in rows), tuple(r[1] for r in rows), carrier_hz, point=point, beyond=beyond, spurs=spurs,
                   source=source)

    @classmethod
    def from_file(cls, path, carrier_hz=None, *, unit="dBc/Hz", point="output", beyond=None, spurs=(), source=None):
        """A profile from a two-column text file: offset in Hz, then the level.

        Parameters
        ----------
        path : str or path-like
        carrier_hz : float
            f_0 of the clock the trace was measured on: a trace of phase alone does not say it. A laser's: its optical carrier
            c / lambda.
        unit : {"dBc/Hz", "rad2/Hz", "Hz2/Hz"}, default "dBc/Hz"
            The second column: L(f), S_phi(f) one-sided (turned to L = 10 log10(S_phi / 2)), or a laser's frequency noise
            S_nu(f) one-sided in Hz^2/Hz (turned to L = 10 log10(S_nu / (2 f^2)), as :meth:`from_frequency_noise`).
        beyond : {"flat", "flicker_fm", "white_fm"}, optional
            As :class:`PhaseNoiseProfile`. None: ``"white_fm"`` for a frequency-noise file (``unit="Hz2/Hz"``, a laser's, as
            :meth:`from_frequency_noise` takes it), ``"flat"`` for the others (a clock's).
        point, spurs
            As :class:`PhaseNoiseProfile`. A trace's spurs are not found for you: list them here, as tones.
        source : str, optional
            Default: the file's name.

        Returns
        -------
        PhaseNoiseProfile

        Raises
        ------
        ValueError
            No carrier, an unknown unit, no rows, a row after the first that is not two numbers, a value that is not finite,
            an offset that is not positive, two rows at one offset, or (rad2/Hz) a density that is not positive.

        Notes
        -----
        Columns are separated by commas, semicolons, tabs or spaces; Windows, Unix and old Mac line ends are all read, and a
        UTF-8 byte-order mark is skipped. Blank lines and lines starting with ``#``, ``%``, ``!`` or ``//`` are comments, as is
        anything after a ``#``. Lines before the first row of numbers that do not start with a number are a header and are skipped;
        any other line that is not two numbers is refused. Rows are sorted by offset. A ``.json`` file holds a list of pairs, or
        an object with one under ``"points"``.

        Examples
        --------
        >>> import tempfile, os
        >>> d = tempfile.mkdtemp()
        >>> fn = os.path.join(d, "pn.csv")
        >>> with open(fn, "w", newline="") as fh:
        ...     _ = fh.write("Offset (Hz),Phase noise (dBc/Hz)\\r\\n1e5,-110\\r\\n1e3,-90\\r\\n")
        >>> PhaseNoiseProfile.from_file(fn, 156.25e6).levels_dbc_hz
        (-90.0, -110.0)
        """
        path = Path(path)
        if carrier_hz is None:
            raise ValueError(f"{path.name}: give carrier_hz, the frequency of the clock the trace was measured on")
        if unit not in FILE_UNITS:
            raise ValueError(f"unit is one of {FILE_UNITS}, not {unit!r}")
        rows = _read_table(path, positive_unit={"dBc/Hz": None, "rad2/Hz": "rad^2/Hz", "Hz2/Hz": "Hz^2/Hz"}[unit])
        if unit == "dBc/Hz":
            levels = [v for _, v in rows]
        elif unit == "rad2/Hz":
            levels = [10.0 * math.log10(v / 2.0) for _, v in rows]
        else:
            levels = [10.0 * math.log10(v / (2.0 * f * f)) for f, v in rows]
        if beyond is None:
            beyond = "white_fm" if unit == "Hz2/Hz" else "flat"
        return cls(tuple(r[0] for r in rows), tuple(levels), carrier_hz, point=point, beyond=beyond, spurs=spurs,
                   source=f"file {path.name}" if source is None else source)

    @classmethod
    def from_linewidth(cls, linewidth_hz, carrier_hz, *, at_hz=1e6, point="output", source=None):
        """A laser's phase noise from its linewidth: white frequency noise of Delta_nu / pi Hz^2/Hz.

        The Wiener phase of a Lorentzian line of full width Delta_nu has S_phi(f) = (Delta_nu / pi) / f^2, so
        L(f) = (Delta_nu / pi) / (2 f^2): -68.0 dBc/Hz at 1 MHz for 1 MHz, falling 20 dB per decade. One point at ``at_hz``,
        extended both ways as white frequency noise (``beyond="white_fm"``), so the profile is that line at every offset; a laser
        given it draws the same phase as ``linewidth_hz=Delta_nu`` (to the rounding of the level's logarithm).

        Parameters
        ----------
        linewidth_hz : float
            Delta_nu, the Lorentzian full width at half maximum, Hz, more than 0.
        carrier_hz : float
            The optical carrier c / lambda (the laser's :attr:`~linkelf.blocks.optical.CwLaser.carrier_hz`).
        at_hz : float, default 1e6
            Where the one point sits; any offset gives the same profile.
        point, source
            As :class:`PhaseNoiseProfile`; ``source`` defaults to the linewidth.

        Returns
        -------
        PhaseNoiseProfile

        Raises
        ------
        ValueError
            A linewidth or offset that is not positive and finite, or what :class:`PhaseNoiseProfile` refuses.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_linewidth(1e6, 228.85e12)
        >>> round(float(p.l_dbc_hz(1e6)), 2), round(float(p.l_dbc_hz(1e7)), 2), p.beyond
        (-67.98, -87.98, 'white_fm')
        >>> round(p.white_fm_linewidth_hz / 1e6, 12)
        1.0
        """
        lw, at = float(linewidth_hz), float(at_hz)
        if not (math.isfinite(lw) and lw > 0 and math.isfinite(at) and at > 0):
            raise ValueError(f"a linewidth and its offset are positive and finite, not {linewidth_hz!r} at {at_hz!r}")
        level = 10.0 * math.log10(lw / math.pi / (2.0 * at * at))
        return cls((at,), (level,), carrier_hz, point=point, beyond="white_fm",
                   source=f"linewidth {lw:g} Hz (white frequency noise)" if source is None else source)

    @classmethod
    def from_frequency_noise(cls, points, carrier_hz, *, point="output", beyond="white_fm", spurs=(), source="frequency noise"):
        """A laser's phase noise from its frequency-noise spectrum: points ``(f_hz, S_nu in Hz^2/Hz)``, one-sided.

        S_phi(f) = S_nu(f) / f^2, so L(f) = 10 log10(S_nu / (2 f^2)). Straight lines of L in dB against log frequency are straight
        lines of S_nu too, so the spectrum keeps its shape between its points (a relaxation-oscillation peak given by a few
        points). Beyond its points it extends as white frequency noise by default (``"white_fm"``): S_nu held at its end values. A
        flat white floor Delta_nu / pi is a linewidth Delta_nu (:meth:`from_linewidth`).

        Parameters
        ----------
        points : sequence of (float, float)
            ``(f_hz, S_nu)``, any order; f and S_nu positive.
        carrier_hz : float
            The optical carrier c / lambda.
        point, beyond, spurs, source
            As :class:`PhaseNoiseProfile`.

        Returns
        -------
        PhaseNoiseProfile

        Raises
        ------
        ValueError
            A point that is not a pair, two points at one frequency, a density that is not positive and finite, or what
            :class:`PhaseNoiseProfile` refuses.

        Examples
        --------
        White frequency noise of 1 MHz / pi with a 1/f term equal to it at 1 MHz (flicker frequency noise):

        >>> f = np.geomspace(1e4, 1e9, 6)
        >>> p = PhaseNoiseProfile.from_frequency_noise(list(zip(f, 1e6 / np.pi * (1 + 1e6 / f))), 228.85e12)
        >>> np.round(p.frequency_noise([1e6, 1e9]) / (1e6 / np.pi), 4).tolist()
        [2.0, 1.001]
        >>> p.white_fm_linewidth_hz is None
        True
        """
        rows = [tuple(p) for p in points]
        if any(len(r) != 2 for r in rows):
            raise ValueError("a frequency-noise point is (f_hz, Hz^2/Hz)")
        rows = sorted((float(a), float(b)) for a, b in rows)
        if any(b[0] == a[0] for a, b in zip(rows, rows[1:])):
            raise ValueError("two frequency-noise points at one frequency")
        if not all(math.isfinite(f) and f > 0 and math.isfinite(s) and s > 0 for f, s in rows):
            raise ValueError("a frequency-noise point's frequency and density are positive and finite")
        return cls(tuple(f for f, _ in rows), tuple(10.0 * math.log10(s / (2.0 * f * f)) for f, s in rows), carrier_hz,
                   point=point, beyond=beyond, spurs=spurs, source=source)

    @classmethod
    def from_power_law(cls, l2_dbc_hz, at_hz, carrier_hz, *, f_lo_hz, f_hi_hz, flicker_corner_hz=0.0, floor_dbc_hz=None,
                       points_per_decade=50, point="output", beyond="flat", spurs=(), source=None):
        """A profile from the power-law form of an oscillator: 1/f^3, 1/f^2 and a flat floor, tabulated over a range.

        S_phi(f) = h_2 / f^2 (1 + f_c / f) + h_0, with h_2 = 2 * 10^(L_2 / 10) f_2^2 (the 1/f^2 term alone is L_2 at f_2), the
        1/f^3 term h_2 f_c / f^3 equal to it at the flicker corner f_c (so L is 3.01 dB above the 1/f^2 line there), and
        h_0 = 2 * 10^(L_floor / 10). This is Leeson's form of an oscillator's phase noise (D. B. Leeson, "A simple model of
        feedback oscillator noise spectrum", Proc. IEEE 54(2), 1966) with its 1/f^2 level stated at an offset.

        Parameters
        ----------
        l2_dbc_hz : float
            The 1/f^2 term's level at ``at_hz``, dBc/Hz.
        at_hz : float
        carrier_hz : float
        f_lo_hz, f_hi_hz : float
            The range tabulated: the profile's points, and so ``covers_hz``.
        flicker_corner_hz : float, default 0
            f_c; 0 for no 1/f^3 term.
        floor_dbc_hz : float, optional
            The floor; None for none.
        points_per_decade : int, default 50
            The table's density. Log-log interpolation between its points departs most where two terms are equal, by
            (h^2 / 8) 2.5 ln(10) (da)^2 dB for points h decades apart and slopes da apart: at 50 per decade 0.0012 dB where a
            1/f^2 term meets the floor, 0.0026 dB where a 1/f^3 term does.
        point, beyond, spurs
            As :class:`PhaseNoiseProfile`.
        source : str, optional
            Default: the form and its numbers.

        Returns
        -------
        PhaseNoiseProfile

        Raises
        ------
        ValueError
            A range that is not positive and increasing, a level or offset that is not finite and positive, a negative corner,
            or fewer than one point per decade.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_power_law(-100.0, 1e5, 1e9, f_lo_hz=1e3, f_hi_hz=1e8, flicker_corner_hz=1e4,
        ...                                      floor_dbc_hz=-150.0)
        >>> round(float(p.l_dbc_hz(1e4)) - (-100.0 + 20.0), 2)      # +3.01 dB at the corner over the 1/f^2 line
        3.01
        """
        if not (math.isfinite(l2_dbc_hz) and at_hz > 0 and math.isfinite(at_hz)):
            raise ValueError("the 1/f^2 level is finite and its offset positive and finite")
        if not (0 < f_lo_hz < f_hi_hz < math.inf):
            raise ValueError(f"the range is 0 < f_lo_hz < f_hi_hz, finite, not {f_lo_hz!r} to {f_hi_hz!r}")
        if not (flicker_corner_hz >= 0 and math.isfinite(flicker_corner_hz)):
            raise ValueError("the flicker corner is 0 or positive, finite")
        if floor_dbc_hz is not None and not math.isfinite(floor_dbc_hz):
            raise ValueError("the floor is finite dBc/Hz, or None")
        if not points_per_decade >= 1:
            raise ValueError("at least one point per decade")
        h2 = 2.0 * 10.0 ** (float(l2_dbc_hz) / 10.0) * float(at_hz) ** 2
        h0 = 0.0 if floor_dbc_hz is None else 2.0 * 10.0 ** (float(floor_dbc_hz) / 10.0)
        n = max(2, int(math.ceil(points_per_decade * math.log10(f_hi_hz / f_lo_hz))) + 1)
        f = np.geomspace(float(f_lo_hz), float(f_hi_hz), n)
        s = h2 / f**2 * (1.0 + float(flicker_corner_hz) / f) + h0
        if source is None:
            source = (f"power law: L_2 {l2_dbc_hz:g} dBc/Hz at {at_hz:g} Hz, flicker corner {flicker_corner_hz:g} Hz, floor "
                      f"{'none' if floor_dbc_hz is None else f'{floor_dbc_hz:g} dBc/Hz'}")
        return cls(tuple(f), tuple(10.0 * np.log10(s / 2.0)), carrier_hz, point=point, beyond=beyond, spurs=spurs, source=source)

    # ------------------------------------------------------------------ the curve

    @property
    def covers_hz(self) -> tuple:
        """``(first, last)``: the offsets the profile's points cover. Beyond them the profile is extended by ``beyond``."""
        return (self.offsets_hz[0], self.offsets_hz[-1])

    def ui_per_rad(self, f_baud_hz: float) -> float:
        """UI per radian of this clock's phase at a symbol rate: f_baud / (2 pi f_0)."""
        if not f_baud_hz > 0:
            raise ValueError("f_baud_hz is positive")
        return float(f_baud_hz) / (2 * math.pi * self.carrier_hz)

    def l_dbc_hz(self, f_hz) -> np.ndarray:
        """L(f) in dBc/Hz: straight lines in dB against log frequency between the points, and ``beyond`` outside them.

        Parameters
        ----------
        f_hz : array_like
            Offsets, 0 or above. At 0 a flat rule gives the first level, and the flicker-FM and white-FM rules +inf.

        Returns
        -------
        numpy.ndarray

        Raises
        ------
        ValueError
            A negative offset.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_points([(1e3, -90.0), (1e5, -110.0)], 1e9, beyond="flicker_fm")
        >>> p.l_dbc_hz([1e1, 1e3, 1e7]).tolist()                # -30 dB per decade below, flat above
        [-30.0, -90.0, -110.0]
        >>> PhaseNoiseProfile.from_points([(1e3, -90.0), (1e5, -110.0)], 1e9, beyond="white_fm").l_dbc_hz([1e1, 1e7]).tolist()
        [-50.0, -150.0]
        """
        f = np.asarray(f_hz, dtype=float)
        if np.any(f < 0) or np.any(np.isnan(f)):
            raise ValueError("offsets are 0 or positive")
        lv = np.asarray(self.levels_dbc_hz)
        with np.errstate(divide="ignore", invalid="ignore"):
            logf = np.log10(f)
            out = np.interp(logf, np.log10(self._f), lv)                   # np.interp holds the ends: the flat rule
            if self.beyond == "flicker_fm":
                low = f < self._f[0]
                out = np.where(low, lv[0] + 10.0 * _BELOW_FLICKER_FM * (logf - math.log10(self._f[0])), out)
            elif self.beyond == "white_fm":
                out = np.where(f < self._f[0], lv[0] + 10.0 * _WHITE_FM * (logf - math.log10(self._f[0])), out)
                out = np.where(f > self._f[-1], lv[-1] + 10.0 * _WHITE_FM * (logf - math.log10(self._f[-1])), out)
        return out

    def s_phi(self, f_hz) -> np.ndarray:
        """The phase's one-sided density S_phi(f) = 2 * 10^(L(f) / 10), in rad^2/Hz.

        Examples
        --------
        >>> PhaseNoiseProfile.from_points([(1e6, -100.0)], 1e9).s_phi([1e6]).tolist()
        [2e-10]
        """
        return 2.0 * 10.0 ** (self.l_dbc_hz(f_hz) / 10.0)

    def timing_psd(self, f_hz, f_baud_hz) -> np.ndarray:
        """The timing density S_UI(f) = S_phi(f) (f_baud / (2 pi f_0))^2, one-sided, in UI^2/Hz.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_points([(1e6, -100.0)], 1e9)
        >>> float(p.timing_psd([1e6], 2 * np.pi * 1e9)[0]) == float(p.s_phi([1e6])[0])     # one UI per radian
        True
        """
        return self.s_phi(f_hz) * self.ui_per_rad(f_baud_hz) ** 2

    def frequency_noise(self, f_hz) -> np.ndarray:
        """A laser's frequency noise S_nu(f) = f^2 S_phi(f), one-sided, in Hz^2/Hz: the density of
        delta_nu = phi' / (2 pi), the carrier's frequency offset.

        Parameters
        ----------
        f_hz : array_like
            Offsets, 0 or above. At 0 the white-FM rule gives the first point's S_nu, the flat rule 0 and the flicker-FM rule +inf.

        Returns
        -------
        numpy.ndarray

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_linewidth(2e6, 228.85e12)
        >>> np.round(p.frequency_noise([0.0, 1e3, 1e9]) * np.pi / 2e6, 12).tolist()       # Delta_nu / pi at every offset
        [1.0, 1.0, 1.0]
        """
        f = np.asarray(f_hz, dtype=float)
        s = self.s_phi(f)
        with np.errstate(invalid="ignore"):
            out = np.where(f > 0, f * f * s, 0.0)
        if self.beyond == "white_fm":
            out = np.where(f < self._f[0], float(self._f[0] ** 2 * self._s[0]), out)
        elif self.beyond == "flicker_fm":
            out = np.where(f == 0, math.inf, out)
        return out

    @property
    def white_fm_linewidth_hz(self) -> float | None:
        """The linewidth Delta_nu = pi S_nu where the profile is white frequency noise at every offset (``beyond="white_fm"`` and
        every segment falling 20 dB per decade, as :meth:`from_linewidth` gives), else None. A laser given such a profile draws
        the linewidth's Wiener phase.

        Examples
        --------
        >>> PhaseNoiseProfile.from_points([(1e6, -67.98)], 1e9, beyond="white_fm").white_fm_linewidth_hz > 0
        True
        >>> PhaseNoiseProfile.from_points([(1e6, -67.98)], 1e9).white_fm_linewidth_hz is None              # flat beyond
        True
        """
        if self.beyond != "white_fm" or np.any(np.abs(self._alpha - _WHITE_FM) > _WHITE_FM_TOL):
            return None
        return float(math.pi * self._f[0] ** 2 * self._s[0])

    # ------------------------------------------------------------------ integrals

    def _pieces(self) -> list:
        """Every power-law piece of S_phi from 0 to inf: ``(lo, hi, f_ref, s_ref, alpha)``, S = s_ref (f / f_ref)^alpha."""
        f, s = self._f, self._s
        below = {"flat": 0.0, "flicker_fm": _BELOW_FLICKER_FM, "white_fm": _WHITE_FM}[self.beyond]
        out = [(0.0, float(f[0]), float(f[0]), float(s[0]), below)]
        out += [(float(f[i]), float(f[i + 1]), float(f[i]), float(s[i]), float(self._alpha[i])) for i in range(f.size - 1)]
        out.append((float(f[-1]), math.inf, float(f[-1]), float(s[-1]), _WHITE_FM if self.beyond == "white_fm" else 0.0))
        return out

    def _variance_rad2(self, f_lo, f_hi, *, beyond_only=False) -> float:
        lo, hi = float(f_lo), float(f_hi)
        if not (0 <= lo < hi) or math.isnan(hi):
            raise ValueError(f"a band is 0 <= f_lo < f_hi, not {f_lo!r} to {f_hi!r}")
        pieces = self._pieces()
        if beyond_only:
            pieces = [pieces[0], pieces[-1]]
        total = sum(_power_integral(s, fr, a, max(lo, a_), min(hi, b_)) for a_, b_, fr, s, a in pieces)
        if math.isinf(total):
            if lo == 0 and self.beyond == "flicker_fm":
                raise ValueError("with beyond='flicker_fm' the profile rises as 1/f^3 below its first point, and its variance from "
                                 "0 Hz diverges: give f_lo above 0")
            if lo == 0 and self.beyond == "white_fm":
                raise ValueError("with beyond='white_fm' the profile rises as 1/f^2 below its first point (a laser's phase is a "
                                 "random walk), and its variance from 0 Hz diverges: give f_lo above 0")
            raise ValueError("the profile is flat above its last point, a floor with no end: give a finite f_hi")
        return float(total)

    def rms(self, f_lo, f_hi, unit="UI", f_baud_hz=None, *, spurs=False) -> float:
        """The RMS of the clock's phase noise over a band of offsets, in closed form.

        Each segment is a power law and each piece beyond the points flat or 1/f^3, so the variance is the sum of their
        integrals, int s_i (f / f_i)^a df = s_i f_i ((f_b / f_i)^(a + 1) - (f_a / f_i)^(a + 1)) / (a + 1), or s_i f_i ln(f_b / f_a) at
        a = -1. A 1/f^2 segment S_phi = h_2 / f^2 gives h_2 (1 / f_1 - 1 / f_2), a flat one its level times the band.

        Parameters
        ----------
        f_lo, f_hi : float
            The band, 0 <= f_lo < f_hi.
        unit : {"UI", "s", "rad"}, default "UI"
            Of the result: UI at ``f_baud_hz``, seconds, or radians of this clock's phase.
        f_baud_hz : float, optional
            Needed for UI.
        spurs : bool, default False
            Add the spurs inside the band, each beta^2 / 2 = 2 * 10^(P / 10) rad^2.

        Returns
        -------
        float

        Raises
        ------
        ValueError
            A bad band, an unknown unit, UI with no symbol rate, or a band whose variance diverges (from 0 Hz under
            the flicker-FM rule, to an infinite f_hi over the floor).

        Examples
        --------
        A 1/f^2 segment from 1 kHz to 1 MHz on a 1 GHz clock (-60 dBc/Hz at 1 kHz, so h_2 = 2e-6 * 1e6 rad^2 Hz):

        >>> p = PhaseNoiseProfile.from_points([(1e3, -60.0), (1e6, -120.0)], 1e9)
        >>> round(p.rms(1e3, 1e6, "rad") ** 2 / (2.0 * (1e-3 - 1e-6)), 12)
        1.0
        """
        var = self._variance_rad2(f_lo, f_hi)
        if spurs:
            var += sum(2.0 * 10.0 ** (ps / 10.0) for fs, ps in self.spurs if f_lo <= fs <= f_hi)
        sigma = math.sqrt(var)
        if unit == "rad":
            return sigma
        if unit == "s":
            return sigma / (2 * math.pi * self.carrier_hz)
        if unit == "UI":
            if f_baud_hz is None:
                raise ValueError("an RMS in UI needs f_baud_hz")
            return sigma * self.ui_per_rad(f_baud_hz)
        raise ValueError(f"unit is 'UI', 's' or 'rad', not {unit!r}")

    def share_beyond(self, f_lo, f_hi) -> float:
        """The fraction of the variance over a band that comes from outside the profile's first and last points, where it is
        extended by ``beyond`` rather than given.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_points([(1e3, -100.0), (1e6, -100.0)], 1e9)
        >>> round(p.share_beyond(0.0, 2e6), 12)                 # flat: 0 to 1 kHz and 1 to 2 MHz of a 2 MHz band
        0.5005
        """
        total = self._variance_rad2(f_lo, f_hi)
        return self._variance_rad2(f_lo, f_hi, beyond_only=True) / total if total > 0 else 0.0

    # ------------------------------------------------------------------ into the engines

    def _check_output(self, what: str) -> None:
        if self.point != "output":
            raise ValueError(f"{what}: this profile describes the clock's {self.point}, and the engines take its output; a "
                             f"{self.point} curve becomes the output only through the PLL model (linkelf.core.noise.pll.pll_noise)")

    def spur_jitter(self, f_baud_hz) -> PeriodicJitter:
        """The spurs as tones of timing jitter in UI, for a block's ``jitter_extra``.

        Each spur of P dBc at offset f is a phase modulation of peak beta = 2 * 10^(P / 20) rad, so a tone of
        beta f_baud / (2 pi f_0) UI at f. Spurs above f_baud / 2 are left out, as is the noise there: the engines carry jitter at
        one value per UI.

        Parameters
        ----------
        f_baud_hz : float

        Returns
        -------
        PeriodicJitter
            Its tones ``(amplitude_ui, f_hz)``; none when there are no spurs.

        Raises
        ------
        ValueError
            A profile of a point other than the clock's output.

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_points([(1e6, -120.0)], 26.5625e9, spurs=[(156.25e6, -60.0)])
        >>> t = p.spur_jitter(53.125e9).tones[0]
        >>> round(t[0] / (2e-3 / np.pi), 12), t[1]              # beta = 2e-3 rad, 1 / pi UI per radian at half rate
        (1.0, 156250000.0)
        """
        self._check_output("spur_jitter")
        k = self.ui_per_rad(f_baud_hz)
        return PeriodicJitter(tuple((2.0 * 10.0 ** (ps / 20.0) * k, fs) for fs, ps in self.spurs if fs <= f_baud_hz / 2))

    def timing_source(self, name, f_baud_hz, *, points_per_decade=200, f_min_hz=None) -> PhaseNoiseSource:
        """The profile as a timing noise source in UI^2/Hz, for a :class:`~linkelf.blocks.receiver.Sampler`'s or a
        :class:`~linkelf.blocks.transmitter.PamTransmitter`'s ``jitter_sources``.

        Parameters
        ----------
        name : str
            The source's id.
        f_baud_hz : float
        points_per_decade : int, default 200
            The table's density, log-spaced from ``f_min_hz`` to f_baud / 2, with every point of the profile inside that range.
            Both engines read a table linearly between its points; on a power-law segment that overstates the variance by about
            a (a + 1) (ln r)^2 / 12 for S ~ f^-a and a ratio r between points: at 200 per decade 1.3e-4 of a 1/f^3 segment's
            variance and 6.6e-5 of a 1/f^2 segment's.
        f_min_hz : float, optional
            The table's first frequency, below which both engines hold its first value. Default: the first point under the flat
            rule, which then holds exactly what the profile says; a hundredth of it under the flicker-FM rule, whose 1/f^3 has no
            finite variance from 0 Hz and is cut there, and under the white-FM rule, whose 1/f^2 has none either.

        Returns
        -------
        PhaseNoiseSource
            Spectrum in UI^2/Hz up to f_baud / 2; the spurs are not in it (:meth:`spur_jitter`).

        Raises
        ------
        ValueError
            A profile of a point other than the clock's output, fewer than one point per decade, or a first frequency that is
            not positive.

        Notes
        -----
        The band stops at f_baud / 2: a clock is read once per UI, so offsets above it would fold into the band, and a flat
        floor to every offset has no finite variance. The statistical engine integrates the table over 0 to f_baud / 2; the
        time domain's jitter generator follows it down to its lowest frequency (:func:`shaper_note`).

        Examples
        --------
        >>> p = PhaseNoiseProfile.from_points([(1e4, -100.0), (1e6, -120.0), (1e8, -150.0)], 26.5625e9)
        >>> src = p.timing_source("pll", 53.125e9)
        >>> src.quantity, src.spectrum.unit, src.covers_hz, float(src.spectrum.f_hz[-1]) == 53.125e9 / 2
        ('timing', 'UI^2/Hz', (10000.0, 100000000.0), True)
        """
        self._check_output("timing_source")
        if not points_per_decade >= 1:
            raise ValueError("at least one point per decade")
        nyq = float(f_baud_hz) / 2
        lo = (self._f[0] if self.beyond == "flat" else self._f[0] / 100.0) if f_min_hz is None else float(f_min_hz)
        if not lo > 0:
            raise ValueError("f_min_hz is positive")
        lo = min(lo, nyq / 2)
        n = max(2, int(math.ceil(points_per_decade * math.log10(nyq / lo))) + 1)
        knots = self._f[(self._f > lo) & (self._f < nyq)]
        grid = np.geomspace(lo, nyq, n)
        if knots.size:                                   # the points themselves, in place of grid points within 1e-9 of them
            near = np.min(np.abs(np.log(grid[:, None] / knots[None, :])), axis=1) < 1e-9
            grid = np.unique(np.r_[grid[~near], knots])
        grid[0], grid[-1] = lo, nyq
        return PhaseNoiseSource(str(name), "timing", Spectrum(grid, self.timing_psd(grid, f_baud_hz), "UI^2/Hz"), None,
                                covers_hz=self.covers_hz, beyond=self.beyond, profile_source=self.source,
                                supply_parts=tuple(self.supply_parts))


# ------------------------------------------------------------------ tabulated spectra

def spectrum_variance(f_hz, psd, f_lo=0.0, f_hi=math.inf, weight=None, *, points_per_decade=400) -> float:
    """The variance of a tabulated one-sided density over a band, optionally weighted, as both engines read a table.

    A table is read linearly between its points, held at its first value below the first point and 0 above the last (as
    :mod:`~linkelf.core.noise.declarations` and the time-domain shaper read one).

    Parameters
    ----------
    f_hz, psd : array_like
        The table: increasing frequencies and the density on them (unit^2/Hz).
    f_lo, f_hi : float, default 0 and inf
        The band.
    weight : callable, optional
        ``weight(f) -> array``, a power transfer such as a clock recovery's |1 - H(f)|^2. None: the integral is exact for the
        table (the trapezoid on its own points). Given: the trapezoid of density times weight on the table's points and
        ``points_per_decade`` log-spaced points from 1e-12 of the band's top, second order in the weight's curvature.
    points_per_decade : int, default 400

    Returns
    -------
    float

    Raises
    ------
    ValueError
        A table that is empty, of two sizes, not increasing or with a negative density.

    Examples
    --------
    >>> spectrum_variance([1.0, 3.0], [2.0, 2.0])               # 2 held from 0 to 1, then 2 to 3
    6.0
    >>> round(spectrum_variance([1.0, 3.0], [2.0, 2.0], 0.0, 3.0, weight=lambda f: f / 3.0), 9)
    3.0
    """
    f = np.asarray(f_hz, dtype=float).ravel()
    s = np.asarray(psd, dtype=float).ravel()
    if f.size == 0 or f.size != s.size:
        raise ValueError("a table needs as many densities as frequencies, at least one")
    if np.any(np.diff(f) <= 0) or f[0] < 0:
        raise ValueError("a table's frequencies are 0 or above and increase strictly")
    if np.any(s < 0) or not np.all(np.isfinite(s)):
        raise ValueError("a density is finite and not negative")
    lo, hi = max(float(f_lo), 0.0), min(float(f_hi), float(f[-1]))
    if not hi > lo:
        return 0.0
    if weight is None:
        total = float(s[0]) * max(0.0, min(hi, float(f[0])) - lo)                   # held below the first point
        a = max(lo, float(f[0]))
        if hi > a:
            x = np.r_[a, f[(f > a) & (f < hi)], hi]
            total += float(np.trapezoid(np.interp(x, f, s), x))
        return total
    bottom = max(lo, hi * 1e-12)
    n = max(2, int(math.ceil(points_per_decade * math.log10(hi / bottom))) + 1)
    x = np.unique(np.r_[lo, np.geomspace(bottom, hi, n), f[(f > lo) & (f < hi)], hi])
    w = np.asarray(weight(x), dtype=float).real * np.ones(x.size)
    return float(np.trapezoid(np.interp(x, f, s) * w, x))


def _shaper_n_fft() -> int:
    """The resolution of the time-domain jitter shaper for a timing source: the default ``n_fft`` of
    :func:`~linkelf.core.noise.streams.noise_source_stream`, which :func:`~linkelf.core.noise.streams.jitter_new` uses."""
    import inspect

    from linkelf.core.noise.streams import noise_source_stream

    return int(inspect.signature(noise_source_stream).parameters["n_fft"].default)


def shaper_note(source, f_baud_hz, n_fft=None, f_min_hz=None) -> str | None:
    """A warning when the time-domain jitter generator leaves out a significant part of a timing spectrum: None when it does not.

    The generator is chosen by :func:`~linkelf.core.noise.streams.noise_source_stream`. A spectrum with a point between 0 and the
    single-rate shaper's first bin f_baud / n_fft goes to the multirate stream
    (:func:`~linkelf.core.noise.streams.multirate_noise_new`), which follows it from its lowest frequency f_min (by default
    f_baud / 2^24) to f_baud / 2 and leaves out the variance below f_min, reported on the stream as ``omitted_variance``: a run
    much shorter than f_baud / f_min UI cannot tell that part from a fixed sampling phase. The note is given when the part left
    out is more than :data:`SHARE_REPORTED` of the spectrum's variance. Any other spectrum goes to the single-rate shaper
    (:func:`~linkelf.core.noise.streams.gaussian_noise_new`), which samples it at k f_baud / n_fft and holds the density at its
    value at 0 Hz over the first half bin; with no point below the first bin the table is a straight line there, and the note
    is given when more than :data:`SHARE_REPORTED` of the variance lies below the first bin, saying what the shaper realizes.

    Parameters
    ----------
    source : NoiseSource
        A timing source; one with no spectrum gets no note.
    f_baud_hz : float
    n_fft : int, optional
        Default: the generator's own (4096 today).
    f_min_hz : float, optional
        The multirate stream's lowest frequency; default its own.

    Returns
    -------
    str or None

    Raises
    ------
    ValueError
        What :func:`~linkelf.core.noise.streams.multirate_noise_new` refuses (an ``n_fft`` too small for it, an ``f_min_hz`` out of
        its range).

    Examples
    --------
    >>> p = PhaseNoiseProfile.from_points([(1e3, -60.0), (1e5, -110.0), (1e7, -140.0)], 26.5625e9)
    >>> shaper_note(p.timing_source("pll", 53.125e9), 53.125e9).split(":")[1].strip()[:45]
    '76% of its jitter variance lies below 3166 Hz'
    >>> p = PhaseNoiseProfile.from_points([(1e3, -80.0), (1e6, -110.0), (1e7, -140.0)], 26.5625e9)
    >>> shaper_note(p.timing_source("pll", 53.125e9), 53.125e9) is None          # 5 % below f_min
    True
    >>> shaper_note(PhaseNoiseProfile.from_points([(1e8, -140.0)], 26.5625e9).timing_source("w", 53.125e9), 53.125e9) is None
    True
    """
    if getattr(source, "spectrum", None) is None:
        return None
    from linkelf.core.noise.streams import multirate_noise_new

    n = _shaper_n_fft() if n_fft is None else int(n_fft)
    f, s = source.spectrum.f_hz, source.spectrum.psd
    f1, nyq = float(f_baud_hz) / n, float(f_baud_hz) / 2
    if np.any((f > 0) & (f < f1)):
        stream = multirate_noise_new(f, s, float(f_baud_hz), np.random.default_rng(0), n_fft=n, f_min_hz=f_min_hz)
        total = stream.variance + stream.omitted_variance
        if not total > 0 or stream.omitted_variance / total <= SHARE_REPORTED:
            return None
        return (f"{source.source_id}: {stream.omitted_variance / total:.0%} of its jitter variance lies below "
                f"{stream.f_min_hz:.4g} Hz, the lowest frequency the time-domain jitter generator synthesizes: "
                f"{math.sqrt(stream.omitted_variance):.3g} UI rms is left out, which a run much shorter than "
                f"{float(f_baud_hz) / stream.f_min_hz:.3g} UI cannot tell from a fixed sampling phase")
    total = spectrum_variance(f, s, 0.0, nyq)
    below = spectrum_variance(f, s, 0.0, f1)
    if not total > 0 or below / total <= SHARE_REPORTED:
        return None
    held = float(np.interp(0.0, f, s)) * f1 / 2
    true = spectrum_variance(f, s, 0.0, f1 / 2)
    return (f"{source.source_id}: {below / total:.0%} of its jitter variance lies below {f1:.4g} Hz, the first bin of the "
            f"time-domain jitter shaper (f_baud / {n}), which does not follow the spectrum there: it holds the density at its "
            f"value at 0 Hz over the first half bin, {math.sqrt(held):.3g} UI rms where the spectrum has {math.sqrt(true):.3g} "
            "UI rms; a table with a point below the first bin is synthesized by the multirate generator instead")
