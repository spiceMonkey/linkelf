"""A phase interpolator's code-to-phase table: its resolution, its integral and differential nonlinearity, and its rotation under a
frequency offset.

A clock recovery loop (:mod:`linkelf.core.signal.dsp.cdr`) steers the phase interpolator by a code, and the interpolator applies that
code's phase to the sampling clock. An ideal interpolator applies the code times its step. A real one misses it by an error that
depends on the code and repeats once per turn of its input clock, its integral nonlinearity (INL):

    phase(c) = c Delta + e(c mod N),

with Delta the step in UI, N the codes per turn and e the table, in UI, over one turn. The loop's phase is unbounded under a frequency
offset, so the table is indexed modulo the turn. The model is held as a table so that a measured one can replace it.

**Resolution in UI**. The step is stated in UI, as steps per UI (``steps_per_ui``, as the clock recovery's
``pi_steps_per_ui`` has it; a number that is not an integer is allowed: 100 codes over 8 UI is 12.5 steps per UI) or as the step
itself (``step_ui``). The clock's UI per turn (``ui_per_turn``) is needed only with a table or for the rotation tones; the codes per
turn are then derived, N = steps per UI times UI per turn, and must be a whole number. An ideal interpolator needs nothing else: it
rounds exactly as ``pi_steps_per_ui`` does.

**Ways in** (survey defaults: 128 codes per turn, an INL of about 1 LSB with care, DNL sigma of 0.1 to 0.3 LSB):

- ideal: no table;
- harmonic INL (:meth:`PhaseInterpolator.harmonic`): e(c) = sum_k a_k sin(2 pi k c / N + theta_k), with k the harmonic of the turn: 4
  and 8 for a quadrature interpolator (its error repeats every quadrant), 2 for I/Q gain or skew error, which makes the odd and even
  quadrants unequal;
- the exact quadrature geometry (:meth:`PhaseInterpolator.quadrature`, :func:`quadrature_geometry`): linear weights 1 - x and x on
  sinusoidal clocks a quadrant apart, phase atan(x / (1 - x)) against the ideal x 90 degrees; the error peaks at +-4.075 degrees of
  the turn at x = (1 +- sqrt(4 / pi - 1)) / 2, about 0.239 and 0.761 (+-1.132 % of the turn), the amplitude dips to 1 / sqrt(2)
  mid-quadrant, and both repeat every quadrant (an inference from the geometry);
- random DNL (:meth:`PhaseInterpolator.with_dnl`): a Gaussian step error per code of sigma LSB, seeded, closed over the turn, added to
  any table;
- its circuit (:meth:`PhaseInterpolator.from_circuit`): the crossing of every code of a current-summing or a CMOS interpolator
  (:mod:`linkelf.core.signal.analog.interpolator_circuit`);
- a measured table (:meth:`PhaseInterpolator.measured`, :meth:`PhaseInterpolator.from_file`): the phase or the error of each code,
  as an array or a two-column file.

A table is held about its mean: an offset common to every code is a delay, which a loop takes up.

**Checks and figures.** DNL_c = (e(c + 1) - e(c)) / Delta, the step from code c to the next less one LSB, wrapping at the turn; the
table is monotonic when every step is above -1 LSB (every DNL above -1), and a table that is not is refused, with the code where it
fails. INL = e / Delta. :meth:`PhaseInterpolator.linearity` reports both, peak and RMS.

**Rotation**. A frequency offset makes the loop's phase drift by nu UI per UI (nu = ppm 1e-6), so the code
turns once every (UI per turn) / nu UI: f_rot = |ppm| 1e-6 f_baud / (UI per turn) (:func:`rotation_hz`). Harmonic k of the table
is then a tone of the applied phase at k f_rot of amplitude a_k (:meth:`PhaseInterpolator.harmonics`, the table's discrete
Fourier transform over a turn; :meth:`PhaseInterpolator.rotation_tones`). At 53.125 GBd with 100 ppm and 4 UI per turn, f_rot is
1.328 MHz and a quadrature interpolator's quadrant tone is at 5.31 MHz. What a loop leaves of them is
:func:`linkelf.core.analysis.clock_path.interpolator_jitter`'s.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.jitter import PeriodicJitter

__all__ = ["PhaseInterpolator", "Linearity", "Harmonics", "QuadratureGeometry", "quadrature_geometry", "quadrature_peak",
           "rotation_hz", "read_phase_table", "TABLE_UNITS", "TABLE_QUANTITIES"]

#: the units a measured table may be given in: UI, steps of the interpolator, degrees of its turn, seconds
TABLE_UNITS = ("UI", "LSB", "deg", "s")

#: what a measured table's values are: each code's phase, or its error against the ideal step
TABLE_QUANTITIES = ("phase", "error")

_WHOLE = 1e-9          # a codes-per-turn count this close (relative) to an integer is that integer


def _positive(name, value) -> float:
    v = float(value)
    if not (math.isfinite(v) and v > 0):
        raise ValueError(f"{name} must be positive and finite, not {value!r}")
    return v


def rotation_hz(ppm, f_baud_hz, ui_per_turn) -> float:
    """The rate an interpolator turns at under a frequency offset: f_rot = |ppm| 1e-6 f_baud / (UI per turn).

    Parameters
    ----------
    ppm : float
        The offset between the data's clock and the sampling clock, ppm (either sign; the loop's phase drifts by ppm 1e-6 UI per UI).
    f_baud_hz : float
    ui_per_turn : float
        The interpolator's turn, the period of its input clock, in UI (4 for a quarter-rate clock).

    Returns
    -------
    float

    Examples
    --------
    >>> f = rotation_hz(100.0, 53.125e9, 4.0)
    >>> round(f / 1e6, 6), round(4 * f / 1e6, 4)                 # the quadrant tone at 4 f_rot
    (1.328125, 5.3125)
    """
    return abs(float(ppm)) * 1e-6 * _positive("f_baud_hz", f_baud_hz) / _positive("ui_per_turn", ui_per_turn)


class QuadratureGeometry(NamedTuple):
    """A quadrature interpolator with linear weights, code by code over one turn (:func:`quadrature_geometry`).

    Attributes
    ----------
    weight : numpy.ndarray
        x, the weight on the later of the two clocks a code mixes (1 - x on the earlier), in [0, 1).
    error_rad : numpy.ndarray
        The output's phase less the ideal, radians of the turn.
    amplitude : numpy.ndarray
        The output's amplitude, the inputs' being 1.
    """

    weight: np.ndarray
    error_rad: np.ndarray
    amplitude: np.ndarray


def quadrature_geometry(n_codes) -> QuadratureGeometry:
    """The exact geometry of a quadrature interpolator with linear weights on sinusoidal clocks.

    Code c of a turn of N codes lies in quadrant q = c // (N / 4) at j = c mod (N / 4); it mixes the quadrant's two clocks, a
    quarter turn apart, with weights 1 - x and x, x = j / (N / 4). The sum (1 - x) cos(w t) + x sin(w t) has the phase
    atan2(x, 1 - x) and the amplitude sqrt((1 - x)^2 + x^2); the ideal phase is x pi / 2 into the quadrant. The error and the
    amplitude are the same in every quadrant.

    Parameters
    ----------
    n_codes : int
        Codes per turn, a multiple of 4.

    Returns
    -------
    QuadratureGeometry

    Raises
    ------
    ValueError
        A count that is not a positive multiple of 4.

    Examples
    --------
    >>> g = quadrature_geometry(8)                    # two codes per quadrant: at 0 and half-way
    >>> g.weight.tolist()
    [0.0, 0.5, 0.0, 0.5, 0.0, 0.5, 0.0, 0.5]
    >>> bool(np.abs(g.error_rad).max() < 1e-15), round(float(g.amplitude[1]), 6)    # half-way: the ideal phase, amplitude 1 / sqrt(2)
    (True, 0.707107)
    """
    n = int(n_codes)
    if n != n_codes or n < 4 or n % 4:
        raise ValueError(f"a quadrature interpolator's codes per turn are a positive multiple of 4, not {n_codes!r}")
    q = n // 4
    x = (np.arange(n) % q) / q
    err = np.arctan2(x, 1.0 - x) - x * np.pi / 2
    return QuadratureGeometry(x, err, np.hypot(1.0 - x, x))


def quadrature_peak() -> tuple:
    """Where the quadrature geometry's error peaks, in closed form: ``(x_low, x_high, error_deg)``.

    The error atan(x / (1 - x)) - x pi / 2 has its extremes where its slope 1 / (x^2 + (1 - x)^2) - pi / 2 is zero, at
    x = (1 +- sqrt(4 / pi - 1)) / 2; the error there is +-4.075 degrees of the turn.

    Examples
    --------
    >>> lo, hi, deg = quadrature_peak()
    >>> round(lo, 4), round(hi, 4), round(deg, 3), round(deg / 360 * 100, 3)      # in % of the turn
    (0.2386, 0.7614, 4.075, 1.132)
    """
    r = math.sqrt(4 / math.pi - 1)
    lo, hi = (1 - r) / 2, (1 + r) / 2
    return lo, hi, math.degrees(math.atan2(hi, 1 - hi) - hi * math.pi / 2)


class Linearity(NamedTuple):
    """An interpolator's INL and DNL over one turn, in LSB (:meth:`PhaseInterpolator.linearity`).

    Attributes
    ----------
    inl_peak_lsb, inl_rms_lsb : float
        The largest size of e / Delta, and its RMS (the table is held about its mean).
    dnl_peak_lsb, dnl_rms_lsb : float
        The same of DNL_c = (e(c + 1) - e(c)) / Delta over the turn's N steps (the last wraps to code 0 of the next turn).
    inl_code, dnl_code : int
        Where each peak is (the DNL's code c is its step from c to c + 1).
    """

    inl_peak_lsb: float
    inl_rms_lsb: float
    dnl_peak_lsb: float
    dnl_rms_lsb: float
    inl_code: int
    dnl_code: int


class Harmonics(NamedTuple):
    """A table's harmonics over one turn, e(c) = sum_k a_k sin(2 pi k c / N + theta_k) (:meth:`PhaseInterpolator.harmonics`).

    Attributes
    ----------
    orders : numpy.ndarray
        k, 1 to N // 2.
    amplitudes_ui : numpy.ndarray
        a_k, UI.
    phases_rad : numpy.ndarray
        theta_k.
    """

    orders: np.ndarray
    amplitudes_ui: np.ndarray
    phases_rad: np.ndarray


def _to_ui(values, unit, step, ui_per_turn, ui_s) -> np.ndarray:
    v = np.asarray(values, dtype=float)
    if unit == "UI":
        return v
    if unit == "LSB":
        return v * step
    if unit == "deg":
        return v * ui_per_turn / 360.0
    if unit == "s":
        if ui_s is None:
            raise ValueError("a table in seconds needs ui_s, the UI in seconds")
        return v / _positive("ui_s", ui_s)
    raise ValueError(f"unit must be one of {TABLE_UNITS}, not {unit!r}")


def read_phase_table(path) -> tuple:
    """A two-column table from a text file: ``(codes, values)``, one row per code.

    Columns are separated by commas or white space; lines that are empty or start with ``#`` are skipped, and so is a first line
    that is not numbers (a header). Line ends may be CRLF.

    Parameters
    ----------
    path : str or Path

    Returns
    -------
    tuple of numpy.ndarray
        The codes (int) and the values (float), in the file's order.

    Raises
    ------
    ValueError
        No rows, a row without two columns, or a code that is not an integer.
    """
    rows = []
    first = True
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.replace(",", " ").split()
        try:
            vals = [float(p) for p in parts]
        except ValueError:
            if first:
                first = False
                continue                                         # a header
            raise ValueError(f"{path}: a row that is not numbers: {line!r}") from None
        first = False
        if len(vals) != 2:
            raise ValueError(f"{path}: each row is a code and a value, not {line!r}")
        rows.append(vals)
    if not rows:
        raise ValueError(f"{path}: no rows")
    a = np.array(rows, dtype=float)
    codes = a[:, 0]
    if not np.all(codes == np.round(codes)):
        raise ValueError(f"{path}: codes are integers")
    return codes.astype(np.int64), a[:, 1]


@dataclass(frozen=True)
class PhaseInterpolator:
    """A phase interpolator: its step in UI and, over one turn of its clock, the phase error of each code (see the module notes).

    Parameters
    ----------
    steps_per_ui : float, optional
        The resolution as steps per UI (an integer or not); or give ``step_ui``, or ``bits`` with ``ui_per_turn``.
    step_ui : float, optional
        The step, UI.
    ui_per_turn : float, optional
        The turn of the interpolator's input clock in UI (its period: 4 for a quarter-rate clock). Needed with a table, with
        ``bits``, and for the rotation tones; the codes per turn, ``steps_per_ui * ui_per_turn``, must then be a whole number.
    table_ui : sequence of float, default ()
        The phase error of each code of a turn, codes 0 to N - 1, in UI; held about its mean. Empty: ideal.
    source : str, default ""
        Where the table came from, free text.
    bits : int, optional
        The resolution as a number of bits N: 2^N codes per turn of its clock, the step ``ui_per_turn / 2^N`` (a
        7-bit interpolator on a clock of 4 UI per turn: 128 codes, 32 steps per UI). Beside ``steps_per_ui`` or ``step_ui`` it must
        give the same step.

    Raises
    ------
    ValueError
        Neither of the resolutions, both of ``steps_per_ui`` and ``step_ui``, one that is not positive and finite, ``bits`` that is
        not a whole number of 1 or more, ``bits`` without ``ui_per_turn`` or beside a resolution that gives another step (both
        named), a turn that is not positive or holds no whole number of codes, a table without a turn or with other than one entry
        per code or a value that is not finite, or a table that is not monotonic (a step of -1 LSB or less: the code where it fails
        is named).

    Examples
    --------
    An ideal interpolator of 1/32 UI rounds as ``pi_steps_per_ui=32`` does; the codes per turn follow from the turn:

    >>> PhaseInterpolator(steps_per_ui=32).applied_phase(0.3)                 # code 10
    0.3125
    >>> PhaseInterpolator(steps_per_ui=12.5, ui_per_turn=8).codes_per_turn    # 100 codes over 8 UI
    100
    >>> pi7 = PhaseInterpolator(bits=7, ui_per_turn=4)                           # 128 codes over 4 UI: 32 steps per UI
    >>> pi7.codes_per_turn, pi7.steps_per_ui, pi7.step_ui
    (128, 32.0, 0.03125)

    A quadrature interpolator of 128 codes over 4 UI misses by up to 4.065 degrees of its turn at its codes (4.075 between them),
    0.0452 UI, 1.45 LSB:

    >>> pi = PhaseInterpolator.quadrature(32, ui_per_turn=4)
    >>> lin = pi.linearity()
    >>> round(lin.inl_peak_lsb, 2), round(float(np.abs(pi.table).max()) * 360 / 4, 3)
    (1.45, 4.065)
    """

    steps_per_ui: float | None = None
    step_ui: float | None = None
    ui_per_turn: float | None = None
    table_ui: tuple = ()
    source: str = ""
    bits: int | None = None
    _table: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        if self.bits is not None:
            self._from_bits()
        if (self.steps_per_ui is None) == (self.step_ui is None):
            raise ValueError("give the interpolator's resolution once: steps_per_ui or step_ui")
        if self.steps_per_ui is not None:
            n = _positive("steps_per_ui", self.steps_per_ui)
            step = 1.0 / n                                  # as the clock recovery's pi_steps_per_ui (bit for bit)
        else:
            step = _positive("step_ui", self.step_ui)
            n = 1.0 / step
        object.__setattr__(self, "steps_per_ui", n)
        object.__setattr__(self, "step_ui", step)
        turn = None if self.ui_per_turn is None else _positive("ui_per_turn", self.ui_per_turn)
        object.__setattr__(self, "ui_per_turn", turn)
        codes = None
        if turn is not None:
            exact = n * turn
            codes = round(exact)
            if codes < 1 or abs(exact - codes) > _WHOLE * max(1.0, exact):
                raise ValueError(f"a turn of {turn:g} UI at {n:g} steps per UI holds {exact:.6g} codes: a turn holds a whole number of "
                                 "codes")
        t = np.asarray(self.table_ui, dtype=float).ravel()
        if t.size:
            if codes is None:
                raise ValueError("a table needs ui_per_turn, the turn it covers")
            if t.size != codes:
                raise ValueError(f"the table has {t.size} entries; a turn of {turn:g} UI at {n:g} steps per UI has {codes} codes: "
                                 "give one per code")
            if not np.all(np.isfinite(t)):
                raise ValueError("the table's errors are finite")
            t = t - np.mean(t)
            dnl = (np.roll(t, -1) - t) / step
            bad = np.flatnonzero(dnl <= -1.0)
            if bad.size:
                c = int(bad[0])
                raise ValueError(f"the interpolator is not monotonic: from code {c} to code {(c + 1) % codes}"
                                 f"{' (of the next turn)' if c + 1 == codes else ''} its phase steps by {1.0 + dnl[c]:.4g} LSB (DNL "
                                 f"{dnl[c]:.4g} LSB, not above -1)")
        object.__setattr__(self, "table_ui", tuple(float(v) for v in t))
        object.__setattr__(self, "_table", t)

    def _spec_leaves_out(self) -> tuple:
        """The step's other form, which a link spec leaves out: the resolution is given once. The one kept gives the other back to the bit."""
        if self.bits is not None:
            return ()
        return ("step_ui",) if 1.0 / self.steps_per_ui == self.step_ui else ("steps_per_ui",)

    def _from_bits(self):
        """The step of ``bits`` over ``ui_per_turn``, set as ``step_ui``; refused beside another step."""
        b = self.bits
        if isinstance(b, bool) or not isinstance(b, (int, np.integer)) or int(b) < 1:
            raise ValueError(f"bits is a whole number of 1 or more, not {b!r}")
        if self.ui_per_turn is None:
            raise ValueError(f"bits={int(b)} gives 2^{int(b)} codes per turn of the interpolator's clock: give ui_per_turn, the UI of a "
                             "turn, as well")
        turn = _positive("ui_per_turn", self.ui_per_turn)
        step = turn / 2.0 ** int(b)
        for name, v in (("steps_per_ui", None if self.steps_per_ui is None else 1.0 / _positive("steps_per_ui", self.steps_per_ui)),
                        ("step_ui", None if self.step_ui is None else _positive("step_ui", self.step_ui))):
            if v is not None and abs(v - step) > 1e-12 * step:
                given = self.steps_per_ui if name == "steps_per_ui" else self.step_ui
                raise ValueError(f"bits={int(b)} over ui_per_turn={turn:g} is a step of {step:.10g} UI, and {name}={given:g} is "
                                 f"{v:.10g} UI: give the resolution once, or two that agree")
        object.__setattr__(self, "bits", int(b))
        object.__setattr__(self, "steps_per_ui", None)
        object.__setattr__(self, "step_ui", step)

    # ------------------------------------------------------------------ ways in

    @classmethod
    def harmonic(cls, steps_per_ui=None, *, step_ui=None, ui_per_turn, orders, amplitudes_ui, phases_rad=None,
                 source="harmonic INL") -> "PhaseInterpolator":
        """A table of harmonic INL: e(c) = sum_k a_k sin(2 pi k c / N + theta_k).

        Parameters
        ----------
        steps_per_ui, step_ui, ui_per_turn
            As the class.
        orders : sequence of int
            k, harmonics of the turn, 1 to N // 2 (4 and 8 for quadrature, 2 for I/Q error).
        amplitudes_ui : sequence of float
            a_k, UI.
        phases_rad : sequence of float, optional
            theta_k; default 0.
        source : str

        Raises
        ------
        ValueError
            Orders that are not integers from 1 to N // 2, or a count of amplitudes or phases that differs from the orders'.

        Examples
        --------
        >>> pi = PhaseInterpolator.harmonic(32, ui_per_turn=4, orders=[4, 8], amplitudes_ui=[0.04, 0.005])
        >>> h = pi.harmonics()
        >>> [(int(k), round(float(a), 12)) for k, a in zip(h.orders, h.amplitudes_ui) if a > 1e-9]
        [(4, 0.04), (8, 0.005)]
        """
        base = cls(steps_per_ui, step_ui, ui_per_turn)
        n = base.codes_per_turn
        if n is None:
            raise ValueError("a harmonic table needs ui_per_turn, the turn it covers")
        k = np.asarray(orders, dtype=float).ravel()
        a = np.asarray(amplitudes_ui, dtype=float).ravel()
        th = np.zeros(k.size) if phases_rad is None else np.asarray(phases_rad, dtype=float).ravel()
        if a.size != k.size or th.size != k.size:
            raise ValueError("give one amplitude (and one phase) per order")
        if not np.all((k == np.round(k)) & (k >= 1) & (k <= n // 2)):
            raise ValueError(f"orders are integers from 1 to N // 2 = {n // 2} (harmonics of the turn), not {k.tolist()}")
        c = np.arange(n)
        t = np.sum(a[:, None] * np.sin(2 * np.pi * k[:, None] * c[None, :] / n + th[:, None]), axis=0) if k.size else np.zeros(n)
        return cls(base.steps_per_ui, None, base.ui_per_turn, tuple(t), source)

    @classmethod
    def quadrature(cls, steps_per_ui=None, *, step_ui=None, ui_per_turn, source="quadrature, linear weights") -> "PhaseInterpolator":
        """The table of a quadrature interpolator with linear weights on sinusoidal clocks (:func:`quadrature_geometry`).

        Raises
        ------
        ValueError
            Codes per turn that are not a multiple of 4.

        Examples
        --------
        >>> pi = PhaseInterpolator.quadrature(32, ui_per_turn=4)
        >>> h = pi.harmonics()
        >>> [int(k) for k, a in zip(h.orders, h.amplitudes_ui) if a > 1e-6][:4]        # every quadrant: 4, 8, 12, ...
        [4, 8, 12, 16]
        """
        base = cls(steps_per_ui, step_ui, ui_per_turn)
        if base.codes_per_turn is None:
            raise ValueError("a quadrature table needs ui_per_turn, the turn it covers")
        g = quadrature_geometry(base.codes_per_turn)
        return cls(base.steps_per_ui, None, base.ui_per_turn, tuple(g.error_rad / (2 * np.pi) * base.ui_per_turn), source)

    @classmethod
    def measured(cls, values, steps_per_ui=None, *, step_ui=None, ui_per_turn, codes=None, quantity="phase", unit="UI", ui_s=None,
                 source="measured") -> "PhaseInterpolator":
        """A measured table: each code's phase (or its error), in a unit, codes 0 to N - 1 in any order.

        Parameters
        ----------
        values : sequence of float
        steps_per_ui, step_ui, ui_per_turn
            As the class.
        codes : sequence of int, optional
            The code of each value; default 0, 1, ... in order. Each code of the turn exactly once.
        quantity : {"phase", "error"}, default "phase"
            The code's measured phase (an offset common to every code is free, and a wrap at the turn is undone), or its error
            against c Delta.
        unit : {"UI", "LSB", "deg", "s"}, default "UI"
            Degrees are of the turn (360 is ``ui_per_turn`` UI); seconds need ``ui_s``.
        ui_s : float, optional
        source : str

        Raises
        ------
        ValueError
            An unknown quantity or unit, codes that are not each code of the turn once, or the class's refusals.

        Examples
        --------
        Phases in degrees of a 4-code turn, measured from an arbitrary start and wrapping at 360:

        >>> pi = PhaseInterpolator.measured([300.0, 31.0, 120.0, 210.0], 1, ui_per_turn=4, unit="deg")
        >>> [round(v, 6) for v in pi.table_ui]                      # code 1 is 1 degree late: 1/90 UI about the mean
        [-0.002778, 0.008333, -0.002778, -0.002778]
        """
        if quantity not in TABLE_QUANTITIES:
            raise ValueError(f"quantity must be one of {TABLE_QUANTITIES}, not {quantity!r}")
        if unit not in TABLE_UNITS:
            raise ValueError(f"unit must be one of {TABLE_UNITS}, not {unit!r}")
        base = cls(steps_per_ui, step_ui, ui_per_turn)
        n = base.codes_per_turn
        if n is None:
            raise ValueError("a measured table needs ui_per_turn, the turn it covers")
        v = np.asarray(values, dtype=float).ravel()
        c = np.arange(v.size) if codes is None else np.asarray(codes).ravel()
        if c.size != v.size:
            raise ValueError("give one code per value")
        if c.size != n or not np.array_equal(np.sort(c), np.arange(n)):
            raise ValueError(f"a turn of this interpolator has {n} codes, 0 to {n - 1}: give each once")
        order = np.argsort(c, kind="stable")
        ui = _to_ui(v[order], unit, base.step_ui, base.ui_per_turn, ui_s)
        if quantity == "phase":
            ui = np.unwrap(ui, period=base.ui_per_turn) - np.arange(n) * base.step_ui
        return cls(base.steps_per_ui, None, base.ui_per_turn, tuple(ui), source)

    @classmethod
    def from_file(cls, path, steps_per_ui=None, *, step_ui=None, ui_per_turn, quantity="phase", unit="UI", ui_s=None,
                  source=None) -> "PhaseInterpolator":
        """A measured table from a two-column file, code and value (:func:`read_phase_table`, :meth:`measured`).

        Examples
        --------
        >>> import tempfile, pathlib
        >>> with tempfile.TemporaryDirectory() as d:
        ...     p = pathlib.Path(d) / "pi.csv"
        ...     _ = p.write_text("code,phase_ui\\n0,0.0\\n1,0.26\\n2,0.5\\n3,0.75\\n")
        ...     pi = PhaseInterpolator.from_file(p, 4, ui_per_turn=1)
        >>> [round(v, 6) for v in pi.table_ui]
        [-0.0025, 0.0075, -0.0025, -0.0025]
        """
        codes, values = read_phase_table(path)
        return cls.measured(values, steps_per_ui, step_ui=step_ui, ui_per_turn=ui_per_turn, codes=codes, quantity=quantity, unit=unit,
                            ui_s=ui_s, source=str(path) if source is None else source)

    @classmethod
    def from_circuit(cls, circuit, *, ui_per_turn, seed=None, source=None) -> "PhaseInterpolator":
        """The table of an interpolator's circuit: each code's crossing over a turn of its clock.

        Parameters
        ----------
        circuit : InterpolatorCircuit
            Any topology of :mod:`linkelf.core.signal.analog.interpolator_contract`: a
            :class:`~linkelf.core.signal.analog.interpolator_circuit.CurrentSummingInterpolator`, a
            :class:`~linkelf.core.signal.analog.interpolator_circuit.CmosInterpolator`, or another.
        ui_per_turn : float
            The UI of a period of the circuit's clock (4 for a quarter-rate clock).
        seed : int, optional
            Draws the circuit's elements' mismatch, one part; None: matched.
        source : str, optional
            Default: the topology's name.

        Raises
        ------
        ValueError
            As :meth:`measured`'s; a circuit whose table is not monotonic among them.

        Examples
        --------
        >>> from linkelf.core.signal.analog.interpolator_circuit import CurrentSummingInterpolator
        >>> c = CurrentSummingInterpolator(128, 13.28125e9, 300.0, 20e-15, 1e-3, 0.8, weights="linear")
        >>> pi = PhaseInterpolator.from_circuit(c, ui_per_turn=4)
        >>> pi.codes_per_turn, pi.steps_per_ui, pi.source
        (128, 32.0, 'CurrentSummingInterpolator')
        """
        turn = _positive("ui_per_turn", ui_per_turn)
        phases = np.asarray(circuit.phases_turn(seed), dtype=float) * turn
        return cls.measured(phases, phases.size / turn, ui_per_turn=turn, source=type(circuit).__name__ if source is None else source)

    def with_dnl(self, sigma_lsb, seed=None) -> "PhaseInterpolator":
        """This interpolator with random DNL added: each step's error drawn Gaussian of ``sigma_lsb``, closed over the turn.

        The draws are made zero-mean over the turn so that the turn still spans its UI; the INL is their running sum. A draw that
        makes the table non-monotonic is refused (try another seed, or a smaller sigma).

        Parameters
        ----------
        sigma_lsb : float
            Not negative.
        seed : int or numpy.random.Generator, optional

        Raises
        ------
        ValueError
            No turn, or a negative sigma.

        Examples
        --------
        >>> pi = PhaseInterpolator(steps_per_ui=32, ui_per_turn=4).with_dnl(0.2, seed=1)
        >>> lin = pi.linearity()
        >>> 0.15 < lin.dnl_rms_lsb < 0.25, pi.codes_per_turn
        (True, 128)
        """
        n = self.codes_per_turn
        if n is None:
            raise ValueError("random DNL needs ui_per_turn, the turn it closes over")
        s = float(sigma_lsb)
        if not (math.isfinite(s) and s >= 0):
            raise ValueError(f"sigma_lsb is not negative, not {sigma_lsb!r}")
        rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
        g = rng.normal(0.0, s, n)
        g = g - g.mean()
        t = self.table + np.r_[0.0, np.cumsum(g[:-1])] * self.step_ui
        return PhaseInterpolator(self.steps_per_ui, None, self.ui_per_turn, tuple(t),
                                 f"{self.source}, random DNL {s:g} LSB" if self.source else f"random DNL {s:g} LSB")

    # ------------------------------------------------------------------ what it holds

    @property
    def codes_per_turn(self) -> int | None:
        """N, the codes of one turn (None without ``ui_per_turn``)."""
        if self.ui_per_turn is None:
            return None
        return int(round(self.steps_per_ui * self.ui_per_turn))

    @property
    def ideal(self) -> bool:
        """No table: every code at its ideal phase."""
        return not self.table_ui

    @property
    def table(self) -> np.ndarray:
        """The table in UI, codes 0 to N - 1 (zeros when ideal with a turn, empty without one)."""
        if self.table_ui:
            return self._table.copy()
        n = self.codes_per_turn
        return np.zeros(0 if n is None else n)

    @property
    def dnl_lsb(self) -> np.ndarray:
        """DNL_c, the step from code c to c + 1 less one LSB, c = 0 to N - 1 (the last wraps to the next turn)."""
        t = self.table
        return (np.roll(t, -1) - t) / self.step_ui

    @property
    def inl_lsb(self) -> np.ndarray:
        """The table in LSB."""
        return self.table / self.step_ui

    def linearity(self) -> Linearity:
        """INL and DNL, peak and RMS, in LSB (zeros for an ideal interpolator)."""
        inl, dnl = self.inl_lsb, self.dnl_lsb
        if not inl.size:
            return Linearity(0.0, 0.0, 0.0, 0.0, 0, 0)
        i, j = int(np.argmax(np.abs(inl))), int(np.argmax(np.abs(dnl)))
        return Linearity(float(abs(inl[i])), float(np.sqrt(np.mean(inl ** 2))), float(abs(dnl[j])), float(np.sqrt(np.mean(dnl ** 2))),
                         i, j)

    def harmonics(self) -> Harmonics:
        """The table's harmonics over one turn, the inverse of :meth:`harmonic`: a_k and theta_k from its discrete Fourier transform.

        With X_k the transform over the N codes divided by N, a_k = 2 |X_k| below N / 2 and |X_(N/2)| at it, theta_k =
        arg(X_k) + pi / 2. Empty for an ideal interpolator without a turn; zero amplitudes for one with a turn.

        Examples
        --------
        >>> h = PhaseInterpolator.harmonic(1, ui_per_turn=8, orders=[2], amplitudes_ui=[0.01], phases_rad=[0.3]).harmonics()
        >>> h.orders.tolist(), round(float(h.amplitudes_ui[1]), 12), round(float(h.phases_rad[1]), 12)
        ([1, 2, 3, 4], 0.01, 0.3)
        """
        n = self.codes_per_turn
        if n is None:
            return Harmonics(np.zeros(0, np.int64), np.zeros(0), np.zeros(0))
        x = np.fft.rfft(self.table)[1:] / n
        k = np.arange(1, x.size + 1)
        c = 2 * x
        if n % 2 == 0:
            c[-1] = x[-1]
        return Harmonics(k, np.abs(c), np.angle(c) + np.pi / 2)

    def rotation_tones(self, ppm, f_baud_hz) -> PeriodicJitter:
        """The table's harmonics as tones of the applied phase under a frequency offset: a_k at k f_rot (:func:`rotation_hz`).

        Parameters
        ----------
        ppm : float
            The offset the loop's phase drifts by (the data's clock against the sampling clock); its sign sets the direction the code
            turns, and so the tones' phases.
        f_baud_hz : float

        Returns
        -------
        PeriodicJitter
            ``(a_k, k f_rot, phase)`` for each harmonic with an amplitude, as code 0 at time 0 would give them; none for an ideal
            interpolator, without a turn, or with no offset.

        Examples
        --------
        >>> pi = PhaseInterpolator.harmonic(32, ui_per_turn=4, orders=[4], amplitudes_ui=[0.04])
        >>> [(round(a, 12), round(f / 1e6, 4)) for a, f, _ in pi.rotation_tones(100.0, 53.125e9).tones]
        [(0.04, 5.3125)]
        """
        if self.ideal or self.ui_per_turn is None or not float(ppm):
            return PeriodicJitter(())
        f_rot = rotation_hz(ppm, f_baud_hz, self.ui_per_turn)
        h = self.harmonics()
        floor = 1e-12 * max(float(h.amplitudes_ui.max()), 1e-300)
        sign = 1.0 if float(ppm) > 0 else -1.0
        out = []
        for k, a, th in zip(h.orders, h.amplitudes_ui, h.phases_rad):
            if a > floor:
                # a sin(sign 2 pi k f_rot t + theta) = a sin(2 pi k f_rot t + theta) or a sin(2 pi k f_rot t + pi - theta)
                out.append((float(a), float(k * f_rot), float(th if sign > 0 else np.pi - th)))
        return PeriodicJitter(tuple(out))

    # ------------------------------------------------------------------ the lookup

    def code(self, phase_ui):
        """The code a requested phase rounds to: round(phase / Delta) (integers, as floats for an array).

        Examples
        --------
        >>> PhaseInterpolator(steps_per_ui=32).code(0.3), PhaseInterpolator(steps_per_ui=32).code(-0.3)
        (10, -10)
        """
        c = np.round(np.asarray(phase_ui, dtype=float) / self.step_ui)
        return int(c) if c.ndim == 0 else c

    def phase_of_code(self, code):
        """The phase a code applies: c Delta + e(c mod N), in UI (the table wraps at the turn).

        Examples
        --------
        >>> pi = PhaseInterpolator.harmonic(1, ui_per_turn=4, orders=[1], amplitudes_ui=[0.1])
        >>> [round(float(pi.phase_of_code(c)), 6) for c in (1, 5, -3)]           # codes 1, 5 and -3 share the table's entry 1
        [1.1, 5.1, -2.9]
        """
        c = np.asarray(code, dtype=float)
        p = c * self.step_ui
        if self.table_ui:
            n = len(self.table_ui)
            p = p + self._table[np.mod(c, n).astype(np.int64)]
        return float(p) if p.ndim == 0 else p

    def applied_phase(self, phase_ui):
        """The phase applied for a requested one: the phase of the code it rounds to (:meth:`code`, :meth:`phase_of_code`).

        An ideal interpolator gives round(phase / Delta) Delta, exactly the clock recovery's rounding for ``pi_steps_per_ui``.

        Examples
        --------
        >>> pi = PhaseInterpolator.harmonic(4, ui_per_turn=1, orders=[1], amplitudes_ui=[0.05])
        >>> round(pi.applied_phase(0.26), 12), round(pi.applied_phase(1.26), 12)       # code 1, then code 5 a turn later
        (0.3, 1.3)
        """
        p = np.asarray(phase_ui, dtype=float)
        c = np.round(p / self.step_ui)
        out = c * self.step_ui
        if self.table_ui:
            out = out + self._table[np.mod(c, len(self.table_ui)).astype(np.int64)]
        return float(out) if out.ndim == 0 else out

    def lock_codes(self, phase_ui) -> tuple:
        """The two codes whose phases bracket a phase: ``(c, x, step_ui)``, phase(c) <= phase < phase(c + 1), x the fraction of the
        way, the step their difference.

        A loop held at a phase dithers between these two codes; the table being monotonic, they are unique.

        Examples
        --------
        >>> PhaseInterpolator(steps_per_ui=32).lock_codes(0.3)                   # between codes 9 and 10, 0.6 of the way
        (9, 0.6, 0.03125)
        """
        p = float(phase_ui)
        c = int(np.floor(p / self.step_ui))
        while self.phase_of_code(c) > p:
            c -= 1
        while self.phase_of_code(c + 1) <= p:
            c += 1
        lo, hi = self.phase_of_code(c), self.phase_of_code(c + 1)
        return c, round((p - lo) / (hi - lo), 15), hi - lo
