"""Jitter-tolerance masks: profile data for :func:`linkelf.core.analysis.jtol.jtol_sweep`, and IEEE 802.3's masks.

A mask is the sinusoidal-jitter amplitude a receiver must tolerate at each frequency: corner points (``f_hz``,
``amplitude_ui``), interpolated linearly in log-log between corners (a -20 dB/decade segment is
two corners whose amplitudes scale as 1/f) and held flat outside them. Amplitudes are peak to peak,
in UI. A frequency given twice in a row is a step (the band below it includes it, as the 802.3 tables write their
ranges). A standard's mask may state no requirement below its first corner (``below="unspecified"``,
:meth:`JtolMask.specified`), and its top as a multiple of the receiver's loop bandwidth (``upper_lb_multiple``). The
example mask (:func:`illustrative_jtol_mask`) is labelled illustrative: its corners are chosen relative to a loop
bandwidth for demonstrations and tests, and are not from any standard.

A requirement stated as **test cases** is a type of its own, :class:`JtolCases` (:func:`cases_mask`): a jitter frequency
and a peak-to-peak amplitude per case, and nothing between the cases. It interpolates nothing: its amplitude is the case's
at a case frequency and NaN at any other, :meth:`JtolCases.specified` holds at the case frequencies only, and
:func:`~linkelf.core.analysis.jtol.jtol_sweep` given no frequencies sweeps exactly the cases (:attr:`JtolCases.sweep_hz`),
judges only them, and passes only when every case was swept.

**IEEE 802.3's masks.** The NRZ clause the OCI-type links' stressed receiver test follows, Clause 95, sets its sinusoidal jitter by a
table of ranges of its own. Each single-mode PAM4 PMD clause sets the sinusoidal jitter of its stressed receiver sensitivity
test, directly or through the clause whose method it reuses; two tables of ranges result. Each electrical PMD clause of
802.3ck and P802.3dj tests its receiver's jitter tolerance at the cases of a table, its own or its sibling's; two tables
of cases result. Their values are profile data (``profiles/data/standards.json``, section ``"jtol"``), each with its
provenance, and :func:`standard_jtol_mask` builds the mask (:func:`table_mask`, :func:`cases_mask`). The TDECQ profiles of
the single-mode PMDs (:func:`linkelf.profiles.tdecq.tdecq_profile`) carry it as ``jtol_mask``, beside the reference clock
recovery unit's ``cru_corner_mhz`` (:func:`cru_transfer`); the catalog's electrical profiles
(:func:`linkelf.profiles.catalog.catalog_profile`: ``802.3ck-CR``, ``802.3ck-KR``, ``802.3dj-200G-CR``,
``802.3dj-200G-KR``) carry the same parameters (:func:`jtol_parameters`), the reference unit of their transmitter
measurements.

============================ ===================== ======================================================================= ============
name                         document              where the clause sets the sinusoidal jitter                             table
============================ ===================== ======================================================================= ============
``802.3-2022-95``            IEEE Std 802.3-2022   95.8.8.5                                                                95-11
``802.3-2022-121``           IEEE Std 802.3-2022   121.8.10.4                                                              121-12
``802.3-2022-122``           IEEE Std 802.3-2022   122.8.10.1, which applies 121.8.10.4                                    121-12
``802.3-2022-124``           IEEE Std 802.3-2022   124.8.10, the method of 121.8.10 with no exception on the jitter         121-12
``802.3-2022-140``           IEEE Std 802.3-2022   140.7.13, the method of 121.8.10 with no exception on the jitter         121-12
``802.3-2022-151``           IEEE Std 802.3-2022   151.8.13, the method of 122.8.10, which applies 121.8.10.4              121-12
``P802.3dj-D3.3-180``        IEEE P802.3dj D3.3    180.9.15, the method of 802.3-2022 121.8.10 with no exception on it      121-12
``P802.3dj-D3.3-181``        IEEE P802.3dj D3.3    181.9.15, the method of 802.3-2022 122.8.10, which applies 121.8.10.4   121-12
``P802.3dj-D3.3-182``        IEEE P802.3dj D3.3    182.9.15, whose exceptions apply 182.9.15.1                             182-17
``P802.3dj-D3.3-183``        IEEE P802.3dj D3.3    183.9.15, whose exceptions apply 183.9.15.1, which gives Table 182-17   182-17
``802.3ck-2022-162``         IEEE Std 802.3ck-2022 162.9.5.4                                                               162-17
``802.3ck-2022-163``         IEEE Std 802.3ck-2022 163.9.3.6, which tests each case of Table 162-17; calibration at Case F 162-17
``P802.3dj-D3.3-178``        IEEE P802.3dj D3.3    178.9.3.5, which tests each case of Table 179-16; calibration at Case G 179-16
``P802.3dj-D3.3-179``        IEEE P802.3dj D3.3    179.9.5.4; calibration at Case G                                        179-16
``802.3ck-2022-120F``        IEEE Std 802.3ck-2022 120F.3.2.5 (C2C), which tests each case of Table 162-17; calibration at F 162-17
``P802.3dj-D3.3-176C``       IEEE P802.3dj D3.3    176C.6.4.6 (C2C), which tests each case of Table 179-16; calibration at G 179-16
``P802.3dj-D3.3-176D``       IEEE P802.3dj D3.3    176D.8.13 (C2M, the host and the module); calibration at Case G         176D-13
============================ ===================== ======================================================================= ============

- **Table 95-11** (IEEE Std 802.3-2022, NRZ, whose measurements' clock recovery has a 10 MHz corner, 95.8.5.1): no requirement below
  100 kHz; from 100 kHz to 10 MHz, 5 x 10^5 Hz over the frequency (5 UI to 0.05 UI); above 10 MHz, 0.05 UI, up to at least 10 times
  the receiver's loop bandwidth.
- **Table 121-12** (IEEE Std 802.3-2022, 26.5625 GBd and every rate that reuses it): no requirement below 40 kHz; from
  40 kHz to 4 MHz, 2 x 10^5 Hz over the frequency (5 UI to 0.05 UI, -20 dB per decade); above 4 MHz, 0.05 UI, up to at
  least 10 times the receiver's loop bandwidth.
- **Table 182-17** (IEEE P802.3dj D3.3, the 113.4375 GBd PMDs, whose reference CRU corner is 4.27 MHz): no requirement
  below 42.7 kHz; from 42.7 kHz to 4.27 MHz, 2.13 x 10^5 Hz over the frequency (4.988 UI to 0.04988 UI); above 4.27 MHz,
  0.05 UI, up to at least 10 times the loop bandwidth. As the table writes it, the 1/f range ends 0.24 % below the plateau,
  a step at 4.27 MHz, which the mask keeps.
- **Table 162-17** (IEEE Std 802.3ck-2022, the 53.125 GBd PMDs of Clauses 162 and 163), six cases, frequency and peak-to-peak
  amplitude: A 40 kHz, 5 UI; B 400 kHz, 0.5 UI; C 1.333 MHz, 0.15 UI; D 4 MHz, 0.05 UI; E 12 MHz, 0.05 UI; F 40 MHz,
  0.05 UI.
- **Table 179-16** (IEEE P802.3dj D3.3, the 106.25 GBd PMDs of Clauses 178 and 179), seven cases: A 40 kHz, 5 UI; B
  133.3 kHz, 1.5 UI; C 400 kHz, 0.5 UI; D 1.333 MHz, 0.15 UI; E 4 MHz, 0.05 UI; F 12 MHz, 0.05 UI; G 40 MHz, 0.05 UI.
- **Table 176D-13** (IEEE P802.3dj D3.3, Annex 176D's C2M host and module inputs): the annex prints its own table, with
  the seven cases of Table 179-16 to the digit; held as a table of its own, so a later draft's change to either reaches only its own.

The cases lie on Table 121-12's shape (2 x 10^5 Hz over the frequency up to 4 MHz, 0.05 UI above; at 1.333 MHz and
133.3 kHz the shape gives 0.15004 and 1.5004 UI, which the tables round), but the cases, not that shape, are the
requirement: a receiver meets the error ratio at each case, and the clauses state nothing between them or beyond the
last.

**Where the jitter is set.** Clauses 162 and 179 apply it at the pattern generator and set its amplitude as measured at the
Tx test reference of Figure 110-3a (162.9.5.4.2, 179.9.5.4.2); Clauses 163 and 178 set the synthesizer's amplitude as
measured at TP0v (163.9.3.6, test setup of Figure 93-12; 178.9.3.5, Figure 178-6). Clauses 163, 178 and 179 calibrate the
test channel at one case (163: Case F, the transmitter's JRMS and J3u for the COM calibration; 178 and 179: Case G, whose
noise level then holds for every other case); Clause 162 names none (its test channel's COM is computed with the
jitter-stressed transmitter). The chip-to-chip annexes follow their KR clause: 802.3ck-2022 Annex 120F at TP0v with
Case F (its JRMS and J4u for the COM calibration, 120F.3.2.5), P802.3dj D3.3 Annex 176C at TP0v with Case G (176C.6.4.6.2). Each entry holds this (:class:`JtolEntry`: ``test_point``, ``calibration``,
``calibration_path``), and a mask of cases its ``calibration``.

**The reference clock recovery unit of the electrical clauses.** Their transmitter measurements use a first-order unit, a
corner of 4 MHz and 20 dB per decade (:class:`ReferenceCru`; :func:`~linkelf.core.analysis.clock_recovery.reference_cru_transfer`):
IEEE Std 802.3ck-2022 162.9.4.1.1 (the linear fit) and 162.9.4.7 (output jitter), which Clause 163 takes through Table
163-5; IEEE P802.3dj D3.3 179.9.4.2.1 and 179.9.4.7, which Clause 178 takes through Table 178-6. 162.9.4.7 states the
corner only for its even-odd jitter on PRBS13Q, and allows 1 MHz there instead (meeting the limit with either corner
suffices; that alternative is data with its condition, :class:`CruAlternative`); its JRMS and J3u follow 120D.3.1.8.1,
whose CRU 120D.3.1.8 states as the same 4 MHz, 20 dB per decade. 179.9.4.7 states 4 MHz for all its output jitter measurements.

P802.3dj D3.3 is an unapproved draft: its masks are marked ``draft`` and their source says so; a change of the draft
changes these values, not the code. The tables are paraphrased, never quoted.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import NamedTuple

import numpy as np

from linkelf.core.analysis.clock_recovery import CruTransfer, reference_cru_transfer
from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["JtolMask", "MASK_BELOW", "illustrative_jtol_mask", "mask_parameter", "table_mask", "JtolCases", "cases_mask",
           "CruAlternative", "ReferenceCru", "JtolEntry", "jtol_catalog", "standard_jtol_mask", "jtol_parameters", "cru_transfer"]

#: what a mask states below its first corner: its first amplitude, held ("flat"), or nothing ("unspecified")
MASK_BELOW = ("flat", "unspecified")

#: the forms of a row of :func:`table_mask`
_ROW_FORMS = ("unspecified", "k_over_f", "constant")


@dataclass(frozen=True)
class JtolMask:
    """A jitter-tolerance mask.

    Parameters
    ----------
    name : str
    f_hz : tuple of float
        Corner frequencies, increasing; a frequency given twice in a row is a step (at most twice).
    corner_ui : tuple of float
        Peak-to-peak SJ amplitude at each corner, UI.
    source : str
        Where the values come from: the clause and table of a standard, or "illustrative".
    illustrative : bool, default False
        True for an example mask that is not from a standard.
    below : {"flat", "unspecified"}, default "flat"
        Below the first corner: the first amplitude holds, or the mask states nothing (802.3's "not specified").
    upper_lb_multiple : float, optional
        The mask's top as a multiple of the receiver's loop bandwidth: the sweep reaches at least that frequency (802.3:
        10); :meth:`sweep_top_hz`.
    draft : bool, default False
        True for a mask from an unapproved draft.

    Examples
    --------
    >>> m = JtolMask("demo", (1e6, 1e7), (1.0, 0.1), "illustrative", True)
    >>> m.amplitude_ui([1e5, 1e6, np.sqrt(1e13), 1e7, 1e9]).round(4).tolist()
    [1.0, 1.0, 0.3162, 0.1, 0.1]

    A step: the band below includes the step's frequency.

    >>> s = JtolMask("step", (1e5, 1e6, 1e6), (1.0, 0.098, 0.1), "illustrative", True, below="unspecified")
    >>> s.amplitude_ui([1e6, 1.0000001e6]).round(4).tolist(), s.specified([5e4, 1e5]).tolist()
    ([0.098, 0.1], [False, True])
    """

    name: str
    f_hz: tuple
    corner_ui: tuple
    source: str
    illustrative: bool = False
    below: str = "flat"
    upper_lb_multiple: float | None = None
    draft: bool = False

    def __post_init__(self):
        f = np.atleast_1d(np.asarray(self.f_hz, dtype=float))
        a = np.atleast_1d(np.asarray(self.corner_ui, dtype=float))
        if f.ndim != 1 or f.shape != a.shape or f.size == 0:
            raise ValueError("f_hz and corner_ui must be equal-length, non-empty sequences")
        d = np.diff(f)
        if np.any(d < 0) or np.any((d[1:] == 0) & (d[:-1] == 0)) or np.any(f <= 0) or np.any(a <= 0):
            raise ValueError("corner frequencies must be positive and increasing (a step repeats one once), "
                             "amplitudes positive")
        if np.any(~np.isfinite(f)) or np.any(~np.isfinite(a)):
            raise ValueError("corner frequencies and amplitudes must be finite")
        if not self.source:
            raise ValueError("a mask states its source (a clause, or 'illustrative')")
        if self.below not in MASK_BELOW:
            raise ValueError(f"below must be one of {MASK_BELOW}, not {self.below!r}")
        if self.upper_lb_multiple is not None and not float(self.upper_lb_multiple) > 0:
            raise ValueError("upper_lb_multiple must be positive")
        object.__setattr__(self, "f_hz", tuple(float(x) for x in f))
        object.__setattr__(self, "corner_ui", tuple(float(x) for x in a))
        if self.upper_lb_multiple is not None:
            object.__setattr__(self, "upper_lb_multiple", float(self.upper_lb_multiple))

    def amplitude_ui(self, f_hz):
        """The mask's amplitude (UI pp) at ``f_hz``: log-log interpolation, flat outside the corners; at a step, the
        band below's value."""
        f = np.asarray(f_hz, dtype=float)
        lf = np.log10(f)
        xp, yp = np.log10(self.f_hz), np.log10(self.corner_ui)
        fp = np.asarray(self.f_hz)
        if np.all(np.diff(fp) > 0):
            return 10 ** np.interp(lf, xp, yp)
        i = np.clip(np.searchsorted(fp, f, side="left"), 1, fp.size - 1)     # the segment (i - 1, i), its top at or above f
        x0, x1, y0, y1 = xp[i - 1], xp[i], yp[i - 1], yp[i]
        with np.errstate(invalid="ignore", divide="ignore"):
            y = np.where(x1 > x0, y0 + (y1 - y0) * (lf - x0) / np.where(x1 > x0, x1 - x0, 1.0), y1)
        y = np.where(f >= fp[i], y1, y)                                       # on a corner, or a step's first point
        y = np.where(f <= fp[0], yp[0], np.where(f > fp[-1], yp[-1], y))     # frequencies compared as given, not as logs
        return 10 ** y

    def specified(self, f_hz):
        """Where the mask states a requirement: every frequency, or (``below="unspecified"``) from its first corner up.

        The top (``upper_lb_multiple`` times the loop bandwidth) is where a sweep must reach at least, not a limit
        of the requirement, so it is not applied here."""
        f = np.asarray(f_hz, dtype=float)
        if self.below == "flat":
            return np.ones(f.shape, dtype=bool)
        return f >= self.f_hz[0]

    def sweep_top_hz(self, loop_bandwidth_hz):
        """The frequency a sweep reaches at least: ``upper_lb_multiple`` times the receiver's loop bandwidth (None when
        the mask states no top)."""
        if self.upper_lb_multiple is None:
            return None
        return self.upper_lb_multiple * float(loop_bandwidth_hz)


def illustrative_jtol_mask(f_corner_hz, *, high_ui=0.1, low_ui=1.0, name="illustrative"):
    """An example mask, not from any standard: flat ``low_ui`` at low frequencies, falling at
    -20 dB/decade to ``high_ui`` at ``f_corner_hz``, flat above.

    Parameters
    ----------
    f_corner_hz : float
        Where the mask reaches its high-frequency plateau (choose it near the loop bandwidth).
    high_ui, low_ui : float
        Plateau amplitudes, peak to peak UI.

    Returns
    -------
    JtolMask
        ``illustrative=True``, ``source="illustrative: not from a standard"``.

    Examples
    --------
    >>> m = illustrative_jtol_mask(10e6)
    >>> m.f_hz, m.corner_ui, m.illustrative
    ((1000000.0, 10000000.0), (1.0, 0.1), True)
    """
    f_low = float(f_corner_hz) * float(high_ui) / float(low_ui)
    return JtolMask(name, (f_low, float(f_corner_hz)), (float(low_ui), float(high_ui)),
                    "illustrative: not from a standard", True)


def mask_parameter(mask: "JtolMask | JtolCases") -> Parameter:
    """The mask (or mask of cases) as a profile parameter ``"jtol_mask"`` (unit UI pp, source the mask's).

    Examples
    --------
    >>> mask_parameter(illustrative_jtol_mask(1e7)).source
    'illustrative: not from a standard'
    """
    return Parameter("jtol_mask", mask, "UI pp", mask.source)


def _row_amplitude(row, f):
    return row["k_hz"] / f if row["form"] == "k_over_f" else float(row["ui"])


def table_mask(name, rows, source, *, draft=False) -> JtolMask:
    """A mask from the rows of a sinusoidal-jitter table, as the 802.3 clauses write them: frequency ranges, each with its
    amplitude.

    Parameters
    ----------
    name, source : str
    rows : sequence of mapping
        Contiguous ranges, lowest first, each ``{"f_lo_hz", "f_hi_hz", "form", ...}``: ``"form": "unspecified"`` (no
        requirement; only as the first row, below the second's ``f_lo_hz``), ``"k_over_f"`` with ``"k_hz"`` (the
        amplitude ``k_hz / f`` UI pp, both ends given), or ``"constant"`` with ``"ui"``. The last row may end at
        ``"f_hi_lb"`` times the receiver's loop bandwidth instead of a frequency (``upper_lb_multiple``) or be open.
        A range includes its upper end; where two ranges meet with different amplitudes the mask steps.
    draft : bool, default False

    Returns
    -------
    JtolMask

    Raises
    ------
    ValueError
        No specified row, an unknown form, an unspecified row other than the first, ranges that do not meet or do not
        increase, or a 1/f row without both ends.

    Examples
    --------
    IEEE Std 802.3-2022 Table 121-12:

    >>> m = table_mask("121-12", [{"f_lo_hz": None, "f_hi_hz": 4e4, "form": "unspecified"},
    ...                           {"f_lo_hz": 4e4, "f_hi_hz": 4e6, "form": "k_over_f", "k_hz": 2e5},
    ...                           {"f_lo_hz": 4e6, "f_hi_lb": 10, "form": "constant", "ui": 0.05}], "Table 121-12")
    >>> m.f_hz, m.corner_ui, m.below, m.upper_lb_multiple
    ((40000.0, 4000000.0), (5.0, 0.05), 'unspecified', 10.0)
    """
    rows = [dict(r) for r in rows]
    for r in rows:
        if r.get("form") not in _ROW_FORMS:
            raise ValueError(f"a row's form is one of {_ROW_FORMS}, not {r.get('form')!r}")
    below = "flat"
    if rows and rows[0]["form"] == "unspecified":
        below = "unspecified"
        first = rows.pop(0)
        if rows and first.get("f_hi_hz") != rows[0].get("f_lo_hz"):
            raise ValueError("the unspecified range must end where the first specified range starts")
    if not rows:
        raise ValueError("a mask needs at least one specified range")
    if any(r["form"] == "unspecified" for r in rows):
        raise ValueError("only the first range may be unspecified")
    f, a, top = [], [], None
    for k, r in enumerate(rows):
        lo, hi = r.get("f_lo_hz"), r.get("f_hi_hz")
        last = k == len(rows) - 1
        if lo is None:
            raise ValueError("every specified range states where it starts (f_lo_hz)")
        if k and float(lo) != float(rows[k - 1].get("f_hi_hz") or np.nan):
            raise ValueError(f"the ranges must meet: one ends at {rows[k - 1].get('f_hi_hz')}, the next starts at {lo}")
        if hi is None and not last:
            raise ValueError("only the last range may end at a multiple of the loop bandwidth or be open")
        if hi is not None and not float(hi) > float(lo):
            raise ValueError(f"a range must end above where it starts ({lo} to {hi})")
        if r["form"] == "k_over_f" and hi is None:
            raise ValueError("a 1/f range states its upper frequency")
        pts = [float(lo)] + ([float(hi)] if hi is not None else [])
        for x in pts:
            y = float(_row_amplitude(r, x))
            if f and f[-1] == x and np.isclose(a[-1], y, rtol=1e-12, atol=0):
                continue                                                       # the ranges meet at one amplitude
            f.append(x)
            a.append(y)
        if last and r.get("f_hi_lb") is not None:
            top = float(r["f_hi_lb"])
    return JtolMask(name, tuple(f), tuple(a), source, False, below, top, bool(draft))


# ------------------------------------------------------------------ a requirement stated as test cases


@dataclass(frozen=True)
class JtolCases:
    """A jitter-tolerance requirement stated as test cases: at each case's frequency, the peak-to-peak sinusoidal jitter a
    receiver must tolerate, and no requirement at any other frequency.

    The electrical PMD clauses of IEEE Std 802.3ck-2022 and IEEE P802.3dj D3.3 state their receiver jitter tolerance so
    (Table 162-17, Table 179-16): the receiver meets its error ratio at each case, and nothing is stated between the cases
    or beyond them. The mask therefore interpolates nothing: :meth:`amplitude_ui` is a case's amplitude at that case's
    frequency and NaN anywhere else, :meth:`specified` holds at the case frequencies only, and a sweep runs at
    :attr:`sweep_hz` (:func:`linkelf.core.analysis.jtol.jtol_sweep` given no frequencies), which judges only the cases and
    passes only when every case was swept. A frequency is a case's when it equals that case's frequency as stored here.

    Parameters
    ----------
    name : str
    f_hz : tuple of float
        The cases' jitter frequencies, Hz: positive, finite, increasing (no two alike).
    case_ui : tuple of float
        Each case's peak-to-peak SJ amplitude, UI: positive, finite.
    labels : tuple of str
        The cases' names as the table writes them ("A", "B", ...), one per case, distinct.
    source : str
        Where the cases come from: the clause and table, or "illustrative".
    illustrative : bool, default False
    draft : bool, default False
        True for cases from an unapproved draft.
    calibration : str, optional
        The case at which the clause calibrates its test channel (one of ``labels``); None when it names none.

    Examples
    --------
    >>> c = JtolCases("demo", (1e5, 1e6), (1.0, 0.1), ("A", "B"), "illustrative", True)
    >>> c.amplitude_ui([1e5, 3e5, 1e6]).tolist(), c.specified([1e5, 3e5, 1e6]).tolist()
    ([1.0, nan, 0.1], [True, False, True])
    >>> c.sweep_hz, c.case("B")
    ((100000.0, 1000000.0), (1000000.0, 0.1))
    """

    name: str
    f_hz: tuple
    case_ui: tuple
    labels: tuple
    source: str
    illustrative: bool = False
    draft: bool = False
    calibration: str | None = None

    def __post_init__(self):
        f = np.atleast_1d(np.asarray(self.f_hz, dtype=float))
        a = np.atleast_1d(np.asarray(self.case_ui, dtype=float))
        labels = tuple(self.labels)
        if f.ndim != 1 or f.shape != a.shape or f.size == 0 or len(labels) != f.size:
            raise ValueError("a mask of cases needs at least one case: f_hz, case_ui and labels of one length")
        if np.any(~np.isfinite(f)) or np.any(~np.isfinite(a)):
            raise ValueError("the cases' frequencies and amplitudes must be finite")
        if np.any(f <= 0) or np.any(a <= 0):
            raise ValueError("the cases' frequencies and amplitudes must be positive")
        if np.any(np.diff(f) <= 0):
            raise ValueError("the cases' frequencies must be increasing, no two alike")
        if any(not isinstance(x, str) or not x for x in labels) or len(set(labels)) != len(labels):
            raise ValueError("each case has a name of its own (labels: distinct, non-empty text)")
        if not self.source:
            raise ValueError("a mask states its source (a clause, or 'illustrative')")
        if self.calibration is not None and self.calibration not in labels:
            raise ValueError(f"the calibration case {self.calibration!r} is not one of the cases {labels}")
        object.__setattr__(self, "f_hz", tuple(float(x) for x in f))
        object.__setattr__(self, "case_ui", tuple(float(x) for x in a))
        object.__setattr__(self, "labels", labels)

    def _at(self, f_hz):
        f = np.asarray(f_hz, dtype=float)
        fp = np.asarray(self.f_hz)
        i = np.clip(np.searchsorted(fp, f), 0, fp.size - 1)
        return i, fp[i] == f

    def amplitude_ui(self, f_hz):
        """The case's amplitude (UI pp) at a case frequency; NaN at any other (the clause states nothing there)."""
        i, hit = self._at(f_hz)
        return np.where(hit, np.asarray(self.case_ui)[i], np.nan)

    def specified(self, f_hz):
        """Where the mask states a requirement: at the case frequencies only."""
        return self._at(f_hz)[1]

    @property
    def sweep_hz(self) -> tuple:
        """The frequencies a sweep runs at: the cases', every one of which a pass needs."""
        return self.f_hz

    def case(self, label: str) -> tuple[float, float]:
        """``(f_hz, amplitude_ui)`` of the case ``label`` (KeyError when there is none)."""
        if label not in self.labels:
            raise KeyError(f"no case {label!r}; the cases are {self.labels}")
        k = self.labels.index(label)
        return self.f_hz[k], self.case_ui[k]


def cases_mask(name, cases, source, *, draft=False, calibration=None) -> JtolCases:
    """A mask from a table of jitter-tolerance cases, as the 802.3 electrical clauses write them: one frequency and one
    peak-to-peak amplitude per case.

    Parameters
    ----------
    name, source : str
    cases : sequence of mapping
        Lowest frequency first, each ``{"case": label, "f_hz": Hz, "ui": UI pp}``.
    draft : bool, default False
    calibration : str, optional
        The case the clause calibrates its test channel at.

    Returns
    -------
    JtolCases

    Raises
    ------
    ValueError
        No case, a case without its label, frequency or amplitude, frequencies that do not increase, a value that is not
        positive and finite, two cases of one name, or a calibration case that is not one of them.

    Examples
    --------
    IEEE Std 802.3ck-2022 Table 162-17, its first two cases:

    >>> m = cases_mask("162-17", [{"case": "A", "f_hz": 4e4, "ui": 5.0}, {"case": "B", "f_hz": 4e5, "ui": 0.5}], "Table 162-17")
    >>> m.f_hz, m.case_ui, m.labels
    ((40000.0, 400000.0), (5.0, 0.5), ('A', 'B'))
    """
    cases = [dict(c) for c in cases]
    for c in cases:                                                          # no case at all: JtolCases refuses it
        if any(c.get(k) is None for k in ("case", "f_hz", "ui")):
            raise ValueError(f"each case states its name, frequency and amplitude (case, f_hz, ui), not {c!r}")
    return JtolCases(name, tuple(float(c["f_hz"]) for c in cases), tuple(float(c["ui"]) for c in cases),
                     tuple(str(c["case"]) for c in cases), source, False, bool(draft), calibration)


# ------------------------------------------------------------------ IEEE 802.3's masks


class CruAlternative(NamedTuple):
    """A corner a clause allows in place of its reference unit's for one measurement, and the condition it holds under."""

    corner_mhz: float
    measurement: str       #: the measurement it is allowed for, e.g. "even-odd jitter"
    condition: str         #: when it may be used
    source: str            #: document and subclause


class ReferenceCru(NamedTuple):
    """The reference clock recovery unit of a clause's transmitter measurements: first order, its corner and slope, where
    the clause states it, and the corners it allows instead for particular measurements."""

    corner_mhz: float
    slope_db_per_decade: float
    source: str
    alternatives: tuple = ()


@dataclass(frozen=True)
class JtolEntry:
    """One clause of the mask catalog: where it sets its sinusoidal jitter (``path``) and which table that gives.

    An electrical clause also states ``test_point`` (where the jitter's amplitude is set), ``calibration`` (the case its
    test channel is calibrated at, None when it names none) with ``calibration_path`` (the subclause that says so, or why
    there is none), and ``cru``, the reference clock recovery unit of its transmitter measurements. The single-mode
    clauses leave them empty: their reference unit is in their TDECQ profiles."""

    name: str
    document: str
    clause: str
    pmds: tuple[str, ...]
    status: str            #: "published" or "draft"
    table: str             #: a key of the section's tables
    path: str
    test_point: str = ""
    calibration: str | None = None
    calibration_path: str = ""
    cru: ReferenceCru | None = None


@lru_cache(maxsize=1)
def _section() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "standards.json").read_text(encoding="utf-8")
    return json.loads(text)["jtol"]


def _cru(e) -> ReferenceCru | None:
    c = e.get("cru")
    if c is None:
        return None
    alt = tuple(CruAlternative(a["corner_mhz"], a["measurement"], a["condition"], f"{e['document']} {a['path']}")
                for a in c.get("alternatives", ()))
    return ReferenceCru(c["corner_mhz"], c["slope_db_per_decade"], f"{e['document']} {c['path']}", alt)


def _entry(e) -> JtolEntry:
    cal = e.get("calibration") or {}
    return JtolEntry(e["name"], e["document"], e["clause"], tuple(e["pmds"]), e["status"], e["table"], e["path"],
                     e.get("test_point", ""), cal.get("case"), cal.get("path", ""), _cru(e))


def jtol_catalog() -> dict[str, JtolEntry]:
    """Every 802.3 clause with a sinusoidal-jitter mask or jitter tolerance cases, by name.

    Examples
    --------
    >>> c = jtol_catalog()
    >>> len(c), c["802.3-2022-140"].table, c["P802.3dj-D3.3-182"].status
    (17, '802.3-2022 Table 121-12', 'draft')
    >>> e = c["802.3ck-2022-163"]
    >>> e.table, e.calibration, e.cru.corner_mhz, e.cru.alternatives[0].corner_mhz
    ('802.3ck-2022 Table 162-17', 'F', 4, 1)
    """
    return {e["name"]: _entry(e) for e in _section()["clauses"]}


def standard_jtol_mask(name: str) -> JtolMask | JtolCases:
    """The sinusoidal-jitter mask of an 802.3 clause's receiver test, with its provenance.

    Parameters
    ----------
    name : str
        A name of :func:`jtol_catalog`.

    Returns
    -------
    JtolMask or JtolCases
        A table of ranges (the single-mode clauses) gives a :class:`JtolMask`, a table of cases (the electrical clauses) a
        :class:`JtolCases` with the clause's calibration case. Its source the clause's path to the table (document,
        subclauses, table); ``draft`` for P802.3dj D3.3.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.

    Examples
    --------
    >>> m = standard_jtol_mask("802.3-2022-121")
    >>> m.f_hz, m.corner_ui, m.source
    ((40000.0, 4000000.0), (5.0, 0.05), 'IEEE Std 802.3-2022 121.8.10.4, Table 121-12')
    >>> d = standard_jtol_mask("P802.3dj-D3.3-182")
    >>> d.f_hz, [round(x, 6) for x in d.corner_ui], d.draft
    ((42700.0, 4270000.0, 4270000.0), [4.98829, 0.049883, 0.05], True)
    >>> k = standard_jtol_mask("802.3ck-2022-162")
    >>> k.labels, k.case("C"), k.source
    (('A', 'B', 'C', 'D', 'E', 'F'), (1333000.0, 0.15), 'IEEE Std 802.3ck-2022 162.9.5.4, Table 162-17')
    >>> standard_jtol_mask("P802.3dj-D3.3-178").calibration, standard_jtol_mask("P802.3dj-D3.3-178").draft
    ('G', True)
    """
    s = _section()
    entries = {e["name"]: e for e in s["clauses"]}
    if name not in entries:
        raise KeyError(f"no 802.3 jitter-tolerance mask {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    t = s["tables"][e["table"]]
    draft = e["status"] == "draft"
    where = f"{t['document']} {t['subclause']}, Table {t['table']}"
    source = (where if e["path"] == t["subclause"] and e["document"] == t["document"]
              else f"{e['document']} {e['path']}: {where}")
    if draft:
        source += " (unapproved draft)"
    if "cases" in t:
        return cases_mask(name, t["cases"], source, draft=draft, calibration=(e.get("calibration") or {}).get("case"))
    return table_mask(name, t["rows"], source, draft=draft)


def jtol_parameters(name: str) -> dict[str, Parameter]:
    """The parameters a profile carries for an 802.3 clause's receiver jitter tolerance: ``jtol_mask``
    (:func:`mask_parameter` of :func:`standard_jtol_mask`) and, where the clause's entry states its reference clock
    recovery unit, ``cru_corner_mhz`` and ``cru_slope_db_per_decade`` with that unit's source (:func:`cru_transfer` reads
    them).

    Parameters
    ----------
    name : str
        A name of :func:`jtol_catalog`.

    Returns
    -------
    dict of str to Parameter

    Raises
    ------
    KeyError
        An unknown name.

    Examples
    --------
    >>> p = jtol_parameters("P802.3dj-D3.3-179")
    >>> sorted(p), p["cru_corner_mhz"].value, p["cru_slope_db_per_decade"].value
    (['cru_corner_mhz', 'cru_slope_db_per_decade', 'jtol_mask'], 4, 20)
    >>> p["cru_corner_mhz"].source
    'IEEE P802.3dj D3.3 179.9.4.2.1; 179.9.4.7'
    >>> sorted(jtol_parameters("802.3-2022-121"))           # a single-mode clause: its unit is in its TDECQ profiles
    ['jtol_mask']
    """
    out = {"jtol_mask": mask_parameter(standard_jtol_mask(name))}
    cru = jtol_catalog()[name].cru
    if cru is not None:
        out["cru_corner_mhz"] = Parameter("cru_corner_mhz", cru.corner_mhz, "MHz", cru.source)
        out["cru_slope_db_per_decade"] = Parameter("cru_slope_db_per_decade", cru.slope_db_per_decade, "dB/decade", cru.source)
    return out


def cru_transfer(profile: Profile, f_hz) -> CruTransfer:
    """The reference clock recovery unit a profile states (``cru_corner_mhz``, ``cru_slope_db_per_decade``), on ``f_hz``.

    The TDECQ profiles state the unit of their optical measurements; the catalog's electrical profiles that of their
    transmitter measurements (:func:`jtol_parameters`).

    Raises
    ------
    ProfileConflict
        A profile without ``cru_corner_mhz``.

    Examples
    --------
    >>> from linkelf.profiles.tdecq import tdecq_profile
    >>> t = cru_transfer(tdecq_profile("P802.3dj-D3.3-182-DR1-2"), [4.27e6])
    >>> t.corner_hz, round(float(abs(t.jitter[0])), 4)
    (4270000.0, 0.7071)
    >>> e = cru_transfer(Profile("ck-cr", "standard", jtol_parameters("802.3ck-2022-162")), [4e6])
    >>> e.corner_hz, round(float(abs(e.jitter[0])), 4)
    (4000000.0, 0.7071)
    """
    if "cru_corner_mhz" not in profile.parameters:
        raise ProfileConflict(f"{profile.name}: no reference clock recovery unit (cru_corner_mhz) in the profile")
    slope = profile.value("cru_slope_db_per_decade") if "cru_slope_db_per_decade" in profile.parameters else 20.0
    return reference_cru_transfer(f_hz, float(profile.value("cru_corner_mhz")) * 1e6, slope_db_per_decade=slope)
