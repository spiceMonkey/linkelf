"""TDEC as a system measurement: an NRZ transmitter's link through a profile's reference receiver, run on the time-domain engine and
read against the interface's transmitter rows.

A builder of the system catalog, beside :mod:`linkelf.system.tdecq`'s for PAM4. From a transmitter's link, whose last block gives an
optical field, and a TDEC profile (:mod:`linkelf.profiles.tdec`), :func:`run_tdec` builds one link and captures it twice:

.. code-block:: text

    transmitter -> Photodetector (1 A/W) -> Tia (flat, 1 V/A) -> RationalFilter (Bessel-Thomson, receiver_bt4_ghz)

so a capture is in W of optical power. The profile names the two patterns (``tdec_pattern``, ``tdec_check_pattern``; SSPR and PRBS13
for the OCI). Each is run for one period that settles the link and the captured whole periods after it. From the captures:

- TDEC on each pattern (:func:`~linkelf.core.analysis.optical.tdec.tdec`, the method of IEEE Std 802.3-2022 95.8.5), the row's TDEC
  the one on ``tdec_pattern``, and the two's difference; each read, as the measurement reads it, on the clock recovered from its
  capture by the profile's first-order loop (``cru_corner_mhz``, 95.8.5.1), by default (``clock_recovery=False``:
  on the transmitter's own clock);
- the OMA, the extinction ratio and the average power on ``tdec_check_pattern``;
- the transition time and the overshoot on ``tdec_pattern`` (the overshoot judged at a hit ratio of 1e-2, an assumption: the OCI
  gives none; 1e-4 reported beside it);
- RIN_OMA on ``tdec_check_pattern``, its noise on the two levels in histogram windows 1 UI wide where each level's slope is least
  within the long runs' centres (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_windows`, the rule of P802.3dj D3.3
  180.9.13), with its standard error from the periods' spread.

**RIN_OMA and the test's reflector.** The OCI measures RIN_OMA with 21.4 dB of return loss (Table 2-2, note 6): a reflection past the
transmitter beats with the light at a phase the test does not set. :func:`rin_test_links` gives the transmitter with that reflector at
each of its phases, and :func:`run_tdec` reads RIN_OMA on each and judges the worst. Without them RIN_OMA is reported and not judged.

**What a profile must hold**: the values of :data:`READS` and its ``transmitter_limits``. A profile that lacks one is refused with
what it lacks. A row of the limits that this measurement does not read (a wavelength, a side-mode suppression ratio) is named in
:attr:`TdecRun.not_judged`.

:func:`judge_sensitivity` reads a receiver sensitivity against the limit the same profile sets.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
import math
import time
from typing import Mapping

import numpy as np

from linkelf.blocks.analog import Tia
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.optical import CwLaser, Eml, Photodetector, ReflectionPair, Reflections
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.tdec import sensitivity_limit_dbm, tdec_method, tdec_profile
from linkelf.system.config import ConfiguredLink, configure

__all__ = ["READS", "RECEIVER_BLOCKS", "RIN_REFLECTOR", "RIN_TEST_PHASES", "TdecCheck", "TdecRun", "judge_sensitivity", "rin_test_links",
           "run_tdec"]

#: the profile values the run reads, beside its ``transmitter_limits``
READS = ("baud_gbd", "n_levels", "receiver_bt4_ghz", "reference_equalizer", "tdec_pattern", "tdec_check_pattern", "target_ber", "qt",
         "window_width_ui", "window_centres_ui", "scope_noise", "m1", "m2_of_pave", "oma_run_ui")

#: the blocks the run adds after the transmitter, in order
RECEIVER_BLOCKS = ("ref_pd", "ref_oe", "ref_bt4")

#: the block :func:`rin_test_links` adds past the transmitter
RIN_REFLECTOR = "rin_reflector"

#: the phases the test's reflector is taken at, rad: eight, pi/4 apart
RIN_TEST_PHASES = tuple(k * math.pi / 4 for k in range(8))

#: the quantities a run gives that a profile's rows may limit
_QUANTITIES = ("tdec_db", "oma_dbm", "average_power_dbm", "extinction_ratio_db", "transition_time_ps", "overshoot_pct",
               "rin_oma_db_per_hz", "oma_minus_tdec_dbm", "tdec_pattern_difference_db")
#: the design values :func:`rin_test_links` reads
_RIN_TEST = ("tx_reflectance_db", "rin_test_return_loss_db", "rin_test_reflector_m")


@dataclass(frozen=True)
class TdecCheck:
    """One row of the profile's transmitter limits against its figure.

    Attributes
    ----------
    quantity : str
    value : float
        The simulated figure.
    bound : {"max", "min"}
    limit : float
    unit : str
    met : bool
        ``value`` at most ``limit`` (``"max"``) or at least it (``"min"``).
    source : str
        Where the row comes from (document, table).
    """

    quantity: str
    value: float
    bound: str
    limit: float
    unit: str
    met: bool
    source: str = ""


@dataclass(frozen=True)
class TdecRun(Result):
    """What :func:`run_tdec` gives: a :class:`~linkelf.engines.base.Result` with the rows judged and the links it ran.

    ``values``, with the OCI's patterns: ``tdec_db`` (on SSPR), ``tdec_sspr_db``, ``tdec_prbs13_db``, ``tdec_pattern_difference_db``;
    ``oma_dbm``, ``oma_minus_tdec_dbm``, ``extinction_ratio_db``, ``average_power_dbm``; ``transition_time_ps`` (the slower of the two
    edges, both in ``transition_time``); ``overshoot_pct`` (the larger of the overshoot and the undershoot at a hit ratio of 1e-2;
    ``overshoot_0.01``, ``overshoot_0.0001``); ``rin_oma_db_per_hz``, its standard error ``rin_oma_se_db`` and its periods
    ``rin_oma_periods``; ``rin_oma_2ui_db_per_hz``, the reading in windows 2 UI wide; with the test's reflector
    ``rin_oma_reflector`` (per phase), ``rin_oma_label`` (the worst phase) and ``rin_oma_no_reflector_db_per_hz``; ``tdec_sspr`` and
    ``tdec_prbs13`` (each measurement's OMA, average power, crossing and windows); ``receiver_bt4_hz``, ``samples_per_ui``,
    ``periods`` and ``seed``.

    Attributes
    ----------
    checks : tuple of TdecCheck
        The rows of the profile's ``transmitter_limits`` judged, in the table's order.
    not_judged : mapping of str to str
        The rows' quantities left unjudged, each with why.
    links : mapping of str to ConfiguredLink
        ``"transmitter"`` and, per label, the transmitter with the test's reflector.
    """

    checks: tuple = ()
    not_judged: Mapping[str, str] = field(default_factory=dict)
    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        """At least one row is judged and every one judged is met (the rows of :attr:`not_judged` are not in it)."""
        return bool(self.checks) and all(c.met for c in self.checks)


# ------------------------------------------------------------------ the profile and its rows

def _profile(profile) -> Profile:
    p = tdec_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile):
        raise ProfileConflict("give a TDEC profile (linkelf.profiles.tdec.tdec_profile) or its name")
    missing = [k for k in (*READS, "transmitter_limits") if k not in p.parameters]
    if missing:
        raise ProfileConflict(f"{p.name}: a TDEC run reads {missing}, which the profile does not hold")
    if p.value("reference_equalizer") != "none":
        raise ProfileConflict(f"{p.name}: the TDEC reference receiver has no equalizer; the profile names "
                              f"{p.value('reference_equalizer')!r}")
    if int(p.value("n_levels")) != 2:
        raise ProfileConflict(f"{p.name}: TDEC is a two-level (NRZ) measurement; the profile has {p.value('n_levels')} levels "
                              "(TDECQ, run_tdecq, is PAM4's)")
    return p


def _judge(figures: Mapping, profile: Profile) -> tuple[TdecCheck, ...]:
    """Each row of the profile's transmitter limits that ``figures`` reach."""
    rows = []
    for r in profile.value("transmitter_limits"):
        q = r["quantity"]
        if q not in _QUANTITIES or q not in figures:
            continue
        v, lim = float(figures[q]), float(r["value"])
        ok = v <= lim if r["bound"] == "max" else v >= lim
        rows.append(TdecCheck(q, v, r["bound"], lim, r["unit"], bool(ok), r.get("source", "")))
    return tuple(rows)


def _worst(readings: Mapping[str, Mapping], key: str) -> str:
    """The label of the largest ``key``; a reading that is no number is the worst of all, wherever it stands, so it is never lost."""
    return max(readings, key=lambda k: (math.isnan(readings[k][key]), readings[k][key]))


def _without_rin(link: Link) -> bool:
    """Whether the link's lasers hold no intensity noise (a design built with its laser's noise off): RIN_OMA is then no RIN test's."""
    lasers = [b for b in link.blocks.values() if isinstance(b, (CwLaser, Eml))]
    return bool(lasers) and all(b.rin_db_per_hz is None for b in lasers)


# ------------------------------------------------------------------ the RIN test's reflector

def _timebase(link: Link):
    return next(b.timebase for b in link.blocks.values() if getattr(b, "timebase", None) is not None)


def _rin_reflector(profile: Profile, timebase, phase_rad="carrier") -> Reflections:
    """The RIN test's reflector past a transmitter: ``rin_test_return_loss_db`` of return loss, ``rin_test_reflector_m`` away, and the
    transmitter's own reflectance ``tx_reflectance_db``, a coherent pair at ``phase_rad`` (``"carrier"``: the pair's own)."""
    missing = [k for k in _RIN_TEST if k not in profile.parameters]
    if missing:
        raise ProfileConflict(f"{profile.name}: the RIN test's reflector reads {missing}, which the profile does not hold")
    pair = ReflectionPair(float(profile.value("tx_reflectance_db")), -float(profile.value("rin_test_return_loss_db")),
                          float(profile.value("rin_test_reflector_m")), phase_rad=phase_rad)
    return Reflections(RIN_REFLECTOR, timebase, pair, through_loss=False)


def rin_test_links(tx: Link, profile: Profile, *, phases=RIN_TEST_PHASES) -> dict[str, Link]:
    """The transmitter with the RIN test's reflector past it, at each phase: what :func:`run_tdec` takes as ``rin_links``.

    Parameters
    ----------
    tx : Link
        The transmitter, its last block giving an optical field.
    profile : Profile
        The transmitter's design profile, which holds ``tx_reflectance_db`` (its reflectance), ``rin_test_return_loss_db`` (the
        test's return loss, 21.4 dB for the OCI) and ``rin_test_reflector_m`` (the reflector's distance).
    phases : sequence of float, default :data:`RIN_TEST_PHASES`
        The reflection's phases against the light, rad.

    Returns
    -------
    dict of str to Link
        By label, ``"0pi/4"`` to ``"7pi/4"``; new links, not edits of the transmitter.

    Raises
    ------
    LinkError
        A transmitter that holds the test's reflector already.
    ProfileConflict
        A profile that lacks one of the three values.
    """
    if RIN_REFLECTOR in tx.blocks:
        raise LinkError(f"the transmitter holds the RIN test's reflector ({RIN_REFLECTOR}) already: give it without")
    tb = _timebase(tx)
    out = {}
    for ph in phases:
        b = _rin_reflector(profile, tb, float(ph))
        out[f"{float(ph) / (math.pi / 4):g}pi/4"] = _after(tx, (b,))
    return out


def _after(tx: Link, blocks) -> Link:
    """``tx`` with ``blocks`` after its last block: a new link, not an edit."""
    return dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in blocks}},
                               through=tuple(tx.through) + tuple(b.name for b in blocks), aggressors=list(tx.aggressors),
                               routes=list(tx.routes))


# ------------------------------------------------------------------ the captures

def _check_transmitter(tx: Link) -> None:
    last = tx.blocks[tx.through[-1]]
    if last.output_domain != "field":
        raise LinkError(f"the transmitter's last block {tx.through[-1]!r} gives {last.output_domain}: a TDEC run takes an optical field")
    taken = set(RECEIVER_BLOCKS) & set(tx.blocks)
    if taken:
        raise LinkError(f"the transmitter holds blocks named as the reference receiver's: {sorted(taken)}")
    levels = getattr(tx.blocks[tx.through[0]], "n_levels", None)
    if levels is not None and int(levels) != 2:
        raise LinkError(f"TDEC is a two-level (NRZ) measurement and the transmitter sends {int(levels)} levels: TDECQ "
                        "(linkelf.system.run_tdecq) is PAM4's")


def _periods(conf: ConfiguredLink, engine, pattern: str, held: int, m: int, seed: int):
    """``held`` whole periods of ``pattern`` at the reference receiver's output after one that settles (one fewer where the run ends
    short of the last), one period's symbols from the same place, the periods held, and the engine's result."""
    n = pattern_period(Stimulus(pattern))
    r = engine.run(conf, Stimulus(pattern), n * (held + 1), record=(RECEIVER_BLOCKS[-1],), seed=seed, skip_ui=0)
    x0, y = r.values["outputs"][RECEIVER_BLOCKS[-1]]
    sym = np.asarray(r.values["symbols"], dtype=int)
    y = np.asarray(y, dtype=float)
    first = int(x0) + n * m                                       # the run's second period on: whole periods after one settles
    k0 = -(-first // (n * m)) * n                                # the first symbol of a whole period at or after it
    while k0 * m - int(x0) + held * n * m > y.size:              # a run's end short of the last period: one fewer
        held -= 1
    return y[k0 * m - int(x0): k0 * m - int(x0) + held * n * m], sym[k0: k0 + n], held, r


def _rin(waveform, bits, m: int, held: int, offset: int, b_n: float) -> dict:
    """RIN_OMA of ``held`` periods: in the 1 UI windows at the least slope, in windows 2 UI wide, and its standard error from the
    periods' spread."""
    from linkelf.core.analysis.optical.signal_checks import rin_xoma
    from linkelf.core.analysis.optical.tdecq import capture

    n = bits.size * m
    fig = float(rin_xoma(capture(waveform, m, 3 * bits, offset=offset), b_n))
    wide = float(rin_xoma(capture(waveform, m, 3 * bits, offset=offset), b_n, window_ui=2.0))
    each = np.array([10.0 ** (rin_xoma(capture(waveform[j * n:(j + 1) * n], m, 3 * bits, offset=offset), b_n) / 10.0)
                     for j in range(held)])
    se = float(10.0 / np.log(10.0) * np.std(each, ddof=1) / np.sqrt(held) / np.mean(each)) if held > 1 else float("nan")
    return {"rin_oma_db_per_hz": fig, "rin_oma_2ui_db_per_hz": wide, "periods": int(held), "se_db": se}


# ------------------------------------------------------------------ the run

@runs_already_tracked                     # a transmitter's measurement: its stress, already tracked
def run_tdec(tx: Link, profile, *, engine=None, periods: int = 4, rin_periods: int = 32, seed: int = 0,
             rin_links: Mapping[str, Link] | None = None, clock_recovery: bool = True) -> TdecRun:
    """TDEC and the other transmitter figures of an NRZ optical transmitter against a profile's rows, through the time-domain engine
    (module notes).

    Parameters
    ----------
    tx : Link
        The transmitter, two levels, its through path ending in an optical field at the test point.
    profile : Profile or str
        A TDEC profile (:mod:`linkelf.profiles.tdec`), or its name (``"OCI-1.0-200G-NRZ"``).
    engine : TimeDomainEngine, optional
    periods : int, default 4
        Whole periods of each pattern captured for TDEC, the levels and the edges, after one period that settles the run.
    rin_periods : int, default 32
        Whole periods of the check pattern RIN_OMA is read on: some 30 UI a period lie in its windows, so a few periods leave it
        loose (its standard error is ``rin_oma_se_db``).
    seed : int, default 0
        The runs' seed.
    rin_links : mapping of str to Link, optional
        The transmitter with the RIN test's reflector, by a label (:func:`rin_test_links`): RIN_OMA is read on each and the worst is
        the row's. None: RIN_OMA is read with no reflector, reported and not judged; nor is it judged where the transmitter's laser
        holds no intensity noise.
    clock_recovery : bool, default True
        True, the default, as the standard's measurement reads it: TDEC is read on a clock recovered from each
        capture, the first-order loop of the profile's ``cru_corner_mhz`` (10 MHz, IEEE Std 802.3-2022 95.8.5.1;
        :func:`~linkelf.core.analysis.optical.tdecq.recover_clock`), the recovered time's peak-to-peak excursion reported per pattern
        as ``recovered_pp_ui``. False: on the transmitter's own clock. The other figures are read on the transmitter's clock either
        way.

    Returns
    -------
    TdecRun

    Raises
    ------
    ValueError
        ``periods`` or ``rin_periods`` below 1, or a pattern that does not repeat.
    LinkError
        A transmitter whose last block gives no field, that sends other than two levels, or that holds a block of a reference
        receiver block's name.
    ProfileConflict
        A profile that lacks a value the run reads (:data:`READS`), or that is no two-level measurement without an equalizer; with
        ``clock_recovery``, one that gives no ``cru_corner_mhz``.

    Examples
    --------
    The micro-ring co-packaged design's transmitter at TP2 (a capture shorter than the default, on a coarser grid; RIN_OMA with no
    reflector, so not judged):

    >>> from linkelf.profiles.mrm_cpo_nrz import mrm_cpo_nrz_profile
    >>> from linkelf.system import build_link, run_tdec
    >>> tx = build_link(mrm_cpo_nrz_profile(), part="transmitter", samples_per_ui=32)
    >>> r = run_tdec(tx, "OCI-1.0-200G-NRZ", periods=1, rin_periods=1)
    >>> [(c.quantity, c.bound, c.limit, c.met) for c in r.checks if c.quantity in ("tdec_db", "extinction_ratio_db")]
    [('tdec_db', 'max', 3.4, True), ('extinction_ratio_db', 'min', 3.5, True)]
    >>> sorted(r.not_judged)[-2:]
    ['tx_reflectance_db', 'wavelength_nm']
    >>> "rin_oma_db_per_hz" in r.not_judged
    True

    TDEC read on the profile's recovered clock, the default (``clock_recovery=False`` reads it on the transmitter's own):

    >>> dict(r.provenance.methods)["clock_recovery_mhz"], r.values["tdec_sspr"]["recovered_pp_ui"] > 0
    ('10', True)
    """
    from linkelf.core.analysis.optical.excursion import excursions
    from linkelf.core.analysis.optical.signal_checks import noise_bandwidth_hz, transition_time
    from linkelf.core.analysis.optical.tdec import oma_runs, tdec
    from linkelf.core.analysis.optical.tdecq import capture, recover_clock
    from linkelf.core.operators.filters import bessel_thomson_3db_zpk, zpk_response
    from linkelf.engines.timedomain import TimeDomainEngine

    p = _profile(profile)
    if clock_recovery and "cru_corner_mhz" not in p.parameters:
        raise ProfileConflict(f"{p.name}: no clock recovery (cru_corner_mhz) in the profile to read TDEC on; give clock_recovery=False "
                              "to read it on the transmitter's own clock")
    if int(periods) < 1 or int(rin_periods) < 1:
        raise ValueError("periods and rin_periods are at least 1")
    _check_transmitter(tx)
    for lk in (rin_links or {}).values():
        _check_transmitter(lk)
    names = (str(p.value("tdec_pattern")), str(p.value("tdec_check_pattern")))
    for name in names:
        if pattern_period(Stimulus(name)) is None:
            raise ValueError(f"a capture is whole periods of a pattern; {name!r} does not repeat")
    engine = TimeDomainEngine() if engine is None else engine
    tb = _timebase(tx)
    m = tb.samples_per_ui
    bw = float(p.value("receiver_bt4_ghz")) * 1e9
    zpk = bessel_thomson_3db_zpk(bw, 4)
    ref = [Photodetector("ref_pd", tb, responsivity_a_per_w=1.0, shot_noise=False), Tia("ref_oe", tb, z_t_ohm=1.0),
           RationalFilter("ref_bt4", zpk, tb)]
    conf = configure(_after(tx, ref))          # the transmitter alone, on its own grid: no profile's noise or table to place
    links = {"transmitter": conf}
    said: dict = {}                            # each warning's text, with the runs that gave it
    provenance = None
    out: dict = {"receiver_bt4_hz": bw, "samples_per_ui": m, "periods": int(periods), "seed": int(seed)}
    method = tdec_method(p)
    caps, long = {}, {}
    for name in dict.fromkeys(names):
        t0 = time.perf_counter()
        held = max(int(periods), int(rin_periods)) if name == names[1] else int(periods)
        y, bits, held, r = _periods(conf, engine, name, held, m, seed)
        provenance = provenance or r.provenance
        for w in r.provenance.warnings:
            said.setdefault(w, []).append(name)
        whole = capture(y, m, bits)                               # aligned where its samples best match the bits
        long[name] = (whole, held)
        c = capture(y[: int(periods) * bits.size * m], m, bits, offset=whole.offset)
        caps[name] = (c, bits)
        read, followed = (recover_clock(c, float(p.value("baud_gbd")) * 1e9, float(p.value("cru_corner_mhz")) * 1e6)
                          if clock_recovery else (c, None))
        res = tdec(read, method)
        out[f"tdec_{name.lower()}_db"] = float(res.tdec_db)
        out[f"tdec_{name.lower()}"] = {"tdec_db": float(res.tdec_db), "oma_w": float(res.oma), "p_ave_w": float(res.p_ave),
                                       "offset_samples": int(c.offset), "crossing_ui": float(res.crossing_ui),
                                       "windows_ui": [float(w) for w in res.windows_ui], "seconds": time.perf_counter() - t0}
        if followed is not None:
            out[f"tdec_{name.lower()}"]["recovered_pp_ui"] = float(np.ptp(followed))
    out["tdec_db"] = out[f"tdec_{names[0].lower()}_db"]
    out["tdec_pattern_difference_db"] = abs(out["tdec_db"] - out[f"tdec_{names[1].lower()}_db"])

    c2, bits2 = caps[names[1]]                                   # the levels, on the check pattern
    oma = float(oma_runs(c2, run_ui=int(p.value("oma_run_ui"))))
    avg = float(np.mean(c2.waveform))
    p1, p0 = avg + oma / 2, avg - oma / 2
    out.update(oma_dbm=float(10 * np.log10(oma * 1e3)), average_power_dbm=float(10 * np.log10(avg * 1e3)),
               extinction_ratio_db=float(10 * np.log10(p1 / p0)), oma_minus_tdec_dbm=float(10 * np.log10(oma * 1e3)) - out["tdec_db"])

    cs, bs = caps[names[0]]                                      # the edges, on TDEC's own pattern
    four = capture(cs.waveform, m, 3 * bs, offset=cs.offset)    # the two-level pattern as levels 0 and 3, the PAM4 readers' form
    tt = transition_time(four)
    out["transition_time_ps"] = float(np.maximum(tt.rise_ui, tt.fall_ui) * tb.ui_s * 1e12)  # NaN stays NaN
    out["transition_time"] = {"rise_ps": float(tt.rise_ui * tb.ui_s * 1e12), "fall_ps": float(tt.fall_ui * tb.ui_s * 1e12)}
    for hit in (1e-2, 1e-4):
        e = excursions(four, hit)
        out[f"overshoot_{hit:g}"] = {"overshoot_pct": float(e.overshoot_pct), "undershoot_pct": float(e.undershoot_pct)}
    out["overshoot_pct"] = float(np.maximum(out["overshoot_0.01"]["overshoot_pct"], out["overshoot_0.01"]["undershoot_pct"]))

    b_n = noise_bandwidth_hz(lambda f: zpk_response(f, zpk), f_max_hz=10 * bw)
    w2, held = long[names[1]]
    bare = _rin(w2.waveform, bits2, m, held, w2.offset, b_n)
    out.update(rin_oma_db_per_hz=bare["rin_oma_db_per_hz"], rin_oma_2ui_db_per_hz=bare["rin_oma_2ui_db_per_hz"],
               rin_oma_periods=bare["periods"], rin_oma_se_db=bare["se_db"])
    if rin_links:                                                # the test: its reflector at each phase, the worst the row's
        out["rin_oma_no_reflector_db_per_hz"] = out["rin_oma_db_per_hz"]
        out["rin_oma_no_reflector_se_db"] = out["rin_oma_se_db"]
        out["rin_oma_no_reflector_2ui_db_per_hz"] = out["rin_oma_2ui_db_per_hz"]
        found = {}
        for label, lk in rin_links.items():
            t0 = time.perf_counter()
            c = links[str(label)] = configure(_after(lk, ref))
            y, bits, held, r = _periods(c, engine, names[1], int(rin_periods), m, seed)
            for w in r.provenance.warnings:
                said.setdefault(w, []).append(f"{names[1]} with the reflector at {label}")
            whole = capture(y, m, bits)
            found[str(label)] = {**_rin(whole.waveform, bits, m, held, whole.offset, b_n), "seconds": time.perf_counter() - t0}
        worst = _worst(found, "rin_oma_db_per_hz")
        worst2 = _worst(found, "rin_oma_2ui_db_per_hz")
        out["rin_oma_reflector"] = found
        out.update(rin_oma_db_per_hz=found[worst]["rin_oma_db_per_hz"], rin_oma_se_db=found[worst]["se_db"],
                   rin_oma_periods=found[worst]["periods"], rin_oma_label=worst,
                   rin_oma_2ui_db_per_hz=found[worst2]["rin_oma_2ui_db_per_hz"], rin_oma_2ui_label=worst2)

    checks = _judge(out, p)
    not_judged = {r["quantity"]: "not read by this measurement" for r in p.value("transmitter_limits") if r["quantity"] not in _QUANTITIES}
    unfit = [] if rin_links else ["read with no reflector past the transmitter; the row is measured with the test's return loss "
                                  "(rin_test_links gives the transmitter with it)"]
    if any(_without_rin(lk) for lk in (rin_links or {"": tx}).values()):
        unfit.append("the transmitter's laser holds no intensity noise (its noise is off), which the row is about")
    if unfit and any(c.quantity == "rin_oma_db_per_hz" for c in checks):
        checks = tuple(c for c in checks if c.quantity != "rin_oma_db_per_hz")
        not_judged["rin_oma_db_per_hz"] = "; ".join(unfit)
    warned = [f"{', '.join(runs)}: {w}" for w, runs in said.items()]
    baud = 1.0 / (tb.ui_s * 1e9)
    if abs(baud / float(p.value("baud_gbd")) - 1.0) > 1e-4:
        warned.append(f"the transmitter runs at {baud:g} GBd and {p.name} judges {float(p.value('baud_gbd')):g} GBd: the rows are read, "
                      "and the run makes no claim against the interface")
    provenance = dataclasses.replace(provenance, profiles=(p.name,), warnings=tuple(warned),
                                     overrides=provenance.overrides + tuple(p.replaced),
                                     methods=provenance.methods + ((("clock_recovery_mhz", f"{float(p.value('cru_corner_mhz')):g}"),)
                                                                   if clock_recovery else ()) + (("patterns", ", ".join(names)),
                                                                   ("rin_reflector_phases", str(len(rin_links or {})))))
    return TdecRun(values=out, budget={}, provenance=provenance, checks=checks, not_judged=not_judged, links=links)


# ------------------------------------------------------------------ a receiver sensitivity against the profile's limit

def judge_sensitivity(result, profile) -> dict:
    """An optical link's simulated receiver sensitivity against the limit a TDEC profile sets.

    The limit (``rx_sensitivity_oma_max``) is the larger of a constant and an offset from the TDEC of the transmitter the receiver is
    measured with: for the OCI max(-8.2, TDEC - 9.6) dBm of OMA at TP3. It is judged by the sensitivity's interval, at the profile's
    own error ratio (``target_ber``):

    - met where the interval's upper end is at or below the constant: the limit lies there or above it, whatever the TDEC;
    - not met where the interval's lower end is above the limit at the largest TDEC the profile allows a transmitter (the ``tdec_db``
      row of its ``transmitter_limits``): no conforming transmitter raises the limit to it;
    - between the two it depends on the transmitter's TDEC, a run of its own (:func:`run_tdec`): the rule is given and no verdict.

    There is no verdict either for a search that did not converge, a sensitivity read at another error ratio, or one whose interval
    is missing or not finite at both ends: none of them is proof.

    Parameters
    ----------
    result : SystemResult
        What :func:`~linkelf.system.link_analysis.optical_sensitivity` gave: ``values["sensitivity"]`` with ``rx_oma_at_target_dbm``,
        ``power_margin_db``, ``power_margin_interval_db``, ``target`` and ``converged``.
    profile : Profile or str
        A TDEC profile, or its name.

    Returns
    -------
    dict
        ``sensitivity_oma_dbm``; ``sensitivity_interval_dbm`` (least, greatest), the power margin's interval read as the sensitivity's,
        or None; ``limit_dbm``, the constant; ``greatest_limit_dbm``, the limit at the profile's largest TDEC, or None where it sets
        none; ``judged_at_dbm``, the interval's upper end, or None; ``met``, True, False or None; ``why``, what the verdict, or the
        lack of one, rests on; ``tdec_needed_db``, where the transmitter's TDEC decides it the least at which the limit reaches
        ``judged_at_dbm``, else None; ``rule`` and ``source``.

    Raises
    ------
    ValueError
        A result with no sensitivity in received OMA.
    ProfileConflict
        A profile with no ``rx_sensitivity_oma_max`` or no ``target_ber``.

    Examples
    --------
    >>> from types import SimpleNamespace
    >>> def result(oma, margin, interval):
    ...     return SimpleNamespace(values={"sensitivity": {"rx_oma_at_target_dbm": oma, "power_margin_db": margin, "target": 2.4e-4,
    ...                                                    "power_margin_interval_db": interval, "converged": True}})
    >>> j = judge_sensitivity(result(-11.7, 5.5, (5.4, 5.6)), "OCI-1.0-200G-NRZ")
    >>> j["limit_dbm"], round(j["judged_at_dbm"], 3), j["met"]
    (-8.2, -11.6, True)
    >>> j = judge_sensitivity(result(-8.25, 2.0, (1.9, 2.1)), "OCI-1.0-200G-NRZ")
    >>> j["met"], round(j["tdec_needed_db"], 3)
    (None, 1.45)
    >>> j = judge_sensitivity(result(-5.9, 1.0, (0.9, 1.1)), "OCI-1.0-200G-NRZ")
    >>> j["met"], round(j["greatest_limit_dbm"], 3)
    (False, -6.2)
    """
    p = tdec_profile(profile) if isinstance(profile, str) else profile
    if "rx_sensitivity_oma_max" not in p.parameters:
        raise ProfileConflict(f"{p.name}: the profile sets no receiver sensitivity (rx_sensitivity_oma_max)")
    if "target_ber" not in p.parameters:
        raise ProfileConflict(f"{p.name}: the profile names no error ratio its sensitivity is read at (target_ber)")
    sens = (getattr(result, "values", None) or {}).get("sensitivity") or {}
    if sens.get("rx_oma_at_target_dbm") is None:
        raise ValueError("the result holds no receiver sensitivity in received OMA (linkelf.system.optical_sensitivity gives one)")
    row = p.parameters["rx_sensitivity_oma_max"]
    eq = row.value
    limit, offset = float(eq["constant_dbm"]), float(eq["offset_db"])
    most = [float(r["value"]) for r in (p.value("transmitter_limits") if "transmitter_limits" in p.parameters else ())
            if r["quantity"] == "tdec_db" and r["bound"] == "max"]
    greatest = sensitivity_limit_dbm(p, min(most)) if most else None
    oma = float(sens["rx_oma_at_target_dbm"])
    margins = sens.get("power_margin_interval_db")
    interval = None
    if margins is not None and all(math.isfinite(float(x)) for x in (*margins, oma, sens["power_margin_db"])):
        margin = float(sens["power_margin_db"])                   # a margin's change is the sensitivity's, opposite in sign
        interval = (oma + margin - float(margins[1]), oma + margin - float(margins[0]))
    target, goal = sens.get("target", getattr(result, "target", None)), float(p.value("target_ber"))
    met = needed = None
    if sens.get("converged") is False or not math.isfinite(oma):
        why = "the search for the sensitivity did not converge, so there is none to judge"
    elif target is None or not math.isclose(float(target), goal, rel_tol=1e-9):
        why = (("the sensitivity names no error ratio" if target is None else
                f"the sensitivity is read at an error ratio of {float(target):g}") + f" and the limit is set at {goal:g}")
    elif interval is None:
        why = (f"{oma:.2f} dBm has no interval finite at both ends, so it proves nothing (more bits, or a wider search, give one)")
    elif interval[1] <= limit:
        met = True
        why = f"{interval[1]:.2f} dBm, its 99 % interval's upper end, is at or below {limit:g} dBm, whatever the transmitter's TDEC"
    elif greatest is not None and interval[0] > greatest:
        met = False
        why = (f"{interval[0]:.2f} dBm, its 99 % interval's lower end, is above {greatest:g} dBm, the limit at the largest TDEC the "
               f"interface allows a transmitter ({min(most):g} dB)")
    else:
        needed = interval[1] - offset
        why = (f"{interval[1]:.2f} dBm, its 99 % interval's upper end, is above {limit:g} dBm, so it depends on the TDEC of the "
               f"transmitter it is measured with (the limit reaches it from a TDEC of {needed:.2f} dB)")
    return {"sensitivity_oma_dbm": oma, "sensitivity_interval_dbm": interval, "limit_dbm": limit, "greatest_limit_dbm": greatest,
            "judged_at_dbm": None if interval is None else interval[1], "met": met, "why": why, "tdec_needed_db": needed,
            "rule": eq["expression"], "source": row.source}
