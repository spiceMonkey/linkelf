"""The optical transmitter's checks beside TDECQ: the transmitter transition time, the average launch power of the OFF transmitter,
the lane wavelength and the side-mode suppression ratio, each against its row of a TDECQ profile's transmit table (IEEE Std
802.3-2022 Tables 121-6, 122-9, 122-10, 124-6, 140-6, 151-7; P802.3dj D3.3 Tables 180-7, 181-5, 182-7, 183-6).

A builder of the system catalog, beside :mod:`linkelf.system.tdecq`. Its measurements are not TDECQ's: the transition
time is read on its own pattern (the square wave or SSPRQ for the 2022 clauses, SSPRQ for the drafts) through a short patch cable,
with no return loss and no test fiber, and the OFF power on the transmitter with its light turned off; so they have a run of their
own and their own report, and a TDECQ report is unchanged by them. From a transmitter's link (its last block gives an optical field)
and a TDECQ profile (:mod:`linkelf.profiles.tdecq`, its ``transmitter_limits``, ``transition_time_bw_ghz`` and ``test_patterns``):

- **the transmitter transition time** (121.8.7, 122.8.7, 124.8.7, 140.7.10, 151.8.10; 180.9.12 to 183.9.12): the transmitter, an O/E
  converter and an oscilloscope (:func:`transition_time_receiver`)

  .. code-block:: text

      transmitter -> Photodetector (1 A/W) -> Tia (flat, 1 ohm) -> RationalFilter (fourth-order Bessel-Thomson)

  at the 3 dB bandwidth the clause gives the transition time (``transition_time_bw_ghz``: 13.28125 GHz for 121 and 122, 26.5625 GHz
  for 124, 140 and 151, the reference receiver's 53.125 GHz for 180 and 181 and 56.71875 GHz for 182 and 183), every transmitter
  optical measurement being made through a short patch cable unless the clause says otherwise (121.8, 180.9 and their counterparts),
  so with no return loss, no test fiber and no trial noise. The capture is read on the clock the profile's ``clock_recovery`` recovers,
  as TDECQ's are (the drafts' reference receiver of 180.9.2 holds its clock recovery unit; the 2022 clauses name only the O/E
  converter and oscilloscope, and a transmitter without jitter reads the same either way), and
  :func:`~linkelf.core.analysis.optical.signal_checks.transition_time` times its edges: 20 % to 80 % of OMA_outer, the slower edge.
  The pattern is one the clause's table names for the transition time (:func:`test_pattern`); any other is refused. The capture is as
  long as TDECQ's (the profile's ``capture_periods`` and ``settle_periods`` of its TDECQ pattern, in whole periods of the pattern
  used: one period of SSPRQ, or 4,096 of the square wave);
- **the average launch power of the OFF transmitter** (the transmit tables; the transmit disable functions, 121.5.7 and 121.5.8 and
  their counterparts, turn the optical transmitter off until it meets that limit): the clauses describe the optical transmitter
  turned off, its light, not its modulation: a transmitter whose drive is off and whose laser is on emits its average power, 12 to 35
  dB above every OFF limit. :func:`transmitter_off` gives the transmitter with every source of light at no power, which leaks nothing;
  a transmitter that leaks light when off is the user's model, given as ``off``. Its average optical power at its output (the last
  block's ``power_w``) is read over the same number of symbols as the transition time's capture, after as many again, on a pattern
  the clause names for the average optical power;
- **the lane wavelength** (121.8.2 and its counterparts): the centre wavelength of the transmitter's one source of light (its block's
  ``wavelength_nm``), within the closed range of the lane under test, or of the lane whose range holds it;
- **the side-mode suppression ratio** (121.8.2 and its counterparts, measured per IEC 61280-1-3): no laser model of LinkElf carries
  side modes, so the SMSR is the transmitter's declared property, given as ``smsr_db``, and judged as given.

Each check is a :class:`~linkelf.engines.timedomain.objective.Check` (the measured value, its limit, the margin, positive inside),
and the verdict ``"pass"`` when every check passes, else ``"fail"``: these measurements rest on no search, so each is proven.

Beside them, two checks of the same transmit table:

- **RIN referred to OMA** (:func:`run_rin_check`; IEEE Std 802.3-2022 121.8.8, 122.8.8, 124.8.8, 140.7.11, 151.8.11; P802.3dj D3.3
  180.9.13 to 183.9.13): RIN_xOMA against the table's maximum (the profile's ``rin_xoma_max_db_per_hz``), measured with the table's
  optical return loss x (``rin_orl_db``, the table's optical return loss tolerance) as the clause says (``rin_method``):

  - by IEEE Std 802.3-2022 52.9.6 for the 2022 clauses: the transmitter through one reflection of x dB (a
    :class:`~linkelf.blocks.optical.ReflectionPair` with the transmitter's reflectance, as TDECQ's channel has it, polarization
    aligned for the greatest noise), an O/E converter and a fourth-order Bessel-Thomson filter whose upper -3 dB is about the
    signaling rate (``rin_filter_bw_baud``), AC-coupled; P_N with the transmitter's modulation off and its light on
    (:func:`modulation_off`), P_M with the square wave on, and Equation (52-1) over the filter's noise bandwidth
    (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_modulation_off`);
  - by Equation (180-21) for the drafts: the noise on P0 and P3 at the output of the reference receiver (its O/E, its clock recovery
    and its Bessel-Thomson response at ``receiver_bw_ghz``) with x dB of return loss, on a pattern of the OMA_outer measurement, over
    the reference receiver's noise bandwidth (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma`).

  Its own runs and its own result (:class:`RinCheckRun`), not an entry of :data:`TX_CHECKS`: the RIN is measured through the return
  loss and its own measuring system, where the transition time is measured through a short patch cable, and an entry there would
  change the default checks of every existing call;
- **the transmitter's reflectance** (:func:`check_transmitter_reflectance`; the transmit tables, defined looking into the
  transmitter): no model of LinkElf measures a reflectance, so it is the transmitter's declared property, judged as given against
  ``tx_reflectance_max_db``, as the SMSR is. With no value declared the check is not run, never a pass. The optical return loss
  tolerance stays a condition of the TDECQ run (its :class:`~linkelf.blocks.optical.ReflectionPair`); given that run, the check
  also reads, without changing it, that the run applied at least the table's return loss. The receiver's reflectance is
  :func:`~linkelf.system.stressed_rx.check_receiver_reflectance`; both give a :class:`ReflectanceCheck`.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.blocks.analog import Tia
from linkelf.blocks.base import Probe
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.optical import Photodetector
from linkelf.core.analysis.optical import signal_checks as S
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.operators.filters import bessel_thomson_zpk, zpk_response
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Provenance, Result
from linkelf.engines.timedomain.objective import Check
from linkelf.engines.timedomain.solvers import capture_from_run
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.design import design_profile
from linkelf.profiles.stressed_rx import RIN_METHODS
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.tdecq import _BT4_3DB, TdecqRun, _profile, reference_receiver

__all__ = ["TX_CHECKS", "QUANTITIES", "ENGINE_PATTERNS", "TT_BLOCKS", "TransmitterLimit", "TransmitterChecksRun", "transmitter_limits",
           "test_pattern", "transmitter_wavelength", "transmitter_off", "transition_time_receiver", "measure_transition_time",
           "measure_off_power", "judge_transmitter", "run_transmitter_checks", "RIN_METHODS", "RIN_QUANTITY", "RinSpec", "RinMeasurement",
           "RinCheckRun", "rin_spec", "rin_pattern", "modulation_off", "rin_measuring_system", "measure_rin", "run_rin_check",
           "REFLECTANCE_SIDES", "ReflectanceCheck", "judge_reflectance", "tdecq_return_loss", "check_transmitter_reflectance"]

#: the checks of :func:`run_transmitter_checks`, by name
TX_CHECKS = ("transition_time", "off_power", "wavelength", "smsr")

#: the quantity each check reads, as the profile's ``transmitter_limits`` name it
QUANTITIES = {"transition_time": "transition_time_ps", "off_power": "off_power_dbm", "wavelength": "wavelength_nm", "smsr": "smsr_db"}

#: the row of the clause's pattern table each measured check is read on (``test_patterns``)
_MEASUREMENT = {"transition_time": "transition_time", "off_power": "average_power"}

#: the patterns of the clauses' tables the time-domain engine sends, by the tables' names for them
ENGINE_PATTERNS = {"SQUARE_WAVE": Stimulus("SQUARE_WAVE"), "SSPRQ": Stimulus("SSPRQ"), "PRBS13Q": Stimulus("PRBS13Q", convention="802.3"),
                   "PRBS31Q": Stimulus("PRBS31Q", convention="802.3")}

#: the blocks :func:`transition_time_receiver` adds after the transmitter, in order
TT_BLOCKS = ("tt_pd", "tt_oe", "tt_bt4")

_BOUNDS = ("max", "min", "range")


@dataclass(frozen=True)
class TransmitterLimit:
    """One row of a transmit table that :func:`judge_transmitter` checks.

    Attributes
    ----------
    quantity : str
        One of :data:`QUANTITIES`' values: ``transition_time_ps``, ``off_power_dbm``, ``wavelength_nm``, ``smsr_db``.
    bound : {"max", "min", "range"}
        At most, at least, or within (``"range"``: ``value`` is one closed range ``(low, high)`` per lane).
    value : float or tuple of (float, float)
    unit : str
    source : str

    Examples
    --------
    >>> TransmitterLimit("wavelength_nm", "range", ((1304.5, 1317.5),), "nm").value
    ((1304.5, 1317.5),)
    """

    quantity: str
    bound: str
    value: object
    unit: str = ""
    source: str = ""

    def __post_init__(self):
        if self.quantity not in QUANTITIES.values():
            raise ValueError(f"{self.quantity!r} is not a quantity of the transmitter checks: {tuple(QUANTITIES.values())}")
        if self.bound not in _BOUNDS:
            raise ValueError(f"a transmitter limit's bound is one of {_BOUNDS}, not {self.bound!r}")
        if self.bound == "range":
            lanes = tuple((float(lo), float(hi)) for lo, hi in self.value)
            if not lanes or any(not lo <= hi for lo, hi in lanes):
                raise ValueError(f"{self.quantity}: a range is one (low, high) per lane, low not above high")
            object.__setattr__(self, "value", lanes)
        else:
            object.__setattr__(self, "value", float(self.value))


def _rows(p: Profile) -> tuple:
    if "transmitter_limits" not in p.parameters:
        raise ProfileConflict(f"{p.name}: no transmitter_limits: give a TDECQ profile of linkelf.profiles.tdecq")
    return p.value("transmitter_limits")


def transmitter_limits(profile) -> tuple[TransmitterLimit, ...]:
    """The rows of a TDECQ profile's transmit table that the transmitter checks judge.

    Examples
    --------
    >>> [(x.quantity, x.bound, x.value) for x in transmitter_limits("802.3-2022-140-100GBASE-DR")][:3]
    [('transition_time_ps', 'max', 17.0), ('off_power_dbm', 'max', -15.0), ('smsr_db', 'min', 30.0)]
    """
    p = _profile(profile)
    return tuple(TransmitterLimit(r["quantity"], r["bound"], r["value"], r.get("unit", ""), r.get("source", "")) for r in _rows(p))


def test_pattern(profile, measurement: str, pattern: str | None = None) -> Stimulus:
    """The stimulus of a measurement: a pattern the profile's clause names for it, which the time-domain engine sends.

    Parameters
    ----------
    profile : Profile or str
        A TDECQ profile (its ``test_patterns``, the clause's table).
    measurement : str
        A row of the table: ``"transition_time"``, ``"average_power"``, ...
    pattern : str, optional
        One of the row's patterns; default the first of them, in the table's order, that the engine sends.

    Raises
    ------
    ProfileConflict
        A measurement the table has no row for; a pattern the row does not name (the clause measures it on another); a pattern the
        engine does not send (the scrambled idle, a valid signal, the inner FEC's PRBS31), or a row with none it sends.

    Examples
    --------
    >>> test_pattern("802.3-2022-121-200GBASE-DR4", "transition_time").pattern
    'SQUARE_WAVE'
    >>> test_pattern("P802.3dj-D3.3-180-DR1", "transition_time").pattern
    'SSPRQ'
    """
    p = _profile(profile)
    table = p.value("test_patterns") if "test_patterns" in p.parameters else None
    if table is None or measurement not in table:
        raise ProfileConflict(f"{p.name}: its clause's pattern table ({p.parameters['test_patterns'].source if table else 'none'}) "
                              f"has no row {measurement!r}")
    named = tuple(table[measurement])
    if pattern is None:
        sent = [x for x in named if x in ENGINE_PATTERNS]
        if not sent:
            raise ProfileConflict(f"{p.name}: the patterns its clause names for {measurement} ({', '.join(named)}) are none the "
                                  f"time-domain engine sends ({', '.join(ENGINE_PATTERNS)})")
        pattern = sent[0]
    if pattern not in named:
        raise ProfileConflict(f"{p.name}: {p.parameters['test_patterns'].source} names {', '.join(named)} for {measurement}, not "
                              f"{pattern!r}")
    if pattern not in ENGINE_PATTERNS:
        raise ProfileConflict(f"{p.name}: the time-domain engine does not send the {pattern} pattern; for {measurement} give one of "
                              f"{[x for x in named if x in ENGINE_PATTERNS]}")
    return ENGINE_PATTERNS[pattern]


test_pattern.__test__ = False      # not a pytest test, whatever its name


def transmitter_wavelength(tx: Link) -> float:
    """The centre wavelength (nm) of a transmitter's one source of light: its block's ``wavelength_nm``.

    Raises
    ------
    LinkError
        A transmitter with no source of light, or with sources of several wavelengths.
    """
    found = {float(b.wavelength_nm) for b in tx.blocks.values() if hasattr(b, "carrier_hz") and getattr(b, "wavelength_nm", None)}
    if len(found) != 1:
        raise LinkError(f"the transmitter has {len(found)} wavelengths ({sorted(found)}): its wavelength is that of its one source of "
                        "light")
    return found.pop()


def transmitter_off(tx: Link) -> Link:
    """The transmitter with its output disabled: every source of light (a block with a carrier and a ``power_dbm``, such as a
    :class:`~linkelf.blocks.optical.CwLaser` or an :class:`~linkelf.blocks.optical.Eml`) at no power, ``-inf`` dBm.

    What the transmit disable functions of the optical PMD clauses do (IEEE Std 802.3-2022 121.5.7 and 121.5.8, and their counterparts):
    they turn the optical transmitter off, so its light, not its modulation; nothing leaks from this model. A new link, not an edit.

    Raises
    ------
    LinkError
        A transmitter with no source of light.

    Examples
    --------
    >>> from linkelf.blocks import CwLaser, MachZehnder, PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> tx = Link.chain(PamTransmitter("tx", tb), MachZehnder("mzm", tb), feeds={"mzm.carrier": [CwLaser("laser", tb, power_dbm=3.0)]})
    >>> transmitter_off(tx).blocks["laser"].power_dbm, tx.blocks["laser"].power_dbm
    (-inf, 3.0)
    """
    sources = [k for k, b in tx.blocks.items() if hasattr(b, "carrier_hz") and hasattr(b, "power_dbm")]
    if not sources:
        raise LinkError("the transmitter has no source of light (a block with a carrier and a power_dbm) to turn off")
    blocks = {k: (dataclasses.replace(b, power_dbm=-math.inf) if k in sources else b) for k, b in tx.blocks.items()}
    return dataclasses.replace(tx, blocks=blocks, aggressors=list(tx.aggressors), routes=list(tx.routes))


def _optical_tail(tx: Link) -> str:
    last = tx.through[-1]
    if tx.blocks[last].output_domain != "field":
        raise LinkError(f"the transmitter's last block {last!r} gives {tx.blocks[last].output_domain}: its output is an optical field")
    return last


def transition_time_receiver(tx: Link, profile) -> Link:
    """The link of the transition time's capture: the transmitter, an O/E converter of 1 A/W and 1 ohm, and the oscilloscope's
    fourth-order Bessel-Thomson response at the profile's ``transition_time_bw_ghz`` (:data:`TT_BLOCKS`; 121.8.7, 180.9.12 and their
    counterparts), with no return loss and no fiber: a short patch cable.

    Raises
    ------
    LinkError
        A transmitter whose last block gives no field, or that holds a block of a receiver block's name.

    Examples
    --------
    >>> import numpy as np
    >>> from linkelf.blocks import Eml, PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tx = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5), Eml("eml", tb, curve=lambda v: 0.5 + 0.8 * np.asarray(v)))
    >>> transition_time_receiver(tx, "802.3-2022-140-100GBASE-DR").through
    ('tx', 'eml', 'tt_pd', 'tt_oe', 'tt_bt4')
    """
    p = _profile(profile)
    _optical_tail(tx)
    taken = set(TT_BLOCKS) & set(tx.blocks)
    if taken:
        raise LinkError(f"the transmitter holds blocks named as the O/E converter's and oscilloscope's: {sorted(taken)}")
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    bw = float(p.value("transition_time_bw_ghz")) * 1e9
    blocks = [Photodetector("tt_pd", tb, responsivity_a_per_w=1.0, shot_noise=False), Tia("tt_oe", tb, z_t_ohm=1.0),
              RationalFilter("tt_bt4", bessel_thomson_zpk(bw / _BT4_3DB, 4), tb)]
    return dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in blocks}}, through=tuple(tx.through) + TT_BLOCKS,
                               aggressors=list(tx.aggressors), routes=list(tx.routes))


def _lengths(p: Profile, period: int, periods, settle_periods) -> tuple[int, int]:
    """Whole periods of a pattern captured and run before: as given, or as many symbols as TDECQ's capture and settling."""
    tdecq_period = pattern_period(Stimulus(str(p.value("tdecq_pattern"))))
    n = int(p.value("capture_periods")) * tdecq_period if periods is None else None
    s = int(p.value("settle_periods")) * tdecq_period if settle_periods is None else None
    periods = -(-n // period) if periods is None else int(periods)
    settle = -(-s // period) if settle_periods is None else int(settle_periods)
    if periods < 1 or settle < 1:
        raise ValueError("periods and settle_periods are at least 1")
    return periods, settle


@runs_already_tracked                     # a clause's stress, already tracked
def measure_transition_time(tx: Link, profile, *, pattern: str | None = None, engine=None, tx_profiles=(), seed: int = 0,
                            periods: int | None = None, settle_periods: int | None = None):
    """The transmitter transition time of a transmitter, by its profile's clause (121.8.7, 180.9.12 and their counterparts).

    Parameters
    ----------
    tx : Link
        The transmitter; its last block gives an optical field.
    profile : Profile or str
        A TDECQ profile.
    pattern : str, optional
        A pattern the clause names for the transition time (:func:`test_pattern`); default the first of them the engine sends: the
        square wave for the 2022 clauses, SSPRQ for the drafts.
    engine : TimeDomainEngine, optional
    tx_profiles : sequence of Profile, optional
        Configure the link with these.
    seed : int, default 0
    periods, settle_periods : int, optional
        Whole periods of the pattern captured, and run before; default as many symbols as TDECQ's capture and settling.

    Returns
    -------
    TransitionTime
        In UI (:func:`~linkelf.core.analysis.optical.signal_checks.transition_time`).
    CapturedWaveform
        The capture it was read on.
    Result
        The engine's run, with the configured link as ``values["link"]`` and the pattern's name as ``values["pattern"]``.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    stimulus = test_pattern(p, _MEASUREMENT["transition_time"], pattern)
    period = pattern_period(stimulus)
    periods, settle = _lengths(p, period, periods, settle_periods)
    conf = configure(transition_time_receiver(tx, p), *tx_profiles)
    res = engine.run(conf, stimulus, (settle + periods) * period, seed=seed)
    c = capture_from_run(res, conf.link.through[-1], period, periods=periods)
    if p.value("clock_recovery") == "first_order":
        c, _ = T.recover_clock(c, float(p.value("baud_gbd")) * 1e9, float(p.value("cru_corner_mhz")) * 1e6)
    res = dataclasses.replace(res, values={**res.values, "link": conf, "pattern": stimulus.pattern})
    return S.transition_time(c), c, res


@runs_already_tracked                     # a clause's stress, already tracked
def measure_off_power(off: Link, profile, *, pattern: str | None = None, engine=None, tx_profiles=(), seed: int = 0,
                      symbols: int | None = None):
    """The average launch power (dBm) of a disabled transmitter at its output: the mean of its last block's ``power_w``.

    Parameters
    ----------
    off : Link
        The transmitter as disabled (:func:`transmitter_off`, or the user's model of one that leaks); its last block gives a field.
    profile : Profile or str
        A TDECQ profile.
    pattern : str, optional
        A pattern the clause names for the average optical power (:func:`test_pattern`); default the first the engine sends (PRBS31Q).
    engine, tx_profiles, seed
        As :func:`measure_transition_time`'s.
    symbols : int, optional
        Symbols read, after as many again; default as many as TDECQ's capture.

    Returns
    -------
    float
        dBm; ``-inf`` with no light.
    Result
        The engine's run, with the configured link as ``values["link"]`` and the pattern's name as ``values["pattern"]``.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    last = _optical_tail(off)
    stimulus = test_pattern(p, _MEASUREMENT["off_power"], pattern)
    n = int(p.value("capture_periods")) * pattern_period(Stimulus(str(p.value("tdecq_pattern")))) if symbols is None else int(symbols)
    if n < 1:
        raise ValueError("symbols is at least 1")
    conf = configure(off, *tx_profiles)
    res = engine.run(conf, stimulus, 2 * n, seed=seed, record=(Probe(last, "power_w"),))
    _, pw = res.values["observed"][last]["power_w"]
    pw = np.asarray(pw, dtype=float)
    mean_w = float(np.mean(pw[-(pw.size // 2):]))
    dbm = float(10.0 * np.log10(mean_w * 1e3)) if mean_w > 0 else -math.inf
    return dbm, dataclasses.replace(res, values={**res.values, "link": conf, "pattern": stimulus.pattern})


def _check(quantity: str, bound: str, level: float, measured: float, source: str) -> Check:
    """A limit applied: the margin is positive inside, and a value at the limit is inside (the tables' ends belong to them)."""
    margin = level - measured if bound == "max" else measured - level
    return Check(quantity, bound, float(level), float(measured), float(margin), bool(margin >= 0), source)


def _lane(lanes, w: float, lane: int | None) -> int:
    """The lane under test: ``lane``, or the lane whose closed range holds ``w``, or the nearest range when none does."""
    if lane is not None:
        if not 0 <= int(lane) < len(lanes):
            raise ValueError(f"lane {lane}: the profile has lanes 0 to {len(lanes) - 1}")
        return int(lane)
    for k, (lo, hi) in enumerate(lanes):
        if lo <= w <= hi:
            return k
    return int(np.argmin([max(lo - w, w - hi) for lo, hi in lanes]))


def judge_transmitter(quantities: Mapping[str, float], profile, *, checks=TX_CHECKS, lane: int | None = None) -> tuple:
    """The checks of a transmitter's measured quantities against a profile's ``transmitter_limits``.

    Parameters
    ----------
    quantities : mapping of str to float
        By the limits' names: ``transition_time_ps``, ``off_power_dbm``, ``wavelength_nm``, ``smsr_db``; those of ``checks``.
    profile : Profile or str
        A TDECQ profile.
    checks : sequence of str, default :data:`TX_CHECKS`
        Which to judge.
    lane : int, optional
        The lane under test (0 for L0); default the lane whose range holds the wavelength, or the nearest one when none does.

    Returns
    -------
    tuple of Check
        One per ``max`` and ``min`` row; two for the wavelength, its lane's low and high ends (the ends belong to the range); the
        lane in the source.

    Raises
    ------
    ValueError
        An unknown check; a quantity not given (the SMSR, which no laser model carries: give the transmitter's declared value); a
        lane the profile does not have.
    ProfileConflict
        A check whose quantity has no row in the profile.

    Examples
    --------
    >>> [(c.quantity, c.bound, c.limit, c.passed) for c in judge_transmitter({"smsr_db": 29.9}, "802.3-2022-121-200GBASE-DR4", checks=("smsr",))]
    [('smsr_db', 'min', 30.0, False)]
    >>> [(c.bound, c.limit, c.passed) for c in judge_transmitter({"wavelength_nm": 1317.5}, "802.3-2022-121-200GBASE-DR4", checks=("wavelength",))]
    [('min', 1304.5, True), ('max', 1317.5, True)]
    """
    p = _profile(profile)
    checks = tuple(checks)
    unknown = [c for c in checks if c not in TX_CHECKS]
    if unknown:
        raise ValueError(f"unknown checks {unknown}: the transmitter checks are {TX_CHECKS}")
    limits = transmitter_limits(p)
    out = []
    for name in checks:
        q = QUANTITIES[name]
        rows = [x for x in limits if x.quantity == q]
        if not rows:
            raise ProfileConflict(f"{p.name}: its transmit table has no {q} row (transmitter_limits)")
        x = quantities.get(q)
        if x is None or (isinstance(x, float) and math.isnan(x)):
            what = ("no laser model carries side modes: give smsr_db, the transmitter's declared SMSR" if name == "smsr"
                    else f"give {q}")
            raise ValueError(f"{p.name}: the {name} check has no value: {what}")
        for lim in rows:
            if lim.bound == "range":
                k = _lane(lim.value, float(x), lane)
                lo, hi = lim.value[k]
                where = f"{lim.source}; lane {k} ({lo:g} to {hi:g} {lim.unit})".strip()
                out += [_check(q, "min", lo, float(x), where), _check(q, "max", hi, float(x), where)]
            else:
                out.append(_check(q, lim.bound, lim.value, float(x), lim.source))
    return tuple(out)


@dataclass(frozen=True)
class TransmitterChecksRun(Result):
    """What :func:`run_transmitter_checks` gives: a :class:`~linkelf.engines.base.Result` with the links it ran.

    ``values``: ``checks`` (tuple of :class:`~linkelf.engines.timedomain.objective.Check`), ``verdict`` (``"pass"`` or ``"fail"``),
    ``quantities`` (by the limits' names), ``transition_time`` (the :class:`~linkelf.core.analysis.optical.signal_checks.TransitionTime`
    in UI, or None), ``capture`` (its capture, or None), ``lane`` (the lane the wavelength was judged in, or None), ``patterns`` (the
    pattern each measured check ran), ``off_model`` (``"light off"``: :func:`transmitter_off`; ``"given"``: the user's), ``notes``.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        The link of each run: ``"transition_time"``, ``"off_power"``.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        return tuple(self.values["checks"])

    @property
    def verdict(self) -> str:
        return str(self.values["verdict"])

    def table(self) -> list[tuple]:
        """One row per check: (quantity, measured, bound, limit, margin, passed)."""
        return [(c.quantity, c.measured, c.bound, c.limit, c.margin, c.passed) for c in self.checks]


def run_transmitter_checks(tx: Link, profile, *, smsr_db: float | None = None, off: Link | None = None, checks=TX_CHECKS,
                           lane: int | None = None, patterns: Mapping[str, str] | None = None, engine=None, tx_profiles=(),
                           seed: int = 0, periods: int | None = None, settle_periods: int | None = None) -> TransmitterChecksRun:
    """The transition time, the OFF transmitter's average launch power, the lane wavelength and the SMSR of a transmitter, judged
    against a TDECQ profile's transmit table.

    Parameters
    ----------
    tx : Link
        The transmitter; its last block gives an optical field, from one source of light.
    profile : Profile or str
        A TDECQ profile; a design profile applied over it replaces its values, as for :func:`~linkelf.system.tdecq.run_tdecq`.
    smsr_db : float, optional
        The transmitter's declared side-mode suppression ratio: no laser model carries side modes. Needed for the ``"smsr"`` check.
    off : Link, optional
        The transmitter as disabled; default :func:`transmitter_off` of ``tx`` (its light off, nothing leaks). A model that leaks is
        the user's.
    checks : sequence of str, default :data:`TX_CHECKS`
    lane : int, optional
        The lane under test, as :func:`judge_transmitter`'s.
    patterns : mapping of str to str, optional
        ``{"transition_time": ..., "off_power": ...}``: a pattern the clause names for each (:func:`test_pattern`).
    engine, tx_profiles, seed, periods, settle_periods
        As :func:`measure_transition_time`'s.

    Returns
    -------
    TransmitterChecksRun

    Raises
    ------
    ValueError, ProfileConflict, LinkError
        As :func:`judge_transmitter`, :func:`test_pattern` and the measurements say, before any run where they can: no check, a missing
        SMSR, a pattern the clause does not name.
    """
    p = _profile(profile)
    checks = tuple(checks)
    if not checks:
        raise ValueError(f"give at least one check of {TX_CHECKS}")
    patterns = dict(patterns or {})
    stray = sorted(set(patterns) - set(_MEASUREMENT))
    if stray:
        raise ValueError(f"patterns are given for {sorted(_MEASUREMENT)}, not {stray}")
    quantities = {}
    if "smsr" in checks:
        quantities["smsr_db"] = None if smsr_db is None else float(smsr_db)
    judge_transmitter({**{q: 0.0 for q in QUANTITIES.values()}, **quantities}, p, checks=checks, lane=lane)   # refuse before running
    for name in set(checks) & set(_MEASUREMENT):
        test_pattern(p, _MEASUREMENT[name], patterns.get(name))
    tt = capture = None
    used, links, provs, notes = {}, {}, [], []
    if "wavelength" in checks:
        quantities["wavelength_nm"] = transmitter_wavelength(tx)
    if "transition_time" in checks:
        tt, capture, res = measure_transition_time(tx, p, pattern=patterns.get("transition_time"), engine=engine, tx_profiles=tx_profiles,
                                                   seed=seed, periods=periods, settle_periods=settle_periods)
        quantities["transition_time_ps"] = tt.time_ui * res.values["link"].link.blocks["tt_bt4"].timebase.ui_s * 1e12   # UI of the run
        used["transition_time"], links["transition_time"] = res.values["pattern"], res.values["link"]
        provs.append(res.provenance)
    if "off_power" in checks:
        model = transmitter_off(tx) if off is None else off
        dbm, res = measure_off_power(model, p, pattern=patterns.get("off_power"), engine=engine, tx_profiles=tx_profiles, seed=seed)
        quantities["off_power_dbm"] = dbm
        used["off_power"], links["off_power"] = res.values["pattern"], res.values["link"]
        provs.append(res.provenance)
    if "smsr" in checks:
        notes.append("SMSR: the transmitter's declared value, judged as given; no laser model carries side modes")
    result = judge_transmitter(quantities, p, checks=checks, lane=lane)
    lane_used = None
    if "wavelength" in checks:
        lanes = next(x for x in transmitter_limits(p) if x.quantity == "wavelength_nm").value
        lane_used = _lane(lanes, quantities["wavelength_nm"], lane)
    prov = provs[0] if provs else Provenance("time_domain")
    methods = tuple((f"{k}_pattern", v) for k, v in used.items()) + ((("off_model", "light off" if off is None else "given"),)
                                                                    if "off_power" in checks else ())
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), overrides=prov.overrides + tuple(p.replaced),
                                     methods=prov.methods + methods,
                                     warnings=tuple(w for pr in provs for w in pr.warnings) + tuple(notes))
    values = {"checks": result, "verdict": "pass" if all(c.passed for c in result) else "fail", "quantities": quantities,
              "transition_time": tt, "capture": capture, "lane": lane_used, "patterns": used,
              "off_model": None if "off_power" not in checks else ("light off" if off is None else "given"), "notes": tuple(notes)}
    return TransmitterChecksRun(values=values, budget={}, provenance=provenance, links=links)


# ------------------------------------------------------------------------------------------------------------- RIN referred to OMA

#: the quantity of the RIN check's :class:`~linkelf.engines.timedomain.objective.Check`
RIN_QUANTITY = "rin_xoma_db_per_hz"

#: the order of the 52.9.6 measuring system's filter this builder takes (the profiles' ``rin_filter_order``)
_RIN_FILTER_ORDER = 4


class RinSpec(NamedTuple):
    """A transmit table's RIN row as a profile states it (:func:`rin_spec`): ``max_db_per_hz``, the table's maximum of RIN_xOMA;
    ``orl_db``, the x it is measured with (the table's optical return loss tolerance); ``method`` (:data:`RIN_METHODS`); for
    52.9.6 the measuring system's upper -3 dB, ``filter_bw_hz`` (None for Equation (180-21), measured through the reference
    receiver); ``sources``: ``limit``, ``orl``, ``method``, ``filter``."""

    profile: str
    max_db_per_hz: float
    orl_db: float
    method: str
    filter_bw_hz: float | None
    sources: Mapping[str, str]


def rin_spec(profile) -> RinSpec:
    """The RIN row of a TDECQ profile's transmit table: its maximum, the return loss x it is measured with, and how the clause
    measures it.

    Raises
    ------
    ProfileConflict
        A profile whose table states no RIN limit, or names a method this builder does not take.

    Examples
    --------
    >>> s = rin_spec("802.3-2022-140-100GBASE-FR1")
    >>> s.max_db_per_hz, s.orl_db, s.method, s.filter_bw_hz / 1e9
    (-136.0, 17.1, '52.9.6', 53.125)
    >>> s = rin_spec("P802.3dj-D3.3-180-DR1")
    >>> s.max_db_per_hz, s.orl_db, s.method, s.filter_bw_hz
    (-139.0, 15.5, 'equation_180_21', None)
    """
    p = _profile(profile)
    for k in ("rin_xoma_max_db_per_hz", "rin_orl_db", "rin_method"):
        if k not in p.parameters or p.value(k) is None:
            raise ProfileConflict(f"{p.name}: no {k}: its transmit table states no RIN limit this builder can judge")
    method = str(p.value("rin_method"))
    if method not in RIN_METHODS:
        raise ProfileConflict(f"{p.name}: rin_method {method!r} is not one of {RIN_METHODS}")
    bw = None
    if method == "52.9.6":
        if p.value("rin_filter_bw_baud") is None:
            raise ProfileConflict(f"{p.name}: RIN by 52.9.6 needs the measuring system's bandwidth, rin_filter_bw_baud")
        if int(p.value("rin_filter_order")) != _RIN_FILTER_ORDER:
            raise ProfileConflict(f"{p.name}: this builder's RIN filter is fourth order, not {p.value('rin_filter_order')!r}")
        bw = float(p.value("rin_filter_bw_baud")) * float(p.value("baud_gbd")) * 1e9
    filt = p.parameters.get("rin_filter_bw_baud")
    sources = {"limit": p.parameters["rin_xoma_max_db_per_hz"].source, "orl": p.parameters["rin_orl_db"].source,
               "method": p.parameters["rin_method"].source,
               "filter": ("" if filt is None else filt.source + (f"; {p.parameters['rin_filter_order'].source}" if bw is not None else ""))}
    return RinSpec(p.name, float(p.value("rin_xoma_max_db_per_hz")), float(p.value("rin_orl_db")), method, bw, sources)


def rin_pattern(profile, pattern: str | None = None, *, method: str | None = None) -> Stimulus:
    """The pattern of the RIN measurement: one the clause's table names for RIN (:func:`test_pattern`, the row ``"rin"``).

    By 52.9.6 it is the square wave, which P_M is read on (the noise is read with the modulation off). By Equation (180-21) the
    table names those of the OMA_outer measurement (PRBS13Q or SSPRQ); by default this builder takes the profile's TDECQ pattern
    where the row names it, SSPRQ, whose period holds 39 runs of seven threes and 59 of six zeros, the windows the noise is read in
    (:func:`~linkelf.core.analysis.optical.tdecq.outer_levels`), against PRBS13Q's one and one: LinkElf's choice, the clause lets
    either be used. Otherwise the first the engine sends.

    ``method`` 52.9.6 asked of a clause whose table names no square wave for RIN (the drafts, a comparison and not the clause's
    measurement) takes the square wave all the same: 52.9.6.3 d) reads P_M on it.

    Examples
    --------
    >>> rin_pattern("802.3-2022-140-100GBASE-FR1").pattern, rin_pattern("P802.3dj-D3.3-180-DR1").pattern
    ('SQUARE_WAVE', 'SSPRQ')
    >>> rin_pattern("P802.3dj-D3.3-180-DR1", method="52.9.6").pattern
    'SQUARE_WAVE'
    """
    p = _profile(profile)
    method = str(p.value("rin_method")) if method is None else str(method)
    named = tuple(p.value("test_patterns").get("rin", ())) if "test_patterns" in p.parameters else ()
    if method == "52.9.6" and "SQUARE_WAVE" not in named and p.value("rin_method") != "52.9.6":
        if pattern not in (None, "SQUARE_WAVE"):
            raise ProfileConflict(f"{p.name}: RIN by 52.9.6 reads P_M on the square wave (52.9.6.3 d)), not {pattern!r}")
        return ENGINE_PATTERNS["SQUARE_WAVE"]
    if pattern is None and method == "equation_180_21":
        own = str(p.value("tdecq_pattern"))
        if own in named and own in ENGINE_PATTERNS:
            pattern = own
    return test_pattern(p, "rin", pattern)


def modulation_off(tx: Link) -> Link:
    """The transmitter with its modulation off and its light on: each :class:`~linkelf.blocks.transmitter.PamTransmitter`'s
    amplitude at 0, so the drive sits at its middle and the modulator passes the light of that point, unmodulated, with the
    transmitter's own noise. What IEEE Std 802.3-2022 52.9.6.3 b) asks of the device before the noise is read. A new link, not an
    edit; a transmitter modulated otherwise is the user's model, given to :func:`measure_rin` as ``unmodulated``.

    Raises
    ------
    LinkError
        A transmitter with no PAM transmitter whose amplitude could be set to 0.

    Examples
    --------
    >>> from linkelf.blocks import Eml, PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> tx = Link.chain(PamTransmitter("tx", tb, amplitude_v=0.5), Eml("eml", tb, curve=lambda v: 0.5 + 0.8 * np.asarray(v)))
    >>> modulation_off(tx).blocks["tx"].amplitude_v, tx.blocks["tx"].amplitude_v
    (0.0, 0.5)
    """
    from linkelf.blocks.transmitter import PamTransmitter

    drives = [k for k, b in tx.blocks.items() if isinstance(b, PamTransmitter)]
    if not drives:
        raise LinkError("the transmitter has no PamTransmitter to turn its modulation off: give the unmodulated transmitter "
                        "(unmodulated=)")
    blocks = {k: (dataclasses.replace(b, amplitude_v=0.0) if k in drives else b) for k, b in tx.blocks.items()}
    return dataclasses.replace(tx, blocks=blocks, aggressors=list(tx.aggressors), routes=list(tx.routes))


def _rin_profile(p: Profile, spec: RinSpec, method: str) -> Profile:
    """The TDECQ profile whose reference receiver, with no test fiber, is the RIN's measuring system: the return loss of the RIN's
    x and, by 52.9.6, the filter at the measuring system's bandwidth in place of the reference receiver's."""
    values = {"channel_orl_db": spec.orl_db}
    source = spec.sources["orl"]
    if method == "52.9.6":
        bw = spec.filter_bw_hz if spec.filter_bw_hz is not None else float(p.value("baud_gbd")) * 1e9
        values["receiver_bw_ghz"] = bw / 1e9
        source += "; " + (spec.sources["filter"] or "the measuring system of 52.9.6 at about the signaling rate (a comparison)")
    return p.apply(design_profile("rin_measuring_system", values=values, source=source))


def rin_measuring_system(tx: Link, profile, *, method: str | None = None) -> Link:
    """The link of a RIN measurement: the transmitter, one reflection of the RIN's x dB of return loss (TDECQ's
    :class:`~linkelf.blocks.optical.ReflectionPair`: the copy in phase and in polarization, the greatest beat), an O/E of 1 A/W and
    1 ohm and a fourth-order Bessel-Thomson response, with no test fiber: the reference receiver for Equation (180-21) (180.9.13),
    the filter at ``rin_filter_bw_baud`` times the signaling rate for 52.9.6 (121.8.8 and its counterparts)
    (:func:`~linkelf.system.tdecq.reference_receiver` with ``corner=None``).

    Examples
    --------
    >>> from linkelf.blocks import Eml, PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tx = Link.chain(PamTransmitter("tx", tb, amplitude_v=0.5), Eml("eml", tb, curve=lambda v: 0.5 + 0.8 * np.asarray(v)))
    >>> m = rin_measuring_system(tx, "802.3-2022-140-100GBASE-FR1")
    >>> m.through[2:5], m.blocks["ref_orl"].pairs[0].reflectance1_db
    (('ref_orl', 'ref_pd', 'ref_oe'), -17.1)
    """
    p = _profile(profile)
    spec = rin_spec(p)
    method = spec.method if method is None else str(method)
    if method not in RIN_METHODS:
        raise ValueError(f"the RIN method is one of {RIN_METHODS}, not {method!r}")
    return reference_receiver(tx, _rin_profile(p, spec, method), corner=None)


def _analog_noise_bandwidth(p: Profile) -> float:
    """The noise bandwidth of the analog fourth-order Bessel-Thomson response at a profile's ``receiver_bw_ghz`` (about 1.04 times
    its 3 dB bandwidth, the note under P802.3dj D3.3 180.9.13)."""
    bw = float(p.value("receiver_bw_ghz")) * 1e9
    return S.noise_bandwidth_hz(lambda f: zpk_response(f, bessel_thomson_zpk(bw / _BT4_3DB, 4)), f_max_hz=40 * bw)


def _run_noise_bandwidth(conf: ConfiguredLink) -> float:
    """B of Equation (180-21), and BW of Equation (52-1), as the run measures through them: the noise bandwidth of the measuring
    system's filter as it runs, its discrete response up to half the sampling rate (the ``linear`` view of ``ref_bt4``).

    The one reading of B of both RIN builders: the transmitter's RIN check (:func:`measure_rin`) and the stressed receiver
    conformance signal's RIN, its calibration's step and check (:func:`~linkelf.system.stressed_rx.source_rin`).
    P802.3dj D3.3 180.9.13 reads the noise at the output of the reference receiver of 180.9.2 and takes B as that receiver's noise
    bandwidth; IEEE Std 802.3-2022 52.9.6 takes BW as the noise bandwidth of the measuring system (Equation (52-1), the filter of
    52.9.6.2, its upper -3 dB at about the signaling rate by 121.8.8 c) and its counterparts); and the stressed receiver test
    signal's RIN (121.8.10.2 and its followers; 180.9.15 to 183.9.15) is that same measurement of the source. In a run the
    reference receiver and the measuring system are this filter, and the noise a run reads went through it, so a white noise reads
    its own level whatever the samples per UI (LinkElf's reading). The analog response's bandwidth
    (:func:`_analog_noise_bandwidth`, kept for reference) would read it low by 10 log10 of their ratio: 0.03 dB where the sampling
    rate is 32 times the filter's 3 dB bandwidth and 0.37 dB where it is 8 times (0.007 dB and 0.11 dB at 64 and 16 times). The
    DC block's cutoff of 52.9.6, the mean of the run taken off, is left out."""
    block = conf.link.blocks["ref_bt4"]
    fs = 1.0 / block.timebase.dt_s
    return S.noise_bandwidth_hz(lambda f: block.linear(np.asarray(f, dtype=float)).h, f_max_hz=fs / 2)


class RinMeasurement(NamedTuple):
    """What :func:`measure_rin` measured: ``rin_db_per_hz``; ``method``; ``orl_db``, the return loss applied; ``noise_bandwidth_hz``
    (B or BW, of the filter as the run has it) and ``noise_bandwidth_analog_hz`` (of the analog response, for reference);
    ``pattern``; for Equation (180-21) ``capture`` (through the reference receiver, its clock recovered), for 52.9.6 ``p_n`` and
    ``p_m`` (the AC-coupled powers with the modulation off and the square wave on, W^2 at 1 A/W and 1 ohm); ``links`` (the
    configured link of each run: ``"rin"``, or ``"noise"`` and ``"signal"``); ``provenance`` (the first run's)."""

    rin_db_per_hz: float
    method: str
    orl_db: float
    noise_bandwidth_hz: float
    noise_bandwidth_analog_hz: float
    pattern: str
    capture: object
    p_n: float | None
    p_m: float | None
    links: Mapping[str, ConfiguredLink]
    provenance: Provenance


@runs_already_tracked                     # a clause's stress, already tracked
def measure_rin(tx: Link, profile, *, method: str | None = None, pattern: str | None = None, unmodulated: Link | None = None,
                engine=None, tx_profiles=(), seed: int = 0, periods: int | None = None,
                settle_periods: int | None = None) -> RinMeasurement:
    """RIN_xOMA of a transmitter by its profile's clause, at the table's return loss (:func:`rin_measuring_system`).

    Parameters
    ----------
    tx : Link
        The transmitter; its last block gives an optical field, from one source of light.
    profile : Profile or str
        A TDECQ profile (:func:`rin_spec`).
    method : {"52.9.6", "equation_180_21"}, optional
        Default the profile's ``rin_method``; the other is for comparison, not the clause's measurement.
    pattern : str, optional
        A pattern the clause names for RIN (:func:`rin_pattern`).
    unmodulated : Link, optional
        52.9.6: the transmitter with its modulation off; default :func:`modulation_off` of ``tx``.
    engine, tx_profiles, seed
        As :func:`measure_transition_time`'s.
    periods, settle_periods : int, optional
        Whole periods of the pattern measured, and run before; default as many symbols as ``rin_capture_periods`` periods of the
        profile's TDECQ pattern (8: LinkElf's choice), and as TDECQ's settling. By 52.9.6 both runs (the modulation off and the
        square wave on) are this long.

    Returns
    -------
    RinMeasurement

    Raises
    ------
    ValueError, ProfileConflict, LinkError
        An unknown method; a pattern the clause does not name for RIN; a profile with no RIN row; a transmitter whose last block
        gives no field.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    spec = rin_spec(p)
    method = spec.method if method is None else str(method)
    if method not in RIN_METHODS:
        raise ValueError(f"the RIN method is one of {RIN_METHODS}, not {method!r}")
    engine = TimeDomainEngine() if engine is None else engine
    mp = _rin_profile(p, spec, method)
    stimulus = rin_pattern(p, pattern, method=method)
    period = pattern_period(stimulus)
    if periods is None:
        n_rin = int(p.value("rin_capture_periods")) * pattern_period(Stimulus(str(p.value("tdecq_pattern"))))
        periods = -(-n_rin // period)
    periods, settle = _lengths(p, period, periods, settle_periods)
    b_analog = _analog_noise_bandwidth(mp)
    if method == "equation_180_21":
        conf = configure(reference_receiver(tx, mp, corner=None), *tx_profiles)
        res = engine.run(conf, stimulus, (settle + periods) * period, seed=seed)
        c = capture_from_run(res, conf.link.through[-1], period, periods=periods)
        if mp.value("clock_recovery") == "first_order":
            c, _ = T.recover_clock(c, float(mp.value("baud_gbd")) * 1e9, float(mp.value("cru_corner_mhz")) * 1e6)
        b = _run_noise_bandwidth(conf)
        return RinMeasurement(S.rin_xoma(c, b), method, spec.orl_db, b, b_analog, stimulus.pattern, c, None, None, {"rin": conf},
                              res.provenance)
    m = next(x.timebase for x in tx.blocks.values() if getattr(x, "timebase", None) is not None).samples_per_ui
    n = (settle + periods) * period
    skip, keep = settle * period * m, periods * period * m

    def out(link, what):
        conf = configure(reference_receiver(link, mp, corner=None), *tx_profiles)
        res = engine.run(conf, stimulus, n, seed=seed)
        y = np.asarray(res.values["outputs"][conf.link.through[-1]][1], dtype=float)
        if y.size < skip + keep:
            raise ValueError(f"the {what} run gave {y.size} samples; {skip + keep} were needed")
        return y[skip: skip + keep], conf, res.provenance

    off, conf_off, prov = out(modulation_off(tx) if unmodulated is None else unmodulated, "noise")
    on, conf_on, _ = out(tx, "signal")
    b = _run_noise_bandwidth(conf_off)
    rin = S.rin_xoma_modulation_off(off, on, b)
    return RinMeasurement(rin, method, spec.orl_db, b, b_analog, stimulus.pattern, None, float(np.var(off)), float(np.var(on)),
                          {"noise": conf_off, "signal": conf_on}, prov)


@dataclass(frozen=True)
class RinCheckRun(Result):
    """What :func:`run_rin_check` gives: a :class:`~linkelf.engines.base.Result` with the links it ran.

    ``values``: ``checks`` (one :class:`~linkelf.engines.timedomain.objective.Check`, :data:`RIN_QUANTITY` at most the table's
    maximum), ``verdict`` (``"pass"`` or ``"fail"``), ``rin_db_per_hz``, ``method``, ``orl_db`` (the return loss applied),
    ``noise_bandwidth_hz`` (the run's filter's) and ``noise_bandwidth_analog_hz``, ``pattern``, ``capture`` (Equation (180-21)),
    ``p_n`` and ``p_m`` (52.9.6), ``spec`` (the
    :class:`RinSpec`), ``unmodulated`` (52.9.6: ``"drive at 0"``, :func:`modulation_off`, or ``"given"``), ``notes``.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        return tuple(self.values["checks"])

    @property
    def verdict(self) -> str:
        return str(self.values["verdict"])


def run_rin_check(tx: Link, profile, *, method: str | None = None, pattern: str | None = None, unmodulated: Link | None = None,
                  engine=None, tx_profiles=(), seed: int = 0, periods: int | None = None,
                  settle_periods: int | None = None) -> RinCheckRun:
    """A transmitter's RIN referred to OMA, measured at the table's return loss by the clause's method, against its transmit table's
    maximum (IEEE Std 802.3-2022 121.8.8 and its counterparts by 52.9.6; P802.3dj D3.3 180.9.13 to 183.9.13 by Equation (180-21)).

    Parameters
    ----------
    tx, profile, method, pattern, unmodulated, engine, tx_profiles, seed, periods, settle_periods
        As :func:`measure_rin`'s. A ``method`` other than the profile's is recorded as an override: the run makes no compliance
        claim.

    Returns
    -------
    RinCheckRun

    Raises
    ------
    ValueError, ProfileConflict, LinkError
        As :func:`measure_rin`, before any run: a profile with no RIN row, an unknown method, a pattern the clause does not name, a
        transmitter whose modulation cannot be turned off.
    """
    p = _profile(profile)
    spec = rin_spec(p)
    chosen = spec.method if method is None else str(method)
    if chosen not in RIN_METHODS:
        raise ValueError(f"the RIN method is one of {RIN_METHODS}, not {method!r}")
    rin_pattern(p, pattern, method=chosen)                                  # refuse before running
    if chosen == "52.9.6" and unmodulated is None:
        modulation_off(tx)
    r = measure_rin(tx, p, method=chosen, pattern=pattern, unmodulated=unmodulated, engine=engine, tx_profiles=tx_profiles, seed=seed,
                    periods=periods, settle_periods=settle_periods)
    how = {"52.9.6": "52.9.6 (Equation (52-1))", "equation_180_21": "Equation (180-21)"}[chosen]
    source = f"{spec.sources['limit']}; RIN{spec.orl_db:g}OMA by {how} at {r.orl_db:g} dB of return loss"
    check = _check(RIN_QUANTITY, "max", spec.max_db_per_hz, r.rin_db_per_hz, source)
    overrides = tuple(p.replaced)
    notes = []
    if chosen != spec.method:
        overrides += (f"RIN by {chosen} in place of the clause's {spec.method} ({spec.sources['method']}): no compliance claim",)
    if chosen == "52.9.6":
        notes.append("P_N with the modulation off: " + ("the drive at 0 (modulation_off)" if unmodulated is None else "the transmitter given"))
    prov = r.provenance
    methods = (("rin_method", chosen), ("rin_pattern", r.pattern), ("rin_orl_db", f"{r.orl_db:g}"))
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), overrides=prov.overrides + overrides,
                                     methods=prov.methods + methods, warnings=tuple(prov.warnings) + tuple(notes))
    values = {"checks": (check,), "verdict": "pass" if check.passed else "fail", "rin_db_per_hz": r.rin_db_per_hz, "method": chosen,
              "orl_db": r.orl_db, "noise_bandwidth_hz": r.noise_bandwidth_hz, "noise_bandwidth_analog_hz": r.noise_bandwidth_analog_hz,
              "pattern": r.pattern, "capture": r.capture, "p_n": r.p_n,
              "p_m": r.p_m, "spec": spec, "unmodulated": None if chosen != "52.9.6" else ("drive at 0" if unmodulated is None else "given"),
              "notes": tuple(notes)}
    return RinCheckRun(values=values, budget={}, provenance=provenance, links=dict(r.links))


# ------------------------------------------------------------------------------------------------------------- reflectance, declared

#: the sides whose reflectance a table bounds: the transmitter's (looking into it) and the receiver's
REFLECTANCE_SIDES = ("transmitter", "receiver")


@dataclass(frozen=True)
class ReflectanceCheck:
    """A declared reflectance judged against its table's maximum (:func:`check_transmitter_reflectance`,
    :func:`~linkelf.system.stressed_rx.check_receiver_reflectance`).

    Attributes
    ----------
    side : {"transmitter", "receiver"}
    profile : str
        The profile whose table states the limit: a TDECQ profile for the transmitter, a stressed receiver profile for the receiver.
    declared_db : float or None
        The value declared; None: none given, so nothing is judged.
    limit_db : float
    checks : tuple of Check
        The reflectance (``reflectance_db``, at most the limit), then any condition read from a run (``tdecq_orl_db``: the TDECQ
        run's return loss at most the table's tolerance; a run with less reflection proves nothing either way, its check not proven).
    notes : tuple of str
    """

    side: str
    profile: str
    declared_db: float | None
    limit_db: float
    checks: tuple
    notes: tuple = ()

    @property
    def verdict(self) -> str:
        """``"not run"`` with no value declared; ``"fail"`` for a declared value above the limit; ``"not proven"`` when a run's
        condition does not hold; else ``"pass"``."""
        if self.declared_db is None:
            return "not run"
        if any(not c.passed and c.proven for c in self.checks):
            return "fail"
        if any(not c.proven for c in self.checks):
            return "not proven"
        return "pass"

    @property
    def passed(self) -> bool | None:
        """True for a pass, False for a fail, None otherwise."""
        v = self.verdict
        return True if v == "pass" else (False if v == "fail" else None)


def judge_reflectance(side: str, profile: str, limit_db: float, source: str, reflectance_db=None, *, conditions=()) -> ReflectanceCheck:
    """A declared reflectance against a maximum: a pass at or below it, a fail above it, nothing judged with no value.

    Parameters
    ----------
    side : {"transmitter", "receiver"}
    profile : str
    limit_db : float
        The table's maximum (dB, below 0).
    source : str
        The limit's source.
    reflectance_db : float, optional
        The declared reflectance; None: not given (the check is not run, never a pass).
    conditions : sequence of Check
        Conditions read from a run, appended to the checks.

    Examples
    --------
    >>> [judge_reflectance("receiver", "p", -26.0, "Table x", r).verdict for r in (None, -30.0, -26.0, -25.9)]
    ['not run', 'pass', 'pass', 'fail']
    >>> judge_reflectance("receiver", "p", -26.0, "Table x", -30.0).checks[0].margin
    4.0
    """
    if side not in REFLECTANCE_SIDES:
        raise ValueError(f"a reflectance is the {REFLECTANCE_SIDES[0]}'s or the {REFLECTANCE_SIDES[1]}'s, not {side!r}")
    lim = float(limit_db)
    notes = []
    if reflectance_db is None:
        c = Check("reflectance_db", "max", lim, math.nan, math.nan, False, f"{source} (not measured: no declared reflectance given)")
        notes.append(f"no declared {side} reflectance: the check is not run")
        declared = None
    else:
        declared = float(reflectance_db)
        if math.isnan(declared) or declared == math.inf:
            raise ValueError(f"a declared reflectance is a number in dB (or -inf for none), not {reflectance_db!r}")
        c = _check("reflectance_db", "max", lim, declared,
                   f"{source}; the {side}'s declared value, judged as given (no model of LinkElf measures a reflectance)")
    return ReflectanceCheck(side, str(profile), declared, lim, (c,) + tuple(conditions), tuple(notes))


def tdecq_return_loss(run: TdecqRun) -> dict[str, float]:
    """The return loss (dB) at TP2 of each capture of a TDECQ run, read from its links (their ``ref_orl``
    :class:`~linkelf.blocks.optical.Reflections`, the channel's reflectance of its pair): ``inf`` for a capture with no return loss.
    Nothing is run or changed.

    Raises
    ------
    ValueError
        A run with no links (a result made from captures given).
    """
    if not run.links:
        raise ValueError("the TDECQ run holds no links: its return loss cannot be read (a run of run_tdecq holds one per capture)")
    out = {}
    for name, conf in run.links.items():
        b = conf.link.blocks.get("ref_orl")
        out[name] = math.inf if b is None else float(min(-pr.reflectance1_db for pr in b.pairs))
    return out


def check_transmitter_reflectance(profile, reflectance_db=None, *, tdecq: TdecqRun | None = None) -> ReflectanceCheck:
    """A transmitter's declared reflectance against its transmit table's maximum (``tx_reflectance_max_db``; IEEE Std 802.3-2022
    Tables 121-6, 122-9, 122-10, 124-6, 140-6, 151-7; P802.3dj D3.3 Tables 180-7, 181-5, 182-7, 183-6: defined looking into the
    transmitter).

    No model of LinkElf measures a reflectance: the value is the transmitter's declared property, judged as given, as the SMSR is
    (:func:`run_transmitter_checks`). With none given the check is not run, never a pass.

    Parameters
    ----------
    profile : Profile or str
        A TDECQ profile.
    reflectance_db : float, optional
        The declared reflectance (dB).
    tdecq : TdecqRun, optional
        The transmitter's TDECQ run (:func:`~linkelf.system.tdecq.run_tdecq`), of the same profile: the check also reads, from its
        links, that every capture applied at least the reflection of the table's optical return loss tolerance
        (``orl_tolerance_db``), the condition of that run. A run with less reflection is away from the clause's condition: its
        condition check is not proven.

    Returns
    -------
    ReflectanceCheck

    Raises
    ------
    ProfileConflict
        A profile whose table states no transmitter reflectance.
    ValueError
        A TDECQ run of another profile, or one with no links.

    Examples
    --------
    >>> [check_transmitter_reflectance("802.3-2022-140-100GBASE-FR1", r).verdict for r in (None, -27.0, -26.0, -25.0)]
    ['not run', 'pass', 'pass', 'fail']
    """
    p = _profile(profile)
    if "tx_reflectance_max_db" not in p.parameters or p.value("tx_reflectance_max_db") is None:
        raise ProfileConflict(f"{p.name}: its transmit table states no transmitter reflectance (tx_reflectance_max_db)")
    conditions = ()
    if tdecq is not None:
        named = tdecq.provenance.profiles[0] if tdecq.provenance is not None and tdecq.provenance.profiles else None
        if named != p.name:
            raise ValueError(f"the TDECQ run is of {named!r}, not of {p.name!r}")
        if "orl_tolerance_db" not in p.parameters:
            raise ProfileConflict(f"{p.name}: no orl_tolerance_db, the table's optical return loss tolerance")
        tol = float(p.value("orl_tolerance_db"))
        orl = tdecq_return_loss(tdecq)
        worst = max(orl.values())
        held = bool(worst <= tol)
        src = (f"{p.parameters['orl_tolerance_db'].source}: the TDECQ run's return loss at TP2 at most the tolerance "
               f"(captures {', '.join(f'{k} {v:g} dB' for k, v in orl.items())})")
        margin = tol - worst if math.isfinite(worst) else -math.inf
        conditions = (Check("tdecq_orl_db", "max", tol, worst, margin, held, src, held),)
    return judge_reflectance("transmitter", p.name, float(p.value("tx_reflectance_max_db")), p.parameters["tx_reflectance_max_db"].source,
                             reflectance_db, conditions=conditions)

