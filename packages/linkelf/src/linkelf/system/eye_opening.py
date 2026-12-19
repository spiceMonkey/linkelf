"""The eye opening of the 100 Gb/s per lane chip-to-module outputs as a system measurement (IEEE Std 802.3ck-2022 Annex 120G): a host's or module's output run through the time-domain engine on PRBS13Q, captured at its test point, and its
eye height and VEC by 120G.5.2 (:func:`~linkelf.core.analysis.eye_opening.eye_opening`), against the side's limits.

A builder of the system catalog beside :func:`~linkelf.system.tx_characterization.run_tx_characterization`. From a
transmitter's link (its last block the test point: TP1a for a host, TP4 for a module, the host or module compliance board being
the caller's blocks) and a chip-to-module profile (:mod:`linkelf.profiles.c2m`):

- **the host output at TP1a** (120G.3.1.5, Table 120G-1): eye height at least 10 mV and VEC at most 12 dB;
- **the module output at TP4** (120G.3.2.2, 120G.3.2.2.1, Table 120G-3), in the mode given: the signal measured at TP4 is first
  convolved with the reference host channel, the host receiver PCB path of 162.11.7.1.1 with C_0 = C_1 = 0 and z_p by mode and end
  (Table 120G-5; :func:`reference_host_channel`), at the near end and at the far end, each with its own gain combinations of Table
  120G-11; eye height at least 15 mV and VEC at most 12 dB at each. A module meets them in both modes (120G.3.2.1): each mode is a
  run.

The run sends whole repetitions of PRBS13Q (120G.5.2: the pattern of the output eye measurements) after the link settles, keeps the
last ``periods`` repetitions, and hands them to the measurement, which takes them through the reference host channel (at TP4),
the receiver noise filter and the reference clock recovery unit (step a)) and measures every gain combination. The reference host
channel is applied to the capture, as the text convolves the measured signal with it, not run as a block.

The counter-propagating crosstalk of the output tests (120G.3.1.5: a generator at TP4 of 845 mV and 8.5 ps; 120G.3.2.2: at TP1a of
750 mV and 10 ps or 15 ps) reaches the measured lane through the compliance boards, whose coupling LinkElf does not model: a
caller's model of the crosstalk at the test point is taken (``crosstalk``, a link whose last block gives it, run on PRBS31Q,
asynchronous to the measured lane, and added to the capture); without one the run says the crosstalk is left out.

Each check is a :class:`~linkelf.engines.timedomain.objective.Check` (quantity ``eye_height_v`` at least the minimum, ``vec_db`` at
most the maximum; the margin positive inside). The verdict is ``pass`` when every check passes, ``fail`` when one fails, proven,
and ``not proven`` when a check fails only on a narrowed search (``gains``: a combination not tried may meet the limits).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.core.analysis import eye_opening as E
from linkelf.core.signal.analog.channel import board_s2p
from linkelf.core.signal.sources.symbols import prbs31q
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import Check
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.c2m import EYE_TEST_POINTS, MODES, c2m_profile, eye_limits, eye_receiver, host_channel_length_mm, pcb_model
from linkelf.system.config import ConfiguredLink, configure

__all__ = ["CROSSTALK_SEED_OFFSET", "CROSSTALK_START_STEP", "EyeOpeningRun", "reference_host_channel", "pcb_line_response", "last_output", "capture_pattern", "NYQUIST_CHECK_HZ",
           "eye_checks", "run_eye_opening"]

#: the crosstalk's run takes the measured lane's seed plus this (its own noise and jitter streams), and one more per aggressor
CROSSTALK_SEED_OFFSET = 1009
#: the frequency at which a run reports the reference host channel's loss (``channel_loss_db``), Hz
NYQUIST_CHECK_HZ = 26.56e9
#: each further aggressor starts this many symbols later in PRBS31Q
CROSSTALK_START_STEP = 1_000_003


def _profile(profile) -> Profile:
    p = c2m_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "eye_receiver" not in p.parameters or "side" not in p.parameters:
        raise ProfileConflict("give a chip-to-module profile (linkelf.profiles.c2m) or its name")
    return p


def pcb_line_response(pcb: Mapping, length_mm: float, *, c0_f: float = 0.0, c1_f: float = 0.0):
    """S21 of the PCB path of 162.11.7.1.1 (the line of Equations (93A-13) and (93A-14) with Table 162-21's values, between shunt
    capacitances C_0 and C_1) as a function of frequency (Hz): :func:`~linkelf.core.signal.analog.channel.board_s2p`.

    Examples
    --------
    >>> h = pcb_line_response({"gamma0_per_mm": 0.0, "a1_sqrt_ns_per_mm": 3.8206e-4, "a2_ns_per_mm": 9.5909e-5,
    ...                        "tau_ns_per_mm": 5.79e-3, "z_c_ohm": 100.0, "z0_ohm": 50.0}, 296.0)
    >>> round(float(-20 * np.log10(abs(h(np.array([26.56e9]))[0]))), 2)
    11.61
    """
    g = (float(pcb["gamma0_per_mm"]), float(pcb["a1_sqrt_ns_per_mm"]), float(pcb["a2_ns_per_mm"]))
    tau, zc, z0, length = float(pcb["tau_ns_per_mm"]), float(pcb["z_c_ohm"]), float(pcb["z0_ohm"]), float(length_mm)

    def response(f_hz):
        return board_s2p(np.asarray(f_hz, dtype=float), length, float(c0_f), float(c1_f), zc, z0, g, tau).s21
    return response


def reference_host_channel(profile, mode: str, end: str):
    """The reference host channel of 120G.3.2.2.1 for a mode and an end, as a response: the host receiver PCB path S(HOSPR) of
    162.11.7.1.1 with C_0 and C_1 both 0 and z_p of Table 120G-5 (:func:`pcb_line_response`); None at a length of 0 (the short
    mode's near end: no channel).

    Examples
    --------
    >>> reference_host_channel("802.3ck-2022-120G-C2M-module", "short", "near-end") is None
    True
    >>> h = reference_host_channel("802.3ck-2022-120G-C2M-module", "long", "far-end")
    >>> round(float(-20 * np.log10(abs(h(np.array([26.56e9]))[0]))), 2)
    9.6
    """
    p = _profile(profile)
    length = host_channel_length_mm(p, mode, end)
    if length == 0:
        return None
    ch = p.value("reference_host_channel")
    return pcb_line_response(pcb_model(p), length, c0_f=float(ch["c0_nf"]) * 1e-9, c1_f=float(ch["c1_nf"]) * 1e-9)


def last_output(result, conf: ConfiguredLink) -> np.ndarray:
    """The waveform at a configured link's last block from a time-domain run: its own output, or that of the network section it
    closes (sections cascade into one, named ``"first..last"``)."""
    out = result.values["outputs"]
    last = conf.link.through[-1]
    if last in out:
        return np.asarray(out[last][1], dtype=float)
    for k, v in out.items():
        if k.split("..")[-1] == last:
            return np.asarray(v[1], dtype=float)
    raise LinkError(f"the run gives no output at the link's last block {last!r} (outputs: {sorted(out)})")


class _Capture:
    """One run's capture: whole repetitions, the period's symbols, M."""

    def __init__(self, y, symbols, m, provenance):
        self.y, self.symbols, self.m, self.provenance = y, symbols, m, provenance


@runs_already_tracked                     # a clause's stress, already tracked
def capture_pattern(engine, conf: ConfiguredLink, *, periods: int, settle_periods: int, seed: int, stimulus=None) -> _Capture:
    """A run of a configured link on PRBS13Q (802.3's registers) for ``settle_periods + periods`` repetitions, the last ``periods``
    kept at the last block (whole repetitions, any sample first: the measurement aligns them)."""
    stim = Stimulus("PRBS13Q", convention="802.3") if stimulus is None else stimulus
    period = pattern_period(Stimulus("PRBS13Q", convention="802.3"))
    n = (int(settle_periods) + int(periods)) * period
    res = engine.run(conf, stim, n, seed=int(seed))
    y = last_output(res, conf)
    sym = np.asarray(res.values["symbols"])
    m = y.size // sym.size
    if m * sym.size != y.size:
        raise ValueError(f"the run gives {y.size} samples for {sym.size} symbols: not a whole number per UI")
    keep = int(periods) * period * m
    return _Capture(y[-keep:], sym[:period] if stimulus is None else None, m, res.provenance)


def eye_checks(eye: E.EyeOpening, limit, *, narrowed: bool = False) -> tuple:
    """The eye height and VEC checks of an eye against a limit (:class:`~linkelf.profiles.c2m.EyeLimit`).

    With ``narrowed`` (fewer gain combinations tried than the table permits) a failing check is not proven: a combination not tried
    may meet the limits (the rule for a search that may not have found the best)."""
    eh, vec = float(eye.eye_height_v), float(eye.vec_db)
    lim_eh, lim_vec = float(limit.eye_height_min_v), float(limit.vec_max_db)
    ok_eh, ok_vec = bool(eh >= lim_eh), bool(vec <= lim_vec)
    return (Check("eye_height_v", "min", lim_eh, eh, eh - lim_eh, ok_eh, limit.source, ok_eh or not narrowed),
            Check("vec_db", "max", lim_vec, vec, lim_vec - vec if math.isfinite(vec) else -math.inf, ok_vec, limit.source,
                  ok_vec or not narrowed))


@dataclass(frozen=True)
class EyeOpeningRun(Result):
    """What :func:`run_eye_opening` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``side``, ``mode`` (the
    module's; None for a host), ``test_points``, ``channel_loss_db`` (per test point, the loss at 26.56 GHz of the reference host
    channel the capture went through; 0 with none), ``eyes`` (per test point, the
    :class:`~linkelf.core.analysis.eye_opening.EyeOpening`), ``checks`` (per test point, eye height and VEC), ``verdict``,
    ``periods``, ``crosstalk`` (the aggressors added) and ``notes``; and the links it ran.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        ``"measured"``, and ``"crosstalk"`` (``"crosstalk 1"``, ... with several) for the aggressors given.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        return tuple(c for cs in self.values["checks"].values() for c in cs)

    @property
    def verdict(self) -> str:
        return self.values["verdict"]


@runs_already_tracked                     # a clause's stress, already tracked
def run_eye_opening(tx: Link, profile, *, test_point: str | None = None, mode: str | None = None, tx_profiles=(), engine=None,
                    periods: int = 8, settle_periods: int = 2, seed: int = 0, instrument_noise_v: float = 0.0, gains=None,
                    crosstalk=None) -> EyeOpeningRun:
    """A host's or module's output eye by 120G.5.2, through the time-domain engine (the module's notes).

    Parameters
    ----------
    tx : Link
        The output, its last block the test point (TP1a for a host, TP4 for a module).
    profile : Profile or str
        A chip-to-module profile (:mod:`linkelf.profiles.c2m`): the host's or the module's.
    test_point : str, optional
        One of the side's output test points (the host's ``"TP1a"``; the module's ``"TP4 near-end"`` or ``"TP4 far-end"``); default
        every one of the side's.
    mode : {"short", "long"}, optional
        The module's output mode (needed for a module; refused for a host, whose output eye has none).
    tx_profiles : sequence of Profile, optional
        Configure the link with these.
    engine : TimeDomainEngine, optional
    periods, settle_periods : int, default 8 and 2
        Repetitions of PRBS13Q kept, and run first while the link settles.
    seed : int, default 0
    instrument_noise_v : float, default 0
        The measurement instrument's own noise in the capture (120G.5.2 g)): none in a simulated one.
    gains : sequence of (float, float), optional
        The combinations to try at every test point; each must be among the test point's (Table 120G-11).
    crosstalk : Link or sequence of Link, optional
        Crosstalk at the test point (each link's last block gives an aggressor's): the counter-propagating signals of 120G.3.1.5 and
        120G.3.2.2, or a channel's own aggressors; each run on PRBS31Q from its own place with its own seed, and added.

    Returns
    -------
    EyeOpeningRun

    Raises
    ------
    ProfileConflict
        A test point that is not the side's output (a host's eye asked of a module profile, or the reverse); a mode for a host, or
        none for a module; an unknown mode.
    ValueError, LinkError
        As the measurement; a link whose rate is not the profile's.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    side = str(p.value("side"))
    limits = eye_limits(p)
    if test_point is not None and test_point not in EYE_TEST_POINTS:
        raise ProfileConflict(f"the eye opening is measured at {EYE_TEST_POINTS}, not at {test_point!r}")
    points = tuple(limits) if test_point is None else (test_point,)
    bad = [t for t in points if t not in limits]
    if bad:
        raise ProfileConflict(f"{p.name} is the {side}'s profile: its output's eye is judged at {sorted(limits)}, not at {bad}")
    if side == "host":
        if mode is not None:
            raise ProfileConflict(f"{p.name}: the host output's eye at TP1a has no mode (the mode is the module's output's)")
    elif mode not in MODES:
        raise ProfileConflict(f"{p.name}: give the module's output mode, one of {MODES} (120G.3.2.1), not {mode!r}")
    if int(periods) < 1 or int(settle_periods) < 0:
        raise ValueError("periods is at least 1 and settle_periods at least 0")
    baud = float(p.value("baud_gbd")) * 1e9
    tb = next((b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None), None)
    if tb is None or not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"the link runs at {None if tb is None else 1.0 / tb.ui_s:g} Bd, the profile at {baud:g} Bd")
    if getattr(tx.blocks[tx.through[-1]], "output_domain", "V") == "field":
        raise LinkError(f"the link's last block {tx.through[-1]!r} gives an optical field: the eye is measured on a voltage")
    engine = TimeDomainEngine() if engine is None else engine
    conf = configure(tx, *tx_profiles)
    links = {"measured": conf}
    cap = capture_pattern(engine, conf, periods=periods, settle_periods=settle_periods, seed=seed)
    warnings = [f"PRBS13Q, seed {seed}: {w}" for w in cap.provenance.warnings]
    notes = []
    xt = None
    aggressors = () if crosstalk is None else ((crosstalk,) if isinstance(crosstalk, Link) else tuple(crosstalk))
    if aggressors:
        period = cap.symbols.size
        n = (int(settle_periods) + int(periods)) * period
        xt = np.zeros(cap.y.size)
        for k, agg in enumerate(aggressors):
            xconf = configure(agg, *tx_profiles)
            links["crosstalk" if len(aggressors) == 1 else f"crosstalk {k + 1}"] = xconf
            start = k * CROSSTALK_START_STEP                  # each aggressor from its own place in PRBS31Q: not correlated
            stim = Stimulus("symbols", symbols=np.asarray(prbs31q(n + start)[start:], dtype=int))
            res = engine.run(xconf, stim, n, seed=int(seed) + CROSSTALK_SEED_OFFSET + k)
            xy = last_output(res, xconf)
            if xy.size != n * cap.m:
                raise ValueError(f"the crosstalk's run gives {xy.size} samples, not {n * cap.m}: run it on the same time base")
            xt += xy[-cap.y.size:]
        notes.append(f"the crosstalk is the caller's model at the test point ({len(aggressors)} aggressor"
                     f"{'s' if len(aggressors) > 1 else ''}, on PRBS31Q), added to the capture")
    else:
        notes.append("the counter-propagating crosstalk of 120G.3.1.5 and 120G.3.2.2 is left out: LinkElf does not model the "
                     "compliance boards' coupling (give crosstalk= to add a model of it at the test point)")
    eyes, checks, losses = {}, {}, {}
    for tp in points:
        rx = eye_receiver(p, tp)
        channel = None
        if tp.startswith("TP4"):
            channel = reference_host_channel(p, mode, "near-end" if tp.endswith("near-end") else "far-end")
        eye = E.eye_opening(cap.y, cap.symbols, cap.m, rx, instrument_noise_v=instrument_noise_v, gains=gains, channel=channel,
                            extra=xt)
        eyes[tp] = eye
        losses[tp] = 0.0 if channel is None else float(-20.0 * np.log10(abs(channel(np.array([NYQUIST_CHECK_HZ]))[0])))
        narrowed = gains is not None and len(eye.by_gains) < len(rx.gains)
        checks[tp] = eye_checks(eye, limits[tp], narrowed=narrowed)
        if not eye.meets_minimum:
            notes.append(f"{tp}: {eye.rule}")
    every = [c for cs in checks.values() for c in cs]
    verdict = "pass" if all(c.passed for c in every) else ("fail" if any(not c.passed and c.proven for c in every) else "not proven")
    values = {"side": side, "mode": mode, "test_points": points, "eyes": eyes, "checks": checks, "verdict": verdict,
              "channel_loss_db": losses,
              "periods": int(periods), "crosstalk": len(aggressors), "notes": tuple(notes)}
    methods = (("measurement", "eye_opening"), ("probability", f"{eye_receiver(p, points[0]).probability:g}"),
               ("crosstalk", f"{len(aggressors)} given" if aggressors else "left out"))
    overrides = ()
    if gains is not None:
        overrides = (f"gain combinations narrowed to {len(tuple(gains))} of the table's",)
    prov = dataclasses.replace(cap.provenance, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings),
                               overrides=cap.provenance.overrides + tuple(p.replaced) + overrides,
                               methods=cap.provenance.methods + methods)
    return EyeOpeningRun(values=values, budget={}, provenance=prov, links=links)
