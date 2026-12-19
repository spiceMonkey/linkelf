"""The transmitter's output voltages: the differential peak-to-peak voltage with the
transmitter enabled, at its transmit equalizer settings, and disabled, measured through the time-domain engine at the clause's test
point; and the common-mode voltages, the transmitter's declared properties.

A builder of the system catalog beside :func:`~linkelf.system.tx_characterization.run_tx_characterization`, with its
own runs: the clauses measure the voltages on their own patterns, at every transmit equalizer setting and with the transmitter
disabled, so a characterization's values are unchanged by it. From a transmitter's link (its last block the test point: TP2 or TP0v,
any package or test fixture being the caller's blocks) and a transmitter characterization profile
(:mod:`linkelf.profiles.tx_characterization`, its ``tx_voltage``: :func:`tx_voltage_spec`):

.. code-block:: text

    transmitter -> RationalFilter (the test system's fourth-order Bessel-Thomson response, ``obs_bt4``)

**The two definitions**, by the clause (:mod:`linkelf.core.analysis.tx_voltage`):

- IEEE Std 802.3ck-2022 Tables 162-11 and 163-5 (method ``"peak_to_peak"``): IEEE Std 802.3-2022 93.8.1.3 on PRBS13Q (their footnote
  b), which states no probability: the largest sample of the record less its smallest, over whole repetitions of the pattern
  (:func:`measure_peak_to_peak`; the repetitions' mean, without the noise, reported beside it). The record's value is the measurement;
  its length is LinkElf's choice (the profile's ``choices``);
- P802.3dj D3.3 Tables 178-6 and 179-7 (method ``"probability"``, a draft): 176D.8.2's V_max - V_min at P = 1e-7, on scrambled idle,
  which IEEE Std 802.3-2022 119.2.4.9 defines as idle control blocks through the PCS's transcoding, scrambling, alignment marker
  insertion and FEC encoding; that chain's subclauses are not covered by LinkElf, so scrambled idle is not generated and PRBS31Q
  stands for it, labelled a reading.
  A record cannot prove a value at 1e-7: the value is that of the distribution derived from the transmitter's linear
  fit on PRBS13Q (85.8.3.3.5, at the run's samples per UI) driven by independent, equally likely symbols, PRBS31Q's statistics, with
  the noise of the capture at each phase of the UI and the fit's misfit as a Gaussian noise
  (:func:`~linkelf.core.analysis.tx_voltage.output_distribution`, :func:`measure_at_probability`). A PRBS31Q record is run beside it:
  its extremes beyond the limit prove a fail; where it holds enough samples beyond, its values must agree with the distribution's, or
  the pass is not proven (the linear model does not explain the record). Without the distribution (``derive=False``) a record proves
  only a fail.

**The settings** (:func:`named_settings`): IEEE Std 802.3-2022 93.8.1.3 holds the enabled maximum whatever the transmit equalizer
setting; P802.3dj D3.3 176D.8.2 takes 93.8.1.3's definitions and names no setting, and LinkElf holds it the same way. Each setting
is a run, its value checked: by default the clause's initial conditions and presets (Tables 162-12 and 179-8), each set as the
transmitter's FFE taps; or the states given (``settings``), as the transmit equalizer's checks take them. A failing setting fails.
What proves a pass is open (the profile's ``settings_reading`` is None): read as the clause's presets (``"presets"``: every initial
condition and preset measured) or as every state the equalizer reaches (``"every"``: the states given declared complete,
``complete=True``); open, the pass needs both, and a run that meets one is not proven (as the two readings).

**The disabled transmitter** (``disabled``): the transmitter with its :class:`~linkelf.blocks.transmitter.PamTransmitter` disabled
(:func:`transmitter_disabled`, a constant level, 0 V) or the caller's model of one that leaks, measured as the enabled one by the
clause's method, against the disabled maximum.

**The common-mode voltages** (:func:`check_tx_common_mode`): the engines are differential, so the DC
common-mode voltage and the AC common-mode values the table lists (VCM_LF, VCM_FB) are the transmitter's declared properties, judged
as given, as the reflectances are; none given is not run, never a pass.

Each check is a :class:`~linkelf.engines.timedomain.objective.Check` (the value, its limit, the margin, positive inside; a value at
the limit is inside). Not judged: 93.8.1.3's requirements of the optional EEE deep sleep capability (the profile's ``not_judged``).
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis import tx_characterization as X
from linkelf.core.analysis import tx_voltage as V
from linkelf.core.types import Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import Result
from linkelf.engines.timedomain.objective import Check
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.system import tx_characterization as T
from linkelf.system.config import ConfiguredLink, configure

__all__ = ["VOLTAGE_METHODS", "SETTINGS_READINGS", "ENABLED", "DISABLED", "CONSISTENCY_TAIL", "CONSISTENCY_SHARE", "VoltageSpec", "tx_voltage_spec",
           "named_settings", "setting_link", "transmitter_disabled", "VoltageMeasurement", "measure_peak_to_peak",
           "measure_at_probability", "judge_voltage", "TxVoltageRun", "run_tx_voltage_check", "COMMON_MODE_GROUPS",
           "CommonModeCheck", "check_tx_common_mode"]

#: the clauses' two definitions of a peak-to-peak voltage: the record's own (IEEE Std 802.3-2022 93.8.1.3) and at a probability
#: (P802.3dj D3.3 176D.8.2)
VOLTAGE_METHODS = ("peak_to_peak", "probability")
#: what proves a pass at every transmit equalizer setting: the clause's initial conditions and presets, or every state declared
SETTINGS_READINGS = ("presets", "every")
#: the quantities of the differential checks
ENABLED, DISABLED = "vdi_pp_v", "vdi_pp_disabled_v"
#: the UIs' worth of samples a record holds beyond each of its values at the probability where it is compared with the distribution
#: (the samples of one UI are not independent: a record's tail of a few UIs varies by percent from one record to the next)
CONSISTENCY_TAIL = 1000
#: the record's excess over the distribution there that leaves a pass not proven: this share of the value, and four bins
CONSISTENCY_SHARE = 5e-3


def _norm(s) -> str:
    return " ".join(str(s).lower().split())


# ------------------------------------------------------------------ the profile's numbers

@dataclass(frozen=True)
class VoltageSpec:
    """A clause's transmit voltages (:func:`tx_voltage_spec`).

    Attributes
    ----------
    profile, clause, status : str
    method : str
        One of :data:`VOLTAGE_METHODS`.
    probability : float or None
        P of 176D.8.2 (``"probability"``).
    min_samples_per_ui : int or None
        The fewest samples per UI the method takes (176D.8.2: 2).
    test_point, pattern : str
        The clause's pattern (``"PRBS13Q"``, ``"scrambled idle"``).
    pattern_reading : str or None
        The pattern that stands for it where the clause's is not generated (``"PRBS31Q"`` for scrambled idle, IEEE Std 802.3-2022
        119.2.4.9, whose PCS chain is not covered by LinkElf), a reading.
    enabled_max_v : float
    disabled_max_v : float or None
        None where the clause states no maximum for the disabled transmitter (802.3ck-2022 Table 120G-3, the module output): it is
        then not measured, and the verdict does not wait for it.
    settings_rule : str
        ``"every"``: the enabled maximum at every transmit equalizer setting.
    settings_reading : str or None
        One of :data:`SETTINGS_READINGS`, or None where it is open.
    dc_min_v, dc_max_v, vcm_lf_pp_max_v, vcm_fb_pp_max_v : float or None
        The common-mode limits the table lists (None: none).
    rx_dc_min_v, rx_dc_max_v : float or None
        The DC common-mode range of the component's own input, where its tables list one (P802.3dj D3.3 Annex 176D's host, Table
        176D-4: the host generates it behind the module's AC coupling); None elsewhere.
    not_judged : tuple of mapping
    sources : mapping of str to str
    choices : mapping
        ``periods``, ``record_symbols``, ``bin_v``, ``record_tail`` (LinkElf's choices, ``choices_source``).
    choices_source, source : str
    """

    profile: str
    clause: str
    status: str
    method: str
    probability: float | None
    min_samples_per_ui: int | None
    test_point: str
    pattern: str
    pattern_reading: str | None
    enabled_max_v: float
    disabled_max_v: float | None
    settings_rule: str
    settings_reading: str | None
    dc_min_v: float | None
    dc_max_v: float | None
    vcm_lf_pp_max_v: float | None
    vcm_fb_pp_max_v: float | None
    not_judged: tuple
    sources: Mapping[str, str]
    choices: Mapping
    choices_source: str
    source: str
    rx_dc_min_v: float | None = None
    rx_dc_max_v: float | None = None

    @property
    def measured_pattern(self) -> str:
        """The pattern a run measures on: the clause's, or the one that stands for it."""
        return self.pattern_reading or self.pattern


def tx_voltage_spec(profile) -> VoltageSpec:
    """A clause's transmit voltages from a transmitter characterization profile's ``tx_voltage``.

    Raises
    ------
    ProfileConflict
        A profile with no transmit voltages (Annex 120D's: not covered); a method not of :data:`VOLTAGE_METHODS`.

    Examples
    --------
    >>> s = tx_voltage_spec("802.3ck-2022-162-CR")
    >>> s.method, s.pattern, s.enabled_max_v, s.disabled_max_v, s.dc_min_v, s.dc_max_v, s.vcm_fb_pp_max_v
    ('peak_to_peak', 'PRBS13Q', 1.2, 0.03, None, 1.9, 0.08)
    >>> d = tx_voltage_spec("P802.3dj-D3.3-178-KR")
    >>> d.method, d.probability, d.measured_pattern, d.enabled_max_v, (d.dc_min_v, d.dc_max_v), d.vcm_fb_pp_max_v
    ('probability', 1e-07, 'PRBS31Q', 1.0, (0.2, 1.0), None)
    """
    p = T._profile(profile)
    if "tx_voltage" not in p.parameters or p.value("tx_voltage") is None:
        raise ProfileConflict(f"{p.name}: no transmit voltages (tx_voltage) in this profile")
    v = p.value("tx_voltage")
    if v["method"] not in VOLTAGE_METHODS:
        raise ProfileConflict(f"{p.name}: a voltage method is one of {VOLTAGE_METHODS}, not {v['method']!r}")
    if v.get("settings_reading") not in (None, *SETTINGS_READINGS):
        raise ProfileConflict(f"{p.name}: a settings reading is one of {SETTINGS_READINGS} or None, not {v['settings_reading']!r}")
    cm = dict(v["common_mode"])
    num = (lambda x: None if x is None else float(x))
    return VoltageSpec(p.name, str(p.value("clause")), str(p.value("status")), v["method"], num(v["probability"]),
                       None if v.get("min_samples_per_ui") is None else int(v["min_samples_per_ui"]), v["test_point"], v["pattern"],
                       v.get("pattern_reading"), float(v["enabled_max_v"]), num(v["disabled_max_v"]), v["settings_rule"],
                       v.get("settings_reading"), num(cm.get("dc_min_v")), num(cm.get("dc_max_v")), num(cm.get("vcm_lf_pp_max_v")),
                       num(cm.get("vcm_fb_pp_max_v")), tuple(dict(x) for x in v.get("not_judged", ())), dict(v["sources"]),
                       dict(v["choices"]), v["choices_source"], p.parameters["tx_voltage"].source, num(cm.get("rx_dc_min_v")),
                       num(cm.get("rx_dc_max_v")))


# ------------------------------------------------------------------ the settings and the disabled transmitter

def named_settings(profile) -> dict[str, tuple]:
    """The settings a clause names, by name: its initial conditions, then its presets (Table 162-12; Table 179-8), each the
    normalized coefficients c(first) to c(last) at their nominal values.

    Examples
    --------
    >>> list(named_settings("802.3ck-2022-162-CR"))
    ['OUT_OF_SYNC', 'preset 1', 'preset 2', 'preset 3', 'preset 4', 'preset 5']
    >>> named_settings("P802.3dj-D3.3-179-CR-HN")["INITIALIZE"]
    (0.0, 0.0, 0.0, 0.75, 0.0)
    """
    p = T._profile(profile)
    out = {}
    for group in ("initial_conditions", "presets"):
        g = p.value(group)
        for name, vals in (g or {"values": {}})["values"].items():
            out[str(name)] = tuple(float(x) for x in vals)
    if not out:
        raise ProfileConflict(f"{p.name}: no initial conditions or presets: give the settings (settings=)")
    return out


def _named_or_none(p) -> dict[str, tuple]:
    """The clause's named settings, or none where it names none (Annex 120G's C2M outputs)."""
    try:
        return named_settings(p)
    except ProfileConflict:
        return {}


def setting_link(tx: Link, profile, taps) -> Link:
    """The transmitter's link with its FFE at a setting: the one :class:`~linkelf.blocks.transmitter.PamTransmitter` on the through
    path, its taps c(first) to c(last) of the clause (``tx_taps``) set to ``taps`` (as
    :func:`~linkelf.system.tx_characterization.preset1_link` sets preset 1).

    Raises
    ------
    LinkError
        No single PamTransmitter; a Tx FFE given as a block or a DPD; taps of another length than the clause's.
    """
    p = T._profile(profile)
    name = T._transmitter(tx)
    block = tx.blocks[name]
    if block.ffe is not None or block.dpd_on:
        raise LinkError(f"{name}: a Tx FFE given as a block or a DPD has no named setting here: give the settings (settings=)")
    span = p.value("tx_taps")
    c = tuple(float(x) for x in taps)
    n = np.asarray(block.ffe_taps).size
    if span is None or n != int(span[1]) - int(span[0]) + 1 or len(c) != n:
        raise LinkError(f"{name}: {n} FFE taps and {len(c)} coefficients are not the clause's c({span[0] if span else '?'}) to "
                        f"c({span[1] if span else '?'}): give the settings (settings=)")
    return tx.with_settings({f"{name}.ffe_taps": c})


def transmitter_disabled(tx: Link) -> Link:
    """The transmitter disabled: every :class:`~linkelf.blocks.transmitter.PamTransmitter` of the link with ``disabled=True`` (a
    constant level, 0 V; IEEE Std 802.3-2022 93.7.6 and 93.7.7; 802.3ck-2022 162.8.2, 162.8.6 and 162.8.7; P802.3dj D3.3 179.8.7).
    A new link, not an edit; nothing leaks from this model.

    Raises
    ------
    LinkError
        A link with no PamTransmitter.

    Examples
    --------
    >>> from linkelf.core.types import TimeBase
    >>> tx = Link.chain(PamTransmitter("tx", TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)))
    >>> transmitter_disabled(tx).blocks["tx"].disabled, tx.blocks["tx"].disabled
    (True, False)
    """
    found = [k for k, b in tx.blocks.items() if isinstance(b, PamTransmitter)]
    if not found:
        raise LinkError("the link has no PamTransmitter to disable: give the disabled transmitter's model (disabled=)")
    blocks = {k: (dataclasses.replace(b, disabled=True) if k in found else b) for k, b in tx.blocks.items()}
    return dataclasses.replace(tx, blocks=blocks, aggressors=list(tx.aggressors), routes=list(tx.routes))


# ------------------------------------------------------------------ the measurements

@dataclass(frozen=True)
class VoltageMeasurement:
    """One differential peak-to-peak value and its check.

    Attributes
    ----------
    label : str
        The setting measured, or ``"disabled"``.
    method : str
        One of :data:`VOLTAGE_METHODS`.
    pattern : str
        The pattern the value is read on (for the draft's method, the distribution's statistics and the record's pattern).
    pp_v, vmax_v, vmin_v : float
        The value judged: the record's (``"peak_to_peak"``), or the distribution's at P, or a record's extremes without it.
    proven_pass : bool
        Whether a value within the limit proves a pass (False: only a fail, a record's extremes standing for a value at P).
    record : PeakToPeak or RecordPeakToPeak or None
        The record's own values (at P for the draft's method).
    averaged : PeakToPeak or None
        93.8.1.3's method: the repetitions' mean, without the noise that does not repeat (reported).
    distribution : ProbabilityPeakToPeak or None
    noise : PhaseNoise or None
        The noise and misfit per phase the distribution adds.
    consistency : mapping or None
        The record against the distribution where the record holds :data:`CONSISTENCY_TAIL` UIs of samples beyond: ``probability``,
        ``record_pp_v``, ``distribution_pp_v``, ``excess_v`` (the record's less the distribution's), ``tolerance_v``, ``held``.
    check : Check or None
        Against its limit (:func:`judge_voltage`).
    notes : tuple of str
    """

    label: str
    method: str
    pattern: str
    pp_v: float
    vmax_v: float
    vmin_v: float
    proven_pass: bool
    record: object = None
    averaged: object = None
    distribution: object = None
    noise: object = None
    consistency: Mapping | None = None
    check: Check | None = None
    notes: tuple = ()


def measure_peak_to_peak(capture: T.TxCapture, *, label: str = "") -> VoltageMeasurement:
    """The peak-to-peak value of IEEE Std 802.3-2022 93.8.1.3, which states no probability: the capture's largest sample less its
    smallest, over its whole repetitions (:func:`~linkelf.core.analysis.tx_voltage.peak_to_peak`); the repetitions' mean reported
    beside it.

    Examples
    --------
    >>> import numpy as np
    >>> sym = np.array([0, 1, 2, 3] * 3)
    >>> y = np.tile(np.repeat(np.array([-0.45, -0.15, 0.15, 0.45])[sym], 2), 2)
    >>> m = measure_peak_to_peak(T.TxCapture(y, 2, sym, "PRBS13Q"), label="preset 1")
    >>> round(m.pp_v, 12), m.proven_pass, round(m.averaged.pp_v, 12)
    (0.9, True, 0.9)
    """
    y = np.asarray(capture.waveform, dtype=float).ravel()
    rec = V.peak_to_peak(y)
    period = np.asarray(capture.symbols).size
    avg = V.peak_to_peak(X.average_repetitions(y, capture.samples_per_ui, period)) if y.size % (capture.samples_per_ui * period) == 0 \
        else None
    return VoltageMeasurement(label, "peak_to_peak", capture.pattern, rec.pp_v, rec.vmax_v, rec.vmin_v, True, rec, avg)


def _fit_for_distribution(capture: T.TxCapture, n_p: int, d_p: int):
    """The linear fit (85.8.3.3.5) of a capture's repetitions' mean at the run's samples per UI, on the amplitudes -1, -ES, ES, 1
    (ES of 120D.3.1.2; 1/3 for a capture with no swing, a disabled transmitter), and the noise per phase."""
    m, sym = capture.samples_per_ui, np.asarray(capture.symbols)
    y = np.asarray(capture.waveform, dtype=float).ravel()
    mean = X.average_repetitions(y, m, sym.size)
    try:
        es = X.linearity(X.mean_signal_levels(y, m, sym)).es
    except ValueError:                                        # no swing: V0 equals V3
        es = 1.0 / 3.0
    fit = X.periodic_linear_fit(mean, X.fit_amplitudes(sym, es), m, n_p, d_p, min_samples_per_ui=2)
    return fit, es, V.noise_by_phase(y, m, sym.size, fit_error=fit.error)


def measure_at_probability(capture: T.TxCapture | None, probability: float, *, record=None, n_p: int = 200, d_p: int = 4,
                           bin_v: float = 5e-5, record_tail: float = V.DEFAULT_RECORD_TAIL, pattern: str = "PRBS31Q",
                           label: str = "") -> VoltageMeasurement:
    """The peak-to-peak value at a probability of P802.3dj D3.3 176D.8.2 (the module's notes).

    Parameters
    ----------
    capture : TxCapture or None
        Whole repetitions of a periodic pattern (PRBS13Q), at least two, at least two samples per UI: the transmitter's linear fit
        and its noise per phase, from which the distribution under independent, equally likely symbols is derived. None: no
        distribution, the record alone (a pass not proven).
    probability : float
        P.
    record : array_like, optional
        The output on the measured pattern (PRBS31Q), at least two samples per UI: its own values at P, its extremes, and its
        agreement with the distribution where it holds :data:`CONSISTENCY_TAIL` UIs of samples beyond (the record at the capture's
        samples per UI), within four bins and :data:`CONSISTENCY_SHARE` of the value.
    n_p, d_p : int
        The fit's N_p and D_p (the profile's ``fit_np`` and ``fit_dp``).
    bin_v : float
        The distribution's grid.
    record_tail : float
        As :func:`~linkelf.core.analysis.tx_voltage.record_peak_to_peak_at_probability`.
    pattern : str
        The pattern the value stands for (recorded).
    label : str

    Raises
    ------
    ValueError
        Neither a capture nor a record; fewer than two samples per UI.
    """
    if capture is None and record is None:
        raise ValueError("give the capture the distribution is fitted on, a record, or both")
    rec = None if record is None else V.record_peak_to_peak_at_probability(record, probability, min_tail=record_tail)
    if capture is None:
        notes = ("no distribution: a record's values at P prove only a fail" if not rec.reached else
                 "no distribution: the record's values at P are its own",)
        return VoltageMeasurement(label, "probability", pattern, rec.pp_v, rec.vmax_v, rec.vmin_v, bool(rec.reached), rec,
                                  notes=notes)
    if capture.samples_per_ui < 2:
        raise ValueError("176D.8.2 samples the output at least twice per UI: the capture has fewer")
    fit, es, noise = _fit_for_distribution(capture, n_p, d_p)
    dist = V.output_distribution(fit.pulse, fit.samples_per_ui, [-1.0, -es, es, 1.0], sigma_v=noise.sigma_v, offset_v=fit.offset,
                                 bin_v=bin_v)
    at = V.peak_to_peak_at_probability(dist, probability)
    consistency, notes, proven = None, [], True
    if rec is not None:
        n = rec.samples
        p_check = 2.0 * CONSISTENCY_TAIL * capture.samples_per_ui / n
        if p_check < 1.0:
            r = V.record_peak_to_peak_at_probability(record, p_check, min_tail=CONSISTENCY_TAIL)
            d = V.peak_to_peak_at_probability(dist, p_check)
            tol = 4.0 * bin_v + CONSISTENCY_SHARE * abs(d.pp_v)
            excess = r.pp_v - d.pp_v
            consistency = {"probability": p_check, "record_pp_v": r.pp_v, "distribution_pp_v": d.pp_v, "excess_v": excess,
                           "tolerance_v": tol, "held": bool(excess <= tol)}
            if excess > tol:
                proven = False
                notes.append(f"the record exceeds the distribution by {excess * 1e3:.3g} mV at P = {p_check:.3g}: the linear model "
                             "does not explain the record's tails, so a pass is not proven")
        if rec.extremes.pp_v > at.pp_v:
            notes.append(f"the record's extremes ({rec.extremes.pp_v:.6g} V) exceed the distribution's value at P")
    return VoltageMeasurement(label, "probability", pattern, at.pp_v, at.vmax_v, at.vmin_v, proven, rec, None, at, noise, consistency,
                              notes=tuple(notes))


def judge_voltage(m: VoltageMeasurement, limit_v: float, quantity: str, source: str) -> VoltageMeasurement:
    """A measurement checked against a maximum: the margin is the limit less the value (a value at the limit is inside). A value
    beyond it fails; for the draft's method a record's extremes beyond it fail too, whatever the distribution; a value within it
    passes only when it proves a pass (:attr:`VoltageMeasurement.proven_pass`), else the check is not proven.

    Examples
    --------
    >>> m = VoltageMeasurement("preset 1", "peak_to_peak", "PRBS13Q", 1.2, 0.6, -0.6, True)
    >>> c = judge_voltage(m, 1.2, ENABLED, "a table").check
    >>> c.passed, c.margin, c.proven
    (True, 0.0, True)
    >>> judge_voltage(dataclasses.replace(m, pp_v=1.2001), 1.2, ENABLED, "").check.passed
    False
    >>> judge_voltage(dataclasses.replace(m, proven_pass=False), 1.2, ENABLED, "").check.proven      # within, but not a proof
    False
    """
    value = float(m.pp_v)
    rec = m.record
    if m.method == "probability" and rec is not None and rec.extremes.pp_v > value:
        value = float(rec.extremes.pp_v) if rec.extremes.pp_v > limit_v else value
    margin = float(limit_v) - value
    passed = bool(margin >= 0)
    proven = (not passed) or bool(m.proven_pass)
    return dataclasses.replace(m, check=Check(quantity, "max", float(limit_v), value, margin, passed, source, proven))


# ------------------------------------------------------------------ the run

@dataclass(frozen=True)
class TxVoltageRun(Result):
    """What :func:`run_tx_voltage_check` gives: a :class:`~linkelf.engines.base.Result` whose ``values`` hold ``spec`` (the
    :class:`VoltageSpec`), ``enabled`` (per setting label, its :class:`VoltageMeasurement`), ``disabled`` (the
    :class:`VoltageMeasurement`, or None when not measured), ``settings`` (``reading``, the readings judged, ``covered`` per reading,
    ``complete``, ``named``, ``measured``), ``pattern`` (measured), ``verdict``, ``notes``; and the links it ran.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        Each setting's by its label, and ``"disabled"``.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    @property
    def checks(self) -> tuple:
        """Every check, the enabled settings' then the disabled transmitter's."""
        ms = list(self.values["enabled"].values()) + ([self.values["disabled"]] if self.values["disabled"] is not None else [])
        return tuple(m.check for m in ms)

    @property
    def verdict(self) -> str:
        return self.values["verdict"]


def _verdict(enabled, disabled, covered: Mapping[str, bool], readings, *, disabled_needed: bool = True) -> str:
    checks = [m.check for m in enabled] + ([disabled.check] if disabled is not None else [])
    if any(not c.passed and c.proven for c in checks):
        return "fail"
    if (disabled is None and disabled_needed) or not enabled:
        return "not run"
    if any(not c.proven for c in checks):
        return "not proven"
    if "presets" in readings and not covered["presets"]:
        return "not run"
    if not all(covered[r] for r in readings):
        return "not proven"
    return "pass"


@runs_already_tracked                     # a clause's stress, already tracked
def run_tx_voltage_check(tx: Link, profile, *, settings=None, settings_reading=None, complete: bool = False, disabled=None,
                         pattern=None, as_reading: bool = False, derive: bool = True, tx_profiles=(), engine=None, periods=None,
                         record_symbols=None, seed: int = 0) -> TxVoltageRun:
    """A transmitter's differential peak-to-peak voltages, enabled at its settings and disabled, against its clause (the module's
    notes).

    Parameters
    ----------
    tx : Link
        The transmitter, its last block the test point (:func:`~linkelf.system.tx_characterization.observation_link` adds the test
        system's response).
    profile : Profile or str
        A transmitter characterization profile with transmit voltages (:func:`tx_voltage_spec`).
    settings : mapping of str to Link or mapping, optional
        The transmit equalizer settings measured, by a label: each a Link (the transmitter in that state) or the settings that put
        ``tx`` there (``{"tx.ffe_taps": (...)}``, :func:`~linkelf.system.tx_characterization.at_setting`). Default the clause's
        initial conditions and presets (:func:`named_settings`, :func:`setting_link`); labels naming them count as them.
    settings_reading : {"presets", "every"}, optional
        What proves a pass at every setting (:data:`SETTINGS_READINGS`); default the profile's (None: both, the module's notes). One
        given is the caller's, recorded in the provenance.
    complete : bool, default False
        The caller's declaration that ``settings`` are every state the transmitter's equalizer reaches (the ``"every"`` reading).
    disabled : Link or False, optional
        The disabled transmitter: default :func:`transmitter_disabled` of ``tx``; a Link, the caller's model (one that leaks); False,
        not measured (the run is then not run, short of a fail).
    pattern : str, optional
        The pattern measured: default the clause's (PRBS13Q for 93.8.1.3; PRBS31Q standing for 176D.8.2's scrambled idle of 119.2.4.9,
        labelled a reading). Another is refused unless ``as_reading``: then it is measured, recorded as an override, and the run
        makes no compliance claim (for the draft's method, the record alone: the distribution is PRBS31Q's statistics).
    as_reading : bool, default False
    derive : bool, default True
        The draft's method: derive the distribution (False: the record alone, which proves only a fail).
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the transmitter's levels).
    engine : TimeDomainEngine, optional
    periods, record_symbols : int, optional
        Repetitions of the capture kept per setting, and the PRBS31Q record's symbols; default the profile's choices.
    seed : int, default 0

    Returns
    -------
    TxVoltageRun

    Raises
    ------
    ValueError, LinkError, ProfileConflict
        A profile with no transmit voltages; a pattern the clause does not name, not labelled a reading; a settings reading not of
        :data:`SETTINGS_READINGS`; a transmitter whose named settings cannot be set (give ``settings``); a rate not the profile's;
        fewer samples per UI than the method takes.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = T._profile(profile)
    spec = tx_voltage_spec(p)
    engine = TimeDomainEngine() if engine is None else engine
    reading = spec.settings_reading if settings_reading is None else settings_reading
    if reading not in (None, *SETTINGS_READINGS):
        raise ValueError(f"a settings reading is one of {SETTINGS_READINGS}, not {settings_reading!r}")
    readings = SETTINGS_READINGS if reading is None else (reading,)
    allowed = spec.measured_pattern.upper()
    pat = allowed if pattern is None else str(pattern).upper()
    overrides, warnings, notes = [], [], []
    if pat != allowed:
        if not as_reading:
            raise ProfileConflict(f"{p.name}: the clause's voltages are measured on {spec.pattern}"
                                  + (f" (PRBS31Q standing for it, a reading)" if spec.pattern_reading else "")
                                  + f", not {pattern!r}: label another pattern a reading (as_reading=True)")
        overrides.append(f"pattern {pat} in place of the clause's {allowed}, a reading: no compliance claim")
    if spec.pattern_reading:
        notes.append(f"{spec.pattern_reading} stands for {spec.pattern}, which IEEE Std 802.3-2022 119.2.4.9 defines through the PCS's "
                     "transcoding, scrambling, alignment marker insertion and FEC encoding, whose subclauses LinkElf does not "
                     f"cover, so it is not generated: a reading ({spec.sources['pattern']})")
    periods = int(spec.choices["periods"] if periods is None else periods)
    n_rec = spec.choices.get("record_symbols") if record_symbols is None else record_symbols
    n_rec = None if n_rec is None else int(n_rec)
    if periods < 2:
        raise ValueError("periods is at least 2 (the noise is read across repetitions)")
    baud = float(p.value("baud_gbd")) * 1e9
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    if not math.isclose(1.0 / tb.ui_s, baud, rel_tol=1e-6):
        raise ValueError(f"the transmitter runs at {1.0 / tb.ui_s:g} Bd, the profile at {baud:g} Bd")
    if spec.min_samples_per_ui is not None and tb.samples_per_ui < spec.min_samples_per_ui:
        raise ValueError(f"{p.name}: the method samples the output at least {spec.min_samples_per_ui} times per UI; the transmitter runs "
                         f"{tb.samples_per_ui}")
    if settings is None:
        named = named_settings(p)
        states = {k: setting_link(tx, p, v) for k, v in named.items()}
    else:
        states = {str(k): T.at_setting(tx, v, f"the setting {k!r}") for k, v in settings.items()}
        if not states:
            raise ValueError("give at least one setting")
        named = _named_or_none(p)
    settle = int(p.value("settle_periods"))
    n_p, d_p = int(p.value("fit_np")), int(p.value("fit_dp"))
    links, prov = {}, None

    def measure(link: Link, label: str) -> VoltageMeasurement:
        nonlocal prov
        conf = configure(T.observation_link(link, p), *tx_profiles)
        links[label] = conf
        rec_wave, cap = None, None
        if spec.method == "peak_to_peak" and pat in ("PRBS13Q", "PRBS9Q"):
            caps, w, pv = T._captures_of(engine, conf, pat, p, periods, settle, 1, seed, baud)
            warnings.extend(w)
            prov = prov or pv
            return measure_peak_to_peak(caps[0], label=label)
        if spec.method == "probability" and derive and pat == allowed:
            caps, w, pv = T._captures_of(engine, conf, "PRBS13Q", p, periods, settle, 1, seed, baud)
            warnings.extend(w)
            prov = prov or pv
            cap = caps[0]
        n_sym = n_rec if n_rec is not None else periods * 8191
        if spec.method == "probability" or pat not in ("PRBS13Q", "PRBS9Q"):
            stim = Stimulus(pat, convention="802.3") if pat in ("PRBS13Q", "PRBS31Q") else T.pattern_stimulus(pat)
            res = engine.run(conf, stim, n_sym + n_p, seed=seed)
            prov = prov or res.provenance
            warnings.extend(f"{pat}, seed {seed}: {x}" for x in res.provenance.warnings)
            y = np.asarray(res.values["outputs"][conf.link.through[-1]][1], dtype=float)
            m = y.size // (n_sym + n_p)
            rec_wave = y[n_p * m:]
        if spec.method == "peak_to_peak":
            rec = V.peak_to_peak(rec_wave)
            return VoltageMeasurement(label, "peak_to_peak", pat, rec.pp_v, rec.vmax_v, rec.vmin_v, True, rec)
        return measure_at_probability(cap, spec.probability, record=rec_wave, n_p=n_p, d_p=d_p, bin_v=float(spec.choices["bin_v"]),
                                      record_tail=float(spec.choices["record_tail"]), pattern=pat, label=label)

    enabled = {}
    for label, link in states.items():
        enabled[label] = judge_voltage(measure(link, label), spec.enabled_max_v, ENABLED, spec.sources["enabled"])
    dis = None
    if spec.disabled_max_v is None:
        if disabled is not None and disabled is not False:
            raise ValueError(f"{p.name}: the clause states no maximum for the disabled transmitter ({spec.sources['disabled']}): "
                             "nothing to judge a disabled model against")
        notes.append(f"the clause states no maximum for the disabled transmitter: not measured ({spec.sources['disabled']})")
    elif disabled is not False:
        model = transmitter_disabled(tx) if disabled is None else disabled
        if not isinstance(model, Link):
            raise ValueError(f"disabled is a Link (the disabled transmitter's model) or False, not {type(model).__name__}")
        dis = judge_voltage(measure(model, "disabled"), spec.disabled_max_v, DISABLED, spec.sources["disabled"])
        if disabled is not None:
            notes.append("the disabled transmitter is the caller's model")
    else:
        notes.append("the disabled transmitter was not measured (disabled=False)")
    measured_names = {_norm(k) for k in enabled}
    covered = {"presets": all(_norm(k) in measured_names for k in named), "every": bool(complete)}
    verdict = _verdict(list(enabled.values()), dis, covered, readings, disabled_needed=spec.disabled_max_v is not None)
    if reading is None and verdict == "not proven" and covered["presets"] and not covered["every"]:
        notes.append("the settings reading is open: every preset passes, but the states measured are not declared every state the "
                     "equalizer reaches (complete=True), so the pass is not proven (settings_reading='presets' or 'every' chooses)")
    values = {"spec": spec, "enabled": enabled, "disabled": dis,
              "settings": {"reading": reading, "readings": tuple(readings), "covered": covered, "complete": bool(complete),
                           "named": tuple(named), "measured": tuple(enabled)},
              "pattern": pat, "verdict": verdict, "notes": tuple(notes)}
    methods = (("measurement", "tx_voltage"), ("voltage_method", spec.method), ("pattern", pat),
               ("settings_reading", "open" if reading is None else reading))
    if settings_reading is not None:
        overrides.append(f"settings reading {settings_reading!r}, the caller's (the profile's is {spec.settings_reading!r})")
    prov = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings),
                               overrides=prov.overrides + tuple(p.replaced) + tuple(overrides), methods=prov.methods + methods)
    return TxVoltageRun(values=values, budget={}, provenance=prov, links=links)


# ------------------------------------------------------------------ the common-mode voltages, declared

#: the common-mode quantities by group: the DC voltage, the AC values, and the DC voltage a component
#: generates at its own input where its tables list one (``"rx_dc"``: P802.3dj D3.3 Annex 176D's host, Table 176D-4)
COMMON_MODE_GROUPS = {"dc": ("dc_common_mode_v",), "ac": ("vcm_lf_pp_v", "vcm_fb_pp_v"), "rx_dc": ("rx_dc_common_mode_v",)}


@dataclass(frozen=True)
class CommonModeCheck:
    """The transmitter's declared common-mode voltages against its table (:func:`check_tx_common_mode`).

    Attributes
    ----------
    profile : str
        The transmitter characterization profile.
    declared : mapping of str to float or tuple or None
        ``dc_v`` (one value, or the lowest and highest over the settings), ``vcm_lf_pp_v``, ``vcm_fb_pp_v``, ``rx_dc_v``.
    checks : tuple of Check
        Per limit the table lists: ``dc_common_mode_v`` min and max, ``vcm_lf_pp_v`` max, ``vcm_fb_pp_v`` max, and
        ``rx_dc_common_mode_v`` min and max where the profile lists the input's own; a value not declared is not measured (its
        source says so), never a pass.
    notes : tuple of str
    """

    profile: str
    declared: Mapping
    checks: tuple
    notes: tuple = ()

    def group_checks(self, group: str) -> tuple:
        """The checks of a group of :data:`COMMON_MODE_GROUPS`."""
        return tuple(c for c in self.checks if c.quantity in COMMON_MODE_GROUPS[group])

    def group_verdict(self, group: str) -> str:
        """``"not run"`` with a value of the group not declared (short of a fail); ``"fail"`` for one outside its limit; else
        ``"pass"``; ``"not run"`` for a group the table lists nothing of."""
        cs = self.group_checks(group)
        if any(not c.passed and c.proven and "(not measured:" not in c.source for c in cs):
            return "fail"
        if not cs or any("(not measured:" in c.source for c in cs):
            return "not run"
        return "pass"

    @property
    def verdict(self) -> str:
        """Over the groups the table lists, as :meth:`group_verdict`."""
        v = [self.group_verdict(g) for g in COMMON_MODE_GROUPS if self.group_checks(g)]
        return "fail" if "fail" in v else ("not run" if "not run" in v or not v else "pass")


def _declared_check(quantity: str, bound: str, limit: float, value, source: str) -> Check:
    if value is None:
        return Check(quantity, bound, float(limit), math.nan, math.nan, False, f"{source} (not measured: no declared value given)")
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"a declared {quantity} is a finite number, not {value!r}")
    margin = (float(limit) - v) if bound == "max" else (v - float(limit))
    return Check(quantity, bound, float(limit), v, float(margin), bool(margin >= 0), source)


def check_tx_common_mode(profile, *, dc_v=None, vcm_lf_pp_v=None, vcm_fb_pp_v=None, rx_dc_v=None) -> CommonModeCheck:
    """The transmitter's common-mode voltages as declared properties, against the limits its table lists (IEEE Std 802.3ck-2022
    Tables 162-11 and 163-5 with IEEE Std 802.3-2022 93.8.1.3 and 802.3ck-2022 162.9.4.4; P802.3dj D3.3 Tables 178-6 and 179-7 with
    176D.8.2).

    The engines are differential, so nothing here is measured: each value is the transmitter's, judged as
    given; one not given is not measured, never a pass. A limit the table does not list is not checked, and a value declared for it
    is refused.

    Parameters
    ----------
    profile : Profile or str
        A transmitter characterization profile with transmit voltages.
    dc_v : float or (float, float), optional
        The DC common-mode voltage (V), or its lowest and highest over the transmit equalizer settings (93.8.1.3 holds the
        common-mode requirements at every setting).
    vcm_lf_pp_v, vcm_fb_pp_v : float, optional
        The low-frequency and full-band AC common-mode peak-to-peak values (V), by the clause's definition (162.9.4.4; 176D.8.2).
    rx_dc_v : float or (float, float), optional
        The DC common-mode voltage at the component's own input, where its profile lists a range for it (P802.3dj D3.3 Annex 176D's
        host: Table 176D-4, generated by the host and referred to its ground, 176D.8.2); refused where the profile lists none.

    Returns
    -------
    CommonModeCheck

    Raises
    ------
    ValueError
        A value that is not finite; a pair not low then high; a value for a limit the table does not list.

    Examples
    --------
    >>> c = check_tx_common_mode("802.3ck-2022-163-KR", dc_v=0.5, vcm_lf_pp_v=0.02)
    >>> [(x.quantity, x.bound, x.limit, x.passed) for x in c.checks], c.verdict
    ([('dc_common_mode_v', 'min', 0.2, True), ('dc_common_mode_v', 'max', 1.0, True), ('vcm_lf_pp_v', 'max', 0.03, True)], 'pass')
    >>> check_tx_common_mode("802.3ck-2022-163-KR").group_verdict("dc"), check_tx_common_mode("802.3ck-2022-163-KR", dc_v=1.1).verdict
    ('not run', 'fail')
    >>> h = check_tx_common_mode("P802.3dj-D3.3-176D-C2M-host", dc_v=0.5, rx_dc_v=0.6)
    >>> h.group_verdict("dc"), h.group_verdict("rx_dc"), [c.limit for c in h.group_checks("rx_dc")]
    ('pass', 'pass', [0.2, 1.0])
    """
    p = T._profile(profile)
    s = tx_voltage_spec(p)
    lo, hi = _range_of("dc_v", dc_v)
    checks = []
    src = s.sources["dc_common_mode"]
    if s.dc_min_v is not None:
        checks.append(_declared_check("dc_common_mode_v", "min", s.dc_min_v, lo, src))
    if s.dc_max_v is not None:
        checks.append(_declared_check("dc_common_mode_v", "max", s.dc_max_v, hi, src))
    for name, value, limit, key in (("vcm_lf_pp_v", vcm_lf_pp_v, s.vcm_lf_pp_max_v, "vcm_lf"), ("vcm_fb_pp_v", vcm_fb_pp_v,
                                                                                               s.vcm_fb_pp_max_v, "vcm_fb")):
        if limit is None:
            if value is not None:
                raise ValueError(f"{p.name}: its table lists no {name}: nothing to judge a declared value against")
            continue
        checks.append(_declared_check(name, "max", limit, value, s.sources[key]))
    if s.rx_dc_min_v is None and s.rx_dc_max_v is None:
        if rx_dc_v is not None:
            raise ValueError(f"{p.name}: its tables list no DC common-mode voltage at the input: nothing to judge rx_dc_v against")
    else:
        rlo, rhi = _range_of("rx_dc_v", rx_dc_v)
        src = s.sources["rx_dc_common_mode"]
        if s.rx_dc_min_v is not None:
            checks.append(_declared_check("rx_dc_common_mode_v", "min", s.rx_dc_min_v, rlo, src))
        if s.rx_dc_max_v is not None:
            checks.append(_declared_check("rx_dc_common_mode_v", "max", s.rx_dc_max_v, rhi, src))
    notes = ("declared properties: the engines are differential, so the common-mode voltages are the "
             "transmitter's own values, judged as given",)
    declared = {"dc_v": dc_v, "vcm_lf_pp_v": vcm_lf_pp_v, "vcm_fb_pp_v": vcm_fb_pp_v}
    if rx_dc_v is not None:
        declared["rx_dc_v"] = rx_dc_v
    return CommonModeCheck(p.name, declared, tuple(checks), notes)


def _range_of(name: str, value) -> tuple:
    """A declared DC value as (lowest, highest): one value, or the lowest and highest over the settings."""
    if value is None:
        return None, None
    if np.ndim(value) == 0:
        return float(value), float(value)
    pair = [float(x) for x in np.asarray(value, dtype=float).ravel()]
    if len(pair) != 2 or pair[0] > pair[1]:
        raise ValueError(f"{name} is one value or the lowest and highest, low first, not {value!r}")
    return pair[0], pair[1]
