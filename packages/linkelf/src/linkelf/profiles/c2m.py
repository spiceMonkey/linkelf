"""The chip-to-module interfaces of IEEE Std 802.3ck-2022 Annex 120G (100GAUI-1, 200GAUI-2 and 400GAUI-4 C2M): the eye opening's
reference receiver, the eye limits, the reference host channel, the modes, the inputs' voltage tolerance and the stressed input
calibration, as data.

One profile per side (``profiles/data/c2m.json``), the host and the module kept apart:

================================ ==================================================== ============================= =========
name                             interfaces                                           test points                   status
================================ ==================================================== ============================= =========
``802.3ck-2022-120G-C2M-host``   100GAUI-1, 200GAUI-2, 400GAUI-4 C2M (host)           output TP1a, input TP4a (TP4) published
``802.3ck-2022-120G-C2M-module`` 100GAUI-1, 200GAUI-2, 400GAUI-4 C2M (module)         output TP4, input TP1 (TP1a)  published
================================ ==================================================== ============================= =========

A profile's parameters (:class:`~linkelf.profiles.base.Parameter`) carry their value, unit and source:

- ``eye_receiver``: the reference receiver of 120G.5.2 (Table 120G-11), the same on both sides, with its permitted gain combinations
  at TP1a, TP4 near-end and TP4 far-end (:func:`eye_receiver` makes the
  :class:`~linkelf.core.analysis.eye_opening.EyeReceiver` of one test point);
- ``eye_limits``: the eye height (min) and VEC (max) at the side's output (Table 120G-1 at TP1a; Table 120G-3 at TP4, near-end and
  far-end, in each mode) (:func:`eye_limits`);
- ``reference_host_channel``: the host receiver PCB path of 162.11.7.1.1 with C_0 and C_1 at 0 and the lengths of Table 120G-5
  (:func:`host_channel_length_mm`, :func:`pcb_model`);
- ``modes`` (Table 120G-4), ``input_voltage_tolerance`` (Tables 120G-7 and 120G-9), ``ber_max`` (120G.1.1), ``eye_crosstalk``
  (120G.3.1.5, 120G.3.2.2), ``stressed_input`` (Tables 120G-8 and 120G-10 with their subclauses; :func:`stressed_input_spec`), and
  ``not_judged``: the requirements of the side no builder judges, with why (common mode);
- (802.3-2022 Annex 120E and 86A.5.3.2 supplied): ``observation_bw_ghz`` (120G.3.1's 40 GHz response),
  ``output_transition_time`` (Tables 120G-1 and 120G-3 by 120E.3.1.5; :func:`output_transition_time`), ``termination_mismatch``
  (120G.3.1.3 by 86A.5.3.2; :func:`termination_mismatch_spec`) and ``voltage_tolerance_test`` (LinkElf's reading of the input
  voltage tolerance, which no annex gives a procedure for; :func:`voltage_tolerance_spec`);
  ``generator_equalizations``: the stressed input generator's output equalizations the calibration searches by default (the five-tap
  model of Figure 120F-3, LinkElf's points; :func:`generator_equalizations`).

120G.5.2 reads the eye by 802.3-2022 120E.4.2 and Equation (120E-4): the probability (1e-5) is the text's, and its source says so.
The ERL, signaling rate and recommended insertion loss of the interfaces are in
:mod:`linkelf.profiles.electrical_limits` under the same names, and the transmit voltages and steady-state voltage in
:mod:`linkelf.profiles.tx_characterization`.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import Mapping

from linkelf.core.analysis.eye_opening import EyeReceiver, gain_combinations, limit_gain_sum
from linkelf.core.analysis.residual_isi import ContinuousTimeFilter
from linkelf.profiles.base import Parameter, Profile, ProfileConflict

__all__ = ["SIDES", "EYE_TEST_POINTS", "MODES", "ENDS", "C2mEntry", "EyeLimit", "StressedInputSpec", "c2m_catalog", "c2m_profile",
           "eye_receiver", "eye_limits", "eye_limit", "pcb_model", "host_channel_length_mm", "stressed_input_spec", "loss_case_length_mm",
           "TransitionTimeLimit", "output_transition_time", "TerminationMismatchSpec", "termination_mismatch_spec", "VoltageToleranceSpec",
           "voltage_tolerance_spec", "generator_equalizations"]

#: the two sides of a chip-to-module interface
SIDES = ("host", "module")
#: the test points of the eye opening measurement (Table 120G-11)
EYE_TEST_POINTS = ("TP1a", "TP4 near-end", "TP4 far-end")
#: the module's output modes (120G.3.2.1)
MODES = ("short", "long")
#: the reference host channel's two ends (Table 120G-5)
ENDS = ("near-end", "far-end")


@dataclass(frozen=True)
class C2mEntry:
    """One profile of the catalog."""

    name: str
    title: str
    document: str
    clause: str
    side: str
    interfaces: tuple[str, ...]
    status: str


@dataclass(frozen=True)
class EyeLimit:
    """An eye limit (:func:`eye_limits`): at ``test_point``, ``eye_height_min_v`` and ``vec_max_db``, by ``subclause``, ``source``."""

    test_point: str
    eye_height_min_v: float
    vec_max_db: float
    subclause: str
    source: str


@dataclass(frozen=True)
class StressedInputSpec:
    """A side's stressed input calibration and test (:func:`stressed_input_spec`), in SI units.

    ``side``; ``calibrated_at``, ``applied_at``; ``eye_test_points``: where the eye is calibrated (the host: TP4 far-end, with
    TP4 near-end verified; the module: TP1a); ``transition_time_s`` (the pattern generator's, no equalization);
    ``jtol_cases`` (the profile of Table 162-17) and ``calibration_case``; ``eye_height_target_v``, ``vec_min_db``, ``vec_max_db``;
    ``near_end_vec_max_db``, ``near_end_eye_height_min_v`` (the host's near-end check; None for the module);
    ``crosstalk_pp_v``; ``crosstalk_transition_time_s`` (by mode for the host, one value for the module);
    ``input_tolerance_pp_v`` (the voltage at the calibration point may not exceed it; by mode for the host);
    ``initial_jitter`` (J_RMS, J4u, EOJ of Table 120F-1, UI); ``loss_cases`` (the module's ``low-loss`` and ``high-loss``, each
    with its channel and its gain-sum limit; the host's single case ``far-end``); ``ber_max``; ``source``; ``value`` (the raw data).
    """

    side: str
    calibrated_at: str
    applied_at: str
    eye_test_points: tuple
    transition_time_s: float
    jtol_cases: str
    calibration_case: str
    eye_height_target_v: float
    vec_min_db: float
    vec_max_db: float
    near_end_vec_max_db: float | None
    near_end_eye_height_min_v: float | None
    crosstalk_pp_v: float
    crosstalk_transition_time_s: Mapping | float
    input_tolerance_pp_v: Mapping | float
    initial_jitter: Mapping
    loss_cases: Mapping
    ber_max: float
    source: str
    value: Mapping


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", "c2m.json").read_text(encoding="utf-8")
    return json.loads(text)


def _freeze(v):
    if isinstance(v, list):
        return tuple(_freeze(x) for x in v)
    if isinstance(v, dict):
        return {k: _freeze(x) for k, x in v.items()}
    return v


def c2m_catalog() -> dict[str, C2mEntry]:
    """Every chip-to-module profile, by name.

    Examples
    --------
    >>> c = c2m_catalog()
    >>> sorted(c), c["802.3ck-2022-120G-C2M-module"].side
    (['802.3ck-2022-120G-C2M-host', '802.3ck-2022-120G-C2M-module'], 'module')
    """
    return {p["name"]: C2mEntry(p["name"], p["title"], p["document"], p["clause"], p["side"], tuple(p["interfaces"]), p["status"])
            for p in _data()["profiles"]}


def c2m_profile(name: str) -> Profile:
    """The profile ``name``: a standard profile whose parameters carry Annex 120G's values and their sources.

    Raises
    ------
    KeyError
        An unknown name, listing the known ones.

    Examples
    --------
    >>> p = c2m_profile("802.3ck-2022-120G-C2M-host")
    >>> p.value("side"), p.value("output_test_point"), p.value("eye_limits")["TP1a"]["eye_height_min_mv"]
    ('host', 'TP1a', 10.0)
    """
    entries = {p["name"]: p for p in _data()["profiles"]}
    if name not in entries:
        raise KeyError(f"no chip-to-module profile {name!r}; the catalog has {sorted(entries)}")
    e = entries[name]
    params: dict[str, Parameter] = {k: Parameter(k, _freeze(v["value"]), v.get("unit", ""), v["source"]) for k, v in e["values"].items()}
    where = f"{e['document']} Annex {e['clause']}"
    for k in ("document", "clause", "status", "side"):
        params[k] = Parameter(k, e[k], "", where)
    params["interfaces"] = Parameter("interfaces", tuple(e["interfaces"]), "", where)
    params["standard"] = Parameter("standard", where, "", where)
    return Profile(name, "standard", params)


def _profile(profile) -> Profile:
    p = c2m_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "eye_receiver" not in p.parameters or "side" not in p.parameters:
        raise ProfileConflict("give a chip-to-module profile (linkelf.profiles.c2m) or its name")
    return p


def eye_limits(profile) -> dict[str, EyeLimit]:
    """The eye limits at the side's output, by test point (``"TP1a"`` for the host; ``"TP4 near-end"`` and ``"TP4 far-end"`` for
    the module, in each mode).

    Examples
    --------
    >>> lim = eye_limits("802.3ck-2022-120G-C2M-module")
    >>> sorted(lim), lim["TP4 far-end"].eye_height_min_v, lim["TP4 far-end"].vec_max_db
    (['TP4 far-end', 'TP4 near-end'], 0.015, 12.0)
    """
    p = _profile(profile)
    return {tp: EyeLimit(tp, float(v["eye_height_min_mv"]) * 1e-3, float(v["vec_max_db"]), v["subclause"], v["source"])
            for tp, v in p.value("eye_limits").items()}


def eye_limit(profile, test_point: str) -> EyeLimit:
    """The eye limit at one of the side's output test points.

    Raises
    ------
    ProfileConflict
        A test point that is not the side's output (a host's TP4 asked of a host profile, a module's TP1a of a module profile).
    """
    p = _profile(profile)
    lim = eye_limits(p)
    if test_point not in lim:
        raise ProfileConflict(f"{p.name} ({p.value('side')}) judges its output's eye at {sorted(lim)}, not at {test_point!r}")
    return lim[test_point]


def eye_receiver(profile, test_point: str, *, eye_height_min_v=None, gain_sum_max_db=None, probability=None) -> EyeReceiver:
    """The reference receiver of 120G.5.2 at a test point (Table 120G-11), with the eye height its combination is chosen against.

    Parameters
    ----------
    profile : Profile or str
    test_point : str
        One of :data:`EYE_TEST_POINTS`.
    eye_height_min_v : float, optional
        The interface's eye height (min) the rule of 120G.5.2 chooses against; default the profile's limit at that test point (a
        test point the side does not judge needs it given: a stressed input calibration's target).
    gain_sum_max_db : float, optional
        Keep only the combinations with g_DC + g_DC2 at most this (the module's high-loss calibration, 120G.3.4.3.2 g)).
    probability : float, optional
        The probability the eye is read at; default the profile's (LinkElf's reading, 1e-5).

    Raises
    ------
    ProfileConflict
        An unknown test point; no eye height (min) for it.

    Examples
    --------
    >>> rx = eye_receiver("802.3ck-2022-120G-C2M-host", "TP1a")
    >>> len(rx.gains), rx.gains[0], rx.eye_height_min_v, rx.n_b, round(rx.f_r_hz / 1e9, 6), round(rx.eta0_v2_per_hz, 20)
    (54, (-2.0, 0.0), 0.01, 4, 39.84375, 4.1e-17)
    >>> len(eye_receiver("802.3ck-2022-120G-C2M-module", "TP4 near-end").gains)
    25
    """
    p = _profile(profile)
    if test_point not in EYE_TEST_POINTS:
        raise ProfileConflict(f"the eye opening is measured at {EYE_TEST_POINTS}, not at {test_point!r}")
    r = p.value("eye_receiver")
    fb = float(p.value("baud_gbd")) * 1e9
    g = r["gains"][test_point]
    gains = gain_combinations(tuple(g["g_dc2"]), [dict(x) for x in g["g_dc_rows"]])
    if gain_sum_max_db is not None:
        gains = limit_gain_sum(gains, gain_sum_max_db)
        if not gains:
            raise ProfileConflict(f"no combination at {test_point} has g_DC + g_DC2 at most {gain_sum_max_db} dB")
    if eye_height_min_v is None:
        lim = eye_limits(p)
        if test_point not in lim:
            raise ProfileConflict(f"{p.name} states no eye height (min) at {test_point}: give eye_height_min_v")
        eye_height_min_v = lim[test_point].eye_height_min_v
    f_lf = float(r["f_lf_baud"]) * fb
    ctf = ContinuousTimeFilter(float(r["f_z_ghz"]) * 1e9, f_lf, float(r["f_p1_ghz"]) * 1e9, float(r["f_p2_ghz"]) * 1e9, f_lf,
                               tuple(sorted({a for a, _ in gains})), tuple(sorted({b for _, b in gains})))
    return EyeReceiver(fb, float(r["f_r_baud"]) * fb, ctf, gains, int(r["n_b"]), tuple(float(x) for x in r["b_max"]),
                       tuple(float(x) for x in r["b_min"]), float(r["eta0_v2_per_ghz"]) * 1e-9, int(r["fit_np"]), int(r["fit_dp"]),
                       int(r["min_samples_per_ui"]), float(r["cru_corner_mhz"]) * 1e6, float(r["sigma_r_ui"]), float(r["window_ui"]),
                       float(r["probability"] if probability is None else probability), float(eye_height_min_v), test_point)


def pcb_model(profile) -> Mapping:
    """The PCB model of the reference host channel (Table 162-21: gamma_0, a_1, a_2, tau, Z_c, R_0)."""
    return dict(_profile(profile).value("reference_host_channel")["pcb"])


def host_channel_length_mm(profile, mode: str, end: str) -> float:
    """z_p of the reference host channel for a mode and an end (Table 120G-5).

    Examples
    --------
    >>> host_channel_length_mm("802.3ck-2022-120G-C2M-module", "long", "far-end")
    244.7
    """
    if mode not in MODES:
        raise ProfileConflict(f"a mode is one of {MODES}, not {mode!r}")
    if end not in ENDS:
        raise ProfileConflict(f"an end is one of {ENDS}, not {end!r}")
    return float(_profile(profile).value("reference_host_channel")["lengths_mm"][mode][end])


def _pcb_loss_db(pcb: Mapping, length_mm: float, f_ghz: float) -> float:
    """The PCB line's insertion loss (Equations (93A-13), (93A-14): the attenuation constant gamma_0 + a_1 sqrt(f) + a_2 f per mm,
    f in GHz) over ``length_mm``, in dB, with no reflection (a matched line)."""
    alpha = float(pcb["gamma0_per_mm"]) + float(pcb["a1_sqrt_ns_per_mm"]) * math.sqrt(f_ghz) + float(pcb["a2_ns_per_mm"]) * f_ghz
    return 20.0 * math.log10(math.e) * alpha * float(length_mm)


def loss_case_length_mm(profile, case: str, *, rule: str | None = None) -> float | None:
    """The length of the module's stressed input test channel (120G.3.4.3.2 f)): None for the low-loss case; for the high-loss case
    the PCB line whose loss at 26.56 GHz is the target's (``"target_il"``, the default: Equation (120G-3)'s 18.2 dB) or the
    attenuator's own 296 mm (``"attenuator"``).

    Examples
    --------
    >>> round(loss_case_length_mm("802.3ck-2022-120G-C2M-module", "high-loss"), 1)
    463.9
    >>> loss_case_length_mm("802.3ck-2022-120G-C2M-module", "high-loss", rule="attenuator"), loss_case_length_mm(
    ...     "802.3ck-2022-120G-C2M-module", "low-loss")
    (296.0, None)
    """
    spec = stressed_input_spec(profile)
    if case not in spec.loss_cases:
        raise ProfileConflict(f"{spec.side}: the stressed input's cases are {sorted(spec.loss_cases)}, not {case!r}")
    ch = spec.loss_cases[case]["channel"]
    if ch is None:
        return None
    rule = ch["length_rule"] if rule is None else rule
    if rule == "attenuator":
        return float(ch["attenuator_length_mm"])
    if rule != "target_il":
        raise ProfileConflict(f"a length rule is 'target_il' or 'attenuator', not {rule!r}")
    t = spec.loss_cases[case]["target_il"]
    per_mm = _pcb_loss_db(ch["pcb"], 1.0, float(t["f_ghz_at"]))
    return float(t["db_at"]) / per_mm


def stressed_input_spec(profile) -> StressedInputSpec:
    """A side's stressed input calibration and test (Tables 120G-8 and 120G-10).

    Examples
    --------
    >>> h = stressed_input_spec("802.3ck-2022-120G-C2M-host")
    >>> h.calibrated_at, h.eye_test_points, h.eye_height_target_v, h.crosstalk_transition_time_s["long"], h.input_tolerance_pp_v
    ('TP4', ('TP4 far-end', 'TP4 near-end'), 0.015, 1.5e-11, {'short': 0.6, 'long': 0.845})
    >>> m = stressed_input_spec("802.3ck-2022-120G-C2M-module")
    >>> m.calibrated_at, m.eye_test_points, m.eye_height_target_v, sorted(m.loss_cases), m.input_tolerance_pp_v
    ('TP1a', ('TP1a',), 0.01, ['high-loss', 'low-loss'], 0.75)
    """
    p = _profile(profile)
    v = p.value("stressed_input")
    side = str(p.value("side"))
    tol = p.value("input_voltage_tolerance")["pp_min_mv"]
    tol_v = {k: float(x) * 1e-3 for k, x in tol.items()} if isinstance(tol, Mapping) else float(tol) * 1e-3
    xt = v["crosstalk_transition_time_ps"]
    xt_s = {k: float(x) * 1e-12 for k, x in xt.items()} if isinstance(xt, Mapping) else float(xt) * 1e-12
    if side == "host":
        points = (v["far_end"], v["near_end"])
        cases = {"far-end": {"channel": "reference host channel, the requested mode's far end", "gain_sum_max_db": None}}
        ne_vec, ne_eh = float(v["near_end_vec_max_db"]), float(v["near_end_eye_height_min_mv"]) * 1e-3
    else:
        points = (v["test_point_gains"],)
        cases = dict(v["loss_cases"])
        ne_vec = ne_eh = None
    return StressedInputSpec(side, v["calibrated_at"], v["applied_at"], points, float(v["pattern_generator_transition_time_ps"]) * 1e-12,
                             v["jtol_cases"], v["calibration_case"], float(v["eye_height_target_mv"]) * 1e-3, float(v["vec_min_db"]),
                             float(v["vec_max_db"]), ne_vec, ne_eh, float(v["crosstalk_pp_mv"]) * 1e-3, xt_s, tol_v,
                             dict(v["initial_jitter"]), cases, float(p.value("ber_max")), p.parameters["stressed_input"].source, v)


@dataclass(frozen=True)
class TransitionTimeLimit:
    """A side's output transition time (:func:`output_transition_time`): ``min_s`` (the minimum at ``mode``), ``mode`` (the host's
    requested mode; None for the module, whose minimum is one in either mode), ``observation_bw_hz`` (120G.3.1.4's fourth-order
    Bessel-Thomson response), ``fractions`` (0.2, 0.8), ``edge_reference`` (the profile's reading), ``source``."""

    min_s: float
    mode: str | None
    observation_bw_hz: float
    fractions: tuple
    edge_reference: str
    source: str


def output_transition_time(profile, mode: str | None = None) -> TransitionTimeLimit:
    """The output transition time's minimum (Tables 120G-1 and 120G-3, 120G.3.1.4 by 802.3-2022 120E.3.1.5).

    Parameters
    ----------
    mode : {"short", "long"}, optional
        The host's: the mode it requests (Table 120G-1, footnote b); needed for a host. The module's minimum is one; a mode given
        for it is kept (its output is measured in each mode) and does not change the limit.

    Raises
    ------
    ProfileConflict
        A host without a mode; an unknown mode.

    Examples
    --------
    >>> [output_transition_time("802.3ck-2022-120G-C2M-host", m).min_s for m in MODES]
    [1e-11, 1.5e-11]
    >>> output_transition_time("802.3ck-2022-120G-C2M-module", "long").min_s, output_transition_time("802.3ck-2022-120G-C2M-module").mode
    (8.5e-12, None)
    """
    p = _profile(profile)
    v = p.value("output_transition_time")
    if mode is not None and mode not in MODES:
        raise ProfileConflict(f"a mode is one of {MODES}, not {mode!r}")
    lim = v["min_ps"]
    if isinstance(lim, Mapping):
        if mode is None:
            raise ProfileConflict(f"{p.name}: the host's output transition time depends on the mode it requests, one of {MODES}")
        value = float(lim[mode])
    else:
        value = float(lim)
    return TransitionTimeLimit(value * 1e-12, mode, float(p.value("observation_bw_ghz")) * 1e9, tuple(float(x) for x in v["fractions"]),
                               str(v["edge_reference"]), p.parameters["output_transition_time"].source)


@dataclass(frozen=True)
class TerminationMismatchSpec:
    """A side's termination mismatch (:func:`termination_mismatch_spec`): ``max_pct``, ``port_ohm``, ``points`` (by device, the
    test point), ``source``."""

    max_pct: float
    port_ohm: float
    points: Mapping
    source: str


def termination_mismatch_spec(profile) -> TerminationMismatchSpec:
    """The differential termination mismatch's maximum (Tables 120G-1, 120G-3, 120G-7, 120G-9; 120G.3.1.3 by 802.3-2022 86A.5.3.2).

    Examples
    --------
    >>> t = termination_mismatch_spec("802.3ck-2022-120G-C2M-module")
    >>> t.max_pct, t.port_ohm, dict(t.points)
    (10.0, 100.0, {'transmitter': 'TP4', 'receiver': 'TP1'})
    """
    p = _profile(profile)
    v = p.value("termination_mismatch")
    return TerminationMismatchSpec(float(v["max_pct"]), float(v["port_ohm"]), dict(v["points"]), p.parameters["termination_mismatch"].source)


@dataclass(frozen=True)
class VoltageToleranceSpec:
    """A side's input voltage tolerance test (:func:`voltage_tolerance_spec`), LinkElf's reading of a requirement with no stated
    procedure: ``pp_v`` (the tolerance at ``mode``), ``mode``, ``test_point``, ``pattern_levels`` (the pattern the level is set on),
    ``pattern`` (the test's), ``level_tolerance`` (how close the level set comes, a fraction), ``rj_ui`` (the generator's random
    jitter), ``equalization``, ``confidence``, ``rates``, ``ber_max``, ``source`` (the procedure's reading), ``limit_source``."""

    pp_v: float
    mode: str | None
    test_point: str
    pattern_levels: str
    pattern: str
    level_tolerance: float
    rj_ui: float
    equalization: str
    confidence: float
    rates: str
    ber_max: float
    source: str
    limit_source: str


def voltage_tolerance_spec(profile, mode: str | None = None) -> VoltageToleranceSpec:
    """The input voltage tolerance (Tables 120G-7 and 120G-9) and the test LinkElf runs for it (the profile's
    ``voltage_tolerance_test``, by 802.3ck-2022 162.9.5.2's procedure: neither 120G nor 120E states one).

    Raises
    ------
    ProfileConflict
        A host without a mode (its tolerance is by mode), a mode for the module, an unknown mode.

    Examples
    --------
    >>> h = voltage_tolerance_spec("802.3ck-2022-120G-C2M-host", "long")
    >>> h.pp_v, h.test_point, h.pattern, h.rj_ui
    (0.845, 'TP4', 'PRBS31Q', 0.023)
    >>> voltage_tolerance_spec("802.3ck-2022-120G-C2M-module").pp_v
    0.75
    """
    p = _profile(profile)
    spec = stressed_input_spec(p)
    tol = spec.input_tolerance_pp_v
    if mode is not None and mode not in MODES:
        raise ProfileConflict(f"a mode is one of {MODES}, not {mode!r}")
    if isinstance(tol, Mapping):
        if mode is None:
            raise ProfileConflict(f"{p.name}: the host input's voltage tolerance is by the mode it requests, one of {MODES}")
        pp = float(tol[mode])
    else:
        if mode is not None:
            raise ProfileConflict(f"{p.name}: the module input's voltage tolerance has no mode")
        pp = float(tol)
    v = p.value("voltage_tolerance_test")
    rj = float(spec.initial_jitter["jrms_ui"]) if v["rj"] == "initial_jitter" else float(v["rj"])
    return VoltageToleranceSpec(pp, mode, str(v["test_point"]), str(v["pattern_levels"]), str(v["pattern"]), float(v["level_tolerance"]),
                                rj, str(v["equalization"]), float(v["confidence"]), str(v["rates"]), float(p.value("ber_max")),
                                p.parameters["voltage_tolerance_test"].source, p.parameters["input_voltage_tolerance"].source)


def generator_equalizations(profile) -> dict[str, tuple[float, ...]]:
    """The stressed input generator's output equalizations the calibration searches by default: the five-tap model of
    Figure 120F-3, whose coefficients 120G.3.3.5.1 leaves free, at LinkElf's points (the profile's ``generator_equalizations``), by
    label, taps from the first precursor on.

    Examples
    --------
    >>> eq = generator_equalizations("802.3ck-2022-120G-C2M-host")
    >>> list(eq)[:3], eq["pre-shoot 0.05, post +0.1"]
    (['no equalization', 'de-emphasis 0.1', 'pre-shoot 0.1'], (-0.05, 0.85, 0.1))
    """
    return {str(k): tuple(float(x) for x in v) for k, v in _profile(profile).value("generator_equalizations").items()}
