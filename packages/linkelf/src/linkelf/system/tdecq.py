"""TDECQ as a system measurement: a transmitter's link through a profile's compliance channel and reference receiver, run on
the time-domain engine and scored by the reference equalizer.

A builder of the system catalog. From a transmitter's link, whose last block gives an optical field, and a TDECQ
profile (:mod:`linkelf.profiles.tdecq`), :func:`reference_receiver` builds the link of one capture, from blocks:

.. code-block:: text

    transmitter -> Reflections (return loss)  -> SingleModeFiber (a dispersion corner) -> PmFiber (the mean DGD)
                -> Photodetector -> Tia (flat, 1 V/A) -> RationalFilter (Bessel-Thomson) -> NoiseAdder (trial noise, bypassed)

- the compliance channel of the clause (IEEE 802.3-2022 121.8.5.2 and its followers, P802.3dj D3.3 180.9.6.2): the return
  loss at TP2 with the copy's polarization aligned, the greatest beat, as a :class:`~linkelf.blocks.optical.Reflections` pair
  with the transmitter's reflectance; the test fiber at the profile's minimum or maximum dispersion for the lane's
  wavelength (:func:`~linkelf.profiles.tdecq.dispersion_ps_per_nm`), with no loss; its mean DGD at the bound, the power split
  between the axes;
- the O/E and the oscilloscope: a photodetector of 1 A/W and a flat transimpedance of 1 ohm, so the capture is in W of optical
  power, then the fourth-order Bessel-Thomson response at the profile's bandwidth (121.8.5.1, 180.9.2);
- the trial noise, declared by a :class:`~linkelf.blocks.noise.NoiseAdder` and bypassed in the run: the scoring solves its
  sigma analytically (121.8.5.3, 180.9.6.4), and :meth:`TdecqRun.at_noise` gives the link with it at the solved sigma;
- a demultiplexing filter, for the WDM clauses, ideal in the lane's band (one lane is modelled).

:func:`run_tdecq` runs one link per test-fiber corner and one without the test fiber (TECQ, 140.7.6, 180.9.7, also where the
outer OMA, the extinction ratio and the power excursion are read), each for whole periods of the profile's pattern after the link
settles; cuts
the capture (:func:`~linkelf.engines.timedomain.solvers.capture_from_run`); reads it on the clock recovered at the profile's
corner (:func:`~linkelf.core.analysis.optical.tdecq.recover_clock`); and scores the captures with the profile's
:class:`~linkelf.engines.timedomain.objective.Tdecq`, whose reference equalizer is the solver the profile names
(``SOLVERS.make("reference_equalizer", ...)``). For a profile whose clause bounds them (a ``hit_ratio`` among its
values: IEEE 802.3-2022 140.7.7 and 140.7.8, 151.8.7 and 151.8.8; P802.3dj D3.3 180.9.9, 180.9.10 and their followers), the same
captures also give the transmitter's overshoot, undershoot and power excursion, with no equalizer, as checks of the report
(:mod:`linkelf.core.analysis.optical.excursion`). :func:`score_captures` scores captures given (a measured waveform) with the same
objective. The transmitter functional test of P802.3dj D3.3 180.9.8 runs a functional receiver, not the reference receiver: its
builder is :mod:`linkelf.system.functional_test`.

The profile's values become numbers here, and only here: the objective and the solver hold no profile.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks.analog import Tia
from linkelf.blocks.link import Link, LinkError
from linkelf.blocks.linear import RationalFilter
from linkelf.blocks.network import touchstone_checks
from linkelf.blocks.noise import NoiseAdder
from linkelf.blocks.optical import PmFiber, Photodetector, ReflectionPair, Reflections, SingleModeFiber
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.operators.filters import bessel_thomson_zpk, zpk_response
from linkelf.core.signal.dsp.taps import MainTapRule, RatioTapRule
from linkelf.core.types import NoiseSource, Stimulus
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.engines.base import SOLVERS, Result, Solvers, check_solver_inputs
from linkelf.engines.timedomain.objective import TECQ, Limit, Tdecq, TdecqReport
from linkelf.engines.timedomain.solvers import ROLE, capture_from_run
from linkelf.engines.timedomain.symbols import pattern_period
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.tdecq import dispersion_ps_per_nm, lane_of, tdecq_profile
from linkelf.system.config import ConfiguredLink, configure

__all__ = ["RECEIVER_BLOCKS", "TdecqRun", "tdecq_method", "tap_rule", "reference_equalizer", "tdecq_limits", "tdecq_objective",
           "test_fiber_dispersion", "reference_receiver", "run_tdecq", "score_captures"]

#: the blocks the builder adds after the transmitter, in order (a corner's link holds them all; TECQ's has no test fiber or DGD)
RECEIVER_BLOCKS = ("ref_orl", "ref_fiber", "ref_dgd", "ref_pd", "ref_oe", "ref_bt4", "ref_noise")

#: 3 dB frequency of the fourth-order Bessel-Thomson prototype 105 / theta_4(s), rad/s
_BT4_3DB = 2.1139176749042154

#: the choices this builder implements, by parameter (anything else in a profile is refused)
_IMPLEMENTED = {"oma_runs": ("all",), "precursor_rule": ("best_sinr",), "b1_reference": ("cursor_gain",),
                "clock_recovery": ("first_order", "none"), "demux_filter_model": ("ideal",), "channel_insertion_loss": ("minimum",),
                "power_excursion_capture": ("tecq", "all")}
#: which OMA each family's measurement puts in TDECQ's equation and sets the thresholds from (core.analysis.optical.tdecq)
_OMA = {"histogram": ("equalized", "equalized"), "mmse": ("outer", "equalized")}


def _profile(profile) -> Profile:
    p = tdecq_profile(profile) if isinstance(profile, str) else profile
    if not isinstance(p, Profile) or "family" not in p.parameters:
        raise ProfileConflict("give a TDECQ profile (linkelf.profiles.tdecq.tdecq_profile) or its name")
    return p


def _check_choices(p: Profile) -> None:
    for name, allowed in _IMPLEMENTED.items():
        if name in p.parameters and p.value(name) not in allowed:
            raise ProfileConflict(f"{p.name}: {name} = {p.value(name)!r} is not built; this builder does {allowed}")
    family = p.value("family")
    if family not in _OMA:
        raise ProfileConflict(f"{p.name}: family must be 'histogram' or 'mmse', not {family!r}")
    said = (p.value("oma_tdecq"), p.value("oma_thresholds"))
    if said != _OMA[family]:
        raise ProfileConflict(f"{p.name}: the profile puts the {said[0]} OMA in TDECQ's equation and sets the thresholds from the {said[1]} "
                              f"OMA; the {family} family's measurement uses {_OMA[family][0]} and {_OMA[family][1]}")


def tap_rule(profile) -> MainTapRule | RatioTapRule:
    """The reference equalizer's taps and limits a profile states (IEEE 802.3-2022 121.8.5.4; P802.3dj D3.3 Table 180-16).

    Examples
    --------
    >>> tap_rule("802.3-2022-140-100GBASE-DR")
    MainTapRule(n_taps=5, main_positions=(0, 1, 2), main_min=0.8, n_dfe=0)
    >>> r = tap_rule("P802.3dj-D3.3-180-DR1")
    >>> r.n_taps, r.main_positions, r.main_min, r.b1_max, r.ratio_beyond
    (15, (0, 1, 2, 3), 0.9, 0.33, (-0.1, 0.1))
    """
    p = _profile(profile)
    n, n_dfe = int(p.value("eq_ffe_taps")), int(p.value("eq_dfe_taps"))
    if p.value("family") == "histogram":
        if n_dfe:
            raise ProfileConflict(f"{p.name}: the histogram family's reference equalizer is feed-forward only")
        mains = tuple(int(t) - 1 for t in p.value("eq_main_taps"))          # the clause numbers taps from 1
        if not mains or min(mains) < 0 or max(mains) >= n:
            raise ProfileConflict(f"{p.name}: eq_main_taps must name taps 1 to {n}")
        return MainTapRule(n_taps=n, main_positions=mains, main_min=float(p.value("eq_main_min")))
    if n_dfe != 1:
        raise ProfileConflict(f"{p.name}: the MMSE family's reference equalizer has one feedback tap, not {n_dfe}")
    lo, hi = (int(x) for x in p.value("eq_precursors"))
    rows = tuple((int(i), float(a), float(b)) for i, a, b in p.value("eq_ratio_limits"))
    start, b_lo, b_hi = p.value("eq_ratio_beyond")
    if int(start) != max(i for i, _, _ in rows) + 1:
        raise ProfileConflict(f"{p.name}: eq_ratio_beyond must start after the last listed position ({max(i for i, _, _ in rows)})")
    b1_lo, b1_hi = (float(x) for x in p.value("eq_b1_range"))
    return RatioTapRule(n_taps=n, main_positions=tuple(range(lo, hi + 1)), ratio_limits=rows, ratio_beyond=(float(b_lo), float(b_hi)),
                        main_min=float(p.value("eq_main_min")), main_max=float(p.value("eq_main_max")),
                        prepost_max=float(p.value("eq_prepost_max")), b1_min=b1_lo, b1_max=b1_hi)


def tdecq_method(profile) -> T.TdecqMethod:
    """The measurement's numbers a profile states, as the core takes them (:class:`~linkelf.core.analysis.optical.tdecq.TdecqMethod`).

    The noise spectrum of C_eq and of the MMSE family's trial noise is the Bessel-Thomson response at ``noise_bw_ghz``; the
    instrument's noise ``scope_noise`` is in W, the capture's unit here.

    Examples
    --------
    >>> m = tdecq_method("802.3-2022-140-100GBASE-DR")
    >>> m.family, m.baud_hz, m.receiver_bw_hz, m.target_ser, m.qt, m.threshold_range, m.window_ui, m.window_shift_ui
    ('histogram', 53125000000.0, 26562500000.0, 0.00048, 3.414, 0.01, 0.04, 0.05)
    """
    p = _profile(profile)
    _check_choices(p)
    family = p.value("family")
    extra = {"phase_step": int(p.value("phase_step"))} if family == "mmse" else {}
    return T.TdecqMethod(family=family, baud_hz=float(p.value("baud_gbd")) * 1e9, receiver_bw_hz=float(p.value("noise_bw_ghz")) * 1e9,
                         target_ser=float(p.value("target_ser")), tap_rule=tap_rule(p), threshold_range=float(p.value("threshold_range")),
                         qt=float(p.value("qt")), window_ui=float(p.value("window_width_ui")),
                         window_spacing_ui=float(p.value("window_spacing_ui")), window_shift_ui=float(p.value("window_shift_ui")),
                         scope_noise=float(p.value("scope_noise")), bin_fraction=float(p.value("bin_fraction")), **extra)


def reference_equalizer(profile):
    """The solver a profile names for the reference equalizer, with its options.

    Examples
    --------
    >>> s = reference_equalizer("802.3-2022-140-100GBASE-DR")
    >>> s.name, s.takes, s.options["algorithm"], s.options["on_fail"], s.options["polish"]
    ('min_tdecq', 'capture', 'nelder-mead', 'warn', 1)
    """
    p = _profile(profile)
    spec = p.value("reference_equalizer")
    name, options = spec["name"], dict(spec.get("options", {}))
    if name not in SOLVERS.names(ROLE):
        raise ProfileConflict(f"{p.name}: no reference equalizer {name!r}; registered: {SOLVERS.names(ROLE)}")
    return SOLVERS.make(ROLE, name, **options)


def tdecq_limits(profile) -> tuple[Limit, ...]:
    """The rows of a profile's transmit table that a TDECQ run checks, as :class:`~linkelf.engines.timedomain.objective.Limit`.

    Examples
    --------
    >>> [(x.quantity, x.bound, x.value) for x in tdecq_limits("802.3-2022-140-100GBASE-DR")][:2]
    [('tdecq_db', 'max', 3.4), ('tdecq_less_ceq_db', 'max', 3.4)]
    """
    p = _profile(profile)
    out = []
    for row in p.value("limits"):
        r = dict(row)
        when = r.get("when")
        out.append(Limit(r["quantity"], r["bound"], float(r["value"]), plus=r.get("plus"),
                         when=None if when is None else tuple(when), source=r.get("source", "")))
    return tuple(out)


def tdecq_objective(profile) -> Tdecq:
    """The scoring rule a profile states: :class:`~linkelf.engines.timedomain.objective.Tdecq` with its method, reference
    equalizer and limits, and, when the profile's clause bounds them (a ``hit_ratio`` among its values), the hit ratio of
    overshoot, undershoot and the power excursion and the capture the excursion is read on.

    Examples
    --------
    >>> tdecq_objective("P802.3dj-D3.3-180-DR1").hit_ratio, tdecq_objective("802.3-2022-140-100GBASE-DR").hit_ratio is None
    (0.0001, True)
    """
    p = _profile(profile)
    extra = {}
    if "hit_ratio" in p.parameters:
        extra = {"hit_ratio": float(p.value("hit_ratio")), "excursion_capture": str(p.value("power_excursion_capture"))}
    return Tdecq(tdecq_method(p), reference_equalizer(p), limits=tdecq_limits(p), **extra)


def test_fiber_dispersion(profile, wavelength_nm: float) -> tuple[dict, int]:
    """The test fiber's total dispersion at the transmitter's wavelength, per corner, and the lane it falls in.

    Returns
    -------
    dict
        ``{"min": ps/nm, "max": ps/nm}``.
    int
        The lane.

    Examples
    --------
    >>> d, lane = test_fiber_dispersion("802.3-2022-140-100GBASE-DR", 1311.0)
    >>> round(d["min"], 4), round(d["max"], 4), lane
    (-0.6136, 0.5051, 0)
    """
    p = _profile(profile)
    lane = lane_of(wavelength_nm, p.value("lane_wavelengths_nm"))
    return ({"min": dispersion_ps_per_nm(p.value("dispersion_min"), wavelength_nm, lane),
             "max": dispersion_ps_per_nm(p.value("dispersion_max"), wavelength_nm, lane)}, lane)


test_fiber_dispersion.__test__ = False      # not a pytest test, whatever its name


def _wavelength(tx: Link) -> float:
    """The transmitter's carrier wavelength: its one source of light."""
    found = {float(b.wavelength_nm) for b in tx.blocks.values() if hasattr(b, "carrier_hz") and getattr(b, "wavelength_nm", None)}
    if len(found) != 1:
        raise LinkError(f"the transmitter has {len(found)} wavelengths ({sorted(found)}): give wavelength_nm")
    return found.pop()


def _trial_noise(name, timebase, bw_hz) -> NoiseAdder:
    """The trial noise's adder: declared with the shape of white noise through the Bessel-Thomson response at ``bw_hz`` and no power
    (the scoring solves its sigma), bypassed."""
    f = np.linspace(0.0, 0.5 / timebase.dt_s, 1025)
    shape = np.abs(zpk_response(f, bessel_thomson_zpk(bw_hz / _BT4_3DB, 4))) ** 2
    src = NoiseSource.voltage("tdecq.sigma_g", f_hz=f, psd_v2_per_hz=0.0 * shape)
    return NoiseAdder(name, (src,), timebase, kind="waveform", bypass=True)


def reference_receiver(tx: Link, profile, *, corner: str | None, wavelength_nm: float | None = None) -> Link:
    """The link of one capture: the transmitter, the compliance channel at a corner, and the reference receiver, from blocks.

    Parameters
    ----------
    tx : Link
        The transmitter, its through path ending in an optical field (an :class:`~linkelf.blocks.optical.Eml`, a
        :class:`~linkelf.blocks.optical.MachZehnder` fed by a laser).
    profile : Profile or str
        A TDECQ profile (:mod:`linkelf.profiles.tdecq`), or its name.
    corner : {"min", "max"} or None
        The test fiber's dispersion corner; None: no test fiber and no DGD, the link of TECQ.
    wavelength_nm : float, optional
        The carrier's wavelength; default the transmitter's laser's.

    Returns
    -------
    Link
        The transmitter's blocks and paths, and :data:`RECEIVER_BLOCKS` after its last block (``ref_orl`` only with a return
        loss, ``ref_fiber`` and ``ref_dgd`` only at a corner, ``ref_dgd`` only with a DGD: a design profile that sets
        ``channel_orl_db`` or ``channel_max_mean_dgd_ps`` to None leaves them out). Not an edit of the transmitter: a new link.

    Raises
    ------
    LinkError
        A transmitter whose last block gives no field, that holds a block of a receiver block's name, or that has no one
        wavelength.
    ProfileConflict
        A profile this builder cannot run, or a wavelength in none of its lanes.
    """
    p = _profile(profile)
    _check_choices(p)
    if corner not in ("min", "max", None):
        raise ValueError(f"corner is 'min', 'max' or None, not {corner!r}")
    last = tx.blocks[tx.through[-1]]
    if last.output_domain != "field":
        raise LinkError(f"the transmitter's last block {tx.through[-1]!r} gives {last.output_domain}: a TDECQ run takes an optical field")
    taken = set(RECEIVER_BLOCKS) & set(tx.blocks)
    if taken:
        raise LinkError(f"the transmitter holds blocks named as the reference receiver's: {sorted(taken)}")
    tb = next(b.timebase for b in tx.blocks.values() if getattr(b, "timebase", None) is not None)
    lam = _wavelength(tx) if wavelength_nm is None else float(wavelength_nm)
    blocks = _channel(p, tb, lam, corner)
    blocks += [Photodetector("ref_pd", tb, responsivity_a_per_w=1.0, shot_noise=False),
               Tia("ref_oe", tb, z_t_ohm=1.0),
               RationalFilter("ref_bt4", bessel_thomson_zpk(float(p.value("receiver_bw_ghz")) * 1e9 / _BT4_3DB, 4), tb),
               _trial_noise("ref_noise", tb, float(p.value("noise_bw_ghz")) * 1e9)]
    return dataclasses.replace(tx, blocks={**tx.blocks, **{b.name: b for b in blocks}},
                               through=tuple(tx.through) + tuple(b.name for b in blocks),
                               aggressors=list(tx.aggressors), routes=list(tx.routes))


def _channel(p: Profile, tb, lam: float, corner: str | None) -> list:
    """The compliance channel's blocks at a corner (None: no test fiber and no DGD): the return loss, the test fiber, the DGD."""
    try:
        dispersion, _ = test_fiber_dispersion(p, lam)
    except ValueError as e:
        raise ProfileConflict(f"{p.name}: {e}") from None
    blocks = []
    if p.value("channel_orl_db") is not None:                       # None: a design profile leaves the return loss out
        pair = ReflectionPair(-float(p.value("channel_orl_db")), float(p.value("tx_reflectance_max_db")),
                              float(p.value("reflection_spacing_m")), phase_rad=float(p.value("reflection_phase_rad")),
                              polarization_factor=1.0)
        blocks.append(Reflections("ref_orl", tb, pair))
    if corner is not None:
        length = float(p.value("test_fiber_length_m"))
        blocks.append(SingleModeFiber("ref_fiber", tb, length_m=length, attenuation_db_per_km=float(p.value("test_fiber_loss_db_per_km")),
                                      dispersion_ps_per_nm_km=dispersion[corner] / (length / 1e3), slope_ps_per_nm2_km=0.0,
                                      wavelength_nm=lam))
        dgd = float(p.value("channel_max_mean_dgd_ps") or 0.0)
        if dgd > 0:
            blocks.append(PmFiber("ref_dgd", tb, length_m=1.0, differential_delay_ps_per_m=dgd,
                                  launch_angle_deg=float(p.value("dgd_launch_angle_deg"))))
    return blocks


@dataclass(frozen=True)
class TdecqRun(Result):
    """What :func:`run_tdecq` gives: a :class:`~linkelf.engines.base.Result` with the links it ran.

    ``values``: ``tdecq`` (the :class:`~linkelf.engines.timedomain.objective.TdecqReport`), ``captures`` (by name: ``"min"``,
    ``"max"``, ``"tecq"``), ``dispersion_ps_per_nm`` (per corner), ``recovered_clock_ui`` (per capture, the clock recovery's
    time per UI), ``wavelength_nm``, ``lane``, ``pattern`` and ``periods``.

    Attributes
    ----------
    links : mapping of str to ConfiguredLink
        The link of each capture.
    """

    links: Mapping[str, ConfiguredLink] = field(default_factory=dict)

    def at_noise(self, name: str) -> ConfiguredLink:
        """The link of capture ``name`` with its trial-noise adder at the solved sigma_G (Bessel-Thomson coloured, not bypassed): the
        reference receiver at the noise it tolerates at the target error ratio."""
        rep = self.values["tdecq"]
        if name not in self.links or name not in rep.results:
            raise KeyError(f"no capture {name!r}; the run has {sorted(rep.results)}")
        conf = self.links[name]
        adder = conf.link.blocks["ref_noise"]
        f = adder.noise[0].spectrum.f_hz
        shape = np.abs(zpk_response(f, bessel_thomson_zpk(float(self.values["noise_bw_hz"]) / _BT4_3DB, 4))) ** 2
        sigma = float(rep.results[name].sigma_g)
        psd = shape * sigma ** 2 / float(np.trapezoid(shape, f))
        noisy = dataclasses.replace(adder, noise=(NoiseSource.voltage("tdecq.sigma_g", f_hz=f, psd_v2_per_hz=psd),), bypass=False)
        return dataclasses.replace(conf, link=conf.link.replace("ref_noise", noisy))


def _which(p: Profile, tecq) -> bool:
    if tecq is not None:
        return bool(tecq)
    return any(dict(r)["quantity"] in ("tecq_db", "tdecq_minus_tecq_db") or dict(r).get("plus") == "tdecq_or_tecq_db"
               or (dict(r).get("when") or ("",))[0] == "tdecq_or_tecq_db" for r in p.value("limits"))


@runs_already_tracked                     # a clause's stress, already tracked
def run_tdecq(tx: Link, profile, *, tx_profiles=(), engine=None, corners=("min", "max"), tecq: bool | None = None,
              stimulus: Stimulus | None = None, periods: int | None = None, settle_periods: int | None = None, seed: int = 0,
              wavelength_nm: float | None = None) -> TdecqRun:
    """TDECQ of a transmitter against a profile, through the time-domain engine.

    Parameters
    ----------
    tx : Link
        The transmitter (:func:`reference_receiver`).
    profile : Profile or str
        A TDECQ profile, or its name; a design profile applied over it replaces its values, recorded.
    tx_profiles : sequence of Profile, optional
        Configure the links with these (the transmitter's design profile: its levels, its noise).
    engine : TimeDomainEngine, optional
    corners : sequence of {"min", "max"}, default both
        The test fiber's dispersion corners; TDECQ is the largest over them.
    tecq : bool, optional
        Also score the capture without the test fiber (TECQ). Default: when a limit of the profile reads TECQ. That capture is
        run in any case: the outer OMA, the extinction ratio and the average power are read on it (the transmitter's output).
    stimulus : Stimulus, optional
        The pattern; default the profile's (SSPRQ). Another one is recorded as an override and the run makes no compliance claim.
    periods, settle_periods : int, optional
        Whole periods of the pattern captured, and run before; default the profile's choices.
    seed : int, default 0
        The time-domain runs' seed.
    wavelength_nm : float, optional
        As :func:`reference_receiver`'s.

    Returns
    -------
    TdecqRun

    Raises
    ------
    ValueError
        No corner and no TECQ; a corner other than "min" and "max"; a pattern that does not repeat.
    LinkError, ProfileConflict
        As :func:`reference_receiver`.
    """
    from linkelf.engines.timedomain.engine import TimeDomainEngine

    p = _profile(profile)
    engine = TimeDomainEngine() if engine is None else engine
    objective = tdecq_objective(p)
    check_solver_inputs(engine, _solvers_of(objective))
    corners = tuple(corners)
    if any(c not in ("min", "max") for c in corners) or len(set(corners)) != len(corners):
        raise ValueError(f"corners are 'min' and 'max', each once; not {corners}")
    with_tecq = _which(p, tecq)
    if not corners and not with_tecq:
        raise ValueError("nothing to measure: give a corner or ask for TECQ")
    pattern = Stimulus(str(p.value("tdecq_pattern"))) if stimulus is None else stimulus
    period = pattern_period(pattern)
    if period is None:
        raise ValueError(f"a capture is whole periods of a pattern; {pattern.pattern!r} does not repeat")
    periods = int(p.value("capture_periods") if periods is None else periods)
    settle = int(p.value("settle_periods") if settle_periods is None else settle_periods)
    if periods < 1 or settle < 1:
        raise ValueError("periods and settle_periods are at least 1")
    lam = _wavelength(tx) if wavelength_nm is None else float(wavelength_nm)
    dispersion, lane = test_fiber_dispersion(p, lam)
    names = [(c, c) for c in corners] + [(TECQ, None)]
    captures, clocks, links, warnings, prov = {}, {}, {}, [], None
    for name, corner in names:
        conf = configure(reference_receiver(tx, p, corner=corner, wavelength_nm=lam), *tx_profiles)
        res = engine.run(conf, pattern, (settle + periods) * period, seed=seed)
        prov = prov or res.provenance
        warnings += [f"{name}: {w}" for w in res.provenance.warnings]
        c = capture_from_run(res, conf.link.through[-1], period, periods=periods)
        if p.value("clock_recovery") == "first_order":
            c, clocks[name] = T.recover_clock(c, float(p.value("baud_gbd")) * 1e9, float(p.value("cru_corner_mhz")) * 1e6)
        captures[name], links[name] = c, conf
    m = captures[TECQ].samples_per_ui
    if np.floor(float(p.value("window_shift_ui")) * m + 1e-9) < 1:
        warnings.append(f"at {m} samples per UI a step of the windows is 1/{m} UI, more than window_shift_ui "
                        f"({float(p.value('window_shift_ui')):g} UI), so they cannot move and TDECQ is overstated: run 32 samples per UI or more")
    warnings += touchstone_checks(tx)                  # what the transmitter's Touchstone files hold, if it reads any
    scored = {k: v for k, v in captures.items() if k != TECQ or with_tecq}
    report = objective.measure(scored, power=captures[TECQ])
    overrides = tuple(p.replaced)
    if stimulus is not None and (pattern.pattern.upper(), pattern.convention) != (str(p.value("tdecq_pattern")).upper(), None):
        overrides += (f"pattern {pattern.pattern} in place of the profile's {p.value('tdecq_pattern')}: no compliance claim",)
    methods = (("reference_equalizer", report.solver[1]), ("family", p.value("family")), ("clock_recovery", str(p.value("clock_recovery"))))
    provenance = dataclasses.replace(prov, profiles=(p.name,) + tuple(x.name for x in tx_profiles), warnings=tuple(warnings) + report.warnings,
                                     overrides=prov.overrides + overrides, methods=prov.methods + methods)
    values = {"tdecq": report, "captures": captures, "dispersion_ps_per_nm": {c: dispersion[c] for c in corners},
              "recovered_clock_ui": clocks, "wavelength_nm": lam, "lane": lane, "pattern": pattern.pattern, "periods": periods,
              "noise_bw_hz": float(p.value("noise_bw_ghz")) * 1e9}
    return TdecqRun(values=values, budget={}, provenance=provenance, links=links)


def _solvers_of(objective: Tdecq) -> Solvers:
    return Solvers(instant=None, reference_equalizer=objective.solver)


def score_captures(captures, profile, *, power=None) -> TdecqReport:
    """TDECQ of captures given (measured waveforms, or captures of another run) by a profile's reference equalizer and limits.

    Parameters
    ----------
    captures : CapturedWaveform or mapping of str to CapturedWaveform
        In W of optical power (or with the profile's ``scope_noise`` in their unit): one per test-fiber corner, and ``"tecq"``.
        One capture alone is named ``"max"``.
    profile : Profile or str
    power : CapturedWaveform or str, optional
        Where the outer OMA and extinction ratio are read (:meth:`Tdecq.measure <linkelf.engines.timedomain.objective.Tdecq.measure>`).

    Returns
    -------
    TdecqReport
    """
    caps = {"max": captures} if isinstance(captures, T.CapturedWaveform) else dict(captures)
    return tdecq_objective(profile).measure(caps, power=power)
