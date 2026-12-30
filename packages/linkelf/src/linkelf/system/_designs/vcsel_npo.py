"""The 32 Gb/s micro-VCSEL lane's wiring, its reading and its searches (:mod:`linkelf.profiles.vcsel_npo`): an exploration, not a compliance check.

**The lane**, end to end in the time-domain engine: a two-level transmitter with its jitter (``tx``), the laser's driver from its circuit (``driver``), the laser
with the driver's port and the package solved in its own equations and its own noise drawn (``vcsel``), the launch (``launch``), the fiber (``fiber``), the rest
of the light's losses (``path``), the photodiode from its layers with its shot noise (``pd``) and its output circuit, the pillar to the receiver's die
(``pd_land``, ``rx_bump``, ``rx_pad``), the TIA from its circuit (``tia``), the loop that takes the mean out (``ac``), the sampler on an ideal clock with a stated
jitter, the slicer's noise and the slicer. No equalizer: the lane does not need one at its operating point.

**The receiver from its devices** (:func:`tia_design`): for a transimpedance and a bandwidth, the shunt-feedback circuit on this photodiode through this
pillar whose noise at the input is least, over its input device's size (and its stages' gain where it has stages), every device from the design's table
(:class:`~linkelf.core.signal.analog.tia_circuit.MultiStageTia`); its power is those devices'.

**The reading** (:func:`read_lane`): the bit error ratio bit by bit (:mod:`linkelf.system._designs._pattern`), at any received power, with every noise from the
blocks' own runs. The sampling phase and the slicer's threshold are the best at the target. **The verdict is the reading's** (:func:`_run`): errors are counted
at the powers where it gives ratios that can be counted, and a count that does not bear it out leaves the verdict not proven. The straight line of Q through
counted points, the other designs' way to a deep target, can be asked for beside it. It leaves out the noise that grows with the light, so it lies above the
reading by a decibel here, and no verdict comes from it.

**The operating point**: the laser's bias and swing, the driver's own choices, the TIA's transimpedance and bandwidth. The least energy a bit (:func:`choose`) among
the points of a grid that have the margin asked at the target and keep the limits (:func:`limits_kept`): the laser's current and bias where its data are, its
junction's temperature, the least extinction ratio, a driver its circuit can give, the TIA's output swing. The grid is run, and its drivers checked at transistor
level, by the tool that writes the design's record.

**The power** (:func:`power_parts`): the laser's and its driver's from the driver's circuit, the photodiode's bias times its current, the TIA's from its devices, the slicers' and their clocks' from
:func:`~linkelf.system.receiver_power.decision_power`. The clock's lane, its receiver, the serializer and the host's interface are not in it.
"""

from __future__ import annotations

import dataclasses
import functools
import math
import sys
import time
import warnings
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.blocks import (DecisionFeedback, LaserDriver, Link, MultimodeFiber, NoiseAdder, OpticalAttenuator, PamTransmitter, RationalFilter, Sampler, SingleModeFiber, Tia,
                            Vcsel)
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.network import network_norton, series_l, series_r, shunt_c
from linkelf.blocks.optical import VcselNoiseDoubleCountWarning
from linkelf.core.constants import ELEMENTARY_CHARGE_C
from linkelf.core.noise.devices import front_end_noise
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.operators.filters import Zpk
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.decision_circuit import ClockedDevice
from linkelf.core.signal.analog.gain_stage import DeviceFigures
from linkelf.core.signal.analog.laser_driver_circuit import CurrentSteeringLaserDriver, PushPullLaserDriver
from linkelf.core.signal.analog.laser_driver_contract import LaserDriverResponse, LaserLoad
from linkelf.core.signal.analog.tia_circuit import MultiStageTia
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.devices import load_device_table
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.multimode_fiber import multimode_fiber, multimode_fiber_loss_db_per_km
from linkelf.profiles.photodiode import pin_photodiode
from linkelf.profiles.vcsel import laser_package, vcsel_law, vcsel_use
from linkelf.profiles.vcsel_npo import CORNERS, corner_values, vcsel_npo_profile
from linkelf.system._designs import Builder
from linkelf.system._designs import _pattern
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.receiver_power import decision_power

__all__: list[str] = []

_Q_C = ELEMENTARY_CHARGE_C
_AC_OHM = 100.0
#: the input capacitances and the stages' gains a TIA is searched over
_TIA_C_IN = tuple(np.geomspace(10e-15, 160e-15, 13))
_TIA_POST = (1.5, 2.2, 3.2, 4.6)
_TIA_SHAPE_DB = 0.5
_WAVELENGTH_NM = 1060.0


def _num(p: Profile, name: str) -> float:
    return float(p.value(name))


def _opt(p: Profile, name: str) -> float | None:
    v = p.value(name)
    return None if v is None else float(v)


def changed(profile: Profile | None, **values) -> Profile:
    """``profile`` (None: the design's) with ``values`` in place."""
    from linkelf.profiles.design import design_profile

    if profile is None:
        return vcsel_npo_profile(**values)
    return profile.apply(design_profile(f"{profile.name}", values=values)) if values else profile


def _profile(profile: Profile | None, corner: str | None = "nominal") -> Profile:
    return changed(profile, **corner_values(corner or "nominal"))


def timebase(p: Profile) -> TimeBase:
    return TimeBase(ui_s=1.0 / (_num(p, "f_b") * 1e9), samples_per_ui=int(_num(p, "M")))


# ------------------------------------------------------------------ the transmitter

@functools.lru_cache(maxsize=64)
def _law(device: str, capacitance, resistance):
    change = {}
    if capacitance is not None:
        change["capacitance_f"] = capacitance
    if resistance is not None:
        change["thermal_resistance_k_per_w"] = resistance
    return vcsel_law(device, **change)


def laser_law(p: Profile):
    """The laser's law, with the profile's own capacitance and thermal resistance where it gives them."""
    return _law(str(p.value("laser_device")), _opt(p, "laser_capacitance_f"), _opt(p, "laser_thermal_resistance_k_per_w"))


@functools.lru_cache(maxsize=256)
def _circuit(kind, table, bright_v, r_bt, coil, split, package, law, swing, bias, f_b):
    ask, load = LaserDriverResponse(swing, bias, f_b), LaserLoad(law, laser_package(package))
    t = load_device_table(table)
    if kind == "push-pull":
        return PushPullLaserDriver.from_response(ask, load, bright_v=bright_v, **PushPullLaserDriver.device_from_table(t))
    if kind == "current steering":
        coil = coil if math.isfinite(r_bt) else 0.0
        return CurrentSteeringLaserDriver.from_response(ask, load, r_bt_ohm=r_bt, peaking_h=coil, split=split, **CurrentSteeringLaserDriver.device_from_table(t))
    raise ProfileConflict(f"driver_type is 'push-pull' or 'current steering', not {kind!r}")


def driver_circuit(p: Profile):
    """The laser driver's circuit, derived from the swing and the bias on this laser through its package.

    Raises
    ------
    UnrealizableResponse
        What the topology refuses.
    """
    return _circuit(str(p.value("driver_type")), str(p.value("driver_device_table")), _opt(p, "driver_bright_v"), _num(p, "driver_r_bt_ohm"), _num(p, "driver_peaking_h"), p.value("driver_split"),
                    str(p.value("package")), laser_law(p), _num(p, "laser_swing_a"), _num(p, "laser_bias_a"), _num(p, "f_b") * 1e9)


@dataclasses.dataclass
class _DrivePole(RationalFilter):
    """A pole in the laser's drive in the drive's own unit where that is A, behind a current-steering stage."""

    unit: str = "V"

    input_domain = property(lambda self: self.unit)
    output_domain = property(lambda self: self.unit)

    def forward(self, chunk, state, settings=()):
        r = super().forward(dataclasses.replace(chunk, unit="V"), state, settings)
        return dataclasses.replace(r, out=dataclasses.replace(r.out, unit=self.unit))


def _transmitter(p: Profile, tb: TimeBase) -> list:
    d = LaserDriver("driver", tb, driver_circuit(p))
    law, bias, extra = laser_law(p), _num(p, "laser_bias_a"), _num(p, "laser_rin_extra_db")
    use = vcsel_use(str(p.value("laser_device")))
    stated = None
    if extra > 0:                                                # what is added, of the shape of its own
        f = np.linspace(0.1e9, 100e9, 1000)
        stated = (f, 10 * np.log10(law.rin(f, bias, cavity=True) * (10 ** (extra / 10) - 1)))
    elif extra < 0:
        raise ProfileConflict(f"{p.name}: laser_rin_extra_db adds noise, 0 or more, not {extra!r}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", VcselNoiseDoubleCountWarning)          # added on purpose
        laser = Vcsel("vcsel", tb, law, bias, use["chirp_alpha"], langevin=True, rin_db_per_hz=stated, **d.laser_port())
    pole = _opt(p, "extra_pole_hz")
    slow = []
    if pole is not None:                                         # in volts a filter of the package's, which a link's spec can name
        one = Zpk(np.zeros(0), np.array([-2 * math.pi * pole]), 2 * math.pi * pole)
        slow = [RationalFilter("extra_pole", one, tb) if d.output_domain == "V" else _DrivePole("extra_pole", one, tb, unit=d.output_domain)]
    return [PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.5, jitter_rj_ui=_num(p, "tx_rj_ui"), jitter_dd_ui=_num(p, "tx_dd_ui")), d, *slow, laser]


class Light(NamedTuple):
    """The light's levels, W, and what follows: ``launch_w`` (zero, one) at the laser's facet, ``rx_w`` in the photodiode, ``er_db``, ``launch_oma_dbm``,
    ``rx_oma_dbm``, ``rx_mean_dbm``, ``loss_db`` between, ``photocurrent_a`` peak to peak, ``junction_c`` at the bias."""

    launch_w: tuple
    rx_w: tuple
    er_db: float
    launch_oma_dbm: float
    rx_oma_dbm: float
    rx_mean_dbm: float
    loss_db: float
    photocurrent_a: float
    junction_c: float


def _dbm(w: float) -> float:
    return 10 * math.log10(w * 1e3)


def light(p: Profile) -> Light:
    """The settled light, laser to photodiode (:class:`Light`): the laser's own curve at the swing's two currents, and the losses."""
    law, i, s = laser_law(p), _num(p, "laser_bias_a"), _num(p, "laser_swing_a")
    lo, hi = (float(law.steady(x).power_w) for x in (i - s / 2, i + s / 2))
    loss = sum(_num(p, k) for k in ("launch_loss_db", "alignment_loss_db", "rx_coupling_loss_db", "extra_loss_db")) + _fiber_loss_db(p)
    a = 10 ** (-loss / 10)
    return Light((lo, hi), (lo * a, hi * a), 10 * math.log10(hi / lo), _dbm(hi - lo), _dbm((hi - lo) * a), _dbm((hi + lo) / 2 * a), loss,
                 (hi - lo) * a * responsivity(p), float(law.steady(i).temperature_c))


# ------------------------------------------------------------------ the light's path

def _fiber_loss_db(p: Profile) -> float:
    name = str(p.value("fiber"))
    per_km = _num(p, "smf_attenuation_db_per_km") if name == "single_mode" else multimode_fiber_loss_db_per_km(name, _WAVELENGTH_NM)
    return per_km * _num(p, "fiber_length_m") / 1e3


def _path(p: Profile, tb: TimeBase) -> list:
    name, length = str(p.value("fiber")), _num(p, "fiber_length_m")
    if name == "single_mode":
        fiber = SingleModeFiber("fiber", tb, length_m=length, attenuation_db_per_km=_num(p, "smf_attenuation_db_per_km"),
                                zero_dispersion_wavelength_nm=_num(p, "smf_zero_dispersion_wavelength_nm"),
                                zero_dispersion_slope_ps_per_nm2_km=_num(p, "smf_zero_dispersion_slope_ps_per_nm2_km"))
    else:
        fiber = MultimodeFiber("fiber", tb, length, multimode_fiber(name), attenuation_db_per_km=multimode_fiber_loss_db_per_km(name, _WAVELENGTH_NM))
    rest = _num(p, "alignment_loss_db") + _num(p, "rx_coupling_loss_db") + _num(p, "extra_loss_db")
    return [OpticalAttenuator("launch", loss_db=_num(p, "launch_loss_db")), fiber, OpticalAttenuator("path", loss_db=rest)]


# ------------------------------------------------------------------ the receiver

def _photodiode(p: Profile, tb: TimeBase):
    pd = pin_photodiode(str(p.value("pd_device"))).photodetector("pd", tb, r_sh_ohm=_num(p, "pd_shunt_ohm"))
    r = _opt(p, "pd_responsivity_a_per_w")
    return pd if r is None else dataclasses.replace(pd, responsivity_a_per_w=r)


def responsivity(p: Profile) -> float:
    r = _opt(p, "pd_responsivity_a_per_w")
    return float(pin_photodiode(str(p.value("pd_device"))).responsivity_a_per_w) if r is None else r


def _pillar(p: Profile) -> list:
    k = laser_package(str(p.value("rx_package")))
    return [shunt_c("pd_land", k.c_laser_f, per_leg=True), series_r("rx_bump_r", k.r_ohm, per_leg=True), series_l("rx_bump", k.l_h, per_leg=True),
            shunt_c("rx_pad", k.c_driver_f, per_leg=True)]


class TiaDesign(NamedTuple):
    """A TIA by its devices: ``realization`` (:class:`~linkelf.core.signal.analog.tia_circuit.TiaRealization`), ``noise`` (its whole output noise and gain,
    :class:`~linkelf.core.noise.devices.FrontEndNoise`), ``noise_band_hz`` the band of what comes in at the photodiode."""

    realization: object
    noise: object
    noise_band_hz: float

    @property
    def power_w(self) -> float:
        return float(self.realization.figures["power_w"])


def tia_design(p: Profile) -> TiaDesign:
    """The TIA of the profile's response on its photodiode (module notes).

    Raises
    ------
    UnrealizableResponse
        No size gives it.
    """
    keys = ("pd_device", "pd_shunt_ohm", "rx_package", "rx_device_table", "tia_z_t_ohm", "tia_bandwidth_hz", "tia_q", "tia_stages", "tia_c_fixed_f", "tia_c_out_f",
            "tia_noise_excess", "f_b", "M")
    return _tia_design(tuple((k, p.value(k)) for k in keys))


@functools.lru_cache(maxsize=64)
def _tia_design(items: tuple) -> TiaDesign:
    v = dict(items)
    p = vcsel_npo_profile(**v)
    table = load_device_table(str(v["rx_device_table"]))
    die = DeviceFigures.from_table(table, v_star_v=table.value("core", "v_star"), vdd_v=table.value("core", "v_dd"))
    pd = _photodiode(p, timebase(p))
    port, *series = pd.output_circuit("pd_out")
    node = network_norton([*series, *_pillar(p)], port)
    stages, bw = int(v["tia_stages"]), float(v["tia_bandwidth_hz"])
    best, why = None, "no size tried"
    for gain in (_TIA_POST if stages else (1.0,)):
        spec = MultiStageTia(float(v["tia_z_t_ohm"]), bw, float(v["tia_q"]), die, c_fixed_f=float(v["tia_c_fixed_f"]), c_in_f=_TIA_C_IN[0], stages=stages, post_gain=gain,
                             c_out_f=float(v["tia_c_out_f"]), noise_excess=float(v["tia_noise_excess"]), shape_tolerance_db=_TIA_SHAPE_DB)
        for c in _TIA_C_IN:
            try:
                r = spec.realize({"c_in_f": float(c)}, node)
            except UnrealizableResponse as e:
                why = str(e)
                continue
            missed = spec.check(r)
            if missed:
                why = missed[0]
                continue
            n = front_end_noise(r.circuit, r.post, node, bandwidth_hz=bw)
            if best is None or n.input_rms_a < best[1].input_rms_a:
                best = (r, n)
    if best is None:
        raise UnrealizableResponse(f"no TIA of these devices gives {float(v['tia_z_t_ohm']):g} ohm and {bw * 1e-9:g} GHz on this photodiode: {why}")
    r, n = best
    f = np.linspace(1e6, 12 * bw, 6001)
    z = r.circuit.network_transimpedance(f, node.norton(f)) * (1.0 if r.post is None else r.post.response(f)) * pd.analog_transit(f)
    return TiaDesign(r, n, float(np.trapezoid(np.abs(z / z[0]) ** 2, f)))


def _receiver(p: Profile, tb: TimeBase, *, ac: bool, settings: Mapping) -> list:
    pd = _photodiode(p, tb)
    t = tia_design(p).realization
    tia = Tia._from_circuit("tia", tb, t.circuit, port="tia_in", buffer=t.post)
    half = 0.5 * light(p).photocurrent_a * _num(p, "tia_z_t_ohm")
    levels = settings.get("slicer.levels_v", half * pam_levels(2))
    offset, thresholds = _num(p, "slicer_offset_v"), settings.get("slicer.thresholds_v")
    if offset:
        thresholds = tuple(float(t) + offset for t in ((float(np.mean(levels)),) if thresholds is None else thresholds))
    coupling = [SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _AC_OHM * _num(p, "ac_corner_hz")), _AC_OHM), tb)] if ac else []
    rms = _num(p, "slicer_noise_v")
    f_n = 0.5 * _num(p, "f_b") * 1e9
    noise = NoiseAdder("slicer_noise", (NoiseSource.voltage("slicer.input", f_hz=np.array([0.0, f_n]), psd_v2_per_hz=np.full(2, rms * rms / f_n)),), tb, kind="samples")
    return [pd, *pd.output_circuit("pd_out"), *_pillar(p), tia, *coupling,
            Sampler("sampler", tb, phase_samples=float(settings.get("sampler.phase_samples", 0.0)), jitter_rj_ui=_num(p, "rx_clock_rj_ui")), noise,
            DecisionFeedback("slicer", np.asarray(levels, dtype=float), tb, thresholds_v=thresholds)]


def vcsel_npo_link(profile: Profile | None = None, *, corner: str = "nominal", settings: Mapping | None = None, ac: bool = True) -> Link:
    """The lane end to end (module notes), its receiver at ``settings`` (``sampler.phase_samples``, ``slicer.levels_v``, ``slicer.thresholds_v``: a
    reading's, :func:`receiver_settings`). ``ac`` False leaves the loop that takes the mean out, which the reading gives by itself."""
    p = _profile(profile, corner)
    if int(_num(p, "L")) != 2:
        raise ProfileConflict(f"{p.name}: the lane is NRZ, two levels, not {p.value('L')}")
    tb = timebase(p)
    return Link.chain(*_transmitter(p, tb), *_path(p, tb), *_receiver(p, tb, ac=ac, settings=dict(settings or {})))


def settle_ui(p: Profile) -> int:
    """UIs before a count: eight time constants of the loop that takes the mean out."""
    return int(math.ceil(8 * _num(p, "f_b") * 1e9 / (2 * math.pi * _num(p, "ac_corner_hz"))))


# ------------------------------------------------------------------ the reading

@dataclasses.dataclass(frozen=True)
class LaneReading:
    """A lane read (:func:`read_lane`): ``pattern`` the bits (:class:`~linkelf.system._designs._pattern.PatternReading`), ``light`` its levels, ``target``."""

    pattern: _pattern.PatternReading
    light: Light
    target: float

    @property
    def margin_db(self) -> float:
        """The loss the lane still takes at its target, dB; nan where it never meets it."""
        return self.pattern.loss_at(self.target)

    def sensitivity_dbm(self, target: float | None = None) -> float:
        """The received OMA, the settled levels', at which the bit error ratio is ``target``, dBm."""
        return self.light.rx_oma_dbm - self.pattern.loss_at(self.target if target is None else target)


@runs_already_tracked                     # as the count's
def read_lane(profile: Profile | None = None, *, corner: str = "nominal", seeds: int = 1, settings: Mapping | None = None, light_noise: float = 0.0) -> LaneReading:
    """The lane's bit error ratio against its received power (module notes), at the best phase and threshold or at a run's own ``settings``. ``light_noise``: more noise on the light, RMS, a share of
    the light at each level."""
    p = _profile(profile, corner)
    link = vcsel_npo_link(p, ac=False)
    conf = configure(link, p)
    q, t, z = light(p), tia_design(p), _num(p, "tia_z_t_ohm")
    r_pd = responsivity(p)
    settled = tuple(w * r_pd * z for w in q.rx_w)
    dark = float(link.blocks["pd"].dark_current_a) * z
    wander = SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _AC_OHM * _num(p, "ac_corner_hz")), _AC_OHM), timebase(p)).wander_rms(1.0)
    tx = link.blocks["tx"]
    taken = _pattern.capture(conf, {"laser and driver": ("vcsel", "driver"), "transmitter's random jitter": {"tx": dataclasses.replace(tx, jitter_dd_ui=0.0)}},
                             {"tx": dataclasses.replace(tx, jitter_rj_ui=0.0)} if tx.jitter_dd_ui else None, seeds=seeds)
    pattern = taken.read(fixed_v2=(t.noise.input_rms_a * z) ** 2 + _num(p, "slicer_noise_v") ** 2, shot_v2_per_v=2 * _Q_C * z * t.noise_band_hz, dark_v=dark,
                         wander=wander, clock_rj_ui=_num(p, "rx_clock_rj_ui"), settled_v=settled, target=_num(p, "DER_0"), offset_v=abs(_num(p, "slicer_offset_v")),
                         light_noise=float(light_noise),
                         at=None if settings is None else (settings["sampler.phase_samples"], float(settings["slicer.thresholds_v"][0]) + 0.5 * (settled[0] + settled[1])))
    return LaneReading(pattern, q, _num(p, "DER_0"))


def receiver_settings(p: Profile, r: LaneReading) -> dict:
    """What a run takes from a reading: the sampling phase, and the slicer's levels and threshold less the mean, which the lane's own loop takes out."""
    x, b = r.pattern.x_v, r.pattern.bits
    lo, hi = float(np.mean(x[b == 0])), float(np.mean(x[b == 1]))
    mean = 0.5 * (r.pattern.settled_v[0] + r.pattern.settled_v[1])
    return {"sampler.phase_samples": r.pattern.phase_samples, "slicer.levels_v": (lo - mean, hi - mean), "slicer.thresholds_v": (r.pattern.threshold_v - mean,)}


# ------------------------------------------------------------------ the power

def power_parts(profile: Profile | None = None, *, corner: str = "nominal") -> dict:
    """The lane's power by part, W: ``laser``, ``driver`` (all its circuit takes beyond the laser's own, its package's loss with it), ``photodiode`` (its
    bias times its mean current), ``tia``, ``slicers`` (their
    latches, clocks and converters with them) and ``total``; ``driver_parts`` and ``slicer_parts`` name theirs."""
    p = _profile(profile, corner)
    d = driver_circuit(p).power_w()
    t = tia_design(p)
    clocked = ClockedDevice.from_table(load_device_table(str(p.value("rx_device_table"))))
    s = decision_power(_num(p, "f_b") * 1e9, int(_num(p, "rx_slices")), clocked, summer_power_w=0.0, edges=False)
    q = light(p)
    diode = float(pin_photodiode(str(p.value("pd_device"))).bias_v) * responsivity(p) * sum(q.rx_w) / 2
    parts = {"laser": d["laser"], "driver": d["total"] - d["laser"], "photodiode": diode, "tia": t.power_w, "slicers": float(s.power_w)}
    return {**parts, "total": sum(parts.values()), "driver_parts": {k: v for k, v in d.items() if k not in ("laser", "total")},
            "slicer_parts": {r.part: float(r.power_w) for r in s.rows}}


# ------------------------------------------------------------------ the operating point

def limits_kept(p: Profile) -> str | None:
    """Why the profile's point breaks a limit of the search, or None (module notes)."""
    i, s = _num(p, "laser_bias_a"), _num(p, "laser_swing_a")
    if i < _num(p, "laser_bias_min_a") * (1 - 1e-9):
        return f"a bias of {i * 1e3:.3g} mA, below the {_num(p, 'laser_bias_min_a') * 1e3:.3g} mA its response is known from"
    if i + s / 2 > _num(p, "laser_current_max_a") * (1 + 1e-9):
        return f"{(i + s / 2) * 1e3:.3g} mA in the bright level, past the {_num(p, 'laser_current_max_a') * 1e3:.3g} mA its data end at"
    q = light(p)
    if q.junction_c > _num(p, "laser_junction_max_c"):
        return f"a junction at {q.junction_c:.3g} C, above {_num(p, 'laser_junction_max_c'):.3g} C"
    if q.er_db < _num(p, "extinction_min_db") * (1 - 1e-9):
        return f"an extinction ratio of {q.er_db:.3g} dB, below {_num(p, 'extinction_min_db'):.3g} dB"
    try:
        driver_circuit(p)
    except UnrealizableResponse as e:
        return f"no such driver: {e}"
    if q.photocurrent_a * _num(p, "tia_z_t_ohm") > _num(p, "tia_out_max_v") * (1 + 1e-9):
        return f"{q.photocurrent_a * _num(p, 'tia_z_t_ohm'):.3g} V out of the TIA, above {_num(p, 'tia_out_max_v'):.3g} V"
    return None


def figures(p: Profile, r: LaneReading | None = None) -> dict:
    """One point's figures, plain numbers: the drive, the light, the driver, the reading's margin, sensitivity and eye, the noise at the slicer at the target,
    the energy a bit by part, pJ."""
    r = read_lane(p) if r is None else r
    c, w, f_b, q = driver_circuit(p), power_parts(p), _num(p, "f_b") * 1e9, r.light
    margin = r.margin_db
    at = margin if math.isfinite(margin) else 0.0
    return {"driver_type": str(p.value("driver_type")), "package": str(p.value("package")), "laser_device": str(p.value("laser_device")),
            "bias_a": _num(p, "laser_bias_a"), "swing_a": _num(p, "laser_swing_a"), "driver": driver_sizing(c),
            "tia_z_t_ohm": _num(p, "tia_z_t_ohm"), "tia_bandwidth_hz": _num(p, "tia_bandwidth_hz"),
            "supply_v": float(c.supply_v), "current_edge_s": float(c.edge_exact_s()), "junction_c": q.junction_c,
            "extinction_db": q.er_db, "launch_oma_dbm": q.launch_oma_dbm, "loss_db": q.loss_db, "rx_oma_dbm": q.rx_oma_dbm, "rx_mean_dbm": q.rx_mean_dbm,
            "sensitivity_oma_dbm": r.light.rx_oma_dbm - margin, "margin_db": margin, "log10_ber": r.pattern.log10_ber(0.0),
            "eye_opening": r.pattern.opening, "eye_open_ui": r.pattern.open_ui, "tia_out_v": q.photocurrent_a * _num(p, "tia_z_t_ohm"),
            "noise_at_target_v": r.pattern.noise_v(at), "noise_here_v": r.pattern.noise_v(0.0),
            "pj_per_bit": {k: v / f_b * 1e12 for k, v in w.items() if not isinstance(v, dict)}}


def driver_sizing(c) -> dict:
    """What a driver's circuit chose or was given: a push-pull stage's kind, widths and rail, a steering stage's termination, coil and cascodes."""
    if isinstance(c, PushPullLaserDriver):
        return {"stage": "stack" if c.stacked else "inverter", "pull_down_m": float(c.pull_down_m), "pull_up_m": float(c.pull_up_m), "rail_v": float(c.rail_v)}
    return {"r_bt_ohm": float(c.r_bt_ohm), "peaking_h": float(c.peaking_h), "cascodes": 0 if c.cascode is None else 2 if c.split else 1, "tail_a": float(c.tail_a)}


def choose(points, margin_min_db: float) -> dict:
    """The search's rule on read points: the least energy a bit among those with ``margin_min_db`` in hand, else the most margin; ``{"best", "met"}``."""
    ok = [x for x in points if math.isfinite(x["margin_db"]) and x["margin_db"] >= margin_min_db]
    if ok:
        return {"best": min(ok, key=lambda x: x["pj_per_bit"]["total"]), "met": True}
    some = [x for x in points if math.isfinite(x["margin_db"])]
    return {"best": max(some, key=lambda x: x["margin_db"]) if some else None, "met": False}


# ------------------------------------------------------------------ the counted run

@runs_already_tracked                     # the jitter stated is what a forwarded clock leaves (the profile's module notes)
def _count(conf: ConfiguredLink, p: Profile, n_symbols: int, seed: int, target: float, record=()):
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.system._designs import _counted as C

    skip = settle_ui(p)
    r = TimeDomainEngine().run(conf, Stimulus("random"), int(n_symbols) + skip, seed=int(seed), skip_ui=skip, record=tuple(record))
    return C.counted(r, target), r


def _at_power(p: Profile, settings: Mapping, x_db: float) -> ConfiguredLink:
    """The configured lane with the received power moved by ``x_db`` in its fiber's path, the slicer's levels and threshold with it."""
    k = 10 ** (float(x_db) / 10)
    s = {**settings, "slicer.levels_v": tuple(k * float(v) for v in settings["slicer.levels_v"]), "slicer.thresholds_v": tuple(k * float(v) for v in settings["slicer.thresholds_v"])}
    q = changed(p, extra_loss_db=_num(p, "extra_loss_db") - float(x_db))
    return configure(vcsel_npo_link(q, settings=s), q)


def _count_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float, n_symbols: int, seed: int = 1):
    from linkelf.system._designs import _counted as C

    return _count(_at_power(profile, settings, x_db), profile, n_symbols, seed, max(_num(profile, "DER_0"), C.COUNT_FLOOR))[0]


#: where a run counts errors to check its reading: the ratios the reading gives there, and one more for the straight line
CHECK_AT, LINE_AT = (1e-3, 3e-4), (1e-3, 3e-4, 1e-4)
#: how near 0 dB a reading's margin says neither pass nor fail: the closed form's receiver noise against the run's own grid is worth 0.2 dB
UNDECIDED_DB = 0.2
#: a count bears the reading out where its 99 % interval meets this range about the reading's own ratio
AGREES = (0.6, 1.4)


def counts_against(p: Profile, r: LaneReading, settings: Mapping, ratios, *, seed: int = 1, progress: bool = False) -> list:
    """Errors counted in the time domain, every noise drawn, at the received powers where the reading gives ``ratios``: one row each, long enough for about 150 errors, with whether the count bears the reading out."""
    from linkelf.system._designs import _counted as C

    rows, t0 = [], time.perf_counter()
    for k, ratio in enumerate(ratios):
        loss = r.pattern.loss_at(ratio)
        if not math.isfinite(loss):
            continue
        n = C.symbols_for(ratio, 1)
        if progress:
            print(f"{p.name}: counting {n:,} bits where the reading says {ratio:g} ({k + 1} of {len(ratios)}, {time.perf_counter() - t0:.0f} s so far)", file=sys.stderr, flush=True)
        c = _count_at_power(None, settings, p, None, -loss, n, seed)
        lo, hi = c.interval
        rows.append({"reading": float(ratio), "x_db": -loss, "errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": (float(lo), float(hi)), "statement": c.text,
                     "agrees": bool(lo <= AGREES[1] * ratio and hi >= AGREES[0] * ratio)})
        if progress:
            print(f"{p.name}: {c.text}", file=sys.stderr, flush=True)
    return rows


def verdict_of(margin_db: float, checks=()) -> str:
    """A lane's verdict at its target from its reading's margin: ``"pass"`` or ``"fail"`` by its sign, ``"fail"`` where no light reaches the target, ``"not proven"`` within :data:`UNDECIDED_DB` of 0 or where a count does not
    bear the reading out.

    >>> verdict_of(5.4), verdict_of(-0.6), verdict_of(math.nan), verdict_of(0.1), verdict_of(5.4, [{"agrees": False}])
    ('pass', 'fail', 'fail', 'not proven', 'not proven')
    """
    if any(not c["agrees"] for c in checks):
        return "not proven"
    if not math.isfinite(margin_db):
        return "fail"
    return "not proven" if abs(margin_db) < UNDECIDED_DB else "pass" if margin_db > 0 else "fail"


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None, n_symbols: int = 200_000, seed: int = 1,
         check: bool = True, extrapolate: bool = False, progress: bool = True):
    """The lane's run in the time-domain engine against ``DER_0``. The verdict is the reading's (:func:`verdict_of`), at the best phase and threshold or at those of ``settings``; with ``check``, errors are counted where the
    reading says 1e-3 and 3e-4, and a count that does not bear it out leaves the verdict not proven; ``n_symbols`` are counted at the lane's own power. ``extrapolate`` counts at 1e-4 as well and gives the straight line of Q
    through the three beside the reading, a comparison that no verdict comes from: it leaves out the noise that grows with the light. ``progress`` tells each count on stderr."""
    from linkelf.system._designs import _counted as C
    from linkelf.system.run import SystemResult

    if engine.name != "time_domain":
        raise ValueError(f"the micro-VCSEL lane runs in the time-domain engine, not {engine.name!r}")
    p, target = profile, _num(profile, "DER_0")
    if progress:
        print(f"{p.name}: reading the lane bit by bit, under a minute", file=sys.stderr, flush=True)
    r = read_lane(p, settings=settings)
    settings = dict(receiver_settings(p, r) if settings is None else settings)
    at = configure(vcsel_npo_link(p, settings=settings), p)
    c, r_td = _count(at, p, n_symbols, seed, target)
    q = light(p)
    checks = counts_against(p, r, settings, LINE_AT if extrapolate else CHECK_AT, seed=seed, progress=progress) if check or extrapolate else []
    margin = r.margin_db
    values = {"reading": figures(p, r), "checks": checks, "target": target, "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval, "statement": c.text,
              "error_ratio": c.verdict, "power": {**q._asdict(), "rx_avg_dbm": q.rx_mean_dbm}, "power_w": power_parts(p),
              "verdict_basis": ("the reading, bit by bit, at the lane's own received power"
                                + (f", borne out by {len(checks)} counts at less light" if checks and all(x["agrees"] for x in checks) else
                                   ", which a count at less light does not bear out" if checks else ", not checked by counts"))}
    if extrapolate and sum(x["errors"] > 0 for x in checks) >= 2:
        line = C.q_line([(x["x_db"], x["errors"], x["n_bits"], x["interval"]) for x in checks], target)
        values["straight_line"] = {"margin_db": -float(line["x_db"]), "interval_db": tuple(-float(v) for v in reversed(line["x_interval_db"])), "line": line,
                                   "note": "a comparison, not the verdict: the straight line of Q against the received power leaves out the noise that grows with the light, so it lies above the reading"}
    verdict = "fail" if c.verdict.verdict == "fail" else verdict_of(margin, checks)
    return SystemResult(values, {}, r_td.provenance, settings=settings, link=at, verdict=verdict, target=target, search={})


def _build(profile: Profile, *, corner: str | None = "nominal", part: str = "link", ac: bool = True) -> Link:
    return vcsel_npo_link(profile, corner=corner or "nominal", ac=ac)


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    return receiver_settings(profile, read_lane(profile))


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("vcsel_npo", _build, corners=tuple(CORNERS), variants={"link": {"ac": True}}, run=_run, run_options=("n_symbols", "seed", "check", "extrapolate", "progress"),
                  settings=_found, count_at_power=_count_at_power, rebuilt_with=(),
                  run_settings=("sampler.phase_samples", "slicer.levels_v", "slicer.thresholds_v"), reading=True)
