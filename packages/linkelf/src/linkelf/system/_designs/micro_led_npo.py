"""The 4 Gb/s micro-LED lane's wiring, its reading and its search (:mod:`linkelf.profiles.micro_led_npo`): an exploration, not a compliance check.

**The lane**, end to end in the time-domain engine: a two-level transmitter with its jitter (``tx``), the diode's driver from its circuit (``driver``), the micro-LED with the driver's port solved in its own equations (``led``), the launch (``launch``), one multimode fiber (``fiber``), its colours and its modes on the light's power, the coupling out (``path``), the photodiode, as wide as the light on it, from its fingers and films with its shot noise (``pd``) and its output circuit, the TIA from its circuit (``tia``), the loop that takes the mean out (``ac``), the sampler on an ideal clock with a stated jitter, the
slicer's noise and the slicer.

**The reading**, the search's rule, and the receiver's settings are the micro-VCSEL lane's (:mod:`linkelf.system._designs.vcsel_npo`, :mod:`linkelf.system._designs._pattern`); the diode draws no noise of its own.

**The power** (:func:`power_parts`): the diode's and its driver's from the driver's circuit, the photodiode's bias times its current, the TIA's from its devices, the slicer's and its clock's from :func:`~linkelf.system.receiver_power.decision_power`. The clock's channel, the
serializer and the host's interface are not in it.
"""

from __future__ import annotations

import dataclasses
import functools
import math
from typing import Mapping, NamedTuple

import numpy as np

from linkelf.blocks import DecisionFeedback, ImagingFiber, LaserDriver, Link, MicroLed, MultimodeFiber, NoiseAdder, OpticalAttenuator, PamTransmitter, Sampler, Tia
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.network import network_norton
from linkelf.core.constants import ELEMENTARY_CHARGE_C
from linkelf.core.noise.devices import front_end_noise
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
from linkelf.core.signal.analog.decision_circuit import ClockedDevice
from linkelf.core.signal.analog.gain_stage import DeviceFigures
from linkelf.core.signal.analog.laser_driver_circuit import CurrentSteeringLaserDriver, PushPullLaserDriver
from linkelf.core.signal.analog.laser_driver_contract import LaserDriverResponse, LaserLoad
from linkelf.core.signal.analog.tia_circuit import MultiStageTia
from linkelf.core.signal.optical.imaging_fiber import StepCore, least_aperture
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.devices import load_device_table
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.micro_led import micro_led_law
from linkelf.profiles.micro_led_npo import CORNERS, DESIGN, corner_values, micro_led_npo_profile
from linkelf.profiles.multimode_fiber import multimode_fiber
from linkelf.profiles.photodiode import lateral_photodiode
from linkelf.profiles.vcsel import laser_package
from linkelf.system._designs import Builder
from linkelf.system._designs import _pattern
from linkelf.system._designs.vcsel_npo import LaneReading, TiaDesign, receiver_settings, verdict_of
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.receiver_power import decision_power

__all__: list[str] = []

_Q_C = ELEMENTARY_CHARGE_C
_AC_OHM = 100.0
#: what a TIA's input devices are searched over, beyond its fixed wiring
_TIA_C_IN = (*np.geomspace(0.3e-15, 40e-15, 15), 60e-15, 90e-15, 130e-15, 200e-15)
_TIA_SHAPE_DB = 0.5


def _num(p: Profile, name: str) -> float:
    return float(p.value(name))


def changed(profile: Profile | None, **values) -> Profile:
    """``profile`` (None: the design's) with ``values`` in place."""
    from linkelf.profiles.design import design_profile

    if profile is None:
        return micro_led_npo_profile(**values)
    return profile.apply(design_profile(f"{profile.name}", values=values)) if values else profile


def _profile(profile: Profile | None, corner: str | None = "nominal") -> Profile:
    return changed(profile, **corner_values(corner or "nominal"))


def timebase(p: Profile) -> TimeBase:
    return TimeBase(ui_s=1.0 / (_num(p, "f_b") * 1e9), samples_per_ui=int(_num(p, "M")))


# ------------------------------------------------------------------ the transmitter

@functools.lru_cache(maxsize=64)
def _law(device: str, diameter: float, wavelength: float, width: float):
    return micro_led_law(device, diameter_m=diameter, wavelength_m=wavelength, width_m=width)


def led_law(p: Profile):
    """The diode's law, the wafer's in this design's size and colour."""
    return _law(str(p.value("led_device")), _num(p, "led_diameter_m"), _num(p, "led_wavelength_m"), _num(p, "led_width_m"))


@functools.lru_cache(maxsize=256)
def _circuit(kind, table, r_bt, reserve, package, law, swing, bias, f_b):
    ask, load = LaserDriverResponse(swing, bias, f_b), LaserLoad(law, laser_package(package))
    t = load_device_table(table)
    if kind == "push-pull":
        return PushPullLaserDriver.from_response(ask, load, reserve=reserve, **PushPullLaserDriver.device_from_table(t))
    if kind == "current steering":
        return CurrentSteeringLaserDriver.from_response(ask, load, r_bt_ohm=r_bt, **CurrentSteeringLaserDriver.device_from_table(t))
    raise ProfileConflict(f"driver_type is 'push-pull' or 'current steering', not {kind!r}")


def driver_circuit(p: Profile):
    """The driver's circuit, derived from the swing and the bias on this diode.

    Raises
    ------
    UnrealizableResponse
        What the topology refuses.
    """
    return _circuit(str(p.value("driver_type")), str(p.value("driver_device_table")), _num(p, "driver_r_bt_ohm"), _num(p, "driver_reserve"), str(p.value("package")), led_law(p),
                    _num(p, "led_swing_a"), _num(p, "led_bias_a"), _num(p, "f_b") * 1e9)


def _transmitter(p: Profile, tb: TimeBase) -> list:
    d = LaserDriver("driver", tb, driver_circuit(p))
    return [PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.5, jitter_rj_ui=_num(p, "tx_rj_ui"), jitter_dd_ui=_num(p, "tx_dd_ui")), d,
            MicroLed("led", tb, led_law(p), _num(p, "led_bias_a"), ambient_c=_ambient(p), **d.laser_port())]


def launch_loss_db(p: Profile) -> float:
    """The loss from the diode to the fiber's cores: the profile's, or what this diode's own light leaves of the published link (one rule for every diode): the mean light of its wafer's diode of ``led_reference_m``, swung by :data:`_SWING` of its mean about ``received_at_a``, over ``received_w``, less
    ``rx_coupling_loss_db`` and the loss of ``received_through_m`` of fiber."""
    given = p.value("launch_loss_db")
    if given is not None:
        return float(given)
    i, law = _num(p, "received_at_a"), _law(str(p.value("led_device")), _num(p, "led_reference_m"), _num(p, "led_wavelength_m"), _num(p, "led_width_m"))
    mean = float(np.mean(law.steady([(1 - _SWING / 2) * i, (1 + _SWING / 2) * i]).power_w))
    return 10 * math.log10(mean / _num(p, "received_w")) - _num(p, "rx_coupling_loss_db") - _num(p, "fiber_loss_db_per_m") * _num(p, "received_through_m")


class Light(NamedTuple):
    """The light's levels, W, and what follows: ``launch_w`` (zero, one) out of the diode, ``rx_w`` on the photodiode, ``er_db``, ``launch_oma_dbm``, ``rx_oma_dbm``, ``rx_mean_dbm``, ``loss_db`` between, ``photocurrent_a`` peak to peak."""

    launch_w: tuple
    rx_w: tuple
    er_db: float
    launch_oma_dbm: float
    rx_oma_dbm: float
    rx_mean_dbm: float
    loss_db: float
    photocurrent_a: float


def _ambient(p: Profile) -> float | None:
    """The diode's ambient; None at its law's own. A law with no figure for another refuses it."""
    t = _num(p, "ambient_c")
    return None if t == led_law(p).ambient_c else t


def _dbm(w: float) -> float:
    return 10 * math.log10(w * 1e3)


def light(p: Profile) -> Light:
    """The settled light, diode to photodiode (:class:`Light`): the diode's own curve at the swing's two currents, and the losses."""
    law, i, s = led_law(p), _num(p, "led_bias_a"), _num(p, "led_swing_a")
    lo, hi = (float(law.steady(x, _ambient(p)).power_w) for x in (i - s / 2, i + s / 2))
    loss = launch_loss_db(p) + sum(_num(p, k) for k in ("rx_coupling_loss_db", "extra_loss_db")) + _num(p, "fiber_loss_db_per_m") * _num(p, "fiber_length_m")
    a = 10 ** (-loss / 10)
    return Light((lo, hi), (lo * a, hi * a), 10 * math.log10(hi / lo), _dbm(hi - lo), _dbm((hi - lo) * a), _dbm((hi + lo) / 2 * a), loss, (hi - lo) * a * photodiode(p).responsivity_a_per_w)


# ------------------------------------------------------------------ the light's path and the receiver

def fiber_core(p: Profile):
    """The fiber's core with this diode's light in it: a :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber` with every mode filled alike, or a :class:`~linkelf.core.signal.optical.imaging_fiber.StepCore` with the least aperture its launch allows.

    Raises
    ------
    UnrealizableResponse
        A launch that loses less than optics can, which would have to make the light brighter.
    """
    law, core, loss = led_law(p), _num(p, "fiber_core_m"), launch_loss_db(p)
    if p.value("fiber") == "graded index":
        f = dataclasses.replace(multimode_fiber(str(p.value("fiber_device"))), core_radius_m=core / 2, launch_spot_m=None)
        least = -10 * math.log10(f.most_launched(law.diameter_m, law.wavelength_m))
        if loss < least - 1e-9:
            raise UnrealizableResponse(f"a diode {law.diameter_m * 1e6:.3g} um wide loses {least:.3g} dB or more into a graded core of {core * 1e6:.3g} um, not {loss:.3g}: a smaller diode, or more loss")
        return f
    if p.value("fiber") == "step index":
        a, most = least_aperture(law.diameter_m, core, loss, fill=1.0), _num(p, "fiber_step_aperture")
        if a > most:
            raise UnrealizableResponse(f"the light would fill an aperture of {a:.3g}, more than the {most:.3g} the core holds: a smaller diode, or more loss")
        return StepCore(diameter_m=core, light_aperture=a, germania=_num(p, "fiber_step_germania"))
    raise ProfileConflict(f"fiber is 'graded index' or 'step index', not {p.value('fiber')!r}")


def light_aperture(p: Profile) -> float:
    """The aperture the light leaves the fiber with."""
    f = fiber_core(p)
    return f.light_aperture if isinstance(f, StepCore) else f.aperture(led_law(p).wavelength_m)


def image_width(p: Profile) -> float:
    """How wide the light is on the photodiode, m: the core's image through a lens of ``rx_lens_aperture``, smaller by the light's aperture over the lens's, or the core itself with no lens (0)."""
    core, lens = _num(p, "fiber_core_m"), _num(p, "rx_lens_aperture")
    return core if lens == 0 else core * min(1.0, light_aperture(p) / lens)


def pd_width(p: Profile) -> float:
    """The photodiode's width: the profile's, or the light's own on it."""
    given = p.value("pd_width_m")
    return image_width(p) if given is None else float(given)


def _optics(p: Profile):
    """The fiber's core, its launch and the photodiode's width checked."""
    core, need = fiber_core(p), image_width(p)
    if pd_width(p) < need * (1 - 1e-9):
        raise UnrealizableResponse(f"the light is {need * 1e6:.3g} um wide on the photodiode, and no lens of aperture {_num(p, 'rx_lens_aperture'):.3g} makes it {pd_width(p) * 1e6:.3g}")
    return core


def _fiber_response(p: Profile, f: np.ndarray) -> np.ndarray:
    law, core, length = led_law(p), _optics(p), _num(p, "fiber_length_m")
    return (core.response if isinstance(core, StepCore) else core.wide_response)(f, length, law.wavelength_m, law.width_m)


def _path(p: Profile, tb: TimeBase) -> list:
    core, length, width, loss = _optics(p), _num(p, "fiber_length_m"), led_law(p).width_m, _num(p, "fiber_loss_db_per_m")
    fiber = ImagingFiber("fiber", tb, length, width, core, loss) if isinstance(core, StepCore) else MultimodeFiber("fiber", tb, length, core, 1e3 * loss, light_width_m=width)
    return [OpticalAttenuator("launch", loss_db=launch_loss_db(p)), fiber, OpticalAttenuator("path", loss_db=_num(p, "rx_coupling_loss_db") + _num(p, "extra_loss_db"))]


@functools.lru_cache(maxsize=64)
def _pd(device: str, wavelength: float, width: float, across: float, efficiency: float):
    return lateral_photodiode(device, wavelength_m=wavelength, width_m=width, area_m2=math.pi * across ** 2 / 4, quantum_efficiency=efficiency)


def photodiode(p: Profile):
    """The photodiode under this diode's light, as wide as the light on it (:func:`pd_width`)."""
    law = led_law(p)
    return _pd(str(p.value("pd_device")), law.wavelength_m, law.width_m, pd_width(p), _num(p, "pd_quantum_efficiency"))


def tia_design(p: Profile) -> TiaDesign:
    """The TIA of the profile's response on its photodiode: the shunt-feedback circuit whose noise is least over its input device's size.

    Raises
    ------
    UnrealizableResponse
        No size gives it.
    """
    return _tia_design(_tia_items(p))


@functools.lru_cache(maxsize=64)
def _tia_design(items: tuple) -> TiaDesign:
    p = micro_led_npo_profile(**dict(items))
    table = load_device_table(str(p.value("rx_device_table")))
    die = DeviceFigures.from_table(table, v_star_v=table.value("core", "v_star"), vdd_v=table.value("core", "v_dd"))
    pd = photodiode(p).photodetector("pd", timebase(p), r_sh_ohm=_num(p, "pd_shunt_ohm"))
    port, *series = pd.output_circuit("pd_out")
    node = network_norton(series, port)
    z, bw, fixed = _num(p, "tia_z_t_ohm"), _num(p, "tia_bandwidth_hz"), _num(p, "tia_c_fixed_f")
    spec = MultiStageTia(z, bw, _num(p, "tia_q"), die, c_fixed_f=fixed, c_in_f=fixed + _TIA_C_IN[0], stages=0, post_gain=1.0, c_out_f=_num(p, "tia_c_out_f"), noise_excess=_num(p, "tia_noise_excess"), shape_tolerance_db=_TIA_SHAPE_DB)
    best, why = None, "no size tried"
    for c in _TIA_C_IN:
        try:
            r = spec.realize({"c_in_f": float(fixed + c)}, node)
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
        raise UnrealizableResponse(f"no TIA of these devices gives {z:g} ohm and {bw * 1e-9:g} GHz on this photodiode: {why}")
    r, n = best
    f = np.linspace(1e6, 12 * bw, 6001)
    h = r.circuit.network_transimpedance(f, node.norton(f)) * (1.0 if r.post is None else r.post.response(f)) * pd.analog_transit(f)
    return TiaDesign(r, n, float(np.trapezoid(np.abs(h / h[0]) ** 2, f)))


def _corner(p: Profile, tb: TimeBase) -> SlowCorner:
    return SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _AC_OHM * _num(p, "ac_corner_hz")), _AC_OHM), tb)


def _receiver(p: Profile, tb: TimeBase, *, ac: bool, settings: Mapping) -> list:
    pd = photodiode(p).photodetector("pd", tb, r_sh_ohm=_num(p, "pd_shunt_ohm"))
    t = tia_design(p).realization
    half = 0.5 * light(p).photocurrent_a * _num(p, "tia_z_t_ohm")
    levels, offset, thresholds = np.asarray(settings.get("slicer.levels_v", half * pam_levels(2)), dtype=float), _num(p, "slicer_offset_v"), settings.get("slicer.thresholds_v")
    if offset:
        thresholds = tuple(float(t) + offset for t in ((float(np.mean(levels)),) if thresholds is None else thresholds))
    rms, f_n = _num(p, "slicer_noise_v"), 0.5 * _num(p, "f_b") * 1e9
    noise = NoiseAdder("slicer_noise", (NoiseSource.voltage("slicer.input", f_hz=np.array([0.0, f_n]), psd_v2_per_hz=np.full(2, rms * rms / f_n)),), tb, kind="samples")
    return [pd, *pd.output_circuit("pd_out"), Tia._from_circuit("tia", tb, t.circuit, port="tia_in", buffer=t.post), *([_corner(p, tb)] if ac else []),
            Sampler("sampler", tb, phase_samples=float(settings.get("sampler.phase_samples", 0.0)), jitter_rj_ui=_num(p, "rx_clock_rj_ui")), noise,
            DecisionFeedback("slicer", levels, tb, thresholds_v=thresholds)]


def micro_led_npo_link(profile: Profile | None = None, *, corner: str = "nominal", settings: Mapping | None = None, ac: bool = True) -> Link:
    """The lane end to end (module notes), its receiver at ``settings`` (``sampler.phase_samples``, ``slicer.levels_v``, ``slicer.thresholds_v``: a reading's). ``ac`` False leaves the loop that takes the mean out, which the reading gives by itself."""
    p = _profile(profile, corner)
    if int(_num(p, "L")) != 2:
        raise ProfileConflict(f"{p.name}: the lane is NRZ, two levels, not {p.value('L')}")
    tb = timebase(p)
    return Link.chain(*_transmitter(p, tb), *_path(p, tb), *_receiver(p, tb, ac=ac, settings=dict(settings or {})))


def settle_ui(p: Profile) -> int:
    """UIs before a count: eight time constants of the loop that takes the mean out."""
    return int(math.ceil(8 * _num(p, "f_b") * 1e9 / (2 * math.pi * _num(p, "ac_corner_hz"))))


# ------------------------------------------------------------------ the reading

def _receiver_noise(p: Profile, light_: Light, dark_a: float) -> dict:
    """What a reading takes of the receiver beside the lane's runs (:meth:`~linkelf.system._designs._pattern.Capture.read`)."""
    t, z = tia_design(p), _num(p, "tia_z_t_ohm")
    return dict(fixed_v2=(t.noise.input_rms_a * z) ** 2 + _num(p, "slicer_noise_v") ** 2, shot_v2_per_v=2 * _Q_C * z * t.noise_band_hz, dark_v=dark_a * z, wander=_corner(p, timebase(p)).wander_rms(1.0),
                clock_rj_ui=_num(p, "rx_clock_rj_ui"), offset_v=abs(_num(p, "slicer_offset_v")), settled_v=tuple(w * photodiode(p).responsivity_a_per_w * z for w in light_.rx_w), target=_num(p, "DER_0"))


#: UIs run before an estimate's bits, and the bits
_ESTIMATE_WARM, _ESTIMATE_BITS = 60, 1200
#: what sets the diode's light in time, and nothing after it does
_DRIVEN_BY = ("f_b", "M", "driver_type", "driver_device_table", "driver_r_bt_ohm", "driver_reserve", "package", "led_device", "led_diameter_m", "led_wavelength_m", "led_bias_a", "led_swing_a")


@functools.lru_cache(maxsize=4096)
def _diode_light(items: tuple) -> tuple:
    """The diode's light at 25 C on a piece of PRBS15, no noise and no jitter, and its bits: (W per sample, bits). What follows the diode is linear, so a search runs it once for every fiber and receiver."""
    from linkelf.blocks import Photodetector
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.profiles.design import design_profile

    p = micro_led_npo_profile(**dict(items))
    tb = timebase(p)
    tx, driver, led = (b.quiet() for b in _transmitter(p, tb))
    conf = configure(Link.chain(tx, driver, led, Photodetector("pd", tb, responsivity_a_per_w=1.0, shot_noise=False)), design_profile("optical", values={"n_levels": 2}))
    r = TimeDomainEngine().run(conf, Stimulus("PRBS15"), _ESTIMATE_WARM + _ESTIMATE_BITS + 48, record=("led",), seed=5, skip_ui=0)
    first, e = r.values["outputs"]["led"]
    power = np.abs(np.asarray(e).ravel()) ** 2
    return np.r_[np.full(int(first), power[0]), power], np.asarray(r.values["symbols"], dtype=int)


def _receiver_response(p: Profile, f: np.ndarray) -> np.ndarray:
    """The volts at the slicer per ampere of photocurrent, over its value at DC: the photodiode's transit and output circuit and the TIA."""
    pd, t = photodiode(p).photodetector("pd", timebase(p), r_sh_ohm=_num(p, "pd_shunt_ohm")), tia_design(p).realization
    port, *series = pd.output_circuit("pd_out")
    at = np.maximum(f, 1.0)
    h = t.circuit.network_transimpedance(at, network_norton(series, port).norton(at)) * (1.0 if t.post is None else t.post.response(at)) * pd.analog_transit(at)
    return h / h[0].real


@functools.lru_cache(maxsize=512)
def _path_response(items: tuple, n: int) -> np.ndarray:
    """The fiber's and the receiver's response on an ``n``-point FFT's frequencies, eight UIs late, so that nothing comes before its cause; nothing of it is left past six times the bit rate."""
    p = micro_led_npo_profile(**dict(items))
    fs, f_b = 1 / timebase(p).dt_s, _num(p, "f_b") * 1e9
    f = np.fft.rfftfreq(n, 1 / fs)
    k = int(np.searchsorted(f, 6 * f_b))
    out = np.zeros(f.size, dtype=complex)
    out[:k] = _fiber_response(p, f[:k]) * _receiver_response(p, f[:k]) * np.exp(-2j * np.pi * f[:k] * 8 / f_b)
    return out


#: what the path's response does not follow: the diode's drive, the losses given apart from the launch's, the target and the noises
_NOT_IN_THE_PATH = ("led_bias_a", "led_swing_a", "DER_0", "extra_loss_db", "margin_min_db", "slicer_noise_v", "slicer_offset_v", "pd_quantum_efficiency", "tx_rj_ui", "tx_dd_ui", "rx_clock_rj_ui", "ac_corner_hz", "ambient_c", "driver_type")


def estimate_db(p: Profile) -> float:
    """The margin of :func:`read_lane` from a short pattern and no transmitter's jitter, dB: a search's first look, within a few tenths of a decibel (the lane's tests). The diode's light is run once and kept (:func:`_diode_light`); the fiber and the receiver, linear in it, are taken in closed form."""
    law, q, m = led_law(p), light(p), int(_num(p, "M"))
    power, sym = _diode_light(tuple((k, p.value(k)) for k in _DRIVEN_BY))
    n = 1 << math.ceil(math.log2(power.size + 32 * m))
    h = _path_response(tuple((k, p.value(k)) for k in DESIGN if k not in _NOT_IN_THE_PATH), n)
    scale = law.light_factor(_ambient(p)) * 10 ** (-q.loss_db / 10) * photodiode(p).responsivity_a_per_w * _num(p, "tia_z_t_ohm")
    clean = scale * (np.fft.irfft(np.fft.rfft(power - power[0], n) * h, n) + power[0])
    k = np.arange(_ESTIMATE_WARM, _ESTIMATE_WARM + _ESTIMATE_BITS)
    c0 = int(np.argmax([clean[k * m + c] @ (2.0 * sym[k] - 1) for c in range(4 * m, 24 * m)])) + 4 * m
    phases = np.arange(c0 - m // 2, c0 + m // 2 + 1)
    window = sum(sym[k + j].astype(int) << (j + _pattern.BEFORE) for j in range(-_pattern.BEFORE, _pattern.AFTER + 1))
    taken = _pattern.Capture(clean, k[:, None] * m + phases[None, :], phases, sym[k], window, {}, m)
    return taken.read(**_receiver_noise(p, q, photodiode(p).dark_current_a)).loss_at(_num(p, "DER_0"))


@runs_already_tracked                     # as the count's
def read_lane(profile: Profile | None = None, *, corner: str = "nominal", seeds: int = 1) -> LaneReading:
    """The lane's bit error ratio against its received power (module notes)."""
    p = _profile(profile, corner)
    conf = configure(micro_led_npo_link(p, ac=False), p)
    q = light(p)
    tx = conf.link.blocks["tx"]
    taken = _pattern.capture(conf, {"driver": ("driver",), "transmitter's random jitter": {"tx": dataclasses.replace(tx, jitter_dd_ui=0.0)}},
                             {"tx": dataclasses.replace(tx, jitter_rj_ui=0.0)} if tx.jitter_dd_ui else None, seeds=seeds)
    pattern = taken.read(**_receiver_noise(p, q, float(conf.link.blocks["pd"].dark_current_a)))
    return LaneReading(pattern, q, _num(p, "DER_0"))


# ------------------------------------------------------------------ the power

def power_parts(profile: Profile | None = None, *, corner: str = "nominal") -> dict:
    """The lane's power by part, W: ``led``, ``driver`` (all its circuit takes beyond the diode's own), ``photodiode``, ``tia``, ``slicer`` (its latches and clock with it) and ``total``; ``driver_parts`` and ``slicer_parts`` name theirs."""
    p = _profile(profile, corner)
    d = driver_circuit(p).power_w()
    s = decision_power(_num(p, "f_b") * 1e9, int(_num(p, "rx_slices")), ClockedDevice.from_table(load_device_table(str(p.value("rx_device_table")))), summer_power_w=0.0, edges=False)
    pd = photodiode(p)
    parts = {"led": d["laser"], "driver": d["total"] - d["laser"], "photodiode": pd.bias_v * pd.responsivity_a_per_w * sum(light(p).rx_w) / 2, "tia": tia_design(p).power_w, "slicer": float(s.power_w)}
    return {**parts, "total": sum(parts.values()), "driver_parts": {k: v for k, v in d.items() if k not in ("laser", "total")}, "slicer_parts": {r.part: float(r.power_w) for r in s.rows}}


# ------------------------------------------------------------------ the operating point

def limits_kept(p: Profile) -> str | None:
    """Why the profile's point breaks a limit of the search, or None (:func:`operating_point`)."""
    top = led_law(p).current_density(_num(p, "led_bias_a") + _num(p, "led_swing_a") / 2)
    if top > _num(p, "led_density_max_a_per_m2") * (1 + 1e-9):
        return f"{top * 1e-7:.3g} kA/cm^2 in the bright level, past the {_num(p, 'led_density_max_a_per_m2') * 1e-7:.3g} its bandwidth is known to"
    mean = led_law(p).current_density(_num(p, "led_bias_a"))
    if mean > _num(p, "led_mean_density_max_a_per_m2") * (1 + 1e-9):
        return f"{mean * 1e-7:.3g} kA/cm^2 in the mean, past the {_num(p, 'led_mean_density_max_a_per_m2') * 1e-7:.3g} its life is known at"
    try:
        _optics(p)
    except UnrealizableResponse as e:
        return f"no such optics: {e}"
    try:
        driver_circuit(p)
    except (UnrealizableResponse, ValueError) as e:
        return f"no such driver: {e}"
    return None


def figures(p: Profile, r: LaneReading | None = None) -> dict:
    """One point's figures, plain numbers: the drive, the light, the reading's margin, sensitivity and eye, the noise at the slicer at the target, the energy a bit by part, pJ."""
    r = read_lane(p) if r is None else r
    c, w, f_b, q, law = driver_circuit(p), power_parts(p), _num(p, "f_b") * 1e9, r.light, led_law(p)
    i, s, margin = _num(p, "led_bias_a"), _num(p, "led_swing_a"), r.margin_db
    lo, hi = (float(law.steady(x).voltage_v) for x in (i - s / 2, i + s / 2))
    return {"driver_type": str(p.value("driver_type")), "target": r.target, "bias_a": i, "swing_a": s, "diameter_m": law.diameter_m, "density_a_per_m2": law.current_density(i), "pd_width_m": pd_width(p), "light_aperture": light_aperture(p), "tia_z_t_ohm": _num(p, "tia_z_t_ohm"), "led_bandwidth_hz": MicroLed("led", timebase(p), law, i, **LaserDriver("d", timebase(p), c).laser_port()).bandwidth_hz(),
            "supply_v": float(c.supply_v), "led_swing_v": hi - lo, "extinction_db": q.er_db, "launch_oma_dbm": q.launch_oma_dbm, "loss_db": q.loss_db, "rx_oma_dbm": q.rx_oma_dbm, "rx_mean_dbm": q.rx_mean_dbm,
            "mean_photocurrent_a": sum(q.rx_w) / 2 * photodiode(p).responsivity_a_per_w, "sensitivity_oma_dbm": q.rx_oma_dbm - margin, "margin_db": margin, "log10_ber": r.pattern.log10_ber(0.0),
            "eye_opening": r.pattern.opening, "eye_open_ui": r.pattern.open_ui, "tia_out_v": q.photocurrent_a * _num(p, "tia_z_t_ohm"), "noise_at_target_v": r.pattern.noise_v(margin if math.isfinite(margin) else 0.0),
            "pj_per_bit": {k: v / f_b * 1e12 for k, v in w.items() if not isinstance(v, dict)}}


#: what an estimate may give away against the reading (:func:`estimate_db`): added to the margin a search asks of it, dB
_ESTIMATE_ROOM_DB = 0.5
_SWING = 1.6


def _at_bias(p: Profile, bias_a: float) -> Profile:
    return changed(p, led_bias_a=float(bias_a), led_swing_a=float(_SWING * bias_a))


#: a search's biases: this ratio apart, down from the most the diode may carry, so that a diode's light is run for few of them
_BIAS_STEP = 1.05
#: what a search looks over: the diode's size from the smallest a bandwidth was published for, the TIA's transimpedance
SEARCH = {"diameters_m": tuple(x / 1e6 for x in (4, 5, 6, 7, 8, 9, 10, 12, 14, 17, 20, 25, 30, 40, 50)),
          "z_t_ohm": (300.0, 500.0, 700.0, 1e3, 1.5e3, 2e3, 3e3, 5e3, 7e3, 10e3, 15e3, 20e3, 30e3, 40e3, 60e3, 80e3, 100e3, 120e3, 150e3, 200e3, 300e3)}


def most_bias(p: Profile) -> float:
    """The most mean current this diode may carry at a swing of 1.6 times it, by the density limits, A."""
    law = led_law(p)
    return min(_num(p, "led_density_max_a_per_m2") * law.area_m2 / (1 + _SWING / 2), _num(p, "led_mean_density_max_a_per_m2") * law.area_m2)


def least_bias(p: Profile, *, room_db: float = _ESTIMATE_ROOM_DB, steps: int = 60) -> dict:
    """The least bias, its swing 1.6 times it, at which the lane has ``margin_min_db`` in hand by :func:`estimate_db` and ``room_db`` more, among :data:`_BIAS_STEP` steps down from the most its limits allow; that most where even it has not: ``{"bias_a", "estimate_db", "met", "at_most"}``,
    or ``{"why"}`` where nothing can be built."""
    want, top = _num(p, "margin_min_db") + room_db, most_bias(p)
    why = limits_kept(_at_bias(p, top))
    if why is not None:
        return {"why": why}

    @functools.lru_cache(maxsize=None)
    def over(k):
        e = estimate_db(_at_bias(p, top / _BIAS_STEP ** k))
        return (e if math.isfinite(e) else -20.0) - want

    if over(0) < 0:
        return {"bias_a": top, "estimate_db": over(0) + want, "met": False, "at_most": True}
    lo, hi = 0, int(steps)                                                      # the margin falls with the bias: met at lo, not at hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if over(mid) >= 0 else (lo, mid)
    return {"bias_a": top / _BIAS_STEP ** lo, "estimate_db": over(lo) + want, "met": True, "at_most": lo == 0}


#: what a TIA's design follows (:func:`tia_design`)
_TIA_KEYS = ("led_device", "led_wavelength_m", "led_width_m", "pd_device", "pd_shunt_ohm", "rx_device_table", "tia_z_t_ohm", "tia_bandwidth_hz", "tia_q", "tia_c_fixed_f", "tia_c_out_f", "tia_noise_excess", "f_b", "M")


def _tia_items(p: Profile, skip: tuple = ()) -> tuple:
    return (("pd_width_m", pd_width(p)), *((k, p.value(k)) for k in _TIA_KEYS if k not in skip))


def most_transimpedance(p: Profile, z_t_ohm) -> float | None:
    """The largest of some transimpedances these devices give on this photodiode, which is the quietest; None where they give none."""
    return _most_transimpedance(_tia_items(p, ("tia_z_t_ohm",)), tuple(z_t_ohm))


@functools.lru_cache(maxsize=256)
def _most_transimpedance(items: tuple, z_t_ohm: tuple) -> float | None:
    p = micro_led_npo_profile(**dict(items))
    for z in sorted(z_t_ohm, reverse=True):
        try:
            tia_design(changed(p, tia_z_t_ohm=float(z)))
        except UnrealizableResponse:
            continue
        return float(z)
    return None


def operating_point(profile: Profile | None = None, *, diameters_m=SEARCH["diameters_m"], z_t_ohm=SEARCH["z_t_ohm"], room_db: float = _ESTIMATE_ROOM_DB) -> dict:
    """The lane of least energy over the diode's size, each with a photodiode as wide as the light on it, the largest transimpedance the TIA's devices give there (:func:`most_transimpedance`) and the least bias that has the margin (:func:`least_bias`); where none has it, the one with the most margin.

    Returns ``{"met", "best": {"change", "estimate_db", "pj_per_bit"}, "edges": [...], "limits": [...], "points": [the same for each, "met" with it, or "why"]}``: ``edges`` says where the best point sits on the end of what was searched, which is no answer (:func:`edges_of`), ``limits`` which of its
    stated limits it stands at; the margin is the estimate's, for a reading to confirm."""
    p0, points = changed(profile), []
    for d in diameters_m:
        change = {"led_diameter_m": float(d), "tia_z_t_ohm": None}
        try:
            change["tia_z_t_ohm"] = z = most_transimpedance(changed(p0, led_diameter_m=float(d)), z_t_ohm)
            got = {"why": "no TIA of these devices on this photodiode"} if z is None else least_bias(changed(p0, **change), room_db=room_db)
        except UnrealizableResponse as e:
            got = {"why": str(e)}
        if "why" in got:
            points.append({"change": change, **got})
            continue
        change |= {"led_bias_a": got["bias_a"], "led_swing_a": _SWING * got["bias_a"]}
        points.append({"change": change, "estimate_db": got["estimate_db"], "met": got["met"], "at_most": got["at_most"], "pj_per_bit": power_parts(changed(p0, **change))["total"] / (_num(p0, "f_b") * 1e9) * 1e12})
    found = best_of(points)
    return {**found, **edges_of(found["best"], points, z_t_ohm), "points": points}


def best_of(points) -> dict:
    """The search's rule: the least energy among the points that have the margin, else the most margin."""
    built = [x for x in points if "why" not in x]
    ok = [x for x in built if x["met"]]
    return {"met": bool(ok), "best": min(ok, key=lambda x: x["pj_per_bit"]) if ok else max(built, key=lambda x: x["estimate_db"], default=None)}


def edges_of(best: dict | None, points, z_t_ohm) -> dict:
    """Whether a search's best point is an answer: ``edges``, the ends of the grid it sits on, where a wider grid may do better; ``limits``, the stated limits it stands at, which a wider grid does not move: the smallest diode a bandwidth was published for, the largest whose light the core can take at the launch's
    loss, the most current density."""
    if best is None:
        return {"edges": [], "limits": []}
    c, edges, limits = best["change"], [], []
    searched, built = ([x["change"]["led_diameter_m"] for x in some] for some in (points, [x for x in points if "why" not in x]))
    if c["led_diameter_m"] >= max(searched):
        edges.append("the largest diode searched")
    elif c["led_diameter_m"] >= max(built):
        limits.append("the largest diode that can be built, of those searched")
    if c["led_diameter_m"] <= min(searched):
        (limits if min(searched) <= SEARCH["diameters_m"][0] else edges).append("the smallest diode " + ("a bandwidth was published for" if min(searched) <= SEARCH["diameters_m"][0] else "searched"))
    if c["tia_z_t_ohm"] >= max(z_t_ohm):
        edges.append("the largest transimpedance searched")
    if best["at_most"]:
        limits.append("the most current density its data and its life are known to")
    return {"edges": edges, "limits": limits}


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
    return configure(micro_led_npo_link(q, settings=s), q)


def _count_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float, n_symbols: int, seed: int = 1):
    from linkelf.system._designs import _counted as C

    return _count(_at_power(profile, settings, x_db), profile, n_symbols, seed, max(_num(profile, "DER_0"), C.COUNT_FLOOR))[0]


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None, n_symbols: int = 200_000, seed: int = 1):
    """The lane's run in the time-domain engine against ``DER_0``: read for its phase and threshold where ``settings`` is None, and counted at its own power. The verdict is then
    the reading's (:func:`~linkelf.system._designs.vcsel_npo.verdict_of`), but for a count that proves a fail; at ``settings`` given nothing is read, and it is the count's."""
    from linkelf.system.run import SystemResult

    if engine.name != "time_domain":
        raise ValueError(f"the micro-LED lane runs in the time-domain engine, not {engine.name!r}")
    p, target = profile, _num(profile, "DER_0")
    values: dict = {}
    if settings is None:
        r = read_lane(p)
        settings = receiver_settings(p, r)
        values["reading"] = figures(p, r)
    settings = dict(settings)
    at = configure(micro_led_npo_link(p, settings=settings), p)
    c, r_td = _count(at, p, n_symbols, seed, target)
    values.update({"target": target, "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval, "statement": c.text, "error_ratio": c.verdict, "power": light(p)._asdict(), "power_w": power_parts(p)})
    verdict = c.verdict.verdict
    if "reading" in values:
        values["verdict_basis"] = "the reading, bit by bit, at the lane's own received power"
        verdict = "fail" if verdict == "fail" else verdict_of(r.margin_db)
    return SystemResult(values, {}, r_td.provenance, settings=settings, link=at, verdict=verdict, target=target, search={})


def _build(profile: Profile, *, corner: str | None = "nominal", part: str = "link", ac: bool = True) -> Link:
    return micro_led_npo_link(profile, corner=corner or "nominal", ac=ac)


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    return receiver_settings(profile, read_lane(profile))


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("micro_led_npo", _build, corners=tuple(CORNERS), variants={"link": {"ac": True}}, run=_run, run_options=("n_symbols", "seed"), settings=_found, count_at_power=_count_at_power,
                  rebuilt_with=(), run_settings=(), reading=True)     # given settings, its run counts and does not read
