"""One 4 Gb/s NRZ lane of a wide, slow optical link: a blue micro-LED driven directly, 10 m of multimode fiber, a lateral silicon photodiode with its TIA beside it, no equalizer.

A design profile (kind ``"design"``) for exploration: no standard fits such a lane, so nothing here is judged for compliance. What the lane is built from are device models, each with its own published, fitted or assumed figures, and this profile names them and holds what
joins them:

- the diode: an entry of :mod:`linkelf.profiles.micro_led` made in this design's size, its carriers' equations in the run;
- its driver, one of the two circuits of :mod:`linkelf.core.signal.analog.laser_driver_circuit`, derived from the swing on this diode: a CMOS stage in voltage mode, or a steered current;
- the fiber: one 50 um graded-index multimode fiber to a diode, an entry of :mod:`linkelf.profiles.multimode_fiber`, every colour of the diode's light with its own delay in each of its mode groups;
- the photodiode: a lateral entry of :mod:`linkelf.profiles.photodiode`, as wide as a lens makes the light;
- the TIA: its circuit's devices from a device table, on that photodiode's few femtofarads.

:func:`~linkelf.system.build.build_link` builds the lane by the builder the profile names, and its run is :func:`~linkelf.system.run.run_system`'s (the time-domain engine only).

**The clock.** Such links forward a clock on a lane of its own. One lane has none to simulate: the sampler's clock is ideal but for a stated random jitter.

**Its values** (:data:`DESIGN`): ``(value, unit, status, source)``, the status one of :data:`STATUSES`: ``solved`` a value a search of the design finds; ``published``; ``derived``; ``assumption``; ``design`` the example's own choice.

**The diode** is a 2025-class one, fitted to one published slide's picture of its response.

**The fiber** is LinkElf's choice, a standard one with a data sheet, sold for 850 nm. The published link's cable is of illumination fibers, one 50 um fiber to a beam, whose index profile and aperture its slides do not give; corner ``illumination_fiber`` is a step-index fiber sold for that use, as an example of the class.

**Corners** (:data:`CORNERS`): the lane as it stands, for 1e-12 with no error correction; ``light_fec``, for the 1.3e-7 a light code across the channels (:data:`LIGHT_CODE`) brings to 1e-12; ``corrected``, for a host whose error correction takes 2e-4; the steered driver and the illumination fiber at the first two.
Each target has its own solved diode size, bias and TIA, at 25 C, for the fiber and the launch assumed below; what they become under other assumptions is in the record.

**The light code.** Its bits come from different channels, so their errors are taken as independent, and its threshold is worked out here (:func:`~linkelf.core.analysis.error_ratio.ber_for_hamming_ber`): its source uses it to mask a failed channel, on top of the host's code, and gives none. It adds 6 channels to 40, so a bit of payload costs 46/40 of a lane's.
The code's own logic is in no figure.

**The optics.** The launch's loss is what the published link's 3 uW leave of this diode's light, taken as measured before any fiber; the slide does not say. No optics make light brighter, so a diode too large for the core at that loss is refused. At the far end a lens images the core onto the photodiode, smaller by the light's aperture over the lens's.

Left out, and so not in any figure: crosstalk between channels, the spread from channel to channel, the lenses (a loss stands for them), the clock's channel, aging, and heat in the diode.
"""

from __future__ import annotations

from linkelf.core.analysis.error_ratio import ber_for_hamming_ber
from linkelf.core.noise.declarations import OwnNoise
from linkelf.profiles.base import Profile
from linkelf.profiles.design import design_profile

__all__ = ["MICRO_LED_NPO", "STATUSES", "LIGHT_CODE", "DESIGN", "CORNERS", "micro_led_npo_profile", "corner_values"]

#: the profile's name
MICRO_LED_NPO = "nrz-4g-micro-led-npo"
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("solved", "published", "derived", "assumption", "design")

#: a light code across the channels, published for such a link: 40 channels of data and 6 of parity, a single error corrected in every 46 bits (K. Benyahya et al., MOSAIC, SIGCOMM 2025, section 4.1, which uses it to mask a failed channel, on top of the host's code)
LIGHT_CODE = {"data": 40, "parity": 6}

_OWN = "LinkElf's 4 Gb/s micro-LED lane for exploration, the design's own"
_P21 = "B. Pezeshki et al., paper F3A.1, OFC 2021"
_P22 = "B. Pezeshki, CS MANTECH 2022"
_SLIDES = "slides on micro-LED interconnects, workshop at Hot Interconnects, August 2025"
_SHEET = "an illumination fiber's data sheet, 2021: step index, 50 um"
_SOLVED = "found by the design's search (operating_point): "

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (4.0, "GBd", "published", _SLIDES + ": 4 Gb/s a channel"),
    "L": (2, "", "published", _P22 + ": on-off"),
    "DER_0": (1e-12, "", "design", "no error correction; the corner 'corrected' takes 2e-4"),
    "M": (32, "", "design", "samples per UI, the time domain's default"),
    "margin_min_db": (2.0, "dB", "design", _OWN + ": the received power the search leaves in hand at the target, for what the lane does not model"),
    # the transmitter
    "tx_rj_ui": (0.005, "UI", "assumption", "the clock's random jitter on each edge, RMS, 1.25 ps"),
    "tx_dd_ui": (0.01, "UI", "assumption", "its bounded jitter, +-0.01 UI, 2.5 ps either way"),
    # the driver
    "driver_type": ("push-pull", "", "design", "'push-pull', a CMOS stage in voltage mode at the diode's cathode, or 'current steering', a pair that steers a tail"),
    "driver_device_table": ("example_finfet", "", "design", "the device table its circuit is derived from (linkelf.devices); " + _SLIDES + " shows a 16 nm FinFET transceiver"),
    "driver_r_bt_ohm": (float("inf"), "ohm", "design", "the steering driver's back termination: none, at this rate"),
    "driver_reserve": (1.0, "", "design", "what the push-pull stage's pull-down can give as an edge starts, over the bright level's current: enough, on an edge of a fifth of a unit interval"),
    "package": ("flip_chip_bump", "", "design", "what joins driver and diode: a bonded pillar (linkelf.profiles.vcsel.laser_package)"),
    # the diode
    "led_device": ("blue_2025_slides", "", "design", "the catalogue's wafer (linkelf.profiles.micro_led): a 2025-class diode, fitted to one published slide's picture of its response"),
    "led_diameter_m": (10e-6, "m", "solved", _SOLVED + "of 4 to 50 um; 4 um is the smallest a bandwidth was published for"),
    "led_wavelength_m": (430e-9, "m", "published", _P22 + ": centred at 430 nm"),
    "led_width_m": (20e-9, "m", "published", _P22 + ": about 20 nm, the spectrum's full width. The fiber's spreading goes with it"),
    "led_bias_a": (0.00095405, "A", "solved", _SOLVED + "the mean current"),
    "led_swing_a": (0.0015265, "A", "design", "the current's swing, peak to peak, settled: 1.6 times the bias"),
    "led_density_max_a_per_m2": (9e7, "A/m^2", "published", _P21 + ": its bandwidth is shown to 9 kA/cm^2, which the bright level keeps to"),
    "led_mean_density_max_a_per_m2": (8e7, "A/m^2", "published", _SLIDES + ": 8 kA/cm^2 at 80 C, called four times the operating current, over the 7,100 hours its chart shows; the mean keeps to it"),
    # the light's path
    "launch_loss_db": (None, "dB", "derived", "diode to the fiber's cores. None: one rule for every diode, what its own light in the published link leaves: the mean light of a diode of led_reference_m swung about received_at_a, over received_w, less rx_coupling_loss_db and the loss of received_through_m of fiber"),
    "received_w": (3e-6, "W", "published", _SLIDES + ": 3 uW received at 4 Gb/s"),
    "received_at_a": (250e-6, "A", "published", _SLIDES + ": from a diode at 250 uA"),
    "received_through_m": (0.0, "m", "assumption", "the fiber those 3 uW had crossed. The slide does not say. None leaves all the loss to the launch, and makes the receiver here 2.5 to 3 dB better than that link's; 10 m of this fiber makes the two receivers alike and leaves the launch 1.4 dB less"),
    "led_reference_m": (4e-6, "m", "assumption", "the size of the slide's diode, which it does not say; from 4 to 10 um the light at 250 uA moves by 0.4 dB or less"),
    "rx_coupling_loss_db": (2.0, "dB", "assumption", "fiber to photodiode"),
    "extra_loss_db": (0.0, "dB", "design", "loss added in the fiber's path: what moves the received power"),
    "fiber": ("graded index", "", "design", "'graded index', the standard fiber of fiber_device, or 'step index', an illumination fiber (the fiber_step rows)"),
    "fiber_device": ("om4", "", "design", "the catalogue's fiber (linkelf.profiles.multimode_fiber), sold for 850 nm, used at 430 with every mode filled: LinkElf's choice, not the published cable's. Its glasses: I. H. Malitson (1965) and J. W. Fleming (1984)"),
    "fiber_core_m": (50e-6, "m", "published", _SLIDES + ": 331 illumination fibers of 50 um, one beam to a fiber"),
    "fiber_length_m": (10.0, "m", "published", _P22 + ": about 10 m at 4 Gb/s a channel; the maker's slides of 2023 say less than 10 m"),
    "fiber_loss_db_per_m": (0.14, "dB/m", "assumption", "no source found prints it at 430 nm for such a fiber. Rayleigh's scattering alone is 0.04, from 2.3 dB/km at 850 nm by the fourth power; the rest is left for the germania's ultraviolet absorption. The illumination fiber's data sheet: up to 0.55 at 450 nm"),
    "fiber_step_aperture": (0.55, "", "published", _SHEET + ": its numerical aperture; the light fills no more of it than the launch's loss asks"),
    "fiber_step_germania": (0.5, "", "assumption", "a stand-in for its core's glass, which the sheet does not name: it gives -1,470 ps/(nm km) at 430 nm, as a crown glass of index 1.62 does. A borosilicate crown has -1,110, a flint of the same index -3,100"),
    "ambient_c": (25.0, "C", "design", "the temperature its diode's light is taken at; no other is published for this diode, so every margin is for 25 C. The driver and the receiver stay at their tables' temperature"),
    # the receiver
    "pd_device": ("silicon_430nm_15um", "", "design", "the catalogue's lateral entry (linkelf.profiles.photodiode)"),
    "pd_shunt_ohm": (1e9, "ohm", "assumption", "the diode's shunt resistance"),
    "pd_quantum_efficiency": (1.0, "", "assumption", "carriers collected for each photon taken in the silicon between the fingers: all. It gives 0.21 A/W with the films and the fingers' shade. " + _P22 + "'s about 1 uA, against the highest power its chart shows, 9.3 uW, would be 0.11: half as much, whatever its light lost on the way in it"),
    "rx_lens_aperture": (0.5, "", "assumption", "the lens between fiber and photodiode, which brings the 50 um core's light onto a smaller photodiode: the maker's photodiode arrays are lensed (its slides of 2023), its aperture is not given. 0: no lens, and a photodiode as wide as the core"),
    "pd_width_m": (None, "m", "derived", "None: as wide as the light on it, the core's image through that lens; one narrower is refused. " + _P22 + "'s is 15 um across"),
    "rx_device_table": ("example_finfet", "", "design", "the device table the TIA and the slicer are sized from"),
    "tia_z_t_ohm": (80000.0, "ohm", "solved", _SOLVED + "the largest of 0.3 to 300 kohm its devices give on this photodiode: the whole DC transimpedance"),
    "tia_bandwidth_hz": (3e9, "Hz", "design", "three quarters of the rate, the usual for on-off keying"),
    "tia_q": (2 ** -0.5, "", "design", "the loop's Q: a Butterworth response"),
    "tia_c_fixed_f": (2e-15, "F", "assumption", "the wire to a photodiode on the TIA's own chip, as " + _P22 + "'s is. A photodiode on another chip brings a bump's or a pad's 10 fF and more"),
    "tia_c_out_f": (5e-15, "F", "assumption", "the slicer and its wire"),
    "tia_noise_excess": (3.75, "", "assumption", "the amplifier's noise over its devices' ideal, the class's published CMOS front ends' (linkelf.core.signal.analog.tia_circuit.MultiStageTia)"),
    "ac_corner_hz": (1e5, "Hz", "assumption", "the loop that takes the photocurrent's mean out, as a first-order high-pass"),
    "slicer_noise_v": (1e-3, "V", "assumption", "the slicer's input noise, RMS, which its power is sized for (linkelf.system.receiver_power)"),
    "slicer_offset_v": (0.0, "V", "design", "what is left of a slicer's offset after its trim, either way; 0: a perfect trim"),
    "rx_slices": (2, "", "design", "two slicers, each at half the rate: one clock's half cycle is too short for one"),
    "rx_clock_rj_ui": (0.005, "UI", "assumption", "the forwarded clock's random jitter at the sampler, RMS"),
}

_LIGHT = {"DER_0": ber_for_hamming_ber(1e-12, **LIGHT_CODE), "led_diameter_m": 9e-06, "tia_z_t_ohm": 80000.0, "led_bias_a": 0.00063577, "led_swing_a": 0.0010172}
_CORRECTED = {"DER_0": 2e-4, "led_diameter_m": 6e-06, "tia_z_t_ohm": 80000.0, "led_bias_a": 0.00037866, "led_swing_a": 0.00060586}
_ILLUMINATION = {"fiber": "step index", "fiber_loss_db_per_m": 0.55}
#: the corners: ``{corner: {name: value}}``, the nominal design first
CORNERS = {
    "nominal": {},
    "light_fec": dict(_LIGHT),
    "corrected": dict(_CORRECTED),
    "steering": {"driver_type": "current steering", "led_diameter_m": 1e-05, "tia_z_t_ohm": 80000.0, "led_bias_a": 0.0012176, "led_swing_a": 0.0019482},
    "steering_light_fec": {"driver_type": "current steering", "DER_0": _LIGHT["DER_0"], "led_diameter_m": 7e-06, "tia_z_t_ohm": 80000.0, "led_bias_a": 0.00076148, "led_swing_a": 0.0012184},
    "illumination_fiber": {**_ILLUMINATION, "led_diameter_m": 1.4e-05, "tia_z_t_ohm": 150000.0, "led_bias_a": 0.0076967, "led_swing_a": 0.012315},
    "illumination_fiber_light_fec": {**_ILLUMINATION, "DER_0": _LIGHT["DER_0"], "led_diameter_m": 1.2e-05, "tia_z_t_ohm": 150000.0, "led_bias_a": 0.0042197, "led_swing_a": 0.0067515},
}


def micro_led_npo_profile(*, corner: str = "nominal", **design) -> Profile:
    """The micro-LED lane's profile (module notes).

    Parameters
    ----------
    corner : str, default "nominal"
        A name of :data:`CORNERS`.
    **design
        A value of :data:`DESIGN` to change, given last, over the corner's, by its name (``fiber_length_m=20.0``, say).

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`MICRO_LED_NPO`, and its builder. Each value's source is its status and its source.

    Raises
    ------
    ValueError
        An unknown corner, or a name that is not one of :data:`DESIGN`.

    Examples
    --------
    >>> p = micro_led_npo_profile()
    >>> p.kind, p.value("f_b"), p.value("fiber_length_m"), p.parameters["fiber_core_m"].source.split(":")[0]
    ('design', 4.0, 10.0, 'published')
    >>> micro_led_npo_profile(corner="corrected").value("DER_0")
    0.0002
    """
    unknown = sorted(set(design) - set(DESIGN))
    if unknown:
        raise ValueError(f"not values of the micro-LED lane: {unknown}; they are {sorted(DESIGN)}")
    at_corner, values = corner_values(corner), {}
    for k, (v, unit, status, source) in DESIGN.items():
        changed, cornered = k in design, k in at_corner
        values[k] = (design[k] if changed else at_corner.get(k, v), unit, f"{'design' if changed or cornered else status}: {'changed from the design' if changed else f'the {corner} corner' if cornered else source}")
    values["noise_through"] = (("tia",), "", "the TIA's own noise, its circuit's, placed at its output")
    return design_profile(MICRO_LED_NPO, values=values, noise=(OwnNoise("tia"),), noise_set="physical", source=_OWN, builder="micro_led_npo")


def corner_values(corner: str) -> dict:
    """The values a corner changes (:data:`CORNERS`).

    Raises
    ------
    ValueError
        An unknown corner.
    """
    if corner not in CORNERS:
        raise ValueError(f"no corner {corner!r}; the corners are {list(CORNERS)}")
    return dict(CORNERS[corner])
