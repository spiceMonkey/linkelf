"""One 32 Gb/s NRZ lane of a parallel near-package or co-packaged optical link: a 1060 nm micro-VCSEL driven directly, 50 m of multimode fiber
made for 1060 nm, a surface-illuminated photodiode and a shunt-feedback TIA.

A design profile (kind ``"design"``) for exploration: no standard fits such a lane, so nothing here is judged for compliance. What the lane is
built from are device models, each with its own published or assumed figures, and this profile names them and holds what joins them:

- the laser: an entry of :mod:`linkelf.profiles.vcsel` (W. Zhang and M. Hu's 3 um device), its rate equations in the run;
- its driver, one of the two circuits of :mod:`linkelf.core.signal.analog.laser_driver_circuit`, derived from the swing on this laser through its package,
  a bump or a bond wire; nothing of the driver is written here but the choices;
- the fiber: an entry of :mod:`linkelf.profiles.multimode_fiber`, or a single-mode one;
- the photodiode: an entry of :mod:`linkelf.profiles.photodiode`, by its layers;
- the TIA: its circuit's devices from a device table, on that photodiode's capacitance.

:func:`~linkelf.system.build.build_link` builds the lane by the builder the profile names, and its run is :func:`~linkelf.system.run.run_system`'s (the
time-domain engine only).

**The clock.** Such links forward a clock on a lane of its own. One lane has none to simulate: the sampler's clock is ideal but for a stated random jitter.

**Its values** (:data:`DESIGN`): ``(value, unit, status, source)``, the status one of :data:`STATUSES`: ``solved`` a value a search of the design finds,
the steering driver's termination and coil and the TIA's transimpedance and bandwidth; ``published``;
``derived``; ``assumption``; ``design`` the example's own choice, the laser's bias and swing among them.

**Its operating point.** The laser runs at 5 mA with 3.4 mA peak to peak, a choice: the lane keeps 8.4 dB there, and 5.3 dB with the slowness one published eye asks for. The search's own answer, the least energy
with 3 dB in hand, is the corner ``least_energy``, 4.5 mA with 2.3 mA: a sixth less energy, and less than a decibel left with that slowness.

**Corners** (:data:`CORNERS`): the nominal lane through a bond wire; the current-steering driver at the nominal point (``steering_same_drive``); each driver's least-energy point, through a bump and a wire (``least_energy``,
``least_energy_wire``, ``steering_bump``, ``steering_wire``); the stress lane, the nominal one with a pole in the drive that no device of it has; the laser's response read the other way; and the wrong or the other fiber.

**How far its margin is to be trusted.** The models meet 10 of 18 comparisons with published links, and each of the 8 misses is in the models' favour. With the slowness one published eye asks for (the corner ``slow_drive``)
the nominal lane keeps 5.3 of its 8.4 dB. The lane is plausible; its margin is not shown.

Left out, and so not in any figure: crosstalk between lanes, the spread from lane to lane, skew, the clock's lane, mode partition noise, light reflected back
into the laser, aging, and what the hot laser does to its own threshold (its device has no published figure for it).
"""

from __future__ import annotations

from linkelf.core.noise.declarations import OwnNoise
from linkelf.profiles.base import Profile
from linkelf.profiles.design import design_profile

__all__ = ["VCSEL_NPO", "STATUSES", "DESIGN", "CORNERS", "vcsel_npo_profile", "corner_values"]

#: the profile's name
VCSEL_NPO = "nrz-32g-vcsel-npo-mmf"
#: what kind of value a row of :data:`DESIGN` is (module notes)
STATUSES = ("solved", "published", "derived", "assumption", "design")

_OWN = "LinkElf's 32 Gb/s micro-VCSEL lane for exploration, the design's own"
_ZHANG = "W. Zhang, M. Hu, 'Co-Packaged Optics Using Backside-Emitting VCSEL Arrays and Multicore Fiber', OCP Global Summit, 2026"
_SIMPANEN = "E. Simpanen et al., J. Lightwave Technol. 37(13), 2963 (2019)"
_SOLVED = "found by the design's search: "
_CHOSEN = "the design's choice for its margin against slowness; the search's least-energy point is the corner least_energy"

#: Every value of the design: ``{name: (value, unit, status, source)}`` (module notes).
DESIGN = {
    # the signal and the target
    "f_b": (32.0, "GBd", "published", _ZHANG + ": 32 Gb/s NRZ a lane"),
    "L": (2, "", "published", _ZHANG + ": NRZ"),
    "DER_0": (1e-12, "", "design", "no error correction, as a die-to-die or a short memory link asks"),
    "M": (32, "", "design", "samples per UI, the time domain's default"),
    "jitter_reserve": (1.5, "", "design", _OWN + ": the times its jitter at which the point the search takes must still reach the target, since light in hand says nothing of an eye that jitter closes"),
    "margin_min_db": (3.0, "dB", "design", _OWN + ": the received power the search leaves in hand at the target, for what the lane does not model"),
    # the transmitter
    "tx_rj_ui": (0.01, "UI", "assumption", "the serializer's random jitter on each edge, RMS, 0.31 ps"),
    "tx_dd_ui": (0.02, "UI", "assumption", "the serializer's bounded jitter, +-0.02 UI, 0.63 ps either way"),
    # the driver
    "driver_type": ("push-pull", "", "design", "'push-pull', a CMOS stage at the laser's cathode, or 'current steering', a pair that steers a tail"),
    "driver_device_table": ("example_finfet", "", "design", "the device table its circuit is derived from (linkelf.devices), a FinFET's as published for its class"),
    "driver_bright_v": (None, "V", "design", "where the push-pull stage's output stands in the bright level, which sets its widths and its rail; None: the least power that carries the levels"),
    "driver_r_bt_ohm": (100.0, "ohm", "solved", _SOLVED + "the steering driver's back termination at its least-energy point; inf: none"),
    "driver_peaking_h": (9e-10, "H", "solved", _SOLVED + "the steering driver's coil in series with its termination, one inductor of 0.2 to 0.9 nH, at the same point"),
    "driver_split": (None, "", "design", "the steering driver's cascodes: True two, False one, None what takes the least power"),
    "extra_pole_hz": (None, "Hz", "design", "a first-order pole in the laser's drive that no device of the lane has: a stand-in for a set-up's slowness, as the published 40 Gb/s eye of " + _SIMPANEN + " asks for; None: none"),
    "package": ("flip_chip_bump", "", "design", "what joins driver and laser: 'flip_chip_bump', a copper pillar as " + _ZHANG + " has, or 'wirebond' (linkelf.profiles.vcsel.laser_package)"),
    # the laser
    "laser_device": ("micro_1060nm_3um", "", "design", "the catalogue's entry (linkelf.profiles.vcsel); 'micro_1060nm_3um_electrical' reads the published response's dB the other way"),
    "laser_bias_a": (5e-3, "A", "design", "the mean current; " + _CHOSEN),
    "laser_swing_a": (3.4e-3, "A", "design", "the current's swing, peak to peak, settled; " + _CHOSEN),
    "laser_current_max_a": (7e-3, "A", "published", _ZHANG + ": its light, voltage and response are shown to 7 mA; no current past it is taken"),
    "laser_bias_min_a": (4e-3, "A", "published", _ZHANG + ": its response is shown from 4 to 7 mA; no bias below it is taken"),
    "laser_junction_max_c": (70.0, "C", "published", _ZHANG + ": below 70 C, simulated; reached here from the 25 C its figures are taken at"),
    "laser_capacitance_f": (None, "F", "design", "None: the entry's own 40 fF, which is assumed"),
    "laser_thermal_resistance_k_per_w": (None, "K/W", "design", "None: the entry's own 2,000, which is assumed"),
    "laser_rin_extra_db": (0.0, "dB", "design", "noise added on the laser's own computed RIN, by its spectrum"),
    "extinction_min_db": (2.9, "dB", "design", _OWN + ": the least extinction ratio the search takes, 3 dB to the nearest swing of its grid, so that the light's mean is not wasted"),
    # the light's path
    "launch_loss_db": (1.5, "dB", "assumption", "laser to fiber through its lens; " + _SIMPANEN + " reached 73 %, 1.4 dB, into a single-mode fiber"),
    "alignment_loss_db": (1.0, "dB", "published", _ZHANG + ": less than 1 dB for +-5 um and +-0.05 degrees, taken whole, both ends together"),
    "rx_coupling_loss_db": (1.0, "dB", "assumption", "fiber to photodiode through its lens"),
    "extra_loss_db": (0.0, "dB", "design", "loss added in the fiber's path: what moves the received power"),
    "fiber": ("made_for_1060nm", "", "design", "the catalogue's entry (linkelf.profiles.multimode_fiber), or 'single_mode'"),
    "fiber_length_m": (50.0, "m", "design", _OWN + ": across a row of racks"),
    "smf_attenuation_db_per_km": (0.77, "dB/km", "published", _SIMPANEN),
    "smf_zero_dispersion_wavelength_nm": (1313.0, "nm", "assumption", "G.652 glass; with the slope below, " + _SIMPANEN + "'s -31 ps/(nm km) at 1060 nm"),
    "smf_zero_dispersion_slope_ps_per_nm2_km": (0.0865, "ps/(nm^2 km)", "derived", "from -31 ps/(nm km) at 1060 nm"),
    # the receiver
    "pd_device": ("ingaas_1060nm_30ghz", "", "design", "the catalogue's entry (linkelf.profiles.photodiode)"),
    "pd_responsivity_a_per_w": (None, "A/W", "design", "None: from the entry's layers, 0.57"),
    "pd_shunt_ohm": (1e6, "ohm", "assumption", "the diode's shunt resistance"),
    "rx_package": ("flip_chip_bump", "", "design", "what joins photodiode and TIA, the laser's pillar: its values from linkelf.profiles.vcsel.laser_package"),
    "rx_device_table": ("example_finfet", "", "design", "the device table the TIA and the slicers are sized from"),
    "tia_z_t_ohm": (500.0, "ohm", "solved", _SOLVED + "the whole DC transimpedance"),
    "tia_bandwidth_hz": (18e9, "Hz", "solved", _SOLVED + "its -3 dB bandwidth on this photodiode"),
    "tia_q": (2 ** -0.5, "", "design", "the loop's Q: a Butterworth response"),
    "tia_stages": (0, "", "design", "gain stages after the loop"),
    "tia_c_fixed_f": (5e-15, "F", "assumption", "the TIA's input wiring beside its gate and its pad"),
    "tia_c_out_f": (20e-15, "F", "assumption", "what it drives: the slicers and their wire"),
    "tia_noise_excess": (3.75, "", "assumption", "the amplifier's noise over its devices' ideal, the class's published CMOS front ends' (linkelf.core.signal.analog.tia_circuit.MultiStageTia)"),
    "tia_out_max_v": (0.4, "V", "assumption", "the TIA's output swing at most, peak to peak, half its supply; no compression is modelled below it"),
    "ac_corner_hz": (1e6, "Hz", "assumption", "the loop that takes the photocurrent's mean out, as a first-order high-pass"),
    "slicer_noise_v": (1e-3, "V", "assumption", "a slicer's input noise, RMS, which the slicers' power is sized for (linkelf.system.receiver_power)"),
    "slicer_offset_v": (0.0, "V", "design", "what is left of a slicer's offset after its trim, either way; 0: a perfect trim"),
    "rx_slices": (4, "", "design", "the receiver's interleaved slicers, each at a quarter of the rate"),
    "rx_clock_rj_ui": (0.01, "UI", "assumption", "the forwarded clock's random jitter at the sampler, RMS, 0.31 ps; the clock is ideal otherwise"),
}

#: the corners: ``{corner: {name: value}}``, the nominal design first
CORNERS = {
    "nominal": {},
    "push_pull_wire": {"package": "wirebond"},
    "least_energy": {"laser_bias_a": 4.5e-3, "laser_swing_a": 2.3e-3},                          # the search's own answer: the least energy with the margin asked
    "least_energy_wire": {"package": "wirebond", "laser_bias_a": 4.5e-3, "laser_swing_a": 2.3e-3},
    "steering_same_drive": {"driver_type": "current steering", "driver_r_bt_ohm": 75.0, "driver_peaking_h": 6e-10, "driver_split": True},       # its least power near its widest eye, at the nominal bias and swing
    "steering_bump": {"driver_type": "current steering", "laser_bias_a": 4e-3, "laser_swing_a": 2e-3},
    "steering_wire": {"driver_type": "current steering", "package": "wirebond", "laser_bias_a": 4e-3, "laser_swing_a": 2e-3, "driver_peaking_h": 9e-10},
    "slow_drive": {"extra_pole_hz": 12e9},                     # the stress lane: the slowness a published 40 Gb/s eye asks for, a stand-in
    "electrical_reading": {"laser_device": "micro_1060nm_3um_electrical"},
    "single_mode": {"fiber": "single_mode"},
    "om4": {"fiber": "om4"},                                   # a fiber made for 850 nm: the wrong one
}


def vcsel_npo_profile(*, corner: str = "nominal", **design) -> Profile:
    """The micro-VCSEL lane's profile (module notes).

    Parameters
    ----------
    corner : str, default "nominal"
        A name of :data:`CORNERS`.
    **design
        A value of :data:`DESIGN` to change, given last, over the corner's, by its name (``fiber_length_m=100.0``, say).

    Returns
    -------
    Profile
        kind ``"design"``, named :data:`VCSEL_NPO`, and its builder. Each value's source is its status and its source.

    Raises
    ------
    ValueError
        An unknown corner, or a name that is not one of :data:`DESIGN`.

    Examples
    --------
    >>> p = vcsel_npo_profile()
    >>> p.kind, p.value("f_b"), p.value("DER_0"), p.parameters["package"].source.split(":")[0]
    ('design', 32.0, 1e-12, 'design')
    >>> vcsel_npo_profile(corner="slow_drive").value("extra_pole_hz")
    12000000000.0
    """
    unknown = sorted(set(design) - set(DESIGN))
    if unknown:
        raise ValueError(f"not values of the micro-VCSEL lane: {unknown}; they are {sorted(DESIGN)}")
    at_corner, values = corner_values(corner), {}
    for k, (v, unit, status, source) in DESIGN.items():
        changed, cornered = k in design, k in at_corner
        values[k] = (design[k] if changed else at_corner.get(k, v), unit, f"{'design' if changed or cornered else status}: {'changed from the design' if changed else f'the {corner} corner' if cornered else source}")
    values["noise_through"] = (("tia",), "", "the TIA's own noise, its circuit's, placed at its output")
    return design_profile(VCSEL_NPO, values=values, noise=(OwnNoise("tia"),), noise_set="physical", source=_OWN, builder="vcsel_npo")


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
