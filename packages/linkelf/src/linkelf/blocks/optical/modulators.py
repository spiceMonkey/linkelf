"""External modulators on the field: the Mach-Zehnder and the micro-ring.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.linear import ConvolutionFIR, RationalFilter
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.operators.sampled_filters import sos_response
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.microring import (_REGIME_NEEDED, RingFigures, RingRates, RingThermal, micro_ring_new, micro_ring_read,
                                                   micro_ring_read_thermal,
                                                   ring_figures, ring_rates, ring_rates_from_q, ring_round_trip_s,
                                                   ring_small_signal_response, ring_through_transmission)
from linkelf.core.signal.optical.depletion import (PhaseShifter, PhaseTable, arm_loss_db, arm_phase_rad, depletion_coordinate,
                                                   depletion_mach_zehnder_transmission, phase_shifter_v_pi, series_push_pull_split)
from linkelf.core.signal.optical.modulators import mach_zehnder_transmission
from linkelf.core.types import Chunk, Response, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_FIELD_UNIT, _OpticalPower, _PowerReport, _check_grid, _electrical_filter, _electrical_run,
                                           _electrical_stage, _filtered, _pole)

__all__ = ["MachZehnder", "DepletionMachZehnder", "MicroRing"]


def _carrier(name: str, settings, drive: Chunk) -> Chunk:
    """The carrier the side chain gave for this chunk; a block with none is refused."""
    got = [s.value for s in settings if s.name == "carrier"]
    if not got:
        raise ValueError(f"{name} has no carrier: feed '{name}.carrier' from a laser (Link.add_feed)")
    c = got[-1]
    if not isinstance(c, Chunk) or c.kind != "field":
        raise ValueError(f"{name}: its carrier is an optical field chunk, not {type(c).__name__}")
    if c.start != drive.start or c.n != drive.n:
        raise ValueError(f"{name}: the carrier covers samples {c.start}+{c.n} and the drive {drive.start}+{drive.n}")
    return c


_DRIVES = ("push-pull", "single")


@dataclass
class MachZehnder(_OpticalPower, Block):
    """A Mach-Zehnder modulator, the external modulator: drive (V) and carrier (field) in, field out.

    Three stages, the filter, curve, filter: the electrode's response on the drive; the curve, E_out = E_carrier t(V)
    (:func:`~linkelf.core.signal.optical.modulators.mach_zehnder_transmission`); an optional optical output filter, a single pole on
    each component of the field. The carrier comes on the second input ``"carrier"``, fed by a side chain that starts with a
    :class:`CwLaser` (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`), and a modulator with no carrier is refused. The
    carrier's laser noise (its RIN and phase noise) rides on the curve's field, so the optical output filter filters it with that
    field.

    The electrode's response takes one of three forms: ``bandwidth_hz``, a single pole on the drive (the voltage
    form); ``input_port``, the modulator's electrical port, a :class:`TravellingWaveElectrode` (or a :class:`LumpedElectrode` for a
    short one), where a driver's network section ends, so the driver sees its impedance and the reflections and the termination
    are modelled, and whose own response (the walk-off) the block runs; or ``eo_s21``, a measured response of driver and modulator
    characterized together, the drive straight in. None of them: no electrical filter.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    v_pi_v : float, default 2
        V_pi, the drive that moves the arms' phase difference by pi.
    bias_v : float, optional
        Added to the drive; None: V_pi / 2, the quadrature on the falling slope, where the transmission falls as the drive
        rises (see the notes). -V_pi / 2 is the quadrature on the rising slope.
    insertion_loss_db : float, default 0
    extinction_ratio_db : float, default inf
        From an arm imbalance; inf is a balanced modulator.
    drive : {"push-pull", "single"}, default "push-pull"
        Push-pull is chirp-free with a balanced modulator; single drive adds the common phase pi (V + V_bias) / (2 V_pi).
    bandwidth_hz : float, optional
        The electrode's pole; None: none (or another form below).
    optical_bandwidth_hz : float, optional
        The optical output filter's pole, on the envelope (so its band is +-``optical_bandwidth_hz`` around the
        carrier); None: none.
    te_only : bool, default False
        It modulates the first polarization component and blocks the second: polarization-dependent, so the link carries
        two components.
    input_port : TravellingWaveElectrode or LumpedElectrode, optional, keyword only
        The modulator's electrical port: the load a network section before the block ends in, and the electrode's
        response, which the block runs on the port's voltage. With no section before it, the drive is the port's voltage (an ideal
        driver). Not with ``bandwidth_hz`` or ``eo_s21``.
    eo_s21 : Response, optional, keyword only
        A measured response of driver and modulator characterized together, complex, in V/V: the curve's voltage per drive. The
        drive comes straight in, with no network before the block. Not with ``bandwidth_hz`` or ``input_port``.

    Raises
    ------
    ValueError
        An unknown ``drive``, a V_pi or an extinction ratio not above 0, more than one electrical response, an ``input_port`` that is
        not an electrode, and an ``eo_s21`` that :class:`~linkelf.blocks.optical.electrodes.LumpedElectrode` refuses, among them one
        too short to run (fewer than 2 points, or 11 with no point at DC).

    Notes
    -----
    The bias is added at the curve, as from a bias tee at the device, so the network and the electrode carry the drive alone.

    **Which slope.** The power transmission of a balanced modulator is cos^2(pi (V + V_bias) / (2 V_pi)): its peak at 0 V, its
    null at V_pi. The default bias, V_pi / 2, puts the quadrature on the falling slope, so a drive that rises dims the light, and
    the received levels fall as the symbol rises: the link inverts. The receiver corrects its polarity in every engine, as a trained
    receiver does (IEEE P802.3dj D3.3 178B.7.7, a draft): it reads the polarity at its decision device's input,
    and where it is against the device's levels its DSP reads the signal negated, says so in the run's warnings, and the figure is
    that of the link biased on the rising slope. A slicer, a DFE, an MLSE detector and an equalizer's adaptation take levels that
    increase with the symbol. The field of this modulator under a drive v at the default bias is that of one biased at -V_pi / 2, the
    quadrature on the rising slope (as the user guide's optical link does), under -v: biased there, or with the drive inverted (a
    negative ``amplitude_v`` on the transmitter), the link does not invert and nothing is corrected.

    Not modelled: a bias that drifts, the curve's own dependence on the wavelength.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> mzm = MachZehnder("mzm", tb, v_pi_v=2.0, insertion_loss_db=3.0)
    >>> drive = Chunk(np.array([0.0, 1.0, -1.0]), 0, tb, "waveform", "V")
    >>> carrier = Chunk(np.full(3, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> out = mzm.process(drive, None, (SettingUpdate("carrier", carrier, 0),)).out
    >>> np.round(np.abs(out.values) ** 2 * 1e3, 4).tolist()                   # mW: quadrature, the null, the peak
    [0.2506, 0.0, 0.5012]
    """

    name: str
    timebase: TimeBase
    v_pi_v: float = 2.0
    bias_v: float | None = None
    insertion_loss_db: float = 0.0
    extinction_ratio_db: float = np.inf
    drive: str = "push-pull"
    bandwidth_hz: float | None = None
    optical_bandwidth_hz: float | None = None
    te_only: bool = False
    views = frozenset({"process"})
    KNOBS = (Knob("v_pi_v", "value", "V"), Knob("bias_v", "value", "V"), Knob("insertion_loss_db", "value", "dB"),
             Knob("extinction_ratio_db", "value", "dB"), Knob("bandwidth_hz", "value", "Hz"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"
    side_inputs = {"carrier": "field"}
    electrode: RationalFilter | ConvolutionFIR | None = field(init=False, repr=False)
    optical: RationalFilter | None = field(init=False, repr=False)
    input_port: object = field(default=None, kw_only=True)
    eo_s21: Response | None = field(default=None, kw_only=True)

    def __post_init__(self):
        if self.drive not in _DRIVES:
            raise ValueError(f"{self.name}: drive must be one of {_DRIVES}")
        if not self.v_pi_v > 0 or not self.extinction_ratio_db > 0:
            raise ValueError(f"{self.name}: v_pi_v and extinction_ratio_db must be more than 0")
        self.electrode = _electrical_filter(self.name, self.timebase, f"{self.name}.electrode", bandwidth_hz=self.bandwidth_hz,
                                            input_port=self.input_port, eo_s21=self.eo_s21)
        self.optical = _pole(self.optical_bandwidth_hz, self.timebase, f"{self.name}.optical")

    @property
    def polarization_dependent(self) -> bool:
        """When it modulates the TE component only."""
        return bool(self.te_only)

    @property
    def bias(self) -> float:
        """The bias in V: ``bias_v``, or the quadrature V_pi / 2."""
        return self.v_pi_v / 2.0 if self.bias_v is None else float(self.bias_v)

    def transmission(self, drive_v) -> np.ndarray:
        """The curve: the complex field transmission t at a drive (after the electrode's filter)."""
        return mach_zehnder_transmission(drive_v, self.v_pi_v, self.bias, insertion_loss_db=self.insertion_loss_db,
                                         extinction_ratio_db=self.extinction_ratio_db, drive=self.drive)

    def no_through(self) -> str:
        return "it turns a drive voltage and a carrier into a field"

    def stages(self) -> tuple:
        return (_electrical_stage("electrode", self.electrode, self.eo_s21),
                TransferCurve("mach-zehnder", self.forward, curve=self.transmission, takes="drive, V",
                              gives="field transmission"),
                Filter("optical", form=None if self.optical is None else self.optical.zpk,
                       h=None if self.optical is None else self.optical._h))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"electrode": None, "optical": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk of the drive, not {chunk.kind}")
        carrier = _carrier(self.name, settings, chunk)
        state = dict(state or {"electrode": None, "optical": None})
        v, state["electrode"] = _electrical_run(self.electrode, np.asarray(chunk.values, dtype=float), state["electrode"])
        e = carrier.values * self.transmission(v)
        if self.te_only and np.ndim(e) == 2:
            e = np.stack([e[0], np.zeros_like(e[1])])
        e, state["optical"] = _filtered(self.optical, e, state["optical"])
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=carrier.carrier_hz),
                             state=state, consumed=chunk.n, observables=_PowerReport(e))


@dataclass
class DepletionMachZehnder(_OpticalPower, Block):
    """A silicon depletion Mach-Zehnder modulator: two PN-junction phase shifters in series push-pull, drive (V) and carrier (field)
    in, field out.

    A sibling of :class:`MachZehnder` with its three stages (the filter, curve, filter): the electrode's response on the
    drive, the curve E_out = E_carrier t(v) (:func:`~linkelf.core.signal.optical.depletion.depletion_mach_zehnder_transmission`) and an
    optional optical output filter. Where :class:`MachZehnder` takes a curve's V_pi and a bias added to the drive, this block takes the
    device: each arm's phase shifter about its junction's DC reverse bias (a
    :class:`~linkelf.core.signal.optical.depletion.PhaseShifter`: its law, V_pi L, loss and loss slope at the bias, or a measured
    table), the arms' length, and the heater's static phase that sets the quadrature; its V_pi is the small-signal one the phase
    shifter and the length give (:attr:`v_pi_v`). The drive v is the voltage across the series pair, which the pair splits by
    charge (:func:`~linkelf.core.signal.optical.depletion.series_push_pull_split`); the junctions' DC bias comes from a bias tee and
    the centre node, so the network and the electrode carry the drive alone. A sibling rather than an option of
    :class:`MachZehnder`, because the two take different things: a curve's V_pi and a drive bias there, a junction's law and a
    heater's phase here, and a V_pi of 2 V given to one could not be told from its default.

    The electrode's response takes the three forms :class:`MachZehnder`'s takes: ``bandwidth_hz``, ``input_port`` (for a silicon
    modulator a :class:`~linkelf.blocks.optical.electrodes.TravellingWaveElectrode` loaded by the junction along it, its
    ``junction_c_f_per_m`` and ``junction_r_ohm_m``, whose response is the junction's voltage) or ``eo_s21``. The carrier comes on
    the second input ``"carrier"`` from a side chain that starts with a :class:`CwLaser`.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    phase_shifter : PhaseShifter
        Each arm's phase shifter (the two alike).
    length_m : float
        The phase shifters' length, each arm's. Not a knob: the length is the electrode's too, an ``input_port``'s
        ``length_m``, so a modulator of another length is built again with both (as a design's profile builds it).
    thermal_phase_rad : float, optional
        The heater's static retardation of the arm a positive drive depletes more over the other; None: -pi / 2, the quadrature on
        the rising slope, where the light rises with the drive (+pi / 2 the falling one).
    insertion_loss_db : float, default 0
        The modulator's passive loss (its couplers and routing), beside the phase shifters' own loss, which the phase shifter holds.
    extinction_ratio_db : float, default inf
        From the couplers' imbalance, the weaker coupler weight on arm a, the arm a positive drive depletes more (see the notes).
    bandwidth_hz, optical_bandwidth_hz : float, optional
        As :class:`MachZehnder`'s.
    te_only : bool, default False
        As :class:`MachZehnder`'s.
    input_port : TravellingWaveElectrode or LumpedElectrode, optional, keyword only
    eo_s21 : Response, optional, keyword only
        As :class:`MachZehnder`'s.

    Raises
    ------
    ValueError
        A phase shifter that :func:`~linkelf.core.signal.optical.depletion.depletion_coordinate` refuses, a length not finite and above
        0, an extinction ratio not above 0, more than one electrical response, an ``input_port`` that is not an electrode; and, at a
        run, a drive that takes a junction past its built-in voltage forward.

    Warns
    -----
    PhaseTableRangeWarning
        At a run or on its curve, a drive that takes a measured arm's junction outside its table's voltages
        (:class:`~linkelf.core.signal.optical.depletion.PhaseTableRangeWarning`): the arm is read at the table's end there.

    Notes
    -----
    The curve's physics, its laws and the series pair's split by charge are in :mod:`linkelf.core.signal.optical.depletion`. With
    the abrupt law and no loss modulation the curve is :class:`MachZehnder`'s at :attr:`v_pi_v` and a bias of theta V_pi / pi;
    with loss modulation the arms' amplitudes move against each other and the light carries a small chirp.

    The couplers' imbalance is put on one side: the weaker weight (1 - g) / 2 on arm a. The other side, the weaker weight on arm b, is
    the same device on the falling slope with the drive inverted (``thermal_phase_rad`` +pi / 2 and -v, exactly), so both are
    built: which arm a fabricated coupler weakens is not drawn, and the bias control's lock picks the slope. The two give the
    imbalance's chirp opposite signs (:mod:`~linkelf.core.signal.optical.depletion`'s notes).

    Not modelled: forward bias, a junction capacitance that follows the swing, the wavelength's change of the phase, a heater's
    crosstalk and dither, a bias that drifts, dual drive.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
    >>> ps = PhaseShifter(2.5, 0.015, 1300.0, -93.0, law="abrupt", built_in_v=0.9318)
    >>> mzm = DepletionMachZehnder("mzm", tb, ps, 2.75e-3, insertion_loss_db=0.57)
    >>> round(mzm.v_pi_v, 4), round(mzm.on_chip_loss_db, 3)                    # the small-signal V_pi; the loss at the bias
    (5.4545, 4.145)
    >>> drive = Chunk(np.array([0.0, 0.9, -0.9]), 0, tb, "waveform", "V")
    >>> carrier = Chunk(np.full(3, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=228.7e12)
    >>> out = mzm.process(drive, None, (SettingUpdate("carrier", carrier, 0),)).out
    >>> np.round(np.abs(out.values) ** 2 * 1e3, 4).tolist()                   # mW: the quadrature, then either side
    [0.1925, 0.288, 0.0972]
    """

    name: str
    timebase: TimeBase
    phase_shifter: PhaseShifter
    length_m: float
    thermal_phase_rad: float | None = None
    insertion_loss_db: float = 0.0
    extinction_ratio_db: float = np.inf
    bandwidth_hz: float | None = None
    optical_bandwidth_hz: float | None = None
    te_only: bool = False
    views = frozenset({"process"})
    KNOBS = (Knob("thermal_phase_rad", "value", "rad"), Knob("insertion_loss_db", "value", "dB"),
             Knob("extinction_ratio_db", "value", "dB"), Knob("bandwidth_hz", "value", "Hz"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"
    side_inputs = {"carrier": "field"}
    electrode: RationalFilter | ConvolutionFIR | None = field(init=False, repr=False)
    optical: RationalFilter | None = field(init=False, repr=False)
    input_port: object = field(default=None, kw_only=True)
    eo_s21: Response | None = field(default=None, kw_only=True)

    def __post_init__(self):
        if not isinstance(self.phase_shifter, PhaseShifter):
            raise ValueError(f"{self.name}: phase_shifter is a PhaseShifter, not {type(self.phase_shifter).__name__}")
        if not 0 < float(self.length_m) < np.inf:
            raise ValueError(f"{self.name}: length_m must be finite and above 0")
        if not self.extinction_ratio_db > 0:
            raise ValueError(f"{self.name}: extinction_ratio_db must be more than 0")
        series_push_pull_split(self.phase_shifter, 0.0)                        # checks the phase shifter
        self.electrode = _electrical_filter(self.name, self.timebase, f"{self.name}.electrode", bandwidth_hz=self.bandwidth_hz,
                                            input_port=self.input_port, eo_s21=self.eo_s21)
        self.optical = _pole(self.optical_bandwidth_hz, self.timebase, f"{self.name}.optical")

    @property
    def polarization_dependent(self) -> bool:
        """When it modulates the TE component only."""
        return bool(self.te_only)

    @property
    def thermal_phase(self) -> float:
        """The heater's phase in rad: ``thermal_phase_rad``, or -pi / 2, the quadrature on the rising slope."""
        return -np.pi / 2 if self.thermal_phase_rad is None else float(self.thermal_phase_rad)

    @property
    def v_pi_v(self) -> float:
        """The small-signal V_pi of the series pair at the bias (:func:`~linkelf.core.signal.optical.depletion.phase_shifter_v_pi`)."""
        return phase_shifter_v_pi(self.phase_shifter, self.length_m)

    @property
    def on_chip_loss_db(self) -> float:
        """The modulator's loss at the bias, the quadrature's 3 dB left out: the passive loss and one arm's phase shifter's."""
        return float(self.insertion_loss_db + arm_loss_db(self.phase_shifter, self.phase_shifter.bias_v, self.length_m))

    def junction_voltages(self, drive_v) -> tuple:
        """The two junctions' reverse voltages under a drive (:func:`~linkelf.core.signal.optical.depletion.series_push_pull_split`)."""
        return series_push_pull_split(self.phase_shifter, drive_v)

    def transmission(self, drive_v) -> np.ndarray:
        """The curve: the complex field transmission t at a drive (after the electrode's filter)."""
        return depletion_mach_zehnder_transmission(drive_v, self.phase_shifter, self.length_m, thermal_phase_rad=self.thermal_phase,
                                                   insertion_loss_db=self.insertion_loss_db, extinction_ratio_db=self.extinction_ratio_db)

    def no_through(self) -> str:
        return "it turns a drive voltage and a carrier into a field"

    def stages(self) -> tuple:
        return (_electrical_stage("electrode", self.electrode, self.eo_s21),
                TransferCurve("depletion-mach-zehnder", self.forward, curve=self.transmission, takes="drive across the series pair, V",
                              gives="field transmission"),
                Filter("optical", form=None if self.optical is None else self.optical.zpk,
                       h=None if self.optical is None else self.optical._h))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"electrode": None, "optical": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk of the drive, not {chunk.kind}")
        carrier = _carrier(self.name, settings, chunk)
        state = dict(state or {"electrode": None, "optical": None})
        v, state["electrode"] = _electrical_run(self.electrode, np.asarray(chunk.values, dtype=float), state["electrode"])
        e = carrier.values * self.transmission(v)
        if self.te_only and np.ndim(e) == 2:
            e = np.stack([e[0], np.zeros_like(e[1])])
        e, state["optical"] = _filtered(self.optical, e, state["optical"])
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=carrier.carrier_hz),
                             state=state, consumed=chunk.n, observables=_PowerReport(e))


_COUPLINGS = ("under", "over")
#: how the resonance follows the junction's voltage (:class:`MicroRing`'s ``shift_law``)
_SHIFT_LAWS = ("linear", "abrupt", "table")


@dataclass
class MicroRing(_OpticalPower, Block):
    """A micro-ring modulator, the external modulator of a silicon-photonics transmitter: drive (V) and carrier
    (field) in, field out.

    The drive passes the junction's electrical response (a single pole, ``bandwidth_hz``; or the junction of a
    :class:`LumpedElectrode`, its ``input_port``, where a driver's network section ends; or a measured ``eo_s21``) and
    moves the ring's resonance by ``resonance_shift_hz_per_v``; the ring is the coupled-mode equation in time,
    da/dt = (j w0(v) - 1/tau(v)) a + kappa s_in, s_out = s_in - kappa a, with w0 = 2 pi (``detuning_hz`` + shift (v + ``bias_v``)) the resonance's offset from the laser
    (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`), the shift linear in the junction's voltage or following its
    depletion law (``shift_law``), and the loss moving with the resonance by ``loss_shift_ratio``. Its memory, the photon lifetime, shapes the eye at 100 GBd and more,
    so it is not a static curve alone: its :class:`~linkelf.blocks.stages.TransferCurve` declares the transmission a still drive
    settles to, :meth:`steady_transmission`, and the resonator after it, a filter that moves with the drive, holds the code and the
    memory. Its curve is not linear, so the statistical engine refuses such a link and the time-domain engine runs it.
    In the time domain the laser's noise rides on the carrier and the resonator, which moves with the drive, filters it and
    turns its phase noise into intensity noise. Integration is exact for a drive and a carrier
    held over each sample, stable for any step, and the output is read at the middle of each sample's hold,
    where the held input sits on average, a sample staying the field at an instant. Against a continuous ring the error left
    is second order in the step: the ring's path at angular frequency w is off by about v (2v - u) / 24, u = lambda dt,
    v = j w dt (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`). On a ring of 5 um radius, 5 % coupling
    and 0.3 dB round-trip loss (43.5 GHz wide), its resonance 21 GHz below the laser, at 53.125 GBd and 32 samples per UI
    that is 0.14 % at 30 GHz, the laser's phase noise through a 30 GHz receiver within 0.12 % and a drive's edge within
    0.03 % of its swing; it grows with the ring's width, its detuning and the step: at 32 samples per UI the phase noise is
    off by -0.49 % on the same ring at 26.56 GBd, -1.14 % with it 100 GHz from the laser and -0.52 % on an 80 GHz ring
    60 GHz from it. The ring's amplitude is carried
    across chunks; a run starts in the steady state of its first sample.

    The ring is given by its geometry, coupling and loss (``radius_m`` or ``round_trip_length_m``, ``group_index``,
    ``power_coupling``, ``round_trip_loss_db``: :func:`~linkelf.core.signal.optical.microring.ring_rates`), or by its data sheet
    (``q_loaded``, ``extinction_ratio_db`` at resonance and ``coupling``, :func:`~linkelf.core.signal.optical.microring.ring_rates_from_q`,
    which needs the carrier's frequency). A data sheet's depth fits two rings, one under-coupled and one over-coupled, with one
    spectrum but not one response (the over-coupled ring's small-signal zero at -2/tau_l lies low and it peaks), so with a finite
    extinction ratio ``coupling`` is stated, never assumed. The carrier comes on the second input ``"carrier"``, as for a
    :class:`MachZehnder`.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    radius_m, round_trip_length_m : float, optional
        The ring's size, one of them (round trip 2 pi times the radius).
    group_index : float, default 4.2
        n_g of the ring's waveguide (a silicon strip waveguide's near 1310 nm).
    power_coupling : float, optional
        kappa^2, the fraction of the bus's power coupled in per pass.
    round_trip_loss_db : float, default 0
        Power lost per round trip.
    q_loaded, extinction_ratio_db : float, optional
        The data-sheet form, in place of the geometry: the loaded Q and the depth of the resonance (inf: critical).
    coupling : {"under", "over"}, optional
        Which ring of that depth, with the data-sheet form: needed with a finite extinction ratio, not at critical
        coupling or with the geometry form, whose coupling and loss give it; given with the geometry, it must be the regime the
        geometry gives.
    detuning_hz : float, default 0
        f_res - f_laser at 0 V on the junction: positive when the resonance is above the laser.
    resonance_shift_hz_per_v : float, default 0
        How far a volt moves the resonance (a depletion junction's, a few GHz/V; its sign is the device's).
    bias_v : float, default 0
        Added to the drive after the junction's filter: the junction's DC reverse bias, where the drive's swing sits. A knob: moving
        it moves the operating point along the junction, whose law and loss are stated at ``reference_v``.
    bandwidth_hz : float, optional
        The junction's pole (its RC); None: none (or another form below).
    te_only : bool, default False
        It modulates the first polarization component and blocks the second: polarization-dependent.
    input_port : LumpedElectrode, optional, keyword only
        The ring's electrical port, as :class:`MachZehnder` takes it: the load of a driver's network section, and the
        junction's divider on the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
    eo_s21 : Response, optional, keyword only
        A measured response of driver and ring together, as :class:`MachZehnder` takes it.
    loss_shift_ratio : float, default 0, keyword only
        q: the ring's loss rate 1/tau_l moves by q times the resonance's move (in rad/s) from the reference voltage,
        1/tau_l(V) = 1/tau_l(V_ref) + q 2 pi (f_res(V) - f_res(V_ref)), the ring's loss (its round trip's, or its Q and extinction
        ratio's) being the one at V_ref = ``reference_v``, so a depletion junction's loss falls as more reverse bias
        moves the resonance down (q > 0; J. Muller et al., Sci. Rep. 4, 6310, 2014, measured 0.074; Soref and Bennett's
        coefficients give 0.04 to 0.12). 0: the loss held fixed.
    shift_law : {"linear", "abrupt", "table"}, default "linear", keyword only
        How the resonance follows the junction's voltage: ``"linear"``, ``resonance_shift_hz_per_v`` per volt; ``"abrupt"``, an abrupt
        junction's depletion law (:func:`~linkelf.core.signal.optical.depletion.depletion_coordinate`):
        shift(V) = s 2 sqrt(V_bi + V_r) (sqrt(V_bi + V) - sqrt(V_bi + V_r)), s = ``resonance_shift_hz_per_v`` the slope at
        V_r = ``reference_v``, V = v + ``bias_v`` the junction's reverse voltage; ``"table"``, a measured shift against the reverse
        voltage, ``shift_table``.
    built_in_v : float, optional, keyword only
        V_bi, for ``shift_law="abrupt"``, above 0.
    shift_table : sequence of (float, float), optional, keyword only
        For ``shift_law="table"``: (reverse voltage V, the resonance's shift in Hz from any reference) pairs, three or more, the
        voltages increasing and spanning 0 V, the bias and ``reference_v``, the shifts strictly monotonic; read between them by a monotone cubic and
        held at the ends beyond them. The table gives the slope, so ``resonance_shift_hz_per_v`` stays 0.
    reference_v : float, optional, keyword only
        The junction's reverse voltage V_r at which the abrupt law's slope and the ring's loss (with ``loss_shift_ratio``) are
        stated. None: the bias the ring is built with, which it then keeps, so a knob that moves ``bias_v`` moves the operating
        point on one junction rather than building another.
    thermal_tau_s : float, optional, keyword only
        The ring's thermal time constant, s: its own absorbed power moves its resonance through this one pole in time
        (:func:`~linkelf.core.signal.optical.microring.micro_ring_read_thermal`). None (or inf): no thermal state,
        the hot detuning held as set.
    self_heating_pm_per_mw : float, default 0, keyword only
        With ``thermal_tau_s``: the resonance's red shift per mW absorbed, pm/mW (136 to 160 in the design).
    mean_absorbed_w : float, optional, keyword only
        With ``thermal_tau_s``: the absorbed power the heater's setting balances, W, the static operating point's
        (:func:`~linkelf.core.signal.optical.microring.ring_self_heating`'s ``absorbed_w`` for the drive's levels): the lock holds
        the mean, so the shift is 0 there and the mean detuning is ``detuning_hz``'s.

    Raises
    ------
    ValueError
        Both forms of the ring or neither (the geometry, or the data sheet's Q and extinction ratio), a form given in part, an unknown
        ``coupling``, a finite extinction ratio with no ``coupling``, rates it cannot have, more than one electrical
        response, an ``input_port`` that is not an electrode, an ``eo_s21`` that :class:`MachZehnder` refuses, among them one too
        short to run, a ``coupling`` the geometry does not give, an unknown ``shift_law`` or one given in part, a
        ``reference_v`` not finite or past the built-in voltage forward, a table that does not span 0 V, the bias and the reference,
        a ``loss_shift_ratio`` not finite, a thermal state given in part or with a time constant not above 0; and, at a run or
        a steady state, a drive that takes the abrupt junction past its built-in voltage forward or the loss rate below 0.

    Notes
    -----
    **Which slope.** The transmission rises with the drive when the drive moves the resonance away from the laser:
    ``detuning_hz`` and ``resonance_shift_hz_per_v`` of one sign, as in the example, while the swing does not carry the resonance
    across the laser. Of opposite signs the drive pulls the resonance onto the laser, the transmission falls as the drive rises,
    and so do the received levels: the link inverts, as a :class:`MachZehnder` on its falling slope does, and the receiver corrects
    its polarity and says so. Put the resonance on the other side of the laser, or invert the drive (a negative
    ``amplitude_v`` on the transmitter), for a link that does not invert.

    **Self-heating and the lock.** The light the ring absorbs heats it and moves its resonance red. A wavelength lock's
    tracking (13 us, acquisition 1 to 7 ms: C. Sun et al., Nature 528, 2015; M. Hattink et al., OFC 2022) is far slower than
    the data, so the lock is a static set point: :func:`~linkelf.core.signal.optical.microring.ring_self_heating` finds the
    heater's setting that holds the hot detuning, every state at that setting and the onset of bistability, and a design sets
    ``detuning_hz`` from it, with the lock's residual error as a corner (+-10 pm in the design). The ring's own heat is
    faster: with ``thermal_tau_s`` the block runs it in time, a one-pole thermal state driven by the power the ring absorbs
    (solved a block of samples at a time where the heat is slow), balanced at ``mean_absorbed_w`` so
    the mean detuning stays the set one; without it the hot detuning is held, as the design does by default, its wander
    counted in the lock's residual. Estimates for the design (136 pm/mW, the drive's levels absorbing 0.856 and 0.627 of the bus,
    the loss held): with a time constant near 0.5 us (26,562 UI at 53.125 GBd) a pattern moves the absorbed power little, its
    rms over N UI |A_0 - A_1| / (A_0 + A_1) / sqrt N of its mean, 0.095 % over 26,562 UI, 0.3 pm of resonance, 0.001 of the
    linewidth; a run of 72 equal bits from the mean moves the resonance 0.14 pm. With a short time constant, 1.6 ns (a ring
    whose heat stays in its waveguide), the same run moves it 30 pm open loop and, the ring's own feedback dividing it by 1 + G
    (G 1.66), about 17.5 to 17.7 pm: 1.75 times the lock's +-10 pm corner, an estimate the thermal state confirms in time (17.5
    pm as run).

    Not modelled, with an estimate of each where one exists: the lock's dynamics, and self-heating's beyond one thermal pole
    (above); two-photon and free-carrier absorption at high power (a rough estimate of 1.4 dB/cm at 3.4 mW in the ring, beside a
    doped ring's 93 dB/cm); the junction's carrier dynamics beyond its RC; backscatter's splitting of the resonance; a coupling
    that changes with wavelength; polarization beyond the TE component (``te_only``; a transmitter places one bank of TE rings
    per polarization after a splitter-rotator, the source's polarization extinction as a loss); the ring's other resonances, one
    free spectral range away (1.99 THz for a 6 um ring of n_g 4.0, which falls 180 to 210 GHz from the 1331 nm group's channels
    when the 1311 nm group's rings sit on theirs, reached only through a band splitter's leak, for which no figure is
    published); light reflected back by the ring; the drop port (a passive add-drop ring is
    :class:`~linkelf.blocks.optical.RingFilter`).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> ring = MicroRing("ring", tb, radius_m=5e-6, power_coupling=0.05, round_trip_loss_db=0.3, detuning_hz=-25e9,
    ...                  resonance_shift_hz_per_v=-4e9)
    >>> fig = ring.figures(229e12)
    >>> round(fig.q_loaded), round(fig.extinction_ratio_db, 2), fig.coupling
    (5260, 16.61, 'under')
    >>> carrier = Chunk(np.full(4, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> out = ring.process(Chunk(np.zeros(4), 0, tb, "waveform", "V"), None, (SettingUpdate("carrier", carrier, 0),)).out
    >>> np.round(np.abs(out.values) ** 2 / 1e-3, 6).tolist() == [round(abs(complex(ring.steady_transmission(0.0))) ** 2, 6)] * 4
    True
    """

    name: str
    timebase: TimeBase
    radius_m: float | None = None
    round_trip_length_m: float | None = None
    group_index: float = 4.2
    power_coupling: float | None = None
    round_trip_loss_db: float = 0.0
    q_loaded: float | None = None
    extinction_ratio_db: float | None = None
    coupling: str | None = None
    detuning_hz: float = 0.0
    resonance_shift_hz_per_v: float = 0.0
    bias_v: float = 0.0
    bandwidth_hz: float | None = None
    te_only: bool = False
    input_port: object = field(default=None, kw_only=True)
    eo_s21: Response | None = field(default=None, kw_only=True)
    loss_shift_ratio: float = field(default=0.0, kw_only=True)
    shift_law: str = field(default="linear", kw_only=True)
    built_in_v: float | None = field(default=None, kw_only=True)
    shift_table: tuple | None = field(default=None, kw_only=True)
    reference_v: float | None = field(default=None, kw_only=True)
    thermal_tau_s: float | None = field(default=None, kw_only=True)
    self_heating_pm_per_mw: float = field(default=0.0, kw_only=True)
    mean_absorbed_w: float | None = field(default=None, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("detuning_hz", "value", "Hz"), Knob("resonance_shift_hz_per_v", "value", "Hz/V"), Knob("bias_v", "value", "V"),
             Knob("bandwidth_hz", "value", "Hz"), Knob("power_coupling", "value"), Knob("round_trip_loss_db", "value", "dB"),
             Knob("q_loaded", "value"), Knob("extinction_ratio_db", "value", "dB"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"
    side_inputs = {"carrier": "field"}
    junction: RationalFilter | ConvolutionFIR | None = field(init=False, repr=False)

    def __post_init__(self):
        geometry = self.power_coupling is not None
        sheet = self.q_loaded is not None or self.extinction_ratio_db is not None
        if geometry == sheet:
            raise ValueError(f"{self.name}: give the geometry (power_coupling with radius_m or round_trip_length_m) or the data sheet "
                             "(q_loaded and extinction_ratio_db), one of them")
        if geometry and (self.radius_m is None) == (self.round_trip_length_m is None):
            raise ValueError(f"{self.name}: give radius_m or round_trip_length_m, one of them")
        if sheet and (self.q_loaded is None or self.extinction_ratio_db is None):
            raise ValueError(f"{self.name}: the data-sheet form takes q_loaded and extinction_ratio_db together")
        if sheet and (self.radius_m is not None or self.round_trip_length_m is not None or self.round_trip_loss_db):
            raise ValueError(f"{self.name}: radius_m, round_trip_length_m and round_trip_loss_db belong to the geometry form")
        if self.coupling is not None and self.coupling not in _COUPLINGS:
            raise ValueError(f"{self.name}: coupling must be one of {_COUPLINGS}, or None where the form gives it")
        if sheet and self.coupling is None and not np.isinf(self.extinction_ratio_db):
            raise ValueError(f"{self.name}: {_REGIME_NEEDED}")
        if geometry:
            rates = self.rates()                                             # refuses a bad coupling or loss
            given = ("over" if rates.coupling_per_s > rates.loss_per_s else
                     "under" if rates.coupling_per_s < rates.loss_per_s else self.coupling)
            if self.coupling is not None and self.coupling != given:
                raise ValueError(f"{self.name}: coupling={self.coupling!r}, but its geometry (power_coupling {self.power_coupling:g}, "
                                 f"round_trip_loss_db {self.round_trip_loss_db:g}) gives a {given}-coupled ring (coupling rate "
                                 f"{rates.coupling_per_s:.4g} 1/s, loss rate {rates.loss_per_s:.4g} 1/s); leave coupling None "
                                 "with the geometry form, or state the regime it gives")
        else:
            ring_rates_from_q(self.q_loaded, self.extinction_ratio_db, 1.0, coupling=self.coupling)
        if not np.isfinite(self.loss_shift_ratio):
            raise ValueError(f"{self.name}: loss_shift_ratio must be finite")
        if self.reference_v is None:
            self.reference_v = float(self.bias_v)                            # kept from here on: a knob move keeps the junction
        if not np.isfinite(float(self.reference_v)):
            raise ValueError(f"{self.name}: reference_v must be finite")
        self._check_law()
        self._check_thermal()
        self.junction = _electrical_filter(self.name, self.timebase, f"{self.name}.junction", bandwidth_hz=self.bandwidth_hz,
                                           input_port=self.input_port, eo_s21=self.eo_s21)

    def _check_thermal(self):
        if self.thermal_tau_s is None:
            if self.self_heating_pm_per_mw != 0 or self.mean_absorbed_w is not None:
                raise ValueError(f"{self.name}: self_heating_pm_per_mw and mean_absorbed_w belong to the thermal state: give "
                                 "thermal_tau_s with them")
            return
        if not float(self.thermal_tau_s) > 0:
            raise ValueError(f"{self.name}: thermal_tau_s must be above 0 (inf: the state held, as with none)")
        if not (np.isfinite(float(self.self_heating_pm_per_mw)) and float(self.self_heating_pm_per_mw) >= 0):
            raise ValueError(f"{self.name}: self_heating_pm_per_mw must be finite and 0 or more")
        if self.mean_absorbed_w is None or not (np.isfinite(float(self.mean_absorbed_w)) and float(self.mean_absorbed_w) >= 0):
            raise ValueError(f"{self.name}: with thermal_tau_s give mean_absorbed_w, the absorbed power the heater's setting balances "
                             "(ring_self_heating's absorbed_w at the operating point), finite and 0 or more")

    @property
    def _heated(self) -> bool:
        return self.thermal_tau_s is not None and np.isfinite(float(self.thermal_tau_s))

    def thermal_shift_hz_per_w(self, carrier_hz) -> float:
        """K: how far a watt absorbed moves the resonance down, Hz/W, from ``self_heating_pm_per_mw`` at the carrier's wavelength
        (a red shift of d lambda falls by c d lambda / lambda^2)."""
        return float(self.self_heating_pm_per_mw) * 1e-9 * float(carrier_hz) ** 2 / SPEED_OF_LIGHT_M_S

    def _check_law(self):
        law = self.shift_law
        if law not in _SHIFT_LAWS:
            raise ValueError(f"{self.name}: shift_law must be one of {_SHIFT_LAWS}")
        if law != "abrupt" and self.built_in_v is not None:
            raise ValueError(f"{self.name}: built_in_v belongs to shift_law='abrupt'")
        if law != "table" and self.shift_table is not None:
            raise ValueError(f"{self.name}: shift_table belongs to shift_law='table'")
        if law == "abrupt":
            if self.built_in_v is None or not 0 < float(self.built_in_v) < np.inf:
                raise ValueError(f"{self.name}: shift_law='abrupt' takes a finite built_in_v above 0")
            for what, value in (("bias_v", self.bias_v), ("reference_v", self.reference_v)):
                if not float(self.built_in_v) + float(value) > 0:
                    raise ValueError(f"{self.name}: the abrupt law's {what} (a reverse voltage on the junction) lies past its "
                                     "built-in voltage forward")
        if law == "table":
            if self.shift_table is None:
                raise ValueError(f"{self.name}: shift_law='table' takes a shift_table of (reverse voltage, shift in Hz) pairs")
            if self.resonance_shift_hz_per_v != 0:
                raise ValueError(f"{self.name}: with shift_law='table' the table gives the slope; leave resonance_shift_hz_per_v at 0")
            try:
                pairs = tuple((float(v), float(f)) for v, f in self.shift_table)
            except (TypeError, ValueError) as err:
                raise ValueError(f"{self.name}: shift_table takes (reverse voltage, shift in Hz) pairs") from err
            v, f = np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])
            if v.size < 3 or not np.all(np.isfinite(v)) or not np.all(np.isfinite(f)) or np.any(np.diff(v) <= 0):
                raise ValueError(f"{self.name}: shift_table takes three or more finite pairs, the voltages increasing")
            if not (np.all(np.diff(f) > 0) or np.all(np.diff(f) < 0)):
                raise ValueError(f"{self.name}: shift_table's shifts must be strictly monotonic in the voltage")
            ends = (0.0, float(self.bias_v), float(self.reference_v))
            if not (v[0] <= min(ends) and max(ends) <= v[-1]):
                raise ValueError(f"{self.name}: shift_table's voltages ({v[0]:g} to {v[-1]:g} V) must span 0 V, the bias "
                                 f"({float(self.bias_v):g} V) and the reference ({float(self.reference_v):g} V)")
            self.shift_table = pairs

    def _law(self) -> PhaseShifter:
        """The depletion module's reading of the junction (:mod:`linkelf.core.signal.optical.depletion`): its coordinate about the
        reference voltage for the abrupt law, the table's shift (as its phase, the sign carried apart) for a table."""
        if self.shift_law == "abrupt":
            return PhaseShifter(float(self.reference_v), 1.0, law="abrupt", built_in_v=float(self.built_in_v))
        v, f = zip(*self.shift_table)
        return PhaseShifter(float(self.reference_v), law="table",
                            table=PhaseTable(tuple(v), tuple(self._table_sign * x for x in f), (0.0,) * len(v)))

    @property
    def _table_sign(self) -> float:
        return 1.0 if self.shift_table[-1][1] > self.shift_table[0][1] else -1.0

    @property
    def polarization_dependent(self) -> bool:
        """When it modulates the TE component only."""
        return bool(self.te_only)

    @property
    def round_trip_s(self) -> float | None:
        """T_rt of the geometry form; None for the data-sheet form."""
        if self.power_coupling is None:
            return None
        length = 2.0 * np.pi * self.radius_m if self.radius_m is not None else self.round_trip_length_m
        return float(ring_round_trip_s(length, self.group_index))

    def rates(self, carrier_hz=None) -> RingRates:
        """The ring's decay rates; the data-sheet form needs the carrier's frequency (its resonance is the carrier plus the
        detuning)."""
        if self.power_coupling is not None:
            return ring_rates(self.round_trip_s, power_coupling=self.power_coupling, round_trip_loss_db=self.round_trip_loss_db)
        if carrier_hz is None:
            raise ValueError(f"{self.name}: a ring given by its Q needs the carrier's frequency")
        return ring_rates_from_q(self.q_loaded, self.extinction_ratio_db, float(carrier_hz) + self.detuning_hz, coupling=self.coupling)

    def figures(self, carrier_hz) -> RingFigures:
        """Q, extinction ratio, linewidth and photon lifetime at a carrier (:func:`~linkelf.core.signal.optical.microring.ring_figures`)."""
        return ring_figures(self.rates(carrier_hz), float(carrier_hz) + self.detuning_hz)

    def detuning_at(self, drive_v) -> np.ndarray:
        """f_res - f_laser at a junction voltage (the drive after the junction's filter, before the bias), Hz: ``detuning_hz`` at
        0 V on the junction, moved by the shift law."""
        return self._detuning_at_reverse(np.asarray(drive_v, dtype=float) + float(self.bias_v))

    def _detuning_at_reverse(self, v) -> np.ndarray:
        """f_res - f_laser at the junction's reverse voltage ``v`` (the bias included), Hz."""
        if self.shift_law == "linear":
            return self.detuning_hz + self.resonance_shift_hz_per_v * np.asarray(v, dtype=float)
        v = np.asarray(v, dtype=float)
        law = self._law()
        if self.shift_law == "abrupt":
            return self.detuning_hz + self.resonance_shift_hz_per_v * (depletion_coordinate(law, v) - float(depletion_coordinate(law, 0.0)))
        return self.detuning_hz + self._table_sign * (arm_phase_rad(law, v, 1.0) - float(arm_phase_rad(law, 0.0, 1.0)))

    def shift_slope_at(self, drive_v) -> np.ndarray:
        """d(f_res)/dV at a junction voltage (the drive after the junction's filter, before the bias), Hz/V: the law's local slope
        (``resonance_shift_hz_per_v`` everywhere for the linear law, at ``reference_v`` for the abrupt one)."""
        v = np.asarray(drive_v, dtype=float)
        if self.shift_law == "linear":
            return np.full(v.shape, float(self.resonance_shift_hz_per_v)) if v.ndim else float(self.resonance_shift_hz_per_v)
        if self.shift_law == "abrupt":
            vbi, vr = float(self.built_in_v), float(self.reference_v)
            return self.resonance_shift_hz_per_v * np.sqrt((vbi + vr) / np.maximum(vbi + float(self.bias_v) + v, 1e-300))
        h = 1e-6
        return (self.detuning_at(v + h) - self.detuning_at(v - h)) / (2.0 * h)

    def loss_at(self, drive_v, carrier_hz=None) -> np.ndarray:
        """1/tau_l at a junction voltage, 1/s: the reference voltage's, moved by ``loss_shift_ratio`` times the resonance's move from
        there."""
        return self._loss(self.detuning_at(drive_v), self.rates(carrier_hz))

    def _loss(self, detuning, rates: RingRates):
        at_ref = float(self._detuning_at_reverse(float(self.reference_v)))
        loss = rates.loss_per_s + self.loss_shift_ratio * 2.0 * np.pi * (np.asarray(detuning, dtype=float) - at_ref)
        if np.any(loss < 0):
            raise ValueError(f"{self.name}: the drive takes the ring's loss rate below 0 ({float(np.min(loss)):.4g} 1/s): "
                             f"loss_shift_ratio {self.loss_shift_ratio:g} is too large for this swing")
        return loss

    def steady_transmission(self, drive_v, carrier_hz=None) -> np.ndarray:
        """The field transmission a still drive settles to (:func:`~linkelf.core.signal.optical.microring.ring_through_transmission`),
        at the loss that drive moves the ring to."""
        detuning, rates = self.detuning_at(drive_v), self.rates(carrier_hz)
        if self.loss_shift_ratio == 0:
            return ring_through_transmission(detuning, rates)
        return ring_through_transmission(detuning, rates, loss_per_s=self._loss(detuning, rates))

    def small_signal_response(self, f_hz, *, drive_v=0.0, power_w=1.0, carrier_hz=None) -> np.ndarray:
        """The detected power's response to the drive around ``drive_v``, W/V: the junction's pole as the block runs it, times the
        law's shift per volt there, times :func:`~linkelf.core.signal.optical.microring.ring_small_signal_response` with the loss
        moving with the resonance."""
        f = np.asarray(f_hz, dtype=float)
        rates = self.rates(carrier_hz)
        if self.loss_shift_ratio != 0:
            rates = RingRates(rates.coupling_per_s, float(self.loss_at(drive_v, carrier_hz)))
        ring = ring_small_signal_response(f, float(self.detuning_at(drive_v)), rates, power_w=power_w,
                                          loss_shift_ratio=self.loss_shift_ratio)
        if self.junction is None:
            pole = 1.0
        elif isinstance(self.junction, RationalFilter):
            pole = sos_response(self.junction.sos, f, 1 / self.timebase.dt_s)
        else:
            pole = self.junction._h(f)
        return float(self.shift_slope_at(drive_v)) * pole * ring

    def no_through(self) -> str:
        return "it turns a drive voltage and a carrier into a field"

    def stages(self) -> tuple:
        return (_electrical_stage("junction", self.junction, self.eo_s21),
                TransferCurve("resonance", curve=self.steady_transmission, takes="junction voltage, V",
                              gives="field transmission, settled"),
                Filter("resonator", self.forward))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"junction": None, "ring": None, "thermal": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk of the drive, not {chunk.kind}")
        carrier = _carrier(self.name, settings, chunk)
        state = dict(state or {"junction": None, "ring": None, "thermal": None})
        v, state["junction"] = _electrical_run(self.junction, np.asarray(chunk.values, dtype=float), state["junction"])
        if state["ring"] is None:
            state["ring"] = micro_ring_new(1 / self.timebase.dt_s, self.rates(carrier.carrier_hz))
        e = carrier.values
        detuning = self.detuning_at(v)
        loss = None
        if self.loss_shift_ratio != 0:
            loss = self._loss(detuning, RingRates(state["ring"].coupling_per_s, state["ring"].loss_per_s))
        if self._heated:                                   # the ring's own heat through its thermal pole
            if state.get("thermal") is None:
                state["thermal"] = RingThermal(float(self.thermal_tau_s), self.thermal_shift_hz_per_w(carrier.carrier_hz),
                                               float(self.mean_absorbed_w))
            on = e[0] if self.te_only and np.ndim(e) == 2 else e
            on, state["ring"], state["thermal"], _ = micro_ring_read_thermal(state["ring"], state["thermal"], on, detuning,
                                                                              loss_per_s=loss)
            e = np.stack([on, np.zeros_like(on)]) if self.te_only and np.ndim(e) == 2 else on
        elif self.te_only and np.ndim(e) == 2:
            first, state["ring"] = micro_ring_read(state["ring"], e[0], detuning, loss_per_s=loss)
            e = np.stack([first, np.zeros_like(first)])
        else:
            e, state["ring"] = micro_ring_read(state["ring"], e, detuning, loss_per_s=loss)
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=carrier.carrier_hz),
                             state=state, consumed=chunk.n, observables=_PowerReport(e))
