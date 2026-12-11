"""External modulators on the field: the Mach-Zehnder and the micro-ring.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.linear import ConvolutionFIR, RationalFilter
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.operators.sampled_filters import sos_response
from linkelf.core.signal.optical.microring import (RingFigures, RingRates, micro_ring_new, micro_ring_read,
                                                   ring_figures, ring_rates, ring_rates_from_q, ring_round_trip_s,
                                                   ring_small_signal_response, ring_through_transmission)
from linkelf.core.signal.optical.modulators import mach_zehnder_transmission
from linkelf.core.types import Chunk, Response, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_FIELD_UNIT, _OpticalPower, _PowerReport, _check_grid, _electrical_filter, _electrical_run,
                                           _electrical_stage, _filtered, _pole)

__all__ = ["MachZehnder", "MicroRing"]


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
    field; the statistical engine's pattern path carries it through the filter too.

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
    increase with the symbol, and the pattern path reports the levels and thresholds as the slicer sees them, rising, so they can be
    given to one. The field of this modulator under a drive v at the default bias is that of one biased at -V_pi / 2, the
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


_COUPLINGS = ("under", "over")


@dataclass
class MicroRing(_OpticalPower, Block):
    """A micro-ring modulator, the external modulator of a silicon-photonics transmitter: drive (V) and carrier
    (field) in, field out.

    The drive passes the junction's electrical response (a single pole, ``bandwidth_hz``; or the junction of a
    :class:`LumpedElectrode`, its ``input_port``, where a driver's network section ends; or a measured ``eo_s21``) and
    moves the ring's resonance by ``resonance_shift_hz_per_v``; the ring is the coupled-mode equation in time,
    da/dt = (j w0(v) - 1/tau) a + kappa s_in, s_out = s_in - kappa a, with w0 = 2 pi (``detuning_hz`` + shift (v + ``bias_v``)) the resonance's offset from the laser
    (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`). Its memory, the photon lifetime, shapes the eye at 100 GBd and more,
    so it is not a static curve alone: its :class:`~linkelf.blocks.stages.TransferCurve` declares the transmission a still drive
    settles to, :meth:`steady_transmission`, and the resonator after it, a filter that moves with the drive, holds the code and the
    memory. Its curve is not linear, so the statistical engine takes such a link by its patterns. In the time domain the laser's noise
    rides on the carrier and the resonator, which moves with the drive, filters it and turns its phase noise into intensity noise; the
    pattern path takes it there too, to first order: the ring is linear in the field for a given drive, so the noise reaches each
    decision through the ring's own step, sample by sample, along that pattern's drive (:func:`~linkelf.engines.statistical.patterns.pattern_walk`). Integration is exact for a drive and a carrier
    held over each sample, stable for any step, and the ring's amplitude is carried across chunks; a run starts in the
    steady state of its first sample.

    The ring is given by its geometry, coupling and loss (``radius_m`` or ``round_trip_length_m``, ``group_index``,
    ``power_coupling``, ``round_trip_loss_db``: :func:`~linkelf.core.signal.optical.microring.ring_rates`), or by its data sheet
    (``q_loaded``, ``extinction_ratio_db`` at resonance and ``coupling``, :func:`~linkelf.core.signal.optical.microring.ring_rates_from_q`,
    which needs the carrier's frequency). The carrier comes on the second input ``"carrier"``, as for a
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
    coupling : {"under", "over"}, default "under"
        Which ring of that depth, with the data-sheet form.
    detuning_hz : float, default 0
        f_res - f_laser at 0 V on the junction: positive when the resonance is above the laser.
    resonance_shift_hz_per_v : float, default 0
        How far a volt moves the resonance (a depletion junction's, a few GHz/V; its sign is the device's).
    bias_v : float, default 0
        Added to the drive after the junction's filter.
    bandwidth_hz : float, optional
        The junction's pole (its RC); None: none (or another form below).
    te_only : bool, default False
        It modulates the first polarization component and blocks the second: polarization-dependent.
    input_port : LumpedElectrode, optional, keyword only
        The ring's electrical port, as :class:`MachZehnder` takes it: the load of a driver's network section, and the
        junction's divider on the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
    eo_s21 : Response, optional, keyword only
        A measured response of driver and ring together, as :class:`MachZehnder` takes it.

    Raises
    ------
    ValueError
        Both forms of the ring or neither (the geometry, or the data sheet's Q and extinction ratio), a form given in part, an unknown
        ``coupling``, rates it cannot have, more than one electrical response, an ``input_port`` that is not an electrode, and an
        ``eo_s21`` that :class:`MachZehnder` refuses, among them one too short to run.

    Notes
    -----
    **Which slope.** The transmission rises with the drive when the drive moves the resonance away from the laser:
    ``detuning_hz`` and ``resonance_shift_hz_per_v`` of one sign, as in the example, while the swing does not carry the resonance
    across the laser. Of opposite signs the drive pulls the resonance onto the laser, the transmission falls as the drive rises,
    and so do the received levels: the link inverts, as a :class:`MachZehnder` on its falling slope does, and the receiver corrects
    its polarity and says so. Put the resonance on the other side of the laser, or invert the drive (a negative
    ``amplitude_v`` on the transmitter), for a link that does not invert.

    Not modelled: a loss that moves with the drive (:func:`~linkelf.core.signal.optical.microring.micro_ring_read` takes one), the
    junction's nonlinear shift against voltage, self-heating and the locking loop that holds the detuning (later), the ring's other resonances (one free spectral range away), the drop port.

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
    coupling: str = "under"
    detuning_hz: float = 0.0
    resonance_shift_hz_per_v: float = 0.0
    bias_v: float = 0.0
    bandwidth_hz: float | None = None
    te_only: bool = False
    input_port: object = field(default=None, kw_only=True)
    eo_s21: Response | None = field(default=None, kw_only=True)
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
        if self.coupling not in _COUPLINGS:
            raise ValueError(f"{self.name}: coupling must be one of {_COUPLINGS}")
        if geometry:
            self.rates()                                                     # refuses a bad coupling or loss
        else:
            ring_rates_from_q(self.q_loaded, self.extinction_ratio_db, 1.0, coupling=self.coupling)
        self.junction = _electrical_filter(self.name, self.timebase, f"{self.name}.junction", bandwidth_hz=self.bandwidth_hz,
                                           input_port=self.input_port, eo_s21=self.eo_s21)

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
        """f_res - f_laser at a junction voltage (the drive after the junction's filter, before the bias), Hz."""
        return self.detuning_hz + self.resonance_shift_hz_per_v * (np.asarray(drive_v, dtype=float) + self.bias_v)

    def steady_transmission(self, drive_v, carrier_hz=None) -> np.ndarray:
        """The field transmission a still drive settles to (:func:`~linkelf.core.signal.optical.microring.ring_through_transmission`)."""
        return ring_through_transmission(self.detuning_at(drive_v), self.rates(carrier_hz))

    def small_signal_response(self, f_hz, *, drive_v=0.0, power_w=1.0, carrier_hz=None) -> np.ndarray:
        """The detected power's response to the drive around ``drive_v``, W/V: the junction's pole as the block runs it, times the
        shift per volt, times :func:`~linkelf.core.signal.optical.microring.ring_small_signal_response`."""
        f = np.asarray(f_hz, dtype=float)
        ring = ring_small_signal_response(f, float(self.detuning_at(drive_v)), self.rates(carrier_hz), power_w=power_w)
        if self.junction is None:
            pole = 1.0
        elif isinstance(self.junction, RationalFilter):
            pole = sos_response(self.junction.sos, f, 1 / self.timebase.dt_s)
        else:
            pole = self.junction._h(f)
        return self.resonance_shift_hz_per_v * pole * ring

    def no_through(self) -> str:
        return "it turns a drive voltage and a carrier into a field"

    def stages(self) -> tuple:
        return (_electrical_stage("junction", self.junction, self.eo_s21),
                TransferCurve("resonance", curve=self.steady_transmission, takes="junction voltage, V",
                              gives="field transmission, settled"),
                Filter("resonator", self.forward))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"junction": None, "ring": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk of the drive, not {chunk.kind}")
        carrier = _carrier(self.name, settings, chunk)
        state = dict(state or {"junction": None, "ring": None})
        v, state["junction"] = _electrical_run(self.junction, np.asarray(chunk.values, dtype=float), state["junction"])
        if state["ring"] is None:
            state["ring"] = micro_ring_new(1 / self.timebase.dt_s, self.rates(carrier.carrier_hz))
        e = carrier.values
        if self.te_only and np.ndim(e) == 2:
            first, state["ring"] = micro_ring_read(state["ring"], e[0], self.detuning_at(v))
            e = np.stack([first, np.zeros_like(first)])
        else:
            e, state["ring"] = micro_ring_read(state["ring"], e, self.detuning_at(v))
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=carrier.carrier_hz),
                             state=state, consumed=chunk.n, observables=_PowerReport(e))
