"""Optical sources: the CW laser and the EML, a laser and an electro-absorption modulator in one block.
"""

from __future__ import annotations

import dataclasses
import math
import warnings

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.linear import ConvolutionFIR, RationalFilter
from linkelf.blocks.stages import Filter, Source, TransferCurve
from linkelf.core.noise.optical.laser import _check_laser_profile, _check_rin
from linkelf.core.noise.phase_noise import SHARE_REPORTED, PhaseNoiseProfile
from linkelf.core.noise.streams import _MR_LOWEST
from linkelf.core.signal.optical.laser import cw_laser_new, cw_laser_read
from linkelf.core.signal.optical.modulators import ea_curve_at_corner, electro_absorption_phase, electro_absorption_transmission
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S, dbm_to_w
from linkelf.core.types import Chunk, Response, SettingUpdate, TimeBase
from linkelf.blocks.optical.electrodes import LumpedElectrode
from linkelf.blocks.optical.common import (OpticalNoise, _FIELD_UNIT, _OpticalPower, _PowerReport, _check_grid, _electrical_filter,
                                           _electrical_run, _electrical_stage, _filtered, _pole)
from linkelf.warn import TableRangeWarning

__all__ = ["CwLaser", "Eml"]

#: the samples of a drive an EML reads before it says that the drive leaves its curve: fewer are a start, not a run
_BEYOND_SAMPLES = 1024


def _polarizations(value) -> int:
    if value not in (None, 1, 2):
        raise ValueError(f"polarizations is 1 or 2 (or None, for configure to choose), not {value!r}")
    return 1 if value is None else int(value)


def _components(e: np.ndarray, polarizations: int) -> np.ndarray:
    """One component as (n,), two as (2, n), the second empty: the laser's light is in the first."""
    return e if polarizations == 1 else np.stack([e, np.zeros_like(e)])


def _laser_declarations(name: str, linewidth_hz, rin_db_per_hz, phase_noise=None) -> tuple:
    out = []
    if rin_db_per_hz is not None:
        out.append(OpticalNoise(f"{name}.rin", "intensity", rin_db_per_hz, "dB/Hz",
                                note="relative intensity noise, one-sided, on the power"))
    if linewidth_hz:
        out.append(OpticalNoise(f"{name}.phase", "phase", float(linewidth_hz), "Hz", signal_dependent=False,
                                note="Wiener phase: variance 2 pi linewidth tau over a time tau"))
    elif phase_noise is not None:
        out.append(OpticalNoise(f"{name}.phase", "phase", phase_noise, "dBc/Hz", signal_dependent=False,
                                note="a phase-noise profile L(f): its frequency noise f^2 S_phi summed into the phase"))
    return tuple(out)


def _check_laser_noise(name: str, linewidth_hz, rin_db_per_hz, phase_noise, f_min_hz=None, timebase: TimeBase | None = None) -> None:
    """A laser's noise as its block takes it: a linewidth or a phase-noise profile (one of them), a RIN that is a number, a pair of
    increasing frequencies, a callable or a :class:`~linkelf.core.noise.optical.laser.RinProfile`, and a
    ``phase_noise_f_min_hz`` only with a profile that is not white at every offset, within the stream's range at the block's rate."""
    if phase_noise is not None:
        if linewidth_hz:
            raise ValueError(f"{name}: give the phase noise once, linewidth_hz (a number) or phase_noise (a profile), not both")
        _check_laser_profile(phase_noise, name)
    _check_rin(rin_db_per_hz, name)
    if f_min_hz is None:
        return
    if phase_noise is None or phase_noise.white_fm_linewidth_hz is not None:
        raise ValueError(f"{name}: phase_noise_f_min_hz is the lowest frequency of a shaped phase-noise profile's frequency noise, "
                         "and " + ("there is no profile" if phase_noise is None else "this profile is white frequency noise at "
                                   "every offset, drawn exactly as a Wiener phase") + ", so it is not read: leave it None")
    fs = 1.0 / timebase.dt_s
    if not (math.isfinite(float(f_min_hz)) and fs * _MR_LOWEST <= float(f_min_hz) <= fs / _N_FFT):
        raise ValueError(f"{name}: phase_noise_f_min_hz lies between f_s / 2^48 = {fs * _MR_LOWEST:.3g} Hz and f_s / {_N_FFT} = "
                         f"{fs / _N_FFT:.4g} Hz at its rate, not {f_min_hz!r}")


#: the frequency resolution of the laser's shaped RIN and of each band of its profile's frequency-noise stream
_N_FFT = 4096


@dataclass
class CwLaser(_OpticalPower, Block):
    """A continuous-wave laser: a source of light, E = sqrt(P (1 + n_RIN(t))) exp(j phi(t)).

    It takes no input. It is the first block of a side chain that feeds an external modulator's carrier
    (:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>`), and the time-domain engine steps it over the samples the
    modulator's drive holds in each chunk. Its field is :func:`~linkelf.core.signal.optical.laser.cw_laser_new` read chunk by chunk
    (:func:`~linkelf.core.signal.optical.laser.cw_laser_read`), so it is the field :func:`~linkelf.core.signal.optical.laser.cw_laser_field` gives on the
    whole run, from the generator the engine spawns for the block from the run's seed.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    power_dbm : float, default 0
        Average power.
    wavelength_nm : float, default 1310
        Vacuum wavelength of the carrier; the chunks carry its frequency c / lambda.
    linewidth_hz : float, default 0
        Lorentzian full width at half maximum: the phase wanders with variance 2 pi linewidth tau over a time tau.
    rin_db_per_hz : float, pair, callable or RinProfile, optional
        One-sided relative intensity noise, as :func:`~linkelf.core.signal.optical.laser.cw_laser_field` takes it: a level in
        dB/Hz, a pair ``(f_hz, dB/Hz)`` (linear in frequency, held beyond its ends), a callable ``f_hz -> dB/Hz``, or a
        :class:`~linkelf.core.noise.optical.laser.RinProfile`, the RIN spectrum type (log frequency, held beyond its ends). None: none.
    polarizations : {1, 2}, optional
        Components of the field it gives, the light in the first; None: as :func:`~linkelf.system.config.configure`
        chooses for the link.
    phase0_rad : float, default 0
        Phase of the first sample.
    phase_noise : PhaseNoiseProfile, optional, keyword only
        The phase noise as a profile on the optical carrier, in place of ``linewidth_hz``: a
        :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` from a linewidth
        (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_linewidth`) or from a frequency-noise spectrum in
        Hz^2/Hz (:meth:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_frequency_noise`), extended beyond its points as
        white frequency noise (``beyond="white_fm"``). Its frequency noise is drawn from f_s / 2^24 to f_s / 2 and summed into
        the phase (:func:`~linkelf.core.signal.optical.laser.cw_laser_new`); one that is white at every offset draws the
        linewidth's Wiener phase. None: the linewidth.
    phase_noise_f_min_hz : float, optional, keyword only
        The lowest frequency of a shaped profile's frequency noise a run draws, f_s / 2^48 to f_s / 4096 at the block's rate;
        None: f_s / 2^24. Below it the frequency noise is a slow wander of the carrier that the run leaves out, and a run says so
        when that part matters (``FrequencyNoiseBandWarning``); a lower one draws it, at the cost of a few slower bands of the
        stream (:func:`~linkelf.core.noise.streams.multirate_noise_new`). Only with a profile that is not white at every offset.

    Raises
    ------
    ValueError
        Polarizations other than 1 or 2, a wavelength not above 0, a negative linewidth, a linewidth and a phase-noise profile both,
        a phase-noise profile that is not one, whose rule beyond its points is not white frequency noise or that carries spurs,
        a RIN that is none of its four forms (a string among them, one that reads as a number too),
        a RIN pair whose frequencies do not increase or whose two arrays differ in length, and a
        ``phase_noise_f_min_hz`` with no profile, with a white one, or outside its range.

    Warns
    -----
    RinTableRangeWarning
        When a run starts it, a RIN table (a pair or a profile) held flat beyond its ends inside the run's band (0 to f_s / 2),
        where that held part, above its last point or below its first, holds more than a tenth of the RIN's variance: the warning
        says how much (:class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`).
    FrequencyNoiseTableRangeWarning
        When a run starts it, a shaped phase-noise profile's table held as white frequency noise beyond its points inside the band
        drawn, where that held part holds more than a tenth
        (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`).
    FrequencyNoiseBandWarning
        When a run starts it, a shaped phase-noise profile whose frequency noise below the lowest frequency drawn holds more than a
        tenth of the phase's change over the line's coherence delay (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`).

    Notes
    -----
    Its linewidth and RIN are settings (knobs), declared as noise of the block (:class:`OpticalNoise`) and realized by its
    code; a phase-noise profile is declared the same way. Not modelled: a relaxation-oscillation peak beyond what a RIN table or
    profile states, wavelength drift, light reflected back into the cavity; and the RIN and the phase noise are drawn
    independently, so where dispersion, a ring or a reflection turns the phase noise into intensity noise, the
    cross term of a real laser's correlated noise is missing.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> laser = CwLaser("laser", tb, power_dbm=10.0, wavelength_nm=1271.0)
    >>> window = Chunk(np.zeros(4), 0, tb, "waveform", "")
    >>> out = laser.process(window, laser.init_state(tb, np.random.default_rng(1))).out
    >>> out.kind, out.unit, np.round(np.abs(out.values) ** 2 * 1e3, 9).tolist(), round(out.carrier_hz / 1e12, 3)
    ('field', 'sqrt(W)', [10.0, 10.0, 10.0, 10.0], 235.871)
    """

    name: str
    timebase: TimeBase
    power_dbm: float = 0.0
    wavelength_nm: float = 1310.0
    linewidth_hz: float = 0.0
    rin_db_per_hz: object = None
    polarizations: int | None = None
    phase0_rad: float = 0.0
    phase_noise: PhaseNoiseProfile | None = field(default=None, kw_only=True)
    phase_noise_f_min_hz: float | None = field(default=None, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("power_dbm", "value", "dBm"), Knob("wavelength_nm", "value", "nm"), Knob("linewidth_hz", "value", "Hz"),
             Knob("rin_db_per_hz", "value", "dB/Hz"))
    input_domain = None
    output_domain = "field"
    output_kind = "field"

    def __post_init__(self):
        _polarizations(self.polarizations)
        if not self.wavelength_nm > 0:
            raise ValueError(f"{self.name}: wavelength_nm must be more than 0")
        if self.linewidth_hz < 0:
            raise ValueError(f"{self.name}: linewidth_hz cannot be negative")
        _check_laser_noise(self.name, self.linewidth_hz, self.rin_db_per_hz, self.phase_noise, self.phase_noise_f_min_hz,
                           self.timebase)

    @property
    def carrier_hz(self) -> float:
        """The optical frequency c / lambda of the carrier, Hz."""
        return SPEED_OF_LIGHT_M_S / (self.wavelength_nm * 1e-9)

    def noise_declarations(self) -> tuple:
        """The laser's noise, :class:`OpticalNoise`: its RIN and its phase noise, those it has."""
        return _laser_declarations(self.name, self.linewidth_hz, self.rin_db_per_hz, self.phase_noise)

    def no_through(self) -> str:
        return "it is a source of light"

    def quiet(self) -> "CwLaser":
        """The same laser with no RIN and no phase noise: its power and its phase at the start, held."""
        return dataclasses.replace(self, linewidth_hz=0.0, rin_db_per_hz=None, phase_noise=None, phase_noise_f_min_hz=None)

    def stages(self) -> tuple:
        return Source("field", self.forward, what="field", declares=self.noise_declarations()), TransferCurve.linear()

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return cw_laser_new(1 / timebase.dt_s, dbm_to_w(self.power_dbm), rng, linewidth_hz=self.linewidth_hz,
                            rin_db_per_hz=self.rin_db_per_hz, phase0_rad=self.phase0_rad, n_fft=_N_FFT, phase_noise=self.phase_noise,
                            f_min_hz=self.phase_noise_f_min_hz, name=self.name)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        e, state = cw_laser_read(state, chunk.n)
        out = Chunk(_components(e, _polarizations(self.polarizations)), chunk.start, self.timebase, "field", _FIELD_UNIT,
                    carrier_hz=self.carrier_hz)
        return ProcessResult(out=out, state=state, consumed=chunk.n, observables=_PowerReport(out.values))


@dataclass
class Eml(_OpticalPower, Block):
    """An electro-absorption modulated laser: a DFB laser and an electro-absorption modulator in one block.

    Its laser is a :class:`CwLaser`'s (the same field from the same generator), and its modulator runs the three
    stages on it: the electrode's response on the drive, the curve E_out = E_laser sqrt(T(V)) exp(j (alpha / 2) ln T(V))
    (:func:`~linkelf.core.signal.optical.modulators.electro_absorption_transmission`, T the measured power transmission of the drive plus
    ``bias_v``, alpha the chirp factor), and an optional optical pole. It takes the drive alone. Its laser's RIN and phase noise ride on
    the field the curve gives, so the optical pole filters them with it.

    The chirp factor is a number, ``chirp_alpha``, or one that follows the bias, ``chirp_alpha_curve``: alpha(V) against the
    voltage at the curve, as an EAM's alpha follows its absorption (positive where it absorbs little, through zero and negative
    where it absorbs most), whose phase is the integral of (alpha(V) / 2) d(ln T) along the curve
    (:func:`~linkelf.core.signal.optical.modulators.electro_absorption_phase`). Both engines take it through the
    curve's stage, :meth:`transmission`, which the time domain runs. :meth:`at_corner` gives the same EML at a temperature corner: its bias, its curve's voltage stretch about the
    bias and its junction's capacitance.

    The electrode's response is a single pole (``bandwidth_hz``, the voltage form), the junction of its electrical port
    (``input_port``, a :class:`LumpedElectrode` where a driver's network section ends), or a measured response of driver
    and modulator together (``eo_s21``), as at :class:`MachZehnder`.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    curve : pair of array_like or callable
        T(V), the power transmission in [0, 1]: a table ``(v, T)`` with increasing voltages, interpolated in dB, or a
        callable.
    chirp_alpha : float, default 0
        The chirp factor alpha, sign as in :mod:`linkelf.core.signal.optical.field` (alpha > 0 raises the frequency as the
        transmission rises).
    bias_v : float, default 0
        Added to the drive before the curve.
    insertion_loss_db : float, default 0
    bandwidth_hz, optical_bandwidth_hz : float, optional
        The electrode's and the optical output's poles, as :class:`MachZehnder`'s.
    power_dbm, wavelength_nm, linewidth_hz, rin_db_per_hz, polarizations, phase0_rad
        Its laser's, as :class:`CwLaser`'s: the RIN a level, a pair, a callable or a
        :class:`~linkelf.core.noise.optical.laser.RinProfile`.
    phase_noise : PhaseNoiseProfile, optional, keyword only
        Its laser's phase noise as a profile, in place of ``linewidth_hz``, as :class:`CwLaser`'s.
    phase_noise_f_min_hz : float, optional, keyword only
        The lowest frequency of a shaped profile's frequency noise a run draws, as :class:`CwLaser`'s.
    input_port : LumpedElectrode, optional, keyword only
        The modulator's electrical port, as :class:`MachZehnder` takes it: the load of a driver's network section (an
        EML's termination and junction), and the junction's divider on the port's voltage. Not with ``bandwidth_hz`` or ``eo_s21``.
    eo_s21 : Response, optional, keyword only
        A measured response of driver and EML together, as :class:`MachZehnder` takes it.
    chirp_alpha_curve : pair of array_like or callable, optional, keyword only
        alpha(V), the chirp factor against the voltage at the curve (the drive plus ``bias_v``, as T(V) takes it): a table
        ``(v, alpha)`` with increasing voltages, linear between them and held beyond, or a callable, read over the span of a
        tabulated curve and held beyond it (with a callable curve, give a table). In place of ``chirp_alpha``, which then stays 0.
        None: the constant ``chirp_alpha``, as before. A table of one constant gives that constant's field to the last bit.

    Raises
    ------
    ValueError
        No curve, a curve table outside [0, 1], polarizations other than 1 or 2, a wavelength not above 0, a negative linewidth, more
        than one electrical response, an ``input_port`` that is not an electrode, and an ``eo_s21`` that
        :class:`~linkelf.blocks.optical.modulators.MachZehnder` refuses, among them one too short to run; a
        ``chirp_alpha_curve`` with a ``chirp_alpha`` other than 0, one whose voltages do not increase or whose values are not
        finite, and a callable one with a callable curve; its laser's noise as :class:`CwLaser` refuses it (a linewidth and a
        phase-noise profile both, a profile not extended as white frequency noise or with spurs, a RIN of none of its forms, a
        string among them, a RIN pair whose frequencies do not increase, a ``phase_noise_f_min_hz`` with no shaped profile or out
        of its range).

    Warns
    -----
    TableRangeWarning
        Once in a run whose drive, the bias included, is outside a tabulated curve's voltages for more than a tenth of its samples: the
        transmission is held at the curve's end there (:class:`~linkelf.warn.TableRangeWarning`).
    RinTableRangeWarning
        When a run starts it, its laser's RIN table held flat beyond its ends where that part holds more than a tenth of the RIN's
        variance, as :class:`CwLaser` warns (:class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`).
    FrequencyNoiseTableRangeWarning
        When a run starts it, its laser's shaped phase-noise profile's table held beyond its points, as :class:`CwLaser` warns
        (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`).
    FrequencyNoiseBandWarning
        When a run starts it, its laser's frequency noise below the lowest frequency drawn, as :class:`CwLaser` warns
        (:class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`).

    Notes
    -----
    **Which slope.** The received levels rise with the symbol where T rises with V over the drive's swing around ``bias_v``, as
    for a curve given against the junction's voltage with its sign (the example's, reverse bias negative). A table of T against
    a reverse bias in positive volts falls with V, and so do the levels: the link inverts, as a :class:`MachZehnder` on its
    falling slope does, and a slicer refuses its levels. Give the voltages with their sign, or invert the drive (a negative
    ``amplitude_v`` on the transmitter).

    **A temperature corner** (:meth:`at_corner`). An uncooled EML tracks its bias with the temperature, as its absorption edge drifts
    against the laser's line, and its curve's slope changes; the corner's curve is the nominal one moved to the corner's bias and
    stretched about it, T_c(V) = T(V_b0 + (V - V_b) / sigma) (:func:`~linkelf.core.signal.optical.modulators.ea_curve_at_corner`),
    alpha(V) moved with it, and the junction's capacitance is the corner's.

    Not modelled: the laser's own chirp from the modulator's load, light reflected into the cavity, a junction capacitance that
    follows the bias within a swing; and its laser's RIN and phase noise are drawn independently, so where
    dispersion, a ring or a reflection turns the phase noise into intensity noise, the cross term of a real laser's correlated
    noise is missing.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> eml = Eml("eml", tb, curve=([-2.0, 0.0], [0.05, 0.8]), chirp_alpha=0.5, power_dbm=3.0, bias_v=-1.0)
    >>> out = eml.process(Chunk(np.array([1.0, 0.0, -1.0]), 0, tb, "waveform", "V"), eml.init_state(tb, np.random.default_rng(1))).out
    >>> np.round(np.abs(out.values) ** 2 / dbm_to_w(3.0), 6).tolist()               # T at the drive plus the bias
    [0.8, 0.2, 0.05]

    alpha following the bias, the cubic fitted to the twelve measured level values of an O-band CWDM EML (IEEE 802.3df
    contribution johnson_3df_01a_221011), tabulated over -2.0 to -0.9 V and held beyond:

    >>> v = np.linspace(-2.0, -0.9, 111)
    >>> cubic = (v, 1.669 * v ** 3 + 6.607 * v ** 2 + 10.273 * v + 6.692)
    >>> eam = Eml("eml", tb, curve=lambda x: 10 ** (-3.6 * np.clip(-0.52 - x, 0, None) ** 3 / 10), bias_v=-1.45,
    ...           chirp_alpha_curve=cubic)
    >>> levels = -1.45 + 0.3 * np.array([-1, -1 / 3, 1 / 3, 1])                   # four equal steps over 0.6 Vpp
    >>> (np.round(np.interp(levels, *cubic), 2) + 0.0).tolist()                    # the published 0, 0.43, 0.76 and 1.08
    [0.0, 0.43, 0.76, 1.08]
    >>> phase = np.angle(eam.transmission(levels - eam.bias_v))
    >>> bool(np.all(np.diff(phase) > 0))                                            # the phase rises with the light
    True
    """

    name: str
    timebase: TimeBase
    curve: object = None
    chirp_alpha: float = 0.0
    bias_v: float = 0.0
    insertion_loss_db: float = 0.0
    bandwidth_hz: float | None = None
    optical_bandwidth_hz: float | None = None
    power_dbm: float = 0.0
    wavelength_nm: float = 1310.0
    linewidth_hz: float = 0.0
    rin_db_per_hz: object = None
    polarizations: int | None = None
    phase0_rad: float = 0.0
    input_port: object = field(default=None, kw_only=True)
    eo_s21: Response | None = field(default=None, kw_only=True)
    chirp_alpha_curve: object = field(default=None, kw_only=True)
    phase_noise: PhaseNoiseProfile | None = field(default=None, kw_only=True)
    phase_noise_f_min_hz: float | None = field(default=None, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("bias_v", "value", "V"), Knob("chirp_alpha", "value"), Knob("insertion_loss_db", "value", "dB"),
             Knob("bandwidth_hz", "value", "Hz"), Knob("power_dbm", "value", "dBm"), Knob("wavelength_nm", "value", "nm"),
             Knob("linewidth_hz", "value", "Hz"), Knob("rin_db_per_hz", "value", "dB/Hz"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"
    electrode: RationalFilter | ConvolutionFIR | None = field(init=False, repr=False)
    optical: RationalFilter | None = field(init=False, repr=False)

    def __post_init__(self):
        if self.curve is None:
            raise ValueError(f"{self.name}: give the curve T(V), a table (v, T) or a callable")
        if not callable(self.curve):
            self.curve = tuple(np.asarray(a, dtype=float) for a in self.curve)
        _polarizations(self.polarizations)
        if not self.wavelength_nm > 0 or self.linewidth_hz < 0:
            raise ValueError(f"{self.name}: wavelength_nm must be more than 0 and linewidth_hz 0 or more")
        _check_laser_noise(self.name, self.linewidth_hz, self.rin_db_per_hz, self.phase_noise, self.phase_noise_f_min_hz,
                           self.timebase)
        if not callable(self.curve):                                         # the table's points lie in [0, 1]
            electro_absorption_transmission(self.curve[0], self.curve, chirp_alpha=0.0)
        if self.chirp_alpha_curve is not None:
            if self.chirp_alpha:
                raise ValueError(f"{self.name}: give chirp_alpha or chirp_alpha_curve, one of them (chirp_alpha stays 0 with a curve)")
            if not callable(self.chirp_alpha_curve):
                self.chirp_alpha_curve = tuple(np.asarray(a, dtype=float).ravel() for a in self.chirp_alpha_curve)
            try:
                electro_absorption_phase(np.zeros(1), self.curve, self.chirp_alpha_curve)           # refuses what it cannot read
            except ValueError as err:
                raise ValueError(f"{self.name}: {err}") from err
        self.electrode = _electrical_filter(self.name, self.timebase, f"{self.name}.electrode", bandwidth_hz=self.bandwidth_hz,
                                            input_port=self.input_port, eo_s21=self.eo_s21)
        self.optical = _pole(self.optical_bandwidth_hz, self.timebase, f"{self.name}.optical")

    @property
    def carrier_hz(self) -> float:
        """The optical frequency of its laser, Hz."""
        return SPEED_OF_LIGHT_M_S / (self.wavelength_nm * 1e-9)

    def _alpha(self):
        """The chirp factor its curve takes: ``chirp_alpha_curve`` when given, else ``chirp_alpha``."""
        return self.chirp_alpha if self.chirp_alpha_curve is None else self.chirp_alpha_curve

    def transmission(self, drive_v) -> np.ndarray:
        """The curve: the complex field transmission at a drive (after the electrode's filter), the bias added; its phase from
        ``chirp_alpha``, or from alpha(V) (``chirp_alpha_curve``)."""
        return electro_absorption_transmission(np.asarray(drive_v, dtype=float) + self.bias_v, self.curve,
                                               chirp_alpha=self._alpha(), insertion_loss_db=self.insertion_loss_db)

    def at_corner(self, bias_v: float, *, stretch: float = 1.0, c_junction_f: float | None = None) -> "Eml":
        """The same EML at a temperature corner: biased at ``bias_v``, its curve (and alpha(V)) moved to that bias and stretched
        about it by ``stretch``, and its junction's capacitance ``c_junction_f`` (class notes).

        Parameters
        ----------
        bias_v : float
            The corner's bias, V_b: the curve's point that sat at this EML's bias sits there.
        stretch : float, default 1
            sigma, the voltage stretch about the bias (:func:`~linkelf.core.signal.optical.modulators.ea_curve_at_corner`): above 1
            a softer curve, as a cold EAM's.
        c_junction_f : float, optional
            The corner's junction capacitance, on its :class:`LumpedElectrode` port. None: the port as it is.

        Returns
        -------
        Eml
            A new block of the same name; this one does not change. A constant ``chirp_alpha`` stays as it is.

        Raises
        ------
        ValueError
            A stretch not above 0, or a capacitance with no :class:`LumpedElectrode` port to put it on.

        Examples
        --------
        >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
        >>> eml = Eml("eml", tb, curve=([-2.0, -1.45, -1.0], [0.1, 0.5, 0.9]), bias_v=-1.45)
        >>> cold = eml.at_corner(-2.35, stretch=1.92)
        >>> cold.bias_v, round(float(abs(cold.transmission(0.0)) ** 2), 12)          # the bias's point moved with it
        (-2.35, 0.5)
        """
        port = self.input_port
        if c_junction_f is not None:
            if not isinstance(port, LumpedElectrode):
                raise ValueError(f"{self.name}: a junction capacitance goes on a LumpedElectrode port, and this EML has "
                                 f"{type(port).__name__ if port is not None else 'none'}")
            port = dataclasses.replace(port, c_junction_f=float(c_junction_f))
        move = dict(nominal_bias_v=self.bias_v, bias_v=float(bias_v), stretch=stretch)
        alpha_curve = None if self.chirp_alpha_curve is None else ea_curve_at_corner(self.chirp_alpha_curve, **move)
        return dataclasses.replace(self, curve=ea_curve_at_corner(self.curve, **move), bias_v=float(bias_v), input_port=port,
                                   chirp_alpha_curve=alpha_curve)

    def noise_declarations(self) -> tuple:
        """Its laser's noise, as :meth:`CwLaser.noise_declarations`."""
        return _laser_declarations(self.name, self.linewidth_hz, self.rin_db_per_hz, self.phase_noise)

    def no_through(self) -> str:
        return "it turns a drive voltage into a field"

    def quiet(self) -> "Eml":
        """The same EML with no RIN and no phase noise on its laser."""
        return dataclasses.replace(self, linewidth_hz=0.0, rin_db_per_hz=None, phase_noise=None, phase_noise_f_min_hz=None)

    def stages(self) -> tuple:
        return (Source("laser", what="field", declares=self.noise_declarations()),
                _electrical_stage("electrode", self.electrode, self.eo_s21),
                TransferCurve("electro-absorption", self.forward, curve=self.transmission, takes="drive, V",
                              gives="field transmission"),
                Filter("optical", form=None if self.optical is None else self.optical.zpk,
                       h=None if self.optical is None else self.optical._h))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        laser = cw_laser_new(1 / timebase.dt_s, dbm_to_w(self.power_dbm), rng, linewidth_hz=self.linewidth_hz,
                             rin_db_per_hz=self.rin_db_per_hz, phase0_rad=self.phase0_rad, n_fft=_N_FFT, phase_noise=self.phase_noise,
                             f_min_hz=self.phase_noise_f_min_hz, name=self.name)
        return {"laser": laser, "electrode": None, "optical": None, "beyond": (0, 0)}

    def _count_beyond(self, v, seen: tuple) -> tuple:
        """``(samples beyond the curve's voltages, samples)`` with ``v``'s added, and the run's one warning when they pass a tenth
        (rule 4); a callable curve has no ends."""
        if callable(self.curve) or seen is None:
            return seen
        lo, hi = float(self.curve[0][0]), float(self.curve[0][-1])
        x = v + self.bias_v
        out, n = seen[0] + int(np.count_nonzero((x < lo) | (x > hi))), seen[1] + x.size
        if out <= SHARE_REPORTED * n or n < _BEYOND_SAMPLES:
            return out, n
        warnings.warn(f"{self.name}: its drive, the bias included, is outside its curve's voltages ({lo:g} to {hi:g} V) for more than a "
                      "tenth of the run, and the transmission is held at the curve's end there; give a curve that covers the bias and "
                      "the drive's swing", TableRangeWarning, stacklevel=2)
        return None                                               # said: once per run

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform":
            raise ValueError(f"{self.name} takes a waveform chunk of the drive, not {chunk.kind}")
        state = dict(state)
        laser, state["laser"] = cw_laser_read(state["laser"], chunk.n)
        v, state["electrode"] = _electrical_run(self.electrode, np.asarray(chunk.values, dtype=float), state["electrode"])
        state["beyond"] = self._count_beyond(v, state["beyond"])
        e = _components(laser * self.transmission(v), _polarizations(self.polarizations))
        e, state["optical"] = _filtered(self.optical, e, state["optical"])
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=self.carrier_hz),
                             state=state, consumed=chunk.n, observables=_PowerReport(e))
