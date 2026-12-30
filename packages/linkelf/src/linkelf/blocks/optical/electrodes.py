"""A modulator's electrical port: where the driver's network ends, and what the electrode passes to the curve.

The driver is a Thevenin (or Norton) :class:`~linkelf.blocks.network.TxPort` into a network section (bond wire, flip-chip,
package) that ends in the modulator's electrical port, as the receive side ends in a TIA's
:class:`~linkelf.blocks.network.RxPort`. A modulator takes the port as its ``input_port``
(:class:`~linkelf.blocks.optical.MachZehnder`, :class:`~linkelf.blocks.optical.Eml`, :class:`~linkelf.blocks.optical.MicroRing`), and
the port does two things:

- it closes the section: its impedance is the section's load (:meth:`reflection`, :meth:`impedance`), so the driver sees the
  modulator, and the reflections between them and the termination are in the section's one transfer function, the voltage at the
  port per the driver's waveform;
- its electrode's own response (:meth:`response`) takes that voltage to the one that drives the curve: the junction's voltage of a
  lumped electrode, the voltage a travelling-wave electrode's light sees on average. The modulator runs it as its electrical
  :class:`~linkelf.blocks.stages.Filter`, before its curve.

Two kinds, with the physics in :mod:`linkelf.core.signal.optical.electrodes`:

- :class:`LumpedElectrode`: a termination R_T in parallel with the junction, a series R_s and the capacitance C_j, or a measured
  ``.s1p`` of the port, for an electro-absorption modulator, a micro-ring or a short Mach-Zehnder;
- :class:`TravellingWaveElectrode`: a terminated line (Z_0, a loss growing as the square root of frequency, n_m, length, the
  termination) beside the light of group index n_o, for a Mach-Zehnder; its response is the closed form of the walk-off, or a
  measured EO S21. A silicon modulator's line is loaded by its junction along it (``junction_c_f_per_m``, ``junction_r_ohm_m``),
  and the curve then takes the junction's voltage.

**Impedances are per leg**, as at :class:`~linkelf.blocks.network.TxPort` and :class:`~linkelf.blocks.network.RxPort`, and the
reference is ``z0_ohm``: the section's differential view doubles every impedance and its reference alike, so its voltage ratios
are those of the circuit with these values. For a single-ended electrode (a signal and a ground, as on most electro-absorption
modulators and many travelling-wave ones) they are its own values, with the driver's ``r_ohm`` its single-ended output resistance;
for a differential electrode they are half the differential values (a line's odd-mode impedance). The port's voltage is what the
curve's ``v_pi_v`` and table are read against.

**No network.** A modulator given a port with no section before it takes its drive as the voltage at the port: an ideal driver,
with no impedance and no network. Its electrode's response still applies. So the voltage form of today, a drive straight into
the modulator behind one pole, is an ideal driver into a :class:`LumpedElectrode` whose R_s C_j puts the pole there.

Not modelled: the ports' noise (the termination's thermal noise), a common mode (a 4-port section cannot end here), an impedance
or a response that moves with the bias or the swing.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import ClassVar

import numpy as np

from linkelf.blocks.linear import ConvolutionFIR, RationalFilter
from linkelf.blocks.network import _file_given
from linkelf.core.analysis.tdr import one_port_renormalized
from linkelf.core.operators.filters import allpole_zpk
from linkelf.core.signal.analog.network import (ResponseRules, impedance_of_reflection, interp_measured, move_response,
                                                rc_impedance)
from linkelf.core.signal.analog.sparams import LF_REPAIR_POINTS, S2p
from linkelf.core.signal.optical.electrodes import (eo_response_per_port_voltage, junction_impedance, junction_response,
                                                    line_input_impedance, line_s2p, loaded_line, loaded_line_eo_response,
                                                    loaded_line_index, microwave_propagation_per_m, response_fir,
                                                    travelling_wave_delay_s, travelling_wave_eo_response, walk_off_bandwidth_hz)
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.types import Response, TimeBase
from linkelf.io.touchstone import limit_frequency_range, read_touchstone

__all__ = ["LumpedElectrode", "TravellingWaveElectrode"]

#: the fraction of the peak below which an electrode's FIR drops its leading ringing and its tail (with a skin loss and no conductor DC
#: resistance, the slow tail it drops is part of the DC response: 0.2 % for a 3 mm silicon electrode of 0.8 dB/cm/sqrt(GHz); a DC
#: resistance, ``conductor_r_dc_ohm_per_m``, ends that tail at the conductor's corner and the FIR keeps its DC)
FIR_THRESHOLD = 1e-6
#: the largest frequency step of the grid an electrode's closed-form response is sampled on for its FIR: a window of 100 ns
FIR_STEP_HZ = 10e6


def _eo_s21_too_short(f_hz) -> str:
    """Why a measured EO S21 on ``f_hz`` is too short to run, or ``""`` when it is not.

    Its FIR is the table moved onto the sample grid at the table's own step (:func:`_table_filter`), so it needs two points, the step
    being read from them; and with no point at DC, one more than the points the default rules' low-frequency repair of the phase
    rebuilds, :data:`~linkelf.core.signal.analog.sparams.LF_REPAIR_POINTS` + 1 = 11, as a network section's response does
    (:func:`~linkelf.core.signal.analog.network.response_too_short`)."""
    f_hz = np.asarray(f_hz, dtype=float).ravel()
    if f_hz.size < 2:
        return (f"an EO S21 of {f_hz.size} point{'s' if f_hz.size != 1 else ''} is too short: its FIR's grid step is read from its "
                "first two points, so it needs at least 2")
    if f_hz[0] != 0 and f_hz.size <= LF_REPAIR_POINTS:
        return (f"an EO S21 of {f_hz.size} points with no point at DC is too short for the low-frequency group-delay repair of its "
                f"phase, which rebuilds the lowest {LF_REPAIR_POINTS} points from the first point above them: it needs at least "
                f"{LF_REPAIR_POINTS + 1}, or a point at DC and at least 2")
    return ""


def _check_eo_s21(owner: str, table) -> None:
    """A measured EO S21: a Response of kind "frequency", two or more increasing frequencies (eleven with no point at DC,
    :func:`_eo_s21_too_short`), finite, a first value not 0."""
    if not isinstance(table, Response) or table.kind != "frequency":
        raise ValueError(f"{owner}: an EO S21 is a Response of kind 'frequency', not {type(table).__name__}")
    f, v = np.asarray(table.f_hz, dtype=float), np.asarray(table.values)
    if f.ndim != 1 or f.size < 2 or v.shape != f.shape or np.any(np.diff(f) <= 0) or f[0] < 0:
        raise ValueError(f"{owner}: an EO S21 needs two or more increasing frequencies from 0 up, one value each")
    short = _eo_s21_too_short(f)
    if short:
        raise ValueError(f"{owner}: {short}")
    if not np.all(np.isfinite(v)) or v[0] == 0:
        raise ValueError(f"{owner}: an EO S21 needs finite values and one at its first frequency")


def _fft_grid(timebase: TimeBase, step_hz: float) -> np.ndarray:
    """0 to the grid's Nyquist frequency at a step of at most ``step_hz``."""
    nyquist = 0.5 / timebase.dt_s
    n = int(np.ceil(nyquist / step_hz))
    return np.linspace(0.0, nyquist, n + 1)


@dataclass
class _ResponseFIR(ConvolutionFIR):
    """An FIR of a response that is not rational, with how many samples early it starts (its taps hold that delay)."""

    delay_samples: int = 0


def _table_filter(f_hz, h, timebase: TimeBase, name: str) -> ConvolutionFIR:
    """A response given on a grid as an FIR on the sample grid: moved onto 0 to fs / 2 at the grid's step (the rules of a network
    section, :class:`~linkelf.core.signal.analog.network.ResponseRules`), then :func:`~linkelf.core.signal.optical.electrodes.response_fir`.

    Its ``delay_samples`` says how many samples early it starts: the run is delayed by them. A table too short to move
    (:func:`_eo_s21_too_short`) is refused with a ``ValueError`` that names the least number of points.
    """
    f_hz = np.asarray(f_hz, dtype=float)
    short = _eo_s21_too_short(f_hz)
    if short:
        raise ValueError(f"{name}: {short}")
    step = float(f_hz[2] - f_hz[1]) if f_hz.size > 2 else float(f_hz[1] - f_hz[0])
    grid = _fft_grid(timebase, min(step, FIR_STEP_HZ))
    on_grid = h if np.array_equal(grid, f_hz) else move_response(h, f_hz, grid, ResponseRules())
    fir = response_fir(on_grid, threshold=FIR_THRESHOLD)
    return _ResponseFIR(name, fir.taps, timebase, delay_samples=fir.delay_samples)


def _junction_pole(corner_hz: float, timebase: TimeBase, name: str) -> RationalFilter:
    """The junction's pole as a block's ``bandwidth_hz`` builds one, gain 1, on the sample grid; any corner above 0."""
    pole = allpole_zpk((1.0, 1.0), corner_hz)
    return RationalFilter(name, pole._replace(gain=float(1.0) * pole.gain), timebase)


@dataclass
class _Electrode:
    """What every electrode is to a network section: its load, voltage sensed, differential only."""

    side: ClassVar[str] = "load"
    sense: ClassVar[str] = "voltage"
    output_unit: ClassVar[str] = "V"
    has_modes: ClassVar[bool] = False

    def four_port_problem(self, section: str) -> str:
        """Why a section in both modes cannot end here."""
        return (f"{self.name!r} is a modulator's electrode, with no common mode, at the end of the 4-port section {section!r}: build its "
                "blocks with ports=2")

    def reflection_modes(self, f_hz):
        raise ValueError(f"{self.name}: a modulator's electrode is differential only: a section that ends in it takes ports=2")

    impedance_modes = reflection_modes

    def impedance(self, f_hz) -> np.ndarray:
        """The differential impedance the port stands for: twice the per-leg one."""
        return 2 * self.leg_impedance(f_hz)

    def reflection(self, f_hz) -> np.ndarray:
        """Gamma(f) in the section's reference: the per-leg impedance against ``z0_ohm``."""
        z = np.asarray(self.leg_impedance(f_hz), dtype=complex)
        with np.errstate(invalid="ignore"):
            return np.where(np.isinf(z), 1.0 + 0j, (z - self.z0_ohm) / (np.where(np.isinf(z), 0.0, z) + self.z0_ohm))

    def _measured_response(self, f_hz) -> np.ndarray:
        """The measured EO S21 per port voltage, on ``f_hz`` inside its range."""
        f_in = np.asarray(self.eo_s21.f_hz, dtype=float)
        h = eo_response_per_port_voltage(self.eo_s21.values, self.reflection(f_in))
        f_hz = np.asarray(f_hz, dtype=float)
        return h if np.array_equal(f_hz, f_in) else interp_measured(h, f_in, f_hz)

    def _measured_filter(self, timebase: TimeBase, name: str) -> ConvolutionFIR:
        f_in = np.asarray(self.eo_s21.f_hz, dtype=float)
        return _table_filter(f_in, eo_response_per_port_voltage(self.eo_s21.values, self.reflection(f_in)), timebase, name)


@dataclass
class LumpedElectrode(_Electrode):
    """A lumped electrode: a termination R_T in parallel with the junction's series R_s and capacitance C_j.

    The port's impedance is Z = R_T || (R_s + 1 / (j w C_j)) per leg (:func:`~linkelf.core.signal.optical.electrodes.junction_impedance`),
    or a measured ``.s1p``; the curve takes the junction's voltage, the port's through 1 / (1 + j w R_s C_j)
    (:func:`~linkelf.core.signal.optical.electrodes.junction_response`), or a measured EO S21 per port voltage. For an electro-absorption
    modulator (an EML's), a micro-ring's junction, or a Mach-Zehnder short enough to be lumped.

    Parameters
    ----------
    name : str
    r_termination_ohm : float, default inf
        R_T per leg, a resistor across the port (a matched EML's 50 ohm); ``inf``: none, the junction alone.
    r_series_ohm : float, default 0
        R_s per leg, the junction's series resistance.
    c_junction_f : float, default 0
        C_j per leg; 0: no junction branch, and the curve takes the port's voltage.
    path : str or Path, optional
        The old name of ``sparams``, still accepted.
    sparams : str or Path, optional
        A measured ``.s1p`` of the port, in place of R_T (the file holds it). R_s and C_j still give the junction's divider: a
        ``.s1p`` holds the impedance at the port, not the voltage inside it. Its other parts, from the same fit, are not read.
    z0_ohm : float, default 50
        Single-ended reference, the section's.
    f_max_hz : float, default inf
        Keep a file's data up to the first frequency at or above this.
    s1p_as : {"single_ended", "differential"}, default "single_ended"
        What the file's one port is: a single-ended port (a signal and a ground), whose values are the per-leg ones and which is
        renormalized to ``z0_ohm``; or one differential port, renormalized to 2 ``z0_ohm`` as a :class:`~linkelf.blocks.network.RxPort`
        reads one.
    eo_s21 : Response, optional
        A measured EO S21 of the modulator alone, in place of the divider: driven from a matched source in the reference
        ``z0_ohm``, complex, relative to its first frequency (:func:`~linkelf.core.signal.optical.electrodes.eo_response_per_port_voltage`,
        with this port's reflection).

    Attributes
    ----------
    measured : tuple or None
        A file's (f_hz, Gamma) in the section's reference.

    Raises
    ------
    ValueError
        What it cannot be: a termination not above 0, an R_s or a C_j negative or not finite, a reference not above 0, an unknown
        ``s1p_as``, a file that is not a ``.s1p`` or comes with ``r_termination_ohm``; and an ``eo_s21`` that is not a response of
        kind ``"frequency"`` on increasing frequencies from 0 up with a finite value at each and one at the first, or that is too short
        to run, naming the least number of points: 2, or with no point at DC 11, since its phase's low-frequency repair rebuilds the
        lowest 10.

    Notes
    -----
    With R_T = inf and C_j = 0 nothing conducts: the port is an open, Gamma = 1.

    The junction's pole runs as the modulator's :class:`~linkelf.blocks.linear.RationalFilter` (the bilinear transform, as a block's
    ``bandwidth_hz``); a corner above the grid's Nyquist frequency is kept, warped as the bilinear transform warps it (its response
    at f is the analog one at (fs / pi) tan(pi f / fs)). A measured EO S21 runs as an FIR
    (:func:`~linkelf.core.signal.optical.electrodes.response_fir`).

    Not modelled: the termination's noise, a junction capacitance that moves with the bias, a pad capacitance or a bond wire (blocks of
    the section: :func:`~linkelf.blocks.network.shunt_c`, :func:`~linkelf.blocks.network.series_l`).

    Examples
    --------
    >>> e = LumpedElectrode("eam", r_termination_ohm=50.0, r_series_ohm=10.0, c_junction_f=100e-15)
    >>> [float(x) for x in e.reflection(np.array([0.0])).real], round(float(e.corner_hz) / 1e9, 2)
    ([0.0], 159.15)
    """

    name: str
    r_termination_ohm: float = np.inf
    r_series_ohm: float = 0.0
    c_junction_f: float = 0.0
    path: str | Path | None = None
    z0_ohm: float = 50.0
    f_max_hz: float = np.inf
    s1p_as: str = "single_ended"
    eo_s21: Response | None = None
    sparams: str | Path | None = field(default=None, kw_only=True)
    measured: tuple | None = field(init=False, default=None, repr=False)

    def __post_init__(self):
        self.sparams, self.path = _file_given(self.name, self.sparams, self.path)
        if not (self.r_termination_ohm > 0 and 0 <= self.r_series_ohm < np.inf and 0 <= self.c_junction_f < np.inf):
            raise ValueError(f"{self.name}: r_termination_ohm must be above 0 (inf for none), r_series_ohm and c_junction_f finite "
                             "and not negative")
        if not self.z0_ohm > 0:
            raise ValueError(f"{self.name}: z0_ohm must be above 0")
        if self.s1p_as not in ("single_ended", "differential"):
            raise ValueError(f'{self.name}: s1p_as must be "single_ended" or "differential", not {self.s1p_as!r}')
        if self.eo_s21 is not None:
            _check_eo_s21(self.name, self.eo_s21)
        if self.sparams is None:
            return
        if Path(self.sparams).suffix.lower() != ".s1p":
            raise ValueError(f"{self.name}: a port's measurement is a .s1p file, not {Path(self.sparams).name}")
        if not np.isinf(self.r_termination_ohm):
            raise ValueError(f"{self.name}: a .s1p file already holds the termination; r_termination_ohm goes with the model")
        t = read_touchstone(self.sparams)
        s, f_hz, _ = limit_frequency_range(t.s[:, 0, 0], t.f_hz, self.f_max_hz)
        z_ref = self.z0_ohm if self.s1p_as == "single_ended" else 2 * self.z0_ohm
        self.measured = f_hz, one_port_renormalized(s, t.z_ref_ohm, z_ref)

    @property
    def measured_f_hz(self) -> np.ndarray | None:
        """A file's grid, past which the port has no value; None for the model, which takes any grid."""
        return None if self.measured is None else self.measured[0]

    @property
    def corner_hz(self) -> float:
        """The junction's pole, 1 / (2 pi R_s C_j); inf when R_s C_j is 0."""
        rc = self.r_series_ohm * self.c_junction_f
        return np.inf if rc == 0 else float(1 / (2 * np.pi * rc))

    def leg_impedance(self, f_hz) -> np.ndarray:
        """The port's impedance per leg, in ohm."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self.measured is None:
            return junction_impedance(f_hz, self.r_series_ohm, self.c_junction_f, self.r_termination_ohm)
        return impedance_of_reflection(self.reflection(f_hz), self.z0_ohm)

    def reflection(self, f_hz) -> np.ndarray:
        """Gamma(f) in the section's reference."""
        if self.measured is None:
            return super().reflection(f_hz)
        f_in, gamma = self.measured
        f_hz = np.asarray(f_hz, dtype=float)
        return gamma if np.array_equal(f_hz, f_in) else interp_measured(gamma, f_in, f_hz)

    def response(self, f_hz) -> np.ndarray:
        """The curve's voltage per port voltage: the junction's divider, or the measured EO S21."""
        if self.eo_s21 is not None:
            return self._measured_response(f_hz)
        return junction_response(f_hz, self.r_series_ohm, self.c_junction_f)

    def electrical_filter(self, timebase: TimeBase, name: str) -> RationalFilter | ConvolutionFIR | None:
        """What the modulator runs before its curve: the junction's pole, the measured response's FIR, or None."""
        if self.eo_s21 is not None:
            return self._measured_filter(timebase, name)
        return None if np.isinf(self.corner_hz) else _junction_pole(self.corner_hz, timebase, name)


@dataclass
class TravellingWaveElectrode(_Electrode):
    """A travelling-wave electrode: a terminated line beside the light, as a Mach-Zehnder's.

    The port's impedance is the line's input impedance (:func:`~linkelf.core.signal.optical.electrodes.line_input_impedance`), which
    loads the network; the curve takes the voltage the light sees along the line, averaged, with the velocity walk-off and the wave
    the termination reflects (:func:`~linkelf.core.signal.optical.electrodes.travelling_wave_eo_response`), or a measured EO S21.

    Parameters
    ----------
    name : str
    length_m : float
        The electrode's length.
    z_line_ohm : float
        Z_0 per leg, real: a single-ended line's own, half a differential line's.
    microwave_index : float
        n_m, the microwave's effective index.
    optical_group_index : float
        n_o, the light's group index under the electrode.
    loss_db_per_cm_sqrt_ghz : float, default 0
        The line's loss at 1 GHz, dB/cm, growing as sqrt(f) with its skin phase
        (:func:`~linkelf.core.signal.optical.electrodes.microwave_propagation_per_m`).
    termination_ohm : float, optional
        R_T per leg, finite and above 0; None: matched to the line, ``z_line_ohm``, or for a line loaded by a junction its loaded
        impedance with no loss, Z_0 n_m / n_l = Z_0 / sqrt(1 + c_j / C') (n_l the loaded index at DC, ``loaded_index``): the real
        value the loaded line's complex Z_c lies near above its skin and junction corners (44.4 ohm per leg on a 77.75 ohm line
        of index 2.239 loaded by 198 pF/m, whose abs(Z_c) is 44.8 to 45.4 ohm from 26 to 80 GHz).
    termination_c_f : float, default 0
        A capacitance across the termination, per leg.
    z0_ohm : float, default 50
        Single-ended reference, the section's.
    eo_s21 : Response, optional
        A measured EO S21 of the modulator alone, in place of the closed form, as at :class:`LumpedElectrode` (relative to its first
        frequency, from a matched source in ``z0_ohm``, divided by 1 + Gamma of this port's model).
    junction_c_f_per_m : float, default 0, keyword only
        c_j, a junction's capacitance per metre along the line, per leg, at the modulator's bias: the line is then loaded by it
        (see the notes). For a series push-pull pair, one arm's junction, from its line to the pair's floating centre (the odd
        mode's ground). 0: no junction, the line as above.
    junction_r_ohm_m : float, default 0, keyword only
        r_j, that junction's series resistance times length, ohm m (a segment dz has r_j / dz): the undepleted silicon and its
        contacts. With ``junction_c_f_per_m`` only.
    conductor_r_dc_ohm_per_m : float, default 0, keyword only
        R_dc', the line's conductor DC resistance per metre, per leg (a signal strip's sheet resistance over its width; per metre, so
        that it follows the length as the line's other values do): the series skin term becomes a flat conductor's internal
        impedance, R_dc' at DC and the skin term above its corner (see the notes). 0: the skin term alone, which
        falls to 0 at DC.

    Raises
    ------
    ValueError
        What it cannot be: a length, Z_0 or reference not finite and above 0, an index not above 0, a loss negative or not finite, a
        termination that is not finite and above 0 (an open or a shorted line, see the notes), a negative termination capacitance,
        a junction's capacitance or resistance negative or not finite, a resistance with no capacitance, a conductor's DC resistance
        negative or not finite; and an ``eo_s21`` that :class:`LumpedElectrode` refuses, among them one too short to run (fewer than
        2 points, or 11 with no point at DC).

    Notes
    -----
    The termination must conduct (finite, above 0): an open line's port voltage falls to 0 at its quarter-wave frequencies, where it
    says nothing of the voltage along the line, and a short holds the port at 0.

    The response runs as an FIR (:func:`~linkelf.core.signal.optical.electrodes.response_fir`), from the closed form on a grid of at most
    10 MHz to the Nyquist frequency, tapered over the band's top quarter (exact below it) and started as many samples early as its
    leading ringing needs, which delays the run by them (the filter's ``delay_samples``). Its tail below
    1e-6 of the peak is dropped, and with a skin loss that tail is part of the DC response (see ``FIR_THRESHOLD``) unless the conductor's
    DC resistance ends it.

    **The conductor's DC resistance** (``conductor_r_dc_ohm_per_m`` above 0). The skin term R_s(f) (1 + j) falls to 0
    at DC, below the strip's own resistance. Given R_dc', the line's series term is the internal impedance of a flat conductor,
    R_dc' u coth(u) with u = (1 + j) sqrt(f / f_c) and f_c = 1 GHz (R_dc' / R_1)^2, R_1 the skin term's resistance at 1 GHz
    (:func:`~linkelf.core.signal.optical.electrodes.conductor_internal_impedance`): R_dc' at DC and the skin term above f_c, so a loss
    fitted without it keeps its value. The line is then the telegrapher's, sqrt(z' y') and sqrt(z' / y'), loaded by a junction or
    not. At DC the port reads R_T + R_dc' L and the curve takes (R_T + R_dc / 2) / (R_T + R_dc) of the port's voltage (the line's
    voltage falls linearly along the strip), so from a source equal to the termination the junctions' DC voltage, and every static
    level, is the one with no resistance. The tail it ends is the skin term's slow approach to DC: on the silicon electrode below
    with 2 ohm per leg the FIR keeps its DC to 1e-6 in some 600 taps, where it dropped 0.13 % of it in some 12,000.

    **A junction-loaded line** (``junction_c_f_per_m`` above 0; :func:`~linkelf.core.signal.optical.electrodes.loaded_line`). A
    silicon depletion modulator's electrode carries its PN junction along it, so each length dz of the line has, beside the
    unloaded line's L' and C' (from ``z_line_ohm`` and ``microwave_index``, which are then the unloaded line's), a shunt branch of
    the junction's c_j dz in series with r_j / dz; and the skin loss is a series resistance R_s(f) (1 + j) beside j w L', R_s =
    2 alpha Z_0, that gives the unloaded line its loss (D. Patel et al., "Design, analysis, and transmission system performance of
    a 41 GHz silicon photonic modulator", Opt. Express 23(11), 2015). The line's gamma = sqrt(z' y') and Z_c = sqrt(z' / y') are
    complex: its index and impedance at DC are n_m sqrt(1 + c_j / C') and Z_0 / sqrt(1 + c_j / C'); the junction's r_j c_j adds a
    loss that grows towards f^2 below its corner; and the skin loss rises with the loading (by Z_0 / |Z_c|, 1.75 times on a
    silicon line loaded to 0.57 of its impedance, against 1.16 times were half of it held in a shunt conductance). The termination's
    reflection is taken against Z_c, the port's impedance is the loaded line's input impedance, and the curve takes the voltage on
    the junction, the line's voltage through the junction's own divider 1 / (1 + j w r_j c_j), averaged along the walk-off as above
    (:func:`~linkelf.core.signal.optical.electrodes.loaded_line_eo_response`). The light's walk-off and the response's timing are
    read at the loaded index at DC, which is not a causal timing: above 1 / (2 pi r_j c_j) the line's index falls back toward the
    unloaded one, so the response begins before its t = 0 (about a third of the step on the silicon electrode below, its FIR
    starting 11 to 14 ps early; a strictly causal delay would be the unloaded line's (n_o - n_m) L / c, 16.2 ps there). c_j is the
    junction's at the bias: a capacitance that follows the swing is not modelled. Built
    instead from this block with no junction and a loaded line's n_m and Z_0, the electrode would leave out the junction's r_j c_j
    and the loaded skin loss, most of its loss: a 2.75 mm, 90 ohm silicon electrode would read -0.17 dB at 53 GHz where its loaded
    line reads about -3.4 dB.

    Not modelled: the change of Z_0 with the skin loss on a line with no junction and no DC resistance (the telegrapher's form holds
    it), a loss that grows with f (dielectric) beside the skin loss, the termination's noise, slow-wave dispersion beyond the
    junction's loading, a junction's capacitance that follows the swing, and the conductor's current crowding at the strip's edges
    (the slab is one-dimensional).

    Examples
    --------
    >>> e = TravellingWaveElectrode("tw", length_m=3e-3, z_line_ohm=40.0, microwave_index=3.7, optical_group_index=3.9)
    >>> e.leg_impedance(np.array([0.0])).real.tolist(), round(e.walk_off_bandwidth_hz / 1e9, 1)   # at DC the termination
    ([40.0], 221.3)
    """

    name: str
    length_m: float
    z_line_ohm: float
    microwave_index: float
    optical_group_index: float
    loss_db_per_cm_sqrt_ghz: float = 0.0
    termination_ohm: float | None = None
    termination_c_f: float = 0.0
    z0_ohm: float = 50.0
    eo_s21: Response | None = None
    measured_f_hz: None = field(default=None, init=False)
    junction_c_f_per_m: float = field(default=0.0, kw_only=True)
    junction_r_ohm_m: float = field(default=0.0, kw_only=True)
    conductor_r_dc_ohm_per_m: float = field(default=0.0, kw_only=True)

    def __post_init__(self):
        if not (0 < self.length_m < np.inf and 0 < self.z_line_ohm < np.inf and self.z0_ohm > 0):
            raise ValueError(f"{self.name}: length_m, z_line_ohm and z0_ohm must be finite and above 0")
        if not (self.microwave_index > 0 and self.optical_group_index > 0):
            raise ValueError(f"{self.name}: microwave_index and optical_group_index must be above 0")
        if not 0 <= self.loss_db_per_cm_sqrt_ghz < np.inf:
            raise ValueError(f"{self.name}: loss_db_per_cm_sqrt_ghz must be finite and not negative")
        if self.termination_ohm is not None and not 0 < self.termination_ohm < np.inf:
            raise ValueError(f"{self.name}: termination_ohm must be finite and above 0: an open or a shorted line is out of scope "
                             "(see the notes)")
        if not 0 <= self.termination_c_f < np.inf:
            raise ValueError(f"{self.name}: termination_c_f must be finite and not negative")
        if not (0 <= self.junction_c_f_per_m < np.inf and 0 <= self.junction_r_ohm_m < np.inf):
            raise ValueError(f"{self.name}: junction_c_f_per_m and junction_r_ohm_m must be finite and not negative")
        if self.junction_r_ohm_m > 0 and self.junction_c_f_per_m == 0:
            raise ValueError(f"{self.name}: a junction's resistance junction_r_ohm_m needs its capacitance junction_c_f_per_m")
        if not 0 <= self.conductor_r_dc_ohm_per_m < np.inf:
            raise ValueError(f"{self.name}: conductor_r_dc_ohm_per_m must be finite and not negative")
        if self.eo_s21 is not None:
            _check_eo_s21(self.name, self.eo_s21)

    @property
    def loaded(self) -> bool:
        """Whether a junction loads the line (``junction_c_f_per_m`` above 0)."""
        return self.junction_c_f_per_m > 0

    @property
    def _telegrapher(self) -> bool:
        """Whether the line is the telegrapher's sqrt(z' y'), sqrt(z' / y'): a junction loads it or its conductor has a DC
        resistance (the first-order form, Z_0 real, holds neither)."""
        return self.loaded or self.conductor_r_dc_ohm_per_m > 0

    @property
    def _r_dc(self) -> float:
        """The conductor's DC resistance per leg over the line, R_dc' L."""
        return float(self.conductor_r_dc_ohm_per_m) * float(self.length_m)

    @property
    def loaded_index(self) -> float:
        """The line's microwave index at DC: ``microwave_index``, or the loaded line's n_m sqrt(1 + c_j / C')
        (:func:`~linkelf.core.signal.optical.electrodes.loaded_line_index`)."""
        if not self.loaded:
            return float(self.microwave_index)
        return loaded_line_index(self.z_line_ohm, self.microwave_index, self.junction_c_f_per_m)

    def _loaded(self, f_hz):
        return loaded_line(f_hz, self.z_line_ohm, self.microwave_index, loss_db_per_cm_sqrt_ghz=self.loss_db_per_cm_sqrt_ghz,
                           junction_r_ohm_m=self.junction_r_ohm_m, junction_c_f_per_m=self.junction_c_f_per_m,
                           conductor_r_dc_ohm_per_m=self.conductor_r_dc_ohm_per_m)

    def line_impedance(self, f_hz) -> np.ndarray:
        """The line's characteristic impedance per leg: ``z_line_ohm``, or the telegrapher's complex Z_c for a loaded line or one
        with a conductor DC resistance (at DC its lossless value, which nothing there reads)."""
        if not self._telegrapher:
            return np.full(np.shape(f_hz), complex(self.z_line_ohm))
        return self._loaded(f_hz).z_c_ohm

    @property
    def r_termination(self) -> float:
        """R_T per leg: ``termination_ohm``, or the line's impedance: ``z_line_ohm``, or a loaded line's with no loss,
        Z_0 n_m / n_l at the loaded index at DC (the unloaded ``z_line_ohm`` would leave a loaded line mismatched)."""
        if self.termination_ohm is not None:
            return float(self.termination_ohm)
        if not self.loaded:
            return self.z_line_ohm
        return float(self.z_line_ohm * self.microwave_index / self.loaded_index)

    @property
    def walk_off_bandwidth_hz(self) -> float:
        """The 3 dB point of the matched, lossless electrode (:func:`~linkelf.core.signal.optical.electrodes.walk_off_bandwidth_hz`),
        at the loaded index at DC for a loaded line."""
        return walk_off_bandwidth_hz(self.length_m, self.loaded_index, self.optical_group_index)

    @property
    def round_trip_hz(self) -> float:
        """c / (2 n_m L): the period in frequency of the standing wave a mismatched termination leaves (the loaded index at DC for a
        loaded line)."""
        return float(SPEED_OF_LIGHT_M_S / (2 * self.loaded_index * self.length_m))

    @property
    def delay_s(self) -> float:
        """How much later than the light's entry the response is timed
        (:func:`~linkelf.core.signal.optical.electrodes.travelling_wave_delay_s`, at the loaded index at DC for a loaded line, whose
        response then begins before that time: the higher frequencies run at a lower index)."""
        return travelling_wave_delay_s(self.length_m, self.loaded_index, self.optical_group_index)

    def propagation(self, f_hz) -> np.ndarray:
        """gamma(f) in 1/m: the line's, or the telegrapher's for a loaded line or one with a conductor DC resistance."""
        if self._telegrapher:
            return self._loaded(f_hz).gamma_per_m
        return microwave_propagation_per_m(f_hz, self.microwave_index, self.loss_db_per_cm_sqrt_ghz)

    def termination_impedance(self, f_hz) -> np.ndarray:
        """Z_T per leg: R_T in parallel with the termination's C."""
        return rc_impedance(f_hz, self.r_termination, self.termination_c_f)

    def termination_reflection(self, f_hz) -> np.ndarray:
        """Gamma_T against the line's impedance (the telegrapher's complex Z_c for a loaded line or one with a conductor DC
        resistance)."""
        z = self.termination_impedance(f_hz)
        if self._telegrapher:
            z_c = self.line_impedance(f_hz)
            return (z - z_c) / (z + z_c)
        return (z - self.z_line_ohm) / (z + self.z_line_ohm)

    def leg_impedance(self, f_hz) -> np.ndarray:
        """The line's input impedance per leg, in ohm: with a conductor DC resistance R_T + R_dc' L at DC (the notes)."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self._telegrapher:
            line = self._loaded(f_hz)
            z_t = self.termination_impedance(f_hz)
            z = line_input_impedance(line.gamma_per_m, self.length_m, line.z_c_ohm, z_t)
            return np.where(f_hz == 0, z_t + self._r_dc, z) if self._r_dc else z
        return line_input_impedance(self.propagation(f_hz), self.length_m, self.z_line_ohm, self.termination_impedance(f_hz))

    def line_two_port(self, f_hz) -> S2p:
        """The line alone as a two-port in the section's reference, as a block of a section would hold it: with a conductor DC
        resistance, at DC the series resistance R_dc' L."""
        f_hz = np.asarray(f_hz, dtype=float)
        if self._telegrapher:
            line = self._loaded(f_hz)
            s = line_s2p(line.gamma_per_m, self.length_m, line.z_c_ohm, self.z0_ohm)
            if not self._r_dc or not np.any(f_hz == 0):
                return s
            dc, r = f_hz == 0, self._r_dc
            s11, s21 = np.where(dc, r / (r + 2 * self.z0_ohm), s.s11), np.where(dc, 2 * self.z0_ohm / (r + 2 * self.z0_ohm), s.s21)
            return S2p(s11, s21, s21.copy(), s11.copy())
        return line_s2p(self.propagation(f_hz), self.length_m, self.z_line_ohm, self.z0_ohm)

    def response(self, f_hz) -> np.ndarray:
        """The curve's voltage per port voltage: the closed form (for a loaded line the junction's voltage), or the measured EO
        S21."""
        if self.eo_s21 is not None:
            return self._measured_response(f_hz)
        if self._telegrapher:
            return loaded_line_eo_response(f_hz, self.length_m, self.z_line_ohm, self.microwave_index, self.optical_group_index,
                                           self.termination_impedance(f_hz), loss_db_per_cm_sqrt_ghz=self.loss_db_per_cm_sqrt_ghz,
                                           junction_r_ohm_m=self.junction_r_ohm_m, junction_c_f_per_m=self.junction_c_f_per_m,
                                           conductor_r_dc_ohm_per_m=self.conductor_r_dc_ohm_per_m)
        return travelling_wave_eo_response(f_hz, self.length_m, self.microwave_index, self.optical_group_index,
                                           loss_db_per_cm_sqrt_ghz=self.loss_db_per_cm_sqrt_ghz,
                                           reflection_termination=self.termination_reflection(f_hz))

    def electrical_filter(self, timebase: TimeBase, name: str) -> ConvolutionFIR:
        """The response as the modulator runs it, an FIR (see the notes)."""
        if self.eo_s21 is not None:
            return self._measured_filter(timebase, name)
        grid = _fft_grid(timebase, FIR_STEP_HZ)
        return _table_filter(grid, self.response(grid), timebase, name)
