"""The 200G PAM4 silicon-photonics pluggable reference design's builder: a module DSP drives a silicon depletion Mach-Zehnder directly,
fed by a DFB laser shared by four lanes; 500 m of single-mode fiber; a germanium photodiode, a TIA and the DSP's receiver.

Private: its profile is :func:`~linkelf.profiles.siph_pluggable.siph_pluggable_profile`, every value with its source and status,
which names this builder; the public calls are :func:`~linkelf.system.build.build_link` (``part="link"`` or ``"transmitter"``, at a
corner), :func:`~linkelf.system.run.run_system` (which runs :data:`BUILDER`'s search and report for a link configured with the
profile), :func:`~linkelf.system.link_analysis.optical_sensitivity` and :func:`~linkelf.system.tdecq.run_tdecq`. Two setups, both
from blocks that exist:

**The transmitter** (the part ``"transmitter"``), judged by TDECQ against the transmitter's test of IEEE P802.3dj D3.3 Clause 180
(:func:`~linkelf.system.tdecq.run_tdecq` on :data:`TDECQ_PROFILE`), the light at the module's fiber:

.. code-block:: text

    tx (PamTransmitter: level table, 9-tap FFE, DAC, random jitter, the driver's noise) -> driver (TxDriver: the DSP's output stage,
    Bessel-Thomson, gain, compression from its THD, 45 ohm per leg) -> dsp_pkg -> trace -> pic_bond -> pic_pad
    -> mzm (DepletionMachZehnder on a junction-loaded TravellingWaveElectrode, 45 ohm per leg termination)
       <- carrier: laser (CwLaser) -> laser_split (its 1:4 share and excess) -> laser_coupling (into the chip)
    -> route (the chip's routing and taps) -> fiber_coupling (the chip's edge coupler)

**The end-to-end link** (the part ``"link"``), judged against the profile's bit error ratio in the time-domain engine (the modulator's curve and the photodiode's square law are not linear, so the statistical engine refuses the link, naming them), its
figures the ones optical engineers read: the transmitter, then

.. code-block:: text

    fiber (500 m) -> pd -> pd_out (Norton), pd_bond -> tia_in -> tia -> ac (AC coupling) -> ctle -> sampler (its clock's jitter)
    -> adc (AdcQuantizer) -> ffe (SymbolFFE) -> dfe

The photodiode, its bump and the TIA as the 100G pluggable's (:mod:`linkelf.system._designs.pam4_pluggable`): the
photodiode's circuit its port ``pd_out``, the TIA its circuit referred to its pin ``tia_in``.

**Its electrical pieces as S-parameters**: the DSP's package (:class:`~linkelf.blocks.network.PackageNetwork`),
the board's trace (:class:`~linkelf.blocks.network.BoardNetwork`), the bump to the modulator's pad
(:class:`~linkelf.blocks.network.SeriesImpedance`), the pad (:class:`~linkelf.blocks.network.ShuntAdmittance`) and the photodiode's
bump to the TIA, each its parametric model or, as the profile's ``<piece>_sparams``
(:data:`~linkelf.profiles.siph_pluggable.SPARAMS`), Touchstone files cascaded in its place through the piece's ``sparams=``. The
trace's loss is IEEE 802.3's line form (Equations (93A-9) to (93A-11)), whose dielectric term carries its own phase, so the trace is
causal (:func:`~linkelf.profiles.siph_pluggable.trace_gamma`).

**The transmitter's settings** (:func:`siph_pluggable_transmitter`), the design's own rules, as the 100G pluggable's:

- the Tx FFE, nine taps (two before the cursor), zero-forced on the link's small-signal pulse at the driver's output (two noiseless
  time-domain passes of a small swing), so that the DAC's hold and the driver's response are equalized and the modulator's, the
  fiber's and the receiver's memory is left to the receiver, then normalized to a sum of magnitudes of 1; the DSP drives the modulator
  directly, so no channel lies before the driver;
- the driver's gain, which puts its linear output at the outer level at half the profile's ``driver_swing_vppd`` (1.8 Vppd into a
  matched load), and its compression, a tanh whose THD at the rated ``driver_full_swing_vppd`` (3.0 Vppd) is ``driver_thd``, so the
  design's swing, at 60 % of the rating, is bent a little;
- the level table, which makes the light's four levels equal through the static chain: the driver's linear gain, its compression,
  the section's DC transfer to the junctions, and the modulator's curve at its bias with its loss modulation (one chain,
  :func:`~linkelf.core.signal.dsp.mapper.levels_from_curve`).

The driver's output noise (``driver_noise_v_per_rthz``) is the driver's own, output-referred: the density of the voltage it drives
into a matched load (the waveform's own unit) at low frequency, shaped by the driver's own Bessel-Thomson response (its
gain stages' noise comes out through its output's bandwidth: 3.86 mV RMS at 14.8 nV/sqrt(Hz), whatever the samples per UI; white to
the grid's fs / 2 it would grow as their square root), drawn by the driver after its response and its compression
(:class:`~linkelf.blocks.analog.TxDriver`'s ``noise_output_v2_per_hz``). Its response was quoted port to port with its pad
inside it, into the chain's matched 45 ohm (``quoted_load``), so a capacitance restored on its output or on
the DSP package's die pad warns. 

**The receiver** is the 100G pluggable's (its module notes): AC coupling, a CTLE, a sampler on its clock with its random jitter, an
ADC, an Rx FFE and a DFE solved together by minimum mean-square error for the link's small-signal pulse and its noise and distortion at
the sampler, the sampler where the solve leaves the least error, the ADC's full scale from its clip rule, the DFE's levels the
noiseless means after the FFE; the numbers of taps from the design's study (``ffe_pre_tap_len``, ``ffe_post_tap_len``, ``N_b``). The
search (:func:`_run` with no settings) is the 100G pluggable's too: every CTLE setting counted in the time domain at one stressed
point, the extra optical loss at which the setting nearest -6 dB of DC gain counts the target's ratio, on the same symbols and noise,
the fewest errors kept, a tie to the lower peaking, each run long enough that the best holds at least 100 errors; then the receiver
is solved again at the setting found at the link's own power (the design point).

**The figures** (a :class:`~linkelf.system.run.SystemResult`), each from the time domain: the bit error ratio at the design point,
counted with its two-sided 99 % interval (widened for errors in bursts) and stated (with no error, as a bound), against ``DER_0``;
the received power from the launch and the losses (``power``: the laser's power less its share and the couplings, the modulator's
curve at the levels, the chip's losses after it, then the fiber's); the sensitivity and power margin through
:func:`~linkelf.system.link_analysis.optical_sensitivity` (the received power moved before the photodiode, the receiver following,
each trial counted); TDECQ through :func:`~linkelf.system.tdecq.run_tdecq`; and second the COM-style margin (the slicer's, at 1e-4,
``margin_db``), read from the histograms of the samples at the slicer's input as the 100G pluggable's.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from linkelf.blocks import (AdcQuantizer, BoardNetwork, Coupler, Ctle, CwLaser, DecisionFeedback, DepletionMachZehnder, Link,
                            OpticalAttenuator, PackageNetwork, PamTransmitter, Photodetector, RxPort, Sampler, SeriesImpedance,
                            ShuntAdmittance, SingleModeFiber, SymbolFFE, Tia, TravellingWaveElectrode, TxDac, TxDriver, TxPort,
                            series_l, shunt_c)
from linkelf.blocks.analog import CtleStage
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.blocks.stages import TransferCurve
from linkelf.core.constants import SPEED_OF_LIGHT_M_S
from linkelf.core.analysis.tx_characterization import linearity
from linkelf.core.operators.filters import bessel_thomson_3db_zpk, zpk_response
from linkelf.core.operators.transfer_curves import tanh_limit_from_thd
from linkelf.core.signal.analog.driver_circuit import QuotedLoad
from linkelf.core.signal.dsp.mapper import levels_from_curve
from linkelf.core.signal.dsp.taps import zf_ffe
from linkelf.core.signal.optical.depletion import PhaseShifter, built_in_voltage
from linkelf.core.types import Stimulus, TimeBase
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles.siph_pluggable import CORNERS, corner_values, siph_pluggable_profile, trace_gamma
from linkelf.system._designs._ctle import at_circuit_level
from linkelf.system._designs import Builder
from linkelf.system._designs import pam4_pluggable as _P
from linkelf.system.config import ConfiguredLink, at_settings, configure

__all__: list[str] = []

#: the TDECQ profile the transmitter is judged against: the 800GBASE-DR4 transmitter's (IEEE P802.3dj D3.3 Clause 180)
TDECQ_PROFILE = "P802.3dj-D3.3-180-DR2-DR4-DR8"
#: the error ratio profile whose ber_max is the design's target
ERROR_RATIO_PROFILE = "P802.3dj-D3.3-180-DR"
#: the fiber's dispersion variants: the TDECQ profile's compliance channels at the lane's wavelength
DISPERSIONS = (None, "min", "max")

_num, _numbers_of, _files, _dc_transfer, _section_h = _P._num, _P._numbers_of, _P._files, _P._dc_transfer, _P._section_h


def _profile(profile, corner: str = "nominal") -> Profile:
    """The profile at a corner: its values with the corner's (:data:`~linkelf.profiles.siph_pluggable.CORNERS`) in their place."""
    p = siph_pluggable_profile() if profile is None else profile
    change = corner_values(corner)
    if not change:
        return p
    params = dict(p.parameters)
    for k, v in change.items():
        params[k] = dataclasses.replace(params[k], value=v, source=f"design: the corner {corner!r}: " + CORNERS[corner][k][1])
    return dataclasses.replace(p, parameters=params)


def _timebase(p: Profile, samples_per_ui: int | None = None) -> TimeBase:
    return _P._timebase(p, samples_per_ui)


def _phase_shifter(p: Profile) -> PhaseShifter:
    doping = _num(p, "mzm_doping_per_cm3")
    return PhaseShifter(_num(p, "mzm_bias_v"), _num(p, "mzm_v_pi_l_v_m"), 1e3 * _num(p, "mzm_loss_db_per_mm"),
                        1e3 * _num(p, "mzm_loss_slope_db_per_mm_v"), law=str(p.value("mzm_law")),
                        built_in_v=built_in_voltage(doping, doping))


def _electrode(p: Profile) -> TravellingWaveElectrode:
    """The junction-loaded travelling-wave electrode (per leg: half the differential impedances)."""
    return TravellingWaveElectrode("tw", _num(p, "mzm_length_m"), 0.5 * _num(p, "electrode_z_ohm"), _num(p, "electrode_index"),
                                   _num(p, "mzm_optical_group_index"), _num(p, "electrode_skin_loss_db_per_cm_rtghz"),
                                   termination_ohm=0.5 * _num(p, "electrode_termination_ohm"),
                                   junction_c_f_per_m=_num(p, "mzm_c_junction_f_per_m"),
                                   junction_r_ohm_m=_num(p, "mzm_r_junction_ohm_m"),
                                   conductor_r_dc_ohm_per_m=_num(p, "electrode_r_dc_ohm_per_m"))


def _mzm(p: Profile, tb: TimeBase) -> DepletionMachZehnder:
    return DepletionMachZehnder("mzm", tb, _phase_shifter(p), _num(p, "mzm_length_m"), insertion_loss_db=_num(p, "mzm_insertion_loss_db"),
                                extinction_ratio_db=_num(p, "mzm_extinction_ratio_db"), input_port=_electrode(p))


def _laser_feed(p: Profile, tb: TimeBase) -> list:
    """The laser and its path to the modulator: its 1:4 share with the splitter's excess, and the coupling into the chip."""
    lanes = _num(p, "laser_lanes")
    if lanes < 1:
        raise ProfileConflict(f"{p.name}: laser_lanes is at least 1, not {lanes:g}")
    return [CwLaser("laser", tb, power_dbm=_num(p, "laser_power_dbm"), wavelength_nm=_num(p, "laser_wavelength_nm"),
                    **_P._laser_noise(p, "laser_rin_db_per_hz", "laser_linewidth_hz", _num(p, "laser_wavelength_nm"))),
            Coupler("laser_split", loss_db=10 * math.log10(lanes) + _num(p, "laser_split_excess_db")),
            Coupler("laser_coupling", loss_db=_num(p, "laser_coupling_db"))]


def _section(p: Profile) -> list:
    """The pieces from the driver to the modulator's electrode, each its files where the profile gives them."""
    pkg = _files(p, "dsp_package")
    trace = _files(p, "trace")
    bond = _files(p, "pic_bond")
    pad = _files(p, "pic_pad")
    gamma, tau = trace_gamma(p)
    return [PackageNetwork("dsp_pkg", sparams=pkg) if pkg is not None else PackageNetwork(
                "dsp_pkg", _num(p, "dsp_package_length_mm"), _num(p, "dsp_package_z_ohm"), list(_numbers_of(p, "dsp_package_gamma")),
                _num(p, "dsp_package_tau_ns_per_mm"), c_pad_f=_num(p, "dsp_package_c_pad_f"), c_ball_f=_num(p, "dsp_package_c_ball_f")),
            BoardNetwork("trace", sparams=trace) if trace is not None else BoardNetwork(
                "trace", _num(p, "trace_length_mm"), _num(p, "trace_z_ohm"), list(gamma), tau),
            SeriesImpedance("pic_bond", sparams=bond, per_leg=True) if bond is not None else series_l("pic_bond", _num(p, "pic_bond_l_h"), per_leg=True),
            ShuntAdmittance("pic_pad", sparams=pad, per_leg=True) if pad is not None else shunt_c("pic_pad", _num(p, "pic_pad_c_f"), per_leg=True)]


def _driver_noise(p: Profile, tb: TimeBase) -> tuple | None:
    """The driver's own noise at its output into a matched load, the profile's density at low frequency shaped by the
    driver's own response, |H(f) / H(0)|^2 of its Bessel-Thomson (the noise of its gain stages comes out through its output's own
    bandwidth), on a grid to the engine's fs / 2, as a table (picklable); None at 0. Shaped, its RMS does not depend on the samples
    per UI: white to fs / 2 it would grow as their square root."""
    e = _num(p, "driver_noise_v_per_rthz")
    if not (math.isfinite(e) and e >= 0):
        raise ProfileConflict(f"{p.name}: driver_noise_v_per_rthz is a finite density not below 0, not {e:g}")
    if e == 0:
        return None
    f = np.linspace(0.0, 0.5 / tb.dt_s, 4097)
    h = np.abs(zpk_response(f, bessel_thomson_3db_zpk(_num(p, "driver_bandwidth_hz"), int(_num(p, "driver_response_order")))))
    return (tuple(f.tolist()), tuple((e * e * (h / h[0]) ** 2).tolist()))


def _driver(p: Profile, tb: TimeBase, gain: float, compression: bool, noise: bool = False) -> TxDriver:
    r = _num(p, "driver_source_ohm")
    drv = TxDriver("driver", tb, bandwidth_hz=_num(p, "driver_bandwidth_hz"), gain=float(gain), kind="waveform",
                   output_port=TxPort("driver_out", r_ohm=r), response="bessel-thomson",
                   response_order=int(_num(p, "driver_response_order")),
                   noise_output_v2_per_hz=_driver_noise(p, tb) if noise else None,
                   quoted_load=QuotedLoad(r, holds_c_out=True, note="the design's: the 65 GHz response quoted port to port, the pad "
                                                                     "inside it, into the chain's matched load"))
    if not compression:
        return drv
    full = 0.5 * _num(p, "driver_full_swing_vppd")
    return drv.with_curve(TransferCurve.compression_from_thd(
        thd=_num(p, "driver_thd"), amplitude_v=full,
        source=f"a tanh with {100 * _num(p, 'driver_thd'):g} % THD at the rated swing's peak of {full:.4g} V (driver data)",
        takes="driver output, V", gives="driver output, V"))


def _tx_dac(p: Profile, tb: TimeBase, amplitude_v: float, ffe) -> TxDac | None:
    bits = _num(p, "dac_bits")
    if bits < 0:
        raise ProfileConflict(f"{p.name}: dac_bits is not negative: {bits:g}")
    if bits == 0:
        return None
    return TxDac("tx.dac", tb, n_bits=bits, full_scale_v=float(abs(amplitude_v) * np.sum(np.abs(np.asarray(ffe, dtype=float)))))


def _ffe_counts(p: Profile) -> tuple[int, int]:
    n, pre = int(_num(p, "tx_ffe_taps")), int(_num(p, "tx_ffe_pre_taps"))
    if n < 1 or not 0 <= pre < n:
        raise ProfileConflict(f"{p.name}: the Tx FFE has at least 1 tap and its pre-cursor taps fewer: {n}, {pre}")
    return n, pre


def _tx_blocks(p: Profile, tb: TimeBase, *, ffe, levels, gain: float, compression: bool, jitter_ui: float, dd_ui: float = 0.0,
               driver_noise: bool = False) -> list:
    amplitude = _num(p, "dsp_amplitude_v")
    tx = PamTransmitter("tx", tb, n_levels=int(_num(p, "n_levels")), amplitude_v=amplitude, ffe_taps=tuple(float(c) for c in ffe),
                        levels=None if levels is None else tuple(float(x) for x in levels), jitter_rj_ui=float(jitter_ui),
                        jitter_dd_ui=float(dd_ui), jitter_mode=_P._jitter_mode(p), dac=_tx_dac(p, tb, amplitude, ffe))
    return [tx, _driver(p, tb, gain, compression, driver_noise), *_section(p), _mzm(p, tb),
            OpticalAttenuator("route", loss_db=_num(p, "route_loss_db")),
            OpticalAttenuator("fiber_coupling", loss_db=_num(p, "fiber_coupling_db"))]


def _chain(blocks: list, p: Profile, tb: TimeBase) -> Link:
    return Link.chain(*blocks, feeds={"mzm.carrier": _laser_feed(p, tb)})


@dataclass(frozen=True)
class SiphTransmitter:
    """The transmitter's settings the design's rules give (module notes; :func:`siph_pluggable_transmitter`).

    Attributes
    ----------
    corner : str
    ffe_taps : tuple of float
        The Tx FFE's taps, its cursor ``tx_ffe_pre_taps``, a sum of magnitudes of 1.
    gain : float
        The driver's gain, V/V.
    linear_peak_v : float
        The driver's linear output at the outer level, half the design's swing.
    levels : tuple of float
        The level table, normalized to the peak.
    dc_transfer : float
        The section's DC transfer from the driver's waveform to the junctions (1 for a matched, lossless section).
    driver_noise_v_per_rthz : float
        The driver's own output noise, a density into a matched load, which its block draws after its response and its
        compression. 
    pulse_ui, equalized_ui : numpy.ndarray
        The small-signal pulse at the driver's output one UI apart about its cursor (3 before, 8 after), over the cursor, without and
        with the FFE.
    """

    corner: str
    ffe_taps: tuple
    gain: float
    linear_peak_v: float
    levels: tuple
    dc_transfer: float
    driver_noise_v_per_rthz: float
    pulse_ui: np.ndarray = field(repr=False, compare=False)
    equalized_ui: np.ndarray = field(repr=False, compare=False)


def _identity(p: Profile) -> tuple:
    n, pre = _ffe_counts(p)
    return tuple(float(x) for x in np.eye(n)[pre])


def _transfer(p: Profile, tb: TimeBase) -> float:
    """The section's DC transfer from the driver's waveform to the junctions."""
    return _dc_transfer(_section(p), TxPort("driver_out", r_ohm=_num(p, "driver_source_ohm")), _electrode(p), p)


def siph_pluggable_transmitter(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None,
                               ffe_taps=None) -> SiphTransmitter:
    """The transmitter's settings from the design's rules (module notes): the Tx FFE zero-forced at the driver's output, the driver's
    gain for the profile's swing, and the level table through the chain.

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.siph_pluggable.siph_pluggable_profile`.
    corner : {"nominal", "low_laser", "low_efficiency", "slow_junction"}, default "nominal"
    samples_per_ui : int, optional
        The grid; default the profile's ``M``.
    ffe_taps : sequence of float, optional
        Taps to use in place of the zero-forced ones (``tx_ffe_taps`` of them).

    Returns
    -------
    SiphTransmitter
    """
    p = _profile(profile, corner)
    tb = _timebase(p, samples_per_ui)
    m = tb.samples_per_ui
    n_ffe, pre = _ffe_counts(p)
    identity = _identity(p)
    raw = _P._pulse(_chain(_tx_blocks(p, tb, ffe=identity, levels=None, gain=1.0, compression=False, jitter_ui=0.0), p, tb), p, "driver")
    pulse_ui, _, peak = _P._ui_samples(raw, m)
    if ffe_taps is None:
        k = int(np.argmax(np.abs(raw)))
        zf = np.real(zf_ffe(raw[k % m::m], k // m, pre, n_ffe - 1 - pre).taps)
        taps = zf / np.sum(np.abs(zf))
    else:
        taps = np.asarray(ffe_taps, dtype=float)
        if taps.size != n_ffe:
            raise ValueError(f"the Tx FFE has {n_ffe} taps, not {taps.size}")
    eq = _P._pulse(_chain(_tx_blocks(p, tb, ffe=taps, levels=None, gain=1.0, compression=False, jitter_ui=0.0), p, tb), p, "driver")
    eq_ui, _, eq_peak = _P._ui_samples(eq, m)
    dc = _transfer(p, tb)
    linear = 0.5 * _num(p, "driver_swing_vppd")
    gain = linear / (_num(p, "dsp_amplitude_v") * eq_peak)
    limit = tanh_limit_from_thd(1.0, 0.5 * _num(p, "driver_full_swing_vppd"), _num(p, "driver_thd"))
    mzm = _mzm(p, tb)
    power = lambda v: np.abs(mzm.transmission(dc * np.asarray(v, dtype=float))) ** 2           # noqa: E731
    table = levels_from_curve([lambda x: linear * np.asarray(x, dtype=float), lambda x: limit * np.tanh(x / limit), power],
                              int(_num(p, "n_levels")), -1.0, 1.0)
    return SiphTransmitter(corner, tuple(float(x) for x in taps), float(gain), float(linear), tuple(float(x) for x in table), dc,
                           _num(p, "driver_noise_v_per_rthz"), pulse_ui / peak, eq_ui / eq_peak)


def siph_pluggable_tx_link(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None,
                           transmitter: SiphTransmitter | None = None, level_table: bool = True, tx_jitter: bool = True,
                           tx_ffe: bool = True, compression: bool = True, tx_noise: bool = True) -> Link:
    """The pluggable's transmitter, from the DSP to the light at the module's fiber (module notes), at the design's settings.

    Parameters
    ----------
    profile : Profile, optional
    corner : {"nominal", "low_laser", "low_efficiency", "slow_junction"}, default "nominal"
    samples_per_ui : int, optional
        Default the profile's ``M``; a TDECQ run takes ``tdecq_samples_per_ui``.
    transmitter : SiphTransmitter, optional
        The settings; default :func:`siph_pluggable_transmitter` of the profile, corner and grid.
    level_table : bool, default True
        False: equally spaced levels.
    tx_jitter : bool, default True
        False: no transmitter jitter (the hold keeps its delay).
    tx_ffe : bool, default True
        False: the Tx FFE at its identity, the driver's gain for the same swing.
    compression : bool, default True
        False: the driver linear.
    tx_noise : bool, default True
        False: no driver noise (the driver's own, ``driver_noise_v_per_rthz``).

    Returns
    -------
    Link
        Blocks ``tx``, ``driver``, ``dsp_pkg``, ``trace``, ``pic_bond``, ``pic_pad``, ``mzm``, ``route``, ``fiber_coupling``, and the
        feed ``laser``, ``laser_split``, ``laser_coupling``.
    """
    p = _profile(profile, corner)
    tb = _timebase(p, samples_per_ui)
    t = siph_pluggable_transmitter(profile, corner=corner, samples_per_ui=tb.samples_per_ui,
                                   ffe_taps=None if tx_ffe else _identity(p)) if transmitter is None else transmitter
    return _chain(_tx_blocks(p, tb, ffe=t.ffe_taps, levels=t.levels if level_table else None, gain=t.gain, compression=compression,
                             jitter_ui=_num(p, "tx_jitter_rj_ui") if tx_jitter else 0.0,
                             dd_ui=_num(p, "tx_jitter_dd_ui") if tx_jitter else 0.0,
                             driver_noise=tx_noise), p, tb)


def _dispersion(p: Profile, which: str | None) -> float | None:
    """The fiber's dispersion, ps/nm/km, for the variant ``which``: None, the nominal fiber's (from its zero-dispersion wavelength);
    ``"min"`` or ``"max"``, the TDECQ profile's compliance channel at the laser's wavelength over the fiber's length."""
    if which is None:
        return None
    if which not in ("min", "max"):
        raise ValueError(f"dispersion is one of {DISPERSIONS}, not {which!r}")
    from linkelf.profiles.tdecq import dispersion_ps_per_nm, tdecq_profile

    total = dispersion_ps_per_nm(tdecq_profile(TDECQ_PROFILE).value(f"dispersion_{which}"), _num(p, "laser_wavelength_nm"))
    return float(total) / (_num(p, "fiber_length_m") / 1000.0)


def _rx_blocks(p: Profile, tb: TimeBase, dispersion: str | None = None) -> list:
    g = _numbers_of(p, "g_DC")
    lam = _num(p, "laser_wavelength_nm")
    bond = _files(p, "pd_bond")
    return [SingleModeFiber("fiber", tb, length_m=_num(p, "fiber_length_m"), attenuation_db_per_km=_num(p, "fiber_attenuation_db_per_km"),
                            dispersion_ps_per_nm_km=_dispersion(p, dispersion),
                            zero_dispersion_wavelength_nm=_num(p, "fiber_zero_dispersion_wavelength_nm"), wavelength_nm=lam),
            *_P._photodiode(p, tb),
            SeriesImpedance("pd_bond", sparams=bond, per_leg=True) if bond is not None else series_l("pd_bond", _num(p, "pd_bond_l_h"), per_leg=True),
            _P._tia(p, tb),
            SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * _P._AC_LOAD_OHM * _num(p, "ac_corner_hz")), _P._AC_LOAD_OHM), tb),
            at_circuit_level(Ctle("ctle", tb, CtleStage(np.full(g.size, _num(p, "f_z") * 1e9), np.full(g.size, _num(p, "f_p1") * 1e9),
                                                        np.full(g.size, _num(p, "f_p2") * 1e9), g),
                                  index=int(np.argmin(np.abs(g + 6.0)))), p)]


def siph_pluggable_link(profile: Profile | None = None, *, corner: str = "nominal", transmitter: SiphTransmitter | None = None,
                        tx_jitter: bool = True, laser_noise: bool = True, ctle_index: int | None = None, dispersion: str | None = None,
                        solve: bool = True) -> Link:
    """The pluggable end to end (module notes): its transmitter, 500 m of fiber, the module's receiver.

    Parameters
    ----------
    profile : Profile, optional
    corner : {"nominal", "low_laser", "low_efficiency", "slow_junction"}, default "nominal"
    transmitter : SiphTransmitter, optional
    tx_jitter : bool, default True
    laser_noise : bool, default True
        False: the laser with no RIN and no phase noise (its quiet twin).
    ctle_index : int, optional
        The CTLE's setting, an index into the profile's ``g_DC``; default the one nearest g_DC -6 dB.
    dispersion : {None, "min", "max"}, default None
        The fiber's dispersion: the nominal fiber's, or the TDECQ profile's compliance channel's at the lane's wavelength.
    solve : bool, default True
        False: the receiver at neutral settings (its search or a caller sets them).

    Returns
    -------
    Link
        The transmitter's blocks, then ``fiber``, ``pd``, ``pd_out``, ``pd_bond``, ``tia``, ``ac``, ``ctle``, ``sampler``, ``adc``,
        ``ffe`` and ``dfe``, the receiver solved as the 100G pluggable's.
    """
    p = _profile(profile, corner)
    tb = _timebase(p)
    tx = siph_pluggable_tx_link(profile, corner=corner, transmitter=transmitter, tx_jitter=tx_jitter)
    rx = _rx_blocks(p, tb, dispersion)
    if ctle_index is not None:
        rx[-1] = rx[-1].with_settings(index=int(ctle_index))
    n = int(_num(p, "n_levels"))
    blocks = [tx.blocks[b] for b in tx.through]
    feed = [tx.blocks[b] for b in tx.feeds["mzm.carrier"]]
    if not laser_noise:
        feed[0] = feed[0].quiet()
    pre, post, n_b = _P._counts(p)
    n_ffe = pre + 1 + post
    n_qb, _ = _P._adc_values(p)
    link = Link.chain(*blocks, *rx, Sampler("sampler", tb, phase_samples=0.0, jitter_rj_ui=_num(p, "rx_clock_rj_ui")),
                      AdcQuantizer("adc", tb, n_qb, full_scale_v=None if n_qb is None else _P._ADC_START_FULL_SCALE_V),
                      SymbolFFE("ffe", np.eye(n_ffe)[pre if n_ffe > 1 else 0], tb, cursor=pre if n_ffe > 1 else 0),
                      DecisionFeedback("dfe", np.linspace(-1.0, 1.0, n), tb, taps=(0.0,) * n_b), feeds={"mzm.carrier": feed})
    if not solve:
        return link
    s = _P._receiver(configure(link, p), p)
    return link.with_settings({k: v for k, v in s.items() if k != "pulse"})


# ------------------------------------------------------------------ the calibration's static steps

def siph_pluggable_calibration(profile: Profile | None = None, *, corner: str = "nominal",
                               transmitter: SiphTransmitter | None = None) -> dict:
    """The design's static calibration figures (the steps that need no run of a pattern), each beside its target in the record:

    - ``modulator``: V_pi (``v_pi_v``) and V_pi L at the bias, the on-chip loss at the bias with the quadrature's 3 dB left out
      (``on_chip_loss_db``), the static extinction, and the small-signal chirp at quadrature, alpha = 2 P (dphi/dV) / (dP/dV): with
      the couplers' imbalance that the static extinction sets (``chirp_alpha``) and balanced (``chirp_alpha_balanced``, the loss
      modulation's alone, :mod:`~linkelf.core.signal.optical.depletion`'s closed form);
    - ``electrode``: the loaded line's impedance and index at f_b / 2, its loss there in dB/mm, the EO 3 dB bandwidth of the modulator
      alone from a matched source (``eo_3db_hz``) and at the design's chain from the driver (``chain_3db_hz``), and its DC transfer;
    - ``levels``: the static chain's R_LM with equal drive and with the level table;
    - ``power``: the light at the module's fiber (TP2) from the laser's power, its share and the couplings, the modulator's curve at the
      table's levels and the chip's losses after it: ``oma_outer_dbm``, ``average_dbm``, ``extinction_ratio_db``, and the power into
      the chip (``into_chip_dbm``).

    Parameters
    ----------
    profile : Profile, optional
    corner : str, default "nominal"
    transmitter : SiphTransmitter, optional

    Returns
    -------
    dict
    """
    p = _profile(profile, corner)
    tb = _timebase(p)
    t = siph_pluggable_transmitter(profile, corner=corner) if transmitter is None else transmitter
    mzm = _mzm(p, tb)
    tw = mzm.input_port
    f_n = 0.5 * _num(p, "f_b") * 1e9
    z_c = complex(tw.line_impedance(np.array([f_n]))[0])
    gamma = complex(tw.propagation(np.array([f_n]))[0])
    f = np.linspace(0.0, 120e9, 12001)
    src = TxPort("driver_out", r_ohm=0.5 * _num(p, "electrode_termination_ohm"))
    alone = np.abs(tw.response(f) * _section_h([], src, tw, f, p))
    drv = TxPort("driver_out", r_ohm=_num(p, "driver_source_ohm"))
    chain = np.abs(tw.response(f) * _section_h(_section(p), drv, tw, f, p))
    f3 = lambda h: float(f[np.flatnonzero(20 * np.log10(h / h[0]) <= -3.0)[0]])          # noqa: E731
    v_pi = mzm.v_pi_v
    small = 1e-4 * v_pi                       # the chirp at quadrature: alpha = 2 P (dphi/dV) / (dP/dV) on a small drive
    e = mzm.transmission(np.array([-small, small]))
    dphi = float(np.angle(e[1] / e[0]))
    dp = float(np.abs(e[1]) ** 2 - np.abs(e[0]) ** 2)
    p0 = float(np.abs(mzm.transmission(np.array([0.0]))[0]) ** 2)
    balanced = dataclasses.replace(mzm, extinction_ratio_db=np.inf).transmission(np.array([-small, 0.0, small]))
    alpha_balanced = float(2 * np.abs(balanced[1]) ** 2 * np.angle(balanced[2] / balanced[0])
                           / (np.abs(balanced[2]) ** 2 - np.abs(balanced[0]) ** 2))
    limit = tanh_limit_from_thd(1.0, 0.5 * _num(p, "driver_full_swing_vppd"), _num(p, "driver_thd"))
    power = lambda v: np.abs(mzm.transmission(t.dc_transfer * limit * np.tanh(t.linear_peak_v * np.asarray(v, dtype=float) / limit))) ** 2   # noqa: E731
    lanes = _num(p, "laser_lanes")
    into = _num(p, "laser_power_dbm") - 10 * math.log10(lanes) - _num(p, "laser_split_excess_db") - _num(p, "laser_coupling_db")
    after = _num(p, "route_loss_db") + _num(p, "fiber_coupling_db")
    launch = 10 ** ((into - after) / 10) * 1e-3 * power(np.asarray(t.levels))
    return {"corner": corner,
            "modulator": {"v_pi_v": float(v_pi), "v_pi_l_v_cm": float(v_pi * _num(p, "mzm_length_m") * 100),
                          "on_chip_loss_db": float(mzm.on_chip_loss_db), "extinction_ratio_db": _num(p, "mzm_extinction_ratio_db"),
                          "chirp_alpha": float(2 * p0 * dphi / dp), "chirp_alpha_balanced": alpha_balanced,
                          "quadrature_loss_db": float(-10 * np.log10(p0))},
            "electrode": {"z_c_ohm_diff": float(2 * abs(z_c)), "index_at_nyquist": float(gamma.imag * SPEED_OF_LIGHT_M_S / (2 * math.pi * f_n)),
                          "loss_db_per_mm_at_nyquist": float(20 * np.log10(math.e) * gamma.real / 1e3),
                          "eo_3db_hz": f3(alone), "chain_3db_hz": f3(chain), "dc_transfer": float(t.dc_transfer),
                          "fir_lead_samples": int(mzm.electrode.delay_samples), "fir_taps": int(mzm.electrode.taps.size)},
            "levels": {"rlm_without_table": linearity(power(np.linspace(-1.0, 1.0, 4))).rlm,
                       "rlm_with_table": linearity(power(np.asarray(t.levels))).rlm},
            "power": {"into_chip_dbm": float(into), "oma_outer_dbm": float(10 * np.log10((launch[-1] - launch[0]) * 1e3)),
                      "average_dbm": float(10 * np.log10(launch.mean() * 1e3)),
                      "extinction_ratio_db": float(10 * np.log10(launch[-1] / launch[0]))}}


# ------------------------------------------------------------------ the run against the target

def _solved_at(conf: ConfiguredLink, p: Profile, ctle_index: int, loss_db: float) -> tuple[ConfiguredLink, dict]:
    """The link with ``loss_db`` of optical loss more (:func:`_at_loss`) at the CTLE index ``ctle_index``, and its receiver solved
    there (the 100G pluggable's receiver)."""
    c = at_settings(_at_loss(conf, loss_db), {"ctle.index": int(ctle_index)})
    s = _P._receiver(c, p)
    s.pop("pulse")
    return c, s


def _search(conf: ConfiguredLink, p: Profile, indices) -> tuple[dict, dict]:
    """The receiver's search, the 100G pluggable's (its :func:`~linkelf.system._designs.pam4_pluggable._search`), each candidate
    solved by :func:`_solved_at`."""
    return _P._search(conf, p, indices, solve=_solved_at)


def _launch(conf: ConfiguredLink, p: Profile) -> np.ndarray:
    """The static levels of the light at the module's fiber, W, lowest first: the laser's power less the feed's losses, the modulator's
    curve at the level table's drive through the driver's compression and the section's DC transfer, the chip's losses after it."""
    link = conf.link
    b, names = link.blocks, list(link.through)
    tx, drv, mzm = b["tx"], b["driver"], b["mzm"]
    section = [b[n] for n in names[names.index("driver") + 1: names.index("mzm")]]
    dc = _dc_transfer(section, drv.output_port, mzm.input_port, p)
    linear = 0.5 * _num(p, "driver_swing_vppd") * np.asarray(tx.level_table, dtype=float)
    curve = drv.transfer_curve
    drive = dc * (curve.output(linear) if curve is not None else linear)
    feed = [b[n] for n in link.feeds["mzm.carrier"]]
    dbm = float(feed[0].power_dbm) - sum(float(x.loss_db) + float(getattr(x, "polarization_loss_db", 0.0)) for x in feed[1:])
    end = names.index("fiber") if "fiber" in names else len(names)
    after = sum(float(b[n].loss_db) for n in names[names.index("mzm") + 1: end] if isinstance(b[n], OpticalAttenuator))
    return 10 ** ((dbm - after) / 10) * 1e-3 * np.abs(mzm.transmission(drive)) ** 2


def _received_power(conf: ConfiguredLink, p: Profile) -> dict:
    """The light at the photodiode from the launch (:func:`_launch`) and the losses from the module's fiber to the photodiode, each
    fiber's attenuation times its length and each optical attenuator's loss."""
    link = conf.link
    b, names = link.blocks, list(link.through)
    launch = _launch(conf, p)
    loss = 0.0
    for n in names[names.index("fiber"): names.index("pd")]:
        if isinstance(b[n], SingleModeFiber):
            loss += float(b[n].attenuation_db_per_km) * float(b[n].length_m) / 1000.0
        elif isinstance(b[n], OpticalAttenuator):
            loss += float(b[n].loss_db)
    rx = launch * 10.0 ** (-loss / 10.0)
    dbm = lambda w: float(10 * np.log10(w * 1e3))                          # noqa: E731
    return {"launch_w": launch, "launch_oma_dbm": dbm(launch[-1] - launch[0]), "launch_avg_dbm": dbm(launch.mean()),
            "extinction_ratio_db": float(10 * np.log10(launch[-1] / launch[0])), "loss_db": float(loss), "rx_w": rx,
            "rx_oma_dbm": dbm(rx[-1] - rx[0]), "rx_avg_dbm": dbm(rx.mean())}


def _at_loss(conf: ConfiguredLink, loss_db: float) -> ConfiguredLink:
    """The link with ``loss_db`` of optical loss more before its photodiode: the fiber's attenuation raised by the loss over its
    length; where that would fall below 0 or the fiber has no length, the laser's power lowered instead. Either is one real scalar on
    the field."""
    fiber = conf.link.blocks["fiber"]
    km = float(fiber.length_m) / 1000.0
    if km > 0 and float(fiber.attenuation_db_per_km) + float(loss_db) / km >= 0:
        return at_settings(conf, {"fiber.attenuation_db_per_km": float(fiber.attenuation_db_per_km) + float(loss_db) / km})
    return at_settings(conf, {"laser.power_dbm": float(conf.link.blocks["laser"].power_dbm) - float(loss_db)})


def _count_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float, n_symbols: int,
                    seed: int = 1):
    """The time domain's count with the received power moved by ``x_db`` (:func:`_solved_at` at -``x_db``), the receiver following
    at the run's CTLE."""
    at = at_settings(conf, dict(settings))
    c, s = _solved_at(at, profile, int(at.link.blocks["ctle"].index), -float(x_db))
    return _P._count(at_settings(c, s), profile, n_symbols, seed, _num(profile, "DER_0"))[0]


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = 1_000_000, settle_ui: int | None = None, seed: int = 1):
    """Run the pluggable end to end in the time-domain engine and report against its target (module notes); the design's run of
    :func:`~linkelf.system.run.run_system`. As the 100G pluggable's: ``settings`` None searches the receiver; the time domain counts
    ``n_symbols`` after ``settle_ui``. The statistical engine refuses the link, whose curves are not linear."""
    from linkelf.engines.statistical.engine import _refuse_curved_link
    from linkelf.system._designs import _counted as C
    from linkelf.system.run import SystemResult

    p = profile
    if engine.name == "statistical":
        _refuse_curved_link(conf.link)
    if engine.name != "time_domain":
        raise ValueError(f"the pluggable runs in the time-domain engine, not {engine.name!r}")
    target = _num(p, "DER_0")
    search = {}
    if settings is None:
        settings, search = _search(conf, p, _P._ctle_indices(conf, p))
    at = at_settings(conf, dict(settings))
    c, r, settle = _P._count(at, p, n_symbols, seed, target, stimulus=stimulus, settle_ui=settle_ui, record=("dfe",),
                             verdict=True)
    x, sent = C.slicer_samples(r, settle)
    dfe = at.link.blocks["dfe"]
    margin = C.slicer_margin(x, sent, dfe.levels_v, getattr(dfe, "thresholds_v", None))
    e = r.values["errors"]
    values = {"target": target, "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval, "statement": c.text,
              "dispersion": c.dispersion, "error_ratio": c.verdict, "symbol_errors": int(e.symbol_errors), "n_symbols": int(e.n_symbols),
              "margin_db": margin["margin_db"], "margin": margin, "power": _received_power(at, p),
              "seconds": float(r.values.get("seconds", math.nan))}
    said = C.search_warnings(search)
    provenance = dataclasses.replace(r.provenance, warnings=(*r.provenance.warnings, *said)) if said else r.provenance
    return SystemResult(values, {}, provenance, settings=dict(settings), link=at, verdict=c.verdict.verdict, target=target,
                        search=dict(search))


def _build(profile: Profile, *, corner: str = "nominal", part: str = "link", tx_jitter: bool = True, laser_noise: bool = True,
           ctle_index: int | None = None, dispersion: str | None = None, samples_per_ui: int | None = None,
           level_table: bool = True) -> Link:
    """The link of :data:`BUILDER`: the pluggable end to end (``part="link"``, :func:`siph_pluggable_link`), or its transmitter for
    TDECQ (``part="transmitter"``, :func:`siph_pluggable_tx_link`, on the profile's TDECQ grid ``tdecq_samples_per_ui`` unless
    ``samples_per_ui`` is given)."""
    if part == "transmitter":
        m = int(_num(profile, "tdecq_samples_per_ui")) if samples_per_ui is None else int(samples_per_ui)
        return siph_pluggable_tx_link(profile, corner=corner, samples_per_ui=m, level_table=level_table, tx_jitter=tx_jitter)
    return siph_pluggable_link(profile, corner=corner, tx_jitter=tx_jitter, laser_noise=laser_noise, ctle_index=ctle_index,
                               dispersion=dispersion)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
BUILDER = Builder("siph_pluggable", _build, corners=tuple(CORNERS), parts=("link", "transmitter"),
                  variants={"link": {"tx_jitter": True, "laser_noise": True, "ctle_index": None, "dispersion": None},
                            "transmitter": {"samples_per_ui": None, "level_table": True, "tx_jitter": True}},
                  run=_run, run_options=("stimulus", "n_symbols", "settle_ui", "seed"), count_at_power=_count_at_power,
                  tdecq_profile=TDECQ_PROFILE)
